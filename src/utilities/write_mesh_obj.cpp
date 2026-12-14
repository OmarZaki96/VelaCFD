// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela writeMeshObj`: OpenFOAM v1912's writeMeshObj, the mesh written as
// Wavefront OBJ files in the case directory, numbered as OpenFOAM numbers
// points, edges, faces and cells:
//  - default: meshPoints_<time>.obj (points, then every edge as "l a b"),
//    meshFaceCentres_, meshCellCentres_ and patch_<patch>_<time>.obj (the
//    mesh face centres of each patch);
//  - -patchFaces: patchFaces_<patch>_<time>.obj (local points in order of
//    first use, faces "f ..."); -patchEdges: patchEdges_<patch>_<time>.obj
//    (local points, the patch's open edges);
//  - -cell c: the cell's faces; -face f: the face; -point p: the edges of
//    the cells around the point; -cellSet: the edges of the set's cells;
//    -faceSet: the set's faces. Faces are written with their new points
//    first and repeat their first point; sets are visited in the
//    iteration order of the label hash set they are read into.
// Edges are numbered as primitiveMesh::calcEdges numbers them: sorted by
// their lower then higher point, but grouped (internal edges by how many
// of their points are internal, then the boundary-face edges) when every
// internal point is numbered before every boundary point.
// Numbers are written at writePrecision. Only the first selected time is
// written; later ones print "No mesh." (the mesh does not move).
//
// Refused: -region and meshes in time directories (moving meshes).
#include "vela/utilities/write_mesh_obj.hpp"

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "writeMeshObj";

// Foam::HashTable<label> iteration order: power-of-two buckets indexed by
// the label, new keys at the head of their bucket, doubling once more than
// 80% full (keys re-chained bucket by bucket, each to the head).
class LabelHash {
public:
    explicit LabelHash(std::size_t size) {
        std::size_t c = 1;
        while (c < size) c *= 2;
        buckets_.resize(c);
    }
    void insert(label k) {
        if (!seen_.insert(k).second) return;
        auto& b = buckets_[static_cast<std::size_t>(k) & (buckets_.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen_.size()) / static_cast<double>(buckets_.size()) > 0.8) {
            std::vector<std::vector<label>> nb(2 * buckets_.size());
            for (const auto& ob : buckets_)
                for (label x : ob) {
                    auto& t = nb[static_cast<std::size_t>(x) & (nb.size() - 1)];
                    t.insert(t.begin(), x);
                }
            buckets_ = std::move(nb);
        }
    }
    std::vector<label> order() const {
        std::vector<label> out;
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    std::vector<std::vector<label>> buckets_;
    std::set<label> seen_;
};

std::uint64_t key(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
}

struct MeshEdges {
    std::vector<std::array<label, 2>> edges;  // lower point first
    std::vector<std::vector<label>> faceEdges;
};

MeshEdges meshEdges(const PolyMesh& m) {
    const label nP = m.nPoints();
    std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
    label nb = 0;
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
        for (label i = 0; i < m.faceSize(f); ++i) {
            char& b = onBoundary[static_cast<std::size_t>(m.face(f)[i])];
            if (!b) {
                b = 1;
                ++nb;
            }
        }
    // primitiveMesh::calcPointOrder: nInternalPoints is kept when no point
    // of an internal face that is not on a boundary face is numbered at or
    // after it.
    label nInternalPoints = nP - nb;
    for (label f = 0; f < m.nInternalFaces() && nInternalPoints >= 0; ++f)
        for (label i = 0; i < m.faceSize(f); ++i) {
            const label p = m.face(f)[i];
            if (!onBoundary[static_cast<std::size_t>(p)] && p >= nP - nb) nInternalPoints = -1;
        }
    std::unordered_map<std::uint64_t, int> category;  // edge -> group
    if (nInternalPoints >= 0)
        for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
            const label n = m.faceSize(f);
            for (label i = 0; i < n; ++i) category[key(m.face(f)[i], m.face(f)[(i + 1) % n])] = 3;
        }
    std::map<std::tuple<int, label, label>, label> sorted;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (a > b) std::swap(a, b);
            int c = 0;
            if (nInternalPoints >= 0) {
                auto it = category.find(key(a, b));
                if (it != category.end())
                    c = it->second;
                else
                    c = b < nInternalPoints ? 0 : a < nInternalPoints ? 1 : 2;
            }
            sorted.emplace(std::make_tuple(c, a, b), 0);
        }
    }
    MeshEdges out;
    std::unordered_map<std::uint64_t, label> index;
    for (auto& [k, v] : sorted) {
        v = static_cast<label>(out.edges.size());
        out.edges.push_back({std::get<1>(k), std::get<2>(k)});
        index[key(std::get<1>(k), std::get<2>(k))] = v;
    }
    out.faceEdges.resize(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i)
            out.faceEdges[static_cast<std::size_t>(f)].push_back(index.at(key(m.face(f)[i], m.face(f)[(i + 1) % n])));
    }
    return out;
}

// primitiveMesh::cellEdges: edges of the owned faces (ascending), then of
// the neighboured faces, each once.
std::vector<std::vector<label>> cellEdges(const PolyMesh& m, const MeshEdges& e) {
    std::vector<std::vector<label>> ce(static_cast<std::size_t>(m.nCells));
    auto add = [&](label c, label f) {
        auto& l = ce[static_cast<std::size_t>(c)];
        for (label ed : e.faceEdges[static_cast<std::size_t>(f)])
            if (std::find(l.begin(), l.end(), ed) == l.end()) l.push_back(ed);
    };
    for (label f = 0; f < m.nFaces(); ++f) add(m.owner[static_cast<std::size_t>(f)], f);
    for (label f = 0; f < m.nInternalFaces(); ++f) add(m.neighbour[static_cast<std::size_t>(f)], f);
    return ce;
}

class Obj {
public:
    Obj(const fs::path& path, int precision) : path_(path), precision_(precision) {}
    ~Obj() { io::writeFileContents(path_.string(), text_, false); }
    void v(double x, double y, double z) {
        text_ += "v ";
        io::appendScalar(text_, x, precision_);
        text_ += ' ';
        io::appendScalar(text_, y, precision_);
        text_ += ' ';
        io::appendScalar(text_, z, precision_);
        text_ += '\n';
    }
    void v(const Vec3& p) { v(p.x, p.y, p.z); }
    void line(label a, label b) { text_ += "l " + std::to_string(a) + ' ' + std::to_string(b) + '\n'; }
    std::string& text() { return text_; }

private:
    fs::path path_;
    int precision_;
    std::string text_;
};

// meshTools::writeOBJ(faces, points, faceLabels): each face's new points,
// then "f" with its first point repeated.
void writeFaces(Obj& o, const PolyMesh& m, const std::vector<label>& faces) {
    std::unordered_map<label, label> toObj;
    for (label f : faces) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        for (label i = 0; i < n; ++i)
            if (toObj.emplace(v[i], static_cast<label>(toObj.size())).second)
                o.v(m.points[static_cast<std::size_t>(v[i])]);
        std::string& t = o.text();
        t += 'f';
        for (label i = 0; i < n; ++i) t += ' ' + std::to_string(toObj.at(v[i]) + 1);
        t += ' ' + std::to_string(toObj.at(v[0]) + 1) + '\n';
    }
}

std::string quoted(const fs::path& p) { return "\"" + p.string() + "\""; }

label labelArg(const std::string& opt, const std::string& v) {
    std::size_t used = 0;
    long long x = 0;
    try {
        x = std::stoll(v, &used);
    } catch (...) {
        used = 0;
    }
    if (used != v.size() || v.empty()) throw std::runtime_error(opt + ": expected a label, got " + v);
    return static_cast<label>(x);
}

}  // namespace

int runWriteMeshObj(const std::vector<std::string>& argv) {
    std::string caseDir = ".", ranges, cellSet, faceSet;
    bool latest = false, noZero = false, haveTime = false, withConstant = false;
    bool patchFaces = false, patchEdges = false;
    label cell = -1, face = -1, point = -1;
    bool doCell = false, doFace = false, doPoint = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool hasValue = i + 1 < argv.size();
            if (s == "-case" && hasValue) {
                caseDir = argv[++i];
            } else if (s == "-patchFaces") {
                patchFaces = true;
            } else if (s == "-patchEdges") {
                patchEdges = true;
            } else if (s == "-cell" && hasValue) {
                cell = labelArg(s, argv[++i]);
                doCell = true;
            } else if (s == "-face" && hasValue) {
                face = labelArg(s, argv[++i]);
                doFace = true;
            } else if (s == "-point" && hasValue) {
                point = labelArg(s, argv[++i]);
                doPoint = true;
            } else if (s == "-cellSet" && hasValue) {
                cellSet = argv[++i];
            } else if (s == "-faceSet" && hasValue) {
                faceSet = argv[++i];
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-time" && hasValue) {
                ranges = argv[++i];
                haveTime = true;
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela writeMeshObj [-case <dir>] [-patchFaces] [-patchEdges] [-cell <id>]\n"
                             "                         [-face <id>] [-point <id>] [-cellSet <name>] [-faceSet <name>]\n"
                             "                         [-time <ranges>] [-latestTime] [-noZero] [-constant]\n";
                return 0;
            } else {
                throw std::runtime_error("writeMeshObj: unknown argument " + s);
            }
        }
        const bool doCellSet = !cellSet.empty(), doFaceSet = !faceSet.empty();
        io::Case c(caseDir);
        const io::WriteOptions wo = c.control().writeOptions();
        const int precision = wo.precision > 0 ? wo.precision : 6;
        std::cout.precision(precision);

        const std::vector<io::TimeDir> all = io::listTimes(caseDir);
        std::vector<std::string> times;
        {
            std::vector<io::TimeDir> sel;
            if (latest || haveTime) {
                if (haveTime) sel = selectTimeRanges(all, ranges);
                if (latest && !all.empty() && std::none_of(sel.begin(), sel.end(), [&](const io::TimeDir& t) {
                        return t.name == all.back().name;
                    }))
                    sel.push_back(all.back());
                std::sort(sel.begin(), sel.end(),
                          [](const io::TimeDir& a, const io::TimeDir& b) { return a.value < b.value; });
            } else {
                sel = all;
            }
            if (noZero)
                sel.erase(std::remove_if(sel.begin(), sel.end(), [](const io::TimeDir& t) { return t.value == 0; }),
                          sel.end());
            if (withConstant) times.push_back("constant");
            for (const io::TimeDir& t : sel) times.push_back(t.name);
        }
        std::cout << "Create time\n\n"
                  << "Writing mesh objects as .obj files such that the object numbering\n"
                     "(for points, faces, cells) is consistent with Foam numbering (starting from 0).\n\n";
        if (times.empty()) {
            std::cout << "--> FOAM Warning : \n    From function static Foam::instantList "
                         "Foam::timeSelector::select0(Foam::Time&, const Foam::argList&)\n    in file "
                         "db/Time/timeSelector.C at line 258\n    No time specified or available, selecting "
                         "'constant'\n";
            times.push_back("constant");
        }
        for (const std::string& t : times)
            if (t != "constant" && fs::exists(fs::path(caseDir) / t / "polyMesh"))
                io::refuse(kTool, "a mesh in time directory " + t + " (moving meshes)");

        std::cout << "Create polyMesh for time = " << times.front() << "\n\n";
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir));
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const fs::path casePath = root.filename().empty() ? root.parent_path() : root;

        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            const std::string& tn = times[ti];
            std::cout << "Time = " << tn << "\n";
            if (ti > 0) {
                std::cout << "No mesh.\n\n\n";
                continue;
            }
            if (doCell && (cell < 0 || cell >= mesh.nCells))
                throw std::runtime_error("-cell " + std::to_string(cell) + " is not a cell of the mesh");
            if (doFace && (face < 0 || face >= mesh.nFaces()))
                throw std::runtime_error("-face " + std::to_string(face) + " is not a face of the mesh");
            if (doPoint && (point < 0 || point >= mesh.nPoints()))
                throw std::runtime_error("-point " + std::to_string(point) + " is not a point of the mesh");
            auto patchFaceLists = [&](const Patch& p) {
                std::vector<std::vector<label>> fl;
                for (label f = p.start; f < p.start + p.size; ++f)
                    fl.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                return fl;
            };
            MeshEdges edges;
            std::vector<std::vector<label>> ce;
            const bool needEdges = doPoint || doCellSet ||
                                   !(patchFaces || patchEdges || doCell || doPoint || doFace || doCellSet || doFaceSet);
            if (needEdges) edges = meshEdges(mesh);
            if (doPoint || doCellSet) ce = cellEdges(mesh, edges);

            if (patchFaces)
                for (const Patch& p : mesh.patches) {
                    const fs::path file = casePath / ("patchFaces_" + p.name + "_" + tn + ".obj");
                    std::cout << "Writing patch faces to " << quoted(file) << "\n";
                    Obj o(file, precision);
                    const PrimitivePatch pp(patchFaceLists(p));
                    for (label mp : pp.meshPoints) o.v(mesh.points[static_cast<std::size_t>(mp)]);
                    for (const auto& f : pp.localFaces) {
                        o.text() += 'f';
                        for (label v : f) o.text() += ' ' + std::to_string(v + 1);
                        o.text() += '\n';
                    }
                }
            if (patchEdges)
                for (const Patch& p : mesh.patches) {
                    const fs::path file = casePath / ("patchEdges_" + p.name + "_" + tn + ".obj");
                    std::cout << "Writing patch edges to " << quoted(file) << "\n";
                    Obj o(file, precision);
                    const PrimitivePatch pp(patchFaceLists(p));
                    for (label mp : pp.meshPoints) o.v(mesh.points[static_cast<std::size_t>(mp)]);
                    for (std::size_t e = static_cast<std::size_t>(pp.nInternalEdges); e < pp.edges.size(); ++e)
                        if (pp.edgeFaces[e].size() == 1) o.line(pp.edges[e][0] + 1, pp.edges[e][1] + 1);
                }
            if (doCell) {
                const fs::path file = casePath / ("meshPoints_" + tn + "_" + std::to_string(cell) + ".obj");
                std::cout << "Writing mesh points and edges to " << quoted(file) << "\n";
                Obj o(file, precision);
                // primitiveMesh::cells: owned faces, then neighboured faces.
                std::vector<label> cf;
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (mesh.owner[static_cast<std::size_t>(f)] == cell) cf.push_back(f);
                for (label f = 0; f < mesh.nInternalFaces(); ++f)
                    if (mesh.neighbour[static_cast<std::size_t>(f)] == cell) cf.push_back(f);
                writeFaces(o, mesh, cf);
            }
            if (doPoint) {
                std::set<label> cellsOf;
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    const label* v = mesh.face(f);
                    if (std::find(v, v + mesh.faceSize(f), point) == v + mesh.faceSize(f)) continue;
                    cellsOf.insert(mesh.owner[static_cast<std::size_t>(f)]);
                    if (f < mesh.nInternalFaces()) cellsOf.insert(mesh.neighbour[static_cast<std::size_t>(f)]);
                }
                LabelHash all(6 * cellsOf.size());
                for (label c2 : cellsOf)
                    for (label e : ce[static_cast<std::size_t>(c2)]) all.insert(e);
                const fs::path file = casePath / ("pointEdges_" + tn + "_" + std::to_string(point) + ".obj");
                std::cout << "Writing pointEdges to " << quoted(file) << "\n";
                Obj o(file, precision);
                label n = 0;
                for (label e : all.order()) {
                    o.v(mesh.points[static_cast<std::size_t>(edges.edges[static_cast<std::size_t>(e)][0])]);
                    o.v(mesh.points[static_cast<std::size_t>(edges.edges[static_cast<std::size_t>(e)][1])]);
                    n += 2;
                    o.line(n - 1, n);
                }
            }
            if (doFace) {
                const fs::path file = casePath / ("meshPoints_" + tn + "_" + std::to_string(face) + ".obj");
                std::cout << "Writing mesh points and edges to " << quoted(file) << "\n";
                Obj o(file, precision);
                writeFaces(o, mesh, {face});
            }
            // A set read into a label hash set sized to twice its size.
            auto readSet = [&](const std::string& name, label limit, const char* what) {
                const fs::path file = io::polyMeshDir(caseDir) + "/sets/" + name;
                if (!fs::exists(file))
                    throw std::runtime_error("Cannot find " + std::string(what) + " " + name + " in " + file.string());
                const std::vector<label> labels = io::readSetLabels(file.string());
                std::size_t cap = 128;  // HashSet default
                if (2 * labels.size() > cap) cap = 2 * labels.size();
                LabelHash h(cap);
                for (label l : labels) {
                    if (l < 0 || l >= limit) throw std::runtime_error(file.string() + ": label out of range");
                    h.insert(l);
                }
                return h.order();
            };
            if (doCellSet) {
                const std::vector<label> cells = readSet(cellSet, mesh.nCells, "cellSet");
                std::cout << "Read " << cells.size() << " cells from set " << cellSet << "\n";
                const fs::path file = casePath / ("meshPoints_" + tn + ".obj");
                std::cout << "Writing mesh points and edges to " << quoted(file) << "\n";
                Obj o(file, precision);
                std::unordered_map<label, label> toObj;
                auto vert = [&](label p) {
                    auto it = toObj.find(p);
                    if (it != toObj.end()) return it->second;
                    const label v = static_cast<label>(toObj.size());
                    o.v(mesh.points[static_cast<std::size_t>(p)]);
                    toObj[p] = v;
                    return v;
                };
                for (label c2 : cells)
                    for (label e : ce[static_cast<std::size_t>(c2)]) {
                        const label v0 = vert(edges.edges[static_cast<std::size_t>(e)][0]);
                        const label v1 = vert(edges.edges[static_cast<std::size_t>(e)][1]);
                        o.line(v0 + 1, v1 + 1);
                    }
            }
            if (doFaceSet) {
                const std::vector<label> faces = readSet(faceSet, mesh.nFaces(), "faceSet");
                std::cout << "Read " << faces.size() << " faces from set " << faceSet << "\n";
                const fs::path file = casePath / ("meshPoints_" + tn + "_" + faceSet + ".obj");
                std::cout << "Writing mesh points and edges to " << quoted(file) << "\n";
                Obj o(file, precision);
                writeFaces(o, mesh, faces);
            } else if (!patchFaces && !patchEdges && !doCell && !doPoint && !doFace && !doCellSet) {
                const MeshGeometry geom = computeGeometry(mesh);
                {
                    const fs::path file = casePath / ("meshPoints_" + tn + ".obj");
                    std::cout << "Writing mesh points and edges to " << quoted(file) << "\n";
                    Obj o(file, precision);
                    for (const Vec3& p : mesh.points) o.v(p);
                    for (const auto& e : edges.edges) o.line(e[0] + 1, e[1] + 1);
                }
                {
                    const fs::path file = casePath / ("meshFaceCentres_" + tn + ".obj");
                    std::cout << "Writing mesh face centres to " << quoted(file) << "\n";
                    Obj o(file, precision);
                    for (const Vec3& p : geom.faceCentres) o.v(p);
                }
                {
                    const fs::path file = casePath / ("meshCellCentres_" + tn + ".obj");
                    std::cout << "Writing mesh cell centres to " << quoted(file) << "\n";
                    Obj o(file, precision);
                    for (const Vec3& p : geom.cellCentres) o.v(p);
                }
                for (const Patch& p : mesh.patches) {
                    const fs::path file = casePath / ("patch_" + p.name + "_" + tn + ".obj");
                    std::cout << "Writing patch face centres to " << quoted(file) << "\n";
                    Obj o(file, precision);
                    // polyPatch::faceCentres: a slice of the mesh face centres.
                    for (label f = p.start; f < p.start + p.size; ++f)
                        o.v(geom.faceCentres[static_cast<std::size_t>(f)]);
                }
            }
            std::cout << "\n\n";
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela writeMeshObj):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
