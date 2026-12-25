// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela combinePatchFaces`: OpenFOAM v1912's combinePatchFaces. The faces
// of a cell on the same (non-constraint) patch whose normals make an angle
// below featureAngle are merged into one face (combineFaces), when the
// merged face is one convex-enough loop; then the boundary points used by
// exactly two in-line edges, and unused points, are removed (removePoints).
//
// Behaviour reproduced (v1912, black-box checked on merged-cell meshes):
//  - cells are visited in the order of a labelHashSet(nBoundaryFaces)
//    filled with the owners of the non-coupled patch faces; per cell the
//    edges in labelHashSet order, the faces regionised as combineFaces
//    does, the merge sets in the hash order of the regions;
//  - the first face of a set keeps its label and gets the outside loop of
//    the set (from the first boundary edge of the first face), the other
//    faces and the points no face uses go;
//  - the mesh is written only when something changed (start + deltaT, or
//    the mesh's instance with -overwrite); polyMesh/sets and processor
//    addressing files there are removed.
// Faces on coupled patches are never combined (OpenFOAM's combineFaces).
// Refused: -meshQuality, merges whose faces fail OpenFOAM's face-pyramid
// check (OpenFOAM restores them), face and point zones, processor patches, meshes in time
// directories.

#include "vela/utilities/combine_patch_faces.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_cutter.hpp"
#include "mesh_quality.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "combinePatchFaces";

double dotV(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 crossV(const Vec3& a, const Vec3& b) {
    return Vec3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
double magV(const Vec3& v) { return std::sqrt(dotV(v, v)); }
Vec3 scaled(const Vec3& v, double s) {
    return Vec3{static_cast<scalar>(v.x * s), static_cast<scalar>(v.y * s), static_cast<scalar>(v.z * s)};
}
Vec3 divided(const Vec3& v, double s) {
    return Vec3{static_cast<scalar>(v.x / s), static_cast<scalar>(v.y / s), static_cast<scalar>(v.z / s)};
}
// vector::normalised (zero below ROOTVSMALL).
Vec3 normalisedV(const Vec3& v) {
    const double s = magV(v);
    return s < 1e-150 ? Vec3{0, 0, 0} : divided(v, s);
}

std::string num(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

// face::areaNormal and face::centre of a vertex list.
Vec3 faceAreaNormal(const std::vector<Vec3>& p, const std::vector<label>& f) {
    auto tri = [](const Vec3& a, const Vec3& b, const Vec3& c) { return scaled(crossV(b - a, c - a), 0.5); };
    const std::size_t n = f.size();
    if (n == 3)
        return tri(p[static_cast<std::size_t>(f[0])], p[static_cast<std::size_t>(f[1])],
                   p[static_cast<std::size_t>(f[2])]);
    Vec3 c{0, 0, 0};
    for (label v : f) c += p[static_cast<std::size_t>(v)];
    c = divided(c, static_cast<double>(n));
    Vec3 s{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i)
        s += tri(p[static_cast<std::size_t>(f[i])], p[static_cast<std::size_t>(f[(i + 1) % n])], c);
    return s;
}

Vec3 faceCentre(const std::vector<Vec3>& p, const std::vector<label>& f) {
    const std::size_t n = f.size();
    if (n == 3) {
        const Vec3 s =
            p[static_cast<std::size_t>(f[0])] + p[static_cast<std::size_t>(f[1])] + p[static_cast<std::size_t>(f[2])];
        return scaled(s, 1.0 / 3.0);
    }
    Vec3 c{0, 0, 0};
    for (label v : f) c += p[static_cast<std::size_t>(v)];
    c = divided(c, static_cast<double>(n));
    Vec3 sumN{0, 0, 0}, sumNc{0, 0, 0};
    double sumA = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& a = p[static_cast<std::size_t>(f[i])];
        const Vec3& b = p[static_cast<std::size_t>(f[(i + 1) % n])];
        const Vec3 ttc = a + b + c;
        const Vec3 nn = crossV(b - a, c - a);
        const double an = magV(nn);
        sumN += nn;
        sumA += an;
        sumNc += scaled(ttc, an);
    }
    (void)sumN;
    if (sumA > 1e-300) return divided(sumNc, 3.0 * sumA);
    return c;
}

// indirectPrimitivePatch::edgeLoops + combineFaces::getOutsideFace: the
// boundary edges of the faces walked from the start of the first boundary
// edge (first face, first such edge) in that face's direction. False when
// the faces do not form one manifold loop.
bool outsideFace(const PolyMesh& m, const std::vector<label>& setFaces, std::vector<label>& loop) {
    std::map<std::pair<label, label>, int> count;
    for (label f : setFaces) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (a > b) std::swap(a, b);
            ++count[{a, b}];
        }
    }
    std::map<label, std::vector<label>> next;
    std::size_t nBoundary = 0;
    label start = -1, second = -1;
    for (label f : setFaces) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            const label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (count[{std::min(a, b), std::max(a, b)}] != 1) continue;
            next[a].push_back(b);
            ++nBoundary;
            if (start < 0) {
                start = a;
                second = b;
            }
        }
    }
    if (start < 0) return false;
    for (const auto& [p, nb] : next)
        if (nb.size() != 1) return false;
    loop.assign(1, start);
    label cur = second;
    while (cur != start) {
        if (loop.size() > nBoundary) return false;
        loop.push_back(cur);
        const auto it = next.find(cur);
        if (it == next.end()) return false;
        cur = it->second[0];
    }
    return loop.size() == nBoundary;
}

// combineFaces::convexFace.
bool convexFace(double minConcaveCos, const std::vector<Vec3>& pts, const std::vector<label>& f) {
    const Vec3 areaNorm = faceAreaNormal(pts, f);
    const double kSmall = 1e-15, kVSmall = 1e-300;
    const std::size_t n = f.size();
    Vec3 ePrev = pts[static_cast<std::size_t>(f[0])] - pts[static_cast<std::size_t>(f[n - 1])];
    double magEPrev = magV(ePrev);
    ePrev = divided(ePrev, magEPrev + kVSmall);
    for (std::size_t i = 0; i < n; ++i) {
        Vec3 e10 = pts[static_cast<std::size_t>(f[(i + 1) % n])] - pts[static_cast<std::size_t>(f[i])];
        const double magE10 = magV(e10);
        e10 = divided(e10, magE10 + kVSmall);
        if (magEPrev > kSmall && magE10 > kSmall) {
            if (dotV(crossV(ePrev, e10), areaNorm) < 0 && dotV(ePrev, e10) < minConcaveCos) return false;
        }
        ePrev = e10;
        magEPrev = magE10;
    }
    return true;
}

bool isConstraint(const std::string& t) {
    static const std::set<std::string> c = {"empty",
                                            "symmetry",
                                            "symmetryPlane",
                                            "wedge",
                                            "cyclic",
                                            "cyclicAMI",
                                            "cyclicACMI",
                                            "cyclicSlip",
                                            "processor",
                                            "processorCyclic",
                                            "nonuniformTransformCyclic",
                                            "cyclicPeriodicAMI"};
    return c.count(t) > 0;
}

std::vector<TopoFace> topoFaces(const PolyMesh& m) {
    std::vector<label> facePatch(static_cast<std::size_t>(m.nFaces()), -1);
    for (std::size_t p = 0; p < m.patches.size(); ++p)
        for (label i = 0; i < m.patches[p].size; ++i)
            facePatch[static_cast<std::size_t>(m.patches[p].start + i)] = static_cast<label>(p);
    std::vector<TopoFace> tf(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) {
        TopoFace& t = tf[static_cast<std::size_t>(f)];
        t.v.assign(m.face(f), m.face(f) + m.faceSize(f));
        t.own = m.owner[static_cast<std::size_t>(f)];
        t.nei = f < m.nInternalFaces() ? m.neighbour[static_cast<std::size_t>(f)] : -1;
        t.patch = facePatch[static_cast<std::size_t>(f)];
        t.master = f;
    }
    return tf;
}

// combineFaces::getMergeSets(featureCos, minConcaveCos, false).
std::vector<std::vector<label>> mergeSets(const PolyMesh& mesh, double featureCos, double concaveCos) {
    const label nInt = mesh.nInternalFaces();
    std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
        for (label i = 0; i < mesh.patches[pi].size; ++i)
            facePatch[static_cast<std::size_t>(mesh.patches[pi].start + i)] = static_cast<label>(pi);
    std::vector<label> inserted;
    {
        std::vector<char> seen(static_cast<std::size_t>(mesh.nCells), 0);
        for (const Patch& pt : mesh.patches)
            for (label i = 0; i < pt.size; ++i) {
                const label c = mesh.owner[static_cast<std::size_t>(pt.start + i)];
                if (!seen[static_cast<std::size_t>(c)]) {
                    seen[static_cast<std::size_t>(c)] = 1;
                    inserted.push_back(c);
                }
            }
    }
    const std::vector<label> boundaryCells = labelHashSetOrder(inserted, mesh.nFaces() - nInt);
    const MeshGeometry g = computeGeometry(mesh);
    const auto cells = quality::cellFaces(mesh);
    const auto edgeNo = cutter::foamEdgeNumbers(mesh);
    std::vector<std::vector<label>> allSets;
    for (label c : boundaryCells) {
        const auto& cF = cells[static_cast<std::size_t>(c)];
        std::vector<label> edgeIns;
        std::map<label, std::vector<label>> edgeFaces;  // edge -> cell faces, ascending
        std::vector<label> sortedF(cF.begin(), cF.end());
        std::sort(sortedF.begin(), sortedF.end());
        for (label f : cF) {
            const label n = mesh.faceSize(f);
            for (label i = 0; i < n; ++i)
                edgeIns.push_back(edgeNo.at(cutter::edgeKey(mesh.face(f)[i], mesh.face(f)[(i + 1) % n])));
        }
        for (label f : sortedF) {
            const label n = mesh.faceSize(f);
            for (label i = 0; i < n; ++i) {
                auto& ef = edgeFaces[edgeNo.at(cutter::edgeKey(mesh.face(f)[i], mesh.face(f)[(i + 1) % n]))];
                if (ef.empty() || ef.back() != f) ef.push_back(f);
            }
        }
        {
            std::set<label> s2;
            std::vector<label> u;
            for (label e : edgeIns)
                if (s2.insert(e).second) u.push_back(e);
            edgeIns = std::move(u);
        }
        const std::vector<label> cEdges = labelHashSetOrder(edgeIns, 128);
        std::vector<label> regionKeys;
        std::map<label, label> faceRegion;
        for (label e : cEdges) {
            const auto& ef = edgeFaces.at(e);
            if (ef.size() != 2) io::refuse(kTool, "a cell edge that is not on exactly two of its faces");
            const label f0 = ef[0], f1 = ef[1];
            const label p0 = facePatch[static_cast<std::size_t>(f0)], p1 = facePatch[static_cast<std::size_t>(f1)];
            if (p0 == -1 || p1 == -1) continue;
            if (isConstraint(mesh.patches[static_cast<std::size_t>(p0)].type) ||
                isConstraint(mesh.patches[static_cast<std::size_t>(p1)].type))
                continue;
            if (p0 != p1) continue;
            if (dotV(normalisedV(g.faceAreas[static_cast<std::size_t>(f0)]),
                     normalisedV(g.faceAreas[static_cast<std::size_t>(f1)])) <= featureCos)
                continue;
            const auto i0 = faceRegion.find(f0), i1 = faceRegion.find(f1);
            const label r0 = i0 == faceRegion.end() ? -1 : i0->second;
            const label r1 = i1 == faceRegion.end() ? -1 : i1->second;
            auto insert = [&](label f, label r) {
                faceRegion[f] = r;
                regionKeys.push_back(f);
            };
            if (r0 == -1) {
                if (r1 == -1) {
                    const label use = static_cast<label>(faceRegion.size());
                    insert(f0, use);
                    insert(f1, use);
                } else {
                    insert(f0, r1);
                }
            } else if (r1 == -1) {
                insert(f1, r0);
            } else if (r0 != r1) {
                const label use = std::min(r0, r1), freeR = std::max(r0, r1);
                for (auto& kv : faceRegion)
                    if (kv.second == freeR) kv.second = use;
            }
        }
        if (faceRegion.empty()) continue;
        if (faceRegion.size() > 1) {
            bool valid = true;
            for (label f : cF) {
                if (faceRegion.count(f)) continue;
                std::vector<label> nbrFaces;
                std::set<label> nbrRegions;
                const label n = mesh.faceSize(f);
                for (label i = 0; i < n; ++i) {
                    const auto& ef =
                        edgeFaces.at(edgeNo.at(cutter::edgeKey(mesh.face(f)[i], mesh.face(f)[(i + 1) % n])));
                    const label other = ef[0] == f ? ef[1] : ef[0];
                    const auto it = faceRegion.find(other);
                    if (it != faceRegion.end())
                        nbrRegions.insert(it->second);
                    else if (std::find(nbrFaces.begin(), nbrFaces.end(), other) == nbrFaces.end())
                        nbrFaces.push_back(other);
                }
                if (nbrFaces.size() + nbrRegions.size() < 3) {
                    valid = false;
                    break;
                }
            }
            if (!valid) continue;
        }
        const std::vector<label> faceOrder = labelHashSetOrder(regionKeys, static_cast<label>(cF.size()));
        std::map<label, std::vector<label>> regionToFaces;
        std::vector<label> regionIns;
        for (label f : faceOrder) {
            const label r = faceRegion.at(f);
            auto& v = regionToFaces[r];
            if (v.empty()) regionIns.push_back(r);
            v.push_back(f);
        }
        for (label r : labelHashSetOrder(regionIns, static_cast<label>(faceRegion.size()))) {
            const auto& setFaces = regionToFaces.at(r);
            std::vector<label> loop;
            if (!outsideFace(mesh, setFaces, loop)) continue;
            if (!convexFace(concaveCos, mesh.points, loop)) continue;
            allSets.push_back(setFaces);
        }
    }
    return allSets;
}

}  // namespace

int runCombinePatchFaces(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool noOverwrite = false;
    bool overwrite = false;
    double concaveAngle = 30;
    std::vector<std::string> positional;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-concaveAngle" && i + 1 < argv.size()) {
                concaveAngle = std::stod(argv[++i]);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela combinePatchFaces [-case <dir>] [-overwrite] [-noOverwrite] [-concaveAngle <deg>] "
                       "<featureAngle>\n"
                       "Combines the faces of a cell on the same patch, as OpenFOAM's combinePatchFaces does.\n";
                return 0;
            } else if (s.size() > 1 && s[0] == '-' &&
                       !(std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.')) {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                positional.push_back(s);
            }
        }
        if (positional.size() != 1)
            throw std::runtime_error("expected 1 argument (featureAngle), found " + std::to_string(positional.size()));
        const double featureAngle = std::stod(positional[0]);
        const double pi = 3.14159265358979323846;
        const double minCos = std::cos(featureAngle * pi / 180.0);
        const double concaveSin = std::sin(concaveAngle * pi / 180.0);

        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const StartTime startT = startTimeOf(control, caseDir);
        const std::string startName = startT.name;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / "polyMesh" / "points", ec) || fs::exists(e.path() / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "nonConformalCyclic")
                io::refuse(kTool, p.type + " patch " + p.name);
        // Cells are never added or removed, so cell zones carry over as they are.
        for (const auto* zl : {&extras.faceZones, &extras.pointZones})
            for (const io::Zone& z : *zl)
                if (!z.labels.empty())
                    io::refuse(kTool, "a mesh with non-empty face or point zones (zone " + z.name + ")");

        const int prec = wo.precision;
        std::cout << "Merging all faces of a cell\n    - which are on the same patch\n    - which make an angle < "
                  << num(featureAngle, prec) << " degrees\n      (cos:" << num(minCos, prec)
                  << ")\n    - even when resulting face becomes concave by more than " << num(concaveAngle, prec)
                  << " degrees\n      (sin:" << num(concaveSin, prec) << ")\n\n";

        // mergePatchFaces
        const std::vector<std::vector<label>> sets = mergeSets(mesh, minCos, concaveSin);
        std::cout << "Merging " << sets.size() << " sets of faces.\n";
        label nChanged = static_cast<label>(sets.size());
        if (!sets.empty()) {
            std::vector<TopoFace> faces = topoFaces(mesh);
            std::vector<label> nPointFaces(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (label f = 0; f < mesh.nFaces(); ++f)
                for (label i = 0; i < mesh.faceSize(f); ++i) ++nPointFaces[static_cast<std::size_t>(mesh.face(f)[i])];
            std::vector<label> masters;
            for (const auto& setFaces : sets) {
                std::vector<label> loop;
                outsideFace(mesh, setFaces, loop);
                masters.push_back(setFaces[0]);
                faces[static_cast<std::size_t>(setFaces[0])].v = loop;
                for (std::size_t i = 1; i < setFaces.size(); ++i)
                    faces[static_cast<std::size_t>(setFaces[i])].removed = true;
                for (label f : setFaces)
                    for (label i = 0; i < mesh.faceSize(f); ++i)
                        --nPointFaces[static_cast<std::size_t>(mesh.face(f)[i])];
                for (label p : loop) ++nPointFaces[static_cast<std::size_t>(p)];
            }
            std::vector<char> pointRemoved(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (std::size_t p = 0; p < pointRemoved.size(); ++p)
                if (nPointFaces[p] == 0) pointRemoved[p] = 1;
            const TopoResult r =
                changeMesh(mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), pointRemoved);
            mesh = r.mesh;
            // primitiveMesh::checkFacePyramids(false, -SMALL): OpenFOAM
            // restores the sets whose master face fails it.
            const MeshGeometry g = computeGeometry(mesh);
            label nError = 0;
            for (label mf : masters) {
                const label f = r.reverseFaceMap[static_cast<std::size_t>(mf)];
                const std::vector<label> fv(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                const Vec3 c = g.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                const double vol = dotV(faceAreaNormal(mesh.points, fv), c - faceCentre(mesh.points, fv)) / 3.0;
                if (vol > 1e-15) ++nError;
            }
            if (nError > 0)
                io::refuse(kTool, std::to_string(nError) +
                                      " merged faces failing the face-pyramid check (OpenFOAM restores them)");
            std::cout << "Detected 0 error faces on boundaries that have been merged. These will be restored to "
                         "their original faces.\n";
        } else {
            std::cout << "No faces merged ...\n";
        }

        // mergeEdges (removePoints)
        std::cout << "Merging all points on surface that\n- are used by only two boundary faces and\n- make an angle "
                     "with a cosine of more than "
                  << num(minCos, prec) << ".\n\n";
        {
            const auto idx = cutter::foamEdgeNumbers(mesh);
            std::vector<std::pair<label, label>> edges(idx.size());
            for (const auto& [k, e] : idx)
                edges[static_cast<std::size_t>(e)] = {static_cast<label>(k >> 32), static_cast<label>(k & 0xffffffffu)};
            const std::size_t nP = static_cast<std::size_t>(mesh.nPoints());
            std::vector<label> e0(nP, -1), e1(nP, -1);
            for (std::size_t e = 0; e < edges.size(); ++e)
                for (label p : {edges[e].first, edges[e].second}) {
                    const std::size_t q = static_cast<std::size_t>(p);
                    if (e0[q] == -2) continue;
                    if (e0[q] == -1)
                        e0[q] = static_cast<label>(e);
                    else if (e1[q] == -1)
                        e1[q] = static_cast<label>(e);
                    else
                        e0[q] = e1[q] = -2;
                }
            std::vector<char> canDelete(nP, 0);
            for (std::size_t p = 0; p < nP; ++p) {
                if (e0[p] >= 0 && e1[p] >= 0) {
                    const auto& ea = edges[static_cast<std::size_t>(e0[p])];
                    const auto& eb = edges[static_cast<std::size_t>(e1[p])];
                    label common = -1;
                    if (ea.first == eb.first || ea.first == eb.second)
                        common = ea.first;
                    else
                        common = ea.second;
                    const label vl = ea.first == common ? ea.second : ea.first;
                    const label vr = eb.first == common ? eb.second : eb.first;
                    const Vec3 a = normalisedV(mesh.points[static_cast<std::size_t>(common)] -
                                               mesh.points[static_cast<std::size_t>(vl)]);
                    const Vec3 b = normalisedV(mesh.points[static_cast<std::size_t>(vr)] -
                                               mesh.points[static_cast<std::size_t>(common)]);
                    if (dotV(a, b) > minCos) canDelete[p] = 1;
                } else if (e0[p] == -1) {
                    canDelete[p] = 1;
                }
            }
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const label n = mesh.faceSize(f);
                label nc = 0;
                for (label i = 0; i < n; ++i) nc += canDelete[static_cast<std::size_t>(mesh.face(f)[i])] ? 1 : 0;
                if (n - nc < 3)
                    for (label i = 0; i < n && nc > 0; ++i)
                        if (canDelete[static_cast<std::size_t>(mesh.face(f)[i])]) {
                            canDelete[static_cast<std::size_t>(mesh.face(f)[i])] = 0;
                            --nc;
                        }
            }
            const label nRemove = static_cast<label>(std::count(canDelete.begin(), canDelete.end(), 1));
            if (nRemove > 0) {
                std::cout << "Removing " << nRemove << " straight edge points ...\n";
                std::vector<TopoFace> faces = topoFaces(mesh);
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    std::vector<label> nv;
                    for (label i = 0; i < mesh.faceSize(f); ++i)
                        if (!canDelete[static_cast<std::size_t>(mesh.face(f)[i])]) nv.push_back(mesh.face(f)[i]);
                    faces[static_cast<std::size_t>(f)].v = std::move(nv);
                }
                const TopoResult r =
                    changeMesh(mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), canDelete);
                mesh = r.mesh;
            } else {
                std::cout << "No straight edges simplified and no points removed ...\n";
            }
            nChanged += nRemove;
        }

        if (nChanged > 0) {
            const std::string outTime = overwrite ? startName : io::timeName(startT.value + control.deltaT, control);
            fs::path outDir;
            std::string location;
            if (overwrite) {
                outDir = pmDir;
                location = "constant/polyMesh";
            } else {
                outDir = root / outTime / "polyMesh";
                location = outTime + "/polyMesh";
            }
            std::cout << "Writing morphed mesh to time " << outTime << "\n";
            io::MeshExtras ox = extras;
            // Patches are written back in their polyPatch::write form.
            const bool overset = oversetLoaded(io::readDictionary((root / "system" / "controlDict").string()));
            for (std::size_t p = 0; p < mesh.patches.size() && p < ox.patches.size(); ++p) {
                io::Dictionary d = ox.patches[p].dict;
                d.setText("type", mesh.patches[p].type);
                ox.patches[p] = patchEntry(mesh.patches[p].name, d, kTool, overset);
            }
            io::writePolyMesh(mesh, outDir.string(), wo, &ox, location);
            if (ox.cellZones.empty())
                io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (ox.faceZones.empty())
                io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (ox.pointZones.empty())
                io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
            fs::remove_all(outDir / "sets", ec);
            for (const char* n : {"pointProcAddressing", "faceProcAddressing", "cellProcAddressing",
                                  "boundaryProcAddressing", "procAddressing"}) {
                fs::remove(outDir / n, ec);
                fs::remove(outDir / (std::string(n) + ".gz"), ec);
            }
        } else {
            std::cout << "Mesh unchanged.\n";
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela combinePatchFaces):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
