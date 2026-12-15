// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// ensightWrite: EnSight Gold files (ascii or C binary) laid out as OpenFOAM
// v1912 writes them.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <ostream>
#include <stdexcept>
#include <tuple>

#include "cell_shapes.hpp"
#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

// One EnSight file: strings, integers and floats in ascii or C binary.
class EnsightFile {
public:
    EnsightFile(const fs::path& path, bool binary) : os_(path, std::ios::binary), binary_(binary) {
        if (!os_) throw std::runtime_error("cannot write " + path.string());
    }
    void str(const std::string& s) {
        if (binary_) {
            char buf[80] = {};
            std::memcpy(buf, s.data(), std::min<std::size_t>(s.size(), 79));
            os_.write(buf, 80);
        } else {
            os_ << s << "\n";
        }
    }
    void integer(long long n) {
        if (binary_) {
            const std::int32_t v = static_cast<std::int32_t>(n);
            os_.write(reinterpret_cast<const char*>(&v), 4);
        } else {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%10lld\n", n);
            os_ << buf;
        }
    }
    // One element's (or face's) point numbers on a line.
    void line(const std::vector<label>& v) {
        if (binary_) {
            for (label x : v) {
                const std::int32_t i = static_cast<std::int32_t>(x);
                os_.write(reinterpret_cast<const char*>(&i), 4);
            }
            return;
        }
        char buf[32];
        for (label x : v) {
            std::snprintf(buf, sizeof(buf), "%10lld", static_cast<long long>(x));
            os_ << buf;
        }
        os_ << "\n";
    }
    void value(double x) {
        if (binary_) {
            const float f = static_cast<float>(x);
            os_.write(reinterpret_cast<const char*>(&f), 4);
        } else {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%12.5e\n", static_cast<double>(static_cast<float>(x)));
            os_ << buf;
        }
    }

private:
    std::ofstream os_;
    bool binary_;
};

// Decomposed runs: every processor's lists one after the other, in rank order.
std::vector<std::vector<label>> gatherLists(const std::vector<std::vector<label>>& local) {
    std::vector<label> sizes, flat;
    for (const std::vector<label>& v : local) {
        sizes.push_back(static_cast<label>(v.size()));
        flat.insert(flat.end(), v.begin(), v.end());
    }
    sizes = parallel::allGathervOf(sizes);
    flat = parallel::allGathervOf(flat);
    std::vector<std::vector<label>> all(sizes.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        all[i].assign(flat.begin() + static_cast<std::ptrdiff_t>(k),
                      flat.begin() + static_cast<std::ptrdiff_t>(k + static_cast<std::size_t>(sizes[i])));
        k += static_cast<std::size_t>(sizes[i]);
    }
    return all;
}

// Decomposed runs: the processors' points merged as OpenFOAM v1912 writes
// them: those of processor 0, then those of each next processor that no
// lower processor has (points on processor patches are matched by their
// coordinates, which decomposePar copies exactly). Returns the merged points
// and sets `map` to this processor's local-to-merged numbers. Collective.
std::vector<Vec3> mergePoints(const std::vector<Vec3>& local, const std::vector<std::uint8_t>& shared,
                              std::vector<label>& map) {
    std::vector<int> counts;
    const std::vector<Vec3> all = parallel::allGathervOf(local, &counts);
    const std::vector<std::uint8_t> flags = parallel::allGathervOf(shared);
    using Key = std::tuple<scalar, scalar, scalar>;
    std::map<Key, label> seen;
    std::vector<Vec3> merged;
    std::size_t i = 0;
    for (int r = 0; r < static_cast<int>(counts.size()); ++r) {
        for (int k = 0; k < counts[static_cast<std::size_t>(r)]; ++k, ++i) {
            label g = -1;
            if (flags[i]) {
                const Key key{all[i].x, all[i].y, all[i].z};
                const auto it = seen.find(key);
                if (it != seen.end()) {
                    g = it->second;
                } else {
                    g = static_cast<label>(merged.size());
                    seen.emplace(key, g);
                    merged.push_back(all[i]);
                }
            } else {
                g = static_cast<label>(merged.size());
                merged.push_back(all[i]);
            }
            if (r == parallel::myRank()) map.push_back(g);
        }
    }
    return merged;
}

const char* cellTypeName(int k) {
    static const char* names[] = {"tetra4", "pyramid5", "penta6", "hexa8"};
    return names[k];
}

}  // namespace

EnsightWrite::EnsightWrite(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    for (const char* k : {"selection", "faceZones", "consider"}) {
        if (dict.found(k)) io::refuse("functionObjects", dict.path() + ": ensightWrite " + k);
    }
    nodeValues_ = dict.getOrDefault<bool>("nodeValues", false);
    if (nodeValues_ && parallel::nRanks() > 1)
        io::refuse("functionObjects", dict.path() + ": ensightWrite nodeValues in a decomposed run");
    if (!dict.getOrDefault<bool>("collateTimes", true))
        io::refuse("functionObjects", dict.path() + ": ensightWrite collateTimes false");
    // Names or regular expressions (OpenFOAM wordRes).
    fields_ = dict.get<std::vector<std::string>>("fields");
    std::string format = host.caseRef().control().writeFormat;
    dict.readIfPresent("format", format);
    if (format != "ascii" && format != "binary") {
        throw std::runtime_error(dict.path() + ": ensightWrite format " + format + " (ascii or binary)");
    }
    binary_ = format == "binary";
    width_ = dict.getOrDefault<int>("width", 8);

    const PolyMesh& mesh = host.polyMesh();
    std::vector<label> patches;
    if (!dict.getOrDefault<bool>("noPatches", false)) {
        if (dict.found("patches")) {
            patches = selectPatches(dict.get<std::vector<std::string>>("patches"));
            std::sort(patches.begin(), patches.end());
        } else {
            for (std::size_t i = 0; i < mesh.patches.size(); ++i) patches.push_back(static_cast<label>(i));
        }
    }
    patches.erase(std::remove_if(patches.begin(), patches.end(),
                                 [&](label i) {
                                     const std::string& t = mesh.patches[static_cast<std::size_t>(i)].type;
                                     return t == "empty" || t == "processor";
                                 }),
                  patches.end());

    // Cells by shape, in cell order; polyhedra by their outward faces.
    const std::vector<std::vector<label>> cellFaces = shapes::cellFaces(mesh);
    std::vector<label> pts;
    for (label c = 0; c < mesh.nCells; ++c) {
        const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
        const shapes::Kind k = shapes::shape(mesh, c, cf, pts);
        if (k == shapes::Kind::poly || std::find(pts.begin(), pts.end(), label(-1)) != pts.end()) {
            polyCells_.push_back(c);
            std::vector<std::vector<label>> faces;
            for (label f : cf) faces.push_back(shapes::orientedFace(mesh, f, c, false));
            polyFaces_.push_back(std::move(faces));
            continue;
        }
        const int b = k == shapes::Kind::tet ? 0 : k == shapes::Kind::pyramid ? 1 : k == shapes::Kind::prism ? 2 : 3;
        if (k == shapes::Kind::prism) {  // EnSight's penta6: base normal towards the top
            std::swap(pts[1], pts[2]);
            std::swap(pts[4], pts[5]);
        }
        cells_[b].push_back(c);
        cellPoints_[b].push_back(pts);
    }

    // Patch parts: local points in order of first appearance; faces by size.
    const auto& pl = host.context().patches();
    const label nIntFv = host.context().nInternalFaces();
    for (label pi : patches) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
        PatchPart part;
        part.name = p.name;
        part.fvStart = pl[static_cast<std::size_t>(pi)].start - nIntFv;
        std::map<label, label> local;
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            std::vector<label> v;
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                auto [it, added] = local.emplace(mesh.face(f)[i], static_cast<label>(part.points.size()));
                if (added) part.points.push_back(mesh.face(f)[i]);
                v.push_back(it->second);
            }
            const int b = v.size() == 3 ? 0 : v.size() == 4 ? 1 : 2;
            part.faces[b].push_back(k);
            part.facePoints[b].push_back(std::move(v));
        }
        parts_.push_back(std::move(part));
    }

    points_ = mesh.points;
    if (nodeValues_) cellPoint_ = std::make_unique<CellPointInterpolation>(mesh);
    for (PatchPart& part : parts_) {
        for (label g : part.points) part.coords.push_back(mesh.points[static_cast<std::size_t>(g)]);
    }
    if (parallel::nRanks() == 1) return;

    // Decomposed runs: the master writes the merged mesh; elements of each
    // type in rank order, point numbers merged.
    std::vector<std::uint8_t> procPoint(mesh.points.size(), 0);
    for (const Patch& p : mesh.patches) {
        if (p.type != "processor") continue;
        for (label f = p.start; f < p.start + p.size; ++f)
            for (label i = 0; i < mesh.faceSize(f); ++i) procPoint[static_cast<std::size_t>(mesh.face(f)[i])] = 1;
    }
    const auto renumber = [](std::vector<std::vector<label>>& lists, const std::vector<label>& map) {
        for (std::vector<label>& v : lists)
            for (label& x : v) x = map[static_cast<std::size_t>(x)];
    };
    std::vector<label> map;
    points_ = mergePoints(mesh.points, procPoint, map);
    for (int b = 0; b < 4; ++b) {
        renumber(cellPoints_[b], map);
        cellPoints_[b] = gatherLists(cellPoints_[b]);
    }
    // Polyhedra: face counts, then the faces.
    std::vector<std::vector<label>> counts(1), faces;
    for (auto& cellFacesList : polyFaces_) {
        counts[0].push_back(static_cast<label>(cellFacesList.size()));
        renumber(cellFacesList, map);
        for (const auto& f : cellFacesList) faces.push_back(f);
    }
    counts = gatherLists(counts);
    faces = gatherLists(faces);
    polyFaces_.clear();
    std::size_t k = 0;
    for (const std::vector<label>& c : counts) {
        for (label n : c) {
            polyFaces_.emplace_back(faces.begin() + static_cast<std::ptrdiff_t>(k),
                                    faces.begin() + static_cast<std::ptrdiff_t>(k + static_cast<std::size_t>(n)));
            k += static_cast<std::size_t>(n);
        }
    }
    for (PatchPart& part : parts_) {
        std::vector<std::uint8_t> shared;
        for (label g : part.points) shared.push_back(procPoint[static_cast<std::size_t>(g)]);
        std::vector<label> pmap;
        part.coords = mergePoints(part.coords, shared, pmap);
        for (int b = 0; b < 3; ++b) {
            renumber(part.facePoints[b], pmap);
            part.facePoints[b] = gatherLists(part.facePoints[b]);
        }
    }
}

void EnsightWrite::writeGeometry(const fs::path& file) const {
    EnsightFile os(file, binary_);
    if (binary_) os.str("C Binary");
    os.str("Ensight Geometry File");
    os.str("Written by VelaCFD");
    os.str("node id assign");
    os.str("element id assign");
    int partNo = 1;
    const auto coordinates = [&](const std::vector<Vec3>& pts) {
        os.str("coordinates");
        os.integer(static_cast<long long>(pts.size()));
        for (int d = 0; d < 3; ++d)
            for (const Vec3& x : pts) os.value(static_cast<double>(d == 0 ? x.x : d == 1 ? x.y : x.z));
    };
    const auto oneBased = [](std::vector<label> v) {
        for (label& x : v) ++x;
        return v;
    };
    // Internal mesh.
    os.str("part");
    os.integer(partNo++);
    os.str("internalMesh");
    coordinates(points_);
    for (int b = 0; b < 4; ++b) {
        if (cellPoints_[b].empty()) continue;
        os.str(cellTypeName(b));
        os.integer(static_cast<long long>(cellPoints_[b].size()));
        for (const std::vector<label>& v : cellPoints_[b]) os.line(oneBased(v));
    }
    if (!polyFaces_.empty()) {
        os.str("nfaced");
        os.integer(static_cast<long long>(polyFaces_.size()));
        for (const auto& faces : polyFaces_) os.integer(static_cast<long long>(faces.size()));
        for (const auto& faces : polyFaces_)
            for (const auto& f : faces) os.integer(static_cast<long long>(f.size()));
        for (const auto& faces : polyFaces_)
            for (const auto& f : faces) os.line(oneBased(f));
    }
    // Patches.
    static const char* faceTypes[] = {"tria3", "quad4", "nsided"};
    for (const PatchPart& part : parts_) {
        os.str("part");
        os.integer(partNo++);
        os.str(part.name);
        coordinates(part.coords);
        for (int b = 0; b < 3; ++b) {
            if (part.facePoints[b].empty()) continue;
            os.str(faceTypes[b]);
            os.integer(static_cast<long long>(part.facePoints[b].size()));
            if (b == 2)
                for (const auto& v : part.facePoints[b]) os.integer(static_cast<long long>(v.size()));
            for (const auto& v : part.facePoints[b]) os.line(oneBased(v));
        }
    }
}

void EnsightWrite::write() {
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_;
    fs::path casePath = fs::absolute(host_.caseRef().dir()).lexically_normal();
    if (casePath.filename().empty()) casePath = casePath.parent_path();
    const std::string caseName = casePath.filename().string();
    char idx[32];
    std::snprintf(idx, sizeof(idx), "%0*lld", width_, host_.timeIndex());
    const std::string tdir = idx;
    const bool master = parallel::master();
    if (master) fs::create_directories(dir / "data" / tdir);

    // Fields: scalars, then vectors, each sorted by name.
    std::vector<std::string> scalars, vectors;
    selectVolFields(fields_, scalars, vectors, "ensightWrite");
    if (log_) {
        host_.log() << "ensightWrite " << name_ << " write: (";
        for (const std::string& f : scalars) host_.log() << " " << f;
        for (const std::string& f : vectors) host_.log() << " " << f;
        host_.log() << " )\n";
    }

    if (geometryDir_.empty()) {
        geometryDir_ = tdir;
        if (master) writeGeometry(dir / "data" / tdir / "geometry");
    }

    const auto writeField = [&](const std::string& f, int nc) {
        std::vector<scalar> sc, sb;
        std::vector<Vec3> vc, vb;
        if (nc == 1) {
            sc = scalarField(f)->internalToHost();
            sb = scalarField(f)->boundaryToHost();
        } else {
            vc = vectorField(f)->internalToHost();
            vb = vectorField(f)->boundaryToHost();
        }
        const auto comp = [&](bool cell, std::size_t i, int d) -> double {
            if (nc == 1) return static_cast<double>(cell ? sc[i] : sb[i]);
            const Vec3& v = cell ? vc[i] : vb[i];
            return static_cast<double>(d == 0 ? v.x : d == 1 ? v.y : v.z);
        };
        // Values of each part and element type, component by component,
        // gathered over the processors in rank order (collective).
        const auto values = [&](bool cell, const std::vector<label>& ids, label shift, int d) {
            std::vector<scalar> v;
            v.reserve(ids.size());
            for (label i : ids) v.push_back(static_cast<scalar>(comp(cell, static_cast<std::size_t>(shift + i), d)));
            return parallel::nRanks() > 1 ? parallel::allGatherv(v) : v;
        };
        std::vector<std::vector<scalar>> blocks;  // in file order
        if (nodeValues_) {
            // Point values (volPointInterpolation): the internal part at
            // every mesh point, each patch part at its points.
            std::vector<scalar> ps;
            std::vector<Vec3> pv;
            if (nc == 1)
                ps = cellPoint_->pointValues(*scalarField(f));
            else
                pv = cellPoint_->pointValues(*vectorField(f));
            const auto pointComp = [&](std::size_t i, int d) -> scalar {
                if (nc == 1) return ps[i];
                return d == 0 ? pv[i].x : d == 1 ? pv[i].y : pv[i].z;
            };
            for (int d = 0; d < nc; ++d) {
                std::vector<scalar> v(points_.size());
                for (std::size_t i = 0; i < v.size(); ++i) v[i] = pointComp(i, d);
                blocks.push_back(std::move(v));
            }
            for (const PatchPart& part : parts_)
                for (int d = 0; d < nc; ++d) {
                    std::vector<scalar> v;
                    v.reserve(part.points.size());
                    for (label g : part.points) v.push_back(pointComp(static_cast<std::size_t>(g), d));
                    blocks.push_back(std::move(v));
                }
        } else {
            for (int b = 0; b < 5; ++b) {
                if ((b < 4 ? cellPoints_[b].empty() : polyFaces_.empty())) continue;
                for (int d = 0; d < nc; ++d) blocks.push_back(values(true, b < 4 ? cells_[b] : polyCells_, 0, d));
            }
            for (const PatchPart& part : parts_)
                for (int b = 0; b < 3; ++b) {
                    if (part.facePoints[b].empty()) continue;
                    for (int d = 0; d < nc; ++d) blocks.push_back(values(false, part.faces[b], part.fvStart, d));
                }
        }
        if (!master) return;
        EnsightFile os(dir / "data" / tdir / f, binary_);
        os.str(tdir + "/" + f + (nc == 1 ? " <scalar>" : " <vector>"));
        std::size_t next = 0;
        const auto put = [&]() {
            for (int d = 0; d < nc; ++d)
                for (scalar x : blocks[next++]) os.value(static_cast<double>(x));
        };
        int partNo = 1;
        if (nodeValues_) {
            for (std::size_t k = 0; k <= parts_.size(); ++k) {
                os.str("part");
                os.integer(partNo++);
                os.str("coordinates");
                put();
            }
            return;
        }
        os.str("part");
        os.integer(partNo++);
        for (int b = 0; b < 5; ++b) {
            if ((b < 4 ? cellPoints_[b].empty() : polyFaces_.empty())) continue;
            os.str(b < 4 ? cellTypeName(b) : "nfaced");
            put();
        }
        static const char* faceTypes[] = {"tria3", "quad4", "nsided"};
        for (const PatchPart& part : parts_) {
            os.str("part");
            os.integer(partNo++);
            for (int b = 0; b < 3; ++b) {
                if (part.facePoints[b].empty()) continue;
                os.str(faceTypes[b]);
                put();
            }
        }
    };
    for (const std::string& f : scalars) writeField(f, 1);
    for (const std::string& f : vectors) writeField(f, 3);
    if (!master) return;
    {
        std::ofstream os(dir / "data" / tdir / "time");
        os << "#  index  time\n" << tdir << " " << host_.timeName() << "\n";
    }

    // The case file, for every time written so far.
    if (times_.empty() || times_.back().first != host_.timeIndex())
        times_.emplace_back(host_.timeIndex(), host_.time());
    for (const std::string& f : scalars) variables_[f] = 1;
    for (const std::string& f : vectors) variables_[f] = 3;
    std::ofstream os(dir / (caseName + ".case"));
    const std::string stars(static_cast<std::size_t>(width_), '*');
    os << "FORMAT\ntype: ensight gold\n\nGEOMETRY\n";
    if (times_.size() == 1)
        os << "model: 1        data/" << stars << "/geometry\n";
    else
        os << "model:          data/" << geometryDir_ << "/geometry\n";
    os << "\nVARIABLE\n";
    char buf[256];
    for (const auto& [f, nc] : variables_) {
        std::snprintf(buf, sizeof(buf), "%s per %s1  %-15s data/%s/%s\n", nc == 1 ? "scalar" : "vector",
                      nodeValues_ ? "node:    " : "element: ", f.c_str(), stars.c_str(), f.c_str());
        os << buf;
    }
    os << "\nTIME\ntime set:               1\nnumber of steps:        " << times_.size() << "\n";
    bool consecutive = times_.front().first == 0;
    for (std::size_t i = 1; i < times_.size(); ++i) consecutive &= times_[i].first == times_[i - 1].first + 1;
    if (consecutive) {
        os << "filename start number:  0\nfilename increment:     1\n";
    } else {
        os << "filename numbers:\n";
        for (std::size_t i = 0; i < times_.size(); ++i) {
            std::snprintf(buf, sizeof(buf), " %-12lld", times_[i].first);
            os << buf;
            if ((i + 1) % 6 == 0 || i + 1 == times_.size()) os << "\n";
        }
    }
    os << "time values:\n";
    for (std::size_t i = 0; i < times_.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%12.5e ", times_[i].second);
        os << buf;
        if ((i + 1) % 6 == 0 || i + 1 == times_.size()) os << "\n";
    }
    os << "# end\n";
}

}  // namespace vela::functionObjects
