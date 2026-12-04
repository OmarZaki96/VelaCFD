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

#include "cell_shapes.hpp"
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

const char* cellTypeName(int k) {
    static const char* names[] = {"tetra4", "pyramid5", "penta6", "hexa8"};
    return names[k];
}

}  // namespace

EnsightWrite::EnsightWrite(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::nRanks() > 1) io::refuse("functionObjects", dict.path() + ": ensightWrite in parallel runs");
    for (const char* k : {"selection", "faceZones", "consider"}) {
        if (dict.found(k)) io::refuse("functionObjects", dict.path() + ": ensightWrite " + k);
    }
    if (dict.getOrDefault<bool>("nodeValues", false))
        io::refuse("functionObjects", dict.path() + ": ensightWrite nodeValues (point data)");
    if (!dict.getOrDefault<bool>("collateTimes", true))
        io::refuse("functionObjects", dict.path() + ": ensightWrite collateTimes false");
    for (const std::string& f : dict.get<std::vector<std::string>>("fields")) {
        if (f.find_first_of(".*+?|()[]^$\\") != std::string::npos) {
            io::refuse("functionObjects",
                       dict.path() + ": ensightWrite field patterns (" + f + "); list the field names");
        }
        fields_.push_back(f);
    }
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
}

void EnsightWrite::writeGeometry(const fs::path& file) const {
    const PolyMesh& mesh = host_.polyMesh();
    EnsightFile os(file, binary_);
    if (binary_) os.str("C Binary");
    os.str("Ensight Geometry File");
    os.str("Written by VelaCFD");
    os.str("node id assign");
    os.str("element id assign");
    int partNo = 1;
    const auto coordinates = [&](const std::vector<label>* ids) {
        os.str("coordinates");
        const std::size_t n = ids ? ids->size() : mesh.points.size();
        os.integer(static_cast<long long>(n));
        for (int d = 0; d < 3; ++d) {
            for (std::size_t i = 0; i < n; ++i) {
                const Vec3& x = mesh.points[ids ? static_cast<std::size_t>((*ids)[i]) : i];
                os.value(static_cast<double>(d == 0 ? x.x : d == 1 ? x.y : x.z));
            }
        }
    };
    const auto oneBased = [](std::vector<label> v) {
        for (label& x : v) ++x;
        return v;
    };
    // Internal mesh.
    os.str("part");
    os.integer(partNo++);
    os.str("internalMesh");
    coordinates(nullptr);
    for (int b = 0; b < 4; ++b) {
        if (cells_[b].empty()) continue;
        os.str(cellTypeName(b));
        os.integer(static_cast<long long>(cells_[b].size()));
        for (const std::vector<label>& v : cellPoints_[b]) os.line(oneBased(v));
    }
    if (!polyCells_.empty()) {
        os.str("nfaced");
        os.integer(static_cast<long long>(polyCells_.size()));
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
        coordinates(&part.points);
        for (int b = 0; b < 3; ++b) {
            if (part.faces[b].empty()) continue;
            os.str(faceTypes[b]);
            os.integer(static_cast<long long>(part.faces[b].size()));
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
    fs::create_directories(dir / "data" / tdir);

    // Fields: scalars, then vectors, each sorted by name.
    std::vector<std::string> scalars, vectors;
    for (const std::string& f : fields_) {
        if (scalarField(f))
            scalars.push_back(f);
        else if (vectorField(f))
            vectors.push_back(f);
        else
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "ensightWrite: field " + f + " not found");
    }
    std::sort(scalars.begin(), scalars.end());
    std::sort(vectors.begin(), vectors.end());
    scalars.erase(std::unique(scalars.begin(), scalars.end()), scalars.end());
    vectors.erase(std::unique(vectors.begin(), vectors.end()), vectors.end());
    if (log_) {
        host_.log() << "ensightWrite " << name_ << " write: (";
        for (const std::string& f : scalars) host_.log() << " " << f;
        for (const std::string& f : vectors) host_.log() << " " << f;
        host_.log() << " )\n";
    }

    if (geometryDir_.empty()) {
        geometryDir_ = tdir;
        writeGeometry(dir / "data" / tdir / "geometry");
    }

    const auto writeField = [&](const std::string& f, int nc) {
        EnsightFile os(dir / "data" / tdir / f, binary_);
        os.str(tdir + "/" + f + (nc == 1 ? " <scalar>" : " <vector>"));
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
        int partNo = 1;
        os.str("part");
        os.integer(partNo++);
        for (int b = 0; b < 5; ++b) {
            const std::vector<label>& ids = b < 4 ? cells_[b] : polyCells_;
            if (ids.empty()) continue;
            os.str(b < 4 ? cellTypeName(b) : "nfaced");
            for (int d = 0; d < nc; ++d)
                for (label c : ids) os.value(comp(true, static_cast<std::size_t>(c), d));
        }
        static const char* faceTypes[] = {"tria3", "quad4", "nsided"};
        for (const PatchPart& part : parts_) {
            os.str("part");
            os.integer(partNo++);
            for (int b = 0; b < 3; ++b) {
                if (part.faces[b].empty()) continue;
                os.str(faceTypes[b]);
                for (int d = 0; d < nc; ++d)
                    for (label k : part.faces[b]) os.value(comp(false, static_cast<std::size_t>(part.fvStart + k), d));
            }
        }
    };
    for (const std::string& f : scalars) writeField(f, 1);
    for (const std::string& f : vectors) writeField(f, 3);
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
        std::snprintf(buf, sizeof(buf), "%s per element: 1  %-15s data/%s/%s\n", nc == 1 ? "scalar" : "vector",
                      f.c_str(), stars.c_str(), f.c_str());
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
