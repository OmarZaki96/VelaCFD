// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToFireMesh`: writes the case's polyMesh as an AVL/FIRE
// polyhedral mesh, as OpenFOAM v1912's foamToFireMesh (FIREMeshWriter)
// does: meshExport.fpmb (binary: int32 labels, double coordinates, strings
// with an int64 length) or meshExport.fpma with -ascii, in the current
// directory; with -case the name is meshExport-<case name>.
//
// Layout: the point count and the points (times -scale; a factor <= 0
// means 1), the face count and each face reversed (first point kept: FIRE
// normals point inwards) as " n p0 p1 ...", the cell count and each cell's
// faces (owner faces in face order, then neighbour faces) the same way;
// then the selections: every non-empty cellZone (type 2, its cells;
// renamed CEL_zone<i> when its name clashes) and every non-empty,
// non-processor patch as BND_<name> (type 3, its face range). ASCII
// numbers use 10 significant digits; blank lines follow each section and
// each patch, also empty ones.
//
// Refused: time selection options and meshes in time directories (v1912
// would write one file per changed mesh).
#include "vela/utilities/foam_to_fire_mesh.hpp"

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "foamToFireMesh";

class FireOut {
public:
    explicit FireOut(bool binary) : binary_(binary) {}
    void label1(long long v) {
        if (binary_) {
            const std::int32_t i = static_cast<std::int32_t>(v);
            out_.append(reinterpret_cast<const char*>(&i), sizeof i);
        } else {
            out_ += std::to_string(v);
        }
    }
    void labels(const std::vector<label>& v) {
        if (binary_) {
            label1(static_cast<long long>(v.size()));
            for (label x : v) label1(x);
        } else {
            out_ += ' ' + std::to_string(v.size());
            for (label x : v) out_ += ' ' + std::to_string(x);
            out_ += '\n';
        }
    }
    void range(label count, label start) {
        std::vector<label> v(static_cast<std::size_t>(count));
        for (label i = 0; i < count; ++i) v[static_cast<std::size_t>(i)] = start + i;
        labels(v);
    }
    void point(const Vec3& p) {
        if (binary_) {
            const double d[3] = {p.x, p.y, p.z};
            out_.append(reinterpret_cast<const char*>(d), sizeof d);
        } else {
            out_ += ' ' + num(p.x) + ' ' + num(p.y) + ' ' + num(p.z) + '\n';
        }
    }
    void str(const std::string& s) {
        if (binary_) {
            const std::int64_t n = static_cast<std::int64_t>(s.size());
            out_.append(reinterpret_cast<const char*>(&n), sizeof n);
            out_ += s;
        } else {
            out_ += s + '\n';
        }
    }
    void newline() {
        if (!binary_) out_ += '\n';
    }
    const std::string& data() const { return out_; }

private:
    static std::string num(double v) {
        char b[40];
        std::snprintf(b, sizeof b, "%.10g", v);
        return b;
    }
    bool binary_;
    std::string out_;
};

}  // namespace

int runFoamToFireMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool ascii = false, givenCase = false;
    double scale = 1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
                givenCase = true;
            } else if (s == "-ascii") {
                ascii = true;
            } else if (s == "-scale" && i + 1 < argv.size()) {
                const std::string& v = argv[++i];
                char* end = nullptr;
                scale = std::strtod(v.c_str(), &end);
                if (v.empty() || *end) throw std::runtime_error("foamToFireMesh: bad -scale " + v);
                if (scale <= 0) scale = 1;
            } else if (s == "-time" || s == "-latestTime" || s == "-constant" || s == "-noZero" || s == "-withZero" ||
                       s == "-noFunctionObjects") {
                io::refuse(kTool, "time selection option " + s);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToFireMesh [-case <dir>] [-ascii] [-scale <f>]\n";
                return 0;
            } else {
                throw std::runtime_error("foamToFireMesh: unknown argument " + s);
            }
        }
        for (const auto& e : fs::directory_iterator(caseDir)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            char* end = nullptr;
            std::strtod(n.c_str(), &end);
            if (!n.empty() && *end == '\0' && fs::exists(e.path() / "polyMesh"))
                io::refuse(kTool, "a mesh in time directory " + n + " (v1912 writes one file per changed mesh)");
        }
        io::MeshExtras ex;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &ex, false);

        FireOut os(!ascii);
        std::cout << "points: " << mesh.points.size() << "\n";
        os.label1(static_cast<long long>(mesh.points.size()));
        os.newline();
        for (const Vec3& p : mesh.points) os.point(Vec3{scale * p.x, scale * p.y, scale * p.z});
        os.newline();
        const label nFaces = mesh.nFaces();
        std::cout << "faces:  " << nFaces << "\n";
        os.label1(nFaces);
        os.newline();
        for (label f = 0; f < nFaces; ++f) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            std::vector<label> r;
            if (n > 0) r.push_back(v[0]);
            for (label k = n - 1; k >= 1; --k) r.push_back(v[k]);
            os.labels(r);
        }
        os.newline();
        std::vector<std::vector<label>> cells(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < nFaces; ++f) cells[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
        for (label f = 0; f < mesh.nInternalFaces(); ++f)
            cells[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
        std::cout << "cells:  " << cells.size() << "\n";
        os.label1(static_cast<long long>(cells.size()));
        os.newline();
        for (const auto& c : cells) os.labels(c);
        os.newline();

        // selections
        auto isProc = [](const std::string& t) { return t == "processor" || t == "processorCyclic"; };
        std::set<std::string> usedPatch, usedZone;
        std::vector<std::string> patchNames(mesh.patches.size()), zoneNames(ex.cellZones.size());
        label nPatches = 0, nZones = 0;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& pt = mesh.patches[p];
            if (pt.size == 0 || isProc(pt.type)) continue;
            ++nPatches;
            std::string n = "BND_" + pt.name;
            if (usedPatch.count(n)) n = "BND_patch" + std::to_string(p);
            usedPatch.insert(n);
            patchNames[p] = n;
        }
        for (std::size_t z = 0; z < ex.cellZones.size(); ++z) {
            if (ex.cellZones[z].labels.empty()) continue;
            ++nZones;
            std::string n = ex.cellZones[z].name;
            if (usedPatch.count(n) || usedZone.count(n)) n = "CEL_zone" + std::to_string(z);
            usedZone.insert(n);
            zoneNames[z] = n;
        }
        os.label1(nZones + nPatches);
        os.newline();
        for (std::size_t z = 0; z < ex.cellZones.size(); ++z) {
            if (ex.cellZones[z].labels.empty()) continue;
            os.str(zoneNames[z]);
            os.label1(2);
            os.newline();
            os.labels(ex.cellZones[z].labels);
            os.newline();
        }
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& pt = mesh.patches[p];
            if (pt.size != 0 && !isProc(pt.type)) {
                os.str(patchNames[p]);
                os.label1(3);
                os.newline();
                os.range(pt.size, pt.start);
                os.newline();
            }
            os.newline();
        }

        std::string name = "meshExport";
        if (givenCase) {
            fs::path cp = fs::absolute(caseDir).lexically_normal();
            if (cp.filename().empty()) cp = cp.parent_path();
            name += "-" + cp.filename().string();
        }
        name += ascii ? ".fpma" : ".fpmb";
        std::cout << "Writing output to \"" << fs::absolute(name).string() << "\"\n";
        std::ofstream f(name, std::ios::binary);
        if (!f) throw std::runtime_error("foamToFireMesh: cannot write " + name);
        f << os.data();
        std::cout << "\n\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamToFireMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
