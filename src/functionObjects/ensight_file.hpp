// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// EnSight Gold files laid out as OpenFOAM v1912 writes them, shared by the
// ensightWrite function object and `vela foamToEnsight`: the file writer
// (ascii or C binary), the internal mesh cells by element type and the
// patch parts.
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "cell_shapes.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects::ensight {

// One EnSight file: strings, integers and floats in ascii or C binary.
class File {
public:
    File(const std::filesystem::path& path, bool binary) : os_(path, std::ios::binary), binary_(binary) {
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

inline const char* cellTypeName(int k) {
    static const char* names[] = {"tetra4", "pyramid5", "penta6", "hexa8"};
    return names[k];
}

inline const char* faceTypeName(int k) {
    static const char* names[] = {"tria3", "quad4", "nsided"};
    return names[k];
}

// The internal mesh's cells: by shape in cell order (tetra4, pyramid5,
// penta6, hexa8), polyhedra (nfaced) by their outward faces.
struct Cells {
    std::vector<label> cells[4];
    std::vector<std::vector<label>> cellPoints[4];
    std::vector<label> polyCells;
    std::vector<std::vector<std::vector<label>>> polyFaces;
    // With a subset (foamToEnsightParts' ensightPartCells): the cells in the
    // subset order, point numbers local (used points in ascending order).
    std::vector<label> points;  // local -> mesh point (subset only)
    std::vector<Vec3> coords;   // subset only

    explicit Cells(const PolyMesh& mesh, const std::vector<label>* subset = nullptr) {
        const std::vector<std::vector<label>> cellFaces = shapes::cellFaces(mesh);
        std::vector<label> map;
        if (subset) {
            map.assign(mesh.points.size(), -1);
            for (label c : *subset)
                for (label f : cellFaces[static_cast<std::size_t>(c)])
                    for (label i = 0; i < mesh.faceSize(f); ++i) map[static_cast<std::size_t>(mesh.face(f)[i])] = 0;
            for (std::size_t q = 0; q < map.size(); ++q)
                if (map[q] == 0) {
                    map[q] = static_cast<label>(points.size());
                    points.push_back(static_cast<label>(q));
                    coords.push_back(mesh.points[q]);
                }
        }
        const auto local = [&](std::vector<label> v) {
            if (subset)
                for (label& x : v) x = map[static_cast<std::size_t>(x)];
            return v;
        };
        std::vector<label> all;
        if (!subset) {
            all.resize(static_cast<std::size_t>(mesh.nCells));
            for (label c = 0; c < mesh.nCells; ++c) all[static_cast<std::size_t>(c)] = c;
        }
        std::vector<label> pts;
        for (label c : subset ? *subset : all) {
            const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
            const shapes::Kind k = shapes::shape(mesh, c, cf, pts);
            if (k == shapes::Kind::poly || std::find(pts.begin(), pts.end(), label(-1)) != pts.end()) {
                polyCells.push_back(c);
                std::vector<std::vector<label>> faces;
                for (label f : cf) faces.push_back(local(shapes::orientedFace(mesh, f, c, false)));
                polyFaces.push_back(std::move(faces));
                continue;
            }
            const int b = k == shapes::Kind::tet       ? 0
                          : k == shapes::Kind::pyramid ? 1
                          : k == shapes::Kind::prism   ? 2
                                                       : 3;
            if (k == shapes::Kind::prism) {  // EnSight's penta6: base normal towards the top
                std::swap(pts[1], pts[2]);
                std::swap(pts[4], pts[5]);
            }
            cells[b].push_back(c);
            cellPoints[b].push_back(local(pts));
        }
    }
};

// A patch part: local points in order of first appearance; faces by size
// (tria3, quad4, nsided), patch-local face numbers.
struct PatchPart {
    std::string name;
    label patchIndex = -1;
    std::vector<label> points;
    std::vector<Vec3> coords;
    std::vector<label> faces[3];
    std::vector<std::vector<label>> facePoints[3];

    PatchPart() = default;
    // sortedPoints: local points in ascending mesh order (foamToEnsightParts'
    // ensightPartFaces) instead of first appearance.
    PatchPart(const PolyMesh& mesh, label pi, bool sortedPoints = false)
        : name(mesh.patches[static_cast<std::size_t>(pi)].name), patchIndex(pi) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
        std::map<label, label> local;
        if (sortedPoints) {
            for (label k = 0; k < p.size; ++k)
                for (label i = 0; i < mesh.faceSize(p.start + k); ++i) local.emplace(mesh.face(p.start + k)[i], 0);
            for (auto& [g, l] : local) {
                l = static_cast<label>(points.size());
                points.push_back(g);
            }
        }
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            std::vector<label> v;
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                auto [it, added] = local.emplace(mesh.face(f)[i], static_cast<label>(points.size()));
                if (added) points.push_back(mesh.face(f)[i]);
                v.push_back(it->second);
            }
            const int b = v.size() == 3 ? 0 : v.size() == 4 ? 1 : 2;
            faces[b].push_back(k);
            facePoints[b].push_back(std::move(v));
        }
        for (label g : points) coords.push_back(mesh.points[static_cast<std::size_t>(g)]);
    }
};

}  // namespace vela::functionObjects::ensight
