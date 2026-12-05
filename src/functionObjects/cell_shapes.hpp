// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cell shapes as OpenFOAM v1912's writers see them (vtkWrite, ensightWrite):
// hexahedra, prisms, pyramids and tetrahedra with the vertex order OpenFOAM
// uses, every other cell a polyhedron.
#pragma once

#include <algorithm>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects::shapes {

enum class Kind { tet, pyramid, prism, hex, poly };

// Faces of every cell: owner faces first, then neighbour faces, each in face
// order (the order OpenFOAM's shape matching and polyhedron output use).
inline std::vector<std::vector<label>> cellFaces(const PolyMesh& mesh) {
    std::vector<std::vector<label>> cf(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f)
        cf[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
        cf[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    return cf;
}

// Points of face f, ordered with the normal pointing into cell c when
// `inward` (out of it otherwise); the first point stays first.
inline std::vector<label> orientedFace(const PolyMesh& mesh, label f, label c, bool inward) {
    const label* p = mesh.face(f);
    std::vector<label> v(p, p + mesh.faceSize(f));
    const bool outward = mesh.owner[static_cast<std::size_t>(f)] == c;  // owner faces point out of the cell
    if (outward == inward) std::reverse(v.begin() + 1, v.end());
    return v;
}

// The vertex joined to v by an edge of the cell's faces that is not in `base`.
inline label across(const PolyMesh& mesh, const std::vector<label>& faces, label v, const std::vector<label>& base) {
    for (label f : faces) {
        const label* p = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label i = 0; i < n; ++i) {
            if (p[i] != v) continue;
            for (label nb : {p[(i + 1) % n], p[(i + n - 1) % n]}) {
                if (std::find(base.begin(), base.end(), nb) == base.end()) return nb;
            }
        }
    }
    return -1;
}

// The shape of cell c (faces cf) and its points in OpenFOAM's order (VTK's
// order for prisms: base normal away from the top); empty for polyhedra.
// A point of -1 marks a degenerate cell.
inline Kind shape(const PolyMesh& mesh, label c, const std::vector<label>& cf, std::vector<label>& pts) {
    pts.clear();
    int tris = 0, quads = 0;
    for (label f : cf) {
        const label n = mesh.faceSize(f);
        tris += n == 3;
        quads += n == 4;
    }
    const int nf = static_cast<int>(cf.size());
    auto firstOf = [&](label size) {
        for (label f : cf)
            if (mesh.faceSize(f) == size) return f;
        return label(-1);
    };
    if (nf == 6 && quads == 6) {  // hexahedron: base normal towards the top
        pts = orientedFace(mesh, cf[0], c, true);
        for (label k = 0; k < 4; ++k) pts.push_back(across(mesh, cf, pts[static_cast<std::size_t>(k)], pts));
        return Kind::hex;
    }
    if (nf == 5 && tris == 2 && quads == 3) {  // prism: base normal away from the top
        pts = orientedFace(mesh, firstOf(3), c, false);
        const std::vector<label> base = pts;
        for (label k = 0; k < 3; ++k) pts.push_back(across(mesh, cf, base[static_cast<std::size_t>(k)], base));
        return Kind::prism;
    }
    if (nf == 5 && tris == 4 && quads == 1) {  // pyramid: base normal towards the apex
        pts = orientedFace(mesh, firstOf(4), c, true);
        pts.push_back(across(mesh, cf, pts[0], pts));
        return Kind::pyramid;
    }
    if (nf == 4 && tris == 4) {  // tetrahedron
        pts = orientedFace(mesh, cf[0], c, true);
        pts.push_back(across(mesh, cf, pts[0], pts));
        return Kind::tet;
    }
    return Kind::poly;
}

}  // namespace vela::functionObjects::shapes
