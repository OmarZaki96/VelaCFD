// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Triangulation of a polygon face as OpenFOAM 13's polygonTriangulate does
// it (its default: self-intersections removed by spanning triangles, then
// ear clipping by smallest angle, with quality-improving edge flips), so
// that the non-conformal intersections use the same triangles.
#pragma once

#include <array>
#include <set>
#include <utility>
#include <vector>

#include "ncc_vec.hpp"

namespace vela::ncc {

class PolygonTriangulator {
public:
    // Triangulates the polygon ps (n points) about its face::area normal.
    // triPoints: n-2 triangles of polygon point indices; triEdges: their
    // edges (polygon edge i joins points i and i+1; n.. are internal).
    void triangulate(const std::vector<D3>& ps);

    const std::vector<std::array<int, 3>>& triPoints() const { return triPoints_; }
    const std::vector<std::array<int, 3>>& triEdges() const { return triEdges_; }

private:
    using Tris = std::array<int, 3>;
    using EdgeTri = std::pair<int, int>;

    // A view of n consecutive entries.
    template <class T>
    struct View {
        T* p;
        int n;
        T& operator[](int i) const { return p[i]; }
        int size() const { return n; }
    };

    void triangulate(View<D3> points, const D3& normal, View<Tris> triPoints, View<Tris> triEdges,
                     View<EdgeTri> edgeTris, bool simple, bool optimal);
    void simpleTriangulate(View<D3> points, const D3& normal, View<Tris> triPoints, View<Tris> triEdges,
                           View<EdgeTri> edgeTris, bool optimal);
    void complexTriangulate(View<D3> points, const D3& normal, View<Tris> triPoints, View<Tris> triEdges,
                            View<EdgeTri> edgeTris, bool optimal);
    void partitionTriangulate(View<D3> points, const D3& normal, int spanPointi, int spanEdgei, View<Tris> triPoints,
                              View<Tris> triEdges, View<EdgeTri> edgeTris, bool simple, bool optimal);
    void optimise(int trii, View<D3> points, const D3& normal, View<Tris> triPoints, View<Tris> triEdges,
                  View<EdgeTri> edgeTris);

    std::vector<D3> points_;
    std::vector<Tris> triPoints_, triEdges_;
    std::vector<EdgeTri> edgeTris_;
    // Workspace of the ear clipping.
    std::vector<int> pointis_, edges_;
    std::vector<double> angle_;
    std::vector<char> ear_;
    std::set<std::array<int, 3>> flipped_;  // triangles already flipped (as sorted point sets)
};

}  // namespace vela::ncc
