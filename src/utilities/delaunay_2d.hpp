// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// A two-dimensional Delaunay triangulation (incremental Bowyer-Watson with
// exact orientation and in-circle predicates), written for Vela's own
// conformal Voronoi mesher (foamyQuadMesh). Points are inserted in a
// space-filling-curve order; the triangulation is enclosed in a large
// super triangle whose three vertices are the first three points.
#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace vela::utilities::delaunay {

struct P2 {
    double x = 0, y = 0;
};

// Sign of the orientation of (a, b, c): +1 counter-clockwise, -1
// clockwise, 0 collinear. Exact.
int orient2d(const P2& a, const P2& b, const P2& c);

// Sign of the in-circle test: +1 when d lies inside the circle through the
// counter-clockwise triangle (a, b, c), -1 outside, 0 on it. Exact.
int incircle(const P2& a, const P2& b, const P2& c, const P2& d);

// The circumcentre of a triangle.
P2 circumcentre(const P2& a, const P2& b, const P2& c);

class Triangulation {
public:
    struct Tri {
        std::array<int, 3> v{};  // counter-clockwise
        std::array<int, 3> n{};  // n[i]: neighbour across the edge opposite v[i] (-1: none)
        bool alive = true;
    };

    // Build the triangulation of pts (indices 3.. in the result refer to
    // pts[i - 3]; 0..2 are the super-triangle vertices). Duplicate points
    // are not inserted: their vertex is reported as -1 in vertexOf().
    void build(const std::vector<P2>& pts);

    const std::vector<P2>& points() const { return pts_; }
    const std::vector<Tri>& triangles() const { return tris_; }
    // A live triangle that has vertex v (-1 when v was not inserted).
    int triOf(int v) const { return vTri_[static_cast<std::size_t>(v)]; }
    bool inserted(int v) const { return vTri_[static_cast<std::size_t>(v)] >= 0; }
    static bool isSuper(int v) { return v < 3; }

    // The triangles around vertex v in counter-clockwise order (closed
    // ring for vertices inside the super triangle).
    void ring(int v, std::vector<int>& out) const;

private:
    int locate(const P2& p, int start) const;
    void insert(int vi);
    int newTri(int a, int b, int c);

    std::vector<P2> pts_;
    std::vector<Tri> tris_;
    std::vector<int> vTri_;
    std::vector<int> free_;
    int last_ = 0;
    // Bowyer-Watson scratch.
    std::vector<int> cavity_, stack_, boundary_;
    std::vector<std::uint32_t> mark_;
    std::uint32_t stamp_ = 0;
};

}  // namespace vela::utilities::delaunay
