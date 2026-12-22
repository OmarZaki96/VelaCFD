// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// A three-dimensional Delaunay tetrahedralisation (incremental
// Bowyer-Watson with exact orientation and in-sphere predicates), written
// for Vela's own conformal Voronoi mesher (foamyHexMesh). Points are
// inserted along a Hilbert curve; the tetrahedralisation is enclosed in a
// large super tetrahedron whose four vertices are the first four points.
#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace vela::utilities::delaunay {

struct P3 {
    double x = 0, y = 0, z = 0;
};

// Sign of (b - a) . ((c - a) x (d - a)): +1 for a right-handed tetrahedron,
// -1 for a left-handed one, 0 when coplanar. Exact.
int orient3d(const P3& a, const P3& b, const P3& c, const P3& d);

// +1 when e lies strictly inside the sphere through the right-handed
// tetrahedron (a, b, c, d), -1 outside, 0 on it. Exact.
int insphere(const P3& a, const P3& b, const P3& c, const P3& d, const P3& e);

// The circumcentre of a tetrahedron.
P3 circumcentre(const P3& a, const P3& b, const P3& c, const P3& d);

class Tetrahedralisation {
public:
    struct Tet {
        std::array<int, 4> v{};  // right-handed
        std::array<int, 4> n{};  // n[i]: neighbour across the face opposite v[i] (-1: none)
        bool alive = true;
    };
    // Vertices of the face opposite v[i], ordered so that its normal points
    // out of the tetrahedron.
    static constexpr int kFace[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

    // Build the tetrahedralisation of pts (index i + 4 in the result is
    // pts[i]; 0..3 are the super-tetrahedron vertices). Duplicate points are
    // not inserted (inserted() is false for them).
    void build(const std::vector<P3>& pts);

    const std::vector<P3>& points() const { return pts_; }
    const std::vector<Tet>& tets() const { return tets_; }
    int tetOf(int v) const { return vTet_[static_cast<std::size_t>(v)]; }
    bool inserted(int v) const { return vTet_[static_cast<std::size_t>(v)] >= 0; }
    static bool isSuper(int v) { return v < 4; }

    // The live tetrahedra around edge (a, b), starting from tetrahedron t
    // (which must contain both), in circulation order.
    void edgeRing(int t, int a, int b, std::vector<int>& out) const;

private:
    int locate(const P3& p, int start) const;
    void insert(int vi);
    int newTet(int a, int b, int c, int d);

    std::vector<P3> pts_;
    std::vector<Tet> tets_;
    std::vector<int> vTet_;
    std::vector<int> free_;
    int last_ = 0;
    std::vector<int> cavity_, stack_;
    std::vector<std::uint32_t> mark_;
    std::uint32_t stamp_ = 0;
};

}  // namespace vela::utilities::delaunay
