// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Intersection of a source triangle, projected along its point normals, with
// a target triangle: OpenFOAM 13's triIntersect, which builds the
// non-conformal couples of stitched meshes. The result is the intersection
// polygon as a list of locations (source points, target points, shared
// points, or source-edge/target-edge crossings) with the polygon's points on
// the source side (and their interpolated normals) and on the target side.
#pragma once

#include <array>
#include <climits>
#include <vector>

#include "ncc_vec.hpp"

namespace vela::ncc {

// Where a point of an intersection polygon comes from.
class TriLocation {
public:
    TriLocation() = default;
    static TriLocation srcPoint(int i) { return {i, kNone}; }
    static TriLocation tgtPoint(int i) { return {kNone, i}; }
    static TriLocation srcTgtPoint(int s, int t) { return {s, t}; }
    static TriLocation crossing(int srcEdge, int tgtEdge) { return {-1 - srcEdge, -1 - tgtEdge}; }

    bool isNull() const { return a_ == kNone && b_ == kNone; }
    bool isSrcPoint() const { return a_ != kNone && a_ >= 0; }
    bool isTgtPoint() const { return b_ != kNone && b_ >= 0; }
    bool isSrcNotTgtPoint() const { return isSrcPoint() && !isTgtPoint(); }
    bool isTgtNotSrcPoint() const { return !isSrcPoint() && isTgtPoint(); }
    bool isSrcAndTgtPoint() const { return isSrcPoint() && isTgtPoint(); }
    bool isIntersection() const { return a_ != kNone && a_ < 0 && b_ != kNone && b_ < 0; }
    int srcPointi() const { return a_; }
    int tgtPointi() const { return b_; }
    int srcEdgei() const { return -1 - a_; }
    int tgtEdgei() const { return -1 - b_; }
    bool operator==(const TriLocation& o) const { return a_ == o.a_ && b_ == o.b_; }

private:
    static constexpr int kNone = -INT_MAX;
    TriLocation(int a, int b) : a_(a), b_(b) {}
    int a_ = kNone, b_ = kNone;
};

using Tri = std::array<D3, 3>;

// Barycentric coordinates in a triangle.
using Bary = std::array<double, 3>;

// The intersection of source triangle (points srcPs, projection normals
// srcNs) with target triangle tgtPs. srcTgtPis/tgtSrcPis name points shared
// by the two (-1 for none). Clears and fills the outputs; no locations when
// the triangles do not intersect.
void intersectTris(const Tri& srcPs, const Tri& srcNs, const std::array<int, 3>& srcTgtPis, const Tri& tgtPs,
                   const std::array<int, 3>& tgtSrcPis, std::vector<D3>& srcPoints, std::vector<D3>& srcPointNormals,
                   std::vector<D3>& tgtPoints, std::vector<TriLocation>& locations);

// Building blocks, exposed for tests.
double srcEdgeTgtPointOffset(const D3& srcP0, const D3& srcP1, const D3& srcN0, const D3& srcN1, const D3& tgtP);
double srcPointTgtEdgeOffset(const D3& srcP, const D3& srcN, const D3& tgtP0, const D3& tgtP1);
std::array<double, 2> srcEdgeTgtEdgeIntersection(const D3& srcP0, const D3& srcP1, const D3& srcN0, const D3& srcN1,
                                                 const D3& tgtP0, const D3& tgtP1);
Bary srcTriTgtPointIntersection(const Tri& srcPs, const Tri& srcNs, const D3& tgtP);
Bary srcPointTgtTriIntersection(const D3& srcP, const D3& srcN, const Tri& tgtPs);

}  // namespace vela::ncc
