// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Triangle queries as OpenFOAM v1912 computes them (op for op), shared by
// the octree searches of snappyHexMesh and surfaceToPatch.
#pragma once

#include <algorithm>

#include "foam_constants.hpp"
#include "foam_octree.hpp"
#include "vela/core/vector.hpp"

namespace vela::utilities::trigeom {

using octree::v3;

inline Vec3 crossV(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double dotV(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

// triangle::intersection with HALF_RAY: hit when inside within tol; t is
// the distance along dir.
inline bool triIntersect(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& orig, const Vec3& dir, double tol,
                         Vec3& hit, double& t) {
    const Vec3 edge1 = b - a, edge2 = c - a;
    const Vec3 pVec = crossV(dir, edge2);
    const double det = dotV(edge1, pVec);
    const double rootVSmall = fk::rootVSmall();
    if (det > -rootVSmall && det < rootVSmall) return false;
    const double invDet = 1.0 / det;
    const Vec3 tVec = orig - a;
    const double u = dotV(tVec, pVec) * invDet;
    if (u < -tol || u > 1.0 + tol) return false;
    const Vec3 qVec = crossV(tVec, edge1);
    const double v = dotV(dir, qVec) * invDet;
    if (v < -tol || u + v > 1.0 + tol) return false;
    t = dotV(edge2, qVec) * invDet;
    if (t < -tol) return false;
    hit = v3(a.x + u * edge1.x + v * edge2.x, a.y + u * edge1.y + v * edge2.y, a.z + u * edge1.z + v * edge2.z);
    return true;
}

// triangle::nearestPointClassify (Ericson): the nearest point, with where
// it lies (nearType 0 interior, 1 vertex nearLabel, 2 edge nearLabel: 0 ab,
// 1 bc, 2 ca).
inline Vec3 triNearest(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p, int& nearType, int& nearLabel) {
    const double rootVSmall = fk::rootVSmall();
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = dotV(ab, ap), d2 = dotV(ac, ap);
    nearType = 1;
    if (d1 <= 0.0 && d2 <= 0.0) {
        nearLabel = 0;
        return a;
    }
    const Vec3 bp = p - b;
    const double d3 = dotV(ab, bp), d4 = dotV(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) {
        nearLabel = 1;
        return b;
    }
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        if ((d1 - d3) < rootVSmall) {
            nearLabel = 0;
            return a;
        }
        const double v = d1 / (d1 - d3);
        nearType = 2;
        nearLabel = 0;
        return a + v * ab;
    }
    const Vec3 cp = p - c;
    const double d5 = dotV(ab, cp), d6 = dotV(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) {
        nearLabel = 2;
        return c;
    }
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        if ((d2 - d6) < rootVSmall) {
            nearLabel = 0;
            return a;
        }
        const double w = d2 / (d2 - d6);
        nearType = 2;
        nearLabel = 2;
        return a + w * ac;
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        if (((d4 - d3) + (d5 - d6)) < rootVSmall) {
            nearLabel = 1;
            return b;
        }
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        nearType = 2;
        nearLabel = 1;
        return b + w * (c - b);
    }
    nearType = 0;
    nearLabel = 0;
    if ((va + vb + vc) < rootVSmall) return (1.0 / 3.0) * (a + b + c);
    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom, w = vc * denom;
    return a + ab * v + ac * w;
}
inline Vec3 triNearest(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p) {
    int t, l;
    return triNearest(a, b, c, p, t, l);
}

// treeDataPrimitivePatch::overlaps(triangle, cubeBb): bounding boxes
// overlap, then a vertex inside, then triangleFuncs::intersectBb (box
// edges against the triangle, triangle edges against the box).
inline bool triOverlapsBox(const Vec3& a, const Vec3& b, const Vec3& c, const octree::Box& bb) {
    const Vec3 tmin{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})};
    const Vec3 tmax{std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})};
    if (!(tmax.x >= bb.min.x && tmin.x <= bb.max.x && tmax.y >= bb.min.y && tmin.y <= bb.max.y && tmax.z >= bb.min.z &&
          tmin.z <= bb.max.z))
        return false;
    if (bb.contains(a) || bb.contains(b) || bb.contains(c)) return true;
    auto corner = [&](int o) {
        return v3((o & 1) ? bb.max.x : bb.min.x, (o & 2) ? bb.max.y : bb.min.y, (o & 4) ? bb.max.z : bb.min.z);
    };
    static const int boxEdges[12][2] = {{0, 1}, {1, 3}, {2, 3}, {0, 2}, {4, 5}, {5, 7},
                                        {6, 7}, {4, 6}, {0, 4}, {1, 5}, {3, 7}, {2, 6}};
    for (const auto& e : boxEdges) {
        const Vec3 st = corner(e[0]), en = corner(e[1]);
        Vec3 hit;
        double t;
        if (triIntersect(a, b, c, st, en - st, 0.0, hit, t) && t <= 1) return true;
    }
    return bb.intersectsSegment(a, b) || bb.intersectsSegment(b, c) || bb.intersectsSegment(c, a);
}

// OpenFOAM 13 triangleFuncs::intersectAxesBundle: rays from the origins
// along axis i0 (length maxLength) against the triangle V0 + a V10 + b V20.
inline bool triAxesBundle13(const Vec3& V0, const Vec3& V10, const Vec3& V20, int i0, const Vec3* origin, int nOrigin,
                            double maxLength) {
    const auto comp = [](const Vec3& v, int i) { return i == 0 ? v.x : (i == 1 ? v.y : v.z); };
    const int i1 = (i0 + 1) % 3, i2 = (i1 + 1) % 3;
    const double u1 = comp(V10, i1), v1 = comp(V10, i2), u2 = comp(V20, i1), v2 = comp(V20, i2);
    const double localScale = std::abs(u1) + std::abs(v1) + std::abs(u2) + std::abs(v2);
    const double det = v2 * u1 - u2 * v1;
    if (localScale < fk::vSmall() || std::abs(det) / localScale < fk::small()) return false;
    for (int k = 0; k < nOrigin; ++k) {
        const Vec3& P = origin[k];
        const double u0 = comp(P, i1) - comp(V0, i1), v0 = comp(P, i2) - comp(V0, i2);
        double alpha = 0, beta = 0;
        bool inter = false;
        if (std::abs(u1) < fk::rootVSmall()) {
            beta = u0 / u2;
            if (beta >= 0 && beta <= 1) {
                alpha = (v0 - beta * v2) / v1;
                inter = alpha >= 0 && (alpha + beta) <= 1;
            }
        } else {
            beta = (v0 * u1 - u0 * v1) / det;
            if (beta >= 0 && beta <= 1) {
                alpha = (u0 - beta * u2) / u1;
                inter = alpha >= 0 && (alpha + beta) <= 1;
            }
        }
        if (inter) {
            const Vec3 pInter = V0 + alpha * V10 + beta * V20;
            const double sv = comp(pInter, i0) - comp(P, i0);
            if (sv >= 0 && sv <= maxLength) return true;
        }
    }
    return false;
}

// OpenFOAM 13's overlaps(triangle, cubeBb): as triOverlapsBox, but the box
// edges are tested as axis-aligned ray bundles (intersectAxesBundle).
inline bool triOverlapsBox13(const Vec3& a, const Vec3& b, const Vec3& c, const octree::Box& bb) {
    const Vec3 tmin{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})};
    const Vec3 tmax{std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})};
    if (!(tmax.x >= bb.min.x && tmin.x <= bb.max.x && tmax.y >= bb.min.y && tmin.y <= bb.max.y && tmax.z >= bb.min.z &&
          tmin.z <= bb.max.z))
        return false;
    if (bb.contains(a) || bb.contains(b) || bb.contains(c)) return true;
    const Vec3 p10 = b - a, p20 = c - a;
    const Vec3 &mn = bb.min, &mx = bb.max;
    const Vec3 cube0 = mn, cube1{mn.x, mn.y, mx.z}, cube2{mx.x, mn.y, mx.z}, cube3{mx.x, mn.y, mn.z},
               cube4{mn.x, mx.y, mn.z}, cube5{mn.x, mx.y, mx.z}, cube7{mx.x, mx.y, mn.z};
    const Vec3 ox[4] = {cube0, cube1, cube5, cube4};
    if (triAxesBundle13(a, p10, p20, 0, ox, 4, mx.x - mn.x)) return true;
    const Vec3 oy[4] = {cube0, cube1, cube2, cube3};
    if (triAxesBundle13(a, p10, p20, 1, oy, 4, mx.y - mn.y)) return true;
    const Vec3 oz[4] = {cube0, cube3, cube7, cube4};
    if (triAxesBundle13(a, p10, p20, 2, oz, 4, mx.z - mn.z)) return true;
    return bb.intersectsSegment(a, b) || bb.intersectsSegment(b, c) || bb.intersectsSegment(c, a);
}

}  // namespace vela::utilities::trigeom
