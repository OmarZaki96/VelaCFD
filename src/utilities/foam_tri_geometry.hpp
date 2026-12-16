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
    hit = Vec3{a.x + u * edge1.x + v * edge2.x, a.y + u * edge1.y + v * edge2.y, a.z + u * edge1.z + v * edge2.z};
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
        return Vec3{(o & 1) ? bb.max.x : bb.min.x, (o & 2) ? bb.max.y : bb.min.y, (o & 4) ? bb.max.z : bb.min.z};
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

}  // namespace vela::utilities::trigeom
