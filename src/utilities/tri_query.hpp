// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Closest-point queries on triangle surfaces, shared by the surface
// wrapper and the Delaunay tetrahedral mesher.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

namespace vela::utilities::triquery {

using D3 = std::array<double, 3>;

inline D3 sub(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline D3 add(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline D3 mul(double s, const D3& a) { return {s * a[0], s * a[1], s * a[2]}; }
inline double dot(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline D3 cross(const D3& a, const D3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline double mag(const D3& a) { return std::sqrt(dot(a, a)); }

// The point of triangle (a, b, c) closest to p (Voronoi regions of the
// vertices, edges and face).
inline D3 closestOnTriangle(const D3& p, const D3& a, const D3& b, const D3& c) {
    const D3 ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const D3 bp = sub(p, b);
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return add(a, mul(d1 / (d1 - d3), ab));
    const D3 cp = sub(p, c);
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return add(a, mul(d2 / (d2 - d6), ac));
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) return add(b, mul((d4 - d3) / ((d4 - d3) + (d5 - d6)), sub(c, b)));
    const double s = 1 / (va + vb + vc);
    return add(a, add(mul(vb * s, ab), mul(vc * s, ac)));
}

// Spatial bins of the input triangles for closest-point queries.
// Whether segment pq crosses triangle (a, b, c) strictly inside both.
inline bool segmentCrossesTriangle(const D3& p, const D3& q, const D3& a, const D3& b, const D3& c) {
    const D3 d = sub(q, p), e1 = sub(b, a), e2 = sub(c, a);
    const D3 h = cross(d, e2);
    const double det = dot(e1, h);
    const double scale = mag(d) * mag(e1) * mag(e2);
    if (std::abs(det) <= 1e-12 * scale) return false;  // parallel or coplanar: not counted
    const double f = 1 / det;
    const D3 s = sub(p, a);
    const double u = f * dot(s, h);
    if (u <= 1e-9 || u >= 1 - 1e-9) return false;
    const D3 qq = cross(s, e1);
    const double v = f * dot(d, qq);
    if (v <= 1e-9 || u + v >= 1 - 1e-9) return false;
    const double t = f * dot(e2, qq);
    return t > 1e-9 && t < 1 - 1e-9;
}

class TriangleBins {
public:
    TriangleBins(const std::vector<D3>& pts, const std::vector<std::array<int, 3>>& tris, double bin)
        : pts_(pts), tris_(tris), bin_(bin), centre_(tris.size()), radius_(tris.size()) {
        for (std::size_t t = 0; t < tris.size(); ++t) {
            const D3 &a = pts[static_cast<std::size_t>(tris[t][0])], &b = pts[static_cast<std::size_t>(tris[t][1])],
                     &c = pts[static_cast<std::size_t>(tris[t][2])];
            centre_[t] = mul(1.0 / 3, add(a, add(b, c)));
            radius_[t] = std::max({mag(sub(a, centre_[t])), mag(sub(b, centre_[t])), mag(sub(c, centre_[t]))});
            D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
            for (int v : tris[t])
                for (int k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], pts[static_cast<std::size_t>(v)][k]);
                    hi[k] = std::max(hi[k], pts[static_cast<std::size_t>(v)][k]);
                }
            const auto ca = cellOf(lo), cb = cellOf(hi);
            for (std::int64_t i = ca[0]; i <= cb[0]; ++i)
                for (std::int64_t j = ca[1]; j <= cb[1]; ++j)
                    for (std::int64_t k = ca[2]; k <= cb[2]; ++k) bins_[key({i, j, k})].push_back(static_cast<int>(t));
        }
    }
    // The triangle closest to p within r (-1 if none) and the point on it:
    // bins in rings of growing distance, until the next ring is farther
    // than the best found; triangles whose bounding sphere is farther are
    // skipped.
    int closest(const D3& p, double r, D3& at) const {
        const auto c = cellOf(p);
        const auto nRing = static_cast<std::int64_t>(std::ceil(r / bin_));
        double best = r * r;
        int bt = -1;
        for (std::int64_t ring = 0; ring <= nRing; ++ring) {
            const double reach = static_cast<double>(ring - 1) * bin_;
            if (ring > 0 && reach > 0 && reach * reach > best) break;
            for (std::int64_t i = -ring; i <= ring; ++i)
                for (std::int64_t j = -ring; j <= ring; ++j)
                    for (std::int64_t k = -ring; k <= ring; ++k) {
                        if (std::max({std::abs(i), std::abs(j), std::abs(k)}) != ring) continue;
                        const auto it = bins_.find(key({c[0] + i, c[1] + j, c[2] + k}));
                        if (it == bins_.end()) continue;
                        for (int t : it->second) {
                            const auto tx = static_cast<std::size_t>(t);
                            const double dc = mag(sub(p, centre_[tx])) - radius_[tx];
                            if (dc > 0 && dc * dc > best) continue;
                            const auto& f = tris_[tx];
                            const D3 x = closestOnTriangle(p, pts_[static_cast<std::size_t>(f[0])],
                                                           pts_[static_cast<std::size_t>(f[1])],
                                                           pts_[static_cast<std::size_t>(f[2])]);
                            const D3 d = sub(x, p);
                            const double dd = dot(d, d);
                            if (dd < best || (dd == best && bt >= 0 && t < bt)) {
                                best = dd;
                                bt = t;
                                at = x;
                            }
                        }
                    }
        }
        return bt;
    }

private:
    std::array<std::int64_t, 3> cellOf(const D3& x) const {
        return {static_cast<std::int64_t>(std::floor(x[0] / bin_)), static_cast<std::int64_t>(std::floor(x[1] / bin_)),
                static_cast<std::int64_t>(std::floor(x[2] / bin_))};
    }
    static std::uint64_t key(const std::array<std::int64_t, 3>& c) {
        const auto u = [](std::int64_t x) { return static_cast<std::uint64_t>(x + (1 << 20)) & 0x1FFFFFu; };
        return u(c[0]) | (u(c[1]) << 21) | (u(c[2]) << 42);
    }
    const std::vector<D3>& pts_;
    const std::vector<std::array<int, 3>>& tris_;
    double bin_;
    std::vector<D3> centre_;
    std::vector<double> radius_;
    std::unordered_map<std::uint64_t, std::vector<int>> bins_;
};

// Bins of points for nearest-point queries.
// TriangleBins at bin sizes b, 2b, 4b, ... up to `largest`: a search of
// radius r uses the level whose bins are about r / 2, so both small and
// large searches scan a few bins.
class LeveledTriangleBins {
public:
    LeveledTriangleBins(const std::vector<D3>& pts, const std::vector<std::array<int, 3>>& tris, double b,
                        double largest) {
        for (double s = b;; s *= 2) {
            levels_.push_back(std::make_unique<TriangleBins>(pts, tris, s));
            sizes_.push_back(s);
            if (s >= largest) break;
        }
    }
    int closest(const D3& p, double r, D3& at) const {
        std::size_t l = 0;
        while (l + 1 < sizes_.size() && sizes_[l + 1] <= 0.5 * r) ++l;
        return levels_[l]->closest(p, r, at);
    }

private:
    std::vector<std::unique_ptr<TriangleBins>> levels_;
    std::vector<double> sizes_;
};

class PointBins {
public:
    PointBins(const std::vector<D3>& pts, double bin) : pts_(pts), bin_(bin) {
        for (std::size_t i = 0; i < pts.size(); ++i) bins_[key(cellOf(pts[i]))].push_back(static_cast<int>(i));
    }
    template <class F>
    void forNear(const D3& p, double r, F&& f) const {
        const auto a = cellOf(sub(p, {r, r, r})), b = cellOf(add(p, {r, r, r}));
        for (std::int64_t i = a[0]; i <= b[0]; ++i)
            for (std::int64_t j = a[1]; j <= b[1]; ++j)
                for (std::int64_t k = a[2]; k <= b[2]; ++k) {
                    const auto it = bins_.find(key({i, j, k}));
                    if (it == bins_.end()) continue;
                    for (int v : it->second) {
                        const D3 d = sub(pts_[static_cast<std::size_t>(v)], p);
                        if (dot(d, d) <= r * r) f(v);
                    }
                }
    }

private:
    std::array<std::int64_t, 3> cellOf(const D3& x) const {
        return {static_cast<std::int64_t>(std::floor(x[0] / bin_)), static_cast<std::int64_t>(std::floor(x[1] / bin_)),
                static_cast<std::int64_t>(std::floor(x[2] / bin_))};
    }
    static std::uint64_t key(const std::array<std::int64_t, 3>& c) {
        const auto u = [](std::int64_t x) { return static_cast<std::uint64_t>(x + (1 << 20)) & 0x1FFFFFu; };
        return u(c[0]) | (u(c[1]) << 21) | (u(c[2]) << 42);
    }
    const std::vector<D3>& pts_;
    double bin_;
    std::unordered_map<std::uint64_t, std::vector<int>> bins_;
};

}  // namespace vela::utilities::triquery
