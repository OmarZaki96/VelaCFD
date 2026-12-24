// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Offset surface for prism layers: see include/vela/mesh/surface_offset.hpp.
#include "vela/mesh/surface_offset.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <queue>
#include <stdexcept>
#include <utility>

namespace vela::mesher {

namespace {

using V3 = std::array<double, 3>;

V3 sub(const V3& a, const V3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
V3 add(const V3& a, const V3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
V3 mul(double s, const V3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V3 cross(const V3& a, const V3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double norm(const V3& a) { return std::sqrt(dot(a, a)); }

// Distance along the ray o + s d (d unit) to the triangle, or -1.
double rayTriangle(const V3& o, const V3& d, const V3& a, const V3& b, const V3& c) {
    const V3 e1 = sub(b, a), e2 = sub(c, a);
    const V3 p = cross(d, e2);
    const double det = dot(e1, p);
    if (std::abs(det) < 1e-300) return -1;
    const double inv = 1.0 / det;
    const V3 s = sub(o, a);
    const double u = dot(s, p) * inv;
    if (u < 0 || u > 1) return -1;
    const V3 q = cross(s, e1);
    const double v = dot(d, q) * inv;
    if (v < 0 || u + v > 1) return -1;
    const double t = dot(e2, q) * inv;
    return t > 0 ? t : -1;
}

// Triangles binned on a uniform grid by their bounding boxes.
class Bins {
public:
    Bins(const std::vector<V3>& pts, const std::vector<std::array<int, 3>>& tris, double cell) {
        lo_ = hi_ = pts.empty() ? V3{0, 0, 0} : pts[0];
        for (const V3& p : pts)
            for (int k = 0; k < 3; ++k) {
                lo_[k] = std::min(lo_[k], p[k]);
                hi_[k] = std::max(hi_[k], p[k]);
            }
        double ext = 0;
        for (int k = 0; k < 3; ++k) ext = std::max(ext, hi_[k] - lo_[k]);
        h_ = std::max(cell, ext / 256.0 + 1e-300);
        for (int k = 0; k < 3; ++k) n_[k] = std::max(1, static_cast<int>(std::ceil((hi_[k] - lo_[k]) / h_)) + 1);
        bins_.resize(static_cast<std::size_t>(n_[0]) * static_cast<std::size_t>(n_[1]) *
                     static_cast<std::size_t>(n_[2]));
        for (std::size_t t = 0; t < tris.size(); ++t) {
            V3 a = pts[static_cast<std::size_t>(tris[t][0])], b = a;
            for (int j = 1; j < 3; ++j)
                for (int k = 0; k < 3; ++k) {
                    a[k] = std::min(a[k], pts[static_cast<std::size_t>(tris[t][j])][k]);
                    b[k] = std::max(b[k], pts[static_cast<std::size_t>(tris[t][j])][k]);
                }
            forBins(a, b, [&](std::size_t i) { bins_[i].push_back(static_cast<int>(t)); });
        }
        mark_.assign(tris.size(), 0);
    }
    template <class F>
    void query(const V3& a, const V3& b, F&& f) {
        ++stamp_;
        forBins(a, b, [&](std::size_t i) {
            for (int t : bins_[i]) {
                if (mark_[static_cast<std::size_t>(t)] == stamp_) continue;
                mark_[static_cast<std::size_t>(t)] = stamp_;
                f(t);
            }
        });
    }

private:
    template <class F>
    void forBins(const V3& a, const V3& b, F&& f) const {
        int i0[3], i1[3];
        for (int k = 0; k < 3; ++k) {
            i0[k] = std::clamp(static_cast<int>(std::floor((a[k] - lo_[k]) / h_)), 0, n_[k] - 1);
            i1[k] = std::clamp(static_cast<int>(std::floor((b[k] - lo_[k]) / h_)), 0, n_[k] - 1);
        }
        for (int z = i0[2]; z <= i1[2]; ++z)
            for (int y = i0[1]; y <= i1[1]; ++y)
                for (int x = i0[0]; x <= i1[0]; ++x)
                    f(static_cast<std::size_t>(x) +
                      static_cast<std::size_t>(n_[0]) *
                          (static_cast<std::size_t>(y) +
                           static_cast<std::size_t>(n_[1]) * static_cast<std::size_t>(z)));
    }
    V3 lo_{}, hi_{};
    double h_ = 1;
    int n_[3] = {1, 1, 1};
    std::vector<std::vector<int>> bins_;
    std::vector<unsigned> mark_;
    unsigned stamp_ = 0;
};

}  // namespace

std::vector<V3> offsetSurface(const std::vector<V3>& points, const std::vector<std::array<int, 3>>& tris,
                              const std::vector<char>& layered, std::vector<double>& thickness, const OffsetSettings& s,
                              OffsetStats& stats) {
    const std::size_t nP = points.size(), nT = tris.size();
    if (layered.size() != nT || thickness.size() != nP)
        throw std::runtime_error("offsetSurface: layered/thickness sizes do not match the surface");
    stats = OffsetStats{};

    std::vector<V3> triN(nT);  // unit normals
    for (std::size_t t = 0; t < nT; ++t) {
        const V3& a = points[static_cast<std::size_t>(tris[t][0])];
        const V3 n = cross(sub(points[static_cast<std::size_t>(tris[t][1])], a),
                           sub(points[static_cast<std::size_t>(tris[t][2])], a));
        const double m = norm(n);
        triN[t] = m > 0 ? mul(1.0 / m, n) : V3{0, 0, 0};
    }

    // Vertices of layered triangles, angle-weighted normals.
    std::vector<char> isLayered(nP, 0), stop(nP, 0);
    std::vector<V3> normal(nP, V3{0, 0, 0});
    for (std::size_t t = 0; t < nT; ++t)
        for (int j = 0; j < 3; ++j) {
            const auto v = static_cast<std::size_t>(tris[t][j]);
            if (!layered[t]) {
                stop[v] = 1;
                continue;
            }
            isLayered[v] = 1;
            const V3& p = points[v];
            const V3 e1 = sub(points[static_cast<std::size_t>(tris[t][(j + 1) % 3])], p);
            const V3 e2 = sub(points[static_cast<std::size_t>(tris[t][(j + 2) % 3])], p);
            const double c = dot(e1, e2) / std::max(1e-300, norm(e1) * norm(e2));
            normal[v] = add(normal[v], mul(std::acos(std::clamp(c, -1.0, 1.0)), triN[t]));
        }

    // Edges: open, non-manifold, between layered and unlayered, or sharp
    // stop the layers at their vertices.
    std::map<std::pair<int, int>, std::vector<std::size_t>> edges;
    for (std::size_t t = 0; t < nT; ++t)
        for (int j = 0; j < 3; ++j) {
            const int a = tris[t][j], b = tris[t][(j + 1) % 3];
            edges[{std::min(a, b), std::max(a, b)}].push_back(t);
        }
    const double cosFeature = std::cos(s.featureAngle * 3.14159265358979323846 / 180.0);
    const double cosConvex =
        std::cos((s.convexFeatureAngle < 0 ? s.featureAngle : s.convexFeatureAngle) * 3.14159265358979323846 / 180.0);
    std::vector<std::vector<std::size_t>> nbr(nP);
    for (const auto& [e, ts] : edges) {
        const auto a = static_cast<std::size_t>(e.first), b = static_cast<std::size_t>(e.second);
        nbr[a].push_back(b);
        nbr[b].push_back(a);
        bool st = ts.size() != 2;
        if (!st) {
            const double c = dot(triN[ts[0]], triN[ts[1]]);
            st = layered[ts[0]] != layered[ts[1]] || c < cosFeature;
            if (st && layered[ts[0]] == layered[ts[1]] && c >= cosConvex) {
                // Convex: the far vertex of the second triangle lies behind
                // the first one's plane (normals face the fluid).
                int far = -1;
                for (int j = 0; j < 3; ++j) {
                    const int q = tris[ts[1]][j];
                    if (q != e.first && q != e.second) far = q;
                }
                st = dot(triN[ts[0]], sub(points[static_cast<std::size_t>(far)], points[a])) >= 0;
            }
        } else if (ts.size() == 1 && s.domainLo[0] <= s.domainHi[0]) {
            // Open edge outside the domain: the surface goes on beyond it.
            const V3 m = mul(0.5, add(points[a], points[b]));
            for (int k = 0; k < 3; ++k) {
                const double tol = 1e-9 * (s.domainHi[k] - s.domainLo[k]);
                if (m[k] < s.domainLo[k] - tol || m[k] > s.domainHi[k] + tol) st = false;
            }
        }
        if (st) stop[a] = stop[b] = 1;
    }

    for (std::size_t v = 0; v < nP; ++v) {
        const double m = norm(normal[v]);
        if (m > 0) normal[v] = mul(1.0 / m, normal[v]);
    }
    for (int it = 0; it < s.nSmoothNormals; ++it) {
        std::vector<V3> n2 = normal;
        for (std::size_t v = 0; v < nP; ++v) {
            if (!isLayered[v]) continue;
            V3 m = normal[v];
            for (std::size_t q : nbr[v])
                if (isLayered[q]) m = add(m, normal[q]);
            const double l = norm(m);
            if (l > 0) n2[v] = mul(1.0 / l, m);
        }
        normal.swap(n2);
    }

    std::vector<double> t(nP, 0.0);
    double reach = 0;
    for (std::size_t v = 0; v < nP; ++v)
        if (isLayered[v]) {
            ++stats.layeredVertices;
            if (!stop[v]) t[v] = std::max(0.0, thickness[v]);
            reach = std::max(reach, t[v]);
        }

    // Room in front of every vertex: the nearest triangle (not touching the
    // vertex) along its normal.
    if (reach > 0 && s.maxGapFraction > 0) {
        Bins bins(points, tris, reach / s.maxGapFraction);
        for (std::size_t v = 0; v < nP; ++v) {
            if (t[v] <= 0) continue;
            const double len = t[v] / s.maxGapFraction;
            const V3 end = add(points[v], mul(len, normal[v]));
            V3 lo = points[v], hi = points[v];
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], end[k]);
                hi[k] = std::max(hi[k], end[k]);
            }
            double best = len;
            bins.query(lo, hi, [&](int tri) {
                const auto& tr = tris[static_cast<std::size_t>(tri)];
                if (tr[0] == static_cast<int>(v) || tr[1] == static_cast<int>(v) || tr[2] == static_cast<int>(v))
                    return;
                const double d =
                    rayTriangle(points[v], normal[v], points[static_cast<std::size_t>(tr[0])],
                                points[static_cast<std::size_t>(tr[1])], points[static_cast<std::size_t>(tr[2])]);
                if (d > 0) best = std::min(best, d);
            });
            if (best < len) {
                t[v] = s.maxGapFraction * best;
                ++stats.gapLimited;
            }
        }
    }

    // Taper towards the vertices that stay.
    for (int it = 0; it < s.nSmoothThickness; ++it) {
        std::vector<double> t2 = t;
        for (std::size_t v = 0; v < nP; ++v) {
            if (t[v] <= 0) continue;
            double m = 0;
            int n = 0;
            for (std::size_t q : nbr[v])
                if (isLayered[q]) {
                    m += t[q];
                    ++n;
                }
            if (n) t2[v] = std::min(t[v], 0.5 * (t[v] + m / n));
        }
        t.swap(t2);
    }

    // The thickness changes by at most maxSlope per unit length along the
    // surface (min-plus propagation from every vertex), so layers taper
    // over a distance that scales with their thickness, however small the
    // triangles are.
    auto limitSlope = [&]() {
        if (s.maxSlope <= 0) return;
        using Item = std::pair<double, std::size_t>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
        for (std::size_t v = 0; v < nP; ++v) heap.push({t[v], v});
        while (!heap.empty()) {
            const auto [tv, v] = heap.top();
            heap.pop();
            if (tv > t[v]) continue;
            for (std::size_t q : nbr[v]) {
                const double lim = tv + s.maxSlope * norm(sub(points[q], points[v]));
                if (lim < t[q]) {
                    t[q] = lim;
                    heap.push({lim, q});
                }
            }
        }
    };
    limitSlope();

    // Offset triangles must keep their orientation.
    auto offset = [&]() {
        std::vector<V3> q(nP);
        for (std::size_t v = 0; v < nP; ++v) q[v] = t[v] > 0 ? add(points[v], mul(t[v], normal[v])) : points[v];
        return q;
    };
    std::vector<V3> q = offset();
    for (int pass = 0;; ++pass) {
        std::vector<char> shrink(nP, 0);
        bool any = false;
        for (std::size_t f = 0; f < nT; ++f) {
            if (!layered[f]) continue;
            const auto& tr = tris[f];
            const V3& a = q[static_cast<std::size_t>(tr[0])];
            const V3 n = cross(sub(q[static_cast<std::size_t>(tr[1])], a), sub(q[static_cast<std::size_t>(tr[2])], a));
            const double m = norm(n);
            if (dot(n, triN[f]) > 0.2 * m && m > 0) continue;
            bool moved = false;
            for (int j = 0; j < 3; ++j) moved = moved || t[static_cast<std::size_t>(tr[j])] > 0;
            if (!moved) continue;  // the triangle itself (degenerate input)
            for (int j = 0; j < 3; ++j) shrink[static_cast<std::size_t>(tr[j])] = 1;
            any = true;
        }
        if (!any) break;
        ++stats.flipPasses;
        for (std::size_t v = 0; v < nP; ++v)
            if (shrink[v]) t[v] = pass < 10 ? 0.5 * t[v] : 0.0;
        limitSlope();
        q = offset();
    }

    for (std::size_t v = 0; v < nP; ++v) {
        if (isLayered[v] && t[v] <= 0) ++stats.stopped;
        thickness[v] = t[v];
    }
    return q;
}

}  // namespace vela::mesher
