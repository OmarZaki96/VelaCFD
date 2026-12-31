// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Offset surface for prism layers: see include/vela/mesh/surface_offset.hpp.
#include "vela/mesh/surface_offset.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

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

// Triangles binned by their bounding boxes on two sparse grids: small
// triangles (a finely triangulated part) on one eight times finer than the
// other, so a ray through them tests only those near its path.
class Bins {
public:
    Bins(const std::vector<V3>& pts, const std::vector<std::array<int, 3>>& tris, double cell) {
        lo_ = pts.empty() ? V3{0, 0, 0} : pts[0];
        V3 hi = lo_;
        for (const V3& p : pts)
            for (int k = 0; k < 3; ++k) {
                lo_[k] = std::min(lo_[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        double ext = 0;
        for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo_[k]);
        h_[0] = std::max(cell, ext / 256.0 + 1e-300);
        h_[1] = h_[0] / 8;
        for (std::size_t t = 0; t < tris.size(); ++t) {
            V3 a = pts[static_cast<std::size_t>(tris[t][0])], b = a;
            for (int j = 1; j < 3; ++j)
                for (int k = 0; k < 3; ++k) {
                    a[k] = std::min(a[k], pts[static_cast<std::size_t>(tris[t][j])][k]);
                    b[k] = std::max(b[k], pts[static_cast<std::size_t>(tris[t][j])][k]);
                }
            double size = 0;
            for (int k = 0; k < 3; ++k) size = std::max(size, b[k] - a[k]);
            const int g = size <= 2 * h_[1] ? 1 : 0;
            forBins(g, a, b, [&](std::uint64_t i) { bins_[g][i].push_back(static_cast<int>(t)); });
        }
        mark_.assign(tris.size(), 0);
    }
    // Triangles whose bins the segment o + s d (0 <= s <= len) passes,
    // each once: the segment in pieces a bin long, each piece's box.
    template <class F>
    void queryRay(const V3& o, const V3& d, double len, F&& f) {
        ++stamp_;
        for (int g = 0; g < 2; ++g) {
            if (bins_[g].empty()) continue;
            const int n = std::max(1, static_cast<int>(std::ceil(len / h_[g])));
            for (int i = 0; i < n; ++i) {
                const V3 a = add(o, mul(len * i / n, d)), b = add(o, mul(len * (i + 1) / n, d));
                V3 lo = a, hi = a;
                for (int k = 0; k < 3; ++k) {
                    lo[k] = std::min(a[k], b[k]);
                    hi[k] = std::max(a[k], b[k]);
                }
                forBins(g, lo, hi, [&](std::uint64_t key) {
                    const auto it = bins_[g].find(key);
                    if (it == bins_[g].end()) return;
                    for (int t : it->second) {
                        if (mark_[static_cast<std::size_t>(t)] == stamp_) continue;
                        mark_[static_cast<std::size_t>(t)] = stamp_;
                        f(t);
                    }
                });
            }
        }
    }

private:
    template <class F>
    void forBins(int g, const V3& a, const V3& b, F&& f) const {
        long i0[3], i1[3];
        for (int k = 0; k < 3; ++k) {
            i0[k] = static_cast<long>(std::floor((a[k] - lo_[k]) / h_[g]));
            i1[k] = static_cast<long>(std::floor((b[k] - lo_[k]) / h_[g]));
        }
        for (long z = i0[2]; z <= i1[2]; ++z)
            for (long y = i0[1]; y <= i1[1]; ++y)
                for (long x = i0[0]; x <= i1[0]; ++x)
                    f((static_cast<std::uint64_t>(x + (1 << 20)) << 42) |
                      (static_cast<std::uint64_t>(y + (1 << 20)) << 21) | static_cast<std::uint64_t>(z + (1 << 20)));
    }
    V3 lo_{};
    double h_[2] = {1, 1};
    std::unordered_map<std::uint64_t, std::vector<int>> bins_[2];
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
    // Without mitred corners: how much of the sharp convex edge length lies
    // between faces that stay flat (within 1 degree) out to 2 layer
    // thicknesses, as on boxes and buildings (a hint for the caller).
    if (!s.mitre) {
        std::vector<std::vector<std::size_t>> tnb(nT);
        for (const auto& [e, ts] : edges)
            if (ts.size() == 2) {
                tnb[ts[0]].push_back(ts[1]);
                tnb[ts[1]].push_back(ts[0]);
            }
        std::vector<std::size_t> mark(nT, 0);
        std::size_t markNow = 0;
        const double cos1 = std::cos(3.14159265358979323846 / 180.0);
        auto flatFrom = [&](std::size_t t0, const V3& p, double need) {
            ++markNow;
            std::vector<std::size_t> stack{t0};
            mark[t0] = markNow;
            std::size_t visited = 0;
            while (!stack.empty() && ++visited < 4000) {
                const std::size_t t = stack.back();
                stack.pop_back();
                for (int j = 0; j < 3; ++j)
                    if (norm(sub(points[static_cast<std::size_t>(tris[t][j])], p)) >= need) return true;
                for (std::size_t q : tnb[t])
                    if (layered[q] && mark[q] != markNow && dot(triN[q], triN[t0]) >= cos1) {
                        mark[q] = markNow;
                        stack.push_back(q);
                    }
            }
            return false;
        };
        const double cos60 = 0.5;
        for (const auto& [e, ts] : edges) {
            if (ts.size() != 2 || !layered[ts[0]] || !layered[ts[1]]) continue;
            if (dot(triN[ts[0]], triN[ts[1]]) >= cos60) continue;
            int far = -1;
            for (int j = 0; j < 3; ++j) {
                const int q = tris[ts[1]][j];
                if (q != e.first && q != e.second) far = q;
            }
            const auto a = static_cast<std::size_t>(e.first), b = static_cast<std::size_t>(e.second);
            if (dot(triN[ts[0]], sub(points[static_cast<std::size_t>(far)], points[a])) >= 0) continue;  // concave
            const double len = norm(sub(points[b], points[a]));
            stats.sharpConvexLength += len;
            const V3 mid = mul(0.5, add(points[a], points[b]));
            const double need = 2 * std::max(thickness[a], thickness[b]);
            if (need > 0 && flatFrom(ts[0], mid, need) && flatFrom(ts[1], mid, need)) stats.flatSharpLength += len;
        }
    }
    // Mitred vertices: the face planes meeting there (clusters of the
    // incident layered triangles' normals, angle-weighted) and the
    // displacement per unit thickness that is 1 from each of them.
    std::vector<char> sharp(nP, 0);
    std::vector<V3> mitreDir(nP, V3{0, 0, 0});
    stats.mitredVertex.assign(nP, 0);
    if (s.mitre) {
        const double cosM = std::cos(s.mitreAngle * 3.14159265358979323846 / 180.0);
        std::vector<std::vector<std::size_t>> vt(nP);
        for (std::size_t t = 0; t < nT; ++t)
            if (layered[t])
                for (int j = 0; j < 3; ++j) vt[static_cast<std::size_t>(tris[t][j])].push_back(t);
        // Edge neighbours of each triangle, for the flatness test.
        std::vector<std::vector<std::size_t>> tn;
        if (s.mitreFlatSpan > 0) {
            tn.resize(nT);
            for (const auto& [e, ts] : edges)
                if (ts.size() == 2) {
                    tn[ts[0]].push_back(ts[1]);
                    tn[ts[1]].push_back(ts[0]);
                }
        }
        const double cosFlat = std::cos(s.mitreFlatAngle * 3.14159265358979323846 / 180.0);
        std::vector<std::size_t> stamp(s.mitreFlatSpan > 0 ? nT : 0, 0);
        std::size_t stampNow = 0;
        // Every plane's flat, edge-connected patch of layered triangles
        // reaches mitreFlatSpan thicknesses from v.
        auto flatAround = [&](std::size_t v, const std::vector<V3>& planes) {
            const double need = s.mitreFlatSpan * std::max(0.0, thickness[v]);
            if (!(need > 0)) return false;
            const V3& p = points[v];
            for (V3 n : planes) {
                const double m = norm(n);
                if (!(m > 0)) return false;
                n = mul(1.0 / m, n);
                ++stampNow;
                std::vector<std::size_t> stack;
                for (std::size_t t : vt[v])
                    if (dot(triN[t], n) >= cosFlat) {
                        stack.push_back(t);
                        stamp[t] = stampNow;
                    }
                bool reached = false;
                std::size_t visited = 0;
                while (!stack.empty() && !reached && ++visited < 4000) {
                    const std::size_t t = stack.back();
                    stack.pop_back();
                    for (int j = 0; j < 3 && !reached; ++j)
                        reached = norm(sub(points[static_cast<std::size_t>(tris[t][j])], p)) >= need;
                    for (std::size_t q : tn[t])
                        if (layered[q] && stamp[q] != stampNow && dot(triN[q], n) >= cosFlat) {
                            stamp[q] = stampNow;
                            stack.push_back(q);
                        }
                }
                if (!reached) return false;
            }
            return true;
        };
        for (std::size_t v = 0; v < nP; ++v) {
            if (!isLayered[v] || stop[v]) continue;
            std::vector<V3> planes;  // angle-weighted sums
            for (std::size_t t : vt[v]) {
                int j = 0;
                while (tris[t][j] != static_cast<int>(v)) ++j;
                const V3& p = points[v];
                const V3 e1 = sub(points[static_cast<std::size_t>(tris[t][(j + 1) % 3])], p);
                const V3 e2 = sub(points[static_cast<std::size_t>(tris[t][(j + 2) % 3])], p);
                const double c = dot(e1, e2) / std::max(1e-300, norm(e1) * norm(e2));
                const V3 w = mul(std::acos(std::clamp(c, -1.0, 1.0)), triN[t]);
                bool placed = false;
                for (V3& pl : planes) {
                    const double m = norm(pl);
                    if (m > 0 && dot(pl, triN[t]) >= cosM * m) {
                        pl = add(pl, w);
                        placed = true;
                        break;
                    }
                }
                if (!placed) planes.push_back(w);
            }
            if (planes.size() < 2) continue;
            if (s.mitreFlatSpan > 0 && !flatAround(v, planes)) continue;
            // Least squares n_i . d = 1 (normal equations, a little
            // regularised along the mean normal for two planes).
            double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, b[3] = {0, 0, 0};
            for (V3 n : planes) {
                const double m = norm(n);
                if (m <= 0) continue;
                n = mul(1.0 / m, n);
                for (int i = 0; i < 3; ++i) {
                    b[i] += n[i];
                    for (int k = 0; k < 3; ++k) A[i][k] += n[i] * n[k];
                }
            }
            for (int i = 0; i < 3; ++i) A[i][i] += 1e-9;
            const double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
                               A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
                               A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
            if (std::abs(det) < 1e-12) continue;
            V3 d{};
            for (int c = 0; c < 3; ++c) {
                double M[3][3];
                for (int i = 0; i < 3; ++i)
                    for (int k = 0; k < 3; ++k) M[i][k] = k == c ? b[i] : A[i][k];
                d[static_cast<std::size_t>(c)] = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
                                                  M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
                                                  M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) /
                                                 det;
            }
            // Mitres longer than 2.5 thicknesses (edges turning by more
            // than ~132 degrees) are left to the smoothed normal.
            const double len = norm(d);
            if (!(len > 0) || len > 2.5 || dot(d, normal[v]) <= 0) continue;
            sharp[v] = 1;
            ++stats.mitred;
            stats.mitredVertex[v] = 1;
            mitreDir[v] = d;
        }
    }
    for (int it = 0; it < s.nSmoothNormals; ++it) {
        std::vector<V3> n2 = normal;
        for (std::size_t v = 0; v < nP; ++v) {
            if (!isLayered[v] || sharp[v]) continue;
            V3 m = normal[v];
            for (std::size_t q : nbr[v])
                if (isLayered[q] && !sharp[q]) m = add(m, normal[q]);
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
        // Bins about one mean reach across (by the largest, a few thick
        // layers far from a finely triangulated part made bins holding
        // most of its triangles); longer rays just cross more bins.
        double sumT = 0;
        std::size_t nT0 = 0;
        for (double x : t)
            if (x > 0) {
                sumT += x;
                ++nT0;
            }
        Bins bins(points, tris, sumT / static_cast<double>(std::max<std::size_t>(1, nT0)) / s.maxGapFraction);
        for (std::size_t v = 0; v < nP; ++v) {
            if (t[v] <= 0) continue;
            const double len = t[v] / s.maxGapFraction;
            double best = len;
            bins.queryRay(points[v], normal[v], len, [&](int tri) {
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
    // seeds: the vertices whose thickness went down since the last call
    // (from a state that already meets the limit only those can push it
    // anywhere: the same result as starting from every vertex); empty:
    // all.
    auto limitSlope = [&](const std::vector<std::size_t>& seeds) {
        if (s.maxSlope <= 0) return;
        using Item = std::pair<double, std::size_t>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
        if (seeds.empty())
            for (std::size_t v = 0; v < nP; ++v) heap.push({t[v], v});
        else
            for (std::size_t v : seeds) heap.push({t[v], v});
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
    limitSlope({});

    // Offset triangles must keep their orientation.
    auto offset = [&]() {
        std::vector<V3> q(nP);
        for (std::size_t v = 0; v < nP; ++v)
            q[v] = t[v] > 0 ? add(points[v], mul(t[v], sharp[v] ? mitreDir[v] : normal[v])) : points[v];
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
        std::vector<std::size_t> seeds;
        for (std::size_t v = 0; v < nP; ++v)
            if (shrink[v] && t[v] > 0) {
                t[v] = pass < 10 ? 0.5 * t[v] : 0.0;
                seeds.push_back(v);
            }
        if (!seeds.empty()) limitSlope(seeds);
        q = offset();
    }

    for (std::size_t v = 0; v < nP; ++v) {
        if (isLayered[v] && t[v] <= 0) ++stats.stopped;
        thickness[v] = t[v];
    }
    return q;
}

}  // namespace vela::mesher
