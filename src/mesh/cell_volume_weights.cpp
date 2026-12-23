// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/mesh/cell_volume_weights.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_map>

namespace vela {

namespace {

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

using Tet = std::array<D3, 4>;

struct Box {
    D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    void add(D3 p) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    bool overlaps(const Box& o) const {
        return lo.x <= o.hi.x && o.lo.x <= hi.x && lo.y <= o.hi.y && o.lo.y <= hi.y && lo.z <= o.hi.z && o.lo.z <= hi.z;
    }
};

double tetVolume(const Tet& t) { return dot(t[1] - t[0], cross(t[2] - t[0], t[3] - t[0])) / 6.0; }

// Keeps the part of tetrahedron t where dot(n, x) <= d, as up to three
// tetrahedra appended to out.
void clipTet(const Tet& t, D3 n, double d, std::vector<Tet>& out) {
    std::array<double, 4> s;
    int in[4], o[4], ni = 0, no = 0;
    for (int k = 0; k < 4; ++k) {
        s[static_cast<std::size_t>(k)] = dot(n, t[static_cast<std::size_t>(k)]) - d;
        if (s[static_cast<std::size_t>(k)] <= 0)
            in[ni++] = k;
        else
            o[no++] = k;
    }
    if (no == 0) {
        out.push_back(t);
        return;
    }
    if (ni == 0) return;
    const auto cut = [&](int i, int j) {
        const double si = s[static_cast<std::size_t>(i)], sj = s[static_cast<std::size_t>(j)];
        const D3 a = t[static_cast<std::size_t>(i)], b = t[static_cast<std::size_t>(j)];
        return a + (si / (si - sj)) * (b - a);
    };
    const auto P = [&](int i) { return t[static_cast<std::size_t>(i)]; };
    // Triangular prism with bottom (a0,a1,a2), top (b0,b1,b2), planar sides.
    const auto prism = [&](D3 a0, D3 a1, D3 a2, D3 b0, D3 b1, D3 b2) {
        out.push_back({a0, a1, a2, b0});
        out.push_back({a1, a2, b0, b1});
        out.push_back({a2, b0, b1, b2});
    };
    if (ni == 1) {
        out.push_back({P(in[0]), cut(in[0], o[0]), cut(in[0], o[1]), cut(in[0], o[2])});
    } else if (ni == 3) {
        prism(P(in[0]), P(in[1]), P(in[2]), cut(in[0], o[0]), cut(in[1], o[0]), cut(in[2], o[0]));
    } else {
        prism(P(in[0]), cut(in[0], o[0]), cut(in[0], o[1]), P(in[1]), cut(in[1], o[0]), cut(in[1], o[1]));
    }
}

double overlap(const Tet& a, const Tet& b) {
    std::vector<Tet> cur{b}, next;
    // The four planes of a, oriented outwards.
    static const int idx[4][4] = {{0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 3, 1}, {1, 2, 3, 0}};
    for (const auto& q : idx) {
        D3 n = cross(a[q[1]] - a[q[0]], a[q[2]] - a[q[0]]);
        const double len = std::sqrt(dot(n, n));
        if (len == 0) return 0;
        n = (1.0 / len) * n;
        double d = dot(n, a[q[0]]);
        if (dot(n, a[q[3]]) > d) {
            n = -1.0 * n;
            d = -d;
        }
        next.clear();
        for (const Tet& t : cur) clipTet(t, n, d, next);
        std::swap(cur, next);
        if (cur.empty()) return 0;
    }
    double v = 0;
    for (const Tet& t : cur) v += std::abs(tetVolume(t));
    return v;
}

D3 point(const PolyMesh& m, label p) {
    const Vec3& v = m.points[static_cast<std::size_t>(p)];
    return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)};
}

// Tetrahedra of every cell: per face, the fan from its first point,
// joined to the mean of the cell's points.
struct CellTets {
    std::vector<label> offsets;
    std::vector<Tet> tets;
    std::vector<Box> tetBoxes;
    std::vector<Box> cellBoxes;
};

CellTets decompose(const PolyMesh& m) {
    const label nc = m.nCells;
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nc));
    for (label f = 0; f < m.nFaces(); ++f) {
        cellFaces[static_cast<std::size_t>(m.owner[f])].push_back(f);
        if (f < m.nInternalFaces()) cellFaces[static_cast<std::size_t>(m.neighbour[f])].push_back(f);
    }
    CellTets ct;
    ct.offsets.assign(static_cast<std::size_t>(nc) + 1, 0);
    ct.cellBoxes.resize(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) {
        D3 apex;
        label np = 0;
        Box& cb = ct.cellBoxes[static_cast<std::size_t>(c)];
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            const label* fv = m.face(f);
            for (label k = 0; k < m.faceSize(f); ++k) {
                apex = apex + point(m, fv[k]);
                cb.add(point(m, fv[k]));
                ++np;
            }
        }
        apex = (1.0 / static_cast<double>(np)) * apex;
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            const label* fv = m.face(f);
            const label n = m.faceSize(f);
            for (label k = 1; k + 1 < n; ++k) {
                Tet t{point(m, fv[0]), point(m, fv[k]), point(m, fv[k + 1]), apex};
                Box b;
                for (const D3& p : t) b.add(p);
                ct.tets.push_back(t);
                ct.tetBoxes.push_back(b);
            }
        }
        ct.offsets[static_cast<std::size_t>(c) + 1] = static_cast<label>(ct.tets.size());
    }
    return ct;
}

}  // namespace

double tetTetOverlapVolume(const double (*a)[3], const double (*b)[3]) {
    Tet ta, tb;
    for (int k = 0; k < 4; ++k) {
        ta[static_cast<std::size_t>(k)] = {a[k][0], a[k][1], a[k][2]};
        tb[static_cast<std::size_t>(k)] = {b[k][0], b[k][1], b[k][2]};
    }
    return overlap(ta, tb);
}

CellVolumeWeights cellVolumeWeights(const PolyMesh& target, const PolyMesh& source, OverlapTolerance tol) {
    const CellTets T = decompose(target), S = decompose(source);
    const label nt = target.nCells, ns = source.nCells;
    // Uniform bucket grid of the source cells' boxes.
    Box all;
    double meanSize = 0;
    for (const Box& b : S.cellBoxes) {
        all.add(b.lo);
        all.add(b.hi);
        meanSize += std::cbrt(std::max(1e-300, (b.hi.x - b.lo.x) * (b.hi.y - b.lo.y) * (b.hi.z - b.lo.z)));
    }
    meanSize = ns > 0 ? std::max(meanSize / static_cast<double>(ns), 1e-300) : 1.0;
    const auto bucket = [&](double v, double lo) { return static_cast<long long>(std::floor((v - lo) / meanSize)); };
    std::unordered_map<long long, std::vector<label>> grid;
    const auto key = [](long long i, long long j, long long k) {
        return (i * 73856093LL) ^ (j * 19349663LL) ^ (k * 83492791LL);
    };
    for (label s = 0; s < ns; ++s) {
        const Box& b = S.cellBoxes[static_cast<std::size_t>(s)];
        for (long long i = bucket(b.lo.x, all.lo.x); i <= bucket(b.hi.x, all.lo.x); ++i)
            for (long long j = bucket(b.lo.y, all.lo.y); j <= bucket(b.hi.y, all.lo.y); ++j)
                for (long long k = bucket(b.lo.z, all.lo.z); k <= bucket(b.hi.z, all.lo.z); ++k)
                    grid[key(i, j, k)].push_back(s);
    }
    // Cell volumes (sums of the tetrahedra): overlaps below 1e-6 of the
    // smaller cell are dropped, so that cells that only touch (round-off
    // volumes) are not mapped, as OpenFOAM's meshToMesh.
    const auto volumes = [](const CellTets& ct, label n) {
        std::vector<double> V(static_cast<std::size_t>(n), 0.0);
        for (label c = 0; c < n; ++c)
            for (label a = ct.offsets[static_cast<std::size_t>(c)]; a < ct.offsets[static_cast<std::size_t>(c) + 1];
                 ++a) {
                const Tet& q = ct.tets[static_cast<std::size_t>(a)];
                V[static_cast<std::size_t>(c)] += std::abs(dot(q[1] - q[0], cross(q[2] - q[0], q[3] - q[0]))) / 6;
            }
        return V;
    };
    const std::vector<double> VT = volumes(T, nt), VS = volumes(S, ns);
    CellVolumeWeights w;
    w.targetVolumes = VT;
    w.offsets.assign(static_cast<std::size_t>(nt) + 1, 0);
    std::vector<label> cand;
    for (label t = 0; t < nt; ++t) {
        const Box& tb = T.cellBoxes[static_cast<std::size_t>(t)];
        cand.clear();
        if (tb.overlaps(all)) {
            for (long long i = bucket(std::max(tb.lo.x, all.lo.x), all.lo.x);
                 i <= bucket(std::min(tb.hi.x, all.hi.x), all.lo.x); ++i)
                for (long long j = bucket(std::max(tb.lo.y, all.lo.y), all.lo.y);
                     j <= bucket(std::min(tb.hi.y, all.hi.y), all.lo.y); ++j)
                    for (long long k = bucket(std::max(tb.lo.z, all.lo.z), all.lo.z);
                         k <= bucket(std::min(tb.hi.z, all.hi.z), all.lo.z); ++k) {
                        auto it = grid.find(key(i, j, k));
                        if (it == grid.end()) continue;
                        for (label s : it->second)
                            if (S.cellBoxes[static_cast<std::size_t>(s)].overlaps(tb)) cand.push_back(s);
                    }
        }
        std::sort(cand.begin(), cand.end());
        cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
        const std::size_t first = w.cells.size();
        double sum = 0;
        for (label s : cand) {
            double v = 0;
            for (label a = T.offsets[static_cast<std::size_t>(t)]; a < T.offsets[static_cast<std::size_t>(t) + 1]; ++a)
                for (label b = S.offsets[static_cast<std::size_t>(s)]; b < S.offsets[static_cast<std::size_t>(s) + 1];
                     ++b) {
                    if (!T.tetBoxes[static_cast<std::size_t>(a)].overlaps(S.tetBoxes[static_cast<std::size_t>(b)]))
                        continue;
                    v += overlap(T.tets[static_cast<std::size_t>(a)], S.tets[static_cast<std::size_t>(b)]);
                }
            const double vt = VT[static_cast<std::size_t>(t)], vs = VS[static_cast<std::size_t>(s)];
            const double ref = tol == OverlapTolerance::target   ? vt
                               : tol == OverlapTolerance::source ? vs
                                                                 : std::min(vt, vs);
            if (v > 1e-6 * ref) {
                w.cells.push_back(s);
                w.volumes.push_back(v);
                sum += v;
            }
        }
        for (std::size_t k = first; k < w.cells.size(); ++k) w.weights.push_back(w.volumes[k] / sum);
        w.offsets[static_cast<std::size_t>(t) + 1] = static_cast<label>(w.cells.size());
    }
    return w;
}

}  // namespace vela
