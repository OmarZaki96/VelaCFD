// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's levelSetFraction / levelSetAverage (cutTriTet): the cells'
// tets (face triangles with the cell centre, OpenFOAM 13's base points) and
// boundary faces' triangles about their centres, cut by a level set given
// at the centres and the points. Shared by setWaves and the wave boundary
// conditions and fvModels.

#include "vela/fv/level_set13.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "vela/core/host_parallel.hpp"
#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/io/notices.hpp"

namespace vela::fv::waves13 {

using P = P3;

namespace {

[[noreturn]] void refuse(const std::string& msg) { io::refuse("levelSet", msg); }

P sub(const P& a, const P& b) { return P{a.x - b.x, a.y - b.y, a.z - b.z}; }
P cross(const P& a, const P& b) { return P{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double dot(const P& a, const P& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
// (1 - f) a + f b, as OpenFOAM's cut interpolation.
double lerp(double a, double b, double f) { return (1 - f) * a + f * b; }
P lerp(const P& a, const P& b, double f) {
    return P{(1 - f) * a.x + f * b.x, (1 - f) * a.y + f * b.y, (1 - f) * a.z + f * b.z};
}

// tetrahedron::mag (signed) and triangle::mag.
double tetVolume(const std::array<P, 4>& p) {
    return (1.0 / 6.0) * dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), sub(p[3], p[0]));
}
double triArea(const std::array<P, 3>& p) {
    const P c = cross(sub(p[1], p[0]), sub(p[2], p[0]));
    const P a{0.5 * c.x, 0.5 * c.y, 0.5 * c.z};
    return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
}

// ---------------------------------------------------------------- cuts
//
// An operation on the parts a cut leaves on one side: nothing (none), the
// measure (volume or area), or the measure-weighted average of vertex
// values (integrate). Results carry a "zero" flag: OpenFOAM's noOp returns
// zero, which adds without changing the other side's value.

template <class T>
struct R {
    T v{};
    bool zero = true;
};
inline double addT(double a, double b) { return a + b; }
inline P addT(const P& a, const P& b) { return P{a.x + b.x, a.y + b.y, a.z + b.z}; }
template <class T>
R<T> operator+(const R<T>& a, const R<T>& b) {
    if (a.zero) return b;
    if (b.zero) return a;
    return R<T>{addT(a.v, b.v), false};
}

inline double scaleT(double s, double x) { return s * x; }
inline P scaleT(double s, const P& x) { return P{s * x.x, s * x.y, s * x.z}; }
inline double divT(double x, double d) { return x / d; }
inline P divT(const P& x, double d) { return P{x.x / d, x.y / d, x.z / d}; }

enum class OpKind { none, measure, integrate };

template <class T, std::size_t N>
struct Op {
    OpKind kind = OpKind::none;
    std::array<T, N> x{};  // vertex values (integrate)
};

template <class T, std::size_t N, std::size_t M>
Op<T, M> remap(const Op<T, N>& op, const std::array<T, M>& x) {
    Op<T, M> r;
    r.kind = op.kind;
    r.x = x;
    return r;
}

template <class T, std::size_t N, std::size_t M>
std::array<T, M> reorder(const std::array<T, N>& x, const std::array<int, M>& idx) {
    std::array<T, M> r{};
    for (std::size_t i = 0; i < M; ++i) r[i] = x[static_cast<std::size_t>(idx[i])];
    return r;
}

// Op applied to a tet / triangle.
template <class T>
R<T> applyTet(const Op<T, 4>& op, const std::array<P, 4>& p) {
    if (op.kind == OpKind::none) return {};
    const double v = tetVolume(p);
    if constexpr (std::is_same_v<T, double>) {
        if (op.kind == OpKind::measure) return R<T>{v, false};
    }
    const T s = addT(addT(addT(op.x[0], op.x[1]), op.x[2]), op.x[3]);
    return R<T>{divT(scaleT(v, s), 4), false};
}
template <class T>
R<T> applyTri(const Op<T, 3>& op, const std::array<P, 3>& p) {
    if (op.kind == OpKind::none) return {};
    const double a = triArea(p);
    if constexpr (std::is_same_v<T, double>) {
        if (op.kind == OpKind::measure) return R<T>{a, false};
    }
    const T s = addT(addT(op.x[0], op.x[1]), op.x[2]);
    return R<T>{divT(scaleT(a, s), 3), false};
}
// The op with nothing to apply to: zero, or a measure's 0.
template <class T, std::size_t N>
R<T> applyNone(const Op<T, N>& op) {
    if (op.kind == OpKind::none) return {};
    return R<T>{T{}, false};
}

template <class X>
X lerpX(const X& a, const X& b, double f) {
    if constexpr (std::is_same_v<X, double>) {
        return lerp(a, b, f);
    } else {
        return lerp(a, b, f);
    }
}

// Sub-shapes of a cut tet (vertex lists) for points and values alike.
template <class X>
std::array<X, 4> cutTetTet(const std::array<X, 4>& x, const std::array<double, 3>& f) {
    std::array<X, 4> r{};
    r[0] = x[0];
    for (int i = 0; i < 3; ++i)
        r[static_cast<std::size_t>(i + 1)] =
            lerpX(x[0], x[static_cast<std::size_t>(i + 1)], f[static_cast<std::size_t>(i)]);
    return r;
}
template <class X>
std::array<X, 6> cutTetPrism0(const std::array<X, 4>& x, const std::array<double, 3>& f) {
    std::array<X, 6> r{};
    for (int i = 0; i < 3; ++i) {
        const auto u = static_cast<std::size_t>(i);
        r[u] = lerpX(x[0], x[u + 1], f[u]);
        r[u + 3] = x[u + 1];
    }
    return r;
}
template <class X>
std::array<X, 6> cutTetPrism01(const std::array<X, 4>& x, const std::array<double, 4>& f) {
    std::array<X, 6> r{};
    for (std::size_t i = 0; i < 2; ++i) {
        r[3 * i] = x[i];
        for (std::size_t j = 0; j < 2; ++j) r[3 * i + j + 1] = lerpX(x[i], x[j + 2], f[2 * i + j]);
    }
    return r;
}
template <class X>
std::array<X, 6> cutTetPrism23(const std::array<X, 4>& x, const std::array<double, 4>& f) {
    std::array<X, 6> r = cutTetPrism01(x, f);
    r[0] = x[2];
    r[3] = x[3];
    std::swap(r[2], r[4]);
    return r;
}
template <class X>
std::array<X, 3> cutTriTri(const std::array<X, 3>& x, const std::array<double, 2>& f) {
    std::array<X, 3> r{};
    r[0] = x[0];
    for (std::size_t i = 0; i < 2; ++i) r[i + 1] = lerpX(x[0], x[i + 1], f[i]);
    return r;
}
template <class X>
std::array<X, 4> cutTriQuad(const std::array<X, 3>& x, const std::array<double, 2>& f) {
    std::array<X, 4> r{};
    for (std::size_t i = 0; i < 2; ++i) {
        r[i] = x[i + 1];
        r[3 - i] = lerpX(x[0], x[i + 1], f[i]);
    }
    return r;
}

template <class T>
R<T> prismOp(const Op<T, 6>& op, const std::array<P, 6>& p) {
    static const std::array<std::array<int, 4>, 3> I = {{{0, 1, 2, 4}, {0, 2, 5, 4}, {0, 4, 5, 3}}};
    R<T> r = applyTet(remap(op, reorder(op.x, I[0])), reorder(p, I[0]));
    r = r + applyTet(remap(op, reorder(op.x, I[1])), reorder(p, I[1]));
    r = r + applyTet(remap(op, reorder(op.x, I[2])), reorder(p, I[2]));
    return r;
}
template <class T>
R<T> quadOp(const Op<T, 4>& op, const std::array<P, 4>& p) {
    static const std::array<std::array<int, 3>, 2> I = {{{0, 1, 2}, {0, 2, 3}}};
    R<T> r = applyTri(remap(op, reorder(op.x, I[0])), reorder(p, I[0]));
    return r + applyTri(remap(op, reorder(op.x, I[1])), reorder(p, I[1]));
}

// cutTriTet's tetCut.
template <class T>
R<T> tetCut(const std::array<P, 4>& tet, const std::array<double, 4>& level, const Op<T, 4>& above,
            const Op<T, 4>& below) {
    double lmin = 1e308, lmax = -1e308;
    for (double l : level) {
        lmin = std::min(lmin, l);
        lmax = std::max(lmax, l);
    }
    if (lmin == 0 && lmax == 0) return applyNone(above) + applyNone(below);
    if (lmin >= 0) return applyTet(above, tet) + applyNone(below);
    if (lmax <= 0) return applyNone(above) + applyTet(below, tet);
    std::array<int, 4> idx{0, 1, 2, 3};
    bool signChange = false;
    int i = 0, j = 3;
    while (true) {
        while (i < j && level[static_cast<std::size_t>(idx[static_cast<std::size_t>(i)])] > 0) ++i;
        while (j > i && level[static_cast<std::size_t>(idx[static_cast<std::size_t>(j)])] <= 0) --j;
        if (i == j) break;
        std::swap(idx[static_cast<std::size_t>(i)], idx[static_cast<std::size_t>(j)]);
        signChange = !signChange;
    }
    int n = i;
    if (n > 2) {
        n = 4 - n;
        for (std::size_t k = 0; k < 2; ++k) std::swap(idx[k], idx[3 - k]);
    }
    if (signChange) std::swap(idx[2], idx[3]);
    const std::array<P, 4> p = reorder(tet, idx);
    const std::array<double, 4> l = reorder(level, idx);
    const Op<T, 4> a = remap(above, reorder(above.x, idx));
    const Op<T, 4> b = remap(below, reorder(below.x, idx));
    if (n == 1) {
        std::array<double, 3> f{};
        for (std::size_t k = 0; k < 3; ++k) f[k] = l[0] / (l[0] - l[k + 1]);
        auto tetPart = [&](const Op<T, 4>& op) { return applyTet(remap(op, cutTetTet(op.x, f)), cutTetTet(p, f)); };
        auto prismPart = [&](const Op<T, 4>& op) {
            return prismOp(remap(op, cutTetPrism0(op.x, f)), cutTetPrism0(p, f));
        };
        if (l[0] > 0) return tetPart(a) + prismPart(b);
        return prismPart(a) + tetPart(b);
    }
    if (n == 2) {
        std::array<double, 4> f{};
        for (std::size_t ii = 0; ii < 2; ++ii)
            for (std::size_t jj = 0; jj < 2; ++jj) f[2 * ii + jj] = l[ii] / (l[ii] - l[jj + 2]);
        auto p01 = [&](const Op<T, 4>& op) { return prismOp(remap(op, cutTetPrism01(op.x, f)), cutTetPrism01(p, f)); };
        auto p23 = [&](const Op<T, 4>& op) { return prismOp(remap(op, cutTetPrism23(op.x, f)), cutTetPrism23(p, f)); };
        if (l[0] > 0) return p01(a) + p23(b);
        return p23(a) + p01(b);
    }
    refuse("a tet cut with an unexpected number of vertices above the level set");
}

// cutTriTet's triCut.
template <class T>
R<T> triCut(const std::array<P, 3>& tri, const std::array<double, 3>& level, const Op<T, 3>& above,
            const Op<T, 3>& below) {
    if (level[0] == 0 && level[1] == 0 && level[2] == 0) return applyNone(above) + applyNone(below);
    if (level[0] >= 0 && level[1] >= 0 && level[2] >= 0) return applyTri(above, tri) + applyNone(below);
    if (level[0] <= 0 && level[1] <= 0 && level[2] <= 0) return applyNone(above) + applyTri(below, tri);
    std::array<int, 3> idx{0, 1, 2};
    int i;
    for (i = 0; i < 3; ++i) {
        if (level[static_cast<std::size_t>((i + 1) % 3)] * level[static_cast<std::size_t>((i + 2) % 3)] >= 0) {
            std::swap(idx[0], idx[static_cast<std::size_t>(i)]);
            break;
        }
    }
    if (i == 3) refuse("a triangle cut with an unexpected number of vertices above the level set");
    if (idx[0] != 0) std::swap(idx[1], idx[2]);
    const std::array<P, 3> p = reorder(tri, idx);
    const std::array<double, 3> l = reorder(level, idx);
    const Op<T, 3> a = remap(above, reorder(above.x, idx));
    const Op<T, 3> b = remap(below, reorder(below.x, idx));
    std::array<double, 2> f{};
    for (std::size_t k = 0; k < 2; ++k) f[k] = l[0] / (l[0] - l[k + 1]);
    auto triPart = [&](const Op<T, 3>& op) { return applyTri(remap(op, cutTriTri(op.x, f)), cutTriTri(p, f)); };
    auto quadPart = [&](const Op<T, 3>& op) { return quadOp(remap(op, cutTriQuad(op.x, f)), cutTriQuad(p, f)); };
    if (l[0] > 0) return triPart(a) + quadPart(b);
    return quadPart(a) + triPart(b);
}

template <class T>
T valueOf(const R<T>& r) {
    return r.zero ? T{} : r.v;
}

}  // namespace

P3 toP(const Vec3& v) { return P3{double(v.x), double(v.y), double(v.z)}; }

namespace {

// OpenFOAM's polyMesh::tetBasePtIs: found once, from the points the mesh has
// when they are first needed, and kept while the points move (only a
// topology change drops them). The first need can be the start fields (OpenFOAM
// 14's waveAlpha and waveVelocity field functions, on the mesh as read) or,
// after the first move, the wave forcing; the run keeps that decomposition.
struct KeptBasePoints {
    label nPoints = -1, nFaces = -1;
    std::size_t topology = 0;
    std::vector<label> base;
};
// One per mesh (regions have their own).
std::vector<KeptBasePoints>& keptBasePoints() {
    thread_local std::vector<KeptBasePoints> k;  // per run (vela ensemble runs one case a thread)
    return k;
}
std::size_t topologyHash(const PolyMesh& m) {
    std::size_t h = std::hash<label>()(m.nCells);
    const auto mix = [&h](label v) { h ^= std::hash<label>()(v) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); };
    for (label f = 0; f < m.nFaces(); ++f) {
        mix(m.owner[static_cast<std::size_t>(f)]);
        const label* fv = m.face(f);
        for (label i = 0; i < m.faceSize(f); ++i) mix(fv[i]);
    }
    return h;
}

}  // namespace

WaveMesh::WaveMesh(const PolyMesh& m, const MeshGeometry& g, bool tets) : mesh(m), geo(&g) {
    if (tets) {
        const std::size_t topology = topologyHash(m);
        const auto np = static_cast<label>(m.points.size());
        std::vector<KeptBasePoints>& all = keptBasePoints();
        const auto it = std::find_if(all.begin(), all.end(), [&](const KeptBasePoints& k) {
            return k.nPoints == np && k.nFaces == m.nFaces() && k.topology == topology;
        });
        if (it != all.end()) {
            base = it->base;
        } else {
            base = functionObjects::tetBasePointsOF13(m, g);
            all.push_back(KeptBasePoints{np, m.nFaces(), topology, base});
        }
        for (label f = 0; f < m.nFaces(); ++f)
            if (base[static_cast<std::size_t>(f)] < 0)
                refuse("face " + std::to_string(f) +
                       " has no base point giving a valid tet decomposition (OpenFOAM 13 warns and uses vertex 0)");
        cellFaces.assign(static_cast<std::size_t>(m.nCells), {});
        for (label f = 0; f < m.nFaces(); ++f)
            cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < m.nInternalFaces(); ++f)
            cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    }
    points.reserve(m.points.size());
    for (const Vec3& x : m.points) points.push_back(toP(x));
}

// levelSetFraction / levelSetAverage on the cells.
std::vector<double> cellFraction(const WaveMesh& wm, const std::vector<label>& cells, const std::vector<double>& hc,
                                 const std::vector<double>& hp, bool above) {
    const label n = static_cast<label>(cells.size());
    std::vector<double> out(cells.size());
    hostParallelFor(
        n,
        [&](label i) {
            const auto ui = static_cast<std::size_t>(i);
            const label c = cells[ui];
            const P C = toP(wm.geo->cellCentres[static_cast<std::size_t>(c)]);
            double v = 0, r = 0;
            wm.forTets(c, [&](label a, label b, label d) {
                const std::array<P, 4> tet{C, wm.points[static_cast<std::size_t>(a)],
                                           wm.points[static_cast<std::size_t>(b)],
                                           wm.points[static_cast<std::size_t>(d)]};
                const std::array<double, 4> lv{hc[ui], hp[static_cast<std::size_t>(a)], hp[static_cast<std::size_t>(b)],
                                               hp[static_cast<std::size_t>(d)]};
                v += tetVolume(tet);
                Op<double, 4> none, vol;
                vol.kind = OpKind::measure;
                r += valueOf(above ? tetCut(tet, lv, vol, none) : tetCut(tet, lv, none, vol));
            });
            out[ui] = r / v;
        },
        256);
    return out;
}

std::vector<P> cellAverage(const WaveMesh& wm, const std::vector<label>& cells, const std::vector<double>& hc,
                           const std::vector<double>& hp, const std::vector<P>& posC, const std::vector<P>& posP,
                           const std::vector<P>& negC, const std::vector<P>& negP) {
    const label n = static_cast<label>(cells.size());
    std::vector<P> out(cells.size());
    hostParallelFor(
        n,
        [&](label i) {
            const auto ui = static_cast<std::size_t>(i);
            const label c = cells[ui];
            const P C = toP(wm.geo->cellCentres[static_cast<std::size_t>(c)]);
            double v = 0;
            P r{0, 0, 0};
            wm.forTets(c, [&](label a, label b, label d) {
                const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b),
                           ud = static_cast<std::size_t>(d);
                const std::array<P, 4> tet{C, wm.points[ua], wm.points[ub], wm.points[ud]};
                const std::array<double, 4> lv{hc[ui], hp[ua], hp[ub], hp[ud]};
                Op<P, 4> pos, neg;
                pos.kind = neg.kind = OpKind::integrate;
                pos.x = {posC[ui], posP[ua], posP[ub], posP[ud]};
                neg.x = {negC[ui], negP[ua], negP[ub], negP[ud]};
                v += tetVolume(tet);
                r = addT(r, valueOf(tetCut(tet, lv, pos, neg)));
            });
            out[ui] = divT(r, v);
        },
        256);
    return out;
}

namespace {
std::vector<label> allCells(const WaveMesh& wm) {
    std::vector<label> c(static_cast<std::size_t>(wm.mesh.nCells));
    for (label i = 0; i < wm.mesh.nCells; ++i) c[static_cast<std::size_t>(i)] = i;
    return c;
}
}  // namespace

std::vector<double> cellFraction(const WaveMesh& wm, const std::vector<double>& hc, const std::vector<double>& hp,
                                 bool above) {
    return cellFraction(wm, allCells(wm), hc, hp, above);
}

std::vector<P> cellAverage(const WaveMesh& wm, const std::vector<double>& hc, const std::vector<double>& hp,
                           const std::vector<P>& posC, const std::vector<P>& posP, const std::vector<P>& negC,
                           const std::vector<P>& negP) {
    return cellAverage(wm, allCells(wm), hc, hp, posC, posP, negC, negP);
}

// The same on the faces of a patch (triangles about the face centres).
std::vector<double> faceFraction(const WaveMesh& wm, const Patch& pp, const std::vector<double>& hf,
                                 const std::vector<double>& hp, bool above) {
    std::vector<double> out(static_cast<std::size_t>(pp.size));
    for (label i = 0; i < pp.size; ++i) {
        const label f = pp.start + i;
        const label* fv = wm.mesh.face(f);
        const label n = wm.mesh.faceSize(f);
        const P Cf = toP(wm.geo->faceCentres[static_cast<std::size_t>(f)]);
        double a = 0, r = 0;
        for (label e = 0; e < n; ++e) {
            const auto p0 = static_cast<std::size_t>(fv[e]), p1 = static_cast<std::size_t>(fv[(e + 1) % n]);
            const std::array<P, 3> tri{Cf, wm.points[p0], wm.points[p1]};
            const std::array<double, 3> lv{hf[static_cast<std::size_t>(i)], hp[p0], hp[p1]};
            a += triArea(tri);
            Op<double, 3> none, area;
            area.kind = OpKind::measure;
            r += valueOf(above ? triCut(tri, lv, area, none) : triCut(tri, lv, none, area));
        }
        out[static_cast<std::size_t>(i)] = r / a;
    }
    return out;
}

std::vector<P> faceAverage(const WaveMesh& wm, const Patch& pp, const std::vector<double>& hf,
                           const std::vector<double>& hp, const std::vector<P>& posF, const std::vector<P>& posP,
                           const std::vector<P>& negF, const std::vector<P>& negP) {
    std::vector<P> out(static_cast<std::size_t>(pp.size));
    for (label i = 0; i < pp.size; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        const label f = pp.start + i;
        const label* fv = wm.mesh.face(f);
        const label n = wm.mesh.faceSize(f);
        const P Cf = toP(wm.geo->faceCentres[static_cast<std::size_t>(f)]);
        double a = 0;
        P r{0, 0, 0};
        for (label e = 0; e < n; ++e) {
            const auto p0 = static_cast<std::size_t>(fv[e]), p1 = static_cast<std::size_t>(fv[(e + 1) % n]);
            const std::array<P, 3> tri{Cf, wm.points[p0], wm.points[p1]};
            const std::array<double, 3> lv{hf[ui], hp[p0], hp[p1]};
            Op<P, 3> pos, neg;
            pos.kind = neg.kind = OpKind::integrate;
            pos.x = {posF[ui], posP[p0], posP[p1]};
            neg.x = {negF[ui], negP[p0], negP[p1]};
            a += triArea(tri);
            r = addT(r, valueOf(triCut(tri, lv, pos, neg)));
        }
        out[ui] = divT(r, a);
    }
    return out;
}

}  // namespace vela::fv::waves13
