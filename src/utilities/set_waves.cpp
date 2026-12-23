// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setWaves`: OpenFOAM 13's setWaves. The wave surface of
// constant/waveProperties sets the volume fraction and velocity fields: the
// height above the surface is evaluated at cell centres, points and
// boundary face centres, and each cell's tets (face triangles with the cell
// centre, OpenFOAM 13's base points) are cut by the level set, giving the
// liquid fraction and the volume average of the liquid and gas velocities.
// Boundary faces are cut the same way into triangles about their centres.

#include "vela/utilities/set_waves.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "field_files.hpp"
#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/fv/foundation_waves.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;
namespace w13 = vela::fv::waves13;

namespace {

constexpr const char* kTool = "setWaves";

[[noreturn]] void refuse(const std::string& msg) { io::refuse(kTool, msg); }

using P = w13::P3;

P sub(const P& a, const P& b) { return P{a.x - b.x, a.y - b.y, a.z - b.z}; }
P cross(const P& a, const P& b) { return P{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double dot(const P& a, const P& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
// (1 - f) a + f b, as OpenFOAM's cut interpolation.
double lerp(double a, double b, double f) { return (1 - f) * a + f * b; }
P lerp(const P& a, const P& b, double f) {
    return P{(1 - f) * a.x + f * b.x, (1 - f) * a.y + f * b.y, (1 - f) * a.z + f * b.z};
}
P toP(const Vec3& v) { return P{double(v.x), double(v.y), double(v.z)}; }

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

// ---------------------------------------------------------------- mesh

struct WaveMesh {
    const PolyMesh& mesh;
    const MeshGeometry& geo;
    std::vector<label> base;
    std::vector<std::vector<label>> cellFaces;  // primitiveMesh::cells order
    std::vector<P> points;

    WaveMesh(const PolyMesh& m, const MeshGeometry& g) : mesh(m), geo(g) {
        base = functionObjects::tetBasePointsOF13(m, g);
        for (label f = 0; f < m.nFaces(); ++f)
            if (base[static_cast<std::size_t>(f)] < 0)
                refuse("face " + std::to_string(f) +
                       " has no base point giving a valid tet decomposition (OpenFOAM 13 warns and uses vertex 0)");
        cellFaces.assign(static_cast<std::size_t>(m.nCells), {});
        for (label f = 0; f < m.nFaces(); ++f)
            cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < m.nInternalFaces(); ++f)
            cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        points.reserve(m.points.size());
        for (const Vec3& x : m.points) points.push_back(toP(x));
    }

    // tetIndices::faceTriIs for every tet of cell c, in cellTetIndices order.
    template <class F>
    void forTets(label c, F&& fn) const {
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            const label* fv = mesh.face(f);
            const label n = mesh.faceSize(f);
            const label b = base[static_cast<std::size_t>(f)];
            const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
            for (label t = 1; t < n - 1; ++t) {
                label fp = (t + b) % n;
                label op = fp == n - 1 ? 0 : fp + 1;
                if (!own) std::swap(fp, op);
                fn(fv[b], fv[fp], fv[op]);
            }
        }
    }
};

// levelSetFraction / levelSetAverage on the cells.
std::vector<double> cellFraction(const WaveMesh& wm, const std::vector<double>& hc, const std::vector<double>& hp,
                                 bool above) {
    const label nc = wm.mesh.nCells;
    std::vector<double> out(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) {
        const P C = toP(wm.geo.cellCentres[static_cast<std::size_t>(c)]);
        double v = 0, r = 0;
        wm.forTets(c, [&](label a, label b, label d) {
            const std::array<P, 4> tet{C, wm.points[static_cast<std::size_t>(a)],
                                       wm.points[static_cast<std::size_t>(b)], wm.points[static_cast<std::size_t>(d)]};
            const std::array<double, 4> lv{hc[static_cast<std::size_t>(c)], hp[static_cast<std::size_t>(a)],
                                           hp[static_cast<std::size_t>(b)], hp[static_cast<std::size_t>(d)]};
            v += tetVolume(tet);
            Op<double, 4> none, vol;
            vol.kind = OpKind::measure;
            r += valueOf(above ? tetCut(tet, lv, vol, none) : tetCut(tet, lv, none, vol));
        });
        out[static_cast<std::size_t>(c)] = r / v;
    }
    return out;
}

std::vector<P> cellAverage(const WaveMesh& wm, const std::vector<double>& hc, const std::vector<double>& hp,
                           const std::vector<P>& posC, const std::vector<P>& posP, const std::vector<P>& negC,
                           const std::vector<P>& negP) {
    const label nc = wm.mesh.nCells;
    std::vector<P> out(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) {
        const auto uc = static_cast<std::size_t>(c);
        const P C = toP(wm.geo.cellCentres[uc]);
        double v = 0;
        P r{0, 0, 0};
        wm.forTets(c, [&](label a, label b, label d) {
            const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b),
                       ud = static_cast<std::size_t>(d);
            const std::array<P, 4> tet{C, wm.points[ua], wm.points[ub], wm.points[ud]};
            const std::array<double, 4> lv{hc[uc], hp[ua], hp[ub], hp[ud]};
            Op<P, 4> pos, neg;
            pos.kind = neg.kind = OpKind::integrate;
            pos.x = {posC[uc], posP[ua], posP[ub], posP[ud]};
            neg.x = {negC[uc], negP[ua], negP[ub], negP[ud]};
            v += tetVolume(tet);
            r = addT(r, valueOf(tetCut(tet, lv, pos, neg)));
        });
        out[uc] = divT(r, v);
    }
    return out;
}

// The same on the faces of a patch (triangles about the face centres).
std::vector<double> faceFraction(const WaveMesh& wm, const Patch& pp, const std::vector<double>& hf,
                                 const std::vector<double>& hp, bool above) {
    std::vector<double> out(static_cast<std::size_t>(pp.size));
    for (label i = 0; i < pp.size; ++i) {
        const label f = pp.start + i;
        const label* fv = wm.mesh.face(f);
        const label n = wm.mesh.faceSize(f);
        const P Cf = toP(wm.geo.faceCentres[static_cast<std::size_t>(f)]);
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
        const P Cf = toP(wm.geo.faceCentres[static_cast<std::size_t>(f)]);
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

// ---------------------------------------------------------------- writing

std::string kw(const std::string& k, int indent) {
    std::string s(static_cast<std::size_t>(indent), ' ');
    s += k;
    s += std::string(static_cast<std::size_t>(std::max<int>(1, 16 - static_cast<int>(k.size()))), ' ');
    return s;
}

std::vector<double> flat(const std::vector<P>& v) {
    std::vector<double> r;
    r.reserve(3 * v.size());
    for (const P& x : v) {
        r.push_back(x.x);
        r.push_back(x.y);
        r.push_back(x.z);
    }
    return r;
}

// A Field entry as OpenFOAM 13 writes it: "uniform X;", short ASCII lists
// (up to 10 entries) on one line "nonuniform List<T> N(a b ...);", longer
// ones (and binary) in the run-time list layout.
std::string valueText(const std::vector<double>& v, int nc, const char* vt, const io::WriteOptions& wo) {
    const std::size_t n = v.size() / static_cast<std::size_t>(nc);
    if (wo.binary || n == 0 || n > 10 || allSame(v, nc)) return geometricValueText(v, nc, vt, wo);
    std::string s = std::string("nonuniform List<") + vt + "> " + std::to_string(n) + "(";
    for (std::size_t i = 0; i < n; ++i) {
        const std::vector<double> one(v.begin() + static_cast<std::ptrdiff_t>(i * static_cast<std::size_t>(nc)),
                                      v.begin() + static_cast<std::ptrdiff_t>((i + 1) * static_cast<std::size_t>(nc)));
        const std::string u = entryText(one, nc, vt, wo);  // "uniform X"
        s += (i ? " " : "") + u.substr(u.find(' ') + 1);
    }
    return s + ");\n";
}

// "constant X" / "uniform X" / X: OpenFOAM 13 writes a Function1 as a
// sub-dictionary with its type and value.
std::string function1Text(const io::Dictionary& d, const std::string& key, int nc, const io::WriteOptions& wo,
                          const std::string& where) {
    const io::Entry* e = d.findEntry(key);
    if (!e || e->isDict()) refuse(where + "/" + key + ": only constant Function1 entries are supported");
    const io::TokenList& tk = e->stream();
    std::string type = "constant";
    io::TokenList rest = tk;
    if (!tk.empty() && tk[0].isWord()) {
        type = tk[0].text;
        if (type != "constant" && type != "uniform")
            refuse(where + "/" + key + ": Function1 type " + type + " is not supported yet (constant is)");
        rest.erase(rest.begin());
    }
    const std::vector<double> v = constantOf(rest, nc);
    if (v.empty()) refuse(where + "/" + key + ": cannot read its value");
    std::string val = entryText(v, nc, nc == 1 ? "scalar" : "vector", wo);  // "uniform X"
    val = val.substr(val.find(' ') + 1);
    return kw(key, 8) + "\n        {\n" + kw("type", 12) + type + ";\n" + kw("value", 12) + val + ";\n        }\n";
}

std::string libsText(const io::Dictionary& d) {
    const io::Entry* e = d.findEntry("libs");
    if (!e) return "";
    std::vector<std::string> names;
    for (const io::Token& t : e->stream())
        if (t.type == io::Token::Type::String || t.type == io::Token::Type::Word) names.push_back(t.text);
    if (names.empty()) return "";
    std::string s = kw("libs", 8) + std::to_string(names.size()) + "(";
    for (std::size_t i = 0; i < names.size(); ++i) s += (i ? " \"" : "\"") + names[i] + "\"";
    return s + ");\n";
}

const std::set<std::string>& noValueTypes() {
    static const std::set<std::string> s = {"zeroGradient", "noSlip", "symmetryPlane", "symmetry",
                                            "empty",        "wedge",  "internal"};
    return s;
}
// Types whose operator= keeps their value (fixed values).
bool fixedType(const std::string& t) {
    return t == "fixedValue" || t == "waveAlpha" || t == "waveVelocity" || t == "noSlip" || t == "movingWallVelocity";
}
bool supportedType(const std::string& t, int nc) {
    static const std::set<std::string> common = {"calculated",    "zeroGradient", "fixedValue",
                                                 "symmetryPlane", "symmetry",     "empty",
                                                 "wedge",         "internal",     "inletOutlet"};
    if (common.count(t)) return true;
    if (nc == 1) return t == "waveAlpha";
    return t == "waveVelocity" || t == "noSlip" || t == "movingWallVelocity" || t == "pressureInletOutletVelocity" ||
           t == "outletPhaseMeanVelocity";
}

// The patch entry as OpenFOAM 13 writes it.
std::string patchText(const io::PatchFieldData& pd, const std::vector<double>& value, int nc, label size,
                      const io::WriteOptions& wo, const std::string& where) {
    const std::string& t = pd.type;
    const io::Dictionary& d = pd.dict;
    const char* vt = nc == 1 ? "scalar" : "vector";
    std::string s = kw("type", 8) + t + ";\n" + libsText(d);
    auto phi = [&]() {
        const std::string p = d.getOrDefault<std::string>("phi", "phi");
        if (p != "phi") s += kw("phi", 8) + p + ";\n";
    };
    if (t == "inletOutlet") {
        phi();
        s += kw("inletValue", 8) +
             valueText(io::readPatchEntry(d, "inletValue", nc, static_cast<std::size_t>(size)), nc, vt, wo);
    } else if (t == "pressureInletOutletVelocity") {
        phi();
        if (d.found("tangentialVelocity")) s += function1Text(d, "tangentialVelocity", 3, wo, where);
    } else if (t == "outletPhaseMeanVelocity") {
        s += function1Text(d, "UnMean", 1, wo, where);
        s += kw("alpha", 8) + d.getOrDefault<std::string>("alpha", "alpha") + ";\n";
    }
    if (!noValueTypes().count(t)) s += kw("value", 8) + valueText(value, nc, vt, wo);
    if (t == "waveAlpha" || t == "waveVelocity") {
        phi();
        if (t == "waveAlpha" && !d.getOrDefault<bool>("liquid", true)) s += kw("liquid", 8) + "false;\n";
    }
    return s;
}

}  // namespace

int runSetWaves(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if ((s == "-alpha" || s == "-U") && i + 1 < argv.size()) {
                ++i;  // OpenFOAM 13 declares these options but reads setWavesDict instead
            } else if (s == "-gas") {
                // declared, unused (setWavesDict `liquid`)
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setWaves [-case <dir>]\n"
                             "Set the volume fraction and velocity fields from the waves of\n"
                             "constant/waveProperties, as OpenFOAM 13's setWaves does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                refuse(s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela setWaves -help)");
            }
        }
        io::setFoundationDialect(true);
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const StartTime start = startTimeOf(control, caseDir);
        std::cout << "Create time\n\n";
        std::cout << "Create mesh for time = " << start.name << "\n\n";
        const std::string pmDir = io::meshInstanceDir(caseDir, "", start.name);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const io::PatchInfo& pi : extras.patches) {
            if (pi.type == "processor" || pi.type == "processorCyclic") refuse("decomposed cases");
            if (pi.type == "cyclic" || pi.type == "cyclicAMI" || pi.type == "cyclicSlip" ||
                pi.type.rfind("nonConformal", 0) == 0 || pi.type == "mappedPatch" || pi.type == "mappedWall")
                refuse("coupled patch " + pi.name + " (" + pi.type + ")");
        }

        io::ParseOptions popts;
        popts.caseDir = caseDir;
        const fs::path dictPath = root / "system" / "setWavesDict";
        if (!fs::exists(dictPath)) refuse("system/setWavesDict is missing");
        const io::Dictionary setDict = io::readDictionary(dictPath.string(), popts);
        std::cout << "Reading \"setWavesDict\"\n\n\n";
        const std::string alphaName = setDict.getOrDefault<std::string>("alpha", "alpha");
        const std::string UName = setDict.getOrDefault<std::string>("U", "U");
        const bool liquid = setDict.getOrDefault<bool>("liquid", true);

        std::cout << "Reading g\n";
        const io::Dictionary gDict = io::readDictionary((root / "constant" / "g").string(), popts);
        const std::vector<double> gv = gDict.get<std::vector<double>>("value");
        if (gv.size() != 3) refuse("constant/g: expected a vector value");
        const io::Dictionary props = io::readDictionary((root / "constant" / "waveProperties").string(), popts);
        std::ostringstream modelLog;
        const w13::WaveSuperposition waves(props, P{gv[0], gv[1], gv[2]}, modelLog, control.writePrecision);
        std::cout << modelLog.str();

        const double t = start.value;
        std::cout << "Time = " << start.name << "s\n\n";

        // OpenFOAM 13 warns when a patch name is also a patch group (first
        // group lookup, while the fields are read).
        {
            std::set<std::string> groups;
            for (const io::PatchInfo& p : extras.patches) groups.insert(p.groups.begin(), p.groups.end());
            for (std::size_t i = 0; i < extras.patches.size(); ++i) {
                if (!groups.count(extras.patches[i].name)) continue;
                std::cout << "--> FOAM Warning : \n"
                             "    From function const Foam::HashTable<Foam::List<int>, Foam::word>& "
                             "Foam::polyBoundaryMesh::groupPatchIndices() const\n"
                             "    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line 506\n"
                             "    Removing patchGroup '"
                          << extras.patches[i].name << "' which clashes with patch " << i << " of the same name.\n";
            }
        }

        const fs::path tdir = root / start.name;
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        auto readOne = [&](const std::string& name) {
            fs::path p = tdir / name;
            if (!fs::exists(p) && !fs::exists(p.string() + ".gz")) p = tdir / (name + ".orig");
            if (!fs::exists(p) && !fs::exists(p.string() + ".gz"))
                refuse("cannot find field " + name + " in " + start.name);
            io::FieldData f = io::readField(p.string(), &extras.patches, &sizes, -1, popts);
            f.name = name;
            return f;
        };
        const io::FieldData alpha = readOne(alphaName);
        const io::FieldData U = readOne(UName);
        if (alpha.className != "volScalarField") refuse(alphaName + " is not a volScalarField");
        if (U.className != "volVectorField") refuse(UName + " is not a volVectorField");
        for (const auto* f : {&alpha, &U}) {
            for (const io::PatchFieldData& pd : f->patches) {
                if (!supportedType(pd.type, f->nComponents))
                    refuse(f->name + " patch " + pd.name + ": type " + pd.type + " is not supported yet");
                if (pd.dict.found("patchType"))
                    refuse(f->name + " patch " + pd.name + ": patchType is not supported yet");
            }
        }

        // The modelled fields at cell centres, points and face centres.
        const MeshGeometry geo = computeGeometry(mesh);
        const WaveMesh wm(mesh, geo);
        std::vector<P> cc;
        cc.reserve(static_cast<std::size_t>(mesh.nCells));
        for (label c = 0; c < mesh.nCells; ++c) cc.push_back(toP(geo.cellCentres[static_cast<std::size_t>(c)]));
        const std::vector<double> h = waves.height(t, cc), hp = waves.height(t, wm.points);
        const std::vector<P> uGas = waves.UGas(t, cc), uGasp = waves.UGas(t, wm.points);
        const std::vector<P> uLiq = waves.ULiquid(t, cc), uLiqp = waves.ULiquid(t, wm.points);
        const std::vector<double> alphaC = cellFraction(wm, h, hp, !liquid);
        const std::vector<P> UC = cellAverage(wm, h, hp, uGas, uGasp, uLiq, uLiqp);

        const std::size_t np = mesh.patches.size();
        std::vector<std::vector<double>> alphaB(np), UB(np);
        for (std::size_t q = 0; q < np; ++q) {
            const Patch& pp = mesh.patches[q];
            if (extras.patches[q].type == "empty" || pp.size == 0) continue;
            std::vector<P> fc;
            for (label i = 0; i < pp.size; ++i)
                fc.push_back(toP(geo.faceCentres[static_cast<std::size_t>(pp.start + i)]));
            const std::vector<double> hf = waves.height(t, fc);
            alphaB[q] = faceFraction(wm, pp, hf, hp, !liquid);
            UB[q] = flat(faceAverage(wm, pp, hf, hp, waves.UGas(t, fc), uGasp, waves.ULiquid(t, fc), uLiqp));
        }

        auto writeField = [&](const io::FieldData& f, const std::vector<double>& internal,
                              const std::vector<std::vector<double>>& bnd, const io::FieldData& other) {
            const int nc = f.nComponents;
            const char* vt = nc == 1 ? "scalar" : "vector";
            const std::string dims = f.dimensions.dimensionless() ? "[]" : f.dimensions.toString();
            // OpenFOAM 13: one blank line after the dimensions.
            std::string s = geometricFieldHeader(f.className.c_str(), start.name, f.name, dims.c_str(), wo);
            s.pop_back();
            s += "internalField   " + valueText(internal, nc, vt, wo) + "\n";
            s += "boundaryField\n{\n";
            for (std::size_t q = 0; q < np; ++q) {
                const io::PatchFieldData& pd = f.patches[q];
                const io::PatchFieldData& po = other.patches[q];
                const Patch& pp = mesh.patches[q];
                const std::string where = f.name + "/boundaryField/" + pd.name;
                const bool wave = pd.type == "waveAlpha" || pd.type == "waveVelocity" || po.type == "waveAlpha" ||
                                  po.type == "waveVelocity";
                std::vector<double> v;
                if (extras.patches[q].type != "wall" || wave || !fixedType(pd.type)) {
                    v = bnd[q];
                } else if (pd.type == "fixedValue" || pd.type == "movingWallVelocity") {
                    if (!pd.hasValue) refuse(where + ": no value");
                    v = f.patchValues(q, static_cast<std::size_t>(pp.size));
                }
                s += "    " + pd.name + "\n    {\n" + patchText(pd, v, nc, pp.size, wo, where) + "    }\n";
            }
            s += "}\n";
            s += io::fileFooter();
            io::writeFileContents((tdir / f.name).string(), s, wo.compress);
        };
        std::cout << "Writing " << alphaName << "\n";
        writeField(alpha, alphaC, alphaB, U);
        std::cout << "Writing " << UName << "\n\n";
        writeField(U, flat(UC), UB, alpha);
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setWaves):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
