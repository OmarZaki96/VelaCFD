// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's non-conformal coupling geometry (see non_conformal13.hpp).
// Every formula keeps OpenFOAM 13's operation order: the log reports
// round-off sized openness and error figures, which only agree when the
// arithmetic does.
// OpenFOAM 13's intersection reproduces its double-precision geometry
// (octree searches, triangle overlaps) bit for bit: double builds only.
#ifndef VELA_SINGLE_PRECISION
#include "non_conformal13.hpp"

#include <algorithm>
#include <chrono>
#include <ctime>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "primitive_patch.hpp"

namespace vela::utilities::nc13 {

namespace {

// ---- scalarAndError / vectorAndError ---------------------------------------

struct SE {
    double v = 0, e = 0;
    SE() = default;
    SE(double value) : v(value), e(kSmall * std::fabs(value)) {}  // NOLINT(google-explicit-constructor)
    SE(double value, double error) : v(value), e(error) {}
};
inline SE operator-(const SE& a) { return SE(-a.v, a.e); }
inline SE operator+(SE a, const SE& b) {
    a.v += b.v;
    a.e += std::fabs(b.e);
    return a;
}
inline SE operator-(const SE& a, const SE& b) { return a + (-b); }
inline SE operator*(SE a, const SE& b) {
    a.e = std::fabs(a.v * a.e) + std::fabs(b.v * b.e);
    a.v *= b.v;
    return a;
}
inline SE operator/(SE a, const SE& b) {
    a.e = std::fabs(a.e / b.v) + std::fabs(b.e / (b.v * b.v));
    a.v /= b.v;
    return a;
}
inline SE sqrtSE(const SE& a) {
    const double s = std::sqrt(a.v);
    return SE(s, 0.5 * s * a.e);
}
struct VE {
    SE x, y, z;
};
inline VE toVE(const V3& p) { return {SE(p.x), SE(p.y), SE(p.z)}; }
inline VE operator-(const VE& a, const VE& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline VE crossVE(const VE& a, const VE& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline SE dotVE(const VE& a, const VE& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

// ---- small helpers ----------------------------------------------------------

inline double signOf(double s) { return s >= 0 ? 1.0 : -1.0; }
inline double protectedDivide(double a, double b) {
    return std::fabs(a) / kVGreat < std::fabs(b) ? a / b : signOf(a) * signOf(b) * kVGreat;
}
inline double protectedDivideAndClip01(double a, double b) {
    const double bStar = std::max(std::fabs(a), std::fabs(b));
    return bStar == 0 ? 0 : std::max(a * signOf(b), 0.0) / bStar;
}
template <class L>
int findMinI(const L& l) {
    int r = 0;
    for (int i = 1; i < static_cast<int>(l.size()); ++i)
        if (l[i] < l[r]) r = i;
    return r;
}
template <class L>
int findMaxI(const L& l) {
    int r = 0;
    for (int i = 1; i < static_cast<int>(l.size()); ++i)
        if (l[i] > l[r]) r = i;
    return r;
}
inline V3 cmptMag(const V3& a) { return {std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)}; }
inline double cmptMax(const V3& a) { return std::max(std::max(a.x, a.y), a.z); }
inline double cmptSum(const V3& a) { return a.x + a.y + a.z; }

// Tensor as three rows.
struct T3 {
    V3 x, y, z;
};
inline double det(const T3& t) {
    return t.x.x * t.y.y * t.z.z + t.x.y * t.y.z * t.z.x + t.x.z * t.y.x * t.z.y - t.x.x * t.y.z * t.z.y -
           t.x.y * t.y.x * t.z.z - t.x.z * t.y.y * t.z.x;
}
inline T3 transpose(const T3& t) { return {{t.x.x, t.y.x, t.z.x}, {t.x.y, t.y.y, t.z.y}, {t.x.z, t.y.z, t.z.z}}; }
// tensor & vector
inline V3 tDotV(const T3& t, const V3& v) {
    return {t.x.x * v.x + t.x.y * v.y + t.x.z * v.z, t.y.x * v.x + t.y.y * v.y + t.y.z * v.z,
            t.z.x * v.x + t.z.y * v.y + t.z.z * v.z};
}
// vector & tensor
inline V3 vDotT(const V3& v, const T3& t) {
    return {v.x * t.x.x + v.y * t.y.x + v.z * t.z.x, v.x * t.x.y + v.y * t.y.y + v.z * t.z.y,
            v.x * t.x.z + v.y * t.y.z + v.z * t.z.z};
}
// T(A.y ^ A.z, A.z ^ A.x, A.x ^ A.y)
inline T3 cofRows(const T3& a) { return {cross(a.y, a.z), cross(a.z, a.x), cross(a.x, a.y)}; }

struct V2 {
    double x = 0, y = 0;
};
struct T2 {
    double xx, xy, yx, yy;
};
inline double det2(const T2& t) { return t.xx * t.yy - t.xy * t.yx; }
inline T2 cof2(const T2& t) { return {t.yy, -t.xy, -t.yx, t.xx}; }
inline V2 t2DotV2(const T2& t, const V2& v) { return {t.xx * v.x + t.xy * v.y, t.yx * v.x + t.yy * v.y}; }

using B3 = std::array<double, 3>;  // barycentric2D
using I3 = std::array<label, 3>;
using II3 = std::array<I3, 3>;
using D33 = std::array<B3, 3>;

// ---- polynomial roots (linearEqn, quadraticEqn, cubicEqn) -------------------

enum RootType { kReal, kComplex, kPosInf, kNegInf, kNan };
struct Root {
    double v = 0;
    RootType t = kNan;
};
Root linearRoot(double a, double b) {
    if (a == 0) return {0, kNan};
    if (std::fabs(b / kVGreat) >= std::fabs(a)) return {0, signOf(a) == signOf(b) ? kNegInf : kPosInf};
    return {-b / a, kReal};
}
void quadraticRoots(double a, double b, double c, Root r[2]) {
    if (a == 0) {
        r[0] = linearRoot(b, c);
        r[1] = {0, kNan};
        return;
    }
    const double disc = b * b / 4 - a * c;
    if (disc == 0) {
        r[0] = r[1] = linearRoot(a, b / 2);
    } else if (disc > 0) {
        const double x = -b / 2 - signOf(b) * std::sqrt(disc);
        r[0] = linearRoot(-a, x);
        r[1] = linearRoot(-x, c);
    } else {
        r[0] = r[1] = {0, kComplex};
    }
}
void cubicRoots(double a, double b, double c, double d, Root r[3]) {
    if (a == 0) {
        quadraticRoots(b, c, d, r);
        r[2] = {0, kNan};
        return;
    }
    if (d == 0) {
        r[0] = {0, kReal};
        quadraticRoots(a, b, c, r + 1);
        return;
    }
    const double p = c * a - b * b / 3;
    const double q = b * b * b * 2.0 / 27 - b * c * a / 3 + d * a * a;
    const double disc = p * p * p / 27 + q * q / 4;
    const bool oneReal = disc == 0 && p == 0;
    const bool twoReal = disc == 0 && p != 0;
    const bool threeReal = disc < 0;
    static const double sqrt3 = std::sqrt(3.0);
    double x;
    if (oneReal) {
        r[0] = r[1] = r[2] = linearRoot(a, b / 3);
        return;
    } else if (twoReal) {
        if (q * b > 0) {
            x = -2 * std::cbrt(q / 2) - b / 3;
        } else {
            x = std::cbrt(q / 2) - b / 3;
            r[0] = r[1] = linearRoot(-a, x);
            r[2] = linearRoot(x * x, a * d);
            return;
        }
    } else if (threeReal) {
        const double wCbRe = -q / 2, wCbIm = std::sqrt(-disc);
        const double wAbs = std::cbrt(std::hypot(wCbRe, wCbIm));
        const double wArg = std::atan2(wCbIm, wCbRe) / 3;
        const double wRe = wAbs * std::cos(wArg), wIm = wAbs * std::sin(wArg);
        if (b > 0)
            x = -wRe - std::fabs(wIm) * sqrt3 - b / 3;
        else
            x = 2 * wRe - b / 3;
    } else {
        const double wCb = -q / 2 - signOf(q) * std::sqrt(disc);
        const double w = std::cbrt(wCb);
        const double t = w - p / (3 * w);
        if (p + t * b < 0) {
            x = t - b / 3;
        } else {
            const double xRe = -t / 2 - b / 3, xIm = sqrt3 / 2 * (w + p / 3 / w);
            x = -a * a * d / (xRe * xRe + xIm * xIm);
            r[0] = linearRoot(-a, x);
            quadraticRoots(a * x, x * x + b * x, -a * d, r + 1);
            return;
        }
    }
    r[0] = linearRoot(-a, x);
    quadraticRoots(-x * x, c * x + a * d, d * x, r + 1);
}

// ---- polygonTriangulate -----------------------------------------------------

struct Triangulator {
    std::vector<label> pointis, edgesL;
    std::vector<double> angleL;
    std::vector<char> earL;
    std::vector<I3> triSet;

    static double area(const I3& t, const std::vector<V3>& p, const V3& n) {
        const V3& o = p[static_cast<std::size_t>(t[0])];
        const V3 ao = p[static_cast<std::size_t>(t[1])] - o;
        const V3 ab = p[static_cast<std::size_t>(t[2])] - o;
        return dot(cross(ao, ab), n);
    }
    static double quality(const I3& t, const std::vector<V3>& p, const V3& n) {
        const double An = area(t, p, n);
        double PSqr = 0;
        for (int i = 0; i < 3; ++i)
            PSqr += magSqr(p[static_cast<std::size_t>(t[i])] - p[static_cast<std::size_t>(t[(i + 1) % 3])]);
        static const double eq = std::sqrt(3.0) / 12;
        return PSqr != 0 ? An / PSqr / eq : 0;
    }
    // points[ids[i]], i cyclic over ids
    static double angle(label i, const std::vector<V3>& all, const std::vector<label>& ids, const V3& n) {
        const label m = static_cast<label>(ids.size());
        const V3& o = all[static_cast<std::size_t>(ids[static_cast<std::size_t>(i)])];
        const V3 oa = all[static_cast<std::size_t>(ids[static_cast<std::size_t>((i + m - 1) % m)])] - o;
        const V3 ob = all[static_cast<std::size_t>(ids[static_cast<std::size_t>((i + 1) % m)])] - o;
        const V3 oaN = oa - n * dot(n, oa);
        const V3 obN = ob - n * dot(n, ob);
        return std::atan2(dot(n, cross(oaN, obN)), dot(-oaN, obN)) + M_PI;
    }
    static bool ear(label i, const std::vector<V3>& all, const std::vector<label>& ids, const V3& n) {
        const label m = static_cast<label>(ids.size());
        auto P = [&](label k) -> const V3& { return all[static_cast<std::size_t>(ids[static_cast<std::size_t>(k)])]; };
        const V3& o = P(i);
        const V3 oa = P((i + m - 1) % m) - o;
        const V3 ob = P((i + 1) % m) - o;
        const T3 A = transpose(T3{ob, oa, n});
        const T3 T = cofRows(A);
        const double detA = det(A);
        for (label j = (i + 2) % m; j != (i + m - 1) % m; j = (j + 1) % m) {
            const V3 detAY = vDotT(P(j) - o, T);
            if (detAY.x > 0 && detAY.y > 0 && detAY.x + detAY.y < detA) return false;
        }
        return true;
    }
    bool found(const I3& t) const {
        for (const I3& s : triSet) {
            const bool same = (s[0] == t[0] && s[1] == t[1] && s[2] == t[2]) ||
                              (s[0] == t[1] && s[1] == t[2] && s[2] == t[0]) ||
                              (s[0] == t[2] && s[1] == t[0] && s[2] == t[1]);
            const bool rev = (s[0] == t[2] && s[1] == t[1] && s[2] == t[0]) ||
                             (s[0] == t[1] && s[1] == t[0] && s[2] == t[2]) ||
                             (s[0] == t[0] && s[1] == t[2] && s[2] == t[1]);
            if (same || rev) return true;
        }
        return false;
    }
    void setTri(const I3& t) {
        if (!found(t)) triSet.push_back(t);
    }
    void optimise(label trii, const std::vector<V3>& p, const V3& n, std::vector<I3>& triPoints,
                  std::vector<I3>& triEdges, std::vector<std::array<label, 2>>& edgeTris) {
        const I3 t = triPoints[static_cast<std::size_t>(trii)];
        const double q = quality(t, p, n);
        for (int triEdgei = 0; triEdgei < 3; ++triEdgei) {
            const label edgei = triEdges[static_cast<std::size_t>(trii)][static_cast<std::size_t>(triEdgei)];
            const auto& et = edgeTris[static_cast<std::size_t>(edgei)];
            const label otherTrii = et[et[0] == trii ? 1 : 0];
            if (otherTrii == -1) continue;
            const I3& oe = triEdges[static_cast<std::size_t>(otherTrii)];
            const int otherTriEdgei = static_cast<int>(std::find(oe.begin(), oe.end(), edgei) - oe.begin());
            const I3 otherT = triPoints[static_cast<std::size_t>(otherTrii)];
            const double otherQ = quality(otherT, p, n);
            const label piA = t[static_cast<std::size_t>((triEdgei + 1) % 3)];
            const label piB = t[static_cast<std::size_t>((triEdgei + 2) % 3)];
            const label piC = otherT[static_cast<std::size_t>((otherTriEdgei + 1) % 3)];
            const label piD = otherT[static_cast<std::size_t>((otherTriEdgei + 2) % 3)];
            const I3 flipT0{piA, piB, piD};
            const I3 flipT1{piC, piD, piB};
            if (found(flipT0) || found(flipT1)) continue;
            const double flipQ0 = quality(flipT0, p, n);
            const double flipQ1 = quality(flipT1, p, n);
            if (std::min(q, otherQ) < std::min(flipQ0, flipQ1)) {
                setTri(t);
                setTri(otherT);
                const I3 te = triEdges[static_cast<std::size_t>(trii)];
                const label eiA = te[static_cast<std::size_t>((triEdgei + 1) % 3)];
                const label eiB = te[static_cast<std::size_t>((triEdgei + 2) % 3)];
                const label eiC = oe[static_cast<std::size_t>((otherTriEdgei + 1) % 3)];
                const label eiD = oe[static_cast<std::size_t>((otherTriEdgei + 2) % 3)];
                triPoints[static_cast<std::size_t>(trii)] = {piA, piB, piD};
                triEdges[static_cast<std::size_t>(trii)] = {eiA, edgei, eiD};
                {
                    auto& e = edgeTris[static_cast<std::size_t>(eiD)];
                    e[e[0] != otherTrii ? 1 : 0] = trii;
                }
                triPoints[static_cast<std::size_t>(otherTrii)] = {piC, piD, piB};
                triEdges[static_cast<std::size_t>(otherTrii)] = {eiC, edgei, eiB};
                {
                    auto& e = edgeTris[static_cast<std::size_t>(eiB)];
                    e[e[0] != trii ? 1 : 0] = otherTrii;
                }
                optimise(trii, p, n, triPoints, triEdges, edgeTris);
                optimise(otherTrii, p, n, triPoints, triEdges, edgeTris);
                break;
            }
        }
    }
    void simpleTriangulate(const std::vector<V3>& all, const V3& n, std::vector<I3>& triPoints,
                           std::vector<I3>& triEdges, std::vector<std::array<label, 2>>& edgeTris) {
        const label N = static_cast<label>(all.size());
        for (auto& t : triPoints) t = {-1, -1, -1};
        for (auto& t : triEdges) t = {-1, -1, -1};
        for (auto& e : edgeTris) e = {-1, -1};
        pointis.resize(static_cast<std::size_t>(N));
        edgesL.resize(static_cast<std::size_t>(N));
        angleL.resize(static_cast<std::size_t>(N));
        earL.resize(static_cast<std::size_t>(N));
        for (label i = 0; i < N; ++i) {
            pointis[static_cast<std::size_t>(i)] = i;
            edgesL[static_cast<std::size_t>(i)] = i;
        }
        for (label i = 0; i < N; ++i) {
            angleL[static_cast<std::size_t>(i)] = angle(i, all, pointis, n);
            earL[static_cast<std::size_t>(i)] = ear(i, all, pointis, n);
        }
        const label nTris = static_cast<label>(triPoints.size());
        for (label trii = 0; trii < nTris; ++trii) {
            double minEarAngle = kVGreat;
            label mi = -1;
            for (label i = 0; i < static_cast<label>(pointis.size()); ++i)
                if (earL[static_cast<std::size_t>(i)] && minEarAngle > angleL[static_cast<std::size_t>(i)]) {
                    minEarAngle = angleL[static_cast<std::size_t>(i)];
                    mi = i;
                }
            if (mi == -1) mi = findMinI(angleL);
            const label m = static_cast<label>(pointis.size());
            label mi0 = (mi + m - 1) % m;
            label mi1 = (mi + 1) % m;
            triPoints[static_cast<std::size_t>(trii)] = {pointis[static_cast<std::size_t>(mi0)],
                                                         pointis[static_cast<std::size_t>(mi)],
                                                         pointis[static_cast<std::size_t>(mi1)]};
            triEdges[static_cast<std::size_t>(trii)] = {
                edgesL[static_cast<std::size_t>(mi0)], edgesL[static_cast<std::size_t>(mi)],
                trii == nTris - 1 ? edgesL[static_cast<std::size_t>(mi1)] : N + trii};
            for (int k = 0; k < 3; ++k) {
                auto& e = edgeTris[static_cast<std::size_t>(
                    triEdges[static_cast<std::size_t>(trii)][static_cast<std::size_t>(k)])];
                e[e[0] != -1 ? 1 : 0] = trii;
            }
            edgesL[static_cast<std::size_t>(mi0)] = triEdges[static_cast<std::size_t>(trii)][2];
            for (label i = mi; i < m - 1; ++i) {
                pointis[static_cast<std::size_t>(i)] = pointis[static_cast<std::size_t>(i + 1)];
                edgesL[static_cast<std::size_t>(i)] = edgesL[static_cast<std::size_t>(i + 1)];
                angleL[static_cast<std::size_t>(i)] = angleL[static_cast<std::size_t>(i + 1)];
                earL[static_cast<std::size_t>(i)] = earL[static_cast<std::size_t>(i + 1)];
            }
            pointis.pop_back();
            edgesL.pop_back();
            angleL.pop_back();
            earL.pop_back();
            if (mi0 > mi) --mi0;
            angleL[static_cast<std::size_t>(mi0)] = angle(mi0, all, pointis, n);
            earL[static_cast<std::size_t>(mi0)] = ear(mi0, all, pointis, n);
            if (mi1 > mi) --mi1;
            angleL[static_cast<std::size_t>(mi1)] = angle(mi1, all, pointis, n);
            earL[static_cast<std::size_t>(mi1)] = ear(mi1, all, pointis, n);
            triSet.clear();
            optimise(trii, all, n, triPoints, triEdges, edgeTris);
        }
    }
};

// polygonTriangulate::intersection (do two polygon edges cross).
bool edgesIntersect(label a0, label a1, label b0, label b1, const std::vector<V3>& p, const V3& n) {
    const V3& pA0 = p[static_cast<std::size_t>(a0)];
    const V3& pA1 = p[static_cast<std::size_t>(a1)];
    const V3& pB0 = p[static_cast<std::size_t>(b0)];
    const V3& pB1 = p[static_cast<std::size_t>(b1)];
    const V3 cA = (pA0 + pA1) / 2;
    const V3 cB = (pB0 + pB1) / 2;
    const double rA = magSqr((pA0 - pA1) / 2);
    const double rB = magSqr((pB0 - pB1) / 2);
    if (magSqr(cA - cB) > rA + rB) return false;
    V3 u{};
    u[findMinI(std::array<double, 3>{std::fabs(n.x), std::fabs(n.y), std::fabs(n.z)})] = 1;
    const V3 tau0 = cross(u, n);
    const V3 tau1 = cross(n, tau0);
    const V2 a0p{dot(tau0, pA0), dot(tau1, pA0)};
    const V2 a1p{dot(tau0, pA1), dot(tau1, pA1)};
    const V2 b0p{dot(tau0, pB0), dot(tau1, pB0)};
    const V2 b1p{dot(tau0, pB1), dot(tau1, pB1)};
    // tensor2D(rows a0-a1, b1-b0).T()
    const V2 r0{a0p.x - a1p.x, a0p.y - a1p.y};
    const V2 r1{b1p.x - b0p.x, b1p.y - b0p.y};
    const T2 M{r0.x, r1.x, r0.y, r1.y};
    const double detM = det2(M);
    const T2 C = cof2(M);
    const double s = signOf(detM);
    const T2 sC{s * C.xx, s * C.xy, s * C.yx, s * C.yy};
    const V2 m = t2DotV2(sC, V2{a0p.x - b0p.x, a0p.y - b0p.y});
    return 0 <= std::min(m.x, m.y) && std::max(m.x, m.y) <= std::fabs(detM);
}

}  // namespace

// ---- face geometry ----------------------------------------------------------

V3 faceArea(const std::vector<V3>& ps) {
    if (ps.size() == 3) return (1.0 / 2.0) * cross(ps[1] - ps[0], ps[2] - ps[0]);
    V3 pAvg{};
    for (const V3& p : ps) pAvg += p;
    pAvg = pAvg / static_cast<double>(ps.size());
    V3 sumA{};
    for (std::size_t i = 0; i < ps.size(); ++i) sumA += cross(ps[(i + 1) % ps.size()] - ps[i], pAvg - ps[i]);
    return (1.0 / 2.0) * sumA;
}

void faceAreaAndCentre(const std::vector<V3>& ps, V3& area, V3& centre) {
    if (ps.size() == 3) {
        area = (1.0 / 2.0) * cross(ps[1] - ps[0], ps[2] - ps[0]);
        centre = (1.0 / 3.0) * (ps[0] + ps[1] + ps[2]);
        return;
    }
    V3 pAvg{};
    for (const V3& p : ps) pAvg += p;
    pAvg = pAvg / static_cast<double>(ps.size());
    V3 sumA{};
    for (std::size_t i = 0; i < ps.size(); ++i) sumA += cross(ps[(i + 1) % ps.size()] - ps[i], pAvg - ps[i]);
    const V3 sumAHat = normalised(sumA);
    double sumAn = 0;
    V3 sumAnc{};
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const V3& p = ps[i];
        const V3& pNext = ps[(i + 1) % ps.size()];
        const V3 a = cross(pNext - p, pAvg - p);
        const V3 c = p + pNext + pAvg;
        const double an = dot(a, sumAHat);
        sumAn += an;
        sumAnc += an * c;
    }
    area = (1.0 / 2.0) * sumA;
    centre = sumAn > kVSmall ? (1.0 / 3.0) * sumAnc / sumAn : pAvg;
}

void faceAreaAndCentreStabilised(const std::vector<V3>& ps, V3& area, V3& centre) {
    if (ps.size() == 3) {
        faceAreaAndCentre(ps, area, centre);
        return;
    }
    V3 pAvg{};
    for (const V3& p : ps) pAvg += p;
    pAvg = pAvg / static_cast<double>(ps.size());
    const VE vAvg = toVE(pAvg);
    VE sumA{SE(0, 0), SE(0, 0), SE(0, 0)};
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const VE p = toVE(ps[i]);
        const VE pNext = toVE(ps[(i + 1) % ps.size()]);
        const VE a = crossVE(pNext - p, vAvg - p);
        sumA = {sumA.x + a.x, sumA.y + a.y, sumA.z + a.z};
    }
    SE ms = sumA.x * sumA.x;
    ms = ms + sumA.y * sumA.y;
    ms = ms + sumA.z * sumA.z;
    const SE magA = sqrtSE(ms);
    VE hat{SE(0, 0), SE(0, 0), SE(0, 0)};
    if (magA.v > 0) hat = {sumA.x / magA, sumA.y / magA, sumA.z / magA};
    SE sumAn(0, 0);
    V3 sumAnc{};
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const V3& pp = ps[i];
        const V3& ppNext = ps[(i + 1) % ps.size()];
        const VE p = toVE(pp);
        const VE pNext = toVE(ppNext);
        const VE a = crossVE(pNext - p, vAvg - p);
        const V3 c = pp + ppNext + pAvg;
        const SE an = dotVE(a, hat);
        sumAn = sumAn + an;
        sumAnc += an.v * c;
    }
    area = (1.0 / 2.0) * V3{sumA.x.v, sumA.y.v, sumA.z.v};
    centre = pAvg;
    if (sumAn.v >= kVSmall) {
        const double f = std::min(std::max(sumAn.e / sumAn.v, 0.0), 1.0);
        centre = (1 - f) * (1.0 / 3.0) * sumAnc / sumAn.v + f * pAvg;
    }
}

void Part::operator+=(const Part& p) {
    const double magArea = mag(area);
    const double magPArea = mag(p.area);
    area = area + p.area;
    centre = magArea == 0    ? p.centre
             : magPArea == 0 ? centre
                             : (magArea * centre + magPArea * p.centre) / (magArea + magPArea);
}

// ---- patch --------------------------------------------------------------------

namespace {
void patchGeometry(Patch& p) {
    p.faceAreas.resize(p.localFaces.size());
    p.faceCentres.resize(p.localFaces.size());
    for (std::size_t f = 0; f < p.localFaces.size(); ++f) {
        std::vector<V3> ps;
        for (label q : p.localFaces[f]) ps.push_back(p.localPoints[static_cast<std::size_t>(q)]);
        V3 a, c;
        faceAreaAndCentre(ps, a, c);
        p.faceAreas[f] = faceArea(ps);
        p.faceCentres[f] = c;
    }
}
}  // namespace

Transformer rotationTransformer(const V3& axis, const V3& centre, double angleRad) {
    Transformer r;
    if (angleRad == 0) return r;
    // quaternion(d, theta).R()
    const V3 d = normalised(axis);
    const double w = std::cos(0.5 * angleRad);
    const V3 v = (std::sin(0.5 * angleRad) / mag(d)) * d;
    const double w2 = w * w, x2 = v.x * v.x, y2 = v.y * v.y, z2 = v.z * v.z;
    const double txy = 2 * v.x * v.y, twz = 2 * w * v.z, txz = 2 * v.x * v.z;
    const double twy = 2 * w * v.y, tyz = 2 * v.y * v.z, twx = 2 * w * v.x;
    const double R[9] = {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
                         tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
    std::copy(R, R + 9, r.T);
    r.rotates = true;
    if (mag(centre) != 0) {
        // translation(c) & rotation(R) & translation(-c): t = (R & -c) + c.
        r.translates = true;
        r.t = r.dotT(-centre) + centre;
    }
    return r;
}

Transformer translationTransformer(const V3& separation) {
    Transformer r;
    if (mag(separation) == 0) return r;
    r.translates = true;
    r.t = separation;
    return r;
}

Patch transformedPatch(const Patch& p, const Transformer& tr) {
    Patch q = p;
    for (V3& x : q.localPoints) x = tr.transformPosition(x);
    patchGeometry(q);
    return q;
}

Patch makePatch(const std::vector<std::vector<label>>& faces, const std::vector<V3>& points) {
    const PrimitivePatch pp(faces);
    Patch p;
    p.meshPoints = pp.meshPoints;
    p.localFaces = pp.localFaces;
    p.edges = pp.edges;
    p.faceEdges = pp.faceEdges;
    p.edgeFaces = pp.edgeFaces;
    p.localPoints.reserve(p.meshPoints.size());
    for (label m : p.meshPoints) p.localPoints.push_back(points[static_cast<std::size_t>(m)]);
    p.pointFaces.assign(p.meshPoints.size(), {});
    for (std::size_t f = 0; f < p.localFaces.size(); ++f)
        for (label q : p.localFaces[f]) p.pointFaces[static_cast<std::size_t>(q)].push_back(static_cast<label>(f));
    patchGeometry(p);
    return p;
}

// ---- polygon triangulation ------------------------------------------------------

void triangulatePolygon(const std::vector<V3>& points, std::vector<std::array<label, 3>>& triPoints,
                        std::vector<std::array<label, 3>>& triEdges) {
    const label n = static_cast<label>(points.size());
    const V3 normal = normalised(faceArea(points));
    triPoints.assign(static_cast<std::size_t>(n - 2), {-1, -1, -1});
    triEdges.assign(static_cast<std::size_t>(n - 2), {-1, -1, -1});
    std::vector<std::array<label, 2>> edgeTris(static_cast<std::size_t>(2 * n - 3), {-1, -1});
    // complexTriangulate: crossing polygon edges need the partition split.
    for (label a0 = 0; a0 < n; ++a0) {
        const label a1 = (a0 + 1) % n;
        for (label b0 = a0 + 2; b0 < (a0 == 0 ? n - 1 : n); ++b0) {
            const label b1 = (b0 + 1) % n;
            if (edgesIntersect(a0, a1, b0, b1, points, normal))
                throw std::runtime_error("a self-intersecting face on a non-conformal patch");
        }
    }
    Triangulator t;
    t.simpleTriangulate(points, normal, triPoints, triEdges, edgeTris);
}

// ---- triIntersect -------------------------------------------------------------

namespace {

const double kMaxDot = -std::cos(80.0 * M_PI / 180.0);

V3 clipped01(const V3& x, const I3& groups) {
    V3 y = x;
    const label gMax = groups[static_cast<std::size_t>(findMaxI(groups))];
    for (label group = 0; group < gMax + 1; ++group) {
        label n = 1;
        for (int i = 0; i < 3; ++i)
            if (groups[static_cast<std::size_t>(i)] == group) ++n;
        if (n == 1) continue;
        if (n == 2) {
            for (int i = 0; i < 3; ++i)
                if (groups[static_cast<std::size_t>(i)] == group) y[i] = std::min(std::max(x[i], 0.0), 1.0);
        } else {
            const double dn = static_cast<double>(n);
            double xn = 1;
            for (int i = 0; i < 3; ++i)
                if (groups[static_cast<std::size_t>(i)] == group) xn -= x[i];
            double phi = 0;
            for (int i = 0; i < 3; ++i)
                if (groups[static_cast<std::size_t>(i)] == group && x[i] < 0)
                    phi = std::max(phi, dn * x[i] / (dn * x[i] - 1));
            if (xn < 0) phi = std::max(phi, dn * xn / (dn * xn - 1));
            for (int i = 0; i < 3; ++i)
                if (groups[static_cast<std::size_t>(i)] == group)
                    y[i] = std::min(std::max((1 - phi) * x[i] + phi / dn, 0.0), 1.0);
        }
    }
    return y;
}

V3 solveProjectionGivenT(const V3& C, const V3& Ct, const V3& Cu, const V3& Cv, const V3& Ctu, const V3& Ctv,
                         const I3& groups, double t) {
    const V3 CCtt = C + Ct * t;
    const V3 CuCtut = Cu + Ctu * t;
    const V3 CvCtvt = Cv + Ctv * t;
    const T2 A{dot(CuCtut, CuCtut), dot(CuCtut, CvCtvt), dot(CvCtvt, CuCtut), dot(CvCtvt, CvCtvt)};
    const V2 B{dot(-CuCtut, CCtt), dot(-CvCtvt, CCtt)};
    const double detA = det2(A);
    const V2 detAuv = t2DotV2(cof2(A), B);
    const V3 tuv{t, protectedDivide(detAuv.x, detA), protectedDivide(detAuv.y, detA)};
    return clipped01(tuv, groups);
}

bool solveProjection(const V3& C, const V3& Ct, const V3& Cu, const V3& Cv, const V3& Ctu, const V3& Ctv,
                     const I3& groups, V3& result) {
    Root roots[3];
    cubicRoots(dot(cross(Ct, Ctu), Ctv), dot(cross(C, Ctu), Ctv) + dot(cross(Ct, Cu), Ctv) + dot(cross(Ct, Ctu), Cv),
               dot(cross(C, Cu), Ctv) + dot(cross(C, Ctu), Cv) + dot(cross(Ct, Cu), Cv), dot(cross(C, Cu), Cv), roots);
    int nTuvs = 0;
    V3 tuvs[3];
    for (int i = 0; i < 3; ++i) {
        if (roots[i].t != kReal) continue;
        if (std::fabs(roots[i].v) > kGreat) continue;
        const V3 tuv = solveProjectionGivenT(C, Ct, Cu, Cv, Ctu, Ctv, {-1, -1, -1}, roots[i].v);
        if (cmptMax(cmptMag(tuv)) > rootVGreat()) continue;
        tuvs[nTuvs++] = tuv;
    }
    double clippage[3] = {std::nan(""), std::nan(""), std::nan("")};
    for (int i = 0; i < nTuvs; ++i) {
        const V3 old = tuvs[i];
        tuvs[i] = clipped01(tuvs[i], groups);
        clippage[i] = cmptSum(cmptMag(tuvs[i] - old));
    }
    for (int i = 0; i < nTuvs - 1; ++i)
        for (int j = 0; j < nTuvs - 1; ++j)
            if (clippage[j] > clippage[j + 1]) {
                std::swap(tuvs[j], tuvs[j + 1]);
                std::swap(clippage[j], clippage[j + 1]);
            }
    for (int i = 0; i < nTuvs; ++i) {
        const double t = tuvs[i].x, u = tuvs[i].y, v = tuvs[i].z;
        const double magSqrF = magSqr(C + Ct * t + Cu * u + Cv * v + Ctu * t * u + Ctv * t * v);
        const double magSqrErrF =
            magSqr(1 * cmptMag(C) + 2 * cmptMag(Ct) * std::fabs(t) + 2 * cmptMag(Cu) * std::fabs(u) +
                   2 * cmptMag(Cv) * std::fabs(v) + 3 * cmptMag(Ctu) * std::fabs(t) * std::fabs(u) +
                   3 * cmptMag(Ctv) * std::fabs(t) * std::fabs(v)) *
            kSmall;
        if (magSqrF < magSqrErrF) {
            result = tuvs[i];
            return true;
        }
    }
    return false;
}

double srcEdgeTgtPointOffset(const V3& s0, const V3& s1, const V3& n0, const V3& n1, const V3& tgtP) {
    const T3 A{s1 - s0, n0, n1};
    const double detA = det(A);
    const T3 T = cofRows(A);
    const V3 detAY = tDotV(T, tgtP - s0);
    const double Yx = protectedDivideAndClip01(detAY.x, detA);
    const double offset = Yx * detAY.y - (1 - Yx) * detAY.z;
    return offset == 0 ? -kVSmall : offset;
}
double srcEdgeTgtPointOffsetDir(const V3& s0, const V3& s1, const V3& n0, const V3& n1, const V3& tgtP, bool dir) {
    return dir ? srcEdgeTgtPointOffset(s0, s1, n0, n1, tgtP) : -srcEdgeTgtPointOffset(s1, s0, n1, n0, tgtP);
}
double srcPointTgtEdgeOffset(const V3& srcP, const V3& srcN, const V3& t0, const V3& t1) {
    const T3 A{srcN, t1 - t0, cross(srcN, t1 - t0)};
    const double detA = det(A);
    const T3 T = cofRows(A);
    const V3 detAY = tDotV(T, t0 - srcP);
    const double offset = protectedDivide(detAY.z, detA);
    return offset == 0 ? -kVSmall : offset;
}
double srcPointTgtEdgeOffsetDir(const V3& srcP, const V3& srcN, const V3& t0, const V3& t1, bool dir) {
    return dir ? srcPointTgtEdgeOffset(srcP, srcN, t0, t1) : -srcPointTgtEdgeOffset(srcP, srcN, t1, t0);
}

std::array<double, 2> srcEdgeTgtEdgeIntersection(const V3& s0, const V3& s1, const V3& n0, const V3& n1, const V3& t0,
                                                 const V3& t1) {
    double srcT, tgtT;
    V3 sol;
    if (solveProjection(s0 - t0, s1 - s0, t0 - t1, n0, V3{}, n1 - n0, {0, 1, -1}, sol)) {
        srcT = sol.x;
        tgtT = sol.y;
    } else {
        double tgtT0 = 0, tgtT1 = 1;
        const double o0 = srcEdgeTgtPointOffset(s0, s1, n0, n1, t0);
        const double o1 = srcEdgeTgtPointOffset(s0, s1, n0, n1, t1);
        const double s = o0 > o1 ? +1 : -1;
        const label nIter = static_cast<label>(std::ceil(std::log2(1 / kSmall)));
        for (label i = 0; i < nIter; ++i) {
            const double tt = (tgtT0 + tgtT1) / 2;
            const V3 tgtP = (1 - tt) * t0 + tt * t1;
            const double o = s * srcEdgeTgtPointOffset(s0, s1, n0, n1, tgtP);
            if (o > 0)
                tgtT0 = tt;
            else
                tgtT1 = tt;
        }
        tgtT = (tgtT0 + tgtT1) / 2;
        const V3 srcDP = s1 - s0;
        const V3 tgtP = (1 - tgtT) * t0 + tgtT * t1;
        const T3 A{srcDP, n0, n1};
        const double detA = det(A);
        const V3 Tx = cross(A.y, A.z);
        const double magDetAYx = signOf(detA) * dot(Tx, tgtP - s0);
        const double srcTStar = protectedDivideAndClip01(magDetAYx, std::fabs(detA));
        const V3 srcN = (1 - srcTStar) * n0 + srcTStar * n1;
        const V3 srcDPPerpN = srcDP - dot(srcDP, srcN) * srcN;
        srcT = protectedDivideAndClip01(dot(tgtP - s0, srcDPPerpN), dot(srcDP, srcDPPerpN));
    }
    return {srcT, tgtT};
}

B3 srcTriTgtPointIntersection(const std::array<V3, 3>& srcPs, const std::array<V3, 3>& srcNs, const V3& tgtP) {
    auto srcPN = [](const std::array<V3, 3>& pn, const V2& ts) {
        const double t0 = 1 - ts.x - ts.y;
        return t0 * pn[0] + ts.x * pn[1] + ts.y * pn[2];
    };
    auto offset = [&](const V2& ts0, const V2& ts1) {
        return srcEdgeTgtPointOffset(srcPN(srcPs, ts0), srcPN(srcPs, ts1), srcPN(srcNs, ts0), srcPN(srcNs, ts1), tgtP);
    };
    const double oA = offset(V2{0, 0}, V2{1, 0});
    const double oB = offset(V2{1, 0}, V2{0, 1});
    const double oC = offset(V2{0, 1}, V2{0, 0});
    const B3 offsets{oA, oB, oC};
    const label nIter = static_cast<label>(std::ceil(std::log2(1 / kSmall)));
    if (offsets[static_cast<std::size_t>(findMinI(offsets))] >= 0 ||
        offsets[static_cast<std::size_t>(findMaxI(offsets))] <= 0) {
        double srcT, srcU;
        V3 sol;
        if (solveProjection(srcPs[0] - tgtP, srcNs[0], srcPs[1] - srcPs[0], srcPs[2] - srcPs[0], srcNs[1] - srcNs[0],
                            srcNs[2] - srcNs[0], {-1, 0, 0}, sol)) {
            srcT = sol.y;
            srcU = sol.z;
        } else {
            const double sign = offsets[static_cast<std::size_t>(findMinI(offsets))] > 0 ? +1 : -1;
            V2 a{0, 0}, b{1, 0}, c{0, 1};
            for (label i = 0; i < nIter; ++i) {
                const V2 ab{(a.x + b.x) / 2, (a.y + b.y) / 2};
                const V2 bc{(b.x + c.x) / 2, (b.y + c.y) / 2};
                const V2 ca{(c.x + a.x) / 2, (c.y + a.y) / 2};
                const B3 o{sign * offset(ca, ab), sign * offset(ab, bc), sign * offset(bc, ca)};
                const int mi = findMinI(o);
                if (o[static_cast<std::size_t>(mi)] > 0) {
                    a = ab;
                    b = bc;
                    c = ca;
                } else if (mi == 0) {
                    c = ca;
                    b = ab;
                } else if (mi == 1) {
                    a = ab;
                    c = bc;
                } else {
                    b = bc;
                    a = ca;
                }
            }
            srcT = (a.x + b.x + c.x) / 3;
            srcU = (a.y + b.y + c.y) / 3;
        }
        return {1 - srcT - srcU, srcT, srcU};
    }
    for (int srcEi = 0; srcEi < 3; ++srcEi) {
        const int srcEi0 = (srcEi + 2) % 3, srcEi1 = (srcEi + 1) % 3;
        if (offsets[static_cast<std::size_t>(srcEi)] <= 0 && offsets[static_cast<std::size_t>(srcEi0)] >= 0 &&
            offsets[static_cast<std::size_t>(srcEi1)] >= 0) {
            const int p0 = srcEi, p1 = (srcEi + 1) % 3, pOpp = (srcEi + 2) % 3;
            double srcT, srcU;
            V3 sol;
            const V3& P0 = srcPs[static_cast<std::size_t>(p0)];
            const V3& P1 = srcPs[static_cast<std::size_t>(p1)];
            const V3& POpp = srcPs[static_cast<std::size_t>(pOpp)];
            const V3& N0 = srcNs[static_cast<std::size_t>(p0)];
            const V3& N1 = srcNs[static_cast<std::size_t>(p1)];
            if (solveProjection(P0 - tgtP, P1 - P0, P0 - POpp, N0, P1 - P0, N1 - N0, {0, -1, -1}, sol)) {
                srcT = sol.x;
                srcU = sol.y;
            } else {
                const V2 tsOpp{static_cast<double>(pOpp == 1), static_cast<double>(pOpp == 2)};
                const V2 ts0{static_cast<double>(p0 == 1), static_cast<double>(p0 == 2)};
                const V2 ts1{static_cast<double>(p1 == 1), static_cast<double>(p1 == 2)};
                double t0 = 0, t1 = 1;
                for (label i = 0; i < nIter; ++i) {
                    const double t = (t0 + t1) / 2;
                    const V2 ts01{ts0.x * (1 - t) + ts1.x * t, ts0.y * (1 - t) + ts1.y * t};
                    const double o = offset(tsOpp, ts01);
                    if (o > 0)
                        t0 = t;
                    else
                        t1 = t;
                }
                srcT = (t0 + t1) / 2;
                srcU = solveProjectionGivenT(P0 - tgtP, P1 - P0, P0 - POpp, N0, P1 - P0, N1 - N0, {0, -1, -1}, srcT).y;
            }
            B3 y{};
            y[static_cast<std::size_t>(pOpp)] = -srcU;
            y[static_cast<std::size_t>(p0)] = (1 + srcU) * (1 - srcT);
            y[static_cast<std::size_t>(p1)] = (1 + srcU) * srcT;
            return y;
        }
    }
    for (int srcPi = 0; srcPi < 3; ++srcPi) {
        const int eOpp = (srcPi + 1) % 3;
        const int e0 = (srcPi + 2) % 3, e1 = srcPi;
        if (offsets[static_cast<std::size_t>(eOpp)] >= 0 && offsets[static_cast<std::size_t>(e0)] <= 0 &&
            offsets[static_cast<std::size_t>(e1)] <= 0) {
            const int p0 = (srcPi + 2) % 3, p1 = (srcPi + 1) % 3;
            const V3& P = srcPs[static_cast<std::size_t>(srcPi)];
            const T3 A{P - srcPs[static_cast<std::size_t>(p0)], P - srcPs[static_cast<std::size_t>(p1)],
                       srcNs[static_cast<std::size_t>(srcPi)]};
            const V3 T0 = cross(A.y, A.z), T1 = cross(A.z, A.x);
            const double detA = dot(A.x, T0);
            const double srcT = protectedDivide(dot(T0, tgtP - P), detA);
            const double srcU = protectedDivide(dot(T1, tgtP - P), detA);
            B3 y{};
            y[static_cast<std::size_t>(p0)] = -srcT;
            y[static_cast<std::size_t>(p1)] = -srcU;
            y[static_cast<std::size_t>(srcPi)] = 1 + srcT + srcU;
            return y;
        }
    }
    throw std::runtime_error("non-conformal intersection: a point could not be classified within a triangle");
}

B3 srcPointTgtTriIntersection(const V3& srcP, const V3& srcN, const std::array<V3, 3>& tgtPs) {
    const T3 A{tgtPs[1] - tgtPs[0], tgtPs[2] - tgtPs[0], -srcN};
    const double detA = det(A);
    const V3 T0 = cross(A.y, A.z), T1 = cross(A.z, A.x);
    const T3 T{-T0 - T1, T0, T1};
    const V3 detAY = tDotV(T, srcP - tgtPs[0]) + V3{detA, 0, 0};
    const V3 cm = cmptMag(detAY);
    const double maxMagDetAY = std::fabs(detAY[findMaxI(std::array<double, 3>{cm.x, cm.y, cm.z})]);
    if (maxMagDetAY / kVGreat < std::fabs(detA)) {
        const V3 y = detAY / detA;
        return {y.x, y.y, y.z};
    }
    if (maxMagDetAY > 0) {
        const V3 y = detAY / maxMagDetAY * kVGreat;
        return {y.x, y.y, y.z};
    }
    const T2 A2{dot(A.x, A.x), dot(A.x, A.y), dot(A.y, A.x), dot(A.y, A.y)};
    const double detA2 = det2(A2);
    const V2 detAY2 = t2DotV2(cof2(A2), V2{dot(A.x, srcP - tgtPs[0]), dot(A.y, srcP - tgtPs[0])});
    // (OpenFOAM 13 indexes detAY, not detAY2, here.)
    const double maxMagDetAY2 = std::fabs(detAY[std::fabs(detAY2.y) > std::fabs(detAY2.x) ? 1 : 0]);
    if (maxMagDetAY2 / kVGreat < std::fabs(detA2)) {
        const V2 y2{detAY2.x / detA2, detAY2.y / detA2};
        return {1 - (y2.x + y2.y), y2.x, y2.y};
    }
    return {-kVGreat, kVGreat, kVGreat};
}

template <class T>
T srcTriInterpolate(const B3& y, const std::array<T, 3>& psi) {
    const int yMini = findMinI(y);
    if (y[static_cast<std::size_t>(yMini)] >= 0) return y[0] * psi[0] + y[1] * psi[1] + y[2] * psi[2];
    B3 z = y;
    z[static_cast<std::size_t>(yMini)] = kVGreat;
    const int yMidi = findMinI(z);
    if (y[static_cast<std::size_t>(yMidi)] >= 0) {
        const int i0 = (yMini + 1) % 3, i1 = (i0 + 1) % 3;
        return (y[static_cast<std::size_t>(i0)] * psi[static_cast<std::size_t>(i0)] +
                y[static_cast<std::size_t>(i1)] * psi[static_cast<std::size_t>(i1)]) /
               (y[static_cast<std::size_t>(i0)] + y[static_cast<std::size_t>(i1)]);
    }
    return psi[static_cast<std::size_t>(findMaxI(y))];
}
inline V3 tgtTriInterpolate(const B3& y, const std::array<V3, 3>& psi) {
    return y[0] * psi[0] + y[1] * psi[1] + y[2] * psi[2];
}

// triIntersect::location: (src, tgt) labels; points >= 0, edges -1 - e.
struct Loc {
    static constexpr label noi = -std::numeric_limits<label>::max();
    label a = noi, b = noi;
    static Loc srcPoint(label p) { return {p, noi}; }
    static Loc tgtPoint(label p) { return {noi, p}; }
    static Loc srcTgtPoint(label s, label t) { return {s, t}; }
    static Loc intersection(label se, label te) { return {-1 - se, -1 - te}; }
    bool isNull() const { return a == noi && b == noi; }
    bool isSrcPoint() const { return a != noi && a >= 0; }
    bool isTgtPoint() const { return b != noi && b >= 0; }
    bool isSrcNotTgtPoint() const { return isSrcPoint() && !isTgtPoint(); }
    bool isTgtNotSrcPoint() const { return !isSrcPoint() && isTgtPoint(); }
    bool isSrcAndTgtPoint() const { return isSrcPoint() && isTgtPoint(); }
    bool isIntersection() const { return a != noi && a < 0 && b != noi && b < 0; }
    label srcPointi() const { return a; }
    label tgtPointi() const { return b; }
    label srcEdgei() const { return -1 - a; }
    label tgtEdgei() const { return -1 - b; }
};

int countIn(const I3& l, label v) { return static_cast<int>(std::count(l.begin(), l.end(), v)); }
int findIn(const I3& l, label v) {
    const auto it = std::find(l.begin(), l.end(), v);
    return it == l.end() ? -1 : static_cast<int>(it - l.begin());
}

void srcInTgt(const std::array<V3, 3>& srcPs, const std::array<V3, 3>& srcNs, const std::array<V3, 3>& tgtPs,
              II3& srcInTgtEdge, I3& srcInTgtTri) {
    // srcTgtEdgeOffset (owns all false: tgtOwns -> direction false)
    D33 r{};
    const V3 tgtN = [&] {
        const V3 a = 0.5 * cross(tgtPs[1] - tgtPs[0], tgtPs[2] - tgtPs[0]);
        const double m = mag(a);
        return m > 0 ? a / m : V3{};
    }();
    std::array<bool, 3> fwd{};
    for (int p = 0; p < 3; ++p)
        fwd[static_cast<std::size_t>(p)] = dot(srcNs[static_cast<std::size_t>(p)], tgtN) < kMaxDot;
    for (int p = 0; p < 3; ++p)
        if (fwd[static_cast<std::size_t>(p)])
            for (int e = 0; e < 3; ++e)
                r[static_cast<std::size_t>(p)][static_cast<std::size_t>(e)] = srcPointTgtEdgeOffsetDir(
                    srcPs[static_cast<std::size_t>(p)], srcNs[static_cast<std::size_t>(p)],
                    tgtPs[static_cast<std::size_t>(e)], tgtPs[static_cast<std::size_t>((e + 1) % 3)], false);
    for (int p = 0; p < 3; ++p)
        if (!fwd[static_cast<std::size_t>(p)]) r[static_cast<std::size_t>(p)] = {-kVGreat, -kVGreat, -kVGreat};
    for (int e = 0; e < 3; ++e) {
        const int p0 = e, p1 = (e + 1) % 3;
        if (fwd[static_cast<std::size_t>(p0)] != fwd[static_cast<std::size_t>(p1)]) {
            const double t =
                protectedDivide(kMaxDot - dot(srcNs[static_cast<std::size_t>(p0)], tgtN),
                                dot(srcNs[static_cast<std::size_t>(p1)] - srcNs[static_cast<std::size_t>(p0)], tgtN));
            const V3 P = (1 - t) * srcPs[static_cast<std::size_t>(p0)] + t * srcPs[static_cast<std::size_t>(p1)];
            const V3 N = (1 - t) * srcNs[static_cast<std::size_t>(p0)] + t * srcNs[static_cast<std::size_t>(p1)];
            for (int te = 0; te < 3; ++te)
                r[static_cast<std::size_t>(fwd[static_cast<std::size_t>(p0)] ? p1 : p0)][static_cast<std::size_t>(te)] =
                    srcPointTgtEdgeOffsetDir(P, N, tgtPs[static_cast<std::size_t>(te)],
                                             tgtPs[static_cast<std::size_t>((te + 1) % 3)], false);
        }
    }
    for (int p = 0; p < 3; ++p)
        for (int e = 0; e < 3; ++e)
            srcInTgtEdge[static_cast<std::size_t>(p)][static_cast<std::size_t>(e)] =
                r[static_cast<std::size_t>(p)][static_cast<std::size_t>(e)] > 0 ? +1 : -1;
    for (int p = 0; p < 3; ++p)
        srcInTgtTri[static_cast<std::size_t>(p)] = countIn(srcInTgtEdge[static_cast<std::size_t>(p)], 1) == 3 ? +1 : -1;
}

void tgtInSrc(const std::array<V3, 3>& srcPs, const std::array<V3, 3>& srcNs, const std::array<V3, 3>& tgtPs,
              II3& tgtInSrcEdge, I3& tgtInSrcTri) {
    for (int tp = 0; tp < 3; ++tp)
        for (int se = 0; se < 3; ++se) {
            const int p0 = se, p1 = (se + 1) % 3;
            const double o =
                srcEdgeTgtPointOffsetDir(srcPs[static_cast<std::size_t>(p0)], srcPs[static_cast<std::size_t>(p1)],
                                         srcNs[static_cast<std::size_t>(p0)], srcNs[static_cast<std::size_t>(p1)],
                                         tgtPs[static_cast<std::size_t>(tp)], false);
            tgtInSrcEdge[static_cast<std::size_t>(tp)][static_cast<std::size_t>(se)] = o > 0 ? +1 : -1;
        }
    const V3 tgtN = [&] {
        const V3 a = 0.5 * cross(tgtPs[1] - tgtPs[0], tgtPs[2] - tgtPs[0]);
        const double m = mag(a);
        return m > 0 ? a / m : V3{};
    }();
    for (int tp = 0; tp < 3; ++tp) {
        tgtInSrcTri[static_cast<std::size_t>(tp)] =
            countIn(tgtInSrcEdge[static_cast<std::size_t>(tp)], 1) == 3 ? +1 : -1;
        if (tgtInSrcTri[static_cast<std::size_t>(tp)] == 1) {
            const B3 ts = srcTriTgtPointIntersection(srcPs, srcNs, tgtPs[static_cast<std::size_t>(tp)]);
            const V3 srcN = srcTriInterpolate(ts, srcNs);
            tgtInSrcTri[static_cast<std::size_t>(tp)] = dot(srcN, tgtN) < kMaxDot ? +1 : -1;
        }
    }
}

bool generateLocations(const I3& tgtSrcPis, const II3& srcInTgtEdge, const II3& tgtInSrcEdge, const I3& srcInTgtTri,
                       const I3& tgtInSrcTri, std::vector<Loc>& pl) {
    (void)srcInTgtTri;
    for (int se = 0; se < 3; ++se) {
        bool outside = true;
        for (int tp = 0; tp < 3; ++tp)
            if (tgtInSrcEdge[static_cast<std::size_t>(tp)][static_cast<std::size_t>(se)] == 1) {
                outside = false;
                break;
            }
        if (outside) return true;
    }
    {
        int n = 0;
        for (const I3& r : srcInTgtEdge)
            if (r[0] == -1 && r[1] == -1 && r[2] == -1) ++n;
        if (n == 3) return true;
    }
    auto add = [&pl](const Loc l1, const Loc l2 = Loc(), const bool doAdd = true) {
        if (!pl.empty()) {
            const Loc l0 = pl.back();
            if (l0.isIntersection() || l0.isSrcAndTgtPoint()) {
                const label srcEi0 = l0.isIntersection() ? l0.srcEdgei() : (l0.srcPointi() + 2) % 3;
                const label tgtEi0 = l0.isIntersection() ? l0.tgtEdgei() : l0.tgtPointi();
                const label srcEi1 = l1.isIntersection() ? l1.srcEdgei() : l1.srcPointi();
                const label tgtEi1 = l1.isIntersection() ? l1.tgtEdgei() : (l1.tgtPointi() + 2) % 3;
                if ((l0.isIntersection() && l1.isIntersection()) || tgtEi0 != tgtEi1)
                    for (label e = srcEi0; e != srcEi1; e = (e + 2) % 3) pl.push_back(Loc::srcPoint(e));
            }
        }
        if (doAdd) {
            pl.push_back(l1);
            if (!l2.isNull()) pl.push_back(l2);
        }
    };
    auto S = [&](label p, label e) { return srcInTgtEdge[static_cast<std::size_t>(p)][static_cast<std::size_t>(e)]; };
    auto inTriToOut = [&](label tgtEi, label outEi1, label outPi1, bool rev) {
        const label srcEi = outEi1 != -1            ? outEi1
                            : S(outPi1, tgtEi) == 1 ? (outPi1 + 2 * rev) % 3
                                                    : (outPi1 + 2 * !rev) % 3;
        add(Loc::intersection(srcEi, tgtEi));
    };
    auto isPointToOutEdge = [&](label tgtEi, label isPi0, label outEi1, bool rev) {
        const label next = (isPi0 + 2 * rev) % 3;
        const label opp = (isPi0 + 1) % 3;
        if (S((isPi0 + 1) % 3, tgtEi) == -1 && S((isPi0 + 2) % 3, tgtEi) == -1) return false;
        if (outEi1 == next) return false;
        if (outEi1 == opp) add(Loc::intersection(opp, tgtEi));
        return true;
    };
    auto isPointToOutCorner = [](label, label isPi0, label outPi1, bool rev) {
        return outPi1 != (isPi0 + 1 + rev) % 3;
    };
    auto outEdgeToOutEdge = [&](label tgtEi, label outEi0, label outEi1) {
        const label srcPi = (5 - outEi0 - outEi1) % 3;
        if ((outEi0 != (outEi1 + 1) % 3) && (S(srcPi, tgtEi) != 1)) return false;
        if ((outEi0 == (outEi1 + 1) % 3) != (S(srcPi, tgtEi) == 1))
            add(Loc::intersection(outEi0, tgtEi), Loc::intersection(outEi1, tgtEi));
        return true;
    };
    auto outEdgeToOutCorner = [&](label tgtEi, label outEi0, label outPi1, bool rev) {
        if (outEi0 == outPi1) return !rev;
        if ((outEi0 + 1) % 3 == outPi1) return rev;
        const label prev = (outPi1 + 1 + !rev) % 3;
        if (S(prev, tgtEi) == -1) return false;
        const label next = (outPi1 + 1 + rev) % 3;
        if (S(next, tgtEi) == 1) return true;
        Loc l1 = Loc::intersection(outEi0, tgtEi);
        const label srcEi = S(outPi1, tgtEi) == 1 ? (outPi1 + 2 * rev) % 3 : (outPi1 + 2 * !rev) % 3;
        Loc l2 = Loc::intersection(srcEi, tgtEi);
        if (rev) std::swap(l1, l2);
        add(l1, l2);
        return true;
    };
    auto outCornerToOutCorner = [](label, label outPi0, label outPi1) { return outPi0 != (outPi1 + 2) % 3; };
    auto fail = [&pl] {
        pl.clear();
        return false;
    };
    for (label tgtEi = 0; tgtEi < 3; ++tgtEi) {
        const label tp0 = tgtEi, tp1 = (tgtEi + 1) % 3;
        const I3& E0 = tgtInSrcEdge[static_cast<std::size_t>(tp0)];
        const I3& E1 = tgtInSrcEdge[static_cast<std::size_t>(tp1)];
        const bool in0 = tgtInSrcTri[static_cast<std::size_t>(tp0)] == 1;
        const bool in1 = tgtInSrcTri[static_cast<std::size_t>(tp1)] == 1;
        const label isPi0 =
            tgtInSrcTri[static_cast<std::size_t>(tp0)] == 0 ? tgtSrcPis[static_cast<std::size_t>(tp0)] : -1;
        const label isPi1 =
            tgtInSrcTri[static_cast<std::size_t>(tp1)] == 0 ? tgtSrcPis[static_cast<std::size_t>(tp1)] : -1;
        const label outEi0 = countIn(E0, -1) == 1 ? findIn(E0, -1) : -1;
        const label outEi1 = countIn(E1, -1) == 1 ? findIn(E1, -1) : -1;
        const label outPi0 = countIn(E0, -1) == 2 ? (findIn(E0, 1) + 2) % 3 : -1;
        const label outPi1 = countIn(E1, -1) == 2 ? (findIn(E1, 1) + 2) % 3 : -1;
        if (in0) pl.push_back(Loc::tgtPoint(tp0));
        if (isPi0 != -1) add(Loc::srcTgtPoint(isPi0, tp0));
        if ((in0 && in1) || (outEi0 != -1 && outEi0 == outEi1) || (outPi0 != -1 && outPi0 == outPi1)) {
        } else if ((in0 && isPi1 != -1) || (isPi0 != -1 && in1)) {
        } else if (in0 && (outEi1 != -1 || outPi1 != -1)) {
            inTriToOut(tgtEi, outEi1, outPi1, false);
        } else if ((outEi0 != -1 || outPi0 != -1) && in1) {
            inTriToOut(tgtEi, outEi0, outPi0, true);
        } else if (isPi0 != -1 && isPi1 != -1) {
            if (isPi0 != (isPi1 + 1) % 3) return fail();
        } else if (isPi0 != -1 && outEi1 != -1) {
            if (!isPointToOutEdge(tgtEi, isPi0, outEi1, false)) return fail();
        } else if (outEi0 != -1 && isPi1 != -1) {
            if (!isPointToOutEdge(tgtEi, isPi1, outEi0, true)) return fail();
        } else if (isPi0 != -1 && outPi1 != -1) {
            if (!isPointToOutCorner(tgtEi, isPi0, outPi1, false)) return fail();
        } else if (outPi0 != -1 && isPi1 != -1) {
            if (!isPointToOutCorner(tgtEi, isPi1, outPi0, true)) return fail();
        } else if (outEi0 != -1 && outEi1 != -1) {
            if (!outEdgeToOutEdge(tgtEi, outEi0, outEi1)) return fail();
        } else if (outEi0 != -1 && outPi1 != -1) {
            if (!outEdgeToOutCorner(tgtEi, outEi0, outPi1, false)) return fail();
        } else if (outPi0 != -1 && outEi1 != -1) {
            if (!outEdgeToOutCorner(tgtEi, outEi1, outPi0, true)) return fail();
        } else if (outPi0 != -1 && outPi1 != -1) {
            if (!outCornerToOutCorner(tgtEi, outPi0, outPi1)) return fail();
        } else {
            return fail();
        }
    }
    if (!pl.empty()) {
        const Loc l = pl.front();
        if (l.isIntersection() || l.isSrcAndTgtPoint()) add(l, Loc(), false);
    } else {
        for (label p = 2; p >= 0; --p) pl.push_back(Loc::srcPoint(p));
    }
    std::reverse(pl.begin(), pl.end());
    return true;
}

void generateGeometry(const std::array<V3, 3>& srcPs, const std::array<V3, 3>& srcNs, const std::array<V3, 3>& tgtPs,
                      std::vector<V3>& srcPoints, std::vector<V3>& srcPointNormals, std::vector<V3>& tgtPoints,
                      const std::vector<Loc>& pl) {
    srcPoints.resize(pl.size());
    srcPointNormals.resize(pl.size());
    tgtPoints.resize(pl.size());
    for (std::size_t i = 0; i < pl.size(); ++i) {
        const Loc& l = pl[i];
        if (l.isSrcAndTgtPoint()) {
            srcPoints[i] = srcPs[static_cast<std::size_t>(l.srcPointi())];
            srcPointNormals[i] = srcNs[static_cast<std::size_t>(l.srcPointi())];
            tgtPoints[i] = tgtPs[static_cast<std::size_t>(l.tgtPointi())];
        } else if (l.isSrcPoint()) {
            const V3& srcP = srcPs[static_cast<std::size_t>(l.srcPointi())];
            const V3& srcN = srcNs[static_cast<std::size_t>(l.srcPointi())];
            B3 ts = srcPointTgtTriIntersection(srcP, srcN, tgtPs);
            if (std::min(std::min(ts[0], ts[1]), ts[2]) < 0) {
                const int iMin = findMinI(ts);
                const int iMax = findMaxI(ts);
                const int iMid = 3 - iMin - iMax;
                if (ts[static_cast<std::size_t>(iMid)] < 0) {
                    ts[static_cast<std::size_t>(iMin)] = 0;
                    ts[static_cast<std::size_t>(iMax)] = 1;
                    ts[static_cast<std::size_t>(iMid)] = 0;
                } else {
                    const double t = ts[static_cast<std::size_t>(iMax)] + ts[static_cast<std::size_t>(iMid)];
                    ts[static_cast<std::size_t>(iMin)] = 0;
                    ts[static_cast<std::size_t>(iMax)] /= t;
                    ts[static_cast<std::size_t>(iMid)] /= t;
                }
            }
            srcPoints[i] = srcP;
            srcPointNormals[i] = srcN;
            tgtPoints[i] = tgtTriInterpolate(ts, tgtPs);
        } else if (l.isTgtPoint()) {
            const V3& tgtP = tgtPs[static_cast<std::size_t>(l.tgtPointi())];
            const B3 ts = srcTriTgtPointIntersection(srcPs, srcNs, tgtP);
            srcPoints[i] = srcTriInterpolate(ts, srcPs);
            srcPointNormals[i] = srcTriInterpolate(ts, srcNs);
            tgtPoints[i] = tgtP;
        } else {
            const label s0 = l.srcEdgei(), s1 = (s0 + 1) % 3;
            const label t0 = l.tgtEdgei(), t1 = (t0 + 1) % 3;
            const auto ts =
                srcEdgeTgtEdgeIntersection(srcPs[static_cast<std::size_t>(s0)], srcPs[static_cast<std::size_t>(s1)],
                                           srcNs[static_cast<std::size_t>(s0)], srcNs[static_cast<std::size_t>(s1)],
                                           tgtPs[static_cast<std::size_t>(t0)], tgtPs[static_cast<std::size_t>(t1)]);
            const double srcT = ts[0], tgtT = ts[1];
            srcPoints[i] =
                (1 - srcT) * srcPs[static_cast<std::size_t>(s0)] + srcT * srcPs[static_cast<std::size_t>(s1)];
            srcPointNormals[i] =
                (1 - srcT) * srcNs[static_cast<std::size_t>(s0)] + srcT * srcNs[static_cast<std::size_t>(s1)];
            tgtPoints[i] =
                (1 - tgtT) * tgtPs[static_cast<std::size_t>(t0)] + tgtT * tgtPs[static_cast<std::size_t>(t1)];
        }
    }
}

void intersectTris(const std::array<V3, 3>& srcPs, const std::array<V3, 3>& srcNs, const std::array<V3, 3>& tgtPs,
                   std::vector<V3>& srcPoints, std::vector<V3>& srcPointNormals, std::vector<V3>& tgtPoints,
                   std::vector<Loc>& pl) {
    II3 srcInTgtEdge{}, tgtInSrcEdge{};
    I3 srcInTgtTri{}, tgtInSrcTri{};
    srcInTgt(srcPs, srcNs, tgtPs, srcInTgtEdge, srcInTgtTri);
    tgtInSrc(srcPs, srcNs, tgtPs, tgtInSrcEdge, tgtInSrcTri);
    // (srcTgtPis / tgtSrcPis are all -1 for patch intersections: thisIsOther
    // changes nothing.)
    generateLocations({-1, -1, -1}, srcInTgtEdge, tgtInSrcEdge, srcInTgtTri, tgtInSrcTri, pl);
    generateGeometry(srcPs, srcNs, tgtPs, srcPoints, srcPointNormals, tgtPoints, pl);
}

// treeBoundBox
struct BB {
    V3 mn{kVGreat, kVGreat, kVGreat}, mx{-kVGreat, -kVGreat, -kVGreat};
    void add(const V3& p) {
        mn = {std::min(mn.x, p.x), std::min(mn.y, p.y), std::min(mn.z, p.z)};
        mx = {std::max(mx.x, p.x), std::max(mx.y, p.y), std::max(mx.z, p.z)};
    }
    bool overlaps(const BB& b) const {
        return b.mx.x >= mn.x && b.mn.x <= mx.x && b.mx.y >= mn.y && b.mn.y <= mx.y && b.mx.z >= mn.z && b.mn.z <= mx.z;
    }
    void inflate(double s) {
        const V3 ext = V3{s, s, s} * mag(mx - mn);
        mn -= ext;
        mx += ext;
    }
};
BB combine(const BB& a, const BB& b) {
    BB r;
    r.mn = {std::min(a.mn.x, b.mn.x), std::min(a.mn.y, b.mn.y), std::min(a.mn.z, b.mn.z)};
    r.mx = {std::max(a.mx.x, b.mx.x), std::max(a.mx.y, b.mx.y), std::max(a.mx.z, b.mx.z)};
    return r;
}
inline Vec3 toVec(const V3& p) {
    return Vec3{static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z)};
}
inline octree::Box toBox(const BB& b) { return octree::Box{toVec(b.mn), toVec(b.mx)}; }

BB srcFaceBox(const Patch& src, const std::vector<V3>& srcN, label f) {
    std::vector<V3> ps;
    for (label q : src.localFaces[static_cast<std::size_t>(f)])
        ps.push_back(src.localPoints[static_cast<std::size_t>(q)]);
    const double l = std::sqrt(mag(faceArea(ps)));
    BB b;
    for (label q : src.localFaces[static_cast<std::size_t>(f)]) {
        const V3& p = src.localPoints[static_cast<std::size_t>(q)];
        const V3& n = srcN[static_cast<std::size_t>(q)];
        b.add(p - l / 2 * n);
        b.add(p + l / 2 * n);
    }
    return b;
}
BB tgtFaceBox(const Patch& tgt, label f) {
    BB b;
    for (label q : tgt.localFaces[static_cast<std::size_t>(f)]) b.add(tgt.localPoints[static_cast<std::size_t>(q)]);
    return b;
}

// Iteration order of an OpenFOAM 13 labelHashSet (see extrude_mesh.cpp).
std::vector<label> hashSetOrder13(const std::vector<label>& inserted, std::size_t cap) {
    std::vector<std::vector<label>> table(cap);
    std::size_t size = 0;
    auto rehash = [&](std::size_t newCap) {
        std::vector<std::vector<label>> nt(newCap);
        for (const auto& bucket : table)
            for (label k : bucket) {
                auto& b = nt[static_cast<std::size_t>(k) & (newCap - 1)];
                b.insert(b.begin(), k);
            }
        table.swap(nt);
        cap = newCap;
    };
    for (label k : inserted) {
        if (cap == 0) rehash(2);
        auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
        b.insert(b.begin(), k);
        ++size;
        if (static_cast<double>(size) / static_cast<double>(cap) > 0.8) rehash(2 * cap);
    }
    std::vector<label> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}
std::size_t canonicalSize(label n) {
    if (n < 1) return 0;
    std::size_t g = static_cast<std::size_t>(n);
    if (g & (g - 1)) {
        g = 1;
        while (g < static_cast<std::size_t>(n)) g <<= 1;
    }
    return g;
}

int edgeCompare(const std::array<label, 2>& a, label b0, label b1) {
    if (a[0] == b0 && a[1] == b1) return 1;
    if (a[0] == b1 && a[1] == b0) return -1;
    return 0;
}

Part sumParts(const std::vector<Part>& ps) {
    Part r(V3{}, V3{std::nan(""), std::nan(""), std::nan("")});
    for (const Part& p : ps) r += p;
    return r;
}

// A number at the log's precision (OpenFOAM 13: writePrecision).
std::string fmtG(std::streamsize precision, double v) {
    std::ostringstream s;
    s.precision(precision);
    s << v;
    return s.str();
}

}  // namespace

// ---- intersection patchToPatch -------------------------------------------------

bool Intersection::intersectFaces(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt, label srcFacei,
                                  label tgtFacei) {
    const std::size_t sf = static_cast<std::size_t>(srcFacei), tf = static_cast<std::size_t>(tgtFacei);
    if (!srcFaceBox(src, srcN, srcFacei).overlaps(tgtFaceBox(tgt, tgtFacei))) return false;
    auto triangulate = [](const Patch& p, std::size_t f, std::vector<I3>& tp, std::vector<I3>& te) {
        std::vector<V3> ps;
        for (label q : p.localFaces[f]) ps.push_back(p.localPoints[static_cast<std::size_t>(q)]);
        triangulatePolygon(ps, tp, te);
        for (I3& t : tp)
            for (label& q : t) q = p.localFaces[f][static_cast<std::size_t>(q)];
    };
    if (srcTriPoints_[sf].empty()) triangulate(src, sf, srcTriPoints_[sf], srcTriFaceEdges_[sf]);
    if (tgtTriPoints_[tf].empty()) triangulate(tgt, tf, tgtTriPoints_[tf], tgtTriFaceEdges_[tf]);

    bool srcCouplesB = false, tgtCouplesB = false;
    Couple srcCouple, tgtCouple;
    const std::vector<label>& sF = src.localFaces[sf];
    const std::vector<label>& tF = tgt.localFaces[tf];
    std::vector<Part> srcFaceEdgePart(sF.size()), tgtFaceEdgePart(tF.size());
    for (std::size_t i = 0; i < sF.size(); ++i)
        srcFaceEdgePart[i] = Part(V3{}, 0.5 * (src.localPoints[static_cast<std::size_t>(sF[i])] +
                                               src.localPoints[static_cast<std::size_t>(sF[(i + 1) % sF.size()])]));
    for (std::size_t i = 0; i < tF.size(); ++i)
        tgtFaceEdgePart[i] = Part(V3{}, 0.5 * (tgt.localPoints[static_cast<std::size_t>(tF[i])] +
                                               tgt.localPoints[static_cast<std::size_t>(tF[(i + 1) % tF.size()])]));
    Part errorPart(V3{}, src.faceCentres[sf]);
    const double srcMagA = mag(src.faceAreas[sf]);
    const double tgtMagA = mag(tgt.faceAreas[tf]);
    bool anyCouples = false;
    std::vector<V3> ictSrcPoints, ictSrcPointNormals, ictTgtPoints;
    std::vector<Loc> locs;
    for (std::size_t si = 0; si < srcTriPoints_[sf].size(); ++si) {
        const I3& sT = srcTriPoints_[sf][si];
        const std::array<V3, 3> srcPs{src.localPoints[static_cast<std::size_t>(sT[0])],
                                      src.localPoints[static_cast<std::size_t>(sT[1])],
                                      src.localPoints[static_cast<std::size_t>(sT[2])]};
        const std::array<V3, 3> srcNs{srcN[static_cast<std::size_t>(sT[0])], srcN[static_cast<std::size_t>(sT[1])],
                                      srcN[static_cast<std::size_t>(sT[2])]};
        for (std::size_t ti = 0; ti < tgtTriPoints_[tf].size(); ++ti) {
            const I3& tT = tgtTriPoints_[tf][ti];
            const std::array<V3, 3> tgtPs{tgt.localPoints[static_cast<std::size_t>(tT[0])],
                                          tgt.localPoints[static_cast<std::size_t>(tT[1])],
                                          tgt.localPoints[static_cast<std::size_t>(tT[2])]};
            ictSrcPoints.clear();
            ictSrcPointNormals.clear();
            ictTgtPoints.clear();
            locs.clear();
            intersectTris(srcPs, srcNs, tgtPs, ictSrcPoints, ictSrcPointNormals, ictTgtPoints, locs);
            if (locs.empty()) continue;
            anyCouples = true;
            const Part ictSrcPart(ictSrcPoints);
            const Part ictTgtPart(ictTgtPoints);
            if (mag(ictSrcPart.area) < kSmall * srcMagA || mag(ictTgtPart.area) < kSmall * tgtMagA) continue;
            srcCouplesB = tgtCouplesB = true;
            srcCouple += ictSrcPart;
            srcCouple.nbr += ictTgtPart;
            tgtCouple -= ictTgtPart;
            tgtCouple.nbr -= ictSrcPart;
            for (std::size_t i0 = 0; i0 < locs.size(); ++i0) {
                const std::size_t i1 = (i0 + 1) % locs.size();
                const Loc l0 = locs[i0], l1 = locs[i1];
                const Part ictEdgePart(
                    std::vector<V3>{ictSrcPoints[i0], ictSrcPoints[i1], ictTgtPoints[i1], ictTgtPoints[i0]});
                if (l0.isSrcNotTgtPoint() || l1.isSrcNotTgtPoint() ||
                    (l0.isIntersection() && l1.isIntersection() && l0.srcEdgei() == l1.srcEdgei())) {
                    const label srcEi = l0.isSrcPoint()   ? l0.srcPointi()
                                        : l1.isSrcPoint() ? (l1.srcPointi() + 2) % 3
                                                          : l0.srcEdgei();
                    const label fe = srcTriFaceEdges_[sf][si][static_cast<std::size_t>(srcEi)];
                    if (fe < static_cast<label>(sF.size()))
                        srcFaceEdgePart[static_cast<std::size_t>(fe)] += ictEdgePart;
                    else
                        errorPart += ictEdgePart;
                } else if (l0.isTgtNotSrcPoint() || l1.isTgtNotSrcPoint() ||
                           (l0.isIntersection() && l1.isIntersection() && l0.tgtEdgei() == l1.tgtEdgei())) {
                    const label tgtEi = l0.isTgtPoint()   ? (l0.tgtPointi() + 2) % 3
                                        : l1.isTgtPoint() ? l1.tgtPointi()
                                                          : l0.tgtEdgei();
                    const label fe = tgtTriFaceEdges_[tf][ti][static_cast<std::size_t>(tgtEi)];
                    if (fe < static_cast<label>(tF.size()))
                        tgtFaceEdgePart[static_cast<std::size_t>(fe)] += -ictEdgePart;
                    else
                        errorPart += ictEdgePart;
                } else {
                    throw std::runtime_error(
                        "non-conformal intersection: an edge of the intersection was not "
                        "recognised");
                }
            }
        }
    }
    if (srcCouplesB) {
        srcLocalTgtFaces[sf].push_back(tgtFacei);
        srcCouples[sf].push_back(srcCouple);
    }
    if (anyCouples) {
        for (std::size_t i = 0; i < sF.size(); ++i) srcFaceEdgeParts_[sf][i] += srcFaceEdgePart[i];
        srcErrorParts[sf] += -sumParts(tgtFaceEdgePart);
        srcErrorParts[sf] += errorPart;
    }
    if (tgtCouplesB) {
        tgtLocalSrcFaces[tf].push_back(srcFacei);
        tgtCouples[tf].push_back(tgtCouple);
    }
    return anyCouples;
}

bool Intersection::findOrIntersectFaces(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt, label srcFacei,
                                        label tgtFacei) {
    for (label f : srcLocalTgtFaces[static_cast<std::size_t>(srcFacei)])
        if (f == tgtFacei) return true;
    for (label f : tgtLocalSrcFaces[static_cast<std::size_t>(tgtFacei)])
        if (f == srcFacei) return true;
    return intersectFaces(src, srcN, tgt, srcFacei, tgtFacei);
}

label Intersection::intersectPatchQueue(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt, bool isSrc,
                                        const std::vector<std::array<label, 2>>& queue,
                                        std::vector<label>& faceComplete, std::vector<std::array<label, 2>>& otherQueue,
                                        const std::vector<label>& otherFaceComplete, std::vector<char>& otherFaceQueued,
                                        std::vector<char>& otherFaceVisited) {
    const Patch& other = isSrc ? tgt : src;
    std::vector<label> otherQueuedFaces;
    label nFaceComplete = 0;
    for (const auto& q : queue) {
        const label facei = q[0];
        const label otherFacei = q[1];
        std::vector<label> current{otherFacei};
        std::vector<label> visited{otherFacei};
        otherFaceVisited[static_cast<std::size_t>(otherFacei)] = 1;
        bool perimeter = false;
        while (!current.empty()) {
            std::vector<label> next;
            for (label of : current) {
                if (findOrIntersectFaces(src, srcN, tgt, isSrc ? facei : of, isSrc ? of : facei)) {
                    for (label p : other.localFaces[static_cast<std::size_t>(of)])
                        for (label ok : other.pointFaces[static_cast<std::size_t>(p)])
                            if (!otherFaceVisited[static_cast<std::size_t>(ok)]) {
                                otherFaceVisited[static_cast<std::size_t>(ok)] = 1;
                                visited.push_back(ok);
                                next.push_back(ok);
                            }
                    for (label e : other.faceEdges[static_cast<std::size_t>(of)])
                        if (other.edgeFaces[static_cast<std::size_t>(e)].size() != 2) perimeter = true;
                    if (otherFaceComplete[static_cast<std::size_t>(of)] == 0 &&
                        !otherFaceQueued[static_cast<std::size_t>(of)]) {
                        otherFaceQueued[static_cast<std::size_t>(of)] = 1;
                        otherQueuedFaces.push_back(of);
                        otherQueue.push_back({of, facei});
                    }
                }
            }
            current.swap(next);
        }
        for (label v : visited) otherFaceVisited[static_cast<std::size_t>(v)] = 0;
        label& fc = faceComplete[static_cast<std::size_t>(facei)];
        nFaceComplete -= fc == 2;
        fc = std::max(fc, perimeter ? label(1) : label(2));
        nFaceComplete += fc == 2;
    }
    for (label f : otherQueuedFaces) otherFaceQueued[static_cast<std::size_t>(f)] = 0;
    return nFaceComplete;
}

void Intersection::intersectPatches(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt) {
    if (src.size() == 0 || tgt.size() == 0) return;
    // Tree over the target faces: treeBoundBox(localPoints).extend(1e-4),
    // (8, 10, 3), treeDataPrimitivePatch overlaps without cached boxes.
    std::vector<Vec3> tp;
    for (const V3& p : tgt.localPoints) tp.push_back(toVec(p));
    const octree::Box treeBox = octree::searchDomain13(tp);
    std::vector<V3> tgtCentres(tgt.size());
    for (std::size_t f = 0; f < tgt.size(); ++f) tgtCentres[f] = tgt.faceCentres[f];
    auto overlaps = [&](label shape, const octree::Box& box) {
        const std::vector<label>& f = tgt.localFaces[static_cast<std::size_t>(shape)];
        BB fb;
        for (label q : f) fb.add(tgt.localPoints[static_cast<std::size_t>(q)]);
        BB cb;
        cb.mn = V3{box.min.x, box.min.y, box.min.z};
        cb.mx = V3{box.max.x, box.max.y, box.max.z};
        if (!cb.overlaps(fb)) return false;
        for (label q : f) {
            const V3& p = tgt.localPoints[static_cast<std::size_t>(q)];
            if (p.x >= cb.mn.x && p.y >= cb.mn.y && p.z >= cb.mn.z && p.x <= cb.mx.x && p.y <= cb.mx.y &&
                p.z <= cb.mx.z)
                return true;
        }
        const Vec3 fc = toVec(tgtCentres[static_cast<std::size_t>(shape)]);
        if (f.size() == 3)
            return trigeom::triOverlapsBox13(toVec(tgt.localPoints[static_cast<std::size_t>(f[0])]),
                                             toVec(tgt.localPoints[static_cast<std::size_t>(f[1])]),
                                             toVec(tgt.localPoints[static_cast<std::size_t>(f[2])]), box);
        for (std::size_t i = 0; i < f.size(); ++i)
            if (trigeom::triOverlapsBox13(toVec(tgt.localPoints[static_cast<std::size_t>(f[i])]),
                                          toVec(tgt.localPoints[static_cast<std::size_t>(f[(i + 1) % f.size()])]), fc,
                                          box))
                return true;
        return false;
    };
    octree::Tree tree;
    tree.build(treeBox, static_cast<label>(tgt.size()), overlaps, 8, 10, 3);

    label nSrcFaceComplete = 0, nTgtFaceComplete = 0;
    std::vector<label> srcFaceComplete(src.size(), 0), tgtFaceComplete(tgt.size(), 0);
    std::vector<char> srcFaceQueued(src.size(), 0), tgtFaceQueued(tgt.size(), 0);
    std::vector<char> srcFaceVisited(src.size(), 0), tgtFaceVisited(tgt.size(), 0);
    label srcFacei = 0;
    while (srcFacei < static_cast<label>(src.size()) && srcFacei != -1) {
        srcFaceComplete[static_cast<std::size_t>(srcFacei)] = 2;
        ++nSrcFaceComplete;
        std::vector<label> found;
        tree.findBox(toBox(srcFaceBox(src, srcN, srcFacei)), overlaps, found);
        const std::vector<label> seeds = hashSetOrder13(found, canonicalSize(static_cast<label>(tgt.size()) / 100));
        if (!seeds.empty()) {
            std::vector<std::array<label, 2>> srcQueue, tgtQueue;
            for (label t : seeds) {
                srcQueue.push_back({srcFacei, t});
                tgtQueue.push_back({t, srcFacei});
            }
            while (true) {
                tgtQueue.clear();
                nSrcFaceComplete += intersectPatchQueue(src, srcN, tgt, true, srcQueue, srcFaceComplete, tgtQueue,
                                                        tgtFaceComplete, tgtFaceQueued, tgtFaceVisited);
                if (tgtQueue.empty()) break;
                srcQueue.clear();
                nTgtFaceComplete += intersectPatchQueue(src, srcN, tgt, false, tgtQueue, tgtFaceComplete, srcQueue,
                                                        srcFaceComplete, srcFaceQueued, srcFaceVisited);
                if (srcQueue.empty()) break;
            }
        }
        label next = -1;
        for (label i = srcFacei; i < static_cast<label>(src.size()); ++i)
            if (srcFaceComplete[static_cast<std::size_t>(i)] != 2) {
                next = i;
                break;
            }
        srcFacei = next;
    }
    (void)nTgtFaceComplete;
    (void)nSrcFaceComplete;
}

void Intersection::update(const Patch& src, const std::vector<V3>& srcN, const Patch& tgtIn, const std::string& srcName,
                          const std::string& tgtName, std::ostream& log, const std::string& indent,
                          const Transformer* tgtToSrc, const std::string& tName) {
    const std::clock_t t0 = std::clock();
    if (src.size() == 0 || tgtIn.size() == 0) return;
    // The target moved onto the source (its own geometry is kept for the
    // coverage).
    Patch moved;
    if (tgtToSrc) moved = transformedPatch(tgtIn, *tgtToSrc);
    const Patch& tgt = tgtToSrc ? moved : tgtIn;
    const std::string in2 = indent + "    ";
    log << indent << "patchToPatch: Calculating couplings between ...\n"
        << in2 << "source patch " << srcName << " with " << src.size() << " faces and ...\n"
        << in2 << "target patch " << tgtName << " with " << tgt.size() << " faces";
    if (!tName.empty()) log << " ...\n" << in2 << "with transformation " << tName;
    log << "\n";
    // initialise
    srcLocalTgtFaces.assign(src.size(), {});
    tgtLocalSrcFaces.assign(tgt.size(), {});
    srcCouples.assign(src.size(), {});
    tgtCouples.assign(tgt.size(), {});
    srcEdgeParts.assign(src.edges.size(), Part());
    for (std::size_t e = 0; e < src.edges.size(); ++e)
        srcEdgeParts[e] = Part(V3{}, 0.5 * (src.localPoints[static_cast<std::size_t>(src.edges[e][0])] +
                                            src.localPoints[static_cast<std::size_t>(src.edges[e][1])]));
    srcErrorParts.resize(src.size());
    for (std::size_t f = 0; f < src.size(); ++f) srcErrorParts[f] = Part(V3{}, src.faceCentres[f]);
    srcTriPoints_.assign(src.size(), {});
    srcTriFaceEdges_.assign(src.size(), {});
    tgtTriPoints_.assign(tgt.size(), {});
    tgtTriFaceEdges_.assign(tgt.size(), {});
    srcFaceEdgeParts_.assign(src.size(), {});
    for (std::size_t f = 0; f < src.size(); ++f) {
        srcFaceEdgeParts_[f].resize(src.localFaces[f].size());
        for (std::size_t i = 0; i < src.localFaces[f].size(); ++i)
            srcFaceEdgeParts_[f][i] = srcEdgeParts[static_cast<std::size_t>(src.faceEdges[f][i])];
    }
    // srcBox(patch) / tgtBox(patch) overlap gate
    BB sb, tb;
    for (std::size_t f = 0; f < src.size(); ++f) sb = combine(sb, srcFaceBox(src, srcN, static_cast<label>(f)));
    sb.inflate(rootSmall());
    for (std::size_t f = 0; f < tgt.size(); ++f) tb = combine(tb, tgtFaceBox(tgt, static_cast<label>(f)));
    tb.inflate(rootSmall());
    if (sb.overlaps(tb)) intersectPatches(src, srcN, tgt);

    // finalise
    label nCouples = 0;
    for (const auto& l : srcLocalTgtFaces) nCouples += static_cast<label>(l.size());
    for (const auto& l : tgtLocalSrcFaces) nCouples += static_cast<label>(l.size());
    std::vector<label> nParts(srcEdgeParts.size(), 0);
    for (std::size_t e = 0; e < srcEdgeParts.size(); ++e) {
        srcEdgeParts[e] = Part();
        for (label f : src.edgeFaces[e]) {
            const auto& fe = src.faceEdges[static_cast<std::size_t>(f)];
            const std::size_t k =
                static_cast<std::size_t>(std::find(fe.begin(), fe.end(), static_cast<label>(e)) - fe.begin());
            const auto& lf = src.localFaces[static_cast<std::size_t>(f)];
            if (edgeCompare(src.edges[e], lf[k], lf[(k + 1) % lf.size()]) > 0)
                srcEdgeParts[e] += srcFaceEdgeParts_[static_cast<std::size_t>(f)][k];
            else
                srcEdgeParts[e] -= srcFaceEdgeParts_[static_cast<std::size_t>(f)][k];
            ++nParts[e];
        }
    }
    for (std::size_t e = 0; e < srcEdgeParts.size(); ++e)
        srcEdgeParts[e].area = srcEdgeParts[e].area / static_cast<double>(nParts[e]);
    for (std::size_t e = 0; e < srcEdgeParts.size(); ++e)
        for (label f : src.edgeFaces[e]) {
            const auto& fe = src.faceEdges[static_cast<std::size_t>(f)];
            const std::size_t k =
                static_cast<std::size_t>(std::find(fe.begin(), fe.end(), static_cast<label>(e)) - fe.begin());
            const auto& lf = src.localFaces[static_cast<std::size_t>(f)];
            if (edgeCompare(src.edges[e], lf[k], lf[(k + 1) % lf.size()]) > 0)
                srcErrorParts[static_cast<std::size_t>(f)] -= srcEdgeParts[e];
            else
                srcErrorParts[static_cast<std::size_t>(f)] += srcEdgeParts[e];
            srcErrorParts[static_cast<std::size_t>(f)] += srcFaceEdgeParts_[static_cast<std::size_t>(f)][k];
        }
    auto coverage = [](const Patch& p, const std::vector<std::vector<Couple>>& couples, double& area,
                       double& coupleArea, std::vector<double>& cov) {
        area = 0;
        coupleArea = 0;
        cov.resize(p.size());
        for (std::size_t f = 0; f < p.size(); ++f) {
            const double magA = mag(p.faceAreas[f]);
            V3 a{};
            for (const Couple& c : couples[f]) a += c.area;
            const double magAC = mag(a);
            area += magA;
            coupleArea += magAC;
            cov[f] = magAC / magA;
        }
    };
    double srcArea, srcCoupleArea, tgtArea, tgtCoupleArea;
    coverage(src, srcCouples, srcArea, srcCoupleArea, srcCoverage);
    if (tgtToSrc)
        for (auto& cs : tgtCouples)
            for (Couple& c : cs) {
                c.area = tgtToSrc->invTransform(c.area);
                c.centre = tgtToSrc->invTransformPosition(c.centre);
                c.nbr.area = tgtToSrc->invTransform(c.nbr.area);
                c.nbr.centre = tgtToSrc->invTransformPosition(c.nbr.centre);
            }
    coverage(tgtIn, tgtCouples, tgtArea, tgtCoupleArea, tgtCoverage);
    srcTriPoints_.clear();
    srcTriFaceEdges_.clear();
    tgtTriPoints_.clear();
    tgtTriFaceEdges_.clear();
    srcFaceEdgeParts_.clear();
    if (nCouples != 0) {
        const std::size_t n = src.size();
        std::vector<double> openness(n), error(n), depth(n), angle(n);
        for (std::size_t f = 0; f < n; ++f) {
            const V3& a = src.faceAreas[f];
            const double magA = mag(a);
            const V3& c = src.faceCentres[f];
            Couple Cpl(Part(V3{}, c), Part(V3{}, c));
            for (const Couple& cpl : srcCouples[f]) {
                Cpl += cpl;
                Cpl.nbr += cpl.nbr;
            }
            V3 projectionA{};
            double projectionV = 0;
            for (const Couple& cpl : srcCouples[f]) {
                projectionA += cpl.nbr.area;
                projectionV +=
                    -dot(cpl.area / 3, cpl.centre - Cpl.centre) + dot(cpl.nbr.area / 3, cpl.nbr.centre - Cpl.centre);
            }
            const auto& lf = src.localFaces[f];
            for (std::size_t k = 0; k < lf.size(); ++k) {
                const std::size_t e = static_cast<std::size_t>(src.faceEdges[f][k]);
                const double sign = edgeCompare(src.edges[e], lf[k], lf[(k + 1) % lf.size()]);
                projectionA += sign * srcEdgeParts[e].area;
                projectionV += dot(sign * srcEdgeParts[e].area / 3, srcEdgeParts[e].centre - Cpl.centre);
            }
            projectionA += srcErrorParts[f].area;
            projectionV += dot(srcErrorParts[f].area / 3, srcErrorParts[f].centre - Cpl.centre);
            const V3 aHat = normalised(a);
            const V3 aOppHat = normalised(a - Cpl.area + Cpl.nbr.area);
            angle[f] = std::acos(std::min(std::max(dot(aHat, aOppHat), -1.0), 1.0)) * 180.0 / M_PI;
            openness[f] = mag(projectionA - Cpl.area) / magA;
            error[f] = mag(srcErrorParts[f].area) / magA;
            depth[f] = std::fabs(projectionV) / std::pow(std::sqrt(magA), 3);
        }
        auto gMin = [](const std::vector<double>& v) {
            double r = kVGreat;
            for (double x : v) r = std::min(r, x);
            return r;
        };
        auto gMax = [](const std::vector<double>& v) {
            double r = -kVGreat;
            for (double x : v) r = std::max(r, x);
            return r;
        };
        auto gAvg = [](const std::vector<double>& v) {
            double s = 0;
            for (double x : v) s += x;
            return v.empty() ? 0.0 : s / static_cast<double>(v.size());
        };
        log << in2 << "Source min/average/max coverage = " << fmtG(log.precision(), gMin(srcCoverage)) << '/'
            << fmtG(log.precision(), srcCoupleArea / srcArea) << '/' << fmtG(log.precision(), gMax(srcCoverage)) << "\n"
            << in2 << "Target min/average/max coverage = " << fmtG(log.precision(), gMin(tgtCoverage)) << '/'
            << fmtG(log.precision(), tgtCoupleArea / tgtArea) << '/' << fmtG(log.precision(), gMax(tgtCoverage)) << "\n"
            << in2 << "Source average openness/error/depth/angle = " << fmtG(log.precision(), gAvg(openness)) << '/'
            << fmtG(log.precision(), gAvg(error)) << '/' << fmtG(log.precision(), gAvg(depth)) << '/'
            << fmtG(log.precision(), gAvg(angle)) << "\n"
            << in2 << "Source max openness/error/depth/angle = " << fmtG(log.precision(), gMax(openness)) << '/'
            << fmtG(log.precision(), gMax(error)) << '/' << fmtG(log.precision(), gMax(depth)) << '/'
            << fmtG(log.precision(), gMax(angle)) << "\n";
        log << in2 << nCouples << " couplings calculated in "
            << fmtG(log.precision(), static_cast<double>(std::clock() - t0) / CLOCKS_PER_SEC) << "s\n";
    } else {
        log << in2 << "No couplings found\n";
    }
}

}  // namespace vela::utilities::nc13

#endif  // VELA_SINGLE_PRECISION
