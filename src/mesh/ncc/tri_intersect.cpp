// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Projected triangle intersection (OpenFOAM 13 triIntersect semantics): the
// source triangle's projected volume (its points moved along their normals)
// is cut against the target triangle. Points are classified by signed
// offsets from the projected source edges and from the target edges; a walk
// around the target edges then collects the polygon's locations, and each
// location is turned into a source point, normal and target point. The
// arithmetic follows OpenFOAM's evaluation order so that the polygons agree
// to the bit.

#include "tri_intersect.hpp"

#include <algorithm>
#include <cmath>

namespace vela::ncc {

namespace {

// The largest dot product of a source normal with the target triangle's
// normal that still counts as a forward projection: -cos(80 degrees).
const double kMaxDot = -std::cos(80.0 * (M_PI / 180));

using Mat3 = std::array<std::array<int, 3>, 3>;
using Off3 = std::array<std::array<double, 3>, 3>;
using Groups = std::array<int, 3>;

int count3(const std::array<int, 3>& v, int x) { return (v[0] == x) + (v[1] == x) + (v[2] == x); }
int find3(const std::array<int, 3>& v, int x) {
    for (int i = 0; i < 3; ++i)
        if (v[i] == x) return i;
    return -1;
}

// Clips groups of coordinates into [0, 1] (a lone member of a group) or
// into the unit simplex (two or more members), as OpenFOAM's clipped01.
D3 clipped01(const D3& x, const Groups& groups) {
    D3 y = x;
    const int gMax = groups[std::size_t(findMax3({double(groups[0]), double(groups[1]), double(groups[2])}))];
    for (int g = 0; g < gMax + 1; ++g) {
        int n = 1;
        for (int i = 0; i < 3; ++i)
            if (groups[i] == g) ++n;
        if (n == 1) continue;
        if (n == 2) {
            for (int i = 0; i < 3; ++i)
                if (groups[i] == g) y[i] = mn(mx(x[i], 0.0), 1.0);
        } else {
            double xn = 1;
            for (int i = 0; i < 3; ++i)
                if (groups[i] == g) xn -= x[i];
            double phi = 0;
            for (int i = 0; i < 3; ++i)
                if (groups[i] == g && x[i] < 0) phi = mx(phi, n * x[i] / (n * x[i] - 1));
            if (xn < 0) phi = mx(phi, n * xn / (n * xn - 1));
            for (int i = 0; i < 3; ++i)
                if (groups[i] == g) y[i] = mn(mx((1 - phi) * x[i] + phi / n, 0.0), 1.0);
        }
    }
    return y;
}

// Least-squares u, v of C + Ct t + Cu u + Cv v + Ctu t u + Ctv t v = 0 at a
// given t, then clipped.
D3 solveProjectionGivenT(const D3& C, const D3& Ct, const D3& Cu, const D3& Cv, const D3& Ctu, const D3& Ctv,
                         const Groups& groups, double t) {
    const D3 CCtt = C + Ct * t;
    const D3 CuCtut = Cu + Ctu * t;
    const D3 CvCtvt = Cv + Ctv * t;
    const double axx = dot(CuCtut, CuCtut), axy = dot(CuCtut, CvCtvt);
    const double ayx = dot(CvCtvt, CuCtut), ayy = dot(CvCtvt, CvCtvt);
    const double bx = -dot(CuCtut, CCtt), by = -dot(CvCtvt, CCtt);
    const double detA = axx * ayy - axy * ayx;
    // cof(A) & B
    const double du = ayy * bx + (-axy) * by;
    const double dv = (-ayx) * bx + axx * by;
    return clipped01({t, protectedDivide(du, detA), protectedDivide(dv, detA)}, groups);
}

// Roots of polynomials as OpenFOAM 13's linearEqn, quadraticEqn and
// cubicEqn (the same formulas, so that the roots agree to the bit).
struct Root {
    double v = 0;
    bool real = false;
};
Root linearRoot(double a, double b) {
    if (a == 0) return {0, false};
    if (std::fabs(b / kVGreat) >= std::fabs(a)) return {0, false};  // +-inf
    return {-b / a, true};
}
void quadraticRoots(double a, double b, double c, Root r[2]) {
    if (a == 0) {
        r[0] = linearRoot(b, c);
        r[1] = {0, false};
        return;
    }
    const double disc = b * b / 4 - a * c;
    if (disc == 0) {
        r[0] = r[1] = linearRoot(a, b / 2);
    } else if (disc > 0) {
        const double x = -b / 2 - sgn(b) * std::sqrt(disc);
        r[0] = linearRoot(-a, x);
        r[1] = linearRoot(-x, c);
    } else {
        r[0] = r[1] = {0, false};
    }
}
void cubicRoots(double a, double b, double c, double d, Root r[3]) {
    if (a == 0) {
        quadraticRoots(b, c, d, r);
        r[2] = {0, false};
        return;
    }
    if (d == 0) {
        r[0] = {0, true};
        quadraticRoots(a, b, c, r + 1);
        return;
    }
    const double p = c * a - b * b / 3;
    const double q = b * b * b * 2.0 / 27 - b * c * a / 3 + d * a * a;
    const double disc = p * p * p / 27 + q * q / 4;
    const double sqrt3 = std::sqrt(3.0);
    double x;
    if (disc == 0 && p == 0) {
        r[0] = r[1] = r[2] = linearRoot(a, b / 3);
        return;
    } else if (disc == 0) {
        if (q * b > 0) {
            x = -2 * std::cbrt(q / 2) - b / 3;
        } else {
            x = std::cbrt(q / 2) - b / 3;
            r[0] = r[1] = linearRoot(-a, x);
            r[2] = linearRoot(x * x, a * d);
            return;
        }
    } else if (disc < 0) {
        const double wCbRe = -q / 2, wCbIm = std::sqrt(-disc);
        const double wAbs = std::cbrt(std::hypot(wCbRe, wCbIm));
        const double wArg = std::atan2(wCbIm, wCbRe) / 3;
        const double wRe = wAbs * std::cos(wArg), wIm = wAbs * std::sin(wArg);
        x = b > 0 ? -wRe - std::fabs(wIm) * sqrt3 - b / 3 : 2 * wRe - b / 3;
    } else {
        const double wCb = -q / 2 - sgn(q) * std::sqrt(disc);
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

// Solves C + Ct t + Cu u + Cv v + Ctu t u + Ctv t v = 0: the cubic in t,
// then u and v, keeping the least clipped root whose residual is within its
// round-off estimate. Returns false when none is.
bool solveProjection(const D3& C, const D3& Ct, const D3& Cu, const D3& Cv, const D3& Ctu, const D3& Ctv,
                     const Groups& groups, D3& out) {
    Root t[3];
    cubicRoots(dot(cross(Ct, Ctu), Ctv), dot(cross(C, Ctu), Ctv) + dot(cross(Ct, Cu), Ctv) + dot(cross(Ct, Ctu), Cv),
               dot(cross(C, Cu), Ctv) + dot(cross(C, Ctu), Cv) + dot(cross(Ct, Cu), Cv), dot(cross(C, Cu), Cv), t);
    int n = 0;
    D3 tuvs[3];
    for (const Root& r : t) {
        if (!r.real) continue;
        if (std::fabs(r.v) > kGreat) continue;
        const D3 tuv = solveProjectionGivenT(C, Ct, Cu, Cv, Ctu, Ctv, {-1, -1, -1}, r.v);
        if (cmptMax(cmptMag(tuv)) > kRootVGreat) continue;
        tuvs[n++] = tuv;
    }
    double clip[3] = {NAN, NAN, NAN};
    for (int i = 0; i < n; ++i) {
        const D3 old = tuvs[i];
        tuvs[i] = clipped01(tuvs[i], groups);
        clip[i] = cmptSum(cmptMag(tuvs[i] - old));
    }
    for (int i = 0; i < n - 1; ++i)
        for (int j = 0; j < n - 1; ++j)
            if (clip[j] > clip[j + 1]) {
                std::swap(tuvs[j], tuvs[j + 1]);
                std::swap(clip[j], clip[j + 1]);
            }
    for (int i = 0; i < n; ++i) {
        const double tt = tuvs[i].x, u = tuvs[i].y, v = tuvs[i].z;
        const double f = magSqr(C + Ct * tt + Cu * u + Cv * v + Ctu * tt * u + Ctv * tt * v);
        const double err = magSqr(1 * cmptMag(C) + 2 * cmptMag(Ct) * std::fabs(tt) + 2 * cmptMag(Cu) * std::fabs(u) +
                                  2 * cmptMag(Cv) * std::fabs(v) + 3 * cmptMag(Ctu) * std::fabs(tt) * std::fabs(u) +
                                  3 * cmptMag(Ctv) * std::fabs(tt) * std::fabs(v)) *
                           kSmall;
        if (f < err) {
            out = tuvs[i];
            return true;
        }
    }
    return false;
}

double edgeOffsetDir(const D3& p0, const D3& p1, const D3& n0, const D3& n1, const D3& tgtP, bool dir) {
    return dir ? srcEdgeTgtPointOffset(p0, p1, n0, n1, tgtP) : -srcEdgeTgtPointOffset(p1, p0, n1, n0, tgtP);
}
double pointOffsetDir(const D3& srcP, const D3& srcN, const D3& t0, const D3& t1, bool dir) {
    return dir ? srcPointTgtEdgeOffset(srcP, srcN, t0, t1) : -srcPointTgtEdgeOffset(srcP, srcN, t1, t0);
}

using Owns = std::array<bool, 3>;

// Offsets of the source points from the target edges (indicative only).
Off3 srcTgtEdgeOffsets(const Tri& srcPs, const Tri& srcNs, const Tri& tgtPs, const Owns& tgtOwns) {
    Off3 r{};
    const D3 tgtN = triNormal(tgtPs[0], tgtPs[1], tgtPs[2]);
    bool fwd[3];
    for (int i = 0; i < 3; ++i) fwd[i] = dot(srcNs[i], tgtN) < kMaxDot;
    for (int i = 0; i < 3; ++i)
        if (fwd[i])
            for (int e = 0; e < 3; ++e)
                r[i][e] = pointOffsetDir(srcPs[i], srcNs[i], tgtPs[e], tgtPs[(e + 1) % 3], tgtOwns[e]);
    for (int i = 0; i < 3; ++i)
        if (!fwd[i]) r[i] = {-kVGreat, -kVGreat, -kVGreat};
    for (int e = 0; e < 3; ++e) {
        const int i0 = e, i1 = (e + 1) % 3;
        if (fwd[i0] == fwd[i1]) continue;
        // Where the normal turns from forward to backward along the edge.
        const double t = protectedDivide(kMaxDot - dot(srcNs[i0], tgtN), dot(srcNs[i1] - srcNs[i0], tgtN));
        const D3 p = (1 - t) * srcPs[i0] + t * srcPs[i1];
        const D3 nn = (1 - t) * srcNs[i0] + t * srcNs[i1];
        for (int te = 0; te < 3; ++te)
            r[fwd[i0] ? i1 : i0][te] = pointOffsetDir(p, nn, tgtPs[te], tgtPs[(te + 1) % 3], tgtOwns[te]);
    }
    return r;
}

// Offsets of the target points from the projected source edges
// (definitive).
Off3 tgtSrcEdgeOffsets(const Tri& srcPs, const Tri& srcNs, const Owns& srcOwns, const Tri& tgtPs) {
    Off3 r{};
    for (int t = 0; t < 3; ++t)
        for (int e = 0; e < 3; ++e)
            r[t][e] = edgeOffsetDir(srcPs[e], srcPs[(e + 1) % 3], srcNs[e], srcNs[(e + 1) % 3], tgtPs[t], srcOwns[e]);
    return r;
}

Mat3 inEdges(const Off3& o) {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int e = 0; e < 3; ++e) r[i][e] = o[i][e] > 0 ? 1 : -1;
    return r;
}

std::array<int, 3> inTri(const Mat3& inEdge) {
    std::array<int, 3> r{};
    for (int i = 0; i < 3; ++i) r[i] = count3(inEdge[i], 1) == 3 ? 1 : -1;
    return r;
}

// Points shared by both triangles override the classification.
void sharedPoints(const std::array<int, 3>& otherPis, Mat3& inEdge, std::array<int, 3>& inT) {
    for (int i = 0; i < 3; ++i) {
        const int o = otherPis[i];
        if (o == -1) continue;
        inT[i] = 0;
        inEdge[i][(o + 2) % 3] = 0;
        inEdge[i][o] = 0;
    }
}

D3 srcTriInterpolate(const Bary& y, const Tri& psis) {
    const int iMin = findMin3(y);
    if (y[std::size_t(iMin)] >= 0) return y[0] * psis[0] + y[1] * psis[1] + y[2] * psis[2];
    Bary z = y;
    z[std::size_t(iMin)] = kVGreat;
    const int iMid = findMin3(z);
    if (y[std::size_t(iMid)] >= 0) {
        const int i0 = (iMin + 1) % 3, i1 = (i0 + 1) % 3;
        return (y[i0] * psis[i0] + y[i1] * psis[i1]) / (y[i0] + y[i1]);
    }
    return psis[std::size_t(findMax3(y))];
}

D3 tgtTriInterpolate(const Bary& y, const Tri& psis) { return y[0] * psis[0] + y[1] * psis[1] + y[2] * psis[2]; }

// The walk around the target edges collecting the polygon's locations.
// False (and no locations) when the projection has collapsed.
bool generateLocations(const std::array<int, 3>& tgtSrcPis, const Mat3& srcInTgtEdge, const Mat3& tgtInSrcEdge,
                       const std::array<int, 3>& tgtInSrcTri, std::vector<TriLocation>& locs) {
    // No intersection: the target is outside one projected source edge, or
    // the triangles are oppositely oriented.
    for (int se = 0; se < 3; ++se) {
        bool outside = true;
        for (int tp = 0; tp < 3; ++tp)
            if (tgtInSrcEdge[tp][se] == 1) {
                outside = false;
                break;
            }
        if (outside) return true;
    }
    {
        int all = 0;
        for (int sp = 0; sp < 3; ++sp) all += srcInTgtEdge[sp] == std::array<int, 3>{-1, -1, -1};
        if (all == 3) return true;
    }

    // Appends l1 (and l2), first inserting the source points passed between
    // the last location and l1.
    auto add = [&locs](TriLocation l1, TriLocation l2 = TriLocation(), bool append = true) {
        if (!locs.empty()) {
            const TriLocation l0 = locs.back();
            if (l0.isIntersection() || l0.isSrcAndTgtPoint()) {
                const int srcEi0 = l0.isIntersection() ? l0.srcEdgei() : (l0.srcPointi() + 2) % 3;
                const int tgtEi0 = l0.isIntersection() ? l0.tgtEdgei() : l0.tgtPointi();
                const int srcEi1 = l1.isIntersection() ? l1.srcEdgei() : l1.srcPointi();
                const int tgtEi1 = l1.isIntersection() ? l1.tgtEdgei() : (l1.tgtPointi() + 2) % 3;
                if ((l0.isIntersection() && l1.isIntersection()) || tgtEi0 != tgtEi1)
                    for (int e = srcEi0; e != srcEi1; e = (e + 2) % 3) locs.push_back(TriLocation::srcPoint(e));
            }
        }
        if (append) {
            locs.push_back(l1);
            if (!l2.isNull()) locs.push_back(l2);
        }
    };
    auto inTriToOut = [&](int tgtEi, int outEi1, int outPi1, bool rev) {
        const int srcEi = outEi1 != -1                       ? outEi1
                          : srcInTgtEdge[outPi1][tgtEi] == 1 ? (outPi1 + 2 * rev) % 3
                                                             : (outPi1 + 2 * !rev) % 3;
        add(TriLocation::crossing(srcEi, tgtEi));
    };
    auto isPointToOutEdge = [&](int tgtEi, int isPi0, int outEi1, bool rev) {
        const int next = (isPi0 + 2 * rev) % 3;
        const int opp = (isPi0 + 1) % 3;
        if (srcInTgtEdge[(isPi0 + 1) % 3][tgtEi] == -1 && srcInTgtEdge[(isPi0 + 2) % 3][tgtEi] == -1) return false;
        if (outEi1 == next) return false;
        if (outEi1 == opp) add(TriLocation::crossing(opp, tgtEi));
        return true;
    };
    auto isPointToOutCorner = [](int, int isPi0, int outPi1, bool rev) { return outPi1 != (isPi0 + 1 + rev) % 3; };
    auto outEdgeToOutEdge = [&](int tgtEi, int outEi0, int outEi1) {
        const int sp = (5 - outEi0 - outEi1) % 3;
        if (outEi0 != (outEi1 + 1) % 3 && srcInTgtEdge[sp][tgtEi] != 1) return false;
        if ((outEi0 == (outEi1 + 1) % 3) != (srcInTgtEdge[sp][tgtEi] == 1))
            add(TriLocation::crossing(outEi0, tgtEi), TriLocation::crossing(outEi1, tgtEi));
        return true;
    };
    auto outEdgeToOutCorner = [&](int tgtEi, int outEi0, int outPi1, bool rev) {
        if (outEi0 == outPi1) return !rev;
        if ((outEi0 + 1) % 3 == outPi1) return rev;
        if (srcInTgtEdge[(outPi1 + 1 + !rev) % 3][tgtEi] == -1) return false;
        if (srcInTgtEdge[(outPi1 + 1 + rev) % 3][tgtEi] == 1) return true;
        TriLocation l1 = TriLocation::crossing(outEi0, tgtEi);
        const int srcEi = srcInTgtEdge[outPi1][tgtEi] == 1 ? (outPi1 + 2 * rev) % 3 : (outPi1 + 2 * !rev) % 3;
        TriLocation l2 = TriLocation::crossing(srcEi, tgtEi);
        if (rev) std::swap(l1, l2);
        add(l1, l2);
        return true;
    };
    auto outCornerToOutCorner = [](int, int outPi0, int outPi1) { return outPi0 != (outPi1 + 2) % 3; };
    auto fail = [&locs]() {
        locs.clear();
        return false;
    };

    for (int tgtEi = 0; tgtEi < 3; ++tgtEi) {
        const int p0 = tgtEi, p1 = (tgtEi + 1) % 3;
        const bool in0 = tgtInSrcTri[p0] == 1, in1 = tgtInSrcTri[p1] == 1;
        const int is0 = tgtInSrcTri[p0] == 0 ? tgtSrcPis[p0] : -1;
        const int is1 = tgtInSrcTri[p1] == 0 ? tgtSrcPis[p1] : -1;
        const int oe0 = count3(tgtInSrcEdge[p0], -1) == 1 ? find3(tgtInSrcEdge[p0], -1) : -1;
        const int oe1 = count3(tgtInSrcEdge[p1], -1) == 1 ? find3(tgtInSrcEdge[p1], -1) : -1;
        const int op0 = count3(tgtInSrcEdge[p0], -1) == 2 ? (find3(tgtInSrcEdge[p0], 1) + 2) % 3 : -1;
        const int op1 = count3(tgtInSrcEdge[p1], -1) == 2 ? (find3(tgtInSrcEdge[p1], 1) + 2) % 3 : -1;

        if (in0) locs.push_back(TriLocation::tgtPoint(p0));
        if (is0 != -1) add(TriLocation::srcTgtPoint(is0, p0));

        if ((in0 && in1) || (oe0 != -1 && oe0 == oe1) || (op0 != -1 && op0 == op1)) {
            // same source quadrant: nothing crosses
        } else if ((in0 && is1 != -1) || (is0 != -1 && in1)) {
            // inside to a shared point
        } else if (in0 && (oe1 != -1 || op1 != -1)) {
            inTriToOut(tgtEi, oe1, op1, false);
        } else if ((oe0 != -1 || op0 != -1) && in1) {
            inTriToOut(tgtEi, oe0, op0, true);
        } else if (is0 != -1 && is1 != -1) {
            if (is0 != (is1 + 1) % 3) return fail();
        } else if (is0 != -1 && oe1 != -1) {
            if (!isPointToOutEdge(tgtEi, is0, oe1, false)) return fail();
        } else if (oe0 != -1 && is1 != -1) {
            if (!isPointToOutEdge(tgtEi, is1, oe0, true)) return fail();
        } else if (is0 != -1 && op1 != -1) {
            if (!isPointToOutCorner(tgtEi, is0, op1, false)) return fail();
        } else if (op0 != -1 && is1 != -1) {
            if (!isPointToOutCorner(tgtEi, is1, op0, true)) return fail();
        } else if (oe0 != -1 && oe1 != -1) {
            if (!outEdgeToOutEdge(tgtEi, oe0, oe1)) return fail();
        } else if (oe0 != -1 && op1 != -1) {
            if (!outEdgeToOutCorner(tgtEi, oe0, op1, false)) return fail();
        } else if (op0 != -1 && oe1 != -1) {
            if (!outEdgeToOutCorner(tgtEi, oe1, op0, true)) return fail();
        } else if (op0 != -1 && op1 != -1) {
            if (!outCornerToOutCorner(tgtEi, op0, op1)) return fail();
        } else {
            return fail();  // a target point outside every source edge: collapsed
        }
    }

    // Source points not passed by the walk.
    if (!locs.empty()) {
        const TriLocation l = locs.front();
        if (l.isIntersection() || l.isSrcAndTgtPoint()) add(l, TriLocation(), false);
    } else {
        for (int sp = 2; sp >= 0; --sp) locs.push_back(TriLocation::srcPoint(sp));
    }
    // The walk went round the target; order as the source.
    std::reverse(locs.begin(), locs.end());
    return true;
}

void generateGeometry(const Tri& srcPs, const Tri& srcNs, const Tri& tgtPs, std::vector<D3>& srcPoints,
                      std::vector<D3>& srcNormals, std::vector<D3>& tgtPoints, const std::vector<TriLocation>& locs) {
    const std::size_t n = locs.size();
    srcPoints.resize(n);
    srcNormals.resize(n);
    tgtPoints.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        const TriLocation& l = locs[i];
        if (l.isSrcAndTgtPoint()) {
            srcPoints[i] = srcPs[std::size_t(l.srcPointi())];
            srcNormals[i] = srcNs[std::size_t(l.srcPointi())];
            tgtPoints[i] = tgtPs[std::size_t(l.tgtPointi())];
        } else if (l.isSrcPoint()) {
            const D3& p = srcPs[std::size_t(l.srcPointi())];
            const D3& nn = srcNs[std::size_t(l.srcPointi())];
            Bary y = srcPointTgtTriIntersection(p, nn, tgtPs);
            if (mn(mn(y[0], y[1]), y[2]) < 0) {
                // Into the target triangle.
                const int iMin = findMin3(y), iMax = findMax3(y), iMid = 3 - iMin - iMax;
                if (y[std::size_t(iMid)] < 0) {
                    y[std::size_t(iMin)] = 0;
                    y[std::size_t(iMax)] = 1;
                    y[std::size_t(iMid)] = 0;
                } else {
                    const double t = y[std::size_t(iMax)] + y[std::size_t(iMid)];
                    y[std::size_t(iMin)] = 0;
                    y[std::size_t(iMax)] /= t;
                    y[std::size_t(iMid)] /= t;
                }
            }
            srcPoints[i] = p;
            srcNormals[i] = nn;
            tgtPoints[i] = tgtTriInterpolate(y, tgtPs);
        } else if (l.isTgtPoint()) {
            const D3& t = tgtPs[std::size_t(l.tgtPointi())];
            const Bary y = srcTriTgtPointIntersection(srcPs, srcNs, t);
            srcPoints[i] = srcTriInterpolate(y, srcPs);
            srcNormals[i] = srcTriInterpolate(y, srcNs);
            tgtPoints[i] = t;
        } else {
            const int s0 = l.srcEdgei(), s1 = (s0 + 1) % 3;
            const int t0 = l.tgtEdgei(), t1 = (t0 + 1) % 3;
            const auto ts =
                srcEdgeTgtEdgeIntersection(srcPs[s0], srcPs[s1], srcNs[s0], srcNs[s1], tgtPs[t0], tgtPs[t1]);
            srcPoints[i] = (1 - ts[0]) * srcPs[s0] + ts[0] * srcPs[s1];
            srcNormals[i] = (1 - ts[0]) * srcNs[s0] + ts[0] * srcNs[s1];
            tgtPoints[i] = (1 - ts[1]) * tgtPs[t0] + ts[1] * tgtPs[t1];
        }
    }
}

int bisectionSteps() { return int(std::ceil(std::log2(1 / kSmall))); }

}  // namespace

double srcEdgeTgtPointOffset(const D3& srcP0, const D3& srcP1, const D3& srcN0, const D3& srcN1, const D3& tgtP) {
    const T3 A{srcP1 - srcP0, srcN0, srcN1};
    const double detA = det(A);
    const T3 T{cross(A.y, A.z), cross(A.z, A.x), cross(A.x, A.y)};
    const D3 detAY = dot(T, tgtP - srcP0);
    const double Yx = protectedDivideAndClip01(detAY.x, detA);
    const double offset = Yx * detAY.y - (1 - Yx) * detAY.z;
    return offset == 0 ? -kVSmall : offset;
}

double srcPointTgtEdgeOffset(const D3& srcP, const D3& srcN, const D3& tgtP0, const D3& tgtP1) {
    const T3 A{srcN, tgtP1 - tgtP0, cross(srcN, tgtP1 - tgtP0)};
    const double detA = det(A);
    const T3 T{cross(A.y, A.z), cross(A.z, A.x), cross(A.x, A.y)};
    const D3 detAY = dot(T, tgtP0 - srcP);
    const double offset = protectedDivide(detAY.z, detA);
    return offset == 0 ? -kVSmall : offset;
}

std::array<double, 2> srcEdgeTgtEdgeIntersection(const D3& srcP0, const D3& srcP1, const D3& srcN0, const D3& srcN1,
                                                 const D3& tgtP0, const D3& tgtP1) {
    D3 sol;
    if (solveProjection(srcP0 - tgtP0, srcP1 - srcP0, tgtP0 - tgtP1, srcN0, D3{}, srcN1 - srcN0, {0, 1, -1}, sol))
        return {sol.x, sol.y};
    // Bisection of the target edge, then the source coordinate from it.
    double t0 = 0, t1 = 1;
    const double o0 = srcEdgeTgtPointOffset(srcP0, srcP1, srcN0, srcN1, tgtP0);
    const double o1 = srcEdgeTgtPointOffset(srcP0, srcP1, srcN0, srcN1, tgtP1);
    const double s = o0 > o1 ? 1 : -1;
    for (int i = 0; i < bisectionSteps(); ++i) {
        const double t = (t0 + t1) / 2;
        const D3 p = (1 - t) * tgtP0 + t * tgtP1;
        const double o = s * srcEdgeTgtPointOffset(srcP0, srcP1, srcN0, srcN1, p);
        if (o > 0)
            t0 = t;
        else
            t1 = t;
    }
    const double tgtT = (t0 + t1) / 2;
    const D3 srcDP = srcP1 - srcP0;
    const D3 tgtP = (1 - tgtT) * tgtP0 + tgtT * tgtP1;
    const T3 A{srcDP, srcN0, srcN1};
    const double detA = det(A);
    const D3 Tx = cross(A.y, A.z);
    const double magDetAYx = sgn(detA) * dot(Tx, tgtP - srcP0);
    const double srcTStar = protectedDivideAndClip01(magDetAYx, std::fabs(detA));
    const D3 srcN = (1 - srcTStar) * srcN0 + srcTStar * srcN1;
    const D3 perp = srcDP - dot(srcDP, srcN) * srcN;
    return {protectedDivideAndClip01(dot(tgtP - srcP0, perp), dot(srcDP, perp)), tgtT};
}

Bary srcTriTgtPointIntersection(const Tri& srcPs, const Tri& srcNs, const D3& tgtP) {
    // Source point/normal at triangle coordinates (t, u).
    auto at = [](const Tri& v, double t, double u) { return (1 - t - u) * v[0] + t * v[1] + u * v[2]; };
    auto offset = [&](double ta, double ua, double tb, double ub) {
        return srcEdgeTgtPointOffset(at(srcPs, ta, ua), at(srcPs, tb, ub), at(srcNs, ta, ua), at(srcNs, tb, ub), tgtP);
    };
    const std::array<double, 3> off = {offset(0, 0, 1, 0), offset(1, 0, 0, 1), offset(0, 1, 0, 0)};

    if (off[std::size_t(findMin3(off))] >= 0 || off[std::size_t(findMax3(off))] <= 0) {
        double t, u;
        D3 sol;
        if (solveProjection(srcPs[0] - tgtP, srcNs[0], srcPs[1] - srcPs[0], srcPs[2] - srcPs[0], srcNs[1] - srcNs[0],
                            srcNs[2] - srcNs[0], {-1, 0, 0}, sol)) {
            t = sol.y;
            u = sol.z;
        } else {
            const double sg = off[std::size_t(findMin3(off))] > 0 ? 1 : -1;
            double A[2] = {0, 0}, B[2] = {1, 0}, C[2] = {0, 1};
            for (int i = 0; i < bisectionSteps(); ++i) {
                const double AB[2] = {(A[0] + B[0]) / 2, (A[1] + B[1]) / 2};
                const double BC[2] = {(B[0] + C[0]) / 2, (B[1] + C[1]) / 2};
                const double CA[2] = {(C[0] + A[0]) / 2, (C[1] + A[1]) / 2};
                const std::array<double, 3> o = {sg * offset(CA[0], CA[1], AB[0], AB[1]),
                                                 sg * offset(AB[0], AB[1], BC[0], BC[1]),
                                                 sg * offset(BC[0], BC[1], CA[0], CA[1])};
                const int m = findMin3(o);
                auto set = [](double* d, const double* s2) {
                    d[0] = s2[0];
                    d[1] = s2[1];
                };
                if (o[std::size_t(m)] > 0) {
                    set(A, AB);
                    set(B, BC);
                    set(C, CA);
                } else if (m == 0) {
                    set(C, CA);
                    set(B, AB);
                } else if (m == 1) {
                    set(A, AB);
                    set(C, BC);
                } else {
                    set(B, BC);
                    set(A, CA);
                }
            }
            t = (A[0] + B[0] + C[0]) / 3;
            u = (A[1] + B[1] + C[1]) / 3;
        }
        return {1 - t - u, t, u};
    }
    // Outside an edge.
    for (int e = 0; e < 3; ++e) {
        const int e0 = (e + 2) % 3, e1 = (e + 1) % 3;
        if (!(off[e] <= 0 && off[e0] >= 0 && off[e1] >= 0)) continue;
        const int p0 = e, p1 = (e + 1) % 3, pOpp = (e + 2) % 3;
        double t, u;
        D3 sol;
        if (solveProjection(srcPs[p0] - tgtP, srcPs[p1] - srcPs[p0], srcPs[p0] - srcPs[pOpp], srcNs[p0],
                            srcPs[p1] - srcPs[p0], srcNs[p1] - srcNs[p0], {0, -1, -1}, sol)) {
            t = sol.x;
            u = sol.y;
        } else {
            const double opp[2] = {double(pOpp == 1), double(pOpp == 2)};
            const double c0[2] = {double(p0 == 1), double(p0 == 2)};
            const double c1[2] = {double(p1 == 1), double(p1 == 2)};
            double t0 = 0, t1 = 1;
            for (int i = 0; i < bisectionSteps(); ++i) {
                const double tt = (t0 + t1) / 2;
                const double m[2] = {c0[0] * (1 - tt) + c1[0] * tt, c0[1] * (1 - tt) + c1[1] * tt};
                if (offset(opp[0], opp[1], m[0], m[1]) > 0)
                    t0 = tt;
                else
                    t1 = tt;
            }
            t = (t0 + t1) / 2;
            u = solveProjectionGivenT(srcPs[p0] - tgtP, srcPs[p1] - srcPs[p0], srcPs[p0] - srcPs[pOpp], srcNs[p0],
                                      srcPs[p1] - srcPs[p0], srcNs[p1] - srcNs[p0], {0, -1, -1}, t)
                    .y;
        }
        Bary y{};
        y[std::size_t(pOpp)] = -u;
        y[std::size_t(p0)] = (1 + u) * (1 - t);
        y[std::size_t(p1)] = (1 + u) * t;
        return y;
    }
    // Outside a corner.
    for (int p = 0; p < 3; ++p) {
        const int eOpp = (p + 1) % 3, e0 = (p + 2) % 3, e1 = p;
        if (!(off[eOpp] >= 0 && off[e0] <= 0 && off[e1] <= 0)) continue;
        const int p0 = (p + 2) % 3, p1 = (p + 1) % 3;
        const T3 A{srcPs[p] - srcPs[p0], srcPs[p] - srcPs[p1], srcNs[p]};
        const D3 T0 = cross(A.y, A.z), T1 = cross(A.z, A.x);
        const double detA = dot(A.x, T0);
        const double t = protectedDivide(dot(T0, tgtP - srcPs[p]), detA);
        const double u = protectedDivide(dot(T1, tgtP - srcPs[p]), detA);
        Bary y{};
        y[std::size_t(p0)] = -t;
        y[std::size_t(p1)] = -u;
        y[std::size_t(p)] = 1 + t + u;
        return y;
    }
    return {NAN, NAN, NAN};
}

Bary srcPointTgtTriIntersection(const D3& srcP, const D3& srcN, const Tri& tgtPs) {
    const T3 A{tgtPs[1] - tgtPs[0], tgtPs[2] - tgtPs[0], -srcN};
    const double detA = det(A);
    const D3 T0 = cross(A.y, A.z), T1 = cross(A.z, A.x);
    const T3 T{-T0 - T1, T0, T1};
    const D3 detAY = dot(T, srcP - tgtPs[0]) + D3{detA, 0, 0};
    const D3 m = cmptMag(detAY);
    const double maxMag = std::fabs(detAY[findMax3({m.x, m.y, m.z})]);
    if (maxMag / kVGreat < std::fabs(detA)) {
        const D3 y = detAY / detA;
        return {y.x, y.y, y.z};
    }
    if (maxMag > 0) {
        const D3 y = detAY / maxMag * kVGreat;
        return {y.x, y.y, y.z};
    }
    // Normal in the target's plane: the point on the line.
    const double axx = dot(A.x, A.x), axy = dot(A.x, A.y), ayx = dot(A.y, A.x), ayy = dot(A.y, A.y);
    const double detA2 = axx * ayy - axy * ayx;
    const double bx = dot(A.x, srcP - tgtPs[0]), by = dot(A.y, srcP - tgtPs[0]);
    const double y2x = ayy * bx + (-axy) * by, y2y = (-ayx) * bx + axx * by;
    // (OpenFOAM takes this magnitude from the 3-D detAY at the 2-D index.)
    const int i2 = std::fabs(y2y) > std::fabs(y2x) ? 1 : 0;
    const double maxMag2 = std::fabs(detAY[i2]);
    if (maxMag2 / kVGreat < std::fabs(detA2)) {
        const double yx = y2x / detA2, yy = y2y / detA2;
        return {1 - (yx + yy), yx, yy};
    }
    return {-kVGreat, kVGreat, kVGreat};
}

void intersectTris(const Tri& srcPs, const Tri& srcNs, const std::array<int, 3>& srcTgtPis, const Tri& tgtPs,
                   const std::array<int, 3>& tgtSrcPis, std::vector<D3>& srcPoints, std::vector<D3>& srcPointNormals,
                   std::vector<D3>& tgtPoints, std::vector<TriLocation>& locations) {
    // The edges of both triangles are traversed as not owned (OpenFOAM's
    // patch intersection passes srcOwns = tgtOwns = false).
    const Owns owns{false, false, false};
    Mat3 srcInTgtEdge = inEdges(srcTgtEdgeOffsets(srcPs, srcNs, tgtPs, owns));
    std::array<int, 3> srcInTgtTri = inTri(srcInTgtEdge);
    sharedPoints(srcTgtPis, srcInTgtEdge, srcInTgtTri);

    Mat3 tgtInSrcEdge = inEdges(tgtSrcEdgeOffsets(srcPs, srcNs, owns, tgtPs));
    std::array<int, 3> tgtInSrcTri = inTri(tgtInSrcEdge);
    {
        // Only forward intersections count as inside.
        const D3 tgtN = triNormal(tgtPs[0], tgtPs[1], tgtPs[2]);
        for (int t = 0; t < 3; ++t) {
            if (tgtInSrcTri[t] != 1) continue;
            const Bary y = srcTriTgtPointIntersection(srcPs, srcNs, tgtPs[t]);
            const D3 nn = srcTriInterpolate(y, srcNs);
            tgtInSrcTri[t] = dot(nn, tgtN) < kMaxDot ? 1 : -1;
        }
    }
    sharedPoints(tgtSrcPis, tgtInSrcEdge, tgtInSrcTri);

    locations.clear();
    generateLocations(tgtSrcPis, srcInTgtEdge, tgtInSrcEdge, tgtInSrcTri, locations);
    generateGeometry(srcPs, srcNs, tgtPs, srcPoints, srcPointNormals, tgtPoints, locations);
}

}  // namespace vela::ncc
