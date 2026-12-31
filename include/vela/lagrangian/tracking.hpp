// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Barycentric particle tracking on the tetrahedral decomposition of a
// polyhedral mesh, as OpenFOAM v1912's particle class (written from its
// documented algorithm):
//   - every cell is split into tetrahedra (cell centre, face base point and
//     two consecutive points of the face fan starting at the face's tet base
//     point, tetBasePtIs);
//   - a particle holds barycentric coordinates (a, b, c, d) in the
//     tetrahedron (cell centre, base, vertex1, vertex2) of (cell, tetFace,
//     tetPt), and moves through the tetrahedra by tracking to their faces;
//   - triangle 0 of a tetrahedron is on the mesh face (the particle hits the
//     face), triangles 1, 2, 3 are inside the cell (the particle changes
//     tetrahedron).
// The functions run on the device, one particle per thread, with the mesh
// in OpenFOAM's numbering (TrackMeshView).

#include <cmath>
#include <limits>

#include "vela/core/config.hpp"
#include "vela/core/tensor.hpp"
#include "vela/core/vector.hpp"

namespace vela::lagrangian {

constexpr scalar kTrackSmall = scalar(1e-15);   // OpenFOAM SMALL
constexpr scalar kTrackVGreat = scalar(1e300);  // OpenFOAM VGREAT
constexpr scalar kTrackRootVSmall = scalar(1e-150);
constexpr scalar kTrackVSmall = scalar(1e-300);  // OpenFOAM VSMALL
// OpenFOAM v2412 particle::maxNBehind_: tet changes a particle may make
// while going backwards before it counts as stuck.
constexpr int kMaxNBehind = 10;
// OpenFOAM particle::negativeSpaceDisplacementFactor
constexpr scalar kNegativeSpaceDisplacementFactor = scalar(1.01);

struct Bary {
    scalar a{0}, b{0}, c{0}, d{0};
    VELA_HD scalar operator[](int i) const { return i == 0 ? a : i == 1 ? b : i == 2 ? c : d; }
    VELA_HD void set(int i, scalar v) {
        if (i == 0)
            a = v;
        else if (i == 1)
            b = v;
        else if (i == 2)
            c = v;
        else
            d = v;
    }
};

// The mesh as the tracking needs it, in OpenFOAM's numbering (faces, cells
// and the face order inside each cell as primitiveMesh::cells(): the owned
// faces, then the neighbour faces, each in increasing face order).
struct TrackMeshView {
    const Vec3* points = nullptr;
    const label* faceOffsets = nullptr;
    const label* faceVertices = nullptr;
    const label* owner = nullptr;
    const label* neighbour = nullptr;
    const label* cellOffsets = nullptr;
    const label* cellFaces = nullptr;
    const label* tetBasePt = nullptr;  // -1: none found (0 is used)
    const Vec3* cellCentres = nullptr;
    const label* facePatch = nullptr;  // patch of each boundary face (index face - nInternalFaces)
    label nInternalFaces = 0;
    label nFaces = 0;
    // A moving mesh (polyMesh::moving()): the points at the start of the
    // step and the cells' centres (cell::centre, not the mesh's cell
    // centres) of the old and the new points. The tets then move linearly
    // from the old to the new geometry across the step (particle::
    // movingTetGeometry), and positions are taken at the particle's step
    // fraction.
    bool moving = false;
    const Vec3* oldPoints = nullptr;
    const Vec3* cellCentresOld = nullptr;
    const Vec3* cellCentresNew = nullptr;
    // cyclicAMI patches (per boundary face, index face - nInternalFaces):
    // the face on the neighbour patch a particle crossing this face enters
    // (cyclicAMIPolyPatch::pointFace), -1 if none, -2 for faces of other
    // patches. Null without cyclicAMI patches.
    const label* amiReceive = nullptr;
    // Plain cyclic patches (per boundary face, index face - nInternalFaces):
    // the face of the neighbour patch a particle crossing this face enters
    // (cyclicPolyPatch::transformGlobalFace), -2 for faces of other
    // patches, and the index into cycT of the receiving patch's forwardT
    // (-1: none, a parallel patch). Null without cyclic patches.
    const label* cycReceive = nullptr;
    const label* cycTransform = nullptr;
    const Tensor* cycT = nullptr;
    // v2412 (cyclicAMIPolyPatch::pointFace): per boundary face, the faces
    // of the neighbour patch it overlaps in AMI addressing order (CSR,
    // polyMesh face indices) and whether its patch is the AMI owner.
    const label* amiCandOffsets = nullptr;
    const label* amiCandFaces = nullptr;
    const label* amiOwner = nullptr;
    const scalar* amiFraction = nullptr;  // the patch's fraction
    // OpenFOAM 13 nonConformalCyclic couples (per boundary face, index face
    // - nInternalFaces, the range nccOffsets[b]..nccOffsets[b + 1] of
    // nccTargets): the neighbour original-patch faces a ray through the
    // face may hit, in OpenFOAM's order, as indices of the target faces:
    // their polygons (points nccTargetOffsets[t]..[t + 1] of nccTargetOld
    // and nccTargetNew, at the start and the end of the step), the cell a
    // parcel entering them is located from (-1: the face is on another
    // processor) and their face in the whole mesh (decomposed runs). Null
    // without couples.
    const label* nccOffsets = nullptr;
    const label* nccTargets = nullptr;
    const label* nccTargetOffsets = nullptr;
    const Vec3* nccTargetOld = nullptr;
    const Vec3* nccTargetNew = nullptr;
    const label* nccTargetCell = nullptr;
    const label* nccTargetFace = nullptr;
    // particle::stepFractionSpan: in a sub-cycle of the time step (the
    // move-collide sub-cycles of a colliding cloud) the tets move over the
    // part [spanStart, spanStart + spanScale] of the mesh motion.
    scalar spanStart = 0, spanScale = 1;
    // OpenFOAM v2412's tracking (io::v2412Dialect): no negative-space
    // factor, a hit tolerance of detA*SMALL, the behind/nBehind stuck
    // detection and locate's choice of the starting tet.
    bool v2412 = false;
    bool locateVSmall = false;  // ESI v2106+: locate's displacement + VSMALL
    // OpenFOAM 13 (tracking::toStationaryTri): no negative-space factor,
    // displacement components below |det A| machine epsilon are not hits,
    // and a degenerate tet only advances the step fraction.
    bool of13 = false;
};

// Particle position state: barycentric coordinates in the tet (cell,
// tetFace, tetPt), the face it is on (-1: none) and the fraction of the
// step done.
struct TrackState {
    Bary y;
    label cell = -1, tetFace = -1, tetPt = -1, face = -1;
    scalar stepFraction = 0;
    // v2412 particle::behind_ and nBehind_: the distance tracked backwards
    // (through inverted tets) and the tet changes made doing it.
    scalar behind = 0;
    int nBehind = 0;
};

// v2412 particle::reset, at the start of each move.
VELA_HD inline void resetBehind(TrackState& s) {
    s.behind = 0;
    s.nBehind = 0;
}

// v2412: the bookkeeping at the end of trackToStationaryTri and
// trackToMovingTri.
VELA_HD inline void updateBehind(TrackState& s, scalar muH, scalar detA, const Vec3& x1) {
    if (detA <= 0 || s.nBehind > 0) {
        s.behind += muH * detA * std::sqrt(x1.x * x1.x + x1.y * x1.y + x1.z * x1.z);
        if (s.behind > 0) {
            s.behind = 0;
            s.nBehind = 0;
        } else {
            ++s.nBehind;
        }
    }
}

VELA_HD inline bool onFace(const TrackState& s) { return s.face >= 0; }
VELA_HD inline bool onInternalFace(const TrackMeshView& m, const TrackState& s) {
    return s.face >= 0 && s.face < m.nInternalFaces;
}
VELA_HD inline bool onBoundaryFace(const TrackMeshView& m, const TrackState& s) { return s.face >= m.nInternalFaces; }

// Points of the current tet's face triangle (base, vertex1, vertex2):
// tetIndices::faceTriIs.
VELA_HD inline void faceTriIs(const TrackMeshView& m, label cell, label tetFace, label tetPt, label tri[3]) {
    const label* f = m.faceVertices + m.faceOffsets[tetFace];
    const label n = m.faceOffsets[tetFace + 1] - m.faceOffsets[tetFace];
    label base = m.tetBasePt[tetFace];
    if (base < 0) base = 0;
    label facePt = (tetPt + base) % n;
    label otherPt = facePt == n - 1 ? 0 : facePt + 1;
    if (m.owner[tetFace] != cell) {
        const label t = facePt;
        facePt = otherPt;
        otherPt = t;
    }
    tri[0] = f[base];
    tri[1] = f[facePt];
    tri[2] = f[otherPt];
}

// x0 + f*(x1 - x0), as OpenFOAM's vector arithmetic.
VELA_HD inline Vec3 lerpOF(const Vec3& x0, const Vec3& x1, scalar f) {
    return {x0.x + f * (x1.x - x0.x), x0.y + f * (x1.y - x0.y), x0.z + f * (x1.z - x0.z)};
}

// particle::movingTetGeometry: the tet at the particle's step fraction
// (c0, b0, v10, v20) and its motion over `fraction` of the step (c1, b1,
// v11, v21).
VELA_HD inline void movingTetGeometry(const TrackMeshView& m, const TrackState& s, scalar fraction, Vec3 g0[4],
                                      Vec3 g1[4]) {
    label tri[3];
    faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
    const scalar f0 = m.spanStart + s.stepFraction * m.spanScale, f1 = fraction * m.spanScale;
    const Vec3 cO = m.cellCentresOld[s.cell], cN = m.cellCentresNew[s.cell];
    g0[0] = lerpOF(cO, cN, f0);
    g1[0] = f1 * (cN - cO);
    for (int k = 0; k < 3; ++k) {
        const Vec3 pO = m.oldPoints[tri[k]], pN = m.points[tri[k]];
        g0[k + 1] = lerpOF(pO, pN, f0);
        g1[k + 1] = f1 * (pN - pO);
    }
}

VELA_HD inline void tetGeometry(const TrackMeshView& m, const TrackState& s, Vec3& centre, Vec3& base, Vec3& v1,
                                Vec3& v2) {
    if (m.moving) {
        Vec3 g0[4], g1[4];
        movingTetGeometry(m, s, 0, g0, g1);
        centre = g0[0];
        base = g0[1];
        v1 = g0[2];
        v2 = g0[3];
        return;
    }
    label tri[3];
    faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
    centre = m.cellCentres[s.cell];
    base = m.points[tri[0]];
    v1 = m.points[tri[1]];
    v2 = m.points[tri[2]];
}

// std::isnormal on the host and the device alike: finite, nonzero and not
// subnormal. In CUDA device code std::isnormal(double) returned false for
// every value, so parallel parcel moves on the GPU never found a tet face
// hit (v1912 tracking) and parcels slid along the first tet face they met.
VELA_HD inline bool isNormalOF(scalar x) {
    const scalar a = x < 0 ? -x : x;
    return a >= std::numeric_limits<scalar>::min() && a <= std::numeric_limits<scalar>::max();
}

// Barycentric dot product, summed in order.
VELA_HD inline scalar baryDot(scalar xa, scalar xb, scalar xc, scalar xd, const Bary& y) {
    scalar s = xa * y.a;
    s += xb * y.b;
    s += xc * y.c;
    s += xd * y.d;
    return s;
}

VELA_HD inline Vec3 position(const TrackMeshView& m, const TrackState& s) {
    Vec3 c, b, v1, v2;
    tetGeometry(m, s, c, b, v1, v2);
    return {baryDot(c.x, b.x, v1.x, v2.x, s.y), baryDot(c.y, b.y, v1.y, v2.y, s.y), baryDot(c.z, b.z, v1.z, v2.z, s.y)};
}

// particle::position as OpenFOAM writes it: at the end of the step
// (stepFraction 1) from the current mesh even when it moves.
VELA_HD inline Vec3 positionAtEnd(const TrackMeshView& m, const TrackState& s) {
    if (!m.moving || s.stepFraction != scalar(1)) return position(m, s);
    label tri[3];
    faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
    const Vec3 c = m.cellCentres[s.cell], b = m.points[tri[0]], v1 = m.points[tri[1]], v2 = m.points[tri[2]];
    return {baryDot(c.x, b.x, v1.x, v2.x, s.y), baryDot(c.y, b.y, v1.y, v2.y, s.y), baryDot(c.z, b.z, v1.z, v2.z, s.y)};
}

VELA_HD inline Vec3 crossOF(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
VELA_HD inline scalar dotOF(const Vec3& a, const Vec3& b) {
    scalar s = a.x * b.x;
    s += a.y * b.y;
    s += a.z * b.z;
    return s;
}

// Unit normal of the current tet's face triangle (particle::patchData).
VELA_HD inline Vec3 faceTriUnitNormal(const TrackMeshView& m, const TrackState& s) {
    Vec3 c, b, v1, v2;
    tetGeometry(m, s, c, b, v1, v2);
    const Vec3 n = scalar(0.5) * crossOF(v1 - b, v2 - b);
    const scalar mg = std::sqrt(dotOF(n, n));
    return mg < kTrackRootVSmall ? Vec3{} : n / mg;
}

// trackToStationaryTri: moves along x1 until a tet face is hit; returns the
// fraction of the displacement not done (0 if the end is inside the tet).
VELA_HD inline scalar trackToStationaryTri(const TrackMeshView& m, TrackState& s, const Vec3& x1, scalar fraction,
                                           int& tetTri) {
    const Bary y0 = s.y;
    Vec3 A_a, A_b, A_c, A_d;
    tetGeometry(m, s, A_a, A_b, A_c, A_d);
    const Vec3 ab = A_b - A_a;
    const Vec3 ac = A_c - A_a;
    const Vec3 ad = A_d - A_a;
    const Vec3 bc = A_c - A_b;
    const Vec3 bd = A_d - A_b;
    const scalar detA = dotOF(ab, crossOF(ac, ad));
    const Vec3 Ta = crossOF(bd, bc), Tb = crossOF(ac, ad), Tc = crossOF(ad, ab), Td = crossOF(ab, ac);
    const scalar fac = (m.v2412 || m.of13 || detA >= 0) ? scalar(1) : kNegativeSpaceDisplacementFactor;
    const Vec3 fx1 = fac * x1;
    Bary Tx1;
    Tx1.a = dotOF(fx1, Ta);
    Tx1.b = dotOF(fx1, Tb);
    Tx1.c = dotOF(fx1, Tc);
    Tx1.d = dotOF(fx1, Td);
    int iH = -1;
    constexpr scalar kVSmall13 = std::numeric_limits<scalar>::min();
    constexpr scalar kVGreat13 = std::numeric_limits<scalar>::max() / 10;
    constexpr scalar kSmall13 = std::numeric_limits<scalar>::epsilon();
    scalar muH = m.of13    ? (detA > kVSmall13 ? scalar(1) / detA : kVGreat13)
                 : m.v2412 ? (detA <= 0 ? kTrackVGreat : scalar(1) / detA)
                           : ((isNormalOF(detA) && detA <= 0) ? kTrackVGreat : scalar(1) / detA);
    const scalar hitTol = -detA * kTrackSmall;
    for (int i = 0; i < 4; ++i) {
        const scalar t = Tx1[i];
        const bool hit = m.of13    ? t < -kVSmall13 && t < -(detA < 0 ? -detA : detA) * kSmall13
                         : m.v2412 ? t < hitTol
                                   : isNormalOF(t) && t < 0;
        if (hit) {
            const scalar mu = -y0[i] / t;
            if (0 <= mu && mu < muH) {
                iH = i;
                muH = mu;
            }
        }
    }
    if (m.of13 && iH == -1 && muH == kVGreat13) {
        s.stepFraction += fraction;
        tetTri = -1;
        return scalar(0);
    }
    Bary yH;
    yH.a = y0.a + muH * Tx1.a;
    yH.b = y0.b + muH * Tx1.b;
    yH.c = y0.c + muH * Tx1.c;
    yH.d = y0.d + muH * Tx1.d;
    for (int i = 0; i < 4; ++i) {
        const scalar v = yH[i];
        yH.set(i, i == iH ? scalar(0) : (v > 0 ? v : scalar(0)));
    }
    if (iH == -1) {
        scalar sum = yH.a;
        sum += yH.b;
        sum += yH.c;
        sum += yH.d;
        yH.a /= sum;
        yH.b /= sum;
        yH.c /= sum;
        yH.d /= sum;
    }
    s.y = yH;
    tetTri = iH;
    s.stepFraction += fraction * muH * detA;
    if (m.v2412) updateBehind(s, muH, detA, x1);
    return iH != -1 ? scalar(1) - muH * detA : scalar(0);
}

// Roots of polynomials as OpenFOAM's linearEqn, quadraticEqn and cubicEqn
// (the same formulas and evaluation order, so that the roots agree to the
// bit): each root has a type (real, complex, +inf, -inf, nan).
enum RootType : int { kRootReal = 0, kRootComplex = 1, kRootPosInf = 2, kRootNegInf = 3, kRootNan = 4 };
struct Roots3 {
    scalar v[3] = {0, 0, 0};
    int t[3] = {kRootNan, kRootNan, kRootNan};
};
struct Root1 {
    scalar v = 0;
    int t = kRootNan;
};
VELA_HD inline scalar signOF(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }
VELA_HD inline Root1 linearRoot(scalar a, scalar b) {
    if (a == 0) return {0, kRootNan};
    const scalar ab = b / kTrackVGreat;
    if ((ab < 0 ? -ab : ab) >= (a < 0 ? -a : a)) return {0, signOF(a) == signOF(b) ? kRootNegInf : kRootPosInf};
    return {-b / a, kRootReal};
}
VELA_HD inline void quadraticRoots(scalar a, scalar b, scalar c, Root1 r[2]) {
    if (a == 0) {
        r[0] = linearRoot(b, c);
        r[1] = {0, kRootNan};
        return;
    }
    const scalar disc = b * b / 4 - a * c;
    if (disc == 0) {
        r[0] = r[1] = linearRoot(a, b / 2);
    } else if (disc > 0) {
        const scalar x = -b / 2 - signOF(b) * std::sqrt(disc);
        r[0] = linearRoot(-a, x);
        r[1] = linearRoot(-x, c);
    } else {
        r[0] = r[1] = {0, kRootComplex};
    }
}
VELA_HD inline Roots3 cubicRoots(scalar a, scalar b, scalar c, scalar d) {
    Roots3 out;
    auto set = [&out](int i, Root1 r) {
        out.v[i] = r.v;
        out.t[i] = r.t;
    };
    if (a == 0) {
        Root1 r[2];
        quadraticRoots(b, c, d, r);
        set(0, r[0]);
        set(1, r[1]);
        set(2, {0, kRootNan});
        return out;
    }
    const scalar p = c * a - b * b / 3;
    const scalar q = b * b * b * scalar(2) / 27 - b * c * a / 3 + d * a * a;
    const scalar disc = p * p * p / 27 + q * q / 4;
    const scalar sqrt3 = std::sqrt(scalar(3));
    scalar x;
    if (disc == 0 && p == 0) {
        const Root1 r = linearRoot(a, b / 3);
        set(0, r);
        set(1, r);
        set(2, r);
        return out;
    } else if (disc == 0) {
        if (q * b > 0) {
            x = -2 * std::cbrt(q / 2) - b / 3;
        } else {
            x = std::cbrt(q / 2) - b / 3;
            const Root1 r = linearRoot(-a, x);
            set(0, r);
            set(1, r);
            set(2, linearRoot(x * x, a * d));
            return out;
        }
    } else if (disc < 0) {
        const scalar wCbRe = -q / 2, wCbIm = std::sqrt(-disc);
        const scalar wAbs = std::cbrt(std::hypot(wCbRe, wCbIm));
        const scalar wArg = std::atan2(wCbIm, wCbRe) / 3;
        const scalar wRe = wAbs * std::cos(wArg), wIm = wAbs * std::sin(wArg);
        if (b > 0)
            x = -wRe - (wIm < 0 ? -wIm : wIm) * sqrt3 - b / 3;
        else
            x = 2 * wRe - b / 3;
    } else {
        const scalar wCb = -q / 2 - signOF(q) * std::sqrt(disc);
        const scalar w = std::cbrt(wCb);
        const scalar t = w - p / (3 * w);
        if (p + t * b < 0) {
            x = t - b / 3;
        } else {
            const scalar xRe = -t / 2 - b / 3, xIm = sqrt3 / 2 * (w + p / 3 / w);
            x = -a * a * d / (xRe * xRe + xIm * xIm);
            set(0, linearRoot(-a, x));
            Root1 r[2];
            quadraticRoots(a * x, x * x + b * x, -a * d, r);
            set(1, r[0]);
            set(2, r[1]);
            return out;
        }
    }
    set(0, linearRoot(-a, x));
    Root1 r[2];
    quadraticRoots(-x * x, c * x + a * d, d * x, r);
    set(1, r[0]);
    set(2, r[1]);
    return out;
}
// OpenFOAM v2412's linearEqn, quadraticEqn and cubicEqn roots: leading
// terms below VSMALL drop the degree, the discriminants are formed with
// fma and zeroed below VSMALL, two equal real cubic roots need
// |p| > sqrt(SMALL), and where the cubic has one real root and two complex
// ones only the real one is returned (the v1912 form above also returns
// the quadratic's roots, which can be real).
VELA_HD inline Root1 linearRootV2412(scalar a, scalar b) {
    if ((a < 0 ? -a : a) < kTrackVSmall) return {0, kRootNan};
    const scalar ab = b / kTrackVGreat;
    if ((ab < 0 ? -ab : ab) >= (a < 0 ? -a : a)) return {0, signOF(a) == signOF(b) ? kRootNegInf : kRootPosInf};
    return {-b / a, kRootReal};
}
VELA_HD inline void quadraticRootsV2412(scalar a, scalar b, scalar c, Root1 r[2]) {
    if ((a < 0 ? -a : a) < kTrackVSmall) {
        r[0] = linearRootV2412(b, c);
        r[1] = {0, kRootNan};
        return;
    }
    const scalar w = a * c;
    const scalar num = std::fma(-a, c, w) + std::fma(b, b / 4, -w);
    const scalar disc = (num < 0 ? -num : num) > kTrackVSmall ? num : scalar(0);
    if (disc > 0) {
        const scalar x = -b / 2 - signOF(b) * std::sqrt(disc);
        r[0] = linearRootV2412(-a, x);
        r[1] = linearRootV2412(-x, c);
    } else if (disc < 0) {
        r[0] = r[1] = {0, kRootComplex};
    } else {
        r[0] = r[1] = linearRootV2412(a, b / 2);
    }
}
VELA_HD inline Roots3 cubicRootsV2412(scalar a, scalar b, scalar c, scalar d) {
    Roots3 out;
    auto set = [&out](int i, Root1 r) {
        out.v[i] = r.v;
        out.t[i] = r.t;
    };
    if ((a < 0 ? -a : a) < kTrackVSmall) {
        Root1 r[2];
        quadraticRootsV2412(b, c, d, r);
        set(0, r[0]);
        set(1, r[1]);
        set(2, {0, kRootNan});
        return out;
    }
    const scalar w0 = a * c;
    const scalar p = -(std::fma(-a, c, w0) + std::fma(b, b / scalar(3), -w0));
    const scalar q = b * b * b * scalar(2) / 27 - b * c * a / 3 + d * a * a;
    const scalar num = p * p * p / 27 + q * q / 4;
    const scalar disc = (num < 0 ? -num : num) > kTrackVSmall ? num : scalar(0);
    const bool threeReal = disc < 0, oneRealTwoComplex = disc > 0;
    const bool twoReal = (p < 0 ? -p : p) > std::sqrt(kTrackSmall) && !(threeReal || oneRealTwoComplex);
    const scalar sqrt3 = std::sqrt(scalar(3));
    scalar x = 0;
    if (threeReal) {
        const scalar wCbRe = -q / 2, wCbIm = std::sqrt(-disc);
        const scalar wAbs = std::cbrt(std::hypot(wCbRe, wCbIm));
        const scalar wArg = std::atan2(wCbIm, wCbRe) / 3;
        const scalar wRe = wAbs * std::cos(wArg), wIm = wAbs * std::sin(wArg);
        if (b > 0)
            x = -wRe - (wIm < 0 ? -wIm : wIm) * sqrt3 - b / 3;
        else
            x = 2 * wRe - b / 3;
    } else if (oneRealTwoComplex) {
        const scalar wCb = -q / 2 - signOF(q) * std::sqrt(disc);
        const scalar w = std::cbrt(wCb);
        const scalar t = w - p / (3 * w);
        if (p + t * b < 0) {
            x = t - b / 3;
        } else {
            const scalar xRe = -t / 2 - b / 3, xIm = sqrt3 / 2 * (w + p / 3 / w);
            set(0, {-a * d / (xRe * xRe + xIm * xIm), kRootReal});
            set(1, {xRe, kRootComplex});
            set(2, {xIm, kRootComplex});
            return out;
        }
    } else if (twoReal) {
        if (q * b > 0) {
            x = -2 * std::cbrt(q / 2) - b / 3;
        } else {
            x = std::cbrt(q / 2) - b / 3;
            const Root1 r = linearRootV2412(-a, x);
            set(0, r);
            set(1, r);
            set(2, linearRootV2412(x * x, a * d));
            return out;
        }
    } else {
        const Root1 r = linearRootV2412(a, b / 3);
        set(0, r);
        set(1, r);
        set(2, r);
        return out;
    }
    set(0, linearRootV2412(-a, x));
    Root1 r[2];
    quadraticRootsV2412(-x * x, c * x + a * d, d * x, r);
    set(1, r[0]);
    set(2, r[1]);
    return out;
}
// cubicEqn::value and cubicEqn::derivative
VELA_HD inline scalar cubicValue(scalar a, scalar b, scalar c, scalar d, scalar x) {
    return x * (x * (x * a + b) + c) + d;
}
VELA_HD inline scalar cubicDerivative(scalar a, scalar b, scalar c, scalar x) { return x * (x * 3 * a + 2 * b) + c; }

// trackToMovingTri: the tet's vertices move linearly over the track, so the
// barycentric coordinates along the track are cubic polynomials of the
// track parameter (divided by the cubic of the tet's volume); the first
// root where a coordinate falls through zero is the hit. Returns the
// fraction of the displacement not done; `ok` turns false if the tet
// collapses onto the particle (OpenFOAM fails too).
VELA_HD inline scalar trackToMovingTri(const TrackMeshView& m, TrackState& s, const Vec3& x1, scalar fraction,
                                       int& tetTri, bool& ok) {
    const Vec3 x0 = position(m, s);
    const Bary y0 = s.y;
    Vec3 A0[4], A1[4];
    movingTetGeometry(m, s, fraction, A0, A1);
    const Vec3 ab0 = A0[1] - A0[0], ab1 = A1[1] - A1[0];
    const Vec3 ac0 = A0[2] - A0[0], ac1 = A1[2] - A1[0];
    const Vec3 ad0 = A0[3] - A0[0], ad1 = A1[3] - A1[0];
    const Vec3 bc0 = A0[2] - A0[1], bc1 = A1[2] - A1[1];
    const Vec3 bd0 = A0[3] - A0[1], bd1 = A1[3] - A1[1];
    scalar detA[4];
    detA[0] = dotOF(ab0, crossOF(ac0, ad0));
    detA[1] = dotOF(ab1, crossOF(ac0, ad0)) + dotOF(ab0, crossOF(ac1, ad0)) + dotOF(ab0, crossOF(ac0, ad1));
    detA[2] = dotOF(ab0, crossOF(ac1, ad1)) + dotOF(ab1, crossOF(ac0, ad1)) + dotOF(ab1, crossOF(ac1, ad0));
    detA[3] = dotOF(ab1, crossOF(ac1, ad1));
    // T[k] columns (the a, b, c, d components)
    const Vec3 T0[4] = {crossOF(bd0, bc0), crossOF(ac0, ad0), crossOF(ad0, ab0), crossOF(ab0, ac0)};
    const Vec3 T1[4] = {crossOF(bd0, bc1) + crossOF(bd1, bc0), crossOF(ac0, ad1) + crossOF(ac1, ad0),
                        crossOF(ad0, ab1) + crossOF(ad1, ab0), crossOF(ab0, ac1) + crossOF(ab1, ac0)};
    const Vec3 T2[4] = {crossOF(bd1, bc1), crossOF(ac1, ad1), crossOF(ad1, ab1), crossOF(ab1, ac1)};
    const scalar f = (m.v2412 || detA[0] >= 0) ? scalar(1) : kNegativeSpaceDisplacementFactor;
    const Vec3 x0Rel = x0 - A0[0];
    const Vec3 x1Rel = f * x1 - A1[0];
    const scalar sqrDet0 = detA[0] * detA[0];
    scalar hA[4], hB[4], hC[4], hD[4];
    for (int i = 0; i < 4; ++i) {
        const scalar yC = i == 0 ? scalar(1) : scalar(0);
        hA[i] = (dotOF(x1Rel, T2[i]) + detA[3] * yC) * sqrDet0;
        hB[i] = (dotOF(x1Rel, T1[i]) + dotOF(x0Rel, T2[i]) + detA[2] * yC) * detA[0];
        hC[i] = dotOF(x1Rel, T0[i]) + dotOF(x0Rel, T1[i]) + detA[1] * yC;
        hD[i] = y0[i];
    }
    int iH = -1;
    scalar muH = m.v2412 ? (detA[0] <= 0 ? kTrackVGreat : scalar(1) / detA[0])
                         : ((isNormalOF(detA[0]) && detA[0] <= 0) ? kTrackVGreat : scalar(1) / detA[0]);
    const scalar hitTol = m.v2412 ? -detA[0] * kTrackSmall : scalar(0);
    for (int i = 0; i < 4; ++i) {
        const Roots3 mu =
            m.v2412 ? cubicRootsV2412(hA[i], hB[i], hC[i], hD[i]) : cubicRoots(hA[i], hB[i], hC[i], hD[i]);
        for (int j = 0; j < 3; ++j) {
            if (mu.t[j] == kRootReal && cubicDerivative(hA[i], hB[i], hC[i], mu.v[j]) < hitTol) {
                if (0 <= mu.v[j] && mu.v[j] < muH) {
                    iH = i;
                    muH = mu.v[j];
                }
            }
        }
    }
    Bary yH;
    for (int i = 0; i < 4; ++i) yH.set(i, cubicValue(hA[i], hB[i], hC[i], hD[i], muH));
    const scalar detAH = cubicValue(sqrDet0 * detA[3], detA[0] * detA[2], detA[1], 1, muH);
    if (!isNormalOF(detAH)) {
        ok = false;  // a moving tet collapsed onto the particle
        return 0;
    }
    yH.a /= detAH;
    yH.b /= detAH;
    yH.c /= detAH;
    yH.d /= detAH;
    for (int i = 0; i < 4; ++i) {
        const scalar v = yH[i];
        yH.set(i, i == iH ? scalar(0) : (v > 0 ? v : scalar(0)));
    }
    if (iH == -1) {
        scalar sum = yH.a;
        sum += yH.b;
        sum += yH.c;
        sum += yH.d;
        yH.a /= sum;
        yH.b /= sum;
        yH.c /= sum;
        yH.d /= sum;
    }
    s.y = yH;
    tetTri = iH;
    // v2412 multiplies the advance first (advance = muH*detA[0]).
    s.stepFraction += m.v2412 ? fraction * (muH * detA[0]) : fraction * muH * detA[0];
    if (m.v2412) updateBehind(s, muH, detA[0], x1);
    return iH != -1 ? scalar(1) - muH * detA[0] : scalar(0);
}

VELA_HD inline scalar trackToTri(const TrackMeshView& m, TrackState& s, const Vec3& x1, scalar fraction, int& tetTri,
                                 bool& ok) {
    return m.moving ? trackToMovingTri(m, s, x1, fraction, tetTri, ok)
                    : trackToStationaryTri(m, s, x1, fraction, tetTri);
}

// particle::currentTimeFraction.
VELA_HD inline scalar currentTimeFraction(const TrackMeshView& m, const TrackState& s) {
    return m.spanStart + s.stepFraction * m.spanScale;
}

// particle::patchData on a moving mesh: the velocity of the wall at the
// particle's position (the motion of the face triangle's vertices over the
// step, divided by the time step). Zero on a static mesh.
VELA_HD inline Vec3 patchVelocity(const TrackMeshView& m, const TrackState& s, scalar deltaT) {
    // OpenFOAM 13 (tracking::faceNormalAndDisplacement): none at the end of
    // the step.
    if (!m.moving || (m.of13 && s.stepFraction == scalar(1))) return Vec3{};
    Vec3 g0[4], g1[4];
    movingTetGeometry(m, s, 1, g0, g1);
    Vec3 U = s.y.b * g1[1] + s.y.c * g1[2];
    U = U + s.y.d * g1[3];
    return U / deltaT;
}

VELA_HD inline void reflect(TrackState& s) {
    const scalar t = s.y.c;
    s.y.c = s.y.d;
    s.y.d = t;
}

VELA_HD inline void rotate(TrackState& s, bool reverse) {
    if (!reverse) {
        const scalar t = s.y.b;
        s.y.b = s.y.c;
        s.y.c = s.y.d;
        s.y.d = t;
    } else {
        const scalar t = s.y.d;
        s.y.d = s.y.c;
        s.y.c = s.y.b;
        s.y.b = t;
    }
}

// edge::otherVertex(v) == -1 for the edge (e0, e1)
VELA_HD inline bool notOnEdge(label e0, label e1, label v) { return v != e0 && v != e1; }

// Returns false if no edge-connected face was found (a broken mesh).
VELA_HD inline bool changeFace(const TrackMeshView& m, TrackState& s, int tetTri) {
    label oldTri[3];
    faceTriIs(m, s.cell, s.tetFace, s.tetPt, oldTri);
    label e0, e1;
    if (tetTri == 1) {
        e0 = oldTri[1];
        e1 = oldTri[2];
    } else if (tetTri == 2) {
        e0 = oldTri[2];
        e1 = oldTri[0];
    } else {
        e0 = oldTri[0];
        e1 = oldTri[1];
    }
    label newTetPt = -1;
    for (label k = m.cellOffsets[s.cell]; k < m.cellOffsets[s.cell + 1]; ++k) {
        const label nf = m.cellFaces[k];
        if (nf == s.tetFace) continue;
        const label* f = m.faceVertices + m.faceOffsets[nf];
        const label n = m.faceOffsets[nf + 1] - m.faceOffsets[nf];
        const int edgeComp = m.owner[nf] == s.cell ? -1 : 1;
        label edgeI = 0;
        for (; edgeI < n; ++edgeI) {
            const label a = f[edgeI], b = f[edgeI == n - 1 ? 0 : edgeI + 1];
            int cmp = 0;
            if (e0 == a && e1 == b)
                cmp = 1;
            else if (e0 == b && e1 == a)
                cmp = -1;
            if (cmp == edgeComp) break;
        }
        if (edgeI >= n) continue;
        label base = m.tetBasePt[nf];
        if (base < 0) base = 0;
        edgeI = (edgeI - base + n) % n;
        edgeI = edgeI < 1 ? 1 : edgeI;
        edgeI = edgeI > n - 2 ? n - 2 : edgeI;
        s.tetFace = nf;
        newTetPt = edgeI;
        break;
    }
    if (newTetPt == -1) return false;
    s.tetPt = newTetPt;
    if (notOnEdge(e0, e1, oldTri[1]))
        rotate(s, false);
    else if (notOnEdge(e0, e1, oldTri[2]))
        rotate(s, true);
    label newTri[3];
    faceTriIs(m, s.cell, s.tetFace, s.tetPt, newTri);
    reflect(s);
    if (notOnEdge(e0, e1, newTri[1]))
        rotate(s, true);
    else if (notOnEdge(e0, e1, newTri[2]))
        rotate(s, false);
    return true;
}

VELA_HD inline bool changeTet(const TrackMeshView& m, TrackState& s, int tetTri) {
    const bool isOwner = m.owner[s.tetFace] == s.cell;
    const label firstTetPt = 1;
    const label lastTetPt = m.faceOffsets[s.tetFace + 1] - m.faceOffsets[s.tetFace] - 2;
    if (tetTri == 1) return changeFace(m, s, tetTri);
    if (tetTri == 2) {
        if (isOwner ? s.tetPt == lastTetPt : s.tetPt == firstTetPt) return changeFace(m, s, tetTri);
        reflect(s);
        s.tetPt += isOwner ? 1 : -1;
        return true;
    }
    // tetTri == 3
    if (isOwner ? s.tetPt == firstTetPt : s.tetPt == lastTetPt) return changeFace(m, s, tetTri);
    reflect(s);
    s.tetPt += isOwner ? -1 : 1;
    return true;
}

VELA_HD inline void changeCell(const TrackMeshView& m, TrackState& s) {
    const label own = m.owner[s.tetFace];
    s.cell = s.cell == own ? m.neighbour[s.tetFace] : own;
    reflect(s);
}

// Tracks to the next mesh face (or the end of the displacement); returns
// the fraction of the displacement not done. `ok` turns false on a broken
// topology or too many tet changes.
VELA_HD inline scalar trackToFace(const TrackMeshView& m, TrackState& s, const Vec3& displacement, scalar fraction,
                                  bool& ok) {
    scalar f = 1;
    int tetTri = onFace(s) ? 0 : -1;
    s.face = -1;
    for (int iter = 0; iter < 100000; ++iter) {
        if (m.v2412 && s.nBehind >= kMaxNBehind) {
            // v2412: a particle that went backwards through kMaxNBehind tets
            // is stuck; it ends the track where it is.
            s.stepFraction += f * fraction;
            resetBehind(s);
            return 0;
        }
        f *= trackToTri(m, s, f * displacement, f * fraction, tetTri, ok);
        if (!ok) return 0;
        if (tetTri == -1) return 0;
        if (tetTri == 0) {
            s.face = s.tetFace;
            return f;
        }
        if (!changeTet(m, s, tetTri)) {
            ok = false;
            return 0;
        }
    }
    ok = false;
    return 0;
}

// particle::track: tracks through internal faces until the end or a
// boundary face.
VELA_HD inline scalar track(const TrackMeshView& m, TrackState& s, const Vec3& displacement, scalar fraction,
                            bool& ok) {
    scalar f = trackToFace(m, s, displacement, fraction, ok);
    for (int iter = 0; ok && onInternalFace(m, s) && iter < 1000000; ++iter) {
        changeCell(m, s);
        f *= trackToFace(m, s, f * displacement, f * fraction, ok);
    }
    return f;
}

// OpenFOAM v2412 particle::locate: from the centre of the cell (state
// s.cell) to pos plus VSMALL in each component, starting in the tet in
// which a trial track from the centre goes furthest (the first one whose
// trial ends inside it). The trial tracks update the behind/nBehind state
// as OpenFOAM's do. Returns false if the track ends on a boundary face.
VELA_HD inline bool locateV2412(const TrackMeshView& m, TrackState& s, const Vec3& pos, bool& ok) {
    const label c = s.cell;
    const Vec3 cc = m.cellCentres[c];
    const scalar vs = m.locateVSmall ? scalar(kTrackVSmall) : scalar(0);
    const Vec3 displacement{pos.x - cc.x + vs, pos.y - cc.y + vs, pos.z - cc.z + vs};
    scalar minF = kTrackVGreat;
    label minTetFace = -1, minTetPt = -1;
    for (label k = m.cellOffsets[c]; k < m.cellOffsets[c + 1]; ++k) {
        const label fi = m.cellFaces[k];
        const label nf = m.faceOffsets[fi + 1] - m.faceOffsets[fi];
        for (label tp = 1; tp < nf - 1; ++tp) {
            s.y = Bary{1, 0, 0, 0};
            s.tetFace = fi;
            s.tetPt = tp;
            s.face = -1;
            int tetTri = -1;
            const scalar f = trackToTri(m, s, displacement, 0, tetTri, ok);
            if (!ok) return false;
            if (tetTri == -1) return true;
            if (f < minF) {
                minF = f;
                minTetFace = fi;
                minTetPt = tp;
            }
        }
    }
    s.y = Bary{1, 0, 0, 0};
    s.tetFace = minTetFace;
    s.tetPt = minTetPt;
    s.face = -1;
    track(m, s, displacement, 0, ok);
    return ok && !onFace(s);
}

// particle(mesh, position, celli): the particle is located from the centre
// of s.cell (s.y, s.tetFace and s.tetPt as set by the caller for v1912).
// Returns false if the position could not be reached inside the mesh.
VELA_HD inline bool locateFromCentre(const TrackMeshView& m, TrackState& s, const Vec3& pos, bool& ok) {
    if (m.v2412) return locateV2412(m, s, pos, ok);
    track(m, s, pos - position(m, s), 0, ok);
    return ok && !onFace(s);
}

// particle::locate during a track (hitCyclicAMIPatch): from (almost) the
// centre of `cell` to `pos`, at the particle's current step fraction; if
// that track ends on a boundary face, it is redone from the centre of the
// cell it ended in with the part tangential to `direction` first, then the
// normal part.
VELA_HD inline void locateInCell(const TrackMeshView& m, TrackState& s, const Vec3& pos, const Vec3& direction,
                                 label cell, bool& ok) {
    s.cell = cell;
    if (m.v2412) {
        // v2412 locate has no tangential/normal retry.
        locateV2412(m, s, pos, ok);
        return;
    }
    s.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
    s.tetFace = m.cellFaces[m.cellOffsets[cell]];
    s.tetPt = 1;
    s.face = -1;
    track(m, s, pos - position(m, s), 0, ok);
    if (!ok || !onFace(s)) return;
    const Vec3 n = direction / std::sqrt(dotOF(direction, direction));
    // OpenFOAM redoes it from the cell the first track ended in.
    const Vec3 sv = pos - m.cellCentres[s.cell];
    const Vec3 sN = dotOF(sv, n) * n;
    const Vec3 sT = sv - sN;
    s.y = Bary{1, 0, 0, 0};
    s.tetFace = m.cellFaces[m.cellOffsets[s.cell]];
    s.tetPt = 1;
    s.face = -1;
    track(m, s, sT, 0, ok);
    if (ok) track(m, s, sN, 0, ok);
}

// OpenFOAM's pointHit as the v2412 AMI crossing uses it.
struct AmiHit {
    bool hit = false, eligible = false;
    Vec3 pt{0, 0, 0};
    scalar dist = scalar(1e300);  // GREAT
};

VELA_HD inline scalar amiMag(const Vec3& v) { return std::sqrt(dotOF(v, v)); }

// triangle::nearestPointClassify (Ericson): hit when the nearest point is
// inside the triangle; the misses are eligible.
VELA_HD inline AmiHit triNearestOF(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p) {
    const scalar rootVSmall = scalar(1e-150);
    AmiHit r;
    auto miss = [&](const Vec3& x) {
        r.hit = false;
        r.eligible = true;
        r.pt = x;
        r.dist = amiMag(x - p);
        return r;
    };
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = dotOF(ab, ap), d2 = dotOF(ac, ap);
    if (d1 <= 0 && d2 <= 0) return miss(a);
    const Vec3 bp = p - b;
    const scalar d3 = dotOF(ab, bp), d4 = dotOF(ac, bp);
    if (d3 >= 0 && d4 <= d3) return miss(b);
    const scalar vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) {
        if ((d1 - d3) < rootVSmall) return miss(a);
        const scalar v = d1 / (d1 - d3);
        return miss(a + v * ab);
    }
    const Vec3 cp = p - c;
    const scalar d5 = dotOF(ab, cp), d6 = dotOF(ac, cp);
    if (d6 >= 0 && d5 <= d6) return miss(c);
    const scalar vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) {
        if ((d2 - d6) < rootVSmall) return miss(a);
        const scalar w = d2 / (d2 - d6);
        return miss(a + w * ac);
    }
    const scalar va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
        if (((d4 - d3) + (d5 - d6)) < rootVSmall) return miss(b);
        const scalar w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return miss(b + w * (c - b));
    }
    if ((va + vb + vc) < rootVSmall) {
        r.hit = true;
        r.pt = (a + b + c) / scalar(3);
        r.dist = amiMag(r.pt - p);
        return r;
    }
    const scalar denom = scalar(1.0) / (va + vb + vc);
    const scalar v = vb * denom, w = vc * denom;
    r.hit = true;
    r.pt = a + ab * v + ac * w;
    r.dist = amiMag(r.pt - p);
    return r;
}

// triangle::ray, algorithm VISIBLE: the intersection from the fast
// FULL_RAY routine (tolerance 0), a hit only if the ray runs against the
// triangle's normal; a miss gets the nearest point and the distance to the
// plane intersection.
VELA_HD inline AmiHit triRayVisibleOF(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p, const Vec3& q) {
    AmiHit r;
    r.pt = p;
    const Vec3 E0 = b - a, E1 = c - a;
    const Vec3 n = scalar(0.5) * crossOF(E0, E1);
    const scalar area = amiMag(n);
    if (area < scalar(1e-300)) {
        r.eligible = false;
        r.pt = a;
        r.dist = amiMag(a - p);
        return r;
    }
    const Vec3 q1 = q / amiMag(q);
    bool hit = false;
    Vec3 pInter;
    {
        const Vec3 pv = crossOF(q1, E1);
        const scalar det = dotOF(E0, pv);
        if (!(det > -scalar(1e-150) && det < scalar(1e-150))) {
            const scalar invDet = scalar(1.0) / det;
            const Vec3 tv = p - a;
            const scalar u = dotOF(tv, pv) * invDet;
            if (!(u < 0 || u > scalar(1.0))) {
                const Vec3 qv = crossOF(tv, E0);
                const scalar v = dotOF(q1, qv) * invDet;
                if (!(v < 0 || u + v > scalar(1.0))) {
                    hit = true;
                    pInter = a + u * E0 + v * E1;
                }
            }
        }
        if (!hit) pInter = p + dotOF(q1, a - p) * q1;
    }
    const scalar dist = dotOF(q1, pInter - p);
    const bool eligible = dotOF(q1, n) < -scalar(1e-300);
    if (hit && eligible) {
        r.hit = true;
        r.pt = pInter;
        r.dist = dist;
    } else {
        r.hit = false;
        r.eligible = eligible;
        r.pt = triNearestOF(a, b, c, p).pt;
        r.dist = amiMag(pInter - p);
    }
    return r;
}

// face::ray (VISIBLE) on the current points: the triangles about the
// points' average; nearest hit, else the eligible miss whose plane point
// is nearest (measured along the unnormalised direction n, as OpenFOAM).
VELA_HD inline AmiHit faceRayOF(const TrackMeshView& m, label face, const Vec3& p, const Vec3& n) {
    const label* f = m.faceVertices + m.faceOffsets[face];
    const label np = m.faceOffsets[face + 1] - m.faceOffsets[face];
    if (np == 3) return triRayVisibleOF(m.points[f[0]], m.points[f[1]], m.points[f[2]], p, n);
    Vec3 ctr{0, 0, 0};
    for (label k = 0; k < np; ++k) ctr = ctr + m.points[f[k]];
    ctr = ctr / scalar(np);
    scalar nearestHitDist = scalar(1e300), nearestMissDist = scalar(1e300);
    bool eligible = false;
    AmiHit nearest;
    nearest.pt = p;
    for (label k = 0; k < np; ++k) {
        const Vec3& next = m.points[f[(k + 1) % np]];
        const AmiHit cur = triRayVisibleOF(m.points[f[k]], next, ctr, p, n);
        if (cur.hit) {
            if (std::abs(cur.dist) < std::abs(nearestHitDist)) {
                nearestHitDist = cur.dist;
                nearest.hit = true;
                nearest.eligible = false;
                nearest.pt = cur.pt;
            }
        } else if (!nearest.hit && cur.eligible) {
            eligible = true;
            const scalar missDist = amiMag(cur.pt - (p + cur.dist * n));
            if (missDist < nearestMissDist) {
                nearestMissDist = missDist;
                nearest.dist = cur.dist;
                nearest.pt = cur.pt;
            }
        }
    }
    if (nearest.hit) {
        nearest.dist = nearestHitDist;
    } else {
        nearest.eligible = eligible;
    }
    return nearest;
}

// face::nearestPoint on the current points: the triangles about
// face::centre (area-weighted).
VELA_HD inline AmiHit faceNearestOF(const TrackMeshView& m, label face, const Vec3& p) {
    const label* f = m.faceVertices + m.faceOffsets[face];
    const label np = m.faceOffsets[face + 1] - m.faceOffsets[face];
    if (np == 3) return triNearestOF(m.points[f[0]], m.points[f[1]], m.points[f[2]], p);
    Vec3 cp{0, 0, 0};
    for (label k = 0; k < np; ++k) cp = cp + m.points[f[k]];
    cp = cp / scalar(np);
    scalar sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (label k = 0; k < np; ++k) {
        const Vec3& a = m.points[f[k]];
        const Vec3& b = m.points[f[(k + 1) % np]];
        const Vec3 ttc = a + b + cp;
        const scalar ta = amiMag(crossOF(a - cp, b - cp));
        sumA += ta;
        sumAc = sumAc + ta * ttc;
    }
    const Vec3 ctr = sumA > scalar(1e-300) ? sumAc / (scalar(3.0) * sumA) : cp;
    AmiHit nearest;
    nearest.pt = p;
    for (label k = 0; k < np; ++k) {
        const AmiHit cur = triNearestOF(m.points[f[k]], m.points[f[(k + 1) % np]], ctr, p);
        if (std::abs(cur.dist) < std::abs(nearest.dist)) {
            nearest.dist = cur.dist;
            nearest.hit = cur.hit;
            nearest.eligible = !cur.hit;
            nearest.pt = cur.pt;
        }
    }
    return nearest;
}

// v2412 cyclicAMIPolyPatch::pointFace (no transform): the first face of
// the AMI addressing the ray along `n` hits (p moved onto it); else, from
// the owner side (tgtPointFace) the face nearest p, from the other side
// (srcPointFace) the miss with the smallest ray distance. -1: none.
VELA_HD inline label amiPointFaceV2412(const TrackMeshView& m, label face, const Vec3& n, Vec3& p) {
    const label bf = face - m.nInternalFaces;
    const label k0 = m.amiCandOffsets[bf], k1 = m.amiCandOffsets[bf + 1];
    const bool owner = m.amiOwner[bf] != 0;
    AmiHit nearest;
    label nearestFace = -1;
    for (label k = k0; k < k1; ++k) {
        const label nf = m.amiCandFaces[k];
        const AmiHit ray = faceRayOF(m, nf, p, n);
        if (ray.hit) {
            p = ray.pt;
            return nf;
        }
        if (owner) {
            const AmiHit near = faceNearestOF(m, nf, p);
            if (near.dist < nearest.dist) nearest = near, nearestFace = nf;
        } else if (ray.dist < nearest.dist) {
            nearest = ray;
            nearestFace = nf;
        }
    }
    if (nearest.hit || nearest.eligible) {
        p = nearest.pt;
        return nearestFace;
    }
    return -1;
}

// particle::hitCyclicAMIPatch (no transform): the particle moves to the
// receiving face's cell, located from that cell's centre to its position,
// and stays on a face so that the next track continues from it. Returns
// false if the patch face has no receiving face (the particle is lost).
// `displacement` (v2412): the displacement of the track that hit the face.
VELA_HD inline bool hitCyclicAMI(const TrackMeshView& m, TrackState& s, const Vec3& direction, bool& ok,
                                 const Vec3& displacement) {
    if (m.v2412 && m.amiCandOffsets) {
        // v2412: the receiving face from a ray along the displacement, the
        // particle moved onto it, advanced by the patch's fraction of the
        // displacement (that part of the step done untracked) and located.
        Vec3 pos = position(m, s);
        const scalar fraction = m.amiFraction[s.face - m.nInternalFaces];
        const label recv = amiPointFaceV2412(m, s.face, displacement, pos);
        if (recv < 0) return false;
        s.face = s.tetFace = recv;
        s.stepFraction += fraction;
        locateInCell(m, s, pos + fraction * displacement, displacement, m.owner[recv], ok);
        s.face = s.tetFace;
        return true;
    }
    const label recv = m.amiReceive[s.face - m.nInternalFaces];
    if (recv < 0) return false;
    const Vec3 pos = position(m, s);
    s.face = s.tetFace = recv;
    locateInCell(m, s, pos, direction, m.owner[recv], ok);
    s.face = s.tetFace;
    return true;
}

// particle::hitCyclicPatch: the particle moves to the receiving face of
// the neighbour patch and its owner cell. The barycentric coordinates are
// kept with the tet point counted the other way (faces either side of a
// coupled patch are numbered in opposite directions) and the triangle
// reflected; the change of triangle transforms the position. U is turned
// by the receiving patch's forwardT on a rotational couple (KinematicParcel
// ::transformProperties; a separation leaves U as it is).
VELA_HD inline void hitCyclic(const TrackMeshView& m, TrackState& s, Vec3& U) {
    const label bf = s.face - m.nInternalFaces;
    const label recv = m.cycReceive[bf];
    s.face = s.tetFace = recv;
    s.cell = m.owner[recv];
    const label nPts = m.faceOffsets[recv + 1] - m.faceOffsets[recv];
    s.tetPt = nPts - 1 - s.tetPt;
    const scalar c = s.y.c;
    s.y.c = s.y.d;
    s.y.d = c;
    const label t = m.cycTransform[bf];
    if (t >= 0) {
        const Tensor& T = m.cycT[t];
        U = Vec3{T.xx * U.x + T.xy * U.y + T.xz * U.z, T.yx * U.x + T.yy * U.y + T.yz * U.z,
                 T.zx * U.x + T.zy * U.y + T.zz * U.z};
    }
}

// tracking::faceNormalAndDisplacement: the motion over the rest of the
// step of the face point at the particle's position (zero on a static mesh
// or at the end of the step).
VELA_HD inline Vec3 faceDisplacement(const TrackMeshView& m, const TrackState& s) {
    if (!m.moving || s.stepFraction == scalar(1)) return Vec3{};
    Vec3 g0[4], g1[4];
    movingTetGeometry(m, s, 1, g0, g1);
    Vec3 d = s.y.b * g1[1] + s.y.c * g1[2];
    return d + s.y.d * g1[3];
}

// OpenFOAM 13 triangle::ray (algorithm visible, direction vector) from p
// along q: true on a hit, with the point and the signed distance.
VELA_HD inline bool triRayVisible13(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p, const Vec3& q,
                                    Vec3& hitP, scalar& dist) {
    const scalar vSmall = std::numeric_limits<scalar>::min();
    const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
    const Vec3 E0 = b - a, E1 = c - a;
    const Vec3 n = scalar(0.5) * crossOF(E0, E1);
    if (std::sqrt(dotOF(n, n)) < vSmall) return false;
    const scalar mq = std::sqrt(dotOF(q, q));
    const Vec3 q1{q.x / mq, q.y / mq, q.z / mq};
    // triangle::intersection, fullRay, tol 0
    const Vec3 pVec = crossOF(q1, E1);
    const scalar det = dotOF(E0, pVec);
    if (det > -rootVSmall && det < rootVSmall) return false;
    const scalar invDet = scalar(1.0) / det;
    const Vec3 tVec = p - a;
    const scalar u = dotOF(tVec, pVec) * invDet;
    if (u < 0 || u > scalar(1.0)) return false;
    const Vec3 qVec = crossOF(tVec, E0);
    const scalar v = dotOF(q1, qVec) * invDet;
    if (v < 0 || u + v > scalar(1.0)) return false;
    const Vec3 pInter = (a + u * E0) + v * E1;
    // visible: the ray must come at the triangle's front
    if (!(dotOF(q1, n) < -vSmall)) return false;
    hitP = pInter;
    dist = dotOF(q1, pInter - p);
    return true;
}

// OpenFOAM 13 face::ray (visible) of the polygon ps[0..n): the hit nearest
// p over the triangles (point i, point i+1, centre), centre the points'
// average.
VELA_HD inline bool faceRayVisible13(const Vec3* ps, label n, const Vec3& p, const Vec3& q, Vec3& hitP) {
    scalar d = 0;
    if (n == 3) return triRayVisible13(ps[0], ps[1], ps[2], p, q, hitP, d);
    Vec3 ctr = ps[0];
    for (label i = 1; i < n; ++i) ctr = ctr + ps[i];
    ctr = ctr / scalar(n);
    scalar nearest = scalar(1) / std::numeric_limits<scalar>::epsilon();
    bool hit = false;
    for (label i = 0; i < n; ++i) {
        Vec3 h;
        if (triRayVisible13(ps[i], ps[i + 1 < n ? i + 1 : 0], ctr, p, q, h, d)) {
            const scalar ad = d < 0 ? -d : d, an = nearest < 0 ? -nearest : nearest;
            if (ad < an) {
                nearest = d;
                hitP = h;
                hit = true;
            }
        }
    }
    return hit;
}

// OpenFOAM 13 tracking::locate (at step fraction 1, so in the current
// mesh) of pos from the centre of `cell`: the tet whose trial track from
// the centre ends inside it, else the track on from the tet that got
// furthest. s keeps its step fraction; returns false if pos is outside.
VELA_HD inline bool locate13(const TrackMeshView& mv, TrackState& s, const Vec3& pos, label cell, bool& ok) {
    TrackMeshView m = mv;
    m.moving = false;
    const scalar sf = s.stepFraction;
    const Vec3 disp = pos - m.cellCentres[cell];
    scalar minF = std::numeric_limits<scalar>::max();
    label minFace = -1, minTet = -1;
    for (label k = m.cellOffsets[cell]; k < m.cellOffsets[cell + 1]; ++k) {
        const label face = m.cellFaces[k];
        const label nf = m.faceOffsets[face + 1] - m.faceOffsets[face];
        for (label tp = 1; tp < nf - 1; ++tp) {
            s.cell = cell;
            s.y = Bary{1, 0, 0, 0};
            s.tetFace = face;
            s.tetPt = tp;
            s.face = -1;
            s.stepFraction = 0;
            int tetTri = -1;
            const scalar f = trackToTri(m, s, disp, 0, tetTri, ok);
            if (!ok) return false;
            if (tetTri == -1) {
                s.stepFraction = sf;
                return true;
            }
            if (f < minF) {
                minF = f;
                minFace = face;
                minTet = tp;
            }
        }
    }
    s.cell = cell;
    s.y = Bary{1, 0, 0, 0};
    s.tetFace = minFace;
    s.tetPt = minTet;
    s.face = -1;
    s.stepFraction = 0;
    track(m, s, disp, 0, ok);
    const bool inside = !onFace(s);
    s.face = -1;
    s.stepFraction = sf;
    return inside;
}

// particle::hitNonConformalCyclicPatch (no transform): the ray from the
// particle along its displacement relative to the face's motion, onto the
// neighbour original-patch faces at the particle's step fraction. Returns
// 0 if no face is hit (the original patch's own condition then applies);
// 1 if the parcel crossed (located from the hit face's cell, left on a face
// so that the track goes on); 2 if the hit face is on another processor:
// the parcel is to be sent there (s.face: the face in the whole mesh,
// s.y.b, c, d: the position, prepareForNonConformalCyclicTransfer).
VELA_HD inline int hitNonConformal(const TrackMeshView& m, TrackState& s, const Vec3& displacement, scalar fraction,
                                   bool& ok) {
    const label b = s.face - m.nInternalFaces;
    const label k0 = m.nccOffsets[b], k1 = m.nccOffsets[b + 1];
    if (k0 == k1) return 0;
    const Vec3 sendPos = position(m, s);
    const Vec3 sendDisp = faceDisplacement(m, s);
    const Vec3 dir = displacement - fraction * sendDisp;
    const scalar f = s.stepFraction;
    constexpr label kMaxPoly = 64;
    Vec3 poly[kMaxPoly];
    for (label k = k0; k < k1; ++k) {
        const label t = m.nccTargets[k];
        const label v0 = m.nccTargetOffsets[t], n = m.nccTargetOffsets[t + 1] - v0;
        if (n > kMaxPoly) {
            ok = false;
            return 0;
        }
        for (label i = 0; i < n; ++i) {
            if (m.moving) {
                const Vec3 p0 = m.nccTargetOld[v0 + i], p1 = m.nccTargetNew[v0 + i];
                poly[i] = (scalar(1) - f) * p0 + f * p1;
            } else {
                poly[i] = m.nccTargetNew[v0 + i];
            }
        }
        Vec3 recvPos;
        if (!faceRayVisible13(poly, n, sendPos, dir, recvPos)) continue;
        const label cell = m.nccTargetCell[t];
        if (cell < 0) {
            s.face = m.nccTargetFace[t];
            s.y = Bary{scalar(1) - (recvPos.x + recvPos.y + recvPos.z), recvPos.x, recvPos.y, recvPos.z};
            return 2;
        }
        locate13(m, s, recvPos, cell, ok);
        s.face = s.tetFace;
        return 1;
    }
    return 0;
}

// OpenFOAM v2412 tracking on a static mesh. Unlike v1912, the
// displacement is not enlarged in negative-space tets, a tet face is hit
// only when its component is below -detA*SMALL, and the part of the
// track that goes backwards is counted (particle::behind_, nBehind_):
// after 10 such tet tracks in a row the particle ends its step.
struct Behind2412 {
    scalar behind = 0;
    label nBehind = 0;
};
constexpr label kMaxNBehind2412 = 10;

VELA_HD inline scalar trackToStationaryTri2412(const TrackMeshView& m, TrackState& s, const Vec3& x1, scalar fraction,
                                               int& tetTri, Behind2412& bh) {
    const Bary y0 = s.y;
    Vec3 A_a, A_b, A_c, A_d;
    tetGeometry(m, s, A_a, A_b, A_c, A_d);
    const Vec3 ab = A_b - A_a;
    const Vec3 ac = A_c - A_a;
    const Vec3 ad = A_d - A_a;
    const Vec3 bc = A_c - A_b;
    const Vec3 bd = A_d - A_b;
    const scalar detA = dotOF(ab, crossOF(ac, ad));
    const Vec3 Ta = crossOF(bd, bc), Tb = crossOF(ac, ad), Tc = crossOF(ad, ab), Td = crossOF(ab, ac);
    Bary Tx1;
    Tx1.a = dotOF(x1, Ta);
    Tx1.b = dotOF(x1, Tb);
    Tx1.c = dotOF(x1, Tc);
    Tx1.d = dotOF(x1, Td);
    int iH = -1;
    scalar muH = detA <= 0 ? kTrackVGreat : scalar(1) / detA;
    for (int i = 0; i < 4; ++i) {
        const scalar t = Tx1[i];
        if (t < -detA * kTrackSmall) {
            const scalar mu = -y0[i] / t;
            if (0 <= mu && mu < muH) {
                iH = i;
                muH = mu;
            }
        }
    }
    Bary yH;
    yH.a = y0.a + muH * Tx1.a;
    yH.b = y0.b + muH * Tx1.b;
    yH.c = y0.c + muH * Tx1.c;
    yH.d = y0.d + muH * Tx1.d;
    for (int i = 0; i < 4; ++i) {
        const scalar v = yH[i];
        yH.set(i, i == iH ? scalar(0) : (v > 0 ? v : scalar(0)));
    }
    if (iH == -1) {
        scalar sum = yH.a;
        sum += yH.b;
        sum += yH.c;
        sum += yH.d;
        yH.a /= sum;
        yH.b /= sum;
        yH.c /= sum;
        yH.d /= sum;
    }
    s.y = yH;
    tetTri = iH;
    s.stepFraction += fraction * muH * detA;
    if (detA <= 0 || bh.nBehind > 0) {
        bh.behind += muH * detA * std::sqrt(dotOF(x1, x1));
        if (bh.behind > 0) {
            bh.behind = 0;
            bh.nBehind = 0;
        } else {
            ++bh.nBehind;
        }
    }
    return iH != -1 ? scalar(1) - muH * detA : scalar(0);
}

// v2412 particle::trackToFace. `stuck`: set when the particle stopped
// after kMaxNBehind2412 backward tracks (OpenFOAM warns "got stuck").
VELA_HD inline scalar trackToFace2412(const TrackMeshView& m, TrackState& s, const Vec3& displacement, scalar fraction,
                                      Behind2412& bh, bool& ok, bool* stuck = nullptr) {
    scalar f = 1;
    int tetTri = onFace(s) ? 0 : -1;
    s.face = -1;
    while (bh.nBehind < kMaxNBehind2412) {
        f *= trackToStationaryTri2412(m, s, f * displacement, f * fraction, tetTri, bh);
        if (tetTri == -1) return 0;
        if (tetTri == 0) {
            s.face = s.tetFace;
            return f;
        }
        if (!changeTet(m, s, tetTri)) {
            ok = false;
            return 0;
        }
    }
    if (stuck) *stuck = true;
    s.stepFraction += f * fraction;
    bh.behind = 0;
    bh.nBehind = 0;
    return 0;
}

// v2412 particle::track.
VELA_HD inline scalar track2412(const TrackMeshView& m, TrackState& s, const Vec3& displacement, scalar fraction,
                                Behind2412& bh, bool& ok) {
    scalar f = trackToFace2412(m, s, displacement, fraction, bh, ok);
    for (int iter = 0; ok && onInternalFace(m, s) && iter < 1000000; ++iter) {
        changeCell(m, s);
        f *= trackToFace2412(m, s, f * displacement, f * fraction, bh, ok);
    }
    return f;
}

// v2412 particle::locate in a known cell: from the cell centre (plus
// VSMALL in each direction) every tet of the cell is tried in face order;
// the first one that holds the position is taken, else the track
// continues in the tet that got furthest. Returns false if that track
// ends on a boundary face.
VELA_HD inline bool locate2412(const TrackMeshView& m, TrackState& s, const Vec3& pos, label cell, Behind2412& bh,
                               bool& ok) {
    s.cell = cell;
    const Vec3 cc = m.cellCentres[cell];
    const scalar vs = scalar(1e-300);
    const Vec3 disp{(pos.x - cc.x) + vs, (pos.y - cc.y) + vs, (pos.z - cc.z) + vs};
    scalar minF = kTrackVGreat;
    label minFace = -1, minPt = -1;
    for (label k = m.cellOffsets[cell]; k < m.cellOffsets[cell + 1]; ++k) {
        const label fi = m.cellFaces[k];
        const label nfp = m.faceOffsets[fi + 1] - m.faceOffsets[fi];
        for (label tp = 1; tp < nfp - 1; ++tp) {
            s.y = Bary{1, 0, 0, 0};
            s.tetFace = fi;
            s.tetPt = tp;
            s.face = -1;
            int tetTri = -1;
            const scalar f = trackToStationaryTri2412(m, s, disp, 0, tetTri, bh);
            if (tetTri == -1) return true;
            if (f < minF) {
                minF = f;
                minFace = fi;
                minPt = tp;
            }
        }
    }
    s.y = Bary{1, 0, 0, 0};
    s.tetFace = minFace;
    s.tetPt = minPt;
    s.face = -1;
    track2412(m, s, disp, 0, bh, ok);
    return !onFace(s);
}

}  // namespace vela::lagrangian
