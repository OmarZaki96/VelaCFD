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

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::lagrangian {

constexpr scalar kTrackSmall = scalar(1e-15);   // OpenFOAM SMALL
constexpr scalar kTrackVGreat = scalar(1e300);  // OpenFOAM VGREAT
constexpr scalar kTrackRootVSmall = scalar(1e-150);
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
};

// Particle position state: barycentric coordinates in the tet (cell,
// tetFace, tetPt), the face it is on (-1: none) and the fraction of the
// step done.
struct TrackState {
    Bary y;
    label cell = -1, tetFace = -1, tetPt = -1, face = -1;
    scalar stepFraction = 0;
};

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

VELA_HD inline void tetGeometry(const TrackMeshView& m, const TrackState& s, Vec3& centre, Vec3& base, Vec3& v1,
                                Vec3& v2) {
    label tri[3];
    faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
    centre = m.cellCentres[s.cell];
    base = m.points[tri[0]];
    v1 = m.points[tri[1]];
    v2 = m.points[tri[2]];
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
VELA_HD inline scalar trackToTri(const TrackMeshView& m, TrackState& s, const Vec3& x1, scalar fraction, int& tetTri) {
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
    const scalar fac = detA >= 0 ? scalar(1) : kNegativeSpaceDisplacementFactor;
    const Vec3 fx1 = fac * x1;
    Bary Tx1;
    Tx1.a = dotOF(fx1, Ta);
    Tx1.b = dotOF(fx1, Tb);
    Tx1.c = dotOF(fx1, Tc);
    Tx1.d = dotOF(fx1, Td);
    int iH = -1;
    scalar muH = (std::isnormal(detA) && detA <= 0) ? kTrackVGreat : scalar(1) / detA;
    for (int i = 0; i < 4; ++i) {
        const scalar t = Tx1[i];
        if (std::isnormal(t) && t < 0) {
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
    return iH != -1 ? scalar(1) - muH * detA : scalar(0);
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
        f *= trackToTri(m, s, f * displacement, f * fraction, tetTri);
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

}  // namespace vela::lagrangian
