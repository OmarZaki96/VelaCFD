// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The overlap volume of two polyhedral cells, as the cellVolumeWeight
// overset stencil computes it (OpenFOAM's meshToMesh cellVolumeWeight
// method: each cell cut into tets around its centre, one tet per face
// triangle fanned from the face's first point; tet-tet overlap by clipping
// with the four planes of the other tet, the pieces split in OpenFOAM's
// tetrahedron::slice decomposition so that the volumes add up in its order).
//
// Written once for the host and the device (VELA_HD). The file that
// launches it on the device is compiled with --fmad=false, so device and
// host sums agree to the bit (only +, -, *, / and sqrt, all IEEE).

#pragma once

#include <array>
#include <cmath>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::overset::kernels {

constexpr scalar kGreat = 1e15;
constexpr double kRootVSmall = 1e-150;
// Pieces of a tet while it is clipped by one plane (OpenFOAM uses a fixed
// list of 200 too).
constexpr int kMaxTets = 200;

VELA_HD inline scalar minOf(scalar a, scalar b) { return b < a ? b : a; }  // std::min
VELA_HD inline scalar maxOf(scalar a, scalar b) { return a < b ? b : a; }  // std::max

struct Box {
    Vec3 min{kGreat, kGreat, kGreat};
    Vec3 max{-kGreat, -kGreat, -kGreat};
    VELA_HD void add(const Vec3& p) {
        min = Vec3{minOf(min.x, p.x), minOf(min.y, p.y), minOf(min.z, p.z)};
        max = Vec3{maxOf(max.x, p.x), maxOf(max.y, p.y), maxOf(max.z, p.z)};
    }
    VELA_HD bool overlaps(const Box& b) const {
        return b.max.x >= min.x && b.min.x <= max.x && b.max.y >= min.y && b.min.y <= max.y && b.max.z >= min.z &&
               b.min.z <= max.z;
    }
    VELA_HD bool contains(const Vec3& p) const {
        return p.x >= min.x && p.x <= max.x && p.y >= min.y && p.y <= max.y && p.z >= min.z && p.z <= max.z;
    }
};

struct Tet {
    Vec3 p[4];
    VELA_HD const Vec3& operator[](int i) const { return p[i]; }
};
struct Tri {
    Vec3 p[3];
};

VELA_HD inline scalar tetVolume(const Tet& t) {
    return (1.0 / 6.0) * dot(cross(t[1] - t[0], t[2] - t[0]), t[3] - t[0]);
}

// Face i of a tet (OpenFOAM's tetrahedron::tri order).
VELA_HD inline Tri tetFace(const Tet& t, int i) {
    switch (i) {
        case 0:
            return Tri{{t[1], t[2], t[3]}};
        case 1:
            return Tri{{t[0], t[3], t[2]}};
        case 2:
            return Tri{{t[0], t[1], t[3]}};
        default:
            return Tri{{t[0], t[2], t[1]}};
    }
}

VELA_HD inline Vec3 triAreaNormal(const Tri& f) { return scalar(0.5) * cross(f.p[1] - f.p[0], f.p[2] - f.p[0]); }

struct Plane {
    Vec3 origin, normal;
    VELA_HD scalar distance(const Vec3& p) const { return dot(p - origin, normal); }
};

// Storage of kMaxTets tets outside the list (a thread's scratch on the
// device: too large for a kernel's stack).
struct TetList {
    Tet* tets = nullptr;
    int n = 0;
    bool overflow = false;
    VELA_HD void push(const Tet& t) {
        if (n >= kMaxTets) {
            overflow = true;
            return;
        }
        tets[n++] = t;
    }
};

// Where edge (a, b) crosses the plane.
VELA_HD inline Vec3 crossing(const scalar* d, const Tet& t, int a, int b) {
    return (d[b] * t[a] - d[a] * t[b]) / (-d[a] + d[b]);
}

// The three tets of a prism (p0 p1 p2 bottom, p3 p4 p5 top).
template <class Op>
VELA_HD void prismTets(const Vec3& p0, const Vec3& p1, const Vec3& p2, const Vec3& p3, const Vec3& p4, const Vec3& p5,
                       Op& op) {
    op(Tet{{p1, p3, p2, p0}});
    op(Tet{{p1, p2, p3, p4}});
    op(Tet{{p4, p2, p3, p5}});
}

template <class LoneOp, class PrismOp>
VELA_HD void sliceLone(const scalar* d, const Tet& t, int i0, LoneOp& loneOp, PrismOp& prismOp) {
    const int i1 = (i0 + 1) % 4, i2 = (i1 + 1) % 4, i3 = (i2 + 1) % 4;
    const Vec3 p01 = crossing(d, t, i0, i1), p02 = crossing(d, t, i0, i2), p03 = crossing(d, t, i0, i3);
    if (i0 == 0 || i0 == 2) {
        loneOp(Tet{{t[i0], p01, p02, p03}});
        prismTets(t[i1], t[i3], t[i2], p01, p03, p02, prismOp);
    } else {
        loneOp(Tet{{p01, p02, p03, t[i0]}});
        prismTets(t[i3], t[i1], t[i2], p03, p01, p02, prismOp);
    }
}

// Splits a tet by a plane into tets on its positive side (above) and the
// rest (below), in OpenFOAM's decomposition.
template <class Above, class Below>
VELA_HD void slice(const Plane& pl, const Tet& t, Above& above, Below& below) {
    scalar d[4];
    int nPos = 0;
    for (int i = 0; i < 4; ++i) {
        d[i] = pl.distance(t[i]);
        if (d[i] > 0) ++nPos;
    }
    if (nPos == 4) {
        above(t);
    } else if (nPos == 0) {
        below(t);
    } else if (nPos == 3) {
        int i0 = 0;
        while (d[i0] > 0) ++i0;
        sliceLone(d, t, i0, below, above);
    } else if (nPos == 1) {
        int i0 = 0;
        while (!(d[i0] > 0)) ++i0;
        sliceLone(d, t, i0, above, below);
    } else {
        int a = -1, b = -1;
        for (int i = 0; i < 4; ++i) {
            if (d[i] > 0) {
                if (a < 0)
                    a = i;
                else
                    b = i;
            }
        }
        // Positive edge (a, b): the above and below prisms.
        if (a == 0 && b == 1) {
            const Vec3 p02 = crossing(d, t, 0, 2), p03 = crossing(d, t, 0, 3), p12 = crossing(d, t, 1, 2),
                       p13 = crossing(d, t, 1, 3);
            prismTets(t[0], p02, p03, t[1], p12, p13, above);
            prismTets(t[2], p02, p12, t[3], p03, p13, below);
        } else if (a == 1 && b == 2) {
            const Vec3 p01 = crossing(d, t, 0, 1), p13 = crossing(d, t, 1, 3), p02 = crossing(d, t, 0, 2),
                       p23 = crossing(d, t, 2, 3);
            prismTets(t[1], p01, p13, t[2], p02, p23, above);
            prismTets(t[3], p23, p13, t[0], p02, p01, below);
        } else if (a == 0 && b == 2) {
            const Vec3 p01 = crossing(d, t, 0, 1), p03 = crossing(d, t, 0, 3), p12 = crossing(d, t, 1, 2),
                       p23 = crossing(d, t, 2, 3);
            prismTets(t[2], p12, p23, t[0], p01, p03, above);
            prismTets(t[1], p12, p01, t[3], p23, p03, below);
        } else if (a == 0 && b == 3) {
            const Vec3 p01 = crossing(d, t, 0, 1), p02 = crossing(d, t, 0, 2), p13 = crossing(d, t, 1, 3),
                       p23 = crossing(d, t, 2, 3);
            prismTets(t[3], p23, p13, t[0], p02, p01, above);
            prismTets(t[2], p23, p02, t[1], p13, p01, below);
        } else if (a == 1 && b == 3) {
            const Vec3 p01 = crossing(d, t, 0, 1), p12 = crossing(d, t, 1, 2), p03 = crossing(d, t, 0, 3),
                       p23 = crossing(d, t, 2, 3);
            prismTets(t[1], p12, p01, t[3], p23, p03, above);
            prismTets(t[2], p12, p23, t[0], p01, p03, below);
        } else {  // (2, 3)
            const Vec3 p02 = crossing(d, t, 0, 2), p12 = crossing(d, t, 1, 2), p03 = crossing(d, t, 0, 3),
                       p13 = crossing(d, t, 1, 3);
            prismTets(t[2], p02, p12, t[3], p03, p13, above);
            prismTets(t[0], p02, p03, t[1], p12, p13, below);
        }
    }
}

struct Store {
    TetList* list;
    VELA_HD void operator()(const Tet& t) { list->push(t); }
};
struct Discard {
    VELA_HD void operator()(const Tet&) {}
};
struct SumVolume {
    scalar vol = 0;
    VELA_HD void operator()(const Tet& t) { vol += tetVolume(t); }
};

// Adds the volume of tet A inside tet B to sum. l1, l2: scratch lists.
// Returns false if a list overflowed (the sum is then incomplete).
VELA_HD inline bool tetTetOverlap(const Tet& A, const Tet& B, SumVolume& sum, TetList& l1, TetList& l2) {
    Vec3 nb[4];
    scalar nb2[4];
    for (int i = 0; i < 4; ++i) {
        const Vec3 a = -triAreaNormal(tetFace(A, i));
        if (magSqr(a) < kRootVSmall) return true;
    }
    for (int i = 0; i < 4; ++i) {
        nb[i] = -triAreaNormal(tetFace(B, i));
        nb2[i] = magSqr(nb[i]);
        if (nb2[i] < kRootVSmall) return true;
    }
    auto plane = [&](int i) { return Plane{tetFace(B, i).p[0], nb[i] / std::sqrt(nb2[i])}; };
    Discard out;
    l1.n = 0;
    l1.overflow = false;
    l2.overflow = false;
    {
        Store st{&l1};
        slice(plane(0), A, st, out);
        if (l1.n == 0) return true;
    }
    l2.n = 0;
    {
        Store st{&l2};
        const Plane p = plane(1);
        for (int i = 0; i < l1.n; ++i) slice(p, l1.tets[i], st, out);
        if (l2.overflow) return false;
        if (l2.n == 0) return true;
    }
    l1.n = 0;
    {
        Store st{&l1};
        const Plane p = plane(2);
        for (int i = 0; i < l2.n; ++i) slice(p, l2.tets[i], st, out);
        if (l1.overflow) return false;
        if (l1.n == 0) return true;
    }
    const Plane p = plane(3);
    for (int i = 0; i < l1.n; ++i) slice(p, l1.tets[i], sum, out);
    return true;
}

// A zone's cells as flat arrays (host or device pointers).
struct CellsView {
    const label* cellFaceOffsets;  // per cell, into cellFaces
    const label* cellFaces;
    const label* faceOffsets;  // per face, into faceVertices
    const label* faceVertices;
    const label* owner;
    const Vec3* points;
    const Vec3* cellCentres;
};

VELA_HD inline Box tetBox(const Tet& t) {
    Box b;
    for (int i = 0; i < 4; ++i) b.add(t[i]);
    return b;
}

VELA_HD inline Box cellBox(const CellsView& s, label c) {
    Box b;
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label f = s.cellFaces[k];
        for (label i = s.faceOffsets[f]; i < s.faceOffsets[f + 1]; ++i) b.add(s.points[s.faceVertices[i]]);
    }
    return b;
}

// Visits the tets of a cell (cell centre + fan of each face from its first
// point, turned to point out of the cell) with the bounding box of the
// pyramid of their face. f returns true to stop.
template <class F>
VELA_HD bool forCellTets(const CellsView& s, label c, F&& f) {
    const Vec3 cc = s.cellCentres[c];
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label face = s.cellFaces[k];
        const label* fv = s.faceVertices + s.faceOffsets[face];
        const label n = s.faceOffsets[face + 1] - s.faceOffsets[face];
        Box pyr;
        pyr.add(cc);
        for (label i = 0; i < n; ++i) pyr.add(s.points[fv[i]]);
        const bool own = s.owner[face] == c;
        for (label tp = 1; tp < n - 1; ++tp) {
            label i0 = tp % n, i1 = (i0 + 1) % n;
            if (!own) {
                const label sw = i0;
                i0 = i1;
                i1 = sw;
            }
            const Tet t{{cc, s.points[fv[0]], s.points[fv[i0]], s.points[fv[i1]]}};
            if (f(pyr, t, k)) return true;
        }
    }
    return false;
}

struct Overlap {
    scalar vol = 0;         // the overlap volume
    scalar maxPartial = 0;  // the largest running sum at a threshold test
    bool exceeded = false;  // the sum passed the threshold (stopped there)
    bool overflow = false;  // a clipping list overflowed: not computed
};

// Overlap volume of cell a (of A) and cell b (of B); with a threshold >= 0,
// stops as soon as the sum exceeds it. maxPartial (always kept): the
// largest of the running sums at the points where a threshold is tested,
// so that one full evaluation answers both the thresholded test and the
// volume exactly.
VELA_HD inline Overlap cellOverlap(const CellsView& A, label a, const CellsView& B, label b, scalar threshold,
                                   TetList& l1, TetList& l2) {
    const Box bbB = cellBox(B, b);
    SumVolume sum;
    Overlap r;
    // Pyramid boxes of the faces of a: skip faces whose pyramid misses b.
    label skipFace = -1;
    Box pyrA;
    label pyrFace = -1;
    forCellTets(A, a, [&](const Box& pa, const Tet& ta, label kA) {
        if (kA != pyrFace) {
            pyrFace = kA;
            pyrA = pa;
            skipFace = pa.overlaps(bbB) ? -1 : kA;
        }
        if (skipFace == kA) return false;
        const Box tab = tetBox(ta);
        return forCellTets(B, b, [&](const Box& pb, const Tet& tb, label) {
            if (!pb.overlaps(pyrA)) return false;
            if (!tetBox(tb).overlaps(tab)) return false;
            if (!tetTetOverlap(ta, tb, sum, l1, l2)) {
                r.overflow = true;
                return true;
            }
            r.maxPartial = maxOf(r.maxPartial, sum.vol);
            if (threshold >= 0 && sum.vol > threshold) {
                r.exceeded = true;
                return true;
            }
            return false;
        });
    });
    r.vol = sum.vol;
    return r;
}

}  // namespace vela::overset::kernels
