// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cellVolumeWeight overset stencil (the algorithm of OpenFOAM v1912's
// cellCellStencils::cellVolumeWeight, re-implemented for serial meshes).
//
// Each zone is cut out as its own mesh (as OpenFOAM's fvMeshSubset does:
// internal faces in mesh order, then the patch faces, then the faces exposed
// to other zones, turned to point out of the zone). For every pair of zones
// the overlap volume of every pair of overlapping cells is computed (as
// meshToMesh with the cellVolumeWeight method: cells cut into tets around
// the cell centre, tet-tet overlap by clipping with the four planes of the
// other tet, overlapping cells found by an advancing front from a seed).
//
//  1. Cells next to an overset patch are OVERSET, cells next to another
//     non-constraint patch PATCH, the rest OTHER.
//  2. A cell overlapping a PATCH cell of another zone becomes a hole; a cell
//     whose overlapping cells of another zone are all OTHER takes them as
//     its donors (the zone nearest in zone number wins, ties to the higher
//     zone), weighted by overlap volume.
//  3. OVERSET cells are interpolated if their donors cover more than 1e-6 of
//     their volume, holes otherwise. Cells that were holes at the last
//     update and are calculated now are interpolated (holes without donors).
//  4. Flood fill: regions bounded by holes that reach no wall-like patch
//     (not even through the donors of their overset cells) become holes.
//  5. Front walk: cells next to holes and overset patches are interpolated.
//  6. Weights normalised to sum 1.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>

#include "vela/core/host_parallel.hpp"
#include "vela/mesh/overset.hpp"

namespace vela::overset {

namespace {

constexpr scalar kGreat = 1e15;
constexpr double kOfSmall = 1e-15;
constexpr double kOfVSmall = 1e-300;
constexpr double kRootVSmall = 1e-150;
constexpr scalar kMapTolerance = 1e-6;      // meshToMeshMethod::tolerance_
constexpr scalar kOverlapTolerance = 1e-6;  // cellVolumeWeight::overlapTolerance_

enum PatchType : label { kOther = 0, kPatchCell = 1, kOversetCell = 2 };

struct Box {
    Vec3 min{kGreat, kGreat, kGreat};
    Vec3 max{-kGreat, -kGreat, -kGreat};
    void add(const Vec3& p) {
        min = Vec3{std::min(min.x, p.x), std::min(min.y, p.y), std::min(min.z, p.z)};
        max = Vec3{std::max(max.x, p.x), std::max(max.y, p.y), std::max(max.z, p.z)};
    }
    bool overlaps(const Box& b) const {
        return b.max.x >= min.x && b.min.x <= max.x && b.max.y >= min.y && b.min.y <= max.y && b.max.z >= min.z &&
               b.min.z <= max.z;
    }
    bool contains(const Vec3& p) const {
        return p.x >= min.x && p.x <= max.x && p.y >= min.y && p.y <= max.y && p.z >= min.z && p.z <= max.z;
    }
};

// One zone as a mesh of its own.
struct SubMesh {
    PolyMesh mesh;
    MeshGeometry geom;
    std::vector<label> cellMap;                     // sub cell -> mesh cell
    std::vector<label> cellFaceOffsets, cellFaces;  // cells(): the mesh cell's face order, sub face labels
    std::vector<label> cellCellOffsets, cellCells;  // cellCells(): by internal face, owner then neighbour
    std::vector<label> patchType;                   // PatchType per sub cell
    Box bounds;

    label nCells() const { return mesh.nCells; }
};

// Mesh cells(): owned faces in face order, then neighboured faces.
void meshCells(const PolyMesh& m, std::vector<label>& off, std::vector<label>& faces) {
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    off.assign(static_cast<std::size_t>(nc) + 1, 0);
    for (label f = 0; f < nf; ++f) ++off[static_cast<std::size_t>(m.owner[f]) + 1];
    for (label f = 0; f < ni; ++f) ++off[static_cast<std::size_t>(m.neighbour[f]) + 1];
    for (label c = 0; c < nc; ++c) off[c + 1] += off[c];
    faces.assign(static_cast<std::size_t>(off[nc]), -1);
    std::vector<label> fill(off.begin(), off.end() - 1);
    for (label f = 0; f < nf; ++f) faces[fill[m.owner[f]]++] = f;
    for (label f = 0; f < ni; ++f) faces[fill[m.neighbour[f]]++] = f;
}

SubMesh subset(const PolyMesh& m, const std::vector<label>& cellOff, const std::vector<label>& cellFaces,
               const std::vector<label>& zoneID, label z) {
    SubMesh s;
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    std::vector<label> local(static_cast<std::size_t>(nc), -1);
    for (label c = 0; c < nc; ++c) {
        if (zoneID[c] == z) {
            local[c] = static_cast<label>(s.cellMap.size());
            s.cellMap.push_back(c);
        }
    }
    const label n = static_cast<label>(s.cellMap.size());
    // Faces: kept internal, patch faces by patch, exposed internal faces.
    std::vector<label> faceMap;
    std::vector<char> flip;
    std::vector<label> subFace(static_cast<std::size_t>(nf), -1);
    for (label f = 0; f < ni; ++f) {
        if (local[m.owner[f]] >= 0 && local[m.neighbour[f]] >= 0) {
            subFace[f] = static_cast<label>(faceMap.size());
            faceMap.push_back(f);
            flip.push_back(0);
        }
    }
    const label nSubInternal = static_cast<label>(faceMap.size());
    PolyMesh& sm = s.mesh;
    for (const Patch& p : m.patches) {
        Patch sp;
        sp.name = p.name;
        sp.type = p.type;
        sp.start = static_cast<label>(faceMap.size());
        for (label f = p.start; f < p.start + p.size; ++f) {
            if (local[m.owner[f]] >= 0) {
                subFace[f] = static_cast<label>(faceMap.size());
                faceMap.push_back(f);
                flip.push_back(0);
            }
        }
        sp.size = static_cast<label>(faceMap.size()) - sp.start;
        sm.patches.push_back(sp);
    }
    {
        Patch sp;
        sp.name = "oldInternalFaces";
        sp.type = "empty";
        sp.start = static_cast<label>(faceMap.size());
        for (label f = 0; f < ni; ++f) {
            const bool io = local[m.owner[f]] >= 0, in = local[m.neighbour[f]] >= 0;
            if (io != in) {
                subFace[f] = static_cast<label>(faceMap.size());
                faceMap.push_back(f);
                flip.push_back(in ? 1 : 0);
            }
        }
        sp.size = static_cast<label>(faceMap.size()) - sp.start;
        sm.patches.push_back(sp);
    }
    // Points in mesh order.
    std::vector<label> pointMap(m.points.size(), -1);
    for (label f : faceMap) {
        const label* fv = m.face(f);
        for (label i = 0; i < m.faceSize(f); ++i) pointMap[fv[i]] = 0;
    }
    for (std::size_t p = 0; p < pointMap.size(); ++p) {
        if (pointMap[p] >= 0) {
            pointMap[p] = static_cast<label>(sm.points.size());
            sm.points.push_back(m.points[p]);
            s.bounds.add(m.points[p]);
        }
    }
    sm.faceOffsets.push_back(0);
    for (std::size_t k = 0; k < faceMap.size(); ++k) {
        const label f = faceMap[k];
        const label* fv = m.face(f);
        const label sz = m.faceSize(f);
        for (label i = 0; i < sz; ++i) {
            // A turned face keeps its first point and reverses the rest.
            const label src = flip[k] ? (sz - i) % sz : i;
            sm.faceVertices.push_back(pointMap[fv[src]]);
        }
        sm.faceOffsets.push_back(static_cast<label>(sm.faceVertices.size()));
        if (static_cast<label>(k) < nSubInternal) {
            sm.owner.push_back(local[m.owner[f]]);
            sm.neighbour.push_back(local[m.neighbour[f]]);
        } else {
            sm.owner.push_back(flip[k] ? local[m.neighbour[f]] : local[m.owner[f]]);
        }
    }
    sm.nCells = n;
    s.geom = computeGeometry(sm);
    // cells(): the mesh cell's faces, renumbered.
    s.cellFaceOffsets.push_back(0);
    for (label c : s.cellMap) {
        for (label k = cellOff[c]; k < cellOff[c + 1]; ++k) s.cellFaces.push_back(subFace[cellFaces[k]]);
        s.cellFaceOffsets.push_back(static_cast<label>(s.cellFaces.size()));
    }
    // cellCells().
    {
        std::vector<label> cnt(static_cast<std::size_t>(n) + 1, 0);
        for (label f = 0; f < nSubInternal; ++f) {
            ++cnt[static_cast<std::size_t>(sm.owner[f]) + 1];
            ++cnt[static_cast<std::size_t>(sm.neighbour[f]) + 1];
        }
        for (label c = 0; c < n; ++c) cnt[c + 1] += cnt[c];
        s.cellCellOffsets = cnt;
        s.cellCells.assign(static_cast<std::size_t>(cnt[n]), -1);
        std::vector<label> fill(cnt.begin(), cnt.end() - 1);
        for (label f = 0; f < nSubInternal; ++f) {
            s.cellCells[fill[sm.owner[f]]++] = sm.neighbour[f];
            s.cellCells[fill[sm.neighbour[f]]++] = sm.owner[f];
        }
    }
    // markPatchCells.
    s.patchType.assign(static_cast<std::size_t>(n), kOther);
    for (const Patch& p : sm.patches) {
        const bool ov = p.type == "overset";
        if (!ov && constraintPatchType(p.type)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            label& t = s.patchType[sm.owner[f]];
            if (ov) {
                t = kOversetCell;
            } else if (t != kOversetCell) {
                t = kPatchCell;
            }
        }
    }
    return s;
}

// ---- Tet-tet overlap volume ----------------------------------------------

using Tet = std::array<Vec3, 4>;

scalar tetVolume(const Tet& t) { return (1.0 / 6.0) * dot(cross(t[1] - t[0], t[2] - t[0]), t[3] - t[0]); }

// Face i of a tet (OpenFOAM's tetrahedron::tri order).
std::array<Vec3, 3> tetFace(const Tet& t, int i) {
    switch (i) {
        case 0:
            return {t[1], t[2], t[3]};
        case 1:
            return {t[0], t[3], t[2]};
        case 2:
            return {t[0], t[1], t[3]};
        default:
            return {t[0], t[2], t[1]};
    }
}

Vec3 triAreaNormal(const std::array<Vec3, 3>& f) { return scalar(0.5) * cross(f[1] - f[0], f[2] - f[0]); }

struct Plane {
    Vec3 origin, normal;
    scalar distance(const Vec3& p) const { return dot(p - origin, normal); }
};

constexpr int kMaxTets = 200;

struct TetList {
    std::array<Tet, kMaxTets> tets;
    int n = 0;
    void push(const Tet& t) {
        if (n >= kMaxTets) throw std::runtime_error("overset cellVolumeWeight: tet clipping overflow");
        tets[static_cast<std::size_t>(n++)] = t;
    }
};

// Where edge (a, b) crosses the plane.
Vec3 crossing(const std::array<scalar, 4>& d, const Tet& t, int a, int b) {
    return (d[b] * t[a] - d[a] * t[b]) / (-d[a] + d[b]);
}

// The three tets of a prism (p0 p1 p2 bottom, p3 p4 p5 top).
template <class Op>
void prismTets(const std::array<Vec3, 6>& p, Op& op) {
    op(Tet{p[1], p[3], p[2], p[0]});
    op(Tet{p[1], p[2], p[3], p[4]});
    op(Tet{p[4], p[2], p[3], p[5]});
}

// Splits a tet by a plane into tets on its positive side (above) and the
// rest (below), in OpenFOAM's decomposition (the volumes add up in its order).
template <class Above, class Below>
void slice(const Plane& pl, const Tet& t, Above& above, Below& below) {
    std::array<scalar, 4> d{};
    int nPos = 0;
    for (int i = 0; i < 4; ++i) {
        d[i] = pl.distance(t[i]);
        if (d[i] > 0) ++nPos;
    }
    auto lone = [&](int i0, auto& loneOp, auto& prismOp) {
        const int i1 = (i0 + 1) % 4, i2 = (i1 + 1) % 4, i3 = (i2 + 1) % 4;
        const Vec3 p01 = crossing(d, t, i0, i1), p02 = crossing(d, t, i0, i2), p03 = crossing(d, t, i0, i3);
        if (i0 == 0 || i0 == 2) {
            loneOp(Tet{t[i0], p01, p02, p03});
            prismTets({t[i1], t[i3], t[i2], p01, p03, p02}, prismOp);
        } else {
            loneOp(Tet{p01, p02, p03, t[i0]});
            prismTets({t[i3], t[i1], t[i2], p03, p01, p02}, prismOp);
        }
    };
    if (nPos == 4) {
        above(t);
    } else if (nPos == 0) {
        below(t);
    } else if (nPos == 3) {
        int i0 = 0;
        while (d[i0] > 0) ++i0;
        lone(i0, below, above);
    } else if (nPos == 1) {
        int i0 = 0;
        while (!(d[i0] > 0)) ++i0;
        lone(i0, above, below);
    } else {
        int a = -1, b = -1;
        for (int i = 0; i < 4; ++i) {
            if (d[i] > 0) (a < 0 ? a : b) = i;
        }
        auto x = [&](int i, int j) { return crossing(d, t, i, j); };
        // Positive edge (a, b): the above and below prisms.
        if (a == 0 && b == 1) {
            const Vec3 p02 = x(0, 2), p03 = x(0, 3), p12 = x(1, 2), p13 = x(1, 3);
            prismTets({t[0], p02, p03, t[1], p12, p13}, above);
            prismTets({t[2], p02, p12, t[3], p03, p13}, below);
        } else if (a == 1 && b == 2) {
            const Vec3 p01 = x(0, 1), p13 = x(1, 3), p02 = x(0, 2), p23 = x(2, 3);
            prismTets({t[1], p01, p13, t[2], p02, p23}, above);
            prismTets({t[3], p23, p13, t[0], p02, p01}, below);
        } else if (a == 0 && b == 2) {
            const Vec3 p01 = x(0, 1), p03 = x(0, 3), p12 = x(1, 2), p23 = x(2, 3);
            prismTets({t[2], p12, p23, t[0], p01, p03}, above);
            prismTets({t[1], p12, p01, t[3], p23, p03}, below);
        } else if (a == 0 && b == 3) {
            const Vec3 p01 = x(0, 1), p02 = x(0, 2), p13 = x(1, 3), p23 = x(2, 3);
            prismTets({t[3], p23, p13, t[0], p02, p01}, above);
            prismTets({t[2], p23, p02, t[1], p13, p01}, below);
        } else if (a == 1 && b == 3) {
            const Vec3 p01 = x(0, 1), p12 = x(1, 2), p03 = x(0, 3), p23 = x(2, 3);
            prismTets({t[1], p12, p01, t[3], p23, p03}, above);
            prismTets({t[2], p12, p23, t[0], p01, p03}, below);
        } else {  // (2, 3)
            const Vec3 p02 = x(0, 2), p12 = x(1, 2), p03 = x(0, 3), p13 = x(1, 3);
            prismTets({t[2], p02, p12, t[3], p03, p13}, above);
            prismTets({t[0], p02, p03, t[1], p12, p13}, below);
        }
    }
}

struct Store {
    TetList& list;
    void operator()(const Tet& t) { list.push(t); }
};
struct Discard {
    void operator()(const Tet&) {}
};
struct SumVolume {
    scalar vol = 0;
    void operator()(const Tet& t) { vol += tetVolume(t); }
};

// Adds the volume of tet A inside tet B to sum.
void tetTetOverlap(const Tet& A, const Tet& B, SumVolume& sum) {
    std::array<Vec3, 4> nb{};
    std::array<scalar, 4> nb2{};
    for (int i = 0; i < 4; ++i) {
        const Vec3 a = -triAreaNormal(tetFace(A, i));
        if (magSqr(a) < kRootVSmall) return;
    }
    for (int i = 0; i < 4; ++i) {
        nb[i] = -triAreaNormal(tetFace(B, i));
        nb2[i] = magSqr(nb[i]);
        if (nb2[i] < kRootVSmall) return;
    }
    auto plane = [&](int i) { return Plane{tetFace(B, i)[0], nb[i] / std::sqrt(nb2[i])}; };
    static thread_local TetList l1, l2;
    Discard out;
    l1.n = 0;
    {
        Store st{l1};
        slice(plane(0), A, st, out);
        if (l1.n == 0) return;
    }
    l2.n = 0;
    {
        Store st{l2};
        const Plane p = plane(1);
        for (int i = 0; i < l1.n; ++i) slice(p, l1.tets[i], st, out);
        if (l2.n == 0) return;
    }
    l1.n = 0;
    {
        Store st{l1};
        const Plane p = plane(2);
        for (int i = 0; i < l2.n; ++i) slice(p, l2.tets[i], st, out);
        if (l1.n == 0) return;
    }
    const Plane p = plane(3);
    for (int i = 0; i < l1.n; ++i) slice(p, l1.tets[i], sum, out);
}

Box tetBox(const Tet& t) {
    Box b;
    for (const Vec3& p : t) b.add(p);
    return b;
}

Box cellBox(const SubMesh& s, label c) {
    Box b;
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label f = s.cellFaces[k];
        const label* fv = s.mesh.face(f);
        for (label i = 0; i < s.mesh.faceSize(f); ++i) b.add(s.mesh.points[fv[i]]);
    }
    return b;
}

// Visits the tets of a cell (cell centre + fan of each face from its first
// point, turned to point out of the cell) with the bounding box of the
// pyramid of their face.
template <class F>
bool forCellTets(const SubMesh& s, label c, F&& f) {
    const Vec3 cc = s.geom.cellCentres[c];
    const PolyMesh& m = s.mesh;
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label face = s.cellFaces[k];
        const label* fv = m.face(face);
        const label n = m.faceSize(face);
        Box pyr;
        pyr.add(cc);
        for (label i = 0; i < n; ++i) pyr.add(m.points[fv[i]]);
        const bool own = m.owner[face] == c;
        for (label tp = 1; tp < n - 1; ++tp) {
            label i0 = tp % n, i1 = (i0 + 1) % n;
            if (!own) std::swap(i0, i1);
            const Tet t{cc, m.points[fv[0]], m.points[fv[i0]], m.points[fv[i1]]};
            if (f(pyr, t, k)) return true;
        }
    }
    return false;
}

// Overlap volume of cell a (of A) and cell b (of B); with a threshold,
// stops as soon as the sum exceeds it and returns true.
// maxPartial (without a threshold): the largest of the running sums at the
// points where a threshold would be tested, so that one full evaluation
// answers both the thresholded test and the volume exactly.
scalar overlap(const SubMesh& A, label a, const SubMesh& B, label b, scalar threshold, bool& exceeded,
               scalar* maxPartial = nullptr) {
    const Box bbB = cellBox(B, b);
    SumVolume sum;
    exceeded = false;
    // Pyramid boxes of the faces of a: skip faces whose pyramid misses b.
    label skipFace = -1;
    Box pyrA;
    label pyrFace = -1;
    const bool stop = forCellTets(A, a, [&](const Box& pa, const Tet& ta, label kA) {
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
            tetTetOverlap(ta, tb, sum);
            if (maxPartial) *maxPartial = std::max(*maxPartial, sum.vol);
            if (threshold >= 0 && sum.vol > threshold) {
                exceeded = true;
                return true;
            }
            return false;
        });
    });
    (void)stop;
    return sum.vol;
}

bool intersect(const SubMesh& src, label s, const SubMesh& tgt, label t) {
    bool ex = false;
    overlap(src, s, tgt, t, kMapTolerance * src.geom.cellVolumes[s], ex);
    return ex;
}

scalar interVol(const SubMesh& src, label s, const SubMesh& tgt, label t) {
    bool ex = false;
    return overlap(src, s, tgt, t, -1, ex);
}

// polyMesh::pointInCell (CELL_TETS).
bool outsidePlane(const Vec3& pt, const Vec3& base, Vec3 n) {
    n = n / (mag(n) + kOfVSmall);
    return dot(pt - base, n) > kOfSmall;
}

bool pointInCell(const SubMesh& s, label c, const Vec3& p) {
    const PolyMesh& m = s.mesh;
    const Vec3 a = s.geom.cellCentres[c];
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label f = s.cellFaces[k];
        const label* fv = m.face(f);
        const label n = m.faceSize(f);
        const bool own = m.owner[f] == c;
        for (label tp = 1; tp < n - 1; ++tp) {
            label i1 = tp % n, i2 = (i1 + 1) % n;
            if (!own) std::swap(i1, i2);
            const Vec3 b = m.points[fv[0]], cc = m.points[fv[i1]], d = m.points[fv[i2]];
            if (outsidePlane(p, b, triAreaNormal({b, cc, d}))) continue;
            if (outsidePlane(p, cc, triAreaNormal({a, d, cc}))) continue;
            if (outsidePlane(p, b, triAreaNormal({a, b, d}))) continue;
            if (outsidePlane(p, b, triAreaNormal({a, cc, b}))) continue;
            return true;
        }
    }
    return false;
}

// cell::points: the cell's points in order of first appearance.
std::vector<label> cellPoints(const SubMesh& s, label c) {
    std::vector<label> pts;
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label f = s.cellFaces[k];
        const label* fv = s.mesh.face(f);
        for (label i = 0; i < s.mesh.faceSize(f); ++i) {
            if (std::find(pts.begin(), pts.end(), fv[i]) == pts.end()) pts.push_back(fv[i]);
        }
    }
    return pts;
}

// The overlap of two zones (meshToMesh, cellVolumeWeight method, not
// normalised): for each cell of one, the overlapping cells of the other and
// the overlap volumes.
struct ZoneMap {
    std::vector<std::vector<label>> srcToTgt, tgtToSrc;
    std::vector<std::vector<scalar>> srcToTgtW, tgtToSrcW;
};

class Mapper {
public:
    Mapper(const SubMesh& src, const SubMesh& tgt) : src_(src), tgt_(tgt) {
        tgtBoxes_.reserve(static_cast<std::size_t>(tgt.nCells()));
        for (label c = 0; c < tgt.nCells(); ++c) tgtBoxes_.push_back(cellBox(tgt, c));
    }

    ZoneMap calculate() {
        ZoneMap r;
        r.srcToTgt.resize(static_cast<std::size_t>(src_.nCells()));
        r.srcToTgtW.resize(static_cast<std::size_t>(src_.nCells()));
        r.tgtToSrc.resize(static_cast<std::size_t>(tgt_.nCells()));
        r.tgtToSrcW.resize(static_cast<std::size_t>(tgt_.nCells()));
        if (src_.nCells() == 0 || tgt_.nCells() == 0) return r;
        // maskCells: src cells whose box touches the common box (inflated).
        Box common;
        common.min =
            Vec3{std::max(src_.bounds.min.x, tgt_.bounds.min.x), std::max(src_.bounds.min.y, tgt_.bounds.min.y),
                 std::max(src_.bounds.min.z, tgt_.bounds.min.z)};
        common.max =
            Vec3{std::min(src_.bounds.max.x, tgt_.bounds.max.x), std::min(src_.bounds.max.y, tgt_.bounds.max.y),
                 std::min(src_.bounds.max.z, tgt_.bounds.max.z)};
        {
            const scalar e = 0.01 * mag(common.max - common.min);
            const Vec3 ext{e, e, e};
            common.min = common.min - ext;
            common.max = common.max + ext;
        }
        for (label c = 0; c < src_.nCells(); ++c) {
            if (common.overlaps(cellBox(src_, c))) srcCellIDs_.push_back(c);
        }
        mapFlag_.assign(static_cast<std::size_t>(src_.nCells()), 0);
        for (label c : srcCellIDs_) mapFlag_[c] = 1;
        label srcSeed = -1, tgtSeed = -1, startSeed = 0;
        if (!findInitialSeeds(startSeed, srcSeed, tgtSeed)) return r;
        walk(r, srcSeed, tgtSeed, startSeed);
        return r;
    }

private:
    const SubMesh& src_;
    const SubMesh& tgt_;
    std::vector<Box> tgtBoxes_;
    std::vector<label> srcCellIDs_;
    std::vector<char> mapFlag_;

    // cellTree().findInside: the first tgt cell holding the point.
    label findInside(const Vec3& p) const {
        for (label c = 0; c < tgt_.nCells(); ++c) {
            if (tgtBoxes_[c].contains(p) && pointInCell(tgt_, c, p)) return c;
        }
        return -1;
    }

    bool findInitialSeeds(label startSeed, label& srcSeed, label& tgtSeed) const {
        for (std::size_t i = static_cast<std::size_t>(startSeed); i < srcCellIDs_.size(); ++i) {
            const label s = srcCellIDs_[i];
            if (!mapFlag_[s]) continue;
            for (label p : cellPoints(src_, s)) {
                const label t = findInside(src_.mesh.points[p]);
                if (t != -1 && intersect(src_, s, tgt_, t)) {
                    srcSeed = s;
                    tgtSeed = t;
                    return true;
                }
            }
        }
        return false;
    }

    void appendNbrCells(label c, const std::vector<label>& visited, std::vector<label>& nbr) const {
        for (label k = tgt_.cellCellOffsets[c]; k < tgt_.cellCellOffsets[c + 1]; ++k) {
            const label o = tgt_.cellCells[k];
            if (std::find(visited.begin(), visited.end(), o) == visited.end() &&
                std::find(nbr.begin(), nbr.end(), o) == nbr.end()) {
                nbr.push_back(o);
            }
        }
    }

    // The walk asks for the same (src, tgt) pairs twice: setNextCells tests
    // a neighbour's overlap with the cells just visited, and that
    // neighbour's own walk then takes the volumes. One full evaluation
    // serves both (the same sums in the same order).
    struct PairOverlap {
        scalar vol, maxPartial;
    };
    mutable std::unordered_map<std::uint64_t, PairOverlap> pairs_;
    static std::uint64_t pairKey(label s, label t) {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(s)) << 32) | static_cast<std::uint32_t>(t);
    }
    bool intersectCached(label s, label t) const {
        PairOverlap o{0, 0};
        bool ex = false;
        o.vol = overlap(src_, s, tgt_, t, -1, ex, &o.maxPartial);
        pairs_[pairKey(s, t)] = o;
        return o.maxPartial > kMapTolerance * src_.geom.cellVolumes[s];
    }
    scalar interVolCached(label s, label t) const {
        const auto it = pairs_.find(pairKey(s, t));
        if (it == pairs_.end()) return interVol(src_, s, tgt_, t);
        const scalar v = it->second.vol;
        pairs_.erase(it);
        return v;
    }

    void walk(ZoneMap& r, label srcCell, label tgtCell, label startSeed) {
        std::vector<label> nbrTgt, visited;
        std::vector<label> seedCells(static_cast<std::size_t>(src_.nCells()), -1);
        seedCells[srcCell] = tgtCell;
        const std::vector<scalar>& srcVol = src_.geom.cellVolumes;
        do {
            nbrTgt.clear();
            visited.clear();
            nbrTgt.push_back(tgtCell);
            appendNbrCells(tgtCell, visited, nbrTgt);
            do {
                tgtCell = nbrTgt.back();
                nbrTgt.pop_back();
                visited.push_back(tgtCell);
                const scalar vol = interVolCached(srcCell, tgtCell);
                if (vol / srcVol[srcCell] > kMapTolerance) {
                    r.srcToTgt[srcCell].push_back(tgtCell);
                    r.srcToTgtW[srcCell].push_back(vol);
                    r.tgtToSrc[tgtCell].push_back(srcCell);
                    r.tgtToSrcW[tgtCell].push_back(vol);
                    appendNbrCells(tgtCell, visited, nbrTgt);
                }
            } while (!nbrTgt.empty());
            mapFlag_[srcCell] = 0;
            setNextCells(startSeed, srcCell, tgtCell, visited, seedCells);
        } while (srcCell != -1);
    }

    void setNextCells(label& startSeed, label& srcCell, label& tgtCell, const std::vector<label>& visited,
                      std::vector<label>& seedCells) const {
        bool set = false;
        const label sc = srcCell;
        for (label k = src_.cellCellOffsets[sc]; k < src_.cellCellOffsets[sc + 1]; ++k) {
            const label cs = src_.cellCells[k];
            if (!mapFlag_[cs] || seedCells[cs] != -1) continue;
            for (label ct : visited) {
                if (intersectCached(cs, ct)) {
                    seedCells[cs] = ct;
                    if (!set) {
                        srcCell = cs;
                        tgtCell = ct;
                        set = true;
                    }
                }
            }
        }
        if (set) return;
        bool foundNext = false;
        for (std::size_t i = static_cast<std::size_t>(startSeed); i < srcCellIDs_.size(); ++i) {
            const label cs = srcCellIDs_[i];
            if (!mapFlag_[cs]) continue;
            if (!foundNext) {
                startSeed = static_cast<label>(i);
                foundNext = true;
            }
            if (seedCells[cs] != -1) {
                srcCell = cs;
                tgtCell = seedCells[cs];
                return;
            }
        }
        if (findInitialSeeds(startSeed, srcCell, tgtCell)) return;
        srcCell = -1;
        tgtCell = -1;
    }
};

// interpolatePatchTypes: the patch type a cell sees in the other zone.
std::vector<label> otherPatchTypes(const std::vector<std::vector<label>>& addr, const std::vector<label>& types) {
    std::vector<label> r(addr.size(), -1);
    for (std::size_t c = 0; c < addr.size(); ++c) {
        for (label o : addr[c]) {
            const label t = types[o];
            if (t == kOversetCell) {
                r[c] = kOversetCell;
                break;
            }
            if (t == kPatchCell) {
                r[c] = kPatchCell;
            } else if (r[c] == -1) {
                r[c] = kOther;
            }
        }
    }
    return r;
}

}  // namespace

CellCellStencil cellVolumeWeight(const PolyMesh& m, const MeshGeometry& g, const std::vector<label>& zoneID,
                                 const std::vector<label>& previousCellTypes, scalar layerRelax) {
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    if (static_cast<label>(zoneID.size()) != nc) throw std::runtime_error("overset: zoneID has the wrong size");
    std::vector<label> cellOff, cellFaces;
    meshCells(m, cellOff, cellFaces);

    CellCellStencil out;
    label nZones = 0;
    for (label z : zoneID) {
        if (z < 0) throw std::runtime_error("overset: negative zoneID");
        nZones = std::max(nZones, z + 1);
    }
    out.nZones = nZones;
    out.nCellsPerZone.assign(static_cast<std::size_t>(nZones), 0);
    for (label z : zoneID) ++out.nCellsPerZone[z];

    std::vector<SubMesh> parts;
    parts.reserve(static_cast<std::size_t>(nZones));
    for (label z = 0; z < nZones; ++z) parts.push_back(subset(m, cellOff, cellFaces, zoneID, z));

    std::vector<label> cellTypes(static_cast<std::size_t>(nc), calculated);
    std::vector<label> allPatchTypes(static_cast<std::size_t>(nc), kOther);
    for (const SubMesh& p : parts) {
        for (label c = 0; c < p.nCells(); ++c) allPatchTypes[p.cellMap[c]] = p.patchType[c];
    }
    std::vector<std::vector<label>> stencil(static_cast<std::size_t>(nc));
    std::vector<std::vector<scalar>> weights(static_cast<std::size_t>(nc));
    std::vector<label> donorZone(static_cast<std::size_t>(nc), -1);

    // combineCellTypes: cells of zone sub take donors from zone donor.
    auto combine = [&](const SubMesh& sub, label subZone, const SubMesh& donor, label donorZoneID,
                       const std::vector<std::vector<label>>& addr, const std::vector<std::vector<scalar>>& w) {
        const std::vector<label> otherTypes = otherPatchTypes(addr, donor.patchType);
        for (label c = 0; c < sub.nCells(); ++c) {
            const label cell = sub.cellMap[c];
            const label t = otherTypes[c];
            if (t == kPatchCell) cellTypes[cell] = hole;
            if (t != kOther) continue;
            const label currentDiff = std::abs(subZone - donorZone[cell]);
            const label thisDiff = std::abs(subZone - donorZoneID);
            if (donorZone[cell] == -1 || thisDiff < currentDiff ||
                (thisDiff == currentDiff && donorZoneID > donorZone[cell])) {
                weights[cell] = w[c];
                stencil[cell].clear();
                for (label o : addr[c]) stencil[cell].push_back(donor.cellMap[o]);
                donorZone[cell] = donorZoneID;
            }
        }
    };
    // The zone pairs map independently (on host threads); they combine in
    // OpenFOAM's pair order.
    std::vector<std::pair<label, label>> zonePairs;
    for (label a = 0; a + 1 < nZones; ++a)
        for (label b = a + 1; b < nZones; ++b) zonePairs.emplace_back(a, b);
    std::vector<ZoneMap> zoneMaps(zonePairs.size());
    hostParallelFor(
        static_cast<label>(zonePairs.size()),
        [&](label i) {
            const auto [a, b] = zonePairs[static_cast<std::size_t>(i)];
            Mapper mapper(parts[a], parts[b]);
            zoneMaps[static_cast<std::size_t>(i)] = mapper.calculate();
        },
        1);
    for (std::size_t i = 0; i < zonePairs.size(); ++i) {
        const auto [a, b] = zonePairs[i];
        const ZoneMap& zm = zoneMaps[i];
        combine(parts[a], a, parts[b], b, zm.srcToTgt, zm.srcToTgtW);
        combine(parts[b], b, parts[a], a, zm.tgtToSrc, zm.tgtToSrcW);
    }

    // Overset-patch cells: interpolated if the donors cover enough of them.
    for (label c = 0; c < nc; ++c) {
        if (cellTypes[c] == hole || allPatchTypes[c] != kOversetCell) continue;
        scalar v = 0;
        for (scalar x : weights[c]) v += x;
        if (v > kOverlapTolerance * g.cellVolumes[c]) {
            cellTypes[c] = interpolated;
        } else {
            cellTypes[c] = hole;
            weights[c].clear();
            stencil[c].clear();
        }
    }
    // Holes at the last update that are calculated now.
    if (!previousCellTypes.empty()) {
        for (label c = 0; c < nc; ++c) {
            if (cellTypes[c] == calculated && previousCellTypes[c] == hole) {
                if (stencil[c].empty()) {
                    cellTypes[c] = hole;
                    weights[c].clear();
                } else {
                    cellTypes[c] = interpolated;
                }
            }
        }
    }

    // findHoles.
    {
        std::vector<char> blocked(static_cast<std::size_t>(nf), 0);
        for (label f = 0; f < ni; ++f) {
            if ((cellTypes[m.owner[f]] == hole) != (cellTypes[m.neighbour[f]] == hole)) blocked[f] = 1;
        }
        std::vector<label> region(static_cast<std::size_t>(nc), -1);
        label nRegions = 0;
        {
            std::vector<label> stack;
            for (label c0 = 0; c0 < nc; ++c0) {
                if (region[c0] >= 0) continue;
                region[c0] = nRegions;
                stack.push_back(c0);
                while (!stack.empty()) {
                    const label c = stack.back();
                    stack.pop_back();
                    for (label k = cellOff[c]; k < cellOff[c + 1]; ++k) {
                        const label f = cellFaces[k];
                        if (f >= ni || blocked[f]) continue;
                        const label o = m.owner[f] == c ? m.neighbour[f] : m.owner[f];
                        if (region[o] < 0) {
                            region[o] = nRegions;
                            stack.push_back(o);
                        }
                    }
                }
                ++nRegions;
            }
        }
        std::vector<label> regionType(static_cast<std::size_t>(nRegions), 0);
        for (label f = 0; f < ni; ++f) {
            if (!blocked[f]) continue;
            for (label c : {m.owner[f], m.neighbour[f]}) {
                if (cellTypes[c] != hole && regionType[region[c]] == 0) regionType[region[c]] = 1;
            }
        }
        for (const Patch& p : m.patches) {
            if (p.type == "overset" || constraintPatchType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = m.owner[f];
                if (cellTypes[c] != hole) regionType[region[c]] = 2;
            }
        }
        while (true) {
            std::vector<label> cellRegionType(static_cast<std::size_t>(nc));
            for (label c = 0; c < nc; ++c) cellRegionType[c] = regionType[region[c]];
            label nChanged = 0;
            for (const Patch& p : m.patches) {
                if (p.type != "overset") continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const label c = m.owner[f];
                    const label r = region[c];
                    if (regionType[r] == 2) continue;
                    for (label d : stencil[c]) {
                        if (cellRegionType[d] == 2) {
                            regionType[r] = 2;
                            ++nChanged;
                            break;
                        }
                    }
                }
            }
            if (nChanged == 0) break;
        }
        for (label c = 0; c < nc; ++c) {
            if (regionType[region[c]] == 1 && cellTypes[c] != hole) cellTypes[c] = hole;
        }
    }

    // walkFront.
    std::vector<scalar> weight(static_cast<std::size_t>(nc), 0);
    {
        std::vector<char> isFront(static_cast<std::size_t>(nf), 0);
        for (const Patch& p : m.patches) {
            if (p.type != "overset") continue;
            for (label f = p.start; f < p.start + p.size; ++f) isFront[f] = 1;
        }
        for (label f = 0; f < ni; ++f) {
            if ((cellTypes[m.owner[f]] == hole) != (cellTypes[m.neighbour[f]] == hole)) isFront[f] = 1;
        }
        scalar fraction = 1;
        while (fraction > kOfSmall && std::any_of(isFront.begin(), isFront.end(), [](char x) { return x != 0; })) {
            std::vector<char> newFront(static_cast<std::size_t>(nf), 0);
            auto visit = [&](label c) {
                if (cellTypes[c] == hole || !(weight[c] < fraction)) return;
                weight[c] = fraction;
                cellTypes[c] = interpolated;
                for (label k = cellOff[c]; k < cellOff[c + 1]; ++k) newFront[cellFaces[k]] = 1;
            };
            for (label f = 0; f < nf; ++f) {
                if (!isFront[f]) continue;
                visit(m.owner[f]);
                if (f < ni) visit(m.neighbour[f]);
            }
            isFront.swap(newFront);
            fraction -= layerRelax;
        }
    }

    // Normalise; keep stencils of interpolated cells only.
    out.stencilOffsets.assign(static_cast<std::size_t>(nc) + 1, 0);
    for (label c = 0; c < nc; ++c) {
        if (cellTypes[c] == interpolated && !(weight[c] < kOfSmall) && !stencil[c].empty()) {
            scalar s = 0;
            for (scalar x : weights[c]) s += x;
            for (scalar x : weights[c]) out.stencilWeights.push_back(x / s);
            out.stencilCells.insert(out.stencilCells.end(), stencil[c].begin(), stencil[c].end());
            out.interpolationCells.push_back(c);
        } else if (cellTypes[c] == interpolated) {
            weight[c] = 0;
        }
        out.stencilOffsets[c + 1] = static_cast<label>(out.stencilCells.size());
    }
    out.cellTypes = std::move(cellTypes);
    out.interpolationWeight = std::move(weight);
    return out;
}

}  // namespace vela::overset
