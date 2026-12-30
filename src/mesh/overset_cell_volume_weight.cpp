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
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "vela/core/host_parallel.hpp"
#include "vela/mesh/overset.hpp"
#include "vela/mesh/overset_overlap_device.hpp"
#include "vela/mesh/overset_overlap_kernels.hpp"

namespace vela::overset {

namespace {

constexpr scalar kGreat = 1e15;
constexpr double kOfSmall = 1e-15;
constexpr double kOfVSmall = 1e-300;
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
    OverlapMeshHost hostView() const {
        return OverlapMeshHost{&cellFaceOffsets, &cellFaces,   &mesh.faceOffsets, &mesh.faceVertices,
                               &mesh.owner,      &mesh.points, &geom.cellCentres};
    }
    kernels::CellsView view() const {
        return kernels::CellsView{cellFaceOffsets.data(),   cellFaces.data(),  mesh.faceOffsets.data(),
                                  mesh.faceVertices.data(), mesh.owner.data(), mesh.points.data(),
                                  geom.cellCentres.data()};
    }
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

// ---- Overlap volumes (overset_overlap_kernels.hpp) ----------------------

using kernels::Overlap;

// cellOverlap on the host, with per-thread clipping lists.
Overlap hostOverlap(const SubMesh& A, label a, const SubMesh& B, label b, scalar threshold) {
    static thread_local std::vector<kernels::Tet> store(2 * static_cast<std::size_t>(kernels::kMaxTets));
    kernels::TetList l1, l2;
    l1.tets = store.data();
    l2.tets = store.data() + kernels::kMaxTets;
    const Overlap r = kernels::cellOverlap(A.view(), a, B.view(), b, threshold, l1, l2);
    if (r.overflow) throw std::runtime_error("overset cellVolumeWeight: tet clipping overflow");
    return r;
}

Box cellBox(const SubMesh& s, label c) {
    const kernels::Box k = kernels::cellBox(s.view(), c);
    Box b;
    b.min = k.min;
    b.max = k.max;
    return b;
}

// Overlap volume of cell a (of A) and cell b (of B); with a threshold,
// stops as soon as the sum exceeds it and returns true.
scalar overlap(const SubMesh& A, label a, const SubMesh& B, label b, scalar threshold, bool& exceeded,
               scalar* maxPartial = nullptr) {
    const Overlap r = hostOverlap(A, a, B, b, threshold);
    exceeded = r.exceeded;
    if (maxPartial) *maxPartial = kernels::maxOf(*maxPartial, r.maxPartial);
    return r.vol;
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
            if (outsidePlane(p, b, kernels::triAreaNormal(kernels::Tri{{b, cc, d}}))) continue;
            if (outsidePlane(p, cc, kernels::triAreaNormal(kernels::Tri{{a, d, cc}}))) continue;
            if (outsidePlane(p, b, kernels::triAreaNormal(kernels::Tri{{a, b, d}}))) continue;
            if (outsidePlane(p, b, kernels::triAreaNormal(kernels::Tri{{a, cc, b}}))) continue;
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
        if (batchOverlaps()) buildPairTable();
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
                if (t != -1 && intersectSeed(s, t)) {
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
    // The batched pass (the default; VELA_OVERSET_BATCH=0 turns it off): the
    // overlaps of every src/tgt pair whose cell boxes touch, computed in one
    // parallel pass before the walk. A pair whose boxes miss has no overlap
    // (the culls skip every tet), so the walk reads the same numbers either
    // way.
    struct PairTable {
        bool built = false;
        std::vector<label> offsets;  // per src cell, into tgt
        std::vector<label> tgt;      // ascending per src cell
        std::vector<PairOverlap> o;
    } table_;
    static bool batchOverlaps() {
        static const bool on = [] {
            const char* v = std::getenv("VELA_OVERSET_BATCH");
            return !(v && std::string(v) == "0");
        }();
        return on;
    }
    // VELA_OVERSET_BATCH=backend: the batched pass as backend kernels (the
    // device in CUDA builds); any other value: host threads.
    static bool batchOnBackend() {
        static const bool on = [] {
            const char* v = std::getenv("VELA_OVERSET_BATCH");
            return v && std::string(v) == "backend";
        }();
        return on;
    }
    const PairOverlap* tableFind(label s, label t) const {
        const auto b = table_.tgt.begin() + table_.offsets[s], e = table_.tgt.begin() + table_.offsets[s + 1];
        const auto it = std::lower_bound(b, e, t);
        return it != e && *it == t ? &table_.o[static_cast<std::size_t>(it - table_.tgt.begin())] : nullptr;
    }
    void buildPairTable() {
        const label nSrc = src_.nCells(), nTgt = tgt_.nCells();
        // A uniform grid of bins over the tgt boxes.
        Box all;
        for (const Box& b : tgtBoxes_) {
            all.min = Vec3{std::min(all.min.x, b.min.x), std::min(all.min.y, b.min.y), std::min(all.min.z, b.min.z)};
            all.max = Vec3{std::max(all.max.x, b.max.x), std::max(all.max.y, b.max.y), std::max(all.max.z, b.max.z)};
        }
        const Vec3 span = all.max - all.min;
        const scalar vol =
            std::max(span.x, scalar(1e-300)) * std::max(span.y, scalar(1e-300)) * std::max(span.z, scalar(1e-300));
        const scalar h = std::cbrt(vol / std::max<label>(nTgt, 1));
        auto nb = [&](scalar l) { return std::max<label>(1, std::min<label>(256, static_cast<label>(l / h) + 1)); };
        const label nx = nb(span.x), ny = nb(span.y), nz = nb(span.z);
        auto bin = [&](scalar x, scalar lo, scalar l, label n) {
            const label i = l > 0 ? static_cast<label>((x - lo) / l * n) : 0;
            return std::max<label>(0, std::min<label>(n - 1, i));
        };
        std::vector<label> binStart(static_cast<std::size_t>(nx * ny * nz + 1), 0), binCells;
        auto forBins = [&](const Box& b, auto&& f) {
            const label i0 = bin(b.min.x, all.min.x, span.x, nx), i1 = bin(b.max.x, all.min.x, span.x, nx);
            const label j0 = bin(b.min.y, all.min.y, span.y, ny), j1 = bin(b.max.y, all.min.y, span.y, ny);
            const label k0 = bin(b.min.z, all.min.z, span.z, nz), k1 = bin(b.max.z, all.min.z, span.z, nz);
            for (label k = k0; k <= k1; ++k)
                for (label j = j0; j <= j1; ++j)
                    for (label i = i0; i <= i1; ++i) f((k * ny + j) * nx + i);
        };
        for (label t = 0; t < nTgt; ++t) forBins(tgtBoxes_[t], [&](label q) { ++binStart[q + 1]; });
        for (std::size_t q = 1; q < binStart.size(); ++q) binStart[q] += binStart[q - 1];
        binCells.resize(static_cast<std::size_t>(binStart.back()));
        {
            std::vector<label> fill(binStart.begin(), binStart.end() - 1);
            for (label t = 0; t < nTgt; ++t) forBins(tgtBoxes_[t], [&](label q) { binCells[fill[q]++] = t; });
        }
        // Candidates per mapped src cell (boxes that touch), ascending.
        std::vector<std::vector<label>> cand(static_cast<std::size_t>(nSrc));
        hostParallelFor(
            static_cast<label>(srcCellIDs_.size()),
            [&](label i) {
                const label s = srcCellIDs_[static_cast<std::size_t>(i)];
                const Box sb = cellBox(src_, s);
                std::vector<label>& c = cand[static_cast<std::size_t>(s)];
                forBins(sb, [&](label q) {
                    for (label k = binStart[q]; k < binStart[q + 1]; ++k)
                        if (tgtBoxes_[binCells[k]].overlaps(sb)) c.push_back(binCells[k]);
                });
                std::sort(c.begin(), c.end());
                c.erase(std::unique(c.begin(), c.end()), c.end());
            },
            64);
        table_.offsets.assign(static_cast<std::size_t>(nSrc + 1), 0);
        for (label s = 0; s < nSrc; ++s)
            table_.offsets[s + 1] = table_.offsets[s] + static_cast<label>(cand[static_cast<std::size_t>(s)].size());
        table_.tgt.resize(static_cast<std::size_t>(table_.offsets.back()));
        std::vector<label> pairSrc(table_.tgt.size());
        for (label s = 0; s < nSrc; ++s) {
            std::copy(cand[s].begin(), cand[s].end(), table_.tgt.begin() + table_.offsets[s]);
            std::fill(pairSrc.begin() + table_.offsets[s], pairSrc.begin() + table_.offsets[s + 1], s);
        }
        table_.o.resize(table_.tgt.size());
        if (batchOnBackend()) {
            std::vector<scalar> vol, maxPartial;
            backendCellOverlaps(src_.hostView(), tgt_.hostView(), pairSrc, table_.tgt, vol, maxPartial);
            for (std::size_t k = 0; k < vol.size(); ++k) table_.o[k] = PairOverlap{vol[k], maxPartial[k]};
        } else {
            hostParallelFor(
                static_cast<label>(table_.tgt.size()),
                [&](label k) {
                    const Overlap r = hostOverlap(src_, pairSrc[k], tgt_, table_.tgt[k], -1);
                    table_.o[static_cast<std::size_t>(k)] = PairOverlap{r.vol, r.maxPartial};
                },
                16);
        }
        table_.built = true;
    }

    bool intersectSeed(label s, label t) const {
        if (table_.built)
            if (const PairOverlap* o = tableFind(s, t)) return o->maxPartial > kMapTolerance * src_.geom.cellVolumes[s];
        return intersect(src_, s, tgt_, t);
    }
    bool intersectCached(label s, label t) const {
        if (table_.built)
            if (const PairOverlap* o = tableFind(s, t)) return o->maxPartial > kMapTolerance * src_.geom.cellVolumes[s];
        PairOverlap o{0, 0};
        bool ex = false;
        o.vol = overlap(src_, s, tgt_, t, -1, ex, &o.maxPartial);
        pairs_[pairKey(s, t)] = o;
        return o.maxPartial > kMapTolerance * src_.geom.cellVolumes[s];
    }
    scalar interVolCached(label s, label t) const {
        if (table_.built)
            if (const PairOverlap* o = tableFind(s, t)) return o->vol;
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
