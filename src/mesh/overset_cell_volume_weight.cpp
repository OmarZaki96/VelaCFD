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
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "overset_internal.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/mesh/overset.hpp"
#include "vela/mesh/overset_overlap_device.hpp"
#include "vela/mesh/overset_overlap_kernels.hpp"
#include "vela/parallel/comm.hpp"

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

// ---- Decomposed form ------------------------------------------------------
//
// Each processor cuts its own cells (with the one-cell halo of
// buildSearchPart, so the faces of every own cell keep the undecomposed
// order and orientation) into zone meshes as subset() does, so its own
// cells' zone geometry is the whole-mesh subset's to the bit. For each zone
// pair it copies in the cells of the other zone, from any processor, whose
// boxes touch its own mapped cells, and computes its own cells' overlaps.
// The meshToMesh walk decides the order of each cell's donors (and so the
// round-off of the weights): every processor replays it from an
// all-gathered summary of the mapped cells (their cellCells, their
// overlapping pairs and the seed their points give) and keeps its own
// cells' lists. The hole regions and the front walk are joined across
// processors as in inverseDistanceDistributed.

namespace {

// A cell of the other zone copied from its processor.
struct CopiedCells {
    SubMesh mesh;                  // cells(), faces turned as in the zone mesh, centres, volumes
    std::vector<label> global;     // undecomposed cell
    std::vector<label> proc;       // its processor
    std::vector<label> localId;    // cell on its processor
    std::vector<label> patchType;  // zone patch type
};

// Appends own zone cell c of s (part numbering in part) to the flat lists.
void packCell(const SubMesh& s, label c, const SearchPart& part, std::vector<label>& L, std::vector<double>& D) {
    const label pc = s.cellMap[c];
    L.push_back(part.cellGlobal[static_cast<std::size_t>(pc)]);
    L.push_back(part.cellProc[static_cast<std::size_t>(pc)]);
    L.push_back(part.cellLocal[static_cast<std::size_t>(pc)]);
    L.push_back(s.patchType[c]);
    L.push_back(s.cellFaceOffsets[c + 1] - s.cellFaceOffsets[c]);
    const Vec3 cc = s.geom.cellCentres[c];
    D.push_back(double(cc.x));
    D.push_back(double(cc.y));
    D.push_back(double(cc.z));
    D.push_back(double(s.geom.cellVolumes[c]));
    for (label k = s.cellFaceOffsets[c]; k < s.cellFaceOffsets[c + 1]; ++k) {
        const label f = s.cellFaces[k];
        L.push_back(s.mesh.owner[f] == c ? 1 : 0);
        L.push_back(s.mesh.faceSize(f));
        const label* fv = s.mesh.face(f);
        for (label i = 0; i < s.mesh.faceSize(f); ++i) {
            const Vec3 x = s.mesh.points[fv[i]];
            D.push_back(double(x.x));
            D.push_back(double(x.y));
            D.push_back(double(x.z));
        }
    }
}

void unpackCells(const std::vector<label>& L, const std::vector<double>& D, CopiedCells& out) {
    std::size_t i = 0, j = 0;
    SubMesh& s = out.mesh;
    PolyMesh& m = s.mesh;
    if (m.faceOffsets.empty()) m.faceOffsets.push_back(0);
    if (s.cellFaceOffsets.empty()) s.cellFaceOffsets.push_back(0);
    while (i < L.size()) {
        const label c = m.nCells++;
        out.global.push_back(L[i++]);
        out.proc.push_back(L[i++]);
        out.localId.push_back(L[i++]);
        out.patchType.push_back(L[i++]);
        const label nF = L[i++];
        s.geom.cellCentres.push_back(Vec3{scalar(D[j]), scalar(D[j + 1]), scalar(D[j + 2])});
        s.geom.cellVolumes.push_back(scalar(D[j + 3]));
        j += 4;
        for (label k = 0; k < nF; ++k) {
            const label own = L[i++], nV = L[i++];
            const label f = static_cast<label>(m.owner.size());
            for (label v = 0; v < nV; ++v) {
                m.faceVertices.push_back(static_cast<label>(m.points.size()));
                m.points.push_back(Vec3{scalar(D[j]), scalar(D[j + 1]), scalar(D[j + 2])});
                j += 3;
            }
            m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
            m.owner.push_back(own ? c : -1);
            s.cellFaces.push_back(f);
        }
        s.cellFaceOffsets.push_back(static_cast<label>(s.cellFaces.size()));
    }
}

// Candidate pairs: for each box of `a`, the cells of `bBoxes` whose boxes
// touch it (ascending).
std::vector<std::vector<label>> touchingBoxes(const std::vector<Box>& a, const std::vector<Box>& bBoxes) {
    std::vector<std::vector<label>> cand(a.size());
    if (a.empty() || bBoxes.empty()) return cand;
    Box all;
    for (const Box& b : bBoxes) {
        all.add(b.min);
        all.add(b.max);
    }
    const Vec3 span = all.max - all.min;
    const scalar vol =
        std::max(span.x, scalar(1e-300)) * std::max(span.y, scalar(1e-300)) * std::max(span.z, scalar(1e-300));
    const scalar h = std::cbrt(vol / static_cast<scalar>(std::max<std::size_t>(bBoxes.size(), 1)));
    auto nb = [&](scalar l) { return std::max<label>(1, std::min<label>(256, static_cast<label>(l / h) + 1)); };
    const label nx = nb(span.x), ny = nb(span.y), nz = nb(span.z);
    auto bin = [&](scalar x, scalar lo, scalar l, label n) {
        const label i = l > 0 ? static_cast<label>((x - lo) / l * n) : 0;
        return std::max<label>(0, std::min<label>(n - 1, i));
    };
    auto forBins = [&](const Box& b, auto&& f) {
        const label i0 = bin(b.min.x, all.min.x, span.x, nx), i1 = bin(b.max.x, all.min.x, span.x, nx);
        const label j0 = bin(b.min.y, all.min.y, span.y, ny), j1 = bin(b.max.y, all.min.y, span.y, ny);
        const label k0 = bin(b.min.z, all.min.z, span.z, nz), k1 = bin(b.max.z, all.min.z, span.z, nz);
        for (label k = k0; k <= k1; ++k)
            for (label j = j0; j <= j1; ++j)
                for (label i = i0; i <= i1; ++i) f((k * ny + j) * nx + i);
    };
    std::vector<label> binStart(static_cast<std::size_t>(nx * ny * nz + 1), 0), binCells;
    for (std::size_t t = 0; t < bBoxes.size(); ++t) forBins(bBoxes[t], [&](label q) { ++binStart[q + 1]; });
    for (std::size_t q = 1; q < binStart.size(); ++q) binStart[q] += binStart[q - 1];
    binCells.resize(static_cast<std::size_t>(binStart.back()));
    {
        std::vector<label> fill(binStart.begin(), binStart.end() - 1);
        for (std::size_t t = 0; t < bBoxes.size(); ++t)
            forBins(bBoxes[t], [&](label q) { binCells[fill[q]++] = static_cast<label>(t); });
    }
    hostParallelFor(
        static_cast<label>(a.size()),
        [&](label i) {
            const Box& sb = a[static_cast<std::size_t>(i)];
            std::vector<label>& c = cand[static_cast<std::size_t>(i)];
            if (!(sb.min.x <= sb.max.x)) return;
            forBins(sb, [&](label q) {
                for (label k = binStart[q]; k < binStart[q + 1]; ++k)
                    if (bBoxes[binCells[k]].overlaps(sb)) c.push_back(binCells[k]);
            });
            std::sort(c.begin(), c.end());
            c.erase(std::unique(c.begin(), c.end()), c.end());
        },
        64);
    return cand;
}

Box reduceZoneBox(Box b) {
    scalar v[6] = {-b.min.x, -b.min.y, -b.min.z, b.max.x, b.max.y, b.max.z};
    parallel::max(v, 6);
    b.min = Vec3{-v[0], -v[1], -v[2]};
    b.max = Vec3{v[3], v[4], v[5]};
    return b;
}

// A donor named by undecomposed cell, processor and cell there.
struct Donor {
    label global, proc, local;
};

// The summary of one zone pair, all processors' mapped cells (see the
// replay below).
struct PairSummary {
    struct Src {
        label global, proc, local, patchType, seed;
        std::size_t ccStart, ccEnd, pStart, pEnd;
    };
    struct Tgt {
        label global, proc, local, patchType;
        std::size_t ccStart, ccEnd;
    };
    struct Pair {
        label tgt;
        double vol;
        bool add, inter;
    };
    std::vector<Src> src;  // ascending undecomposed cell (the zone mesh's order)
    std::vector<Tgt> tgt;
    std::unordered_map<label, std::size_t> tgtIndex;
    std::vector<label> srcCC, tgtCC;  // undecomposed cells
    std::vector<Pair> pairs;          // per src, ascending tgt
    label nSrcCells = 0, nTgtCells = 0;
    std::size_t srcIndex(label g) const {
        const auto it = std::lower_bound(src.begin(), src.end(), g, [](const Src& s, label x) { return s.global < x; });
        return it != src.end() && it->global == g ? static_cast<std::size_t>(it - src.begin()) : src.size();
    }
    const Pair* pair(std::size_t s, label t) const {
        const auto b = pairs.begin() + static_cast<std::ptrdiff_t>(src[s].pStart),
                   e = pairs.begin() + static_cast<std::ptrdiff_t>(src[s].pEnd);
        const auto it = std::lower_bound(b, e, t, [](const Pair& p, label x) { return p.tgt < x; });
        return it != e && it->tgt == t ? &*it : nullptr;
    }
};

// Mapper::walk on the summary (the same steps; cells named by undecomposed
// label). Fills, for the cells this processor owns, srcToTgt and tgtToSrc
// as (donor, volume) lists in the walk's order.
void replayWalk(const PairSummary& S, int me,
                std::unordered_map<label, std::vector<std::pair<label, scalar>>>& srcToTgt,
                std::unordered_map<label, std::vector<std::pair<label, scalar>>>& tgtToSrc) {
    const std::size_t nS = S.src.size();
    if (S.nSrcCells == 0 || S.nTgtCells == 0 || nS == 0) return;
    std::vector<char> mapFlag(nS, 1);
    std::vector<label> seedCells(nS, -1);
    auto tgtCC = [&](label t, std::vector<label>& visited, std::vector<label>& nbr) {
        const auto it = S.tgtIndex.find(t);
        if (it == S.tgtIndex.end()) throw std::logic_error("overset cellVolumeWeight: a walked cell is not summarised");
        const PairSummary::Tgt& r = S.tgt[it->second];
        for (std::size_t k = r.ccStart; k < r.ccEnd; ++k) {
            const label o = S.tgtCC[k];
            if (std::find(visited.begin(), visited.end(), o) == visited.end() &&
                std::find(nbr.begin(), nbr.end(), o) == nbr.end())
                nbr.push_back(o);
        }
    };
    auto inter = [&](std::size_t s, label t) {
        const PairSummary::Pair* p = S.pair(s, t);
        return p && p->inter;
    };
    auto findInitialSeeds = [&](std::size_t startSeed, std::size_t& srcSeed, label& tgtSeed) {
        for (std::size_t i = startSeed; i < nS; ++i) {
            if (!mapFlag[i]) continue;
            if (S.src[i].seed >= 0) {
                srcSeed = i;
                tgtSeed = S.src[i].seed;
                return true;
            }
        }
        return false;
    };
    std::size_t srcCell = nS, startSeed = 0;
    label tgtCell = -1;
    if (!findInitialSeeds(0, srcCell, tgtCell)) return;
    std::vector<label> nbrTgt, visited;
    seedCells[srcCell] = tgtCell;
    do {
        nbrTgt.clear();
        visited.clear();
        nbrTgt.push_back(tgtCell);
        tgtCC(tgtCell, visited, nbrTgt);
        do {
            tgtCell = nbrTgt.back();
            nbrTgt.pop_back();
            visited.push_back(tgtCell);
            const PairSummary::Pair* p = S.pair(srcCell, tgtCell);
            if (p && p->add) {
                const PairSummary::Src& sr = S.src[srcCell];
                if (sr.proc == me) srcToTgt[sr.global].push_back({tgtCell, scalar(p->vol)});
                const PairSummary::Tgt& tr = S.tgt[S.tgtIndex.at(tgtCell)];
                if (tr.proc == me) tgtToSrc[tgtCell].push_back({sr.global, scalar(p->vol)});
                tgtCC(tgtCell, visited, nbrTgt);
            }
        } while (!nbrTgt.empty());
        mapFlag[srcCell] = 0;
        // setNextCells.
        bool set = false;
        const std::size_t sc = srcCell;
        for (std::size_t k = S.src[sc].ccStart; k < S.src[sc].ccEnd; ++k) {
            const std::size_t cs = S.srcIndex(S.srcCC[k]);
            if (cs == nS || !mapFlag[cs] || seedCells[cs] != -1) continue;
            for (label ct : visited) {
                if (inter(cs, ct)) {
                    seedCells[cs] = ct;
                    if (!set) {
                        srcCell = cs;
                        tgtCell = ct;
                        set = true;
                    }
                }
            }
        }
        if (set) continue;
        bool foundNext = false, done = false;
        for (std::size_t i = startSeed; i < nS; ++i) {
            if (!mapFlag[i]) continue;
            if (!foundNext) {
                startSeed = i;
                foundNext = true;
            }
            if (seedCells[i] != -1) {
                srcCell = i;
                tgtCell = seedCells[i];
                done = true;
                break;
            }
        }
        if (done) continue;
        if (findInitialSeeds(startSeed, srcCell, tgtCell)) continue;
        srcCell = nS;
    } while (srcCell != nS);
}

}  // namespace

DistributedStencil cellVolumeWeightDistributed(const PolyMesh& local, const ProcessorAddressing& addr,
                                               const std::vector<label>& zoneIDLocal,
                                               const std::vector<label>& previousCellTypes, scalar layerRelax) {
    const int me = parallel::myRank(), nr = parallel::nRanks();
    SearchPart part = buildSearchPart(local, addr, zoneIDLocal);
    const PolyMesh& m = part.mesh;
    const label nOwn = part.nOwn, ni = m.nInternalFaces(), nf = m.nFaces();
    auto isOwn = [&](label c) { return c < nOwn; };
    std::vector<label> cellOff, cellFaces;
    meshCells(m, cellOff, cellFaces);

    DistributedStencil out;
    label nZones = 0;
    for (label c = 0; c < nOwn; ++c) {
        if (part.zoneID[c] < 0) throw std::runtime_error("overset: negative zoneID");
        nZones = std::max(nZones, part.zoneID[c] + 1);
    }
    nZones = static_cast<label>(-parallel::min(-scalar(nZones)));
    out.nZones = nZones;
    {
        std::vector<scalar> cnt(static_cast<std::size_t>(nZones), 0);
        for (label c = 0; c < nOwn; ++c) cnt[part.zoneID[c]] += 1;
        parallel::sum(cnt.data(), static_cast<int>(nZones));
        for (scalar x : cnt) out.nCellsPerZone.push_back(static_cast<label>(std::llround(x)));
    }
    std::vector<SubMesh> parts;
    parts.reserve(static_cast<std::size_t>(nZones));
    for (label z = 0; z < nZones; ++z) parts.push_back(subset(m, cellOff, cellFaces, part.zoneID, z));
    // The zone bounds of all processors (the points of their own cells).
    std::vector<Box> zoneBounds;
    for (const SubMesh& p : parts) zoneBounds.push_back(reduceZoneBox(p.bounds));

    std::vector<label> cellTypes(static_cast<std::size_t>(nOwn), calculated);
    std::vector<label> allPatchTypes(static_cast<std::size_t>(nOwn), kOther);
    for (const SubMesh& p : parts)
        for (label c = 0; c < p.nCells(); ++c)
            if (isOwn(p.cellMap[c])) allPatchTypes[p.cellMap[c]] = p.patchType[c];
    std::vector<std::vector<Donor>> stencil(static_cast<std::size_t>(nOwn));
    std::vector<std::vector<scalar>> weights(static_cast<std::size_t>(nOwn));
    std::vector<label> donorZone(static_cast<std::size_t>(nOwn), -1);

    // combineCellTypes for the own cells of zone subZone (lists by
    // undecomposed cell; info: the donor zone's cells).
    using Lists = std::unordered_map<label, std::vector<std::pair<label, scalar>>>;
    struct Info {
        label proc, local, patchType;
    };
    auto combine = [&](const SubMesh& sub, label subZone, label donorZoneID, const Lists& lists,
                       const std::unordered_map<label, Info>& info) {
        for (label c = 0; c < sub.nCells(); ++c) {
            const label cell = sub.cellMap[c];
            if (!isOwn(cell)) continue;
            const auto it = lists.find(part.cellGlobal[static_cast<std::size_t>(cell)]);
            if (it == lists.end()) continue;  // no overlapping cells: otherPatchTypes -1
            label t = -1;
            for (const auto& [o, w] : it->second) {
                (void)w;
                const label ot = info.at(o).patchType;
                if (ot == kOversetCell) {
                    t = kOversetCell;
                    break;
                }
                if (ot == kPatchCell) {
                    t = kPatchCell;
                } else if (t == -1) {
                    t = kOther;
                }
            }
            if (t == kPatchCell) cellTypes[cell] = hole;
            if (t != kOther) continue;
            const label currentDiff = std::abs(subZone - donorZone[cell]);
            const label thisDiff = std::abs(subZone - donorZoneID);
            if (donorZone[cell] == -1 || thisDiff < currentDiff ||
                (thisDiff == currentDiff && donorZoneID > donorZone[cell])) {
                weights[cell].clear();
                stencil[cell].clear();
                for (const auto& [o, w] : it->second) {
                    weights[cell].push_back(w);
                    const Info& in = info.at(o);
                    stencil[cell].push_back(Donor{o, in.proc, in.local});
                }
                donorZone[cell] = donorZoneID;
            }
        }
    };

    for (label a = 0; a + 1 < nZones; ++a) {
        for (label b = a + 1; b < nZones; ++b) {
            const SubMesh& src = parts[a];
            const SubMesh& tgt = parts[b];
            const Box& sb = zoneBounds[a];
            const Box& tb = zoneBounds[b];
            // Mapper::calculate: the src cells touching the common box.
            Box common;
            common.min = Vec3{std::max(sb.min.x, tb.min.x), std::max(sb.min.y, tb.min.y), std::max(sb.min.z, tb.min.z)};
            common.max = Vec3{std::min(sb.max.x, tb.max.x), std::min(sb.max.y, tb.max.y), std::min(sb.max.z, tb.max.z)};
            {
                const scalar e = 0.01 * mag(common.max - common.min);
                const Vec3 ext{e, e, e};
                common.min = common.min - ext;
                common.max = common.max + ext;
            }
            std::vector<label> mapped;  // own src sub cells
            std::vector<Box> mappedBoxes;
            Box mine;
            for (label c = 0; c < src.nCells(); ++c) {
                if (!isOwn(src.cellMap[c])) continue;
                const Box bx = cellBox(src, c);
                if (!common.overlaps(bx)) continue;
                mapped.push_back(c);
                mappedBoxes.push_back(bx);
                mine.add(bx.min);
                mine.add(bx.max);
            }
            // The other zone's cells, from every processor, whose boxes
            // touch this processor's mapped cells.
            CopiedCells T;
            {
                std::vector<double> mb{double(mine.min.x), double(mine.min.y), double(mine.min.z),
                                       double(mine.max.x), double(mine.max.y), double(mine.max.z)};
                const std::vector<double> allB = parallel::allGathervOf(mb);
                std::vector<Box> rankBox(static_cast<std::size_t>(nr));
                for (int r = 0; r < nr; ++r) {
                    rankBox[r].min = Vec3{scalar(allB[6 * r]), scalar(allB[6 * r + 1]), scalar(allB[6 * r + 2])};
                    rankBox[r].max = Vec3{scalar(allB[6 * r + 3]), scalar(allB[6 * r + 4]), scalar(allB[6 * r + 5])};
                }
                std::vector<std::vector<label>> sendL(static_cast<std::size_t>(nr));
                std::vector<std::vector<double>> sendD(static_cast<std::size_t>(nr));
                for (label c = 0; c < tgt.nCells(); ++c) {
                    if (!isOwn(tgt.cellMap[c])) continue;
                    const Box bx = cellBox(tgt, c);
                    for (int r = 0; r < nr; ++r)
                        if (rankBox[r].min.x <= rankBox[r].max.x && rankBox[r].overlaps(bx))
                            packCell(tgt, c, part, sendL[r], sendD[r]);
                }
                const auto rL = detail::exchangeLists(sendL, 7700);
                const auto rD = detail::exchangeLists(sendD, 7701);
                for (int r = 0; r < nr; ++r) unpackCells(rL[r], rD[r], T);
            }
            std::vector<Box> tBoxes;
            for (label t = 0; t < T.mesh.nCells(); ++t) tBoxes.push_back(cellBox(T.mesh, t));
            const std::vector<std::vector<label>> cand = touchingBoxes(mappedBoxes, tBoxes);

            // The own mapped cells' overlaps and point seeds.
            struct Own {
                std::vector<std::pair<label, PairSummary::Pair>> pairs;  // (copied cell, pair)
                label seed = -1;
            };
            std::vector<Own> own(mapped.size());
            hostParallelFor(
                static_cast<label>(mapped.size()),
                [&](label i) {
                    const label s = mapped[static_cast<std::size_t>(i)];
                    const scalar V = src.geom.cellVolumes[s];
                    Own& o = own[static_cast<std::size_t>(i)];
                    for (label t : cand[static_cast<std::size_t>(i)]) {
                        const Overlap r = hostOverlap(src, s, T.mesh, t, -1);
                        const bool add = r.vol / V > kMapTolerance, in = r.maxPartial > kMapTolerance * V;
                        if (add || in) o.pairs.push_back({t, PairSummary::Pair{T.global[t], double(r.vol), add, in}});
                    }
                    // findInitialSeeds: the first point of the cell inside a
                    // cell of the other zone (the lowest such cell) that
                    // intersects it.
                    for (label p : cellPoints(src, s)) {
                        const Vec3 x = src.mesh.points[p];
                        label best = -1;
                        for (label t : cand[static_cast<std::size_t>(i)]) {
                            if (best >= 0 && T.global[t] >= T.global[best]) continue;
                            if (tBoxes[t].contains(x) && pointInCell(T.mesh, t, x)) best = t;
                        }
                        if (best < 0) continue;
                        bool in = false;
                        for (const auto& q : o.pairs)
                            if (q.first == best) in = q.second.inter;
                        if (in) {
                            o.seed = T.global[best];
                            break;
                        }
                    }
                },
                16);

            // The summary: the mapped cells of every processor.
            PairSummary S;
            S.nSrcCells = out.nCellsPerZone[a];
            S.nTgtCells = out.nCellsPerZone[b];
            std::unordered_map<label, Info> tgtInfo, srcInfo;
            {
                std::vector<label> L;
                std::vector<double> D;
                for (std::size_t i = 0; i < mapped.size(); ++i) {
                    const label s = mapped[i];
                    const label pc = src.cellMap[s];
                    L.push_back(part.cellGlobal[static_cast<std::size_t>(pc)]);
                    L.push_back(me);
                    L.push_back(pc);
                    L.push_back(src.patchType[s]);
                    L.push_back(own[i].seed);
                    L.push_back(src.cellCellOffsets[s + 1] - src.cellCellOffsets[s]);
                    for (label k = src.cellCellOffsets[s]; k < src.cellCellOffsets[s + 1]; ++k)
                        L.push_back(part.cellGlobal[static_cast<std::size_t>(src.cellMap[src.cellCells[k]])]);
                    std::vector<std::pair<label, PairSummary::Pair>> ps = own[i].pairs;
                    std::sort(ps.begin(), ps.end(),
                              [](const auto& x, const auto& y) { return x.second.tgt < y.second.tgt; });
                    L.push_back(static_cast<label>(ps.size()));
                    for (const auto& q : ps) {
                        L.push_back(q.second.tgt);
                        L.push_back((q.second.add ? 1 : 0) | (q.second.inter ? 2 : 0));
                        L.push_back(T.proc[q.first]);
                        L.push_back(T.localId[q.first]);
                        L.push_back(T.patchType[q.first]);
                        D.push_back(q.second.vol);
                    }
                }
                const std::vector<label> aL = parallel::allGathervOf(L);
                const std::vector<double> aD = parallel::allGathervOf(D);
                std::size_t i = 0, j = 0;
                while (i < aL.size()) {
                    PairSummary::Src r{};
                    r.global = aL[i++];
                    r.proc = aL[i++];
                    r.local = aL[i++];
                    r.patchType = aL[i++];
                    r.seed = aL[i++];
                    const label ncc = aL[i++];
                    r.ccStart = S.srcCC.size();
                    for (label k = 0; k < ncc; ++k) S.srcCC.push_back(aL[i++]);
                    r.ccEnd = S.srcCC.size();
                    const label np = aL[i++];
                    r.pStart = S.pairs.size();
                    for (label k = 0; k < np; ++k) {
                        PairSummary::Pair q{};
                        q.tgt = aL[i++];
                        const label fl = aL[i++];
                        q.add = (fl & 1) != 0;
                        q.inter = (fl & 2) != 0;
                        const label tp = aL[i++], tl = aL[i++], tt = aL[i++];
                        q.vol = aD[j++];
                        S.pairs.push_back(q);
                        tgtInfo[q.tgt] = Info{tp, tl, tt};
                    }
                    r.pEnd = S.pairs.size();
                    srcInfo[r.global] = Info{r.proc, r.local, r.patchType};
                    S.src.push_back(r);
                }
                // (Processors in rank order; the zone mesh orders by cell.)
                std::vector<std::size_t> order(S.src.size());
                std::iota(order.begin(), order.end(), std::size_t(0));
                std::sort(order.begin(), order.end(),
                          [&](std::size_t x, std::size_t y) { return S.src[x].global < S.src[y].global; });
                std::vector<PairSummary::Src> sorted;
                sorted.reserve(order.size());
                for (std::size_t k : order) sorted.push_back(S.src[k]);
                S.src.swap(sorted);
            }
            // The other zone's cells in the pairs: their cellCells.
            {
                std::vector<char> need(static_cast<std::size_t>(tgt.nCells()), 0);
                std::unordered_map<label, label> subOf;
                for (label c = 0; c < tgt.nCells(); ++c)
                    if (isOwn(tgt.cellMap[c])) subOf[part.cellGlobal[static_cast<std::size_t>(tgt.cellMap[c])]] = c;
                auto mark = [&](label g) {
                    const auto it = subOf.find(g);
                    if (it != subOf.end()) need[static_cast<std::size_t>(it->second)] = 1;
                };
                for (const PairSummary::Pair& q : S.pairs) mark(q.tgt);
                for (const PairSummary::Src& r : S.src)
                    if (r.seed >= 0) mark(r.seed);
                std::vector<label> L;
                for (label c = 0; c < tgt.nCells(); ++c) {
                    if (!need[static_cast<std::size_t>(c)]) continue;
                    L.push_back(part.cellGlobal[static_cast<std::size_t>(tgt.cellMap[c])]);
                    L.push_back(tgt.cellCellOffsets[c + 1] - tgt.cellCellOffsets[c]);
                    for (label k = tgt.cellCellOffsets[c]; k < tgt.cellCellOffsets[c + 1]; ++k)
                        L.push_back(part.cellGlobal[static_cast<std::size_t>(tgt.cellMap[tgt.cellCells[k]])]);
                }
                const std::vector<label> aL = parallel::allGathervOf(L);
                std::size_t i = 0;
                while (i < aL.size()) {
                    PairSummary::Tgt r{};
                    r.global = aL[i++];
                    const label ncc = aL[i++];
                    r.ccStart = S.tgtCC.size();
                    for (label k = 0; k < ncc; ++k) S.tgtCC.push_back(aL[i++]);
                    r.ccEnd = S.tgtCC.size();
                    const auto it = tgtInfo.find(r.global);
                    if (it != tgtInfo.end()) {
                        r.proc = it->second.proc;
                        r.local = it->second.local;
                        r.patchType = it->second.patchType;
                    } else {
                        r.proc = -1;  // a seed only: not in a list
                    }
                    S.tgtIndex[r.global] = S.tgt.size();
                    S.tgt.push_back(r);
                }
            }
            Lists srcToTgt, tgtToSrc;
            replayWalk(S, me, srcToTgt, tgtToSrc);
            // VELA_OVERSET_CVW_SORTED=1 (a gate's control): each cell's
            // donors by cell number instead of in the walk's order.
            static const bool sorted = [] {
                const char* v = std::getenv("VELA_OVERSET_CVW_SORTED");
                return v && std::string(v) == "1";
            }();
            if (sorted)
                for (Lists* l : {&srcToTgt, &tgtToSrc})
                    for (auto& [k, v] : *l) std::sort(v.begin(), v.end());
            combine(src, a, b, srcToTgt, tgtInfo);
            combine(tgt, b, a, tgtToSrc, srcInfo);
        }
    }

    const MeshGeometry& g = part.geometry;
    // Overset-patch cells: interpolated if the donors cover enough of them.
    for (label c = 0; c < nOwn; ++c) {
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
    if (static_cast<label>(previousCellTypes.size()) == nOwn) {
        for (label c = 0; c < nOwn; ++c) {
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

    // Cell values of the halo cells (one per processor face, then
    // scattered to the part's halo cells).
    const label nc = m.nCells;
    auto haloOf = [&](const std::vector<label>& ownV) {
        std::vector<label> send;
        for (const auto& pp : addr.procPatches) {
            const Patch& p = local.patches[pp.first];
            for (label f = p.start; f < p.start + p.size; ++f) send.push_back(ownV[local.owner[f]]);
        }
        const std::vector<label> recv = detail::swapAcrossProcessorFaces(local, addr, send);
        std::vector<label> all(ownV.begin(), ownV.end());
        all.resize(static_cast<std::size_t>(nc), 0);
        for (std::size_t k = 0; k < recv.size(); ++k) all[part.ghostCell[k]] = recv[k];
        return all;
    };
    auto fetch = [&](const std::vector<std::pair<int, label>>& want, const std::vector<label>& ownV, int tag) {
        std::vector<std::vector<label>> q(static_cast<std::size_t>(nr));
        for (const auto& w : want) q[w.first].push_back(w.second);
        const auto rq = detail::exchangeLists(q, tag);
        std::vector<std::vector<label>> ans(static_cast<std::size_t>(nr));
        for (int r = 0; r < nr; ++r)
            for (label c : rq[r]) ans[r].push_back(ownV[c]);
        const auto ra = detail::exchangeLists(ans, tag + 1);
        std::vector<std::size_t> pos(static_cast<std::size_t>(nr), 0);
        std::vector<label> res;
        for (const auto& w : want) res.push_back(ra[w.first][pos[w.first]++]);
        return res;
    };

    // findHoles: regions split by faces between holes and non-holes, joined
    // across processors.
    {
        const std::vector<label> types = haloOf(cellTypes);
        auto blockedFace = [&](label f) { return (types[m.owner[f]] == hole) != (types[m.neighbour[f]] == hole); };
        std::vector<label> region(static_cast<std::size_t>(nOwn), -1);
        label nRegions = 0;
        {
            std::vector<label> stack;
            for (label c0 = 0; c0 < nOwn; ++c0) {
                if (region[c0] >= 0) continue;
                region[c0] = nRegions;
                stack.push_back(c0);
                while (!stack.empty()) {
                    const label c = stack.back();
                    stack.pop_back();
                    for (label k = cellOff[c]; k < cellOff[c + 1]; ++k) {
                        const label f = cellFaces[k];
                        if (f >= ni || blockedFace(f)) continue;
                        const label o = m.owner[f] == c ? m.neighbour[f] : m.owner[f];
                        if (isOwn(o) && region[o] < 0) {
                            region[o] = nRegions;
                            stack.push_back(o);
                        }
                    }
                }
                ++nRegions;
            }
        }
        const std::vector<long long> nAll = parallel::allGather(static_cast<long long>(nRegions));
        std::vector<long long> first(nAll.size() + 1, 0);
        for (std::size_t r = 0; r < nAll.size(); ++r) first[r + 1] = first[r] + nAll[r];
        const long long myFirst = first[static_cast<std::size_t>(me)];
        std::vector<label> gReg(static_cast<std::size_t>(nOwn));
        for (label c = 0; c < nOwn; ++c) gReg[c] = static_cast<label>(myFirst + region[c]);
        const std::vector<label> gRegAll = haloOf(gReg);
        std::vector<long long> links;
        for (label f = 0; f < ni; ++f) {
            const label o = m.owner[f], n = m.neighbour[f];
            if (isOwn(o) && isOwn(n)) continue;
            if (blockedFace(f)) continue;
            links.push_back(gRegAll[o]);
            links.push_back(gRegAll[n]);
        }
        const std::vector<long long> allLinks = parallel::allGathervOf(links);
        const std::size_t nG = static_cast<std::size_t>(first.back());
        std::vector<long long> parent(nG);
        std::iota(parent.begin(), parent.end(), 0LL);
        auto findRoot = [&](long long x) {
            while (parent[static_cast<std::size_t>(x)] != x) {
                parent[static_cast<std::size_t>(x)] =
                    parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
                x = parent[static_cast<std::size_t>(x)];
            }
            return x;
        };
        for (std::size_t i = 0; i + 1 < allLinks.size(); i += 2) {
            const long long x = findRoot(allLinks[i]), y = findRoot(allLinks[i + 1]);
            if (x != y) parent[static_cast<std::size_t>(std::max(x, y))] = std::min(x, y);
        }
        std::vector<scalar> rtype(nG, 0);
        for (label f = 0; f < ni; ++f) {
            if (!blockedFace(f)) continue;
            for (label c : {m.owner[f], m.neighbour[f]}) {
                if (!isOwn(c) || types[c] == hole) continue;
                auto& v = rtype[static_cast<std::size_t>(findRoot(gReg[c]))];
                v = std::max(v, scalar(1));
            }
        }
        for (const Patch& p : m.patches) {
            if (p.type == "overset" || constraintPatchType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = m.owner[f];
                if (cellTypes[c] != hole) rtype[static_cast<std::size_t>(findRoot(gReg[c]))] = 2;
            }
        }
        parallel::max(rtype.data(), static_cast<int>(nG));
        // Overset patch cells with a donor in a region reaching a wall.
        std::vector<std::pair<int, label>> want;
        std::vector<label> wantCell;
        for (const Patch& p : m.patches) {
            if (p.type != "overset") continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = m.owner[f];
                for (const Donor& d : stencil[c]) {
                    want.push_back({static_cast<int>(d.proc), d.local});
                    wantCell.push_back(c);
                }
            }
        }
        while (true) {
            std::vector<label> cellRt(static_cast<std::size_t>(nOwn));
            for (label c = 0; c < nOwn; ++c)
                cellRt[c] = static_cast<label>(rtype[static_cast<std::size_t>(findRoot(gReg[c]))]);
            const std::vector<label> donorRt = fetch(want, cellRt, 7710);
            std::vector<scalar> raise(nG, 0);
            long long nChanged = 0;
            for (std::size_t i = 0; i < wantCell.size(); ++i) {
                const auto r = static_cast<std::size_t>(findRoot(gReg[wantCell[i]]));
                if (rtype[r] != 2 && donorRt[i] == 2 && raise[r] != 2) {
                    raise[r] = 2;
                    ++nChanged;
                }
            }
            if (parallel::sum(nChanged) == 0) break;
            parallel::max(raise.data(), static_cast<int>(nG));
            for (std::size_t r = 0; r < nG; ++r) rtype[r] = std::max(rtype[r], raise[r]);
        }
        for (label c = 0; c < nOwn; ++c)
            if (rtype[static_cast<std::size_t>(findRoot(gReg[c]))] == 1 && cellTypes[c] != hole) cellTypes[c] = hole;
    }

    // walkFront, one front step at a time on all processors.
    std::vector<scalar> weight(static_cast<std::size_t>(nOwn), 0);
    {
        const std::vector<label> types0 = haloOf(cellTypes);
        std::vector<char> isFront(static_cast<std::size_t>(nf), 0);
        for (const Patch& p : m.patches) {
            if (p.type != "overset") continue;
            for (label f = p.start; f < p.start + p.size; ++f) isFront[f] = 1;
        }
        for (label f = 0; f < ni; ++f)
            if ((types0[m.owner[f]] == hole) != (types0[m.neighbour[f]] == hole)) isFront[f] = 1;
        // Part faces across processor faces, by processor face (ghost) order.
        std::vector<label> procFace;
        for (const auto& pp : addr.procPatches) {
            const Patch& p = local.patches[pp.first];
            for (label f = p.start; f < p.start + p.size; ++f) procFace.push_back(-1);
        }
        for (label f = 0; f < nf; ++f) {
            const label lf = part.faceLocal[static_cast<std::size_t>(f)];
            if (lf < local.nInternalFaces()) continue;
            label k = 0;
            for (const auto& pp : addr.procPatches) {
                const Patch& p = local.patches[pp.first];
                if (lf >= p.start && lf < p.start + p.size) {
                    procFace[static_cast<std::size_t>(k + lf - p.start)] = f;
                    break;
                }
                k += p.size;
            }
        }
        scalar fraction = 1;
        auto anyFront = [&] {
            return parallel::any(std::any_of(isFront.begin(), isFront.end(), [](char x) { return x != 0; }));
        };
        while (fraction > kOfSmall && anyFront()) {
            std::vector<char> newFront(static_cast<std::size_t>(nf), 0);
            auto visit = [&](label c) {
                if (!isOwn(c) || cellTypes[c] == hole || !(weight[c] < fraction)) return;
                weight[c] = fraction;
                cellTypes[c] = interpolated;
                for (label k = cellOff[c]; k < cellOff[c + 1]; ++k) newFront[cellFaces[k]] = 1;
            };
            for (label f = 0; f < nf; ++f) {
                if (!isFront[f]) continue;
                visit(m.owner[f]);
                if (f < ni) visit(m.neighbour[f]);
            }
            std::vector<label> sendF;
            for (label f : procFace) sendF.push_back(newFront[f]);
            const std::vector<label> recvF = detail::swapAcrossProcessorFaces(local, addr, sendF);
            for (std::size_t k = 0; k < procFace.size(); ++k)
                if (recvF[k]) newFront[procFace[k]] = 1;
            isFront.swap(newFront);
            fraction -= layerRelax;
        }
    }

    // Normalise; keep stencils of interpolated cells only.
    out.stencilOffsets.assign(static_cast<std::size_t>(nOwn) + 1, 0);
    for (label c = 0; c < nOwn; ++c) {
        if (cellTypes[c] == interpolated && !(weight[c] < kOfSmall) && !stencil[c].empty()) {
            scalar sum = 0;
            for (scalar x : weights[c]) sum += x;
            for (std::size_t i = 0; i < stencil[c].size(); ++i) {
                out.stencilWeights.push_back(weights[c][i] / sum);
                out.stencilProc.push_back(static_cast<int>(stencil[c][i].proc));
                out.stencilLocal.push_back(stencil[c][i].local);
            }
            out.interpolationCells.push_back(c);
        } else if (cellTypes[c] == interpolated) {
            weight[c] = 0;
        }
        out.stencilOffsets[c + 1] = static_cast<label>(out.stencilProc.size());
    }
    {
        const std::vector<label> types = haloOf(cellTypes);
        for (label c : part.ghostCell) out.ghostTypes.push_back(types[c]);
    }
    for (std::size_t i = 0; i < out.stencilProc.size(); ++i)
        if (out.stencilProc[i] != me) out.remoteSlots.push_back({out.stencilProc[i], out.stencilLocal[i]});
    std::sort(out.remoteSlots.begin(), out.remoteSlots.end());
    out.remoteSlots.erase(std::unique(out.remoteSlots.begin(), out.remoteSlots.end()), out.remoteSlots.end());
    {
        std::vector<std::vector<label>> want(static_cast<std::size_t>(nr));
        for (const auto& sl : out.remoteSlots) want[sl.first].push_back(sl.second);
        out.sendCells = detail::exchangeLists(want, 7720);
        out.sendCells[me].clear();
    }
    out.cellTypes = std::move(cellTypes);
    out.interpolationWeight = std::move(weight);
    return out;
}

}  // namespace vela::overset
