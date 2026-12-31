// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/dynamic_refinement.hpp"

#include <algorithm>
#include <limits>

namespace vela {

DynamicRefinement::DynamicRefinement(const PolyMesh& mesh, DynamicRefinementControls controls)
    : controls_(std::move(controls)), hex_(mesh) {}

DynamicRefinement::DynamicRefinement(const PolyMesh& mesh, const std::vector<label>& cellLevel,
                                     const std::vector<label>& pointLevel, DynamicRefinementControls controls)
    : controls_(std::move(controls)), hex_(mesh, cellLevel, pointLevel) {}

namespace {

// The points of each cell (its faces' points, sorted, no repeats) as flat
// lists: cell c holds pts[off[c] .. off[c+1]).
struct CellPoints {
    std::vector<label> off, pts;
};

CellPoints cellPointLists(const PolyMesh& m) {
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    std::vector<label> n(static_cast<std::size_t>(nc) + 1, 0);
    for (label f = 0; f < nf; ++f) {
        n[static_cast<std::size_t>(m.owner[f]) + 1] += m.faceSize(f);
        if (f < ni) n[static_cast<std::size_t>(m.neighbour[f]) + 1] += m.faceSize(f);
    }
    for (label c = 0; c < nc; ++c) n[static_cast<std::size_t>(c) + 1] += n[static_cast<std::size_t>(c)];
    std::vector<label> all(static_cast<std::size_t>(n.back()));
    std::vector<label> fill(n.begin(), n.end() - 1);
    for (label f = 0; f < nf; ++f) {
        const label* v = m.face(f);
        const label s = m.faceSize(f);
        label* o = all.data() + fill[static_cast<std::size_t>(m.owner[f])];
        for (label k = 0; k < s; ++k) o[k] = v[k];
        fill[static_cast<std::size_t>(m.owner[f])] += s;
        if (f < ni) {
            label* q = all.data() + fill[static_cast<std::size_t>(m.neighbour[f])];
            for (label k = 0; k < s; ++k) q[k] = v[k];
            fill[static_cast<std::size_t>(m.neighbour[f])] += s;
        }
    }
    CellPoints cp;
    cp.off.resize(static_cast<std::size_t>(nc) + 1);
    cp.pts.reserve(all.size() / 3);
    cp.off[0] = 0;
    for (label c = 0; c < nc; ++c) {
        label* b = all.data() + n[static_cast<std::size_t>(c)];
        label* e = all.data() + n[static_cast<std::size_t>(c) + 1];
        std::sort(b, e);
        e = std::unique(b, e);
        cp.pts.insert(cp.pts.end(), b, e);
        cp.off[static_cast<std::size_t>(c) + 1] = static_cast<label>(cp.pts.size());
    }
    return cp;
}

std::vector<char> candidatesFrom(const CellPoints& cp, std::size_t nPoints, const std::vector<scalar>& field,
                                 const DynamicRefinementControls& c) {
    const std::size_t nc = cp.off.size() - 1;
    std::vector<scalar> sum(nPoints, 0);
    std::vector<label> count(nPoints, 0);
    for (std::size_t ci = 0; ci < nc; ++ci) {
        for (label k = cp.off[ci]; k < cp.off[ci + 1]; ++k) {
            const label p = cp.pts[static_cast<std::size_t>(k)];
            sum[p] += field[ci];
            ++count[p];
        }
    }
    std::vector<scalar> pErr(nPoints);
    for (std::size_t p = 0; p < pErr.size(); ++p) {
        const scalar v = count[p] == 0 ? scalar(0) : sum[p] / scalar(count[p]);
        pErr[p] = std::min(v - c.lowerRefineLevel, c.upperRefineLevel - v);
    }
    std::vector<char> out(nc, 0);
    for (std::size_t ci = 0; ci < nc; ++ci) {
        scalar e = -std::numeric_limits<scalar>::max();
        for (label k = cp.off[ci]; k < cp.off[ci + 1]; ++k) e = std::max(e, pErr[cp.pts[static_cast<std::size_t>(k)]]);
        if (e > 0) out[ci] = 1;
    }
    return out;
}

// Face-neighbour layer around marked cells (dynamicRefineFvMesh::extendMarkedCells),
// across cyclic patches too.
void extendMarked(const HexRefinement& hex, std::vector<char>& marked) {
    const PolyMesh& m = hex.mesh();
    std::vector<char> out = marked;
    hex.forCoupledCells([&](label a, label b) {
        if (marked[a] || marked[b]) out[a] = out[b] = 1;
    });
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        if (marked[m.owner[f]] || marked[m.neighbour[f]]) {
            out[m.owner[f]] = 1;
            out[m.neighbour[f]] = 1;
        }
    }
    marked.swap(out);
}

}  // namespace

void DynamicRefinement::consistentRefinement(std::vector<char>& refine) const {
    // hexRef8::consistentRefinement: the processor faces compare with the
    // other side's level after refinement, until no processor adds cells.
    for (;;) {
        hex_.consistentRefinement(refine);
        if (!parallel()) return;
        const PolyMesh& m = hex_.mesh();
        const label nInt = m.nInternalFaces();
        const auto& level = hex_.cellLevel();
        std::vector<label> b(static_cast<std::size_t>(m.nFaces() - nInt));
        for (label f = nInt; f < m.nFaces(); ++f) {
            const label o = m.owner[f];
            b[static_cast<std::size_t>(f - nInt)] = level[o] + (refine[o] ? 1 : 0);
        }
        std::vector<label> other = b;
        par_.swapBoundary(other);
        bool added = false;
        for (label f = nInt; f < m.nFaces(); ++f) {
            if (!par_.processorFace(f)) continue;
            const label o = m.owner[f];
            const std::size_t k = static_cast<std::size_t>(f - nInt);
            if (!refine[o] && other[k] > b[k] + 1 && !hex_.isProtected(o)) {
                refine[o] = 1;
                added = true;
            }
        }
        if (par_.sum(added ? 1 : 0) == 0) return;
    }
}

void DynamicRefinement::extendMarked(std::vector<char>& marked) const {
    // extendMarkedCells: the faces of marked cells, synced across the
    // processor faces (orEqOp), mark the cells using them.
    std::vector<label> other;
    const PolyMesh& m = hex_.mesh();
    const label nInt = m.nInternalFaces();
    if (parallel()) {
        other.resize(static_cast<std::size_t>(m.nFaces() - nInt));
        for (label f = nInt; f < m.nFaces(); ++f) other[static_cast<std::size_t>(f - nInt)] = marked[m.owner[f]];
        par_.swapBoundary(other);
    }
    vela::extendMarked(hex_, marked);
    if (!parallel()) return;
    for (label f = nInt; f < m.nFaces(); ++f)
        if (par_.processorFace(f) && other[static_cast<std::size_t>(f - nInt)]) marked[m.owner[f]] = 1;
}

std::vector<char> DynamicRefinement::refinementCandidates(const PolyMesh& m, const std::vector<scalar>& field,
                                                          const DynamicRefinementControls& c) {
    return candidatesFrom(cellPointLists(m), m.points.size(), field, c);
}

bool DynamicRefinement::update(
    std::vector<scalar> field,
    const std::function<void(const PolyMesh&, std::vector<Vec3>&, std::vector<Vec3>&)>& geometry,
    const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log,
    const std::vector<char>* candidates) {
    const DynamicRefinementControls& c = controls_;
    bool hasChanged = false;

    // Candidates: cells with a point whose (cell-averaged) value lies
    // strictly inside (lower, upper). A decomposed run gives them: v1912
    // averages over each processor's own cells.
    const PolyMesh& m0 = hex_.mesh();
    const label nCells = m0.nCells;
    if (c.foundation) return updateFoundation(field, geometry, changed, log);
    // The cells' points of the current mesh (kept for the unrefinement
    // below while the mesh does not change).
    CellPoints cp = cellPointLists(m0);
    std::vector<char> refineCell = candidates ? *candidates : candidatesFrom(cp, m0.points.size(), field, c);
    // (Decomposed: the counts over all processors.)
    const long long nTotal = globalSum(nCells);
    if (nTotal < c.maxCells) {
        const auto& level = hex_.cellLevel();
        label nLocalCandidates = 0;
        for (label ci = 0; ci < nCells; ++ci) nLocalCandidates += refineCell[ci] ? 1 : 0;
        const long long nCandidates = globalSum(nLocalCandidates);
        const long long nTotToRefine = (c.maxCells - nTotal) / 7;
        std::vector<char> toRefine(static_cast<std::size_t>(nCells), 0);
        if (nCandidates < nTotToRefine) {
            for (label ci = 0; ci < nCells; ++ci) {
                if (refineCell[ci] && level[ci] < c.maxRefinement) toRefine[ci] = 1;
            }
        } else if (parallel()) {
            // As OpenFOAM: the candidates level by level, until the
            // processors together have more than the cells allowed.
            long long n = 0;
            for (label lev = 0; lev < c.maxRefinement; ++lev) {
                for (label ci = 0; ci < nCells; ++ci) {
                    if (refineCell[ci] && level[ci] == lev) {
                        toRefine[ci] = 1;
                        ++n;
                    }
                }
                if (globalSum(n) > nTotToRefine) break;
            }
        } else {
            // Truncate, lowest levels first.
            label n = 0;
            for (label lev = 0; lev < c.maxRefinement && n < nTotToRefine; ++lev) {
                for (label ci = 0; ci < nCells && n < nTotToRefine; ++ci) {
                    if (refineCell[ci] && level[ci] == lev) {
                        toRefine[ci] = 1;
                        ++n;
                    }
                }
            }
        }
        consistentRefinement(toRefine);
        std::vector<label> cells;
        for (label ci = 0; ci < nCells; ++ci) {
            if (toRefine[ci]) cells.push_back(ci);
        }
        const long long nSelected = globalSum(static_cast<long long>(cells.size()));
        log << "Selected " << nSelected << " cells for refinement out of " << nTotal << ".\n";
        if (nSelected > 0) {
            std::vector<Vec3> cc, fc;
            geometry(hex_.mesh(), cc, fc);
            if (par_.beforeRefine) par_.beforeRefine(hex_, toRefine, fc);
            HexRefinementMap map = hex_.refine(cells, cc, fc);
            if (par_.afterRefine) par_.afterRefine(hex_, map);
            log << "Refined from " << nTotal << " to " << globalSum(hex_.mesh().nCells) << " cells.\n";
            field = mapCells(map, field);
            // Children of refined cells are protected from unrefinement; the
            // cell keeping the parent's index keeps the parent's mark.
            std::vector<char> nr(map.cellMap.size(), 0);
            for (std::size_t ci = 0; ci < nr.size(); ++ci) {
                nr[ci] = map.addedCell[ci] ? 1 : refineCell[static_cast<std::size_t>(map.cellMap[ci])];
            }
            refineCell.swap(nr);
            for (label i = 0; i < c.nBufferLayers; ++i) extendMarked(refineCell);
            changed(map);
            hasChanged = true;
            cp = cellPointLists(hex_.mesh());
        }
    }

    {
        const std::vector<label> split = hex_.splitPoints();
        // Cells of each point, ascending (HexRefinement::pointCells).
        const std::size_t np = hex_.mesh().points.size();
        std::vector<label> pcOff(np + 1, 0), pcCells(cp.pts.size());
        for (label p : cp.pts) ++pcOff[static_cast<std::size_t>(p) + 1];
        for (std::size_t p = 0; p < np; ++p) pcOff[p + 1] += pcOff[p];
        {
            std::vector<label> fill(pcOff.begin(), pcOff.end() - 1);
            const std::size_t nc = cp.off.size() - 1;
            for (std::size_t ci = 0; ci < nc; ++ci)
                for (label k = cp.off[ci]; k < cp.off[ci + 1]; ++k)
                    pcCells[static_cast<std::size_t>(
                        fill[static_cast<std::size_t>(cp.pts[static_cast<std::size_t>(k)])]++)] =
                        static_cast<label>(ci);
        }
        std::vector<char> unrefine(np, 0);
        for (label p : split) {
            scalar mx = -std::numeric_limits<scalar>::max();
            bool marked = false;
            for (label j = pcOff[static_cast<std::size_t>(p)]; j < pcOff[static_cast<std::size_t>(p) + 1]; ++j) {
                const label ci = pcCells[static_cast<std::size_t>(j)];
                mx = std::max(mx, field[ci]);
                marked = marked || refineCell[ci];
            }
            if (mx < c.unrefineLevel && !marked) unrefine[p] = 1;
        }
        hasChanged = unrefineSelected(cp.off, cp.pts, split, unrefine, changed, log, false) || hasChanged;
    }
    return hasChanged;
}

bool DynamicRefinement::unrefineSelected(const std::vector<label>& cellOff, const std::vector<label>& cellPts,
                                         const std::vector<label>& split, std::vector<char>& unrefine,
                                         const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log,
                                         bool recordSplitPoints) {
    // The split point of each cell (a child cell has its parent's split
    // point as a corner, and no other).
    const std::size_t nc = cellOff.size() - 1;
    std::vector<label> splitOfCell;
    if (parallel()) {
        std::vector<char> isSplit(hex_.mesh().points.size(), 0);
        for (label p : split) isSplit[static_cast<std::size_t>(p)] = 1;
        splitOfCell.assign(nc, -1);
        for (std::size_t ci = 0; ci < nc; ++ci)
            for (label k = cellOff[ci]; k < cellOff[ci + 1]; ++k) {
                const label q = cellPts[static_cast<std::size_t>(k)];
                if (isSplit[static_cast<std::size_t>(q)]) splitOfCell[ci] = q;
            }
    }
    const auto merging = [&](label ci) {
        const label p = splitOfCell[static_cast<std::size_t>(ci)];
        return p >= 0 && unrefine[static_cast<std::size_t>(p)];
    };
    bool hasChanged = false;
    for (;;) {
        hex_.consistentUnrefinement(unrefine);
        if (!parallel()) break;
        // hexRef8::consistentUnrefinement across the processor faces:
        // a cell that would end up two levels below the cell across
        // keeps its children.
        const PolyMesh& m = hex_.mesh();
        const label nInt = m.nInternalFaces();
        const auto& level = hex_.cellLevel();
        std::vector<label> b(static_cast<std::size_t>(m.nFaces() - nInt));
        for (label f = nInt; f < m.nFaces(); ++f)
            b[static_cast<std::size_t>(f - nInt)] = level[m.owner[f]] - (merging(m.owner[f]) ? 1 : 0);
        std::vector<label> other = b;
        par_.swapBoundary(other);
        bool kept = false;
        for (label f = nInt; f < m.nFaces(); ++f) {
            const std::size_t k = static_cast<std::size_t>(f - nInt);
            if (!par_.processorFace(f) || b[k] >= other[k] - 1) continue;
            const label p = splitOfCell[static_cast<std::size_t>(m.owner[f])];
            if (p >= 0 && unrefine[static_cast<std::size_t>(p)]) {
                unrefine[static_cast<std::size_t>(p)] = 0;
                kept = true;
            }
        }
        if (par_.sum(kept ? 1 : 0) == 0) break;
    }
    std::vector<label> points;
    for (label p : split) {
        if (unrefine[p]) points.push_back(p);
    }
    const long long nPoints = globalSum(static_cast<long long>(points.size()));
    log << "Selected " << nPoints << " split points out of a possible "
        << globalSum(static_cast<long long>(split.size())) << ".\n";
    if (nPoints > 0) {
        const long long before = globalSum(hex_.mesh().nCells);
        if (par_.beforeUnrefine) {
            // The corners of the cells after the unrefinement: a cell's
            // points up to its new level.
            const auto& level = hex_.cellLevel();
            const auto& pointLevel = hex_.pointLevel();
            std::vector<label> kept(hex_.mesh().points.size(), 0);
            for (std::size_t ci = 0; ci < nc; ++ci) {
                const label nl = level[ci] - (merging(static_cast<label>(ci)) ? 1 : 0);
                for (label k = cellOff[ci]; k < cellOff[ci + 1]; ++k) {
                    const label q = cellPts[static_cast<std::size_t>(k)];
                    if (pointLevel[static_cast<std::size_t>(q)] <= nl) kept[static_cast<std::size_t>(q)] = 1;
                }
            }
            par_.beforeUnrefine(hex_, kept);
        }
        HexRefinementMap map = hex_.unrefine(points);
        if (par_.afterRefine) par_.afterRefine(hex_, map);
        if (recordSplitPoints) map.splitPoints = points;
        log << "Unrefined from " << before << " to " << globalSum(hex_.mesh().nCells) << " cells.\n";
        changed(map);
        hasChanged = true;
    }
    return hasChanged;
}

// OpenFOAM.org's fvMeshTopoChangers::refiner::update.
bool DynamicRefinement::updateFoundation(
    const std::vector<scalar>& field,
    const std::function<void(const PolyMesh&, std::vector<Vec3>&, std::vector<Vec3>&)>& geometry,
    const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log) {
    const DynamicRefinementControls& c = controls_;
    bool hasChanged = false;
    const label nCells = hex_.mesh().nCells;
    // Candidates: cells whose own value lies in [lower, upper], grown by the
    // buffer layers; they are also kept from unrefinement. (Decomposed: the
    // counts over all processors, as OpenFOAM's returnReduce.)
    std::vector<char> refineCell(static_cast<std::size_t>(nCells), 0);
    for (label ci = 0; ci < nCells; ++ci) {
        const scalar v = field[static_cast<std::size_t>(ci)];
        if (!zoneCells_.empty() && !zoneCells_[static_cast<std::size_t>(ci)]) continue;
        // error() is -1 outside [lower, upper]; candidates have an error > 0.
        if (std::min(v - c.lowerRefineLevel, c.upperRefineLevel - v) > 0) refineCell[ci] = 1;
    }
    for (label i = 0; i < c.nBufferLayers; ++i) extendMarked(refineCell);
    const long long nTotal = globalSum(nCells);
    if (nTotal < c.maxCells) {
        const auto& level = hex_.cellLevel();
        std::vector<char> refinable = refineCell;
        label nLocal = 0;
        for (label ci = 0; ci < nCells; ++ci) {
            if (level[ci] >= c.maxRefinement) refinable[ci] = 0;
            nLocal += refinable[ci] ? 1 : 0;
        }
        const long long nCandidates = globalSum(nLocal);
        const long long nTotToRefine = (c.maxCells - nTotal) / 7;
        std::vector<char> toRefine(static_cast<std::size_t>(nCells), 0);
        if (nCandidates < nTotToRefine) {
            toRefine = refinable;
        } else {
            // Truncated whole levels at a time, lowest first.
            long long n = 0;
            for (label lev = 0; lev < c.maxRefinement; ++lev) {
                for (label ci = 0; ci < nCells; ++ci) {
                    if (refinable[ci] && level[ci] == lev) {
                        toRefine[ci] = 1;
                        ++n;
                    }
                }
                if (globalSum(n) > nTotToRefine) break;
            }
        }
        consistentRefinement(toRefine);
        std::vector<label> cells;
        for (label ci = 0; ci < nCells; ++ci) {
            if (toRefine[ci]) cells.push_back(ci);
        }
        const long long nSelected = globalSum(static_cast<long long>(cells.size()));
        log << "Selected " << nSelected << " cells for refinement out of " << nTotal << ".\n";
        if (nSelected > 0) {
            std::vector<Vec3> cc, fc;
            geometry(hex_.mesh(), cc, fc);
            if (par_.beforeRefine) par_.beforeRefine(hex_, toRefine, fc);
            HexRefinementMap map = hex_.refine(cells, cc, fc);
            if (par_.afterRefine) par_.afterRefine(hex_, map);
            log << "Refined from " << nTotal << " to " << globalSum(hex_.mesh().nCells) << " cells.\n";
            changed(map);
            hasChanged = true;
        }
    }
    {
        // OpenFOAM keeps the marks of the cells before the refinement by
        // label: a refined cell's child that kept its index keeps its mark,
        // the others have none.
        const std::vector<label> split = hex_.splitPoints();
        const auto pc = hex_.pointCells();
        std::vector<char> unrefine(pc.size(), 0);
        for (label p : split) {
            bool marked = false;
            for (label ci : pc[p]) marked = marked || (ci < nCells && refineCell[ci]);
            if (!marked) unrefine[p] = 1;
        }
        const CellPoints cp = cellPointLists(hex_.mesh());
        hasChanged = unrefineSelected(cp.off, cp.pts, split, unrefine, changed, log, true) || hasChanged;
    }
    return hasChanged;
}

}  // namespace vela
