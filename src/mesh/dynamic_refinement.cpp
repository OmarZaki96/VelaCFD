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

std::vector<char> DynamicRefinement::refinementCandidates(const PolyMesh& m, const std::vector<scalar>& field,
                                                          const DynamicRefinementControls& c) {
    std::vector<std::vector<label>> cp(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nFaces(); ++f) {
        const label* v = m.face(f);
        for (label k = 0; k < m.faceSize(f); ++k) {
            cp[m.owner[f]].push_back(v[k]);
            if (f < m.nInternalFaces()) cp[m.neighbour[f]].push_back(v[k]);
        }
    }
    std::vector<scalar> sum(m.points.size(), 0);
    std::vector<label> count(m.points.size(), 0);
    for (std::size_t ci = 0; ci < cp.size(); ++ci) {
        auto& l = cp[ci];
        std::sort(l.begin(), l.end());
        l.erase(std::unique(l.begin(), l.end()), l.end());
        for (label p : l) {
            sum[p] += field[ci];
            ++count[p];
        }
    }
    std::vector<scalar> pErr(m.points.size());
    for (std::size_t p = 0; p < pErr.size(); ++p) {
        const scalar v = count[p] == 0 ? scalar(0) : sum[p] / scalar(count[p]);
        pErr[p] = std::min(v - c.lowerRefineLevel, c.upperRefineLevel - v);
    }
    std::vector<char> out(cp.size(), 0);
    for (std::size_t ci = 0; ci < cp.size(); ++ci) {
        scalar e = -std::numeric_limits<scalar>::max();
        for (label p : cp[ci]) e = std::max(e, pErr[p]);
        if (e > 0) out[ci] = 1;
    }
    return out;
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
    std::vector<char> refineCell = candidates ? *candidates : refinementCandidates(m0, field, c);
    if (nCells < c.maxCells) {
        const auto& level = hex_.cellLevel();
        label nCandidates = 0;
        for (label ci = 0; ci < nCells; ++ci) nCandidates += refineCell[ci] ? 1 : 0;
        const label nTotToRefine = (c.maxCells - nCells) / 7;
        std::vector<char> toRefine(static_cast<std::size_t>(nCells), 0);
        if (nCandidates < nTotToRefine) {
            for (label ci = 0; ci < nCells; ++ci) {
                if (refineCell[ci] && level[ci] < c.maxRefinement) toRefine[ci] = 1;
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
        hex_.consistentRefinement(toRefine);
        std::vector<label> cells;
        for (label ci = 0; ci < nCells; ++ci) {
            if (toRefine[ci]) cells.push_back(ci);
        }
        log << "Selected " << cells.size() << " cells for refinement out of " << nCells << ".\n";
        if (!cells.empty()) {
            std::vector<Vec3> cc, fc;
            geometry(hex_.mesh(), cc, fc);
            const HexRefinementMap map = hex_.refine(cells, cc, fc);
            log << "Refined from " << nCells << " to " << hex_.mesh().nCells << " cells.\n";
            field = mapCells(map, field);
            // Children of refined cells are protected from unrefinement; the
            // cell keeping the parent's index keeps the parent's mark.
            std::vector<char> nr(map.cellMap.size(), 0);
            for (std::size_t ci = 0; ci < nr.size(); ++ci) {
                nr[ci] = map.addedCell[ci] ? 1 : refineCell[static_cast<std::size_t>(map.cellMap[ci])];
            }
            refineCell.swap(nr);
            for (label i = 0; i < c.nBufferLayers; ++i) extendMarked(hex_, refineCell);
            changed(map);
            hasChanged = true;
        }
    }

    {
        const std::vector<label> split = hex_.splitPoints();
        const auto pc = hex_.pointCells();
        std::vector<char> unrefine(pc.size(), 0);
        label n = 0;
        for (label p : split) {
            scalar mx = -std::numeric_limits<scalar>::max();
            bool marked = false;
            for (label ci : pc[p]) {
                mx = std::max(mx, field[ci]);
                marked = marked || refineCell[ci];
            }
            if (mx < c.unrefineLevel && !marked) unrefine[p] = 1;
        }
        hex_.consistentUnrefinement(unrefine);
        std::vector<label> points;
        for (label p : split) {
            if (unrefine[p]) points.push_back(p);
        }
        n = static_cast<label>(points.size());
        log << "Selected " << n << " split points out of a possible " << split.size() << ".\n";
        if (n > 0) {
            const label before = hex_.mesh().nCells;
            const HexRefinementMap map = hex_.unrefine(points);
            log << "Unrefined from " << before << " to " << hex_.mesh().nCells << " cells.\n";
            changed(map);
            hasChanged = true;
        }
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
    // buffer layers; they are also kept from unrefinement.
    std::vector<char> refineCell(static_cast<std::size_t>(nCells), 0);
    for (label ci = 0; ci < nCells; ++ci) {
        const scalar v = field[static_cast<std::size_t>(ci)];
        if (std::min(v - c.lowerRefineLevel, c.upperRefineLevel - v) >= 0) refineCell[ci] = 1;
    }
    for (label i = 0; i < c.nBufferLayers; ++i) extendMarked(hex_, refineCell);
    if (nCells < c.maxCells) {
        const auto& level = hex_.cellLevel();
        std::vector<char> refinable = refineCell;
        label nCandidates = 0;
        for (label ci = 0; ci < nCells; ++ci) {
            if (level[ci] >= c.maxRefinement) refinable[ci] = 0;
            nCandidates += refinable[ci] ? 1 : 0;
        }
        const label nTotToRefine = (c.maxCells - nCells) / 7;
        std::vector<char> toRefine(static_cast<std::size_t>(nCells), 0);
        if (nCandidates < nTotToRefine) {
            toRefine = refinable;
        } else {
            // Truncated whole levels at a time, lowest first.
            label n = 0;
            for (label lev = 0; lev < c.maxRefinement; ++lev) {
                for (label ci = 0; ci < nCells; ++ci) {
                    if (refinable[ci] && level[ci] == lev) {
                        toRefine[ci] = 1;
                        ++n;
                    }
                }
                if (n > nTotToRefine) break;
            }
        }
        hex_.consistentRefinement(toRefine);
        std::vector<label> cells;
        for (label ci = 0; ci < nCells; ++ci) {
            if (toRefine[ci]) cells.push_back(ci);
        }
        log << "Selected " << cells.size() << " cells for refinement out of " << nCells << ".\n";
        if (!cells.empty()) {
            std::vector<Vec3> cc, fc;
            geometry(hex_.mesh(), cc, fc);
            const HexRefinementMap map = hex_.refine(cells, cc, fc);
            log << "Refined from " << nCells << " to " << hex_.mesh().nCells << " cells.\n";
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
        hex_.consistentUnrefinement(unrefine);
        std::vector<label> points;
        for (label p : split) {
            if (unrefine[p]) points.push_back(p);
        }
        log << "Selected " << points.size() << " split points out of a possible " << split.size() << ".\n";
        if (!points.empty()) {
            const label before = hex_.mesh().nCells;
            HexRefinementMap map = hex_.unrefine(points);
            map.splitPoints = points;
            log << "Unrefined from " << before << " to " << hex_.mesh().nCells << " cells.\n";
            changed(map);
            hasChanged = true;
        }
    }
    return hasChanged;
}

}  // namespace vela
