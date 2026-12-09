// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/dynamic_refinement.hpp"

#include <algorithm>
#include <limits>

namespace vela {

DynamicRefinement::DynamicRefinement(const PolyMesh& mesh, DynamicRefinementControls controls)
    : controls_(std::move(controls)), hex_(mesh) {}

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

bool DynamicRefinement::update(
    std::vector<scalar> field,
    const std::function<void(const PolyMesh&, std::vector<Vec3>&, std::vector<Vec3>&)>& geometry,
    const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log) {
    const DynamicRefinementControls& c = controls_;
    bool hasChanged = false;

    // Candidates: cells with a point whose (cell-averaged) value lies
    // strictly inside (lower, upper).
    const PolyMesh& m0 = hex_.mesh();
    const label nCells = m0.nCells;
    std::vector<char> refineCell(static_cast<std::size_t>(nCells), 0);
    {
        const auto pc = hex_.pointCells();
        std::vector<scalar> pErr(pc.size());
        for (std::size_t p = 0; p < pc.size(); ++p) {
            scalar s = 0;
            for (label ci : pc[p]) s += field[ci];
            const scalar v = pc[p].empty() ? scalar(0) : s / scalar(pc[p].size());
            pErr[p] = std::min(v - c.lowerRefineLevel, c.upperRefineLevel - v);
        }
        const auto cp = hex_.cellPoints();
        for (label ci = 0; ci < nCells; ++ci) {
            scalar e = -std::numeric_limits<scalar>::max();
            for (label p : cp[ci]) e = std::max(e, pErr[p]);
            if (e > 0) refineCell[ci] = 1;
        }
    }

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

}  // namespace vela
