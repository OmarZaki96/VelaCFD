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
    // The cells' points of the current mesh (kept for the unrefinement
    // below while the mesh does not change).
    CellPoints cp = cellPointLists(m0);
    std::vector<char> refineCell = candidates ? *candidates : candidatesFrom(cp, m0.points.size(), field, c);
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
        label n = 0;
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
