// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The refinement decisions of OpenFOAM's dynamicRefineFvMesh (v1912): which
// cells a field selects for refinement and which split points for
// unrefinement, applied with HexRefinement.

#include <functional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "vela/mesh/hex_refinement.hpp"

namespace vela {

struct DynamicRefinementControls {
    label refineInterval = 1;
    std::string field;
    scalar lowerRefineLevel = 0;
    scalar upperRefineLevel = 0;
    scalar unrefineLevel = 0;
    label nBufferLayers = 0;
    label maxRefinement = 0;
    label maxCells = 0;
    // correctFluxes: (flux field, velocity field or "none").
    std::vector<std::pair<std::string, std::string>> correctFluxes;
    bool dumpLevel = false;
    // OpenFOAM.org's refiner (Foundation dialect): candidates are cells with
    // lower <= value <= upper, the buffer layers grow the candidates before
    // refining, and every split point without a candidate cell around it is
    // unrefined (no unrefineLevel).
    bool foundation = false;
    // OpenFOAM.org refiner `cellZone`: only the zone's cells are candidates
    // (the buffer layers and the unrefinement still reach every cell).
    std::string cellZone;
};

// A decomposed run where each processor refines its own mesh (v1912's
// dynamicRefineFvMesh in parallel): the exchanges across the processor
// patches, given by the caller. Without them the refinement is serial.
struct RefinementParallel {
    // Global sum over the processors.
    std::function<long long(long long)> sum;
    // Per boundary face (face - nInternalFaces): in, this side's value; out,
    // the value of the other side on processor faces (others unchanged).
    std::function<void(std::vector<label>&)> swapBoundary;
    // Whether boundary face f (a face label) is a processor face.
    std::function<bool(label)> processorFace;
    // Before a refine(): the processor faces and edges the other side
    // splits (HexRefinement::setExternalSplits), the new processor-face
    // points as the two sides agree on them (faceCentres).
    std::function<void(HexRefinement&, const std::vector<char>& refine, std::vector<Vec3>& faceCentres)> beforeRefine;
    // After it (and after an unrefine()): the processor faces in the order
    // of the owner side (processorPolyPatch::order), the map following.
    std::function<void(HexRefinement&, HexRefinementMap&)> afterRefine;
    // Before an unrefine(), with per point whether a cell of this side
    // keeps it as a corner (1, else 0): the processor-face points a cell of
    // any side keeps (HexRefinement::setExternalKeep).
    std::function<void(HexRefinement&, std::vector<label>& pointKept)> beforeUnrefine;
};

class DynamicRefinement {
public:
    DynamicRefinement(const PolyMesh& mesh, DynamicRefinementControls controls);
    // From a refined mesh without a refinement history (HexRefinement's
    // level constructor).
    DynamicRefinement(const PolyMesh& mesh, const std::vector<label>& cellLevel, const std::vector<label>& pointLevel,
                      DynamicRefinementControls controls);

    const DynamicRefinementControls& controls() const { return controls_; }
    // The cells of controls().cellZone on the current mesh (one flag per
    // cell), set before each update.
    void setZoneCells(std::vector<char> cells) { zoneCells_ = std::move(cells); }
    HexRefinement& hex() { return hex_; }
    const HexRefinement& hex() const { return hex_; }

    // One dynamicRefineFvMesh::update: refines the cells the field (cell
    // values on the current mesh) selects, then unrefines. After each
    // topology change `changed(map)` is called with the mesh already
    // changed, so that the caller maps its fields; the selection field is
    // mapped here. cellCentres/faceCentres(mesh) give the current geometry.
    // Logs OpenFOAM's lines to `log`. Returns true if the mesh changed.
    // `candidates` (one flag per cell), if given, replaces the selection
    // from the field (a decomposed run: each processor's own selection).
    bool update(std::vector<scalar> field,
                const std::function<void(const PolyMesh&, std::vector<Vec3>&, std::vector<Vec3>&)>& geometry,
                const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log,
                const std::vector<char>* candidates = nullptr);

    // The refinement candidates of a mesh: cells with a point whose value
    // (the plain mean of its cells' values) lies strictly inside
    // (lowerRefineLevel, upperRefineLevel).
    static std::vector<char> refinementCandidates(const PolyMesh& mesh, const std::vector<scalar>& field,
                                                  const DynamicRefinementControls& controls);

    // Maps cell values through a refinement map (children copy the parent,
    // merged cells take the mean of the old cells).
    template <class T>
    static std::vector<T> mapCells(const HexRefinementMap& map, const std::vector<T>& old) {
        std::vector<T> out(map.cellMap.size());
        for (std::size_t c = 0; c < out.size(); ++c) {
            if (map.cellMap[c] >= 0) {
                out[c] = old[static_cast<std::size_t>(map.cellMap[c])];
            } else {
                T sum = old[static_cast<std::size_t>(map.cellSources[c][0])];
                for (std::size_t k = 1; k < map.cellSources[c].size(); ++k) {
                    sum = sum + old[static_cast<std::size_t>(map.cellSources[c][k])];
                }
                out[c] = sum / scalar(map.cellSources[c].size());
            }
        }
        return out;
    }

    // Each processor refines its own mesh (see RefinementParallel).
    void setParallel(RefinementParallel p) { par_ = std::move(p); }
    // A step run after each refinement and unrefinement, after the
    // processors' one (e.g. a renumbering of the boundary faces).
    // A step run before each refinement, after the processors' one.
    void addBeforeRefine(std::function<void(HexRefinement&, const std::vector<char>&, std::vector<Vec3>&)> f) {
        par_.beforeRefine = [prev = std::move(par_.beforeRefine), f = std::move(f)](
                                HexRefinement& h, const std::vector<char>& r, std::vector<Vec3>& fc) {
            if (prev) prev(h, r, fc);
            f(h, r, fc);
        };
    }
    void addAfterChange(std::function<void(HexRefinement&, HexRefinementMap&)> f) {
        par_.afterRefine = [prev = std::move(par_.afterRefine), f = std::move(f)](HexRefinement& h, HexRefinementMap& m) {
            if (prev) prev(h, m);
            f(h, m);
        };
    }
    // HexRefinement::restore, on all processors together when parallel.
    void restore(const PolyMesh& target, const std::vector<label>& targetPointLevel) {
        if (!parallel()) return hex_.restore(target, targetPointLevel);
        HexRefinement::ReplaySync sync;
        sync.any = [this](bool v) { return par_.sum(v ? 1 : 0) > 0; };
        sync.before = par_.beforeRefine;
        sync.after = par_.afterRefine;
        hex_.restore(target, targetPointLevel, sync);
    }
    bool parallel() const { return static_cast<bool>(par_.sum); }

private:
    // consistentRefinement / extendMarkedCells with the processor faces.
    void consistentRefinement(std::vector<char>& refine) const;
    void extendMarked(std::vector<char>& marked) const;
    // The unrefinement of the selected split points (`unrefine`, by point),
    // made consistent across the processors when decomposed, logged and
    // applied; cellOff/cellPts are the current cells' points.
    bool unrefineSelected(const std::vector<label>& cellOff, const std::vector<label>& cellPts,
                          const std::vector<label>& split, std::vector<char>& unrefine,
                          const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log,
                          bool recordSplitPoints);
    long long globalSum(long long v) const { return par_.sum ? par_.sum(v) : v; }

    bool updateFoundation(const std::vector<scalar>& field,
                          const std::function<void(const PolyMesh&, std::vector<Vec3>&, std::vector<Vec3>&)>& geometry,
                          const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log);

    DynamicRefinementControls controls_;
    std::vector<char> zoneCells_;
    HexRefinement hex_;
    RefinementParallel par_;
};

}  // namespace vela
