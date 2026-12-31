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

private:
    bool updateFoundation(const std::vector<scalar>& field,
                          const std::function<void(const PolyMesh&, std::vector<Vec3>&, std::vector<Vec3>&)>& geometry,
                          const std::function<void(const HexRefinementMap&)>& changed, std::ostream& log);

    DynamicRefinementControls controls_;
    std::vector<char> zoneCells_;
    HexRefinement hex_;
};

}  // namespace vela
