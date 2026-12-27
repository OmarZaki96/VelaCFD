// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Overset (chimera) cell-cell stencils, as OpenFOAM v1912's
// cellCellStencils (oversetInterpolation method inverseDistance).
//
// Every cell belongs to a mesh zone (the zoneID field). Each cell is
// classified as calculated (solved normally), interpolated (its value comes
// from donor cells of another zone) or hole (not solved, outside the flow of
// its zone). Interpolated cells get a stencil of donor cells and weights.

#include <array>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::overset {

// OpenFOAM's cellCellStencil::cellType values (also the written cellTypes).
enum CellType : label { calculated = 0, interpolated = 1, hole = 2, porous = 4 };

// The oversetInterpolation dictionary of system/fvSchemes.
struct InverseDistanceSettings {
    // inverseDistance, cellVolumeWeight or leastSquares (the
    // inverseDistance stencil with least-squares weights).
    std::string method{"inverseDistance"};
    scalar layerRelax{1};
    scalar tolerance{1e-10};
    bool hasSearchBox{false};
    Vec3 searchBoxMin{};
    Vec3 searchBoxMax{};
    bool hasSearchBoxDivisions{false};
    std::array<label, 3> searchBoxDivisions{1, 1, 1};
    // OpenFOAM v2412 holeLayers/useLayer: the holes grow by useLayer - 1
    // face-neighbour layers before the fringe is placed (1 = no growth).
    label holeLayers{0};
    label useLayer{1};
    // OpenFOAM v2412: an interpolated cell whose nearest donor is a hole
    // (or, without allowInterpolatedDonors, an interpolated cell) becomes
    // POROUS: no stencil, solved like a calculated cell.
    bool porousDonors{false};
    bool allowInterpolatedDonors{true};
    // trackingInverseDistance: voxelMeshSearch's voxel indexing.
    bool tracking{false};
};

// The result of a stencil update.
struct CellCellStencil {
    std::vector<label> cellTypes;             // CellType per cell
    std::vector<label> interpolationCells;    // interpolated cells, increasing
    std::vector<label> stencilOffsets;        // nCells+1 (CSR over cells)
    std::vector<label> stencilCells;          // donor cells
    std::vector<scalar> stencilWeights;       // donor weights (sum 1)
    std::vector<scalar> interpolationWeight;  // cellInterpolationWeight
    std::array<label, 3> voxels{1, 1, 1};     // search-box divisions used
    label nZones{0};
    std::vector<label> nCellsPerZone;

    label count(CellType t) const;
};

// True for the patch types OpenFOAM treats as constraint types (empty,
// symmetry, wedge, cyclic, processor, ...); "overset" is not one.
bool constraintPatchType(const std::string& type);

// inverseDistance stencil update. previousCellTypes is the result of the
// previous update (or the cellTypes field read at start-up); empty = all
// calculated. Serial meshes only.
CellCellStencil inverseDistance(const PolyMesh& mesh, const MeshGeometry& geometry, const std::vector<label>& zoneID,
                                const std::vector<label>& previousCellTypes, const InverseDistanceSettings& settings);

// cellVolumeWeight stencil update (donors: the overlapping cells of other
// zones, weighted by overlap volume). Serial meshes only.
CellCellStencil cellVolumeWeight(const PolyMesh& mesh, const MeshGeometry& geometry, const std::vector<label>& zoneID,
                                 const std::vector<label>& previousCellTypes, scalar layerRelax);

}  // namespace vela::overset
