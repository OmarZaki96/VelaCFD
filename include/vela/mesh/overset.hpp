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
#include <utility>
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

// Decomposed runs: one processor's part of the mesh and decomposePar's
// addressing (the processor's cells, faces and points in the undecomposed
// numbering).
struct ProcessorAddressing {
    std::vector<label> cellAddr;   // own cell -> undecomposed cell
    std::vector<label> faceAddr;   // own face -> undecomposed face
    std::vector<char> faceFlip;    // own face is the undecomposed face reversed
    std::vector<label> pointAddr;  // own point -> undecomposed point
    // The processor patches: patch index, neighbouring rank.
    std::vector<std::pair<label, int>> procPatches;
};

// A processor's cells with a one-cell halo across its processor faces, set
// out so that every own cell sees the same faces, in the same order and
// orientation, as in the undecomposed mesh: faces between two cells of the
// part (own-own and own-halo, by undecomposed face), then the own cells'
// boundary faces (by undecomposed face). Own cells come first (the
// processor's numbering), then one cell per distinct halo cell, which has
// only its faces with own cells; its centre is the one its own processor
// computes. The search runs on this part as it would on the whole mesh.
struct SearchPart {
    PolyMesh mesh;
    MeshGeometry geometry;
    label nOwn{0};
    std::vector<label> cellGlobal;  // part cell -> undecomposed cell
    std::vector<int> cellProc;      // part cell -> its processor
    std::vector<label> cellLocal;   // part cell -> cell on its processor
    std::vector<label> zoneID;      // part cell -> zone
    std::vector<label> faceGlobal;  // part face -> undecomposed face
    std::vector<label> faceLocal;   // part face -> processor face
    // Per processor face of the local mesh (patch after patch, as the
    // ghost slots): the part's halo cell across it.
    std::vector<label> ghostCell;
};

// Builds the part from the processor's current mesh. Collective.
SearchPart buildSearchPart(const PolyMesh& local, const ProcessorAddressing& addr, const std::vector<label>& zoneID);

// The decomposed inverseDistance update: the same stencil as
// inverseDistance on the undecomposed mesh, computed by each processor for
// its own cells. Donors are named by processor and cell on it. Collective.
struct DistributedStencil {
    std::vector<label> cellTypes;             // own cells
    std::vector<scalar> interpolationWeight;  // own cells
    std::vector<label> interpolationCells;    // own cells, increasing
    std::vector<label> stencilOffsets;        // own cells + 1
    std::vector<int> stencilProc;             // donor processor
    std::vector<label> stencilLocal;          // donor cell on its processor
    std::vector<scalar> stencilWeights;
    std::vector<label> ghostTypes;  // per processor face: the type of the cell across
    // The donors on other processors, sorted (processor, cell there), and
    // per processor the own cells it needs, in its order of these slots.
    std::vector<std::pair<int, label>> remoteSlots;
    std::vector<std::vector<label>> sendCells;
    std::array<label, 3> voxels{1, 1, 1};
    label nZones{0};
    std::vector<label> nCellsPerZone;
};
DistributedStencil inverseDistanceDistributed(const PolyMesh& local, const ProcessorAddressing& addr,
                                              const std::vector<label>& zoneID,
                                              const std::vector<label>& previousCellTypes,
                                              const InverseDistanceSettings& settings);

// cellVolumeWeight stencil update (donors: the overlapping cells of other
// zones, weighted by overlap volume). Serial meshes only.
CellCellStencil cellVolumeWeight(const PolyMesh& mesh, const MeshGeometry& geometry, const std::vector<label>& zoneID,
                                 const std::vector<label>& previousCellTypes, scalar layerRelax);

// The decomposed cellVolumeWeight update: the same stencil as
// cellVolumeWeight on the undecomposed mesh, computed by each processor for
// its own cells (with the overlapping cells of other processors' zones
// copied in, and the overlap walk replayed from a summary of the
// overlapping cell pairs). Collective.
DistributedStencil cellVolumeWeightDistributed(const PolyMesh& local, const ProcessorAddressing& addr,
                                               const std::vector<label>& zoneID,
                                               const std::vector<label>& previousCellTypes, scalar layerRelax);

}  // namespace vela::overset
