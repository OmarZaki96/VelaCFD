// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13 non-conformal couples in a decomposed run. OpenFOAM 13's
// decomposePar gives each processor the nonConformalCyclic patches of its
// part and one nonConformalProcessorCyclic patch per neighbouring processor
// and couple (both with no faces until stitched). Every processor here
// stitches the whole mesh (the undecomposed constant/polyMesh, at the moved
// points on a moving mesh) exactly as a serial run does, and keeps its part:
// - the stitched faces whose two original faces are both its own go on its
//   nonConformalCyclic patches, in the serial run's order;
// - those whose other side is on processor r go on its
//   nonConformalProcessorCyclic patch to r (same order on both sides), as
//   ghosts filled from r's cells by an AmiHalo;
// - the areas and centres the stitch changes are copied to its faces.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/ami_halo.hpp"

namespace vela::parallel {

struct DecomposedNcc {
    PolyMesh global;
    // This processor's addressing (decomposePar's): local face -> global
    // face and whether the processor sees it from the other side, local
    // cell and point -> global.
    std::vector<label> faceAddr, cellAddr, pointAddr;
    std::vector<char> faceFlip;
    // Every processor's cells: global cell -> (processor, local cell).
    std::vector<int> cellRank;
    std::vector<label> cellLocal;
    // Global face -> this processor's face (-1 where it has none).
    std::vector<label> localFace;
    // The whole mesh's geometry, stitched (its stitch result in
    // globalGeometry.stitch).
    MeshGeometry globalGeometry;
    bool geometryValid = false;
};

// Whether a processor mesh has non-conformal couples (nonConformalCyclic or
// nonConformalProcessorCyclic patches).
bool hasNonConformalCouples(const PolyMesh& mesh);

// The whole-mesh context of this processor's mesh `local`: the
// undecomposed mesh in globalPolyMeshDir, the addressing in
// localPolyMeshDir. Collective.
std::shared_ptr<DecomposedNcc> makeDecomposedNcc(const PolyMesh& local, const std::string& globalPolyMeshDir,
                                                 const std::string& localPolyMeshDir);

// The context computeGeometry uses to stitch processor meshes (nullptr:
// none). The context outlives the meshes stitched with it.
void setActiveDecomposedNcc(std::shared_ptr<DecomposedNcc> ctx);
std::shared_ptr<DecomposedNcc> activeDecomposedNcc();

// This processor's part of the whole mesh's stitch (computeGeometry of a
// processor mesh while a context is active).
void stitchDecomposed(DecomposedNcc& ctx, const PolyMesh& mesh, MeshGeometry& g);

// A moving mesh: the whole mesh takes every processor's moved points (each
// sends its own), and its stitch is made again at the next
// computeGeometry. Collective.
void updateDecomposedNccPoints(DecomposedNcc& ctx, const PolyMesh& local);

// The ghosts of the local nonConformalProcessorCyclic patches (one per
// stitched face whose other side is on another processor) and the halo
// plan that fills them. After buildCouplings. Collective.
AmiHaloPlan addSplitNonConformalCouplings(Couplings& cp, const PolyMesh& local, const MeshGeometry& g);

}  // namespace vela::parallel
