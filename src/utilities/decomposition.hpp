// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Splitting a mesh into processor meshes the way OpenFOAM's decomposePar
// does, and the cell-to-processor methods of decomposeParDict.
#pragma once

#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// Processor of every cell from system/decomposeParDict (simple,
// hierarchical, manual). `log` receives the method line. `parallel`:
// hierarchical splits as a parallel run makes them (redistributePar).
// `region`: the mesh region, whose constant/<region> holds a manual
// dataFile.
// v2412: the time of the mesh being decomposed ("constant", or the time of
// a mesh written there such as 0 by PDRMesh), as refinementHistory names it.
void setDecomposeMeshInstance2412(const std::string& instance);

std::vector<label> decomposeCells(const io::Dictionary& dict, const std::string& caseDir, const PolyMesh& mesh,
                                  const MeshGeometry& geo, int nProcs, std::string& methodName, bool parallel = false,
                                  const io::MeshExtras* extras = nullptr, const std::string& region = "");

// The levels of a multiLevel decomposeParDict (multiLevelCoeffs, its
// sub-dictionaries in order): each level's dictionary, method and domains.
// simple and hierarchical levels are split; others are refused.
struct MultiLevelLevel {
    const io::Dictionary* dict = nullptr;
    std::string method;
    label nDomains = 0;
};
std::vector<MultiLevelLevel> multiLevelLevels(const io::Dictionary& dict);

// Where a face of a processor mesh comes from.
struct ProcFace {
    label orig = -1;       // face of the undecomposed mesh
    bool flip = false;     // processor face seen from the neighbour side
    label otherCell = -1;  // processor and processorCyclic faces: the cell (undecomposed numbering) across
};

struct ProcMesh {
    PolyMesh mesh;
    io::MeshExtras extras;
    std::vector<label> cellAddr;    // processor cell -> original cell
    std::vector<label> pointAddr;   // processor point -> original point
    std::vector<ProcFace> faces;    // processor face -> origin
    std::vector<label> patchAddr;   // processor patch -> original patch, -1 for processor patches
    std::vector<label> referPatch;  // processorCyclic: original cyclic patch, else -1
    // OpenFOAM 13 non-conformal patches (per processor patch, empty for the
    // others): the finite volume faces as faces of the complete mesh's
    // non-conformal patch (index into its poly faces), their poly faces on
    // this processor, and for nonConformalProcessorCyclic patches the cell
    // (complete numbering) across.
    std::vector<std::vector<label>> ncFaces, ncPolyFaces, ncAcross;
    // nonConformalMappedWall patches: where each neighbour processor's block
    // of faces starts (one per processor; empty for the other patches).
    std::vector<std::vector<label>> ncProcOffsets;
};

// Build the processor meshes. Cyclic patches split between processors
// become processorCyclic patches, as in decomposePar. `ncPolyFaces`: an
// OpenFOAM 13 mesh with non-conformal couples (extras read as written):
// the poly faces of every non-conformal patch (by patch index); every pair
// of processors holding the two original patches of a couple gets a
// nonConformalProcessorCyclic patch, in OpenFOAM 13's order.
// `mappedNbrProc`: for each nonConformalMappedWall patch (by patch index),
// the processor of the neighbour region's cell behind each of its poly
// faces; the processor's faces go in blocks by that processor.
std::vector<ProcMesh> splitMesh(const PolyMesh& mesh, const io::MeshExtras& extras, const std::vector<label>& cellProc,
                                int nProcs, const std::vector<std::vector<label>>* ncPolyFaces = nullptr,
                                const std::vector<std::vector<label>>* mappedNbrProc = nullptr);

// The poly faces of the non-conformal patches (by patch index) of a whole
// mesh whose couples are not stitched yet (no fvMesh/polyFaces): the stitch
// of the mesh at its points, as OpenFOAM 13's fvMesh makes it on reading.
std::vector<std::vector<label>> stitchedNonConformalPolyFaces(const PolyMesh& mesh);

}  // namespace vela::utilities
