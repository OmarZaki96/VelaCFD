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
std::vector<label> decomposeCells(const io::Dictionary& dict, const std::string& caseDir, const PolyMesh& mesh,
                                  const MeshGeometry& geo, int nProcs, std::string& methodName,
                                  bool parallel = false);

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
};

// Build the processor meshes. Cyclic patches split between processors
// become processorCyclic patches, as in decomposePar.
std::vector<ProcMesh> splitMesh(const PolyMesh& mesh, const io::MeshExtras& extras, const std::vector<label>& cellProc,
                                int nProcs);

}  // namespace vela::utilities
