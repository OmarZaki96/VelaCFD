// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela reconstructParMesh`: OpenFOAM's reconstructParMesh utility.
#pragma once

#include <ostream>
#include <string>
#include <vector>

#include "vela/io/mesh_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// The complete mesh merged from processor meshes the way OpenFOAM 13's
// reconstructPar does when the complete mesh is missing or out of date
// (domainDecomposition::reconstruct: each processor added to an empty mesh,
// then merged pairwise in a tree through the faces of the matching
// procBoundary<a>to<b> patches, processor patches removed).
struct ReconstructedMesh {
    PolyMesh mesh;
    io::MeshExtras extras;
    // Per processor: cell, face (signed, +1) and point addressing into the
    // complete mesh, as OpenFOAM 13 writes them.
    std::vector<std::vector<label>> cellAddr, faceAddr, pointAddr;
};

// procMeshDirs: the processors' polyMesh directories in processor order.
// "Merging mesh a with b" lines go to `log` (indented by `indent`).
ReconstructedMesh reconstructProcessorMeshes13(const std::vector<std::string>& procMeshDirs, std::ostream& log,
                                               const std::string& indent);

// Arguments after "reconstructParMesh". Returns the process exit code.
int runReconstructParMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
