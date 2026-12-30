// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela checkMesh`: OpenFOAM's checkMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "checkMesh". Returns the process exit code.
int runCheckMesh(const std::vector<std::string>& args);
// checkMesh -parallel run on the merged mesh: the processor meshes (their
// polyMesh directories), for the sums OpenFOAM's decomposed run reports.
// Empty: a serial run.
void setCheckMeshProcessorMeshes(const std::vector<std::string>& polyMeshDirs);

}  // namespace vela::utilities
