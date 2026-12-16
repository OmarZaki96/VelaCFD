// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRMesh`: OpenFOAM's PDRMesh. Removes the blockedCells and turns
// faceSets into wall and cyclic baffles (system/PDRMeshDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "PDRMesh". Returns the process exit code.
int runPDRMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
