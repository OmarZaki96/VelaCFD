// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineHexMesh`: OpenFOAM's refineHexMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "refineHexMesh". Returns the process exit code.
int runRefineHexMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
