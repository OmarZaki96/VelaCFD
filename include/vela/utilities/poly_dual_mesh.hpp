// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela polyDualMesh`: OpenFOAM's polyDualMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "polyDualMesh". Returns the process exit code.
int runPolyDualMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
