// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela zeroDimensionalMesh`: OpenFOAM 13's zeroDimensionalMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "zeroDimensionalMesh". Returns the process exit code.
int runZeroDimensionalMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
