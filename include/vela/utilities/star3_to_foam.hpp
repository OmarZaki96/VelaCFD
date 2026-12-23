// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela star3ToFoam`: OpenFOAM 13's star3ToFoam utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "star3ToFoam". Returns the process exit code.
int runStar3ToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
