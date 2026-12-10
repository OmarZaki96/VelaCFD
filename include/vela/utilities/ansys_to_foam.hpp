// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela ansysToFoam`: OpenFOAM's ansysToFoam mesh converter.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "ansysToFoam". Returns the process exit code.
int runAnsysToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
