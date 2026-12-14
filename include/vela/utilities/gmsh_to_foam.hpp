// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela gmshToFoam`: OpenFOAM's gmshToFoam mesh converter.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "gmshToFoam". Returns the process exit code.
int runGmshToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
