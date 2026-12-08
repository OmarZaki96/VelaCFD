// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createBaffles`: OpenFOAM's createBaffles utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createBaffles". Returns the process exit code.
int runCreateBaffles(const std::vector<std::string>& args);

}  // namespace vela::utilities
