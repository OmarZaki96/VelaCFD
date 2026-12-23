// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitBaffles`: OpenFOAM 13's splitBaffles utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "splitBaffles". Returns the process exit code.
int runSplitBaffles(const std::vector<std::string>& args);

}  // namespace vela::utilities
