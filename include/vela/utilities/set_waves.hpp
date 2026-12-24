// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setWaves`: OpenFOAM 13's setWaves utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "setWaves". Returns the process exit code.
int runSetWaves(const std::vector<std::string>& args);

}  // namespace vela::utilities
