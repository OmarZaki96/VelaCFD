// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamSetupCHT`: OpenFOAM 13's foamSetupCHT utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamSetupCHT". Returns the process exit code.
int runFoamSetupCHT(const std::vector<std::string>& args);

}  // namespace vela::utilities
