// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setAtmBoundaryLayer`: OpenFOAM 13's setAtmBoundaryLayer utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "setAtmBoundaryLayer". Returns the process exit code.
int runSetAtmBoundaryLayer(const std::vector<std::string>& args);

}  // namespace vela::utilities
