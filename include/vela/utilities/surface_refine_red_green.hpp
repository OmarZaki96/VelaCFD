// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceRefineRedGreen`: OpenFOAM's surfaceRefineRedGreen utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceRefineRedGreen". Returns the process exit code.
int runSurfaceRefineRedGreen(const std::vector<std::string>& args);

}  // namespace vela::utilities
