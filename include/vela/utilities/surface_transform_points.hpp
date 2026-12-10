// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceTransformPoints`: OpenFOAM's surfaceTransformPoints utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceTransformPoints". Returns the process exit code.
int runSurfaceTransformPoints(const std::vector<std::string>& args);

}  // namespace vela::utilities
