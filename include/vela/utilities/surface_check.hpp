// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceCheck`: OpenFOAM's surfaceCheck utility. Geometric and
// topological quality report of a triangulated surface.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceCheck". Returns the process exit code.
int runSurfaceCheck(const std::vector<std::string>& args);

}  // namespace vela::utilities
