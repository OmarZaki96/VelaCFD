// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceInflate`: OpenFOAM's surfaceInflate (push a triSurface out
// along its point normals, backing off where it would intersect itself).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceInflate". Returns the process exit code.
int runSurfaceInflate(const std::vector<std::string>& args);

}  // namespace vela::utilities
