// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceCoarsen`: OpenFOAM's surfaceCoarsen (progressive-mesh
// reduction of a triSurface).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceCoarsen". Returns the process exit code.
int runSurfaceCoarsen(const std::vector<std::string>& args);

}  // namespace vela::utilities
