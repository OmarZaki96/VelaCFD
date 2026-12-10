// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela plot3dToFoam`: ASCII PLOT3D grids to polyMesh, as OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "plot3dToFoam". Returns the process exit code.
int runPlot3dToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
