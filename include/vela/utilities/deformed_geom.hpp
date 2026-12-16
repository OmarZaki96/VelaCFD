// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela deformedGeom <factor>`: OpenFOAM's deformedGeom utility. Moves the
// mesh points by factor times the point-interpolated velocity of each time
// and writes <time>/polyMesh/points.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "deformedGeom". Returns the process exit code.
int runDeformedGeom(const std::vector<std::string>& args);

}  // namespace vela::utilities
