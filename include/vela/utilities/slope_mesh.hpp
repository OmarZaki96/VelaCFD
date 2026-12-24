// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela slopeMesh`: the slopeMesh utility of OpenFOAM v1912's avalanche
// module. Builds a one-cell-thick hexahedral mesh over a curved slope
// (constant/slopeMeshDict, elevation model SimpleSlope) for the
// faSavageHutterFoam tutorials.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "slopeMesh". Returns the process exit code.
int runSlopeMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
