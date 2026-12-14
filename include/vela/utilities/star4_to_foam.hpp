// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela star4ToFoam` (STAR-CD/PROSTAR v4) and `vela fireToFoam` (AVL/FIRE
// polyhedral meshes): meshReader-based converters, as OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "star4ToFoam". Returns the process exit code.
int runStar4ToFoam(const std::vector<std::string>& args);
int runFireToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
