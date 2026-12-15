// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela gambitToFoam`: GAMBIT neutral files to polyMesh, as OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "gambitToFoam". Returns the process exit code.
int runGambitToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
