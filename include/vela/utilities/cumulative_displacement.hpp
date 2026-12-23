// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela cumulativeDisplacement`: OpenFOAM's cumulativeDisplacement utility.
// Writes each time's point displacement from the constant/ mesh.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "cumulativeDisplacement". Returns the process exit code.
int runCumulativeDisplacement(const std::vector<std::string>& args);

}  // namespace vela::utilities
