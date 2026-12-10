// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refinementLevel`: OpenFOAM's refinementLevel utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "refinementLevel". Returns the process exit code.
int runRefinementLevel(const std::vector<std::string>& args);

}  // namespace vela::utilities
