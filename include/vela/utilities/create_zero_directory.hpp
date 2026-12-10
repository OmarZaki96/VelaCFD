// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZeroDirectory`: OpenFOAM's createZeroDirectory utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createZeroDirectory". Returns the process exit code.
int runCreateZeroDirectory(const std::vector<std::string>& args);

}  // namespace vela::utilities
