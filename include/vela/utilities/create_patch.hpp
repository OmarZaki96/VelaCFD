// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createPatch`: OpenFOAM's createPatch utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createPatch". Returns the process exit code.
int runCreatePatch(const std::vector<std::string>& args);

}  // namespace vela::utilities
