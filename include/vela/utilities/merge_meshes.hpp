// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mergeMeshes`: OpenFOAM's mergeMeshes utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "mergeMeshes". Returns the process exit code.
int runMergeMeshes(const std::vector<std::string>& args);

}  // namespace vela::utilities
