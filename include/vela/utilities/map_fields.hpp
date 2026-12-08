// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mapFields`: OpenFOAM's mapFields utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "mapFields". Returns the process exit code.
int runMapFields(const std::vector<std::string>& args);

}  // namespace vela::utilities
