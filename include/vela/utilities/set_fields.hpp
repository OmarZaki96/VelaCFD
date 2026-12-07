// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setFields`: OpenFOAM's setFields utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Runs setFields with the command-line arguments after "setFields"
// (-case <dir>, -dict <file>). Returns the process exit code.
int runSetFields(const std::vector<std::string>& args);

}  // namespace vela::utilities
