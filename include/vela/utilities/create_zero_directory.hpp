// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZeroDirectory`: OpenFOAM's createZeroDirectory utility.
#pragma once

#include <map>
#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createZeroDirectory". Returns the process exit code.
int runCreateZeroDirectory(const std::vector<std::string>& args);

// VelaCFD's own case set-up templates (path below the template directory ->
// dictionary text), used when no OpenFOAM installation provides them.
const std::map<std::string, std::string>& builtinZeroDirectoryTemplates(bool v2412);

}  // namespace vela::utilities
