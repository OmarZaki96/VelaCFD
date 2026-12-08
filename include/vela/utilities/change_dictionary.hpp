// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela changeDictionary`: OpenFOAM's changeDictionary utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "changeDictionary". Returns the process exit code.
int runChangeDictionary(const std::vector<std::string>& args);

}  // namespace vela::utilities
