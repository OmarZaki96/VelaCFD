// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamDictionary`: OpenFOAM's foamDictionary utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamDictionary". Returns the process exit code.
int runFoamDictionary(const std::vector<std::string>& args);

}  // namespace vela::utilities
