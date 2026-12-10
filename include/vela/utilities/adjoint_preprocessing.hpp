// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela writeMorpherCPs` and `vela writeActiveDesignVariables`: the
// adjointOptimisation pre-processing utilities of OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// `tool` is "writeMorpherCPs" or "writeActiveDesignVariables"; `args` the
// arguments after it. Returns the process exit code.
int runAdjointPreProcessing(const std::string& tool, const std::vector<std::string>& args);

}  // namespace vela::utilities
