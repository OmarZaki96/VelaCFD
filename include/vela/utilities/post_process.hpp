// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela postProcess`: OpenFOAM's postProcess utility. Runs function objects
// named with -func / -funcs on the fields of existing time directories,
// without a solver.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "postProcess". Returns the process exit code.
int runPostProcess(const std::vector<std::string>& args);

// OpenFOAM 13's foamPostProcess: the same with OpenFOAM 13's case dialect and log.
int runFoamPostProcess(const std::vector<std::string>& args);

}  // namespace vela::utilities
