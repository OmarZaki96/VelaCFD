// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamHelp`: what VelaCFD supports (boundary conditions, constraint
// patches, function objects, applications) in the layout of OpenFOAM
// v1912's foamHelp.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamHelp"; `applications` are the names `vela` runs.
// Returns the process exit code.
int runFoamHelp(const std::vector<std::string>& args, const std::vector<std::string>& applications);

}  // namespace vela::utilities
