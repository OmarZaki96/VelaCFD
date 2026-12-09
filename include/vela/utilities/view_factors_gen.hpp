// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela viewFactorsGen`: OpenFOAM's viewFactorsGen utility (view factors for radiation).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "viewFactorsGen". Returns the process exit code.
int runViewFactorsGen(const std::vector<std::string>& args);

}  // namespace vela::utilities
