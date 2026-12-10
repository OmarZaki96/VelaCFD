// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela engineSwirl`: Bessel-function swirl in U for engine cases, as
// OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "engineSwirl". Returns the process exit code.
int runEngineSwirl(const std::vector<std::string>& args);

}  // namespace vela::utilities
