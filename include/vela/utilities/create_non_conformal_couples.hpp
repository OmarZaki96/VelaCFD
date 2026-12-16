// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createNonConformalCouples`: OpenFOAM 13's createNonConformalCouples.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createNonConformalCouples". Returns the process exit code.
int runCreateNonConformalCouples(const std::vector<std::string>& args);

}  // namespace vela::utilities
