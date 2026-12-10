// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela noise`: spectra of pressure histories (pointNoise), as OpenFOAM
// v1912's noise utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "noise". Returns the process exit code.
int runNoise(const std::vector<std::string>& args);

}  // namespace vela::utilities
