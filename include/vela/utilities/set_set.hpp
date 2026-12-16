// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setSet`: OpenFOAM v1912's setSet utility in batch mode (cell, face
// and point sets and zones from a file of set commands).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "setSet". Returns the process exit code.
int runSetSet(const std::vector<std::string>& args);

}  // namespace vela::utilities
