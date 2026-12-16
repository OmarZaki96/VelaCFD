// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela makeFaMesh` and `vela checkFaMesh`: OpenFOAM's finite-area mesh
// generator and checker.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the tool name. Return the process exit code.
int runMakeFaMesh(const std::vector<std::string>& args);
int runCheckFaMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
