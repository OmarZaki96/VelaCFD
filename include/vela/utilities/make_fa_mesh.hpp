// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela makeFaMesh`: OpenFOAM's makeFaMesh (finite-area mesh from
// constant/faMesh/faMeshDefinition).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "makeFaMesh". Returns the process exit code.
int runMakeFaMesh(const std::vector<std::string>& args);

// Arguments after "checkFaMesh" (statistics of that area mesh).
int runCheckFaMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
