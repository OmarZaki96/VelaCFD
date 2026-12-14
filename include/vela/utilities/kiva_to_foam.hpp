// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela kivaToFoam`: OpenFOAM's kivaToFoam mesh converter.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "kivaToFoam". Returns the process exit code.
int runKivaToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
