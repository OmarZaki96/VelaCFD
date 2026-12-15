// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela datToFoam`: OpenFOAM's datToFoam point converter.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "datToFoam". Returns the process exit code.
int runDatToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
