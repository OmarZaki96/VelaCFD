// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela fluentMeshToFoam`: OpenFOAM's fluentMeshToFoam mesh converter.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "fluentMeshToFoam". Returns the process exit code.
int runFluentMeshToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
