// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela zipUpMesh`: OpenFOAM's zipUpMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "zipUpMesh". Returns the process exit code.
int runZipUpMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
