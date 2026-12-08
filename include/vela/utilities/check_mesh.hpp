// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela checkMesh`: OpenFOAM's checkMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "checkMesh". Returns the process exit code.
int runCheckMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
