// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela blockMesh`: OpenFOAM's blockMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "blockMesh". Returns the process exit code.
int runBlockMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
