// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrudeMesh`: OpenFOAM's extrudeMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "extrudeMesh". Returns the process exit code.
int runExtrudeMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
