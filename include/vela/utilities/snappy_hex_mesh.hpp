// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "snappyHexMesh". Returns the process exit code.
int runSnappyHexMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
