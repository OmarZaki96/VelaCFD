// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// `vela foamToTetDualMesh`: vol fields onto a tetDualMesh's points, as v1912.

#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamToTetDualMesh". Returns the process exit code.
int runFoamToTetDualMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
