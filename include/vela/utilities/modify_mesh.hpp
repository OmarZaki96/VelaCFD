// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela modifyMesh`: OpenFOAM's modifyMesh (move, split, collapse or
// pyramidise mesh elements, system/modifyMeshDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "modifyMesh". Returns the process exit code.
int runModifyMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
