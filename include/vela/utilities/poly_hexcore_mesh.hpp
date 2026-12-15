// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela polyHexcoreMesh`: VelaCFD's octree mesher (docs/meshing.md).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "polyHexcoreMesh". Returns the process exit code.
int runPolyHexcoreMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
