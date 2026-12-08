// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitMeshRegions`: OpenFOAM's splitMeshRegions utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "splitMeshRegions". Returns the process exit code.
int runSplitMeshRegions(const std::vector<std::string>& args);

}  // namespace vela::utilities
