// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela snappyHexMeshConfig`: OpenFOAM 13's snappyHexMeshConfig utility,
// which writes blockMeshDict, snappyHexMeshDict, meshQualityDict and
// (with -explicitFeatures) surfaceFeaturesDict for the surfaces in
// constant/geometry.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "snappyHexMeshConfig". Returns the process exit code.
int runSnappyHexMeshConfig(const std::vector<std::string>& args);

}  // namespace vela::utilities
