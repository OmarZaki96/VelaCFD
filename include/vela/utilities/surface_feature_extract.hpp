// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceFeatureExtract`: OpenFOAM's surfaceFeatureExtract utility
// (feature edges of triangulated surfaces for snappyHexMesh / foamyHexMesh).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceFeatureExtract". Returns the process exit code.
int runSurfaceFeatureExtract(const std::vector<std::string>& args);

// Arguments after "surfaceFeatures" (OpenFOAM 13, system/surfaceFeaturesDict).
int runSurfaceFeatures(const std::vector<std::string>& args);

}  // namespace vela::utilities
