// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceFeatureExtract`: OpenFOAM's surfaceFeatureExtract utility
// (feature edges of triangulated surfaces for snappyHexMesh / foamyHexMesh).
#pragma once

#include <array>
#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceFeatureExtract". Returns the process exit code.
int runSurfaceFeatureExtract(const std::vector<std::string>& args);

// OpenFOAM v2412 triSurfaceTools::curvatures: per point of a triangulated
// surface the larger principal curvature magnitude (prints v2412's
// "Calculating vertex normals" and "Calculating face curvature" lines).
// Every point must be used by a triangle.
std::vector<double> triSurfaceCurvatures(const std::vector<std::array<double, 3> >& points,
                                         const std::vector<std::array<int, 3> >& faces, const std::string& what);

// Arguments after "surfaceFeatures" (OpenFOAM 13, system/surfaceFeaturesDict).
int runSurfaceFeatures(const std::vector<std::string>& args);

}  // namespace vela::utilities
