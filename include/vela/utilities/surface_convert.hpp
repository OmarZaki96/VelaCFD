// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceConvert`: OpenFOAM's surfaceConvert utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceConvert". Returns the process exit code.
int runSurfaceConvert(const std::vector<std::string>& args);

// `vela surfaceMeshInfo`: arguments after "surfaceMeshInfo".
int runSurfaceMeshInfo(const std::vector<std::string>& args);

// `vela surfacePointMerge` / `vela surfaceSplitByPatch`.
int runSurfacePointMerge(const std::vector<std::string>& args);
int runSurfaceSplitByPatch(const std::vector<std::string>& args);
int runSurfaceFind(const std::vector<std::string>& args);
int runSurfaceOrient(const std::vector<std::string>& args);
int runSurfaceSubset(const std::vector<std::string>& args);
int runSurfaceAdd(const std::vector<std::string>& args);
int runSurfaceSplitByTopology(const std::vector<std::string>& args);
int runSurfaceClean(const std::vector<std::string>& args);
int runSurfaceLambdaMuSmooth(const std::vector<std::string>& args);
int runObjToVTK(const std::vector<std::string>& args);
int runSurfaceMeshConvert(const std::vector<std::string>& args);
int runSurfaceFeatureConvert(const std::vector<std::string>& args);

}  // namespace vela::utilities
