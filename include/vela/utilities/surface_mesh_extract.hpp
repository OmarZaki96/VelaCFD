// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceMeshExtract`: OpenFOAM's surfaceMeshExtract utility. Writes
// boundary patches (and faceZones) of a mesh as a surface file.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceMeshExtract". Returns the process exit code.
int runSurfaceMeshExtract(const std::vector<std::string>& args);

}  // namespace vela::utilities
