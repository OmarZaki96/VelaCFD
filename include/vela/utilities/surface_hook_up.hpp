// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceHookUp`: OpenFOAM's surfaceHookUp (stitch surfaces along
// close open edges, system/surfaceHookUpDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceHookUp". Returns the process exit code.
int runSurfaceHookUp(const std::vector<std::string>& args);

}  // namespace vela::utilities
