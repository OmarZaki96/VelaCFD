// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfacePatch`: OpenFOAM's surfacePatch (split surface regions
// into patches at feature edges, system/surfacePatchDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfacePatch". Returns the process exit code.
int runSurfacePatch(const std::vector<std::string>& args);

}  // namespace vela::utilities
