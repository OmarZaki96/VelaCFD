// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceToPatch`: OpenFOAM's surfaceToPatch (boundary faces take
// the patch of the nearest surface region).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceToPatch". Returns the process exit code.
int runSurfaceToPatch(const std::vector<std::string>& args);

}  // namespace vela::utilities
