// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceSplitNonManifolds`: OpenFOAM's surfaceSplitNonManifolds (split
// edges with four faces by duplicating points).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceSplitNonManifolds". Returns the process exit code.
int runSurfaceSplitNonManifolds(const std::vector<std::string>& args);

}  // namespace vela::utilities
