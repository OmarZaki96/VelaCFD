// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela collapseEdges`: OpenFOAM's collapseEdges (small and in-line edges,
// system/collapseDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "collapseEdges". Returns the process exit code.
int runCollapseEdges(const std::vector<std::string>& args);

}  // namespace vela::utilities
