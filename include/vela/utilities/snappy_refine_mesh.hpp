// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela snappyRefineMesh`: OpenFOAM's snappyRefineMesh utility (refines
// the cells cut by a surface until the edges are short enough).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "snappyRefineMesh". Returns the process exit code.
int runSnappyRefineMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
