// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineWallLayer`: OpenFOAM's refineWallLayer. Splits the cells next
// to the given patches at a fraction of the edges leaving them.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "refineWallLayer". Returns the process exit code.
int runRefineWallLayer(const std::vector<std::string>& args);

}  // namespace vela::utilities
