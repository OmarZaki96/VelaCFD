// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela insideCells`: OpenFOAM's insideCells utility. Writes a cellSet of
// the cells whose centres lie inside a closed triangulated surface.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "insideCells". Returns the process exit code.
int runInsideCells(const std::vector<std::string>& args);

}  // namespace vela::utilities
