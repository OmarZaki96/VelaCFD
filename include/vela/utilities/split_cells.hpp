// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitCells`: OpenFOAM's splitCells. Splits cells whose faces meet
// at more than a feature angle, pass after pass, until no cell is cut.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "splitCells". Returns the process exit code.
int runSplitCells(const std::vector<std::string>& args);

}  // namespace vela::utilities
