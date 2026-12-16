// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela selectCells`: OpenFOAM's selectCells (cellSets of cells cut by,
// inside or outside a surface, system/selectCellsDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "selectCells". Returns the process exit code.
int runSelectCells(const std::vector<std::string>& args);

}  // namespace vela::utilities
