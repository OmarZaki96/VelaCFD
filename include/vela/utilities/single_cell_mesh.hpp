// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela singleCellMesh`: OpenFOAM's singleCellMesh utility. Writes the mesh
// with all internal faces removed (one cell) to region "singleCell" and maps
// the volume fields onto it (cell value = average of the cells).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "singleCellMesh". Returns the process exit code.
int runSingleCellMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
