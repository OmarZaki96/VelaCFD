// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineMesh`: OpenFOAM's refineMesh utility (directional cell
// splitting).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "refineMesh". Returns the process exit code.
int runRefineMesh(const std::vector<std::string>& args);

// Asks the next OpenFOAM 13/14 refineMesh run to write, to `path`, the cell
// of the mesh it read that each cell of the mesh it wrote comes from, as a
// label list (refineMesh -parallel keeps each cell on its parent's
// processor). An empty path turns it off.
void setRefineMeshParentCellsFile(const std::string& path);

}  // namespace vela::utilities
