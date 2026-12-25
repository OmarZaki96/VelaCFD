// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrudeToRegionMesh`: OpenFOAM's extrudeToRegionMesh utility.
#pragma once

#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities {

// Arguments after "extrudeToRegionMesh". Returns the process exit code.
int runExtrudeToRegionMesh(const std::vector<std::string>& args);

// The region (shell) mesh the last OpenFOAM 13 runExtrudeToRegionMesh wrote,
// and for each of its cells the cell of the mesh it read that owns the face
// the cell was extruded from: what `extrudeToRegionMesh -parallel` gives
// each region cell to put it on that cell's processor. Empty before a run.
struct ExtrudedRegionCells {
    std::string region;
    std::vector<label> parents;
};
const ExtrudedRegionCells& extrudeToRegionMeshLastCells();

}  // namespace vela::utilities
