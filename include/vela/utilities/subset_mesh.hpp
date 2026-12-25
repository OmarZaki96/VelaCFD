// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela subsetMesh`: OpenFOAM's subsetMesh utility.
#pragma once

#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities {

// Arguments after "subsetMesh". Returns the process exit code.
int runSubsetMesh(const std::vector<std::string>& args);

// The cells the last runSubsetMesh kept, as cells of the mesh it read (in
// the subset mesh's order): what `subsetMesh -parallel` gives each kept cell
// to put it back on its processor. Empty before a run.
const std::vector<label>& subsetMeshLastCellMap();

}  // namespace vela::utilities
