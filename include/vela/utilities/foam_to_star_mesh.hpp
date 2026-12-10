// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToStarMesh`: polyMesh to PROSTAR v4 .vrt/.cel/.bnd files, as
// OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamToStarMesh". Returns the process exit code.
int runFoamToStarMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
