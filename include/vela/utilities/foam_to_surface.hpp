// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToSurface`: OpenFOAM's foamToSurface utility. Writes
// the boundary of a mesh as a surface file.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamToSurface". Returns the process exit code.
int runFoamToSurface(const std::vector<std::string>& args);

}  // namespace vela::utilities
