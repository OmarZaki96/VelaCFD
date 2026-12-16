// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToGMV`: OpenFOAM's foamToGMV utility. Writes the mesh and the
// volume fields of each time after conversionProperties' startTime as GMV
// input files.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamToGMV". Returns the process exit code.
int runFoamToGMV(const std::vector<std::string>& args);

}  // namespace vela::utilities
