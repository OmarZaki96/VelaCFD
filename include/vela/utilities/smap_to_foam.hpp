// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// `vela smapToFoam`: STAR-CD SMAP data into OpenFOAM fields, as v1912.

#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "smapToFoam". Returns the process exit code.
int runSmapToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
