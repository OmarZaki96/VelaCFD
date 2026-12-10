// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamDataToFluent`: OpenFOAM's foamDataToFluent utility. Writes the
// fields named in system/foamDataToFluentDict as Fluent data files.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamDataToFluent". Returns the process exit code.
int runFoamDataToFluent(const std::vector<std::string>& args);

}  // namespace vela::utilities
