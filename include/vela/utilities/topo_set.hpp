// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela topoSet`: OpenFOAM's topoSet utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "topoSet". Returns the process exit code.
int runTopoSet(const std::vector<std::string>& args);

}  // namespace vela::utilities
