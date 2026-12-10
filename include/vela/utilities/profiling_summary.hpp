// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela profilingSummary`: (max avg min) summary of the processors'
// profiling files, as OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "profilingSummary". Returns the process exit code.
int runProfilingSummary(const std::vector<std::string>& args);

}  // namespace vela::utilities
