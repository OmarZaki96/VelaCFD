// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamListTimes` and `vela foamListRegions`: OpenFOAM's listing tools.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamListTimes" / "foamListRegions". Return the exit code.
int runFoamListTimes(const std::vector<std::string>& args);
int runFoamListRegions(const std::vector<std::string>& args);
// Arguments after "patchSummary". Returns the exit code.
int runPatchSummary(const std::vector<std::string>& args);

}  // namespace vela::utilities
