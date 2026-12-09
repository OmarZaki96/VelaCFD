// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mergeOrSplitBaffles`: OpenFOAM's mergeOrSplitBaffles utility (merge mode).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "mergeOrSplitBaffles". Returns the process exit code.
int runMergeOrSplitBaffles(const std::vector<std::string>& args);

}  // namespace vela::utilities
