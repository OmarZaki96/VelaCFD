// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela releaseAreaMapping`: the releaseAreaMapping utility of OpenFOAM
// v1912's avalanche module. Sets polygon, linear-polygon and sphere release
// areas (constant/releaseArea) in finite-area fields of the start time.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "releaseAreaMapping". Returns the process exit code.
int runReleaseAreaMapping(const std::vector<std::string>& args);

}  // namespace vela::utilities
