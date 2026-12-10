// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela engineCompRatio`: the geometric compression ratio of an engine case,
// as OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "engineCompRatio". Returns the process exit code.
int runEngineCompRatio(const std::vector<std::string>& args);

}  // namespace vela::utilities
