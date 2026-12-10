// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela postChannel`: OpenFOAM's postChannel. Averages channel-flow
// statistics over the mesh layers into graphs/<time>.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "postChannel". Returns the process exit code.
int runPostChannel(const std::vector<std::string>& args);

}  // namespace vela::utilities
