// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela faceAgglomerate`: OpenFOAM's faceAgglomerate utility (view-factor radiation preprocessing).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "faceAgglomerate". Returns the process exit code.
int runFaceAgglomerate(const std::vector<std::string>& args);

}  // namespace vela::utilities
