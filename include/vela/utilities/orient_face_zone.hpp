// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela orientFaceZone <zone> <outsidePoint>`: OpenFOAM's orientFaceZone
// utility. Sets a faceZone's flipMap so that its faces are consistently
// oriented with the given point on the outside.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "orientFaceZone". Returns the process exit code.
int runOrientFaceZone(const std::vector<std::string>& args);

}  // namespace vela::utilities
