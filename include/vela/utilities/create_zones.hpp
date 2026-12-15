// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZones`: OpenFOAM 13's createZones utility (system/
// createZonesDict zone generators -> constant/polyMesh cellZones, faceZones
// and pointZones).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createZones". Returns the process exit code.
int runCreateZones(const std::vector<std::string>& args);

}  // namespace vela::utilities
