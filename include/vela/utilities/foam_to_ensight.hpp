// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToEnsight`: OpenFOAM's foamToEnsight utility. Writes the mesh
// and the volume fields of the selected times as an EnSight Gold case;
// `vela foamToEnsightParts` likewise, with one part per cellZone and patch.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamToEnsight". Returns the process exit code.
int runFoamToEnsight(const std::vector<std::string>& args);

// Arguments after "foamToEnsightParts" (one EnSight part per cellZone and
// patch). Returns the process exit code.
int runFoamToEnsightParts(const std::vector<std::string>& args);

}  // namespace vela::utilities
