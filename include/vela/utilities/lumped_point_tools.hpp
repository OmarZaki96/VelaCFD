// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela lumpedPointZones`, `vela lumpedPointForces` and
// `vela lumpedPointMovement`: OpenFOAM v1912's lumpedPoint utilities for
// cases with lumpedPointDisplacement patches (system/lumpedPointMovement).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the utility name. Return the process exit code.
int runLumpedPointZones(const std::vector<std::string>& args);
int runLumpedPointForces(const std::vector<std::string>& args);
int runLumpedPointMovement(const std::vector<std::string>& args);

}  // namespace vela::utilities
