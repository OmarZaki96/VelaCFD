// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela applyBoundaryLayer`: 1/7th power-law boundary layer in U, as
// OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "applyBoundaryLayer". Returns the process exit code.
int runApplyBoundaryLayer(const std::vector<std::string>& args);

}  // namespace vela::utilities
