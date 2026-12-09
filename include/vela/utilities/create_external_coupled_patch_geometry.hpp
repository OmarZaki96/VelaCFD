// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createExternalCoupledPatchGeometry`: OpenFOAM's createExternalCoupledPatchGeometry utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createExternalCoupledPatchGeometry". Returns the process exit code.
int runCreateExternalCoupledPatchGeometry(const std::vector<std::string>& args);

}  // namespace vela::utilities
