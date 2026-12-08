// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela renumberMesh`: OpenFOAM's renumberMesh utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "renumberMesh". Returns the process exit code.
int runRenumberMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
