// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamRestoreFields`: OpenFOAM's foamRestoreFields utility. Renames
// field files in time directories by removing an ending ("Mean" or ".orig").
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamRestoreFields". Returns the process exit code.
int runFoamRestoreFields(const std::vector<std::string>& args);

}  // namespace vela::utilities
