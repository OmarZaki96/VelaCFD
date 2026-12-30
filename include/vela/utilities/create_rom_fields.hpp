// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createROMfields`: OpenFOAM v2412's createROMfields utility (fields
// rebuilt from DMD modes at chosen times).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createROMfields". Returns the process exit code.
int runCreateROMfields(const std::vector<std::string>& args);

}  // namespace vela::utilities
