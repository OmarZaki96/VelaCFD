// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela wallFunctionTable`: u+ against Re tables for tabulated wall functions, as
// OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "wallFunctionTable". Returns the process exit code.
int runWallFunctionTable(const std::vector<std::string>& args);

}  // namespace vela::utilities
