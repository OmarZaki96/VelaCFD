// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setExprFields`: set fields from expressions (dictionary form), as
// OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "setExprFields". Returns the process exit code.
int runSetExprFields(const std::vector<std::string>& args);
// Arguments after "setExprBoundaryFields" (patch expressions written into
// boundaryField entries of field files).
int runSetExprBoundaryFields(const std::vector<std::string>& args);

}  // namespace vela::utilities
