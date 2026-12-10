// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mapFieldsPar`: OpenFOAM's mapFieldsPar utility (conservative
// mesh-to-mesh mapping).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "mapFieldsPar". Returns the process exit code.
int runMapFieldsPar(const std::vector<std::string>& args);

}  // namespace vela::utilities
