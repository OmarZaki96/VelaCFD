// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRsetFields`: OpenFOAM's PDRsetFields utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "PDRsetFields". Returns the process exit code.
int runPDRsetFields(const std::vector<std::string>& args);

}  // namespace vela::utilities
