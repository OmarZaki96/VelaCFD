// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela redistributePar`: OpenFOAM's redistributePar in its -decompose and
// -reconstruct modes.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after the utility name. Returns the process exit code.
int runRedistributePar(const std::vector<std::string>& args);

}  // namespace vela::utilities
