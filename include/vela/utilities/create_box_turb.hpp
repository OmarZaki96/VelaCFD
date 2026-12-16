// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createBoxTurb`: OpenFOAM's createBoxTurb utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "createBoxTurb". Returns the process exit code.
int runCreateBoxTurb(const std::vector<std::string>& args);

}  // namespace vela::utilities
