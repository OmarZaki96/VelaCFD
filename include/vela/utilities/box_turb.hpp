// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela boxTurb`: OpenFOAM's boxTurb (divergence-free random turbulence in a
// box, conforming to the energy spectrum of constant/boxTurbDict).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "boxTurb". Returns the process exit code.
int runBoxTurb(const std::vector<std::string>& args);

}  // namespace vela::utilities
