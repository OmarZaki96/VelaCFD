// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setAlphaField`: OpenFOAM's setAlphaField utility (volume fraction
// from a plane, sphere, cylinder or sine wave).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "setAlphaField". Returns the process exit code.
int runSetAlphaField(const std::vector<std::string>& args);

}  // namespace vela::utilities
