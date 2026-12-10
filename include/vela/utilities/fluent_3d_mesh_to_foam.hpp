// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela fluent3DMeshToFoam`: OpenFOAM's fluent3DMeshToFoam (3-D ASCII Fluent
// meshes of any cell shape, face by face).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "fluent3DMeshToFoam". Returns the process exit code.
int runFluent3DMeshToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
