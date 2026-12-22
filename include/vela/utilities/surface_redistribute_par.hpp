// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceRedistributePar`: OpenFOAM v1912's surfaceRedistributePar
// (a triSurface spread over the processors of a decomposed case).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceRedistributePar". Returns the process exit code.
int runSurfaceRedistributePar(const std::vector<std::string>& args);

}  // namespace vela::utilities
