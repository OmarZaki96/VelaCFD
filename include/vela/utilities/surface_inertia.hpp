// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceInertia`: OpenFOAM's surfaceInertia utility. Mass, centre of
// mass, inertia tensor and principal axes of a closed surface (solid) or a
// thin shell.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "surfaceInertia". Returns the process exit code.
int runSurfaceInertia(const std::vector<std::string>& args);

}  // namespace vela::utilities
