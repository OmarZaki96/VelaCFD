// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela particleTracks`: OpenFOAM v1912's particleTracks (see
// src/utilities/particle_tracks.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "particleTracks". Returns the process exit code.
int runParticleTracks(const std::vector<std::string>& args);
// Arguments after "steadyParticleTracks".
int runSteadyParticleTracks(const std::vector<std::string>& args);

}  // namespace vela::utilities
