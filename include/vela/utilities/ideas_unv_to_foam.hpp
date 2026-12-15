// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela ideasUnvToFoam`: OpenFOAM's ideasUnvToFoam (I-DEAS universal files,
// as written by Salome and other pre-processors).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "ideasUnvToFoam". Returns the process exit code.
int runIdeasUnvToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
