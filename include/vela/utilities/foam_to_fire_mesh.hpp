// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToFireMesh`: polyMesh to an AVL/FIRE polyhedral mesh, as
// OpenFOAM v1912.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamToFireMesh". Returns the process exit code.
int runFoamToFireMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
