// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamMeshToFluent`: OpenFOAM's foamMeshToFluent (polyMesh to an ASCII
// Fluent mesh file, fluentInterface/<caseName>.msh).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamMeshToFluent". Returns the process exit code.
int runFoamMeshToFluent(const std::vector<std::string>& args);

}  // namespace vela::utilities
