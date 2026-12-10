// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela transformPoints`: OpenFOAM's transformPoints utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "transformPoints". Returns the process exit code.
int runTransformPoints(const std::vector<std::string>& args);

// `vela rotateMesh`: arguments after "rotateMesh". Returns the exit code.
int runRotateMesh(const std::vector<std::string>& args);

// `vela flattenMesh`: arguments after "flattenMesh". Returns the exit code.
int runFlattenMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
