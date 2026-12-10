// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitMesh`: OpenFOAM v1912's splitMesh (see
// src/utilities/split_mesh.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "splitMesh". Returns the process exit code.
int runSplitMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
