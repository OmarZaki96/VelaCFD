// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela attachMesh`: OpenFOAM v1912's attachMesh (see
// src/utilities/attach_mesh.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "attachMesh". Returns the process exit code.
int runAttachMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
