// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrude2DMesh`: OpenFOAM v1912's extrude2DMesh (see
// src/utilities/extrude_2d_mesh.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "extrude2DMesh". Returns the process exit code.
int runExtrude2DMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
