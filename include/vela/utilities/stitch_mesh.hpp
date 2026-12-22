// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela stitchMesh`: OpenFOAM v1912's stitchMesh (see
// src/utilities/stitch_mesh.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "stitchMesh". Returns the process exit code.
int runStitchMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
