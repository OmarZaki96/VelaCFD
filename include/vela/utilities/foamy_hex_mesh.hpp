// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamyHexMesh`: a three-dimensional conformal Voronoi mesher reading
// OpenFOAM's foamyHexMeshDict (see src/utilities/foamy_hex_mesh.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamyHexMesh". Returns the process exit code.
int runFoamyHexMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
