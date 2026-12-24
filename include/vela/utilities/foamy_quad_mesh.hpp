// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamyQuadMesh`: a two-dimensional conformal Voronoi mesher reading
// OpenFOAM's foamyQuadMeshDict (see src/utilities/foamy_quad_mesh.cpp).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// Arguments after "foamyQuadMesh". Returns the process exit code.
int runFoamyQuadMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
