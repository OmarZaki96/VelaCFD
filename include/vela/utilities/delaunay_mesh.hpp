// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// vela delaunayMesh: tetrahedra filling the space bounded by closed
// surfaces, from system/delaunayMeshDict (docs/delaunay-mesh.md).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

int runDelaunayMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
