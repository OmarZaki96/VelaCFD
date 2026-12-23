// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cfMesh-compatible tools of OpenFOAM v2412 (docs/meshing.md): the FMS
// surface format (surfaceToFMS, FMSToSurface, written as v2412 writes it)
// and cartesian2DMesh, which reads cfMesh's system/meshDict but builds the
// mesh with VelaCFD's own octree and cut cells (cfMesh's own meshes are not
// reproduced).
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

int runSurfaceToFMS(const std::vector<std::string>& args);
int runFMSToSurface(const std::vector<std::string>& args);
int runCartesian2DMesh(const std::vector<std::string>& args);

}  // namespace vela::utilities
