// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela blockMesh`: OpenFOAM's blockMesh utility.
#pragma once

#include <array>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"

namespace vela::utilities {

// Arguments after "blockMesh". Returns the process exit code.
int runBlockMesh(const std::vector<std::string>& args);

// The nearest point to `sample` on OpenFOAM v2412's searchableSphere with
// per-axis radii (a spheroid unless they are equal), as blockMesh projects.
Vec3 sphereNearest2412(const Vec3& origin, const std::array<double, 3>& radii, const Vec3& sample);

}  // namespace vela::utilities
