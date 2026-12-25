// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `motionSolver coded` (OpenFOAM v2412's codedPoints0MotionSolver): the new
// points come from the case's `code` (the body of curPoints(), with
// points0() and mesh().time()), compiled as the coded conditions are
// (docs/coded.md).
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/laplacian_motion.hpp"

namespace vela::solvers {
std::unique_ptr<LaplacianMotion> newCodedMotion(const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                                const io::Case& c, const fv::MeshMotion& motion);
}  // namespace vela::solvers
