// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's displacementPointSmoothing motion solver (see the .cpp).
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/laplacian_motion.hpp"

namespace vela::solvers {
std::unique_ptr<LaplacianMotion> newPointSmoothingMotion(const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                                         const io::Case& c, const std::string& startTime,
                                                         const fv::MeshMotion& motion);
}  // namespace vela::solvers
