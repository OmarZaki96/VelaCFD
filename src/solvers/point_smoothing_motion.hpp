// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's displacementPointSmoothing motion solver, the v2412
// displacementLaplacian with feature-edge point conditions, and
// multiDisplacement (see the .cpp).
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/laplacian_motion.hpp"

namespace vela::solvers {
std::unique_ptr<LaplacianMotion> newPointSmoothingMotion(const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                                         const io::Case& c, const std::string& startTime,
                                                         const fv::MeshMotion& motion);
// OpenFOAM v2412 case whose point displacement has the feature-edge point
// conditions (edgeSlipDisplacement, pointAttraction) or extra point patches
// (constant/polyMesh/pointMesh/boundary): its displacementLaplacian goes to
// newV2412DisplacementLaplacian.
bool needsV2412PointConditions(const io::Case& c, const std::string& startTime);
std::unique_ptr<LaplacianMotion> newV2412DisplacementLaplacian(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                               const std::vector<Vec3>& points0, const io::Case& c,
                                                               const std::string& startTime,
                                                               const fv::MeshMotion& motion);
// multiDisplacement (OpenFOAM v2412).
std::unique_ptr<LaplacianMotion> newMultiDisplacementMotion(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                            const std::vector<Vec3>& points0, const io::Case& c,
                                                            const std::string& startTime, const fv::MeshMotion& motion);
}  // namespace vela::solvers
