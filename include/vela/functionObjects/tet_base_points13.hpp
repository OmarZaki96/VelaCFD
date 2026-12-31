// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// OpenFOAM 13's polyMeshTetDecomposition::findFaceBasePts: per face, the
// first vertex whose tets (with the owner and neighbour cell centres) all
// have a quality above small^2, or -1 when none does.

#include <vector>

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects {

std::vector<label> tetBasePointsOF13(const PolyMesh& mesh, const MeshGeometry& geometry);

// The lowest quality of face `face`'s tets with base vertex `base` and the
// cell centre `cellCentre` on its owner (isOwner) or neighbour side.
double tetFaceQualityOF13(const PolyMesh& mesh, const Vec3& cellCentre, label face, bool isOwner, label base);

// tetrahedron::pointToBarycentric of x in (a, b, c, d), returning the
// determinant (1/4 each when it is below small). esiSum: the last
// coordinate as v2412's 1 - b0 - b1 - b2 (OpenFOAM 13: 1 - (b0 + b1 + b2)).
double tetBarycentricOF(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& x, double bary[4],
                        bool esiSum);
// tetrahedron::nearestPoint(p).distance() (0 inside).
double tetNearestDistanceOF(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& p);

}  // namespace vela::functionObjects
