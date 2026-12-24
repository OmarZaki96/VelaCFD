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

}  // namespace vela::functionObjects
