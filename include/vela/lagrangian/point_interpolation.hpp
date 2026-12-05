// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Cell-to-point interpolation of volume fields, with the weights of
// OpenFOAM's volPointInterpolation:
//   - points on no proper patch (only internal, empty or coupled faces):
//     inverse-distance weights of the cells around the point;
//   - points on a proper patch (not empty, not coupled): inverse-distance
//     weights of the boundary values of the proper-patch faces around the
//     point (face centre distance).
// Constraint transforms of point values on symmetry and wedge patches are
// not implemented; vector interpolation refuses those meshes (scalars are
// not transformed by them).

#include <string>

#include "vela/core/memory.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::lagrangian {

class PointInterpolation {
public:
    PointInterpolation(const PolyMesh& mesh, const MeshGeometry& geometry);

    label nPoints() const { return nPoints_; }
    // True if vector point values need constraint transforms (symmetry or
    // wedge patches), which are not implemented.
    bool hasConstraintPatches() const { return constrained_; }
    // out[p] = sum of weights times the cell values (index < nCells) or the
    // boundary face values (index - nCells).
    void interpolate(const Array<scalar>& internal, const Array<scalar>& boundary, Array<scalar>& out) const;
    void interpolate(const Array<Vec3>& internal, const Array<Vec3>& boundary, Array<Vec3>& out) const;

private:
    label nPoints_ = 0, nCells_ = 0;
    bool constrained_ = false;
    Array<label> offsets_, sources_;
    Array<scalar> weights_;
};

}  // namespace vela::lagrangian
