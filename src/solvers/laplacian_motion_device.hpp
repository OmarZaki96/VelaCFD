// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::solvers {

// Inverse-distance interpolation of a cell field to the mesh points on the
// backend (volPointInterpolation as the motion solvers use it). Point p
// takes the entries off[p] .. off[p+1]-1 of src: src >= 0 is a cell (its
// centre C and value cells[src]); src < 0 is the boundary face
// f = -src - 1 in FvMesh numbering (its centre Cf and value
// bnd[f - nInternalFaces]). Each weight is 1/|x_p - centre|; the value is
// sum (w/sum w) v, summed in entry order as the host loop does. Points
// without entries are left as they are in out.
template <class T>
void inverseDistancePointValues(const Vec3* points, const Vec3* Cf, const Vec3* C, const label* off, const label* src,
                                label nInternalFaces, const T* cells, const T* bnd, label nPoints, T* out);

}  // namespace vela::solvers
