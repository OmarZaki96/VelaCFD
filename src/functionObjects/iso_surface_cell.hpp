// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cell-based iso-surfaces as OpenFOAM v1912's isoSurfaceCell builds them
// (the default algorithm of distanceSurface and isoSurface samplers), and
// the distanceSurface sampled surface on top of it.
#pragma once

#include <array>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects {

struct IsoSurface {
    std::vector<Vec3> points;  // merged points (may hold points no triangle uses)
    std::vector<std::array<label, 3>> triangles;
    std::vector<label> cells;  // per triangle: the mesh cell it cuts
};

// The iso-surface cellValues == iso, with point values pointValues, over
// the polyhedral decomposition of each cell into face-triangle/cell-centre
// tetrahedra. regularise snaps cut cells and points (v1912 filter types
// cell, diagcell, partial and full all do the same here) and drops
// dangling triangles on non-manifold edges. Points closer than mergeTol
// times the mesh bounding-box diagonal are merged. ignoreCells (empty or
// one entry per cell) are never cut. The mesh must have no coupled patches.
IsoSurface isoSurfaceCell(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<double>& cellValues,
                          const std::vector<double>& pointValues, double iso, bool regularise, double mergeTol,
                          const std::vector<char>& ignoreCells);

// distanceSurface (v1912, isoAlgorithm cell): the iso-surface at `distance`
// from a triangulated surface (points, triangles), distances measured from
// the nearest point on the surface to the cell centres and mesh points
// (signed: along the triangle normal; distance 0 always uses the normal
// distance and ignores cells whose bounding box, grown by a tenth of its
// diagonal, does not hold their nearest surface point).
// The distances distanceSurface cuts: cells, points, and (distance 0) the
// cells whose bounding box, grown by a tenth of its diagonal, does not hold
// their nearest surface point (empty when none).
struct DistanceFields {
    std::vector<double> cells, points;
    std::vector<char> ignore;
};
DistanceFields distanceFields(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<Vec3>& surfPoints,
                              const std::vector<std::array<label, 3>>& surfTriangles, double distance,
                              bool signedDistance);
IsoSurface distanceSurface(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<Vec3>& surfPoints,
                           const std::vector<std::array<label, 3>>& surfTriangles, double distance,
                           bool signedDistance, bool regularise);

}  // namespace vela::functionObjects
