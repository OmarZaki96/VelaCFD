// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <vector>

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// Overlaps of the cells (or patch faces) of one mesh with those of another,
// in compressed rows: for row i, entries offsets[i] .. offsets[i+1]-1 give
// the overlapped item of the other mesh and the overlap volume (or area).
struct MeshOverlaps {
    std::vector<label> offsets{0};
    std::vector<label> items;
    std::vector<double> amounts;
    // Cell overlaps only: the centroid of each overlap (x, y, z).
    std::vector<double> centroids;
};

// Volumes of intersection of each cell of `src` with the cells of `tgt`.
// Cells are cut into tetrahedra about the cell and face centres; two convex
// cells with planar faces are intersected directly (the same volume).
MeshOverlaps cellOverlapVolumes(const PolyMesh& src, const MeshGeometry& gs, const PolyMesh& tgt,
                                const MeshGeometry& gt);

// Areas of intersection of each face of patch `ps` of `src` with the faces
// of patch `pt` of `tgt`, both projected onto the plane of the src face.
// Overlaps below 1e-6 of the src face area are dropped.
MeshOverlaps patchOverlapAreas(const PolyMesh& src, const MeshGeometry& gs, const Patch& ps, const PolyMesh& tgt,
                               const MeshGeometry& gt, const Patch& pt, bool normalReach = false);

}  // namespace vela
