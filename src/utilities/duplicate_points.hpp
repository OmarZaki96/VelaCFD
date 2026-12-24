// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's localPointRegion + duplicatePoints (mergeOrSplitBaffles
// -split, OpenFOAM 13 splitBaffles): every candidate point used by
// boundary faces of more than one cell region around it (cells connected
// through faces using the point) is duplicated, once per extra region,
// and the faces of those regions take the new points.
//  - region of a face corner: the least cell label reachable from the
//    face's cells across faces using that point;
//  - the points to duplicate are met walking the candidate faces (faces
//    using a candidate point, a label hash map sized twice the boundary
//    faces) in hash order, boundary faces only; a point keeps itself for
//    the first region met and gets new points for the others in the order
//    met;
//  - the new points are appended in the hash order of the duplicated
//    points (a label hash map sized a hundredth of the candidate faces,
//    filled in the order met).
// Coupled face pairs (cyclic: face i of a patch and face i of its
// neighbour patch) join the regions of their cells: after every pass that
// changed a region, each corner of a coupled face takes the least of its
// own region and its partner corner's (vertex 0 to vertex 0, the others
// in reverse order), as OpenFOAM syncs the boundary faces.
// Faces, cells and patches keep their numbering.
#pragma once

#include <utility>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// Returns the mesh with the duplicated points; `pointMap` is new -> old
// point. Throws std::runtime_error for a face corner whose region was
// not met at its point.
// `coupledFaces`: the pairs of coupled boundary faces, each pair once.
PolyMesh duplicateBafflePoints(const PolyMesh& mesh, const std::vector<char>& candidatePoint,
                               std::vector<label>& pointMap,
                               const std::vector<std::pair<label, label>>& coupledFaces = {});

// The cyclic face pairs for duplicateBafflePoints. Refuses (code `tool`)
// processor and non-conformal patches with candidate points; AMI patches
// are not synced.
std::vector<std::pair<label, label>> cyclicFacePairs(const PolyMesh& mesh, const std::vector<char>& candidatePoint,
                                                     const char* tool);

// Iteration order of an OpenFOAM label hash table created for `requested`
// entries (power-of-two buckets, at least 8) after inserting `keys` in
// this order.
std::vector<label> foamLabelHashOrder(const std::vector<label>& keys, label requested);

}  // namespace vela::utilities
