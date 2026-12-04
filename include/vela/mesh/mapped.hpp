// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// mappedPatch / mappedWall patches (OpenFOAM mappedPatchBase): each face
// samples a value at a point of the same mesh, its face centre moved by the
// patch offset. Only sampleMode nearestCell (the cell containing the sample
// point) is supported; the sampled cells are found once, on the host.

#include <vector>

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// True for the mesh patch types that carry mapping settings.
bool isMappedPatchType(const std::string& type);

// Sample points of a mapped patch (mappedPatchBase::samplePoints): face
// centres plus the uniform offset, the per-face offsets, or distance times
// the outward unit normal.
std::vector<Vec3> mappedSamplePoints(const Patch& p, const MeshGeometry& g);

// The cell containing x (convex-cell test against the cell's face planes,
// trying the cells with the nearest centres first), or -1.
label findContainingCell(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<std::vector<label>>& cellFaces,
                         const Vec3& x);

// Fills Patch::mapping.sampleCells of every mapped patch. Faces whose sample
// point lies outside this mesh get -1 (another processor of a decomposed
// case may hold it). Refuses sampling modes other than nearestCell and
// other sample regions (io::refuse).
void resolveMappedPatches(PolyMesh& mesh, const std::string& region);

}  // namespace vela
