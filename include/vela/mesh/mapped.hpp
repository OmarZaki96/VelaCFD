// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// mappedPatch / mappedWall patches (OpenFOAM mappedPatchBase): each face
// samples a value at a point of the same mesh, its face centre moved by the
// patch offset. sampleMode nearestCell (the cell containing the sample
// point), nearestPatchFace (the face of samplePatch nearest to it, whose
// boundary value is sampled) and nearestFace (among the faces of the cell
// with the nearest centre, the one with the nearest centre: a patch face
// gives its boundary value, an internal or empty face zero) are supported;
// the samples are found once, on the host.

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
                         const Vec3& x, bool lowest = false);

// Fills Patch::mapping of every mapped patch: the sampled cell of each
// face and, in decomposed runs, the lists of cells sampled for other ranks
// (a point inside several ranks' cells goes to the sampling rank itself,
// else to the lowest rank). Collective: every rank must call it. Returns
// the name of a patch with a sample point in no rank's mesh, or "" when all
// were found. nearestPatchFace and nearestFace go to the rank holding the
// nearest face (lowest rank on a tie). Refuses other sampling modes (io::refuse).
// Patches sampling another region are left without sample cells: the
// multi-region solver couples them.
std::string resolveMappedPatches(PolyMesh& mesh, const std::string& region);

// Squared distance from x to the polygon of face f (its fan triangles about
// the face centre).
scalar faceDistanceSqr(const PolyMesh& mesh, const MeshGeometry& g, label f, const Vec3& x);

}  // namespace vela
