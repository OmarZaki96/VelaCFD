// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// cyclicAMI pairs split between the processes of a decomposed run. The
// faces of both halves are gathered on every process (in process order),
// the AMI weights and patch quantities are computed on that gathered pair
// exactly as for a whole pair (buildCouplings), and each process keeps the
// ghosts of its own faces, filled by an AmiHalo.

#include <utility>
#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/ami_halo.hpp"

namespace vela::parallel {

// Per mesh patch: 1 for the cyclicAMI patches whose pair has faces on more
// than one process. Collective.
std::vector<char> splitAmiPatches(const PolyMesh& mesh);

// Both halves of the cyclicAMI pair (pa, pb), pa < pb, gathered from every
// process as a mesh of their own: one cell per face (at the face's owner
// cell centre; geometry face areas and centres as on the processes), patch
// 0 = pa's faces then patch 1 = pb's, each in process order. Collective.
struct GatheredAmiPair {
    PolyMesh mesh;
    MeshGeometry geometry;
    std::vector<std::pair<int, long long>> owner;  // (process, owner cell) of each face
    std::vector<label> facesA, facesB;             // faces of each half per process
    std::vector<label> globalA, globalB;           // first gathered face of each process's half
    label nA = 0;                                  // faces of pa
};
GatheredAmiPair gatherAmiPair(const PolyMesh& mesh, const MeshGeometry& geometry, label pa, label pb);

// Appends the ghosts of the split pairs' local faces to `couplings` (after
// its current ghosts; built with buildCouplings(mesh, g, split)) and returns
// the plan of the halo that fills them. Collective.
AmiHaloPlan addSplitAmiCouplings(Couplings& couplings, const PolyMesh& mesh, const MeshGeometry& geometry,
                                 const std::vector<char>& split);

}  // namespace vela::parallel
