// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// cyclicAMI pairs split between the processes of a decomposed run. The
// faces of both halves are gathered on every process (in process order),
// the AMI weights and patch quantities are computed on that gathered pair
// exactly as for a whole pair (buildCouplings), and each process keeps the
// ghosts of its own faces, filled by an AmiHalo.

#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/ami_halo.hpp"

namespace vela::parallel {

// Per mesh patch: 1 for the cyclicAMI patches whose pair has faces on more
// than one process. Collective.
std::vector<char> splitAmiPatches(const PolyMesh& mesh);

// Appends the ghosts of the split pairs' local faces to `couplings` (after
// its current ghosts; built with buildCouplings(mesh, g, split)) and returns
// the plan of the halo that fills them. Collective.
AmiHaloPlan addSplitAmiCouplings(Couplings& couplings, const PolyMesh& mesh, const MeshGeometry& geometry,
                                 const std::vector<char>& split);

}  // namespace vela::parallel
