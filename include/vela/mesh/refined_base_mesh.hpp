// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// A mesh refined by OpenFOAM's hexRef8 (refineHexMesh, or a previous
// dynamicRefineFvMesh run) written as constant/polyMesh comes with its
// pointLevel and refinementHistory. The level-0 mesh it was refined from
// is rebuilt here: its points are the level-0 points, its cells the roots
// of the refinement history (each a hexahedron whose 8 octants hold one
// corner each, or an unrefined cell), its patches those of the refined
// faces that cover each level-0 boundary face. The refinement engine
// starts from that mesh and replays the refinement onto the given one.
#include <string>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// splitParent: per split entry its parent entry (-1: a level-0 cell);
// visibleCells: per cell its split entry (-1: an unrefined level-0 cell).
// Throws std::runtime_error if the mesh is not a refined hexahedral mesh.
PolyMesh refinedBaseMesh(const PolyMesh& mesh, const std::vector<label>& pointLevel,
                         const std::vector<label>& splitParent, const std::vector<label>& visibleCells);

// Reads OpenFOAM's refinementHistory file (ASCII): the parent of each
// split entry and the visible cells.
void readRefinementHistory(const std::string& path, std::vector<label>& splitParent,
                           std::vector<label>& visibleCells);

}  // namespace vela
