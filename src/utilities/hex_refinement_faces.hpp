// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's vertex order for the new internal faces of hexRef8-refined
// cells, applied to a mesh refined by the HexRefinement engine (whose
// faces start at another vertex). Used by refineHexMesh and snappyHexMesh.
#pragma once

#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// `oldMesh`: the mesh before refinement with its point and cell levels;
// `refined`: its refined cells; `m`: the refined mesh (new points: cell
// centres of the refined cells in increasing cell order first), whose new
// internal faces are rotated in place. Returns the cell-centre point of
// each refined cell, in increasing cell order.
std::vector<label> orderHexRefinementFaces(const PolyMesh& oldMesh, const std::vector<label>& oldPointLevel,
                                           const std::vector<label>& oldCellLevel, const std::vector<label>& refined,
                                           PolyMesh& m);

}  // namespace vela::utilities
