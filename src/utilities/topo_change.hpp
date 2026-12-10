// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's polyTopoChange::changeMesh (without cell or point
// ordering) on a list of faces as polyTopoChange holds them.
#pragma once

#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// A face of a mesh change, as polyTopoChange holds it (patch -1: internal;
// master: the old face it comes from).
struct TopoFace {
    std::vector<label> v;
    label own = -1, nei = -1, patch = -1, master = -1;
    bool removed = false;
};

struct TopoResult {
    PolyMesh mesh;
    std::vector<label> cellMap, pointMap, faceMap;  // new -> old
    std::vector<label> reverseFaceMap;              // old (and added) -> new (-1: removed)
};

// polyTopoChange::changeMesh without cell or point ordering: cells and
// points compacted in order; internal faces upper-triangular (per cell, by
// neighbour, in the cell's face order: owned then neighboured faces), then
// the boundary faces patch by patch in face order (old faces, then added).
TopoResult changeMesh(const PolyMesh& m, const std::vector<TopoFace>& faces, const std::vector<char>& cellRemoved,
                      const std::vector<char>& pointRemoved);

}  // namespace vela::utilities
