// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's edgeCollapser::consistentCollapse + setRefinement (and
// polyTopoChange::changeMesh) for given edges and collapse locations with
// zero point priorities, as modifyMesh drives it; implemented with
// `vela collapseEdges` (collapse_edges.cpp). Logs at `indent` levels;
// cases OpenFOAM warns about are refused in the name of `tool`.
#pragma once

#include <map>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

PolyMesh collapseGivenEdges(const PolyMesh& mesh, const std::map<label, Vec3>& collapsePointToLocation,
                            const std::vector<char>& collapseEdge, int indent, const char* tool);

}  // namespace vela::utilities
