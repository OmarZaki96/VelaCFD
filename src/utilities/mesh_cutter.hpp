// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's cell cutting (cellCuts with the hexCellLooper, and
// meshCutter::setRefinement): each listed cell is split in two by a loop of
// cuts through its edges and vertices, normal to a direction. Hexahedra are
// cut topologically (the ring of edges parallel to the direction, at their
// middle); other cells by the plane through the cell centre. The result is
// the polyTopoChange actions in OpenFOAM's order, for a changeMesh without
// ordering.
#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities::cutter {

// OpenFOAM's edge numbering (primitiveMesh::calcEdges) of a mesh: key
// (lower << 32 | higher) -> edge index.
std::uint64_t edgeKey(label a, label b);
std::unordered_map<std::uint64_t, label> foamEdgeNumbers(const PolyMesh& m);

// A face after the change (patch -1: internal; master: the old face it
// comes from, -1 for the faces between the two halves of a cut cell).
struct CutFace {
    std::vector<label> v;
    label own = -1, nei = -1, patch = -1, master = -1;
};

struct CutResult {
    // Points added on cut edges, in edge order, with their master point
    // (the edge's start).
    std::vector<Vec3> newPoints;
    std::vector<label> newPointMaster;
    // Cells added, in cell order (each the second half of its master).
    std::vector<label> addedCellMaster;
    // All faces: the old faces (index = old face, modified in place), then
    // the added ones in the order OpenFOAM adds them.
    std::vector<CutFace> faces;
    // cutCellsDirs with dropBad: the cells whose loop did not fit the cuts
    // before it (left uncut, in cutting order).
    std::vector<label> badCells;
};

// Cuts `cells` (in this order) normal to `dir`. `cellCentres` are
// OpenFOAM's cell centres. Throws std::runtime_error (with a reason) for
// cuts OpenFOAM would reject or warn about.
CutResult cutCells(const PolyMesh& m, const std::vector<Vec3>& cellCentres, const std::vector<label>& cells,
                   const Vec3& dir);

// The same with a direction per listed cell; `geometric` (refineMesh's
// geometricCut) cuts every cell by the plane through its centre.
CutResult cutCellsDirs(const PolyMesh& m, const std::vector<Vec3>& cellCentres, const std::vector<label>& cells,
                       const std::vector<Vec3>& dirs, bool geometric, bool dropBad = false);

// cellCuts from cut edges (each cut at its weight from the edge's start,
// edges numbered as foamEdgeNumbers) followed by meshCutter, as
// refineWallLayer uses them: the loop of each listed cell is walked
// through the cuts of its faces, every loop is checked again in cell
// order. Throws std::runtime_error where OpenFOAM's (verbose) cellCuts
// would print a warning or drop a loop.
CutResult cutCellsByEdges(const PolyMesh& m, const std::vector<label>& cells, const std::vector<label>& cutEdges,
                          const std::vector<double>& weights);

// One pass of OpenFOAM's splitCells: per candidate cell (in this order) the
// first cell edge whose faces make an angle larger than the feature angle
// (cos/sin given) cuts it, hexahedra topologically into two prisms unless
// `geometry`, other cells by the plane through the edge (edge cuts snapped
// to vertices within `snapTol`); cellCuts then drops loops that do not fit
// the ones before them, and meshCutter splits the rest.
struct SplitPass {
    std::vector<label> cutCells;  // cells with a loop, in candidate order
    std::vector<char> looped;     // per cell: its loop was kept
    label nLoops = 0;
    // The (verbose) cellCuts warnings, in order: "Found loop on cell ..."
    std::vector<std::string> warnings;
    CutResult cut;  // when nLoops > 0
};
SplitPass splitCellsPass(const PolyMesh& m, const std::vector<label>& candidates, double minCos, double minSin,
                         bool geometry, double snapTol);

}  // namespace vela::utilities::cutter
