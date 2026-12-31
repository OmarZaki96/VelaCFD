// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Prism layers on wall patches of a polyMesh (the layer stage of
// `vela polyHexcoreMesh`, docs/meshing.md). The wall points move into the
// fluid along their normals by a thickness each, the cells next to the wall
// shrink, and the gap is filled by nLayers prisms per wall face, thinnest at
// the wall (expansionRatio between layers). Points that cannot move (on a
// boundary face that gets no layers, or on an edge of the layered region)
// keep thickness 0, and the layers taper to them. Thicknesses are halved
// where a cell would invert, until every cell is valid.
#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::mesher {

struct LayerSettings {
    int nLayers = 3;
    // Grown from the surface with mitred corners (layerControls
    // mitreEdges): a column's direction is the point's own drop to the
    // real surface, so wall faces far from the point's mean normal do not
    // fix it (they would at every mitred edge).
    bool mitreEdges = false;
    double expansionRatio = 1.2;
    // Thickness of the layer farthest from the wall, relative to the local
    // cell size; the total follows from nLayers and expansionRatio.
    double finalLayerThickness = 0.3;
    // Below this total thickness (relative to the local cell size) a point
    // gets no layers.
    double minThickness = 0.05;
    // Smoothing passes that taper the thickness towards points without
    // layers.
    int nSmoothThickness = 10;
    // At most this fraction of the shortest edge from a wall point into
    // the fluid, so no cell next to the wall is crushed.
    double maxEdgeFraction = 0.5;
    // Thicknesses shrink where a face next to a moved point gets more
    // non-orthogonal than this (degrees); cells already over it keep their
    // points.
    double maxNonOrtho = 70;
    // ... or where a cell gets this many times smaller than a neighbour.
    double maxVolumeRatio = 1000;
    // Smallest interpolation weight across a face (snappyHexMesh's
    // minFaceWeight).
    double minFaceWeight = 0.0;
    // 0 (default): a wall face gets layer cells only when all its points
    // move; its neighbours keep their cells, which step over the layer end.
    // 1: faces with only some points moved get tapered (wedge) layer cells;
    // over warped cut-cell wall faces those invert face tets (motorBike).
    int mixedFaceLayers = 0;
    // Boundary patches (by index) that layers slide along: their points
    // move in the patch plane and the layer columns get side faces on the
    // patch (the front and back of a 2-D mesh one cell thick).
    std::vector<char> slidePatches;
};

struct LayerStats {
    std::size_t wallFaces = 0;        // faces of layered patches
    std::size_t layeredFaces = 0;     // with layers (some point moved)
    std::size_t layerCells = 0;       // prism cells added
    std::size_t collapsedPoints = 0;  // wall points left at thickness 0
    double meanThickness = 0;         // over moved points, relative to cell size
    int shrinkPasses = 0;             // passes that halved thicknesses
};

// layered[p]: patch p gets layers. cellSize[c]: the local cell size (cube
// edge) of cell c. The result keeps the patches (in order, with more faces)
// and appends the layer cells after the existing ones.
//
// bottom (optional, one entry per mesh point): layers grown from the
// surface. The mesh's wall was meshed against an offset surface; bottom[p]
// is where wall point p lies on the real surface (or NaN where it has no
// layers). Each wall point then drops to bottom[p] and the gap between it
// and its old position fills with the layers: the cells next to the wall
// keep their shape, and where a column has to go (bad cells) the point's
// thickness shrinks towards the real surface, so the cell above grows.
PolyMesh addLayers(const PolyMesh& mesh, const std::vector<char>& layered, const std::vector<double>& cellSize,
                   const LayerSettings& settings, LayerStats& stats,
                   const std::vector<std::array<double, 3>>* bottom = nullptr);

}  // namespace vela::mesher
