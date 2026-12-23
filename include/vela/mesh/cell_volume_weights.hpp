// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Cell-to-cell interpolation between two meshes that overlap in space
// (OpenFOAM's meshToMesh, interpolationMethod cellVolumeWeight): each
// target cell takes the volume-weighted mean of the source cells it
// overlaps, the weights being the intersection volumes normalised by their
// sum. A target cell that overlaps no source cell has no weights.
//
// Intersection volumes are computed exactly on the host: each cell is split
// into tetrahedra (a triangle fan from the first point of each face, joined
// to the mean of the cell's points), and every pair of tetrahedra is
// intersected by clipping one against the four planes of the other
// (splitting the clipped pieces back into tetrahedra).

#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela {

struct CellVolumeWeights {
    std::vector<label> offsets;   // size nTargetCells + 1
    std::vector<label> cells;     // source cells
    std::vector<double> weights;  // normalised: sum 1 over each target cell with an overlap
    // Unnormalised intersection volumes (same layout), for diagnostics.
    std::vector<double> volumes;
    // Volumes of the target cells (sums of their tetrahedra).
    std::vector<double> targetVolumes;
};

// Overlaps smaller than 1e-6 of a cell's volume are dropped: of the smaller
// of the two cells (OpenFOAM's meshToMesh), or of the target's or the
// source's cell (OpenFOAM 13's cellsToCells intersection: of the cell of the
// mesh it maps from).
enum class OverlapTolerance { smaller, target, source };
CellVolumeWeights cellVolumeWeights(const PolyMesh& target, const PolyMesh& source,
                                    OverlapTolerance tol = OverlapTolerance::smaller);

// Volume of the intersection of two tetrahedra (vertices a[4], b[4], as
// x,y,z triples). Exposed for tests.
double tetTetOverlapVolume(const double (*a)[3], const double (*b)[3]);

}  // namespace vela
