// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Smoothing of the reciprocal local time step (OpenFOAM fvc::smooth,
// fvc::spread, fvc::sweep), on the host. Meshes without coupled patches.

#include <vector>

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv::fvc {

// Raises values so that no cell is more than (1 + coeff) times smaller than
// a neighbour's (fixed point of a face-cell wave).
void smooth(const PolyMesh& mesh, std::vector<scalar>& field, scalar coeff);

// Spreads the larger value across faces where alpha jumps by more than
// alphaDiff, nLayers cells deep.
void spread(const PolyMesh& mesh, std::vector<scalar>& field, const std::vector<scalar>& alpha, label nLayers,
            scalar alphaDiff);

// Sweeps the value of the nearest face where alpha jumps by more than
// alphaDiff, nLayers cells deep, keeping the larger of it and the field.
void sweep(const PolyMesh& mesh, const MeshGeometry& geometry, std::vector<scalar>& field,
           const std::vector<scalar>& alpha, label nLayers, scalar alphaDiff);

}  // namespace vela::fv::fvc
