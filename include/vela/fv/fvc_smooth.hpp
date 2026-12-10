// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Smoothing of the reciprocal local time step (OpenFOAM fvc::smooth,
// fvc::spread, fvc::sweep), on the host. The overloads that take the
// processor patches also run on meshes with cyclic and processor patches
// (every rank must call them), and with cyclicAMI patches when given the
// mesh's couplings (FvMesh::couplings()); the others refuse coupled patches.

#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::fv::fvc {

// Raises values so that no cell is more than (1 + coeff) times smaller than
// a neighbour's (fixed point of a face-cell wave). Meshes without coupled
// patches.
void smooth(const PolyMesh& mesh, std::vector<scalar>& field, scalar coeff);
// The same on a mesh with cyclic and processor patches (procs: the mesh's
// processor patches; every rank must call it).
void smooth(const PolyMesh& mesh, std::vector<scalar>& field, scalar coeff,
            const std::vector<parallel::ProcessorPatch>& procs, const Couplings* couplings = nullptr);

// Spreads the larger value across faces where alpha jumps by more than
// alphaDiff, nLayers cells deep.
void spread(const PolyMesh& mesh, std::vector<scalar>& field, const std::vector<scalar>& alpha, label nLayers,
            scalar alphaDiff);
void spread(const PolyMesh& mesh, std::vector<scalar>& field, const std::vector<scalar>& alpha, label nLayers,
            scalar alphaDiff, const std::vector<parallel::ProcessorPatch>& procs, const Couplings* couplings = nullptr);

// Sweeps the value of the nearest face where alpha jumps by more than
// alphaDiff, nLayers cells deep, keeping the larger of it and the field.
void sweep(const PolyMesh& mesh, const MeshGeometry& geometry, std::vector<scalar>& field,
           const std::vector<scalar>& alpha, label nLayers, scalar alphaDiff);
void sweep(const PolyMesh& mesh, const MeshGeometry& geometry, std::vector<scalar>& field,
           const std::vector<scalar>& alpha, label nLayers, scalar alphaDiff,
           const std::vector<parallel::ProcessorPatch>& procs, const Couplings* couplings = nullptr);

}  // namespace vela::fv::fvc
