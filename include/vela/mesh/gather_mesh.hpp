// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// Decomposed runs: every processor's part of the mesh gathered as one
// (disconnected) mesh: the cells in rank order; internal faces first, then
// the faces of each non-processor patch in rank order (the patches keep
// their indices), then every processor-patch face in one last patch (each
// side owned by its own cell). The geometry is each processor's own.
// Collective.
void gatherMesh(const PolyMesh& m, const MeshGeometry& g, PolyMesh& out, MeshGeometry& go);

}  // namespace vela
