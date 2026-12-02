// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// Structured hexahedral box [origin, origin+size] with nx*ny*nz cells, in
// valid polyMesh ordering. Patches: xMin, xMax, yMin, yMax, zMin, zMax.
// Used by tests and benchmarks; real cases come from OpenFOAM's polyMesh.
PolyMesh makeBoxMesh(label nx, label ny, label nz, Vec3 size = {1, 1, 1}, Vec3 origin = {0, 0, 0});

}  // namespace vela
