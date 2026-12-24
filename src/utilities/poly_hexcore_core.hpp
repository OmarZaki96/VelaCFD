// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The poly-hexcore mesher as a function, for tools that drive it with a
// dictionary of their own (cartesian2DMesh).
#pragma once

#include <map>
#include <string>
#include <vector>

#include "tri_surface_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

// A geometry given in memory instead of a file: its triangles, and the
// patch type of each region (default wall).
struct SurfaceOverride {
    TriSurfaceData surface;
    std::vector<std::string> types;
};

// The mesh that `vela polyHexcoreMesh` writes for `dict` (a
// polyHexcoreMeshDict), with geometries named in `surfaces` taken from
// there. Box sides of the same name are one patch.
// `zones`: where the cellZones and faceZones of zone surfaces go (none
// without zone surfaces); may be null.
PolyMesh buildPolyHexcoreMesh(const std::string& caseDir, const io::Dictionary& dict,
                              const std::map<std::string, SurfaceOverride>* surfaces, io::MeshExtras* zones = nullptr);

}  // namespace vela::utilities
