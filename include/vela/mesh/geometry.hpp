// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// Primitive geometric quantities of a polyhedral mesh.
struct MeshGeometry {
    std::vector<Vec3> faceCentres;   // Cf
    std::vector<Vec3> faceAreas;     // Sf (area-weighted normal)
    std::vector<Vec3> cellCentres;   // C
    std::vector<scalar> cellVolumes; // V
};

// Computes face and cell geometry with the same decomposition OpenFOAM uses
// (face triangles around the vertex average; cell pyramids around the face
// centre average), so results match OpenFOAM to round-off on the same mesh.
// Runs once at start-up on the host; the result is then uploaded.
MeshGeometry computeGeometry(const PolyMesh& mesh);

// Basic quality metrics, a subset of OpenFOAM's checkMesh.
struct MeshQuality {
    scalar minVolume{0};
    scalar maxVolume{0};
    scalar totalVolume{0};
    scalar maxNonOrthogonality{0};  // degrees, over internal faces
    scalar avgNonOrthogonality{0};  // degrees, over internal faces
    scalar maxSkewness{0};          // OpenFOAM definition, all faces
    scalar maxCellOpenness{0};      // |sum(Sf)| / sum(|Sf|) per cell; ~0 for closed cells
};

MeshQuality checkMesh(const PolyMesh& mesh, const MeshGeometry& geo);

}  // namespace vela
