// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Device copy of the mesh for particle tracking (vela/lagrangian/tracking.hpp),
// in OpenFOAM's numbering, with the tet decomposition base points
// (polyMeshTetDecomposition::findFaceBasePts, or polyMesh/tetBasePtIs if
// present) and the host-side cell search used to place injected particles.

#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {
struct MeshExtras;
}

namespace vela::lagrangian {

class TrackMesh {
public:
    // tetBasePtIsFile: polyMesh/tetBasePtIs if the case has one ("" if not).
    // extras: the boundary-file entries of a decomposed case; the tet base
    // points of the processor faces are then shared with the neighbouring
    // processor (found by the lower rank from both cell centres, as
    // OpenFOAM's coupled faces), and the bounds and geometric directions
    // are those of the whole mesh.
    TrackMesh(const PolyMesh& mesh, const MeshGeometry& geometry, const std::vector<label>* tetBasePtIs = nullptr,
              const io::MeshExtras* extras = nullptr);

    TrackMeshView view() const;
    // The same mesh on the host (for host-side tracking).
    TrackMeshView hostView() const;
    const PolyMesh& mesh() const { return mesh_; }
    const MeshGeometry& geometry() const { return geometry_; }
    const std::vector<label>& tetBasePtIs() const { return tetBaseHost_; }
    // primitiveMesh::cells() on the host.
    const std::vector<label>& cellOffsets() const { return cellOffsetsHost_; }
    const std::vector<label>& cellFaces() const { return cellFacesHost_; }
    // cbrt(V) per cell (KinematicCloud::cellLengthScale), on the device.
    const Array<scalar>& cellLengthScale() const { return cellLength_; }
    // Number of geometric directions (OpenFOAM nGeometricD: directions
    // without empty or wedge patches normal to them) and the mesh bounding
    // box centre.
    int nGeometricD() const { return nGeometricD_; }
    const int* geometricD() const { return geometricD_; }
    Vec3 boundsMidpoint() const { return mid_; }

    // polyMesh::findCellFacePt: the cell whose tets contain p, tried first
    // in the cell with the nearest centre, then in its face neighbours
    // (-1 if none). Without `exhaustive`, a point that is in none of these
    // cells is reported outside without searching every cell (for many
    // queries of points that are mostly outside the mesh).
    label findCell(const Vec3& p, bool exhaustive = true) const;
    // polyMesh::findNearestCell (nearest centre).
    label findNearestCell(const Vec3& p) const;
    // True if p is inside one of the tets of cell c (findTetFacePt).
    bool insideCellTets(label c, const Vec3& p) const;

private:
    const PolyMesh& mesh_;
    const MeshGeometry& geometry_;
    std::vector<label> cellOffsetsHost_, cellFacesHost_, tetBaseHost_, facePatchHost_;
    Array<Vec3> points_, cellCentres_;
    Array<label> faceOffsets_, faceVertices_, owner_, neighbour_, cellOffsets_, cellFaces_, tetBase_, facePatch_;
    Array<scalar> cellLength_;
    int nGeometricD_ = 3;
    int geometricD_[3] = {1, 1, 1};
    Vec3 mid_;
    // Uniform bins of cell centres for the nearest-cell search.
    Vec3 binMin_, binSize_;
    int nBins_[3] = {1, 1, 1};
    std::vector<label> binOffsets_, binCells_;
};

}  // namespace vela::lagrangian
