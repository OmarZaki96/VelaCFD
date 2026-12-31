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
    // Number of solution directions (OpenFOAM nSolutionD: directions
    // without empty patches normal to them; wedges count).
    int nSolutionD() const { return nSolutionD_; }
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

    // The mesh moved (polyMesh::movePoints): the solver has already moved
    // the PolyMesh's points and recomputed the geometry this TrackMesh was
    // made with; oldPoints are the points at the start of the time step.
    // From now on the tracking moves the tets from the old to the new
    // geometry across the step. The tet base points are kept (as v1912).
    void movePoints(const std::vector<Vec3>& oldPoints);
    // cyclicAMI crossing: per boundary face, the receiving neighbour face
    // (TrackMeshView::amiReceive); empty to clear.
    void setAmiReceive(const std::vector<label>& receive);
    bool hasAmi() const { return !amiReceiveHost_.empty(); }
    // Plain cyclic crossing (TrackMeshView::cycReceive, cycTransform,
    // cycT); receive empty to clear.
    void setCyclicReceive(const std::vector<label>& receive, const std::vector<label>& transform,
                          const std::vector<Tensor>& tensors);
    bool hasCyclic() const { return !cycReceiveHost_.empty(); }
    // processorCyclic patches of a rotational cyclic: per mesh patch, the
    // receiving patch's forwardT (neighbour -> this side), which turns U of
    // a parcel arriving through it (correctAfterParallelTransfer).
    void setProcessorRotations(const std::vector<label>& perPatch, const std::vector<Tensor>& tensors) {
        procRotIndex_ = perPatch;
        procRot_ = tensors;
    }
    const Tensor* processorRotation(label patchi) const {
        if (patchi < 0 || static_cast<std::size_t>(patchi) >= procRotIndex_.size()) return nullptr;
        const label t = procRotIndex_[static_cast<std::size_t>(patchi)];
        return t >= 0 ? &procRot_[static_cast<std::size_t>(t)] : nullptr;
    }
    // v2412 pointFace: per boundary face, the neighbour faces of its AMI
    // addressing (CSR offsets over the boundary faces, polyMesh faces) and
    // its patch's AMI ownership (TrackMeshView::amiCand*); empty to clear.
    void setAmiCandidates(const std::vector<label>& offsets, const std::vector<label>& faces,
                          const std::vector<label>& owner, const std::vector<scalar>& fraction);
    // OpenFOAM 13 non-conformal couple crossing (TrackMeshView::nccOffsets
    // ... nccTargetFace); offsets empty to clear.
    struct NonConformalRays {
        std::vector<label> offsets, targets;  // per boundary face: target indices
        std::vector<label> targetOffsets;     // per target: its polygon's points
        std::vector<Vec3> targetOld, targetNew;
        std::vector<label> targetCell, targetFace;
    };
    void setNonConformalRays(const NonConformalRays& r);
    // particle::stepFractionSpan of the current sub-cycle ((0, 1) outside).
    void setStepFractionSpan(scalar start, scalar scale) const {
        spanStart_ = start;
        spanScale_ = scale;
    }
    bool moving() const { return moving_; }
    // cell::centre of cell c with the points p.
    Vec3 cellCentreOF(label c, const std::vector<Vec3>& p) const;

private:
    void buildSearch();
    bool parallel_ = false;  // decomposed run with processor patches
    bool moving_ = false;
    std::vector<Vec3> oldPointsHost_, ccOldHost_, ccNewHost_;
    // OpenFOAM 13 (Foundation geometry): the old cell centres are the
    // mesh's cell centres before the motion (polyMesh::oldCellCentres).
    std::vector<Vec3> prevCentres_;
    // The points of the last movePoints, and whether its centres were the
    // geometry's (OpenFOAM 13): the next move's old points and centres.
    std::vector<Vec3> lastPointsHost_;
    bool lastMoved_ = false;
    Array<Vec3> oldPoints_, ccOld_, ccNew_;
    std::vector<label> amiReceiveHost_;
    mutable scalar spanStart_ = 0, spanScale_ = 1;
    Array<label> amiReceive_;
    std::vector<label> cycReceiveHost_, cycTransformHost_;
    std::vector<Tensor> cycTHost_;
    std::vector<label> procRotIndex_;
    std::vector<Tensor> procRot_;
    Array<label> cycReceive_, cycTransform_;
    Array<Tensor> cycT_;
    std::vector<label> amiCandOffsetsHost_, amiCandFacesHost_, amiOwnerHost_;
    Array<label> amiCandOffsets_, amiCandFaces_, amiOwner_;
    std::vector<scalar> amiFractionHost_;
    Array<scalar> amiFraction_;
    NonConformalRays nccHost_;
    Array<label> nccOffsets_, nccTargets_, nccTargetOffsets_, nccTargetCell_, nccTargetFace_;
    Array<Vec3> nccTargetOld_, nccTargetNew_;
    const PolyMesh& mesh_;
    const MeshGeometry& geometry_;
    std::vector<label> cellOffsetsHost_, cellFacesHost_, tetBaseHost_, facePatchHost_;
    Array<Vec3> points_, cellCentres_;
    Array<label> faceOffsets_, faceVertices_, owner_, neighbour_, cellOffsets_, cellFaces_, tetBase_, facePatch_;
    Array<scalar> cellLength_;
    int nGeometricD_ = 3, nSolutionD_ = 3;
    int geometricD_[3] = {1, 1, 1};
    Vec3 mid_;
    // Uniform bins of cell centres for the nearest-cell search.
    Vec3 binMin_, binSize_;
    int nBins_[3] = {1, 1, 1};
    std::vector<label> binOffsets_, binCells_;
};

}  // namespace vela::lagrangian
