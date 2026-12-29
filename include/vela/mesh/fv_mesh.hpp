// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/device_geometry.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// Plain-old-data view of the finite-volume mesh, passed by value into
// kernels. All pointers refer to backend (device) memory.
//
// Face loops (owner/neighbour/Sf/...) are used for flux computation; the
// cell-gather CSR (cellFaceOffsets/cellFaces) lets kernels sum face
// contributions per cell without atomics, which keeps results deterministic
// and run-to-run reproducible on the GPU.
struct FvMeshView {
    label nCells{0};
    label nFaces{0};
    label nInternalFaces{0};

    const label* owner{nullptr};      // nFaces
    const label* neighbour{nullptr};  // nInternalFaces

    const Vec3* Sf{nullptr};       // nFaces, face area vectors (owner -> neighbour / outward)
    const scalar* magSf{nullptr};  // nFaces
    const Vec3* Cf{nullptr};       // nFaces, face centres
    const Vec3* C{nullptr};        // nCells, cell centres
    const scalar* V{nullptr};      // nCells, cell volumes
    // Cell volumes at the old time level: those before the last
    // FvMesh::movePoints, the same array as V on a static mesh.
    const scalar* V0{nullptr};  // nCells
    // Cell volumes two time levels back (backward ddt on a moving mesh):
    // V0 before the last new-step move, V on a static mesh.
    const scalar* V00{nullptr};  // nCells
    // OpenFOAM's V00 as Crank-Nicolson ddt asks for it: created on first
    // request (FvMesh::requestV00) as a copy of V0, else the same array as V0.
    const scalar* V00cn{nullptr};  // nCells

    // Linear interpolation weight of the owner value: phi_f = w*phi_O + (1-w)*phi_N.
    // Boundary faces: 1.
    const scalar* weights{nullptr};             // nFaces
    const scalar* deltaCoeffs{nullptr};         // nFaces, 1/|d|
    const scalar* nonOrthDeltaCoeffs{nullptr};  // nFaces, 1/max(n.d, 0.05|d|)

    const label* cellFaceOffsets{nullptr};  // nCells+1
    const label* cellFaces{nullptr};        // faces of each cell (internal and boundary, without empty patches)
    // cellFaces in OpenFOAM's face order (internal faces, then the patches
    // in order with the coupled ones where their patch is); the same array
    // as cellFaces on meshes without coupled patches.
    const label* cellFacesFoam{nullptr};

    // Ghost cells of coupled patches (see vela/mesh/coupling.hpp): cell
    // indices nCells .. nCells+nGhosts-1. Coupled faces are internal faces
    // whose neighbour is a ghost; C and V have nCells+nGhosts entries.
    label nGhosts{0};

    // +1 if cell c owns face f (normal points out of c), -1 otherwise.
    VELA_HD scalar faceSign(label c, label f) const { return owner[f] == c ? scalar(1) : scalar(-1); }
    // The cell on the other side of internal face f as seen from cell c.
    VELA_HD label otherCell(label c, label f) const { return owner[f] == c ? neighbour[f] : owner[f]; }
};

// Boundary faces of a coupled patch that one field overrides with a plain
// condition (OpenFOAM: `patchType cyclicAMI; type fixedValue;`): the
// field's patch is plain but its fvPatch stays the coupled one, so the face
// keeps the coupled delta and weight, and fields without the override
// (e.g. its gradient) still interpolate across: from the owner (weight)
// and the donor cells (AMI-weighted).
struct BoundaryCoupledFace {
    Vec3 delta{};
    scalar weight{1};
    std::vector<label> cells;
    std::vector<scalar> weights;
};
// Kernel view: per boundary face, CSR donors (none for plain faces).
struct BoundaryCoupledView {
    const label* offsets{nullptr};  // nBoundaryFaces+1, null without coupled faces
    const label* cells{nullptr};
    const scalar* weights{nullptr};
    const scalar* ownerWeight{nullptr};  // nBoundaryFaces
};

// Kernel view of the ghost-cell donors (Couplings, device copy).
struct GhostView {
    label nCells{0};
    label nGhosts{0};
    const label* donorOffsets{nullptr};  // nGhosts+1
    const label* donorCells{nullptr};
    const scalar* donorWeights{nullptr};
    const label* transform{nullptr};  // per ghost, -1 for none
    const Tensor* transforms{nullptr};
    const label* donorTransform{nullptr};  // per donor, -1 for none; null if none
};

// Owns the device-resident finite-volume mesh. Built once from a PolyMesh:
// geometry is computed on the host (matching OpenFOAM) and uploaded. Patch
// definitions stay on the host because boundary conditions are dispatched per
// patch from host code.
//
// Face numbering. Without coupled patches it is the PolyMesh numbering.
// With them, each coupled patch face (cyclic, ...) appears twice:
//   [0, nPolyInternal)                    polyMesh internal faces
//   [nPolyInternal, nInternalFaces)       coupled faces, as internal faces
//                                         (owner = patch cell, neighbour =
//                                         its ghost), one per ghost
//   [nInternalFaces, nFaces)              polyMesh boundary faces, in patch
//                                         order, including the coupled
//                                         patches' faces
// The boundary copies of coupled faces take no part in the discretisation
// (like empty faces); they only carry the patch values for output. Boundary
// face indices (f - nInternalFaces) are the same as in the PolyMesh, so
// boundary-face arrays need no remapping; patches() starts are shifted.
// Mesh fluxes (swept volumes, polyMesh numbering) of split cyclicAMI
// faces (PatchCoupling::amiFaceAreas): OpenFOAM v2412's
// cyclicAMIFvPatch::movePoints scaling.
void scaleSplitAmiSweptVolumes(const PolyMesh& mesh, std::vector<scalar>& sweptVolumes);

class FvMesh {
public:
    explicit FvMesh(const PolyMesh& mesh);
    // With explicitly given couplings (e.g. processor patches, whose ghost
    // geometry comes from another rank). `couplings` must cover the
    // PolyMesh's coupled patches.
    FvMesh(const PolyMesh& mesh, Couplings couplings);
    // With some boundary faces described as coupled (BoundaryCoupledFace;
    // false for a plain face), asked on every build.
    using BoundaryCouplingFn = std::function<bool(label polyFace, BoundaryCoupledFace& face)>;
    FvMesh(const PolyMesh& mesh, BoundaryCouplingFn boundaryCoupling);

    FvMeshView view() const;
    GhostView ghostView() const;

    label nCells() const { return nCells_; }
    label nGhosts() const { return couplings_.nGhosts; }
    label nFaces() const { return nFaces_; }
    label nInternalFaces() const { return nInternalFaces_; }
    // Internal faces of the PolyMesh (the coupled faces follow them).
    label nPolyInternalFaces() const { return nInternalFaces_ - couplings_.nGhosts; }
    const std::vector<Patch>& patches() const { return patches_; }
    const Couplings& couplings() const { return couplings_; }
    // True for the boundary faces of coupled patches (index f - nInternalFaces).
    bool coupledPatch(label patchi) const { return couplings_.patchGhostStart.at(patchi) >= 0; }
    // Coupled (internal) face of face i of coupled patch `patchi`.
    label coupledFace(label patchi, label i) const {
        return nPolyInternalFaces() + couplings_.patchGhostStart[patchi] + i;
    }
    // Faces of patch `patchi` as its face fields are written: the patch
    // size, or the stitched faces of an OpenFOAM 13 nonConformalCyclic
    // patch (which has no poly faces).
    label writtenPatchSize(label patchi) const {
        if (!couplings_.stitchedPatchSize.empty() && couplings_.stitchedPatchSize[patchi] >= 0)
            return couplings_.stitchedPatchSize[patchi];
        return patches_[patchi].size;
    }
    // Host copy of the geometry in this face numbering (cell arrays without
    // ghosts), kept for I/O, diagnostics and tests.
    // (A moving mesh's geometry is computed on the device; this copy comes
    // down when next asked for.)
    // Changes whenever the face addressing (owners, neighbours, coupled
    // faces) is built again; a move that keeps the faces keeps it.
    std::uint64_t topologyVersion() const { return topologyVersion_; }
    // The cell volumes (hostGeometry().cellVolumes), copied from the device
    // alone when the host geometry is behind.
    std::vector<scalar> hostCellVolumes() const;
    // The cell centres (hostGeometry().cellCentres), copied from the device
    // alone when the host geometry is behind.
    std::vector<Vec3> cellCentresHost() const;
    // Changes whenever the geometry is computed again (a build or a move).
    std::uint64_t geometryVersion() const { return geometryVersion_; }
    const MeshGeometry& hostGeometry() const {
        if (geometryStale_.load(std::memory_order_acquire)) refreshHostGeometry();
        return geometry_;
    }
    // Whether hostGeometry() is current without a copy from the device.
    bool hostGeometryCurrent() const { return !geometryStale_.load(std::memory_order_acquire); }
    // Frees the host copy of the face and cell geometry (face areas and
    // centres, cell centres and volumes), which the device arrays also
    // hold; hostGeometry() copies it back from the device, unchanged, when
    // asked for again. Solvers call it once the case is set up, so that
    // the time loop does not keep the geometry twice (on CPU builds the
    // device arrays are host memory too). The stitch of non-conformal
    // couples is kept.
    void releaseHostGeometry() const;
    // The centres of the given cells, gathered on the device and copied to
    // the host (when only a few are needed while hostGeometry() is stale).
    std::vector<Vec3> cellCentresAt(const Array<label>& cells) const;
    // |Sf| of faces [start, start + n), from the host geometry when it is
    // current, else copied from the device alone.
    std::vector<scalar> magSfAt(label start, label n) const;
    // The same for Sf.
    std::vector<Vec3> faceAreasAt(label start, label n) const;
    // The non-conformal stitch of the last build or move (nullptr: none),
    // without a copy of the geometry from the device.
    const ncc::StitchResult* stitchResult() const { return geometry_.stitch.get(); }
    // The geometry on the backend of a mesh moved there (nullptr before
    // the first such move).
    const DeviceGeometry* deviceGeometry() const { return deviceGeometry_.get(); }

    // Moves the mesh to the points of `moved` (the same topology as the
    // mesh this FvMesh was built from): recomputes the geometry and the
    // couplings (AMI weights) and updates the device arrays, in place where
    // their sizes are unchanged. The old cell volumes become V0, and the
    // volume each face swept (FvMesh numbering) is kept for the mesh
    // fluxes. oldPoints are the points at the start of the time step: a
    // second move in the same step (newTimeStep false) keeps V0 and the old
    // face centres of the first and sweeps from the same old points, as
    // OpenFOAM's fvMesh::movePoints. A mesh built with explicit couplings
    // (decomposed runs) must be given the couplings of the moved mesh, built
    // the same way (they must keep the ghost count and order).
    void movePoints(const PolyMesh& moved, const std::vector<Vec3>& oldPoints, bool newTimeStep = true,
                    const Couplings* couplings = nullptr);
    // Non-orthogonal correction vectors of the boundary-coupled faces (nf -
    // delta * nonOrthDeltaCoeff, as OpenFOAM's coupled patches; zero on
    // plain faces), one per boundary face; empty without such faces.
    const Array<Vec3>& boundaryCorrVecs() const { return boundaryCorrVecs_; }
    BoundaryCoupledView boundaryCoupledView() const;
    // True once movePoints has been called.
    bool moving() const { return moving_; }
    // OpenFOAM's fvMesh::V00() for Crank-Nicolson ddt (FvMeshView::V00cn):
    // created on first request as a copy of V0;
    // from then on each new time step's movePoints copies V0 into it before
    // V0 takes the current volumes (fvMesh::storeOldVol).
    void requestV00() const;
    bool hasV00cn() const { return hasV00cn_; }
    // The old cell volumes (V before a static mesh first moves).
    const Array<scalar>& V0() const { return moving_ || presetV0_ ? V0_ : V_; }
    // Crank-Nicolson time derivatives on this moving mesh: only solvers
    // validated against OpenFOAM's moving-mesh Crank-Nicolson set it.
    void allowCrankNicolsonMotion(bool on) const { crankNicolsonMotion_ = on; }
    bool crankNicolsonMotionAllowed() const { return crankNicolsonMotion_; }
    // A restart that brings the volumes before the last move (OpenFOAM's
    // V0): the first move makes them the old-old volumes.
    void presetOldVolumes(const std::vector<scalar>& V0);
    // A mesh rebuilt by a topology change that keeps the cells (v2412
    // createAMIFaces): the next new-step movePoints takes these as V0 (and
    // V00) instead of the current volumes, as OpenFOAM maps the old ones.
    void presetTopoChangeOldVolumes(std::vector<scalar> V0, std::vector<scalar> V00) {
        topoOldV0_ = std::move(V0);
        topoOldV00_ = std::move(V00);
    }
    // Volume swept by each face in the last movePoints (zero before).
    const Array<scalar>& sweptVolumes() const { return sweptVolumes_; }
    // Face centres before the last movePoints (host, this face numbering).
    // The same on the backend.
    const Array<Vec3>& oldFaceCentresDevice() const { return oldCf_; }
    const std::vector<Vec3>& oldFaceCentres() const {
        if (oldFaceCentresStale_) {
            oldFaceCentres_ = oldCf_.toHost();
            oldFaceCentresStale_ = false;
        }
        return oldFaceCentres_;
    }
    // Replaces the area vectors of the given faces (this numbering) and
    // their magnitudes, on the device and in the host geometry; the other
    // geometry (weights, delta coefficients) is kept, as OpenFOAM's
    // activePressureForceBaffleVelocity does when it rescales fvMesh::Sf.
    void setFaceAreas(const std::vector<std::pair<label, Vec3>>& faces);
    // Replaces the volumes and centres of the given cells, on the device and
    // in the host geometry (static meshes; the ghost centres are kept), as
    // OpenFOAM's cyclicACMIPolyPatch does after rescaling its faces.
    void setCellGeometry(const std::vector<label>& cells, const std::vector<scalar>& V, const std::vector<Vec3>& C);
    // Replaces the delta coefficients (deltaCoeffs and nonOrthDeltaCoeffs)
    // of faces start .. start+values.size()-1, on the device only (OpenFOAM
    // 13's filmFvPatch, whose deltaCoeffs follow the film thickness).
    void setFaceDeltaCoeffs(label start, const Array<scalar>& values);
    // PolyMesh face of each face of this numbering.
    const std::vector<label>& polyFaces() const { return polyFace_; }

private:
    // sameTopology: only the geometry (and coupling donors) changed since
    // the last build, so the face and cell addressing stays as uploaded.
    // deviceAssemble: the face and cell arrays come from deviceGeometry_
    // (moving non-conformal couples; geometry_ holds the stitched poly
    // geometry, only its stitched faces are read).
    void build(const PolyMesh& mesh, bool sameTopology = false, bool deviceAssemble = false);
    void uploadCouplings();
    void refreshHostGeometry() const;
    // movePoints with the geometry on the device; false when the FvMesh
    // arrays must be built again on the host (new coupled faces).
    bool moveOnDevice(const PolyMesh& moved, const std::vector<Vec3>& oldPoints, const Couplings* couplings);
    void uploadTopology(const std::vector<label>& owner, const std::vector<label>& neighbour, label nPI, label nPF);
    void buildOnDevice(const PolyMesh& mesh, bool sameTopology, label nPI, label nG, label nE);
    bool moveStitchedOnDevice(const PolyMesh& moved, const std::vector<Vec3>& oldPoints, const Couplings* couplings);

    label nCells_{0}, nFaces_{0}, nInternalFaces_{0};
    // The nonConformalError faces of moving couples: FvMesh faces
    // [errorStart_, errorStart_ + nErrorFaces_).
    label errorStart_{0}, nErrorFaces_{0};
    // The faces of couples between regions (nonConformalMappedWall):
    // [mappedStart_, mappedStart_ + nMappedFaces_).
    label mappedStart_{0}, nMappedFaces_{0};
    std::vector<Patch> patches_;
    Couplings couplings_;
    mutable MeshGeometry geometry_;
    // Atomic: hostGeometry() may be first asked for again from host threads
    // after releaseHostGeometry().
    mutable std::atomic<bool> geometryStale_{false};
    std::uint64_t topologyVersion_ = 0;               // geometry_ behind the device arrays
    std::uint64_t geometryVersion_ = 0;
    std::unique_ptr<DeviceGeometry> deviceGeometry_;  // moving meshes: geometry on the backend
    // Moving non-conformal couples on the device: the poly faces (and their
    // owner cells) whose geometry the stitch and the couplings read, and
    // the host geometry holding them (the rest unread).
    Array<label> stitchFacesDev_, stitchCellsDev_;
    std::vector<char> stitchFaceMask_;
    bool stitchPartial_ = false;
    MeshGeometry stitchGeometry_;

    Array<label> owner_, neighbour_;
    Array<Vec3> Sf_, Cf_, C_;
    Array<scalar> magSf_, V_, weights_, deltaCoeffs_, nonOrthDeltaCoeffs_;
    Array<scalar> V0_, V00_, sweptVolumes_;
    mutable Array<scalar> V00cn_;
    mutable bool hasV00cn_ = false;
    mutable bool crankNicolsonMotion_ = false;
    mutable std::vector<Vec3> oldFaceCentres_;
    mutable bool oldFaceCentresStale_ = false;  // oldFaceCentres_ behind oldCf_
    Array<Vec3> oldCf_;
    Array<label> polyFaceDev_, ghostVolumeCellDev_;
    Array<scalar> coupledWeightDev_;
    Array<Vec3> coupledDeltaDev_;
    std::vector<label> polyFace_;
    BoundaryCouplingFn boundaryCoupling_;
    Array<Vec3> boundaryCorrVecs_;
    Array<label> bcOffsets_, bcCells_;
    Array<scalar> bcWeights_, bcOwnerWeight_;
    bool moving_ = false;
    bool presetV0_ = false;
    std::vector<scalar> topoOldV0_, topoOldV00_;
    Array<label> cellFaceOffsets_, cellFaces_, cellFacesFoam_;
    Array<label> donorOffsets_, donorCells_, ghostTransform_, donorTransform_;
    Array<scalar> donorWeights_;
    Array<Tensor> transforms_;
};

}  // namespace vela
