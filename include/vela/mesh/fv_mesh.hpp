// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <vector>

#include "vela/core/memory.hpp"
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

    // Linear interpolation weight of the owner value: phi_f = w*phi_O + (1-w)*phi_N.
    // Boundary faces: 1.
    const scalar* weights{nullptr};             // nFaces
    const scalar* deltaCoeffs{nullptr};         // nFaces, 1/|d|
    const scalar* nonOrthDeltaCoeffs{nullptr};  // nFaces, 1/max(n.d, 0.05|d|)

    const label* cellFaceOffsets{nullptr};  // nCells+1
    const label* cellFaces{nullptr};        // faces of each cell (internal and boundary, without empty patches)

    // +1 if cell c owns face f (normal points out of c), -1 otherwise.
    VELA_HD scalar faceSign(label c, label f) const { return owner[f] == c ? scalar(1) : scalar(-1); }
    // The cell on the other side of internal face f as seen from cell c.
    VELA_HD label otherCell(label c, label f) const { return owner[f] == c ? neighbour[f] : owner[f]; }
};

// Owns the device-resident finite-volume mesh. Built once from a PolyMesh:
// geometry is computed on the host (matching OpenFOAM) and uploaded. Patch
// definitions stay on the host because boundary conditions are dispatched per
// patch from host code.
class FvMesh {
public:
    explicit FvMesh(const PolyMesh& mesh);

    FvMeshView view() const;

    label nCells() const { return nCells_; }
    label nFaces() const { return nFaces_; }
    label nInternalFaces() const { return nInternalFaces_; }
    const std::vector<Patch>& patches() const { return patches_; }
    // Host copy of the geometry, kept for I/O, diagnostics and tests.
    const MeshGeometry& hostGeometry() const { return geometry_; }

private:
    label nCells_{0}, nFaces_{0}, nInternalFaces_{0};
    std::vector<Patch> patches_;
    MeshGeometry geometry_;

    Array<label> owner_, neighbour_;
    Array<Vec3> Sf_, Cf_, C_;
    Array<scalar> magSf_, V_, weights_, deltaCoeffs_, nonOrthDeltaCoeffs_;
    Array<label> cellFaceOffsets_, cellFaces_;
};

}  // namespace vela
