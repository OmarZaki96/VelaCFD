// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Overset meshes on the finite-volume side (OpenFOAM v1912's
// dynamicOversetFvMesh and oversetFvPatchField):
//
//  - the inverseDistance stencil of vela/mesh/overset.hpp, recomputed after
//    every mesh move;
//  - interpolate(): the value of each interpolated cell becomes
//    (1 - f) psi + f sum_k w_k psi_donor_k (f = cellInterpolationWeight);
//    fields with an "overset" patch do it on every
//    correctBoundaryConditions, unless their name is suppressed or the
//    field is being solved for;
//  - the solve of a matrix whose field has an overset patch: the rows of
//    interpolated cells become (1 - f) (their equation) + norm f (psi -
//    sum_k w_k psi_donor_k), hole rows norm psi = norm psi_old, with norm the
//    diagonal plus the boundary's diagonal coefficients. The donor columns
//    are one-sided entries of an extended matrix addressing.

#include <memory>
#include <set>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/mesh/overset.hpp"

namespace vela::fv {

class FvContext;

class Overset {
public:
    Overset(const FvContext& ctx, std::vector<label> zoneID, overset::InverseDistanceSettings settings);

    // Recomputes the stencil on the context's current mesh (call after the
    // mesh moved and FvContext::meshMoved). previous: use the cell types of
    // the last update for its holes-turned-calculated rule.
    void update(const PolyMesh& mesh, const MeshGeometry& geometry);

    const overset::CellCellStencil& stencil() const { return stencil_; }
    const std::vector<label>& zoneID() const { return zoneID_; }

    // Field names that are never interpolated (OpenFOAM's
    // nonInterpolatedFields and oversetInterpolationSuppressed).
    void suppress(const std::string& name) { suppressed_.insert(name); }
    bool suppressed(const std::string& name) const;

    // In-place interpolation of the interpolated cells (T: scalar, Vec3, Tensor).
    template <class T>
    void interpolate(T* psi) const;

    // While a field is solved for, its boundary evaluation does not
    // interpolate (OpenFOAM: the mesh's extended addressing is active).
    bool solving() const { return solving_; }
    void setSolving(bool s) const { solving_ = s; }

    // Device data of the stencil.
    const Array<label>& cellTypes() const { return cellTypesD_; }
    const Array<scalar>& factor() const { return factorD_; }
    const Array<label>& interpolationCells() const { return interpCellsD_; }
    const Array<label>& stencilOffsets() const { return offsetsD_; }
    const Array<label>& stencilCells() const { return donorsD_; }
    const Array<scalar>& stencilWeights() const { return weightsD_; }
    // The matrix addressing with the donor entries (one interface
    // coefficient per stencil entry, after the base interfaces).
    const linalg::LduAddressing& extendedAddressing() const { return *extended_; }
    // Row (acceptor) of each stencil entry, in coefficient order.
    const Array<label>& entryRows() const { return entryRowsD_; }
    label nBaseCoeffs() const { return nBaseCoeffs_; }

private:
    const FvContext& ctx_;
    std::vector<label> zoneID_;
    overset::InverseDistanceSettings settings_;
    std::set<std::string> suppressed_;
    overset::CellCellStencil stencil_;
    bool updated_ = false;
    mutable bool solving_ = false;
    Array<label> cellTypesD_, interpCellsD_, offsetsD_, donorsD_, entryRowsD_;
    Array<scalar> factorD_, weightsD_;
    std::unique_ptr<linalg::LduAddressing> extended_;
    label nBaseCoeffs_ = 0;
};

}  // namespace vela::fv
