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
//    diagonal plus the boundary's diagonal coefficients. As OpenFOAM's
//    fvMeshPrimitiveLduAddressing::addAddressing, each (acceptor, donor)
//    pair that is not already a face becomes an extra face of an extended
//    addressing in upper-triangular order, with the donor coefficient on the
//    acceptor's side only, so the smoothers and preconditioners see the
//    same matrix layout as OpenFOAM's.

#include <iosfwd>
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
    const std::string& method() const { return settings_.method; }

    // Field names that are never interpolated (OpenFOAM's
    // nonInterpolatedFields and oversetInterpolationSuppressed).
    void suppress(const std::string& name) { suppressed_.insert(name); }
    void unsuppress(const std::string& name) { suppressed_.erase(name); }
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
    // The extended addressing (base faces and the extra donor faces, in
    // upper-triangular order).
    const linalg::LduAddressing& extendedAddressing() const { return *extended_; }
    // New index of each base face, the face of each stencil entry, and
    // whether the entry's coefficient is the face's upper (acceptor <
    // donor) or lower one.
    const Array<label>& faceMap() const { return faceMapD_; }
    const Array<label>& entryFaces() const { return entryFacesD_; }
    const Array<label>& entryUpper() const { return entryUpperD_; }
    label nBaseCoeffs() const { return nBaseCoeffs_; }

    // OpenFOAM's oversetAdjustPhi on a face flux (device, nFaces): per zone,
    // scales the fluxes on the faces between calculated and interpolated
    // cells so that the zone's fringe outflow balances its inflow.
    void adjustPhi(scalar* phi, label nInternalFaces, std::ostream& log) const;
    // OpenFOAM's normalisation fix-up: cells with |norm| < SMALL get the
    // norm walked out from the non-hole cells across the hole cells (each
    // front cell takes the average of its set neighbours, in OpenFOAM's
    // cell-face order).
    void stabiliseNorm(std::vector<scalar>& norm) const;

private:
    const FvContext& ctx_;
    std::vector<label> zoneID_;
    overset::InverseDistanceSettings settings_;
    std::set<std::string> suppressed_;
    overset::CellCellStencil stencil_;
    bool updated_ = false;
    mutable bool solving_ = false;
    Array<label> cellTypesD_, interpCellsD_, offsetsD_, donorsD_, faceMapD_, entryFacesD_, entryUpperD_;
    Array<scalar> factorD_, weightsD_;
    std::unique_ptr<linalg::LduAddressing> extended_;
    // Fringe faces (internal; calculated on one side, interpolated on the
    // other) in face order: +1 if the owner is the calculated cell, else
    // -1, and the owner's zone.
    std::vector<label> fringeFaces_, fringeZone_;
    std::vector<int> fringeSign_;
    // Host topology of the last update (for stabiliseNorm).
    std::vector<label> owner_, neighbour_;
    Array<label> fringeFacesD_;
    label nBaseCoeffs_ = 0;
};

}  // namespace vela::fv
