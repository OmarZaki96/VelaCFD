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
#include "vela/io/case.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/mesh/overset.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/remote_cells.hpp"

namespace vela::fv {

class FvContext;

class Overset {
public:
    // A decomposed run: decomposePar's addressing (and, for the whole-mesh
    // search, the undecomposed mesh, where every processor computes the
    // stencil as in a serial run). Donors on other processors are fetched
    // as remote values.
    struct Decomposition {
        PolyMesh global;
        std::vector<label> cellAddr;   // own cell -> global cell
        std::vector<label> pointAddr;  // own point -> global point
        std::vector<label> faceAddr;   // own face -> global face
        std::vector<int> cellProc;     // global cell -> processor
        std::vector<label> cellLocal;  // global cell -> cell on its processor
        std::vector<label> zoneID;     // global zoneID
        overset::ProcessorAddressing addr;
    };

    // Decomposed runs: whether the stencil is searched on the whole mesh
    // (cellVolumeWeight, or VELA_OVERSET_WHOLE_MESH=1), which needs
    // Decomposition::global, cellProc, cellLocal and zoneID; otherwise each
    // processor searches its own cells (Decomposition::addr only).
    static bool wholeMeshSearch(const overset::InverseDistanceSettings& settings);

    Overset(const FvContext& ctx, std::vector<label> zoneID, overset::InverseDistanceSettings settings,
            std::unique_ptr<Decomposition> decomposition = nullptr);
    ~Overset();
    // OpenFOAM's cellCellStencil reads the start time's cellTypes (if
    // present) as the old-time cell types: the first stencil update turns
    // former holes that became calculated into interpolated cells (or holes)
    // as in a run that never stopped. Cells of this processor.
    void setStartCellTypes(const std::vector<label>& cellTypes);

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
    // A field result's acceptor pass. From ESI v2312 every field function
    // and operator evaluates its result's coupled patches
    // (GeometricField::correctLocalBoundaryConditions, localConsistency),
    // and an overset patch then interpolates the result at the acceptors.
    // v2212-v2306 (the same overset solvers otherwise) leave the result as
    // computed. Only ESI v2212-v2306 cases skip the pass, so v1912-rule
    // and Foundation paths calling this keep their interpolation.
    template <class T>
    void interpolateResult(T* psi) const {
        if (io::esiSince(2312) || !io::esiSince(2212)) interpolate(psi);
    }

    // While a field is solved for, its boundary evaluation does not
    // interpolate (OpenFOAM: the mesh's extended addressing is active).
    bool solving() const { return solving_; }
    void setSolving(bool s) const { solving_ = s; }

    // Decomposed runs: donors on other processors are the stencil cells
    // nCells + slot (slot < nRemote()).
    bool distributed() const { return dec_ != nullptr; }
    // Owner and neighbour of the internal faces (serial mesh).
    // OpenFOAM v2412 after an overset solve: a hole cell next to a
    // calculated cell takes the value of the last such neighbour in
    // internal-face order (on the device). False when there is none.
    template <class T>
    bool copyHoleNeighbours(T* psi) const;
    const std::vector<label>& owners() const { return owner_; }
    const std::vector<label>& neighbours() const { return neighbour_; }
    label nRemote() const { return remote_ ? remote_->nSlots() : 0; }
    // Cell types of the cell across each processor face (FvMesh coupled
    // face numbering, index f - nPolyInternalFaces); empty in serial runs.
    const std::vector<label>& ghostCellTypes() const { return ghostTypes_; }

    // Device data of the stencil.
    const Array<label>& cellTypes() const { return cellTypesD_; }
    // OpenFOAM's "Overset analysis" lines of the last update: counts over
    // all processors; inverseDistance also splits the interpolated cells
    // by where their donors are (local, mixed local/remote, remote).
    void printAnalysis(std::ostream& os) const;
    // The cell types of the own cells, then of the ghost cells across the
    // processor faces (nCells + nGhosts values; the cell masks of the
    // solvers are this long so face loops read the neighbour's mask).
    const Array<label>& cellTypesWithGhosts() const { return cellTypesExtD_; }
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
    // v2412's oversetAdjustPhi(phi, U, zoneId): one correction for the
    // internal fringe faces of zone zoneId (all zones for -1), fluxes taken
    // out of the calculated cell, massIn/(massOut + SMALL); processor
    // fringe faces only for a given zone (counted on the calculated side,
    // outflows scaled by the full factor).
    void adjustPhiV2412(scalar* phi, label nInternalFaces, label zoneId) const;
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
    label nUpdates_ = 0;
    mutable bool solving_ = false;
    Array<label> cellTypesD_, cellTypesExtD_, interpCellsD_, offsetsD_, donorsD_, faceMapD_, entryFacesD_, entryUpperD_;
    Array<scalar> factorD_, weightsD_;
    std::unique_ptr<linalg::LduAddressing> extended_;
    // Fringe faces (internal; calculated on one side, interpolated on the
    // other) in face order: +1 if the owner is the calculated cell, else
    // -1, and the owner's zone.
    std::vector<label> fringeFaces_, fringeZone_;
    std::vector<int> fringeSign_;
    // Whether each fringe face counts in the zone's in/outflow (processor
    // faces count on their calculated side only).
    std::vector<char> fringeCount_;
    label nZones_ = 0;
    // Host topology of the last update (for stabiliseNorm).
    std::vector<label> owner_, neighbour_;
    Array<label> fringeFacesD_, fringeZoneD_, fringeCountD_;
    Array<scalar> fringeSignD_;
    // Hole cells with a calculated neighbour, and that neighbour (the last
    // in face order).
    Array<label> holeCellsD_, holeSrcD_;
    label nBaseCoeffs_ = 0;
    // Decomposed runs.
    std::unique_ptr<Decomposition> dec_;
    std::vector<label> globalTypes_;
    // The start time's cellTypes (undecomposed numbering when decomposed;
    // empty: every cell calculated).
    std::vector<label> startTypes_;
    std::shared_ptr<parallel::RemoteCells> remote_;
    // The global stencil of the last update, mapped to this processor.
    void distributedStencil(const PolyMesh& mesh);
    void localStencil(const PolyMesh& mesh);
    void checkSearchPart(const PolyMesh& mesh, const MeshGeometry& wholeGeometry) const;
    void checkDistributedStencil(const PolyMesh& mesh, const overset::CellCellStencil& whole,
                                 const std::vector<label>& previous) const;
    std::vector<label> ghostTypes_;
    // Interface coefficients of the base addressing: the row of each
    // (device), and their number.
    Array<label> ifCoeffRowD_;
    label nBaseFaces_ = 0, nBaseIfCoeffs_ = 0;

public:
    // The base interface coefficients' rows (device) and counts, for
    // FvMatrix::solveOverset.
    const Array<label>& interfaceCoeffRows() const { return ifCoeffRowD_; }
    label nBaseFaces() const { return nBaseFaces_; }
    label nBaseInterfaceCoeffs() const { return nBaseIfCoeffs_; }
};

}  // namespace vela::fv
