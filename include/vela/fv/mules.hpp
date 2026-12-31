// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Multidimensional universal limiter for explicit solution (MULES), as used
// by OpenFOAM's VOF solvers to keep a phase fraction bounded:
//
//  * explicit form (MULESCorr no): the high-order flux phiPsi is split into
//    the bounded upwind flux phiBD and a correction phiCorr = phiPsi - phiBD;
//    a face limiter lambda in [0, 1] scales the correction so that the
//    explicit update psi = psi0 - dt div(phiBD + lambda phiCorr) stays inside
//    the local extrema of psi (and inside [psiMin, psiMax]);
//  * corrector form (MULESCorr yes, OpenFOAM's CMULES): psi already holds an
//    implicit bounded (upwind) solution; only the correction flux is limited
//    and applied, psi -= dt div(lambda phiCorr).
//
// The limiter is iterative (nLimiterIter sweeps): per cell, the largest
// incoming and outgoing corrections that keep psi bounded give the cell
// factors lambda+ and lambda-, and each face takes the smaller factor of the
// two cells it connects (in the direction of its correction flux).
//
// GPU form: every per-cell sum is a gather over the cell's faces (no
// atomics), in increasing face order, which is OpenFOAM's accumulation
// order. Coupled faces are internal faces with ghost neighbours, so the
// cell factors are copied to the ghosts between the two halves of a sweep.
// The density is one and the explicit sources are zero (interFoam).

#include <vector>

#include "vela/fv/vol_field.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::fv::mules {

// OpenFOAM's fvMesh::Vsc()/Vsc0() inside a sub-cycle on a moving mesh:
// while an object of this class lives (on this thread), the MULES limiter
// and the old-time term of the explicit update use the cell volumes
// interpolated linearly between V0 and V to the sub-cycle's end (tFrac)
// and start (t0Frac), as fractions of the main time step. A fraction
// within SMALL of 1 (end) or 0 (start) takes V or V0 itself. Nothing
// changes on a static mesh.
class SubCycleVolumes {
public:
    SubCycleVolumes(const FvContext& ctx, double tFrac, double t0Frac);
    ~SubCycleVolumes();
    SubCycleVolumes(const SubCycleVolumes&) = delete;
    SubCycleVolumes& operator=(const SubCycleVolumes&) = delete;

private:
    Array<scalar> V_, V0_;
    const scalar* prevV_;
    const scalar* prevV0_;
};

// The cell volumes OpenFOAM's fvMesh::Vsc() gives now: the sub-cycle's
// (SubCycleVolumes) or the mesh's own.
const scalar* Vsc(const FvContext& ctx);

// fvSolution/solvers/<field> settings of the limiter.
struct Controls {
    label nLimiterIter = 3;
    scalar smoothLimiter = 0;
    scalar extremaCoeff = 0;
    scalar boundaryExtremaCoeff = 0;
    // OpenFOAM Foundation's (13) limiter: the first sweep counts no limited
    // incoming correction, each sweep replaces lambda (v1912 keeps the
    // smallest so far), wedge faces take no correction, the sweeps stop
    // once the largest lambda change weighted with |phiCorr| / (V rDeltaT)
    // falls below tol (0: never), and globalBounds bounds by psiMin/psiMax
    // only. The corrector form applies (rDeltaT - Sp) psi - div(phiCorr)
    // with no explicit source.
    bool foundation = false;
    scalar tol = 0;
    bool globalBounds = false;
    // The Foundation corrector with a density (OpenFOAM 14 CMULES
    // correct(rho, ...)): SuCorr = V (rho rDeltaT - Sp) psi and
    // psi = ((rho rDeltaT - Sp) psi - div(phiCorr))/(rho rDeltaT - Sp).
    bool foundationRho = false;
};
// Reads the limiter settings; the corrector form requires nLimiterIter.
Controls readControls(const io::Dictionary& solverDict, bool corrector);
// OpenFOAM Foundation's MULES::control: the optional MULES sub-dictionary
// (nIter, tolerance, globalBounds, smoothingCoeff, extremaCoeff,
// boundaryExtremaCoeff), else nLimiterIter and MULEStolerance; nIter
// defaults to 3, every coefficient to 0, and one sweep has no tolerance.
Controls readFoundationControls(const io::Dictionary& solverDict);

// Corrector form, OpenFOAM's MULES::correct(rho = 1, psi, phi, phiCorr,
// psiMax, psiMin): limits phiCorr in place (outflow boundary faces, where
// phi + phiCorr > 0, are limited as well) and applies it to psi.
// rDeltaTc, when given (here and in limitCorrector, correctUnlimited and
// limitCorrBD), holds a per-cell 1/deltaT (local time stepping) that
// replaces rDeltaT. Sp and Su, when given, are the per-cell implicit
// and explicit sources of the transported quantity (OpenFOAM's Sp, Su:
// psi = (psi rDeltaT + Su - div(phiCorr))/(rDeltaT - Sp)); null is zero.
// rho, when given, is a per-cell density of the transported quantity
// (MULES::correct(rho, psi, ...)): psi = (rho psi rDeltaT + Su -
// div(phiCorr))/(rho rDeltaT - Sp).
// lambdaOut, when given, receives the face limiter (OpenFOAM's list form
// scales each of the summed corrections by it).
void correct(volScalarField& psi, scalar rDeltaT, const surfaceScalarField& phi, surfaceScalarField& phiCorr,
             scalar psiMax, scalar psiMin, const Controls& c, const scalar* rDeltaTc = nullptr,
             const scalar* Sp = nullptr, const scalar* Su = nullptr, const scalar* rho = nullptr,
             Array<scalar>* lambdaOut = nullptr);

// OpenFOAM 13 CMULES::limitCorr(controls, rho = 1, psi, phiBD, phiCorr, Sp,
// psiMax, psiMin) (Controls::foundation): limits phiCorr in place, psi
// holding the predicted solution; phiBD is the flux of the outflow test on
// boundary faces. psiMaxCells: a per-cell maximum (null: psiMax).
void limitCorrector(volScalarField& psi, scalar rDeltaT, const surfaceScalarField& phiBD, surfaceScalarField& phiCorr,
                    scalar psiMax, scalar psiMin, const Controls& c, const scalar* Sp = nullptr,
                    const scalar* psiMaxCells = nullptr, const scalar* rDeltaTc = nullptr);
// OpenFOAM 13 MULES::correct(rho = 1, psi, phiCorr, Sp), unlimited:
// psi = ((rDeltaT - Sp) psi - surfaceIntegrate(phiCorr))/(rDeltaT - Sp),
// then the boundary conditions.
void correctUnlimited(volScalarField& psi, scalar rDeltaT, const surfaceScalarField& phiCorr,
                      const scalar* Sp = nullptr, const scalar* rDeltaTc = nullptr);
// Explicit form, OpenFOAM's MULES::explicitSolve(rho = 1, psi, phi, phiPsi,
// psiMax, psiMin) with psi.oldTime() = psi0: replaces phiPsi by the limited
// flux phiBD + lambda (phiPsi - phiBD) and sets
// psi = psi0 - dt div(phiPsi).
// rho and rho0, when given, are the per-cell density and its old-time value:
// psi = (rho0 psi0 rDeltaT + Su - div(phiPsi))/(rho rDeltaT - Sp).
void explicitSolve(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phi,
                   surfaceScalarField& phiPsi, scalar psiMax, scalar psiMin, const Controls& c,
                   const scalar* rDeltaTc = nullptr, const scalar* Sp = nullptr, const scalar* Su = nullptr,
                   const scalar* rho = nullptr, const scalar* rho0 = nullptr);

// OpenFOAM's MULES::limit(rDeltaT, rho = 1, psi, phi, phiPsi, Sp = 0,
// Su = 0, psiMax, psiMin, returnCorr = true) with psi.oldTime() = psi0:
// replaces the high-order flux phiPsi by its limited correction
// lambda (phiPsi - phiBD), phiBD the upwind flux of psi on internal faces
// and phiPsi itself on boundary faces (where the correction is zero).
// psiMaxCells: a per-cell maximum instead of psiMax (null: psiMax);
// rDeltaTc: a per-cell 1/deltaT (local time stepping; null: rDeltaT).
void limitCorr(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phi,
               surfaceScalarField& phiPsi, scalar psiMax, scalar psiMin, const Controls& c,
               const scalar* psiMaxCells = nullptr, const scalar* rDeltaTc = nullptr, const scalar* Sp = nullptr,
               const scalar* Su = nullptr);

// OpenFOAM 13 MULES::limit(rDeltaT, rho = 1, psi, phiBD, psiPhi, Sp, Su,
// psiMax, psiMin, returnCorr = true) with psi.oldTime() = psi0: phiBD given
// on every face (boundary faces included, so the boundary correction
// psiPhi - phiBD is limited too); psiPhi becomes lambda (psiPhi - phiBD).
void limitCorrBD(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phiBD,
                 surfaceScalarField& psiPhi, scalar psiMax, scalar psiMin, const Controls& c, const scalar* Sp,
                 const scalar* Su, const scalar* psiMaxCells = nullptr, const scalar* rDeltaTc = nullptr);

// OpenFOAM's MULES::limiter (rho = 1, Sp = Su = 0) with a given bounded
// flux phiBD (all faces, boundary ones included) and correction phiCorr,
// psi.oldTime() = psi0: returns the face limiter lambda (1 on boundary
// faces of non-coupled patches, 0 on wedges), as interMixingFoam uses it.
Array<scalar> explicitLimiter(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT,
                              const surfaceScalarField& phiBD, const surfaceScalarField& phiCorr, scalar psiMax,
                              scalar psiMin, const Controls& c);

// OpenFOAM's MULES::limitSum for N corrections: on each face, the
// corrections of the sign that dominates are scaled so that they sum to
// zero.
void limitSum(const std::vector<surfaceScalarField*>& phiCorrs);

// OpenFOAM's three-argument MULES::explicitSolve(rho = 1, psi, phiPsi),
// unlimited: psi = psi0 - dt div(phiPsi), then the boundary conditions.
// With Sp and Su (per cell; null is zero):
// psi = (psi0 rDeltaT + Su - div(phiPsi))/(rDeltaT - Sp).
void explicitUpdate(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phiPsi,
                    const scalar* Sp = nullptr, const scalar* Su = nullptr, const scalar* rDeltaTc = nullptr);

}  // namespace vela::fv::mules
