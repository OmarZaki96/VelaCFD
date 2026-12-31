// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/surface_film.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <regex>
#include <stdexcept>
#include <tuple>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/remote_cells.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/thermo/liquid_properties.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;        // OpenFOAM SMALL (float)
constexpr scalar kRootVSmall = 1e-18f;  // OpenFOAM ROOTVSMALL (float)
#else
constexpr scalar kSmall = 1e-15;        // OpenFOAM SMALL (double)
constexpr scalar kRootVSmall = 1e-150;  // OpenFOAM ROOTVSMALL (double)
#endif

// Marks every entry of a dictionary (and its sub-dictionaries) as read.
void markAllUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAllUsed(e->dict());
    }
}

// ---------------------------------------------------------------- kernels

// Boundary values of a patch from its face cells (zeroGradient evaluate).
template <class T>
void faceCellValuesKernel(const FvMeshView m, label start, label n, const T* in, T* bnd) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            bnd[f - m.nInternalFaces] = in[m.owner[f]];
        });
}

// mappedFixedInternalValue: the film cells take the primary cell values
// next to the wall, the patch faces the primary face values.
template <class T>
void mapPrimaryKernel(const FvMeshView m, label start, label n, const label* primFace, const label* primCell,
                      label primNInternal, const T* primIn, const T* primBnd, T* in, T* bnd) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            in[m.owner[f]] = primIn[primCell[k]];
            bnd[f - m.nInternalFaces] = primBnd[primFace[k] - primNInternal];
        });
}

// alpha == pos(delta - SMALL) on cells and faces.
void alphaKernel(label n, const scalar* delta, scalar* alpha) {
    parallel_for(n, VELA_LAMBDA(label i) { alpha[i] = delta[i] - kSmall >= 0 ? scalar(1) : scalar(0); });
}

// solve(fvm::ddt(deltaRho) + fvc::div(phi) == -rhoSp): the diagonal
// solver, deltaRho = source/diag.
void continuityKernel(const FvMeshView m, scalar rDt, const scalar* dR0, const scalar* divPhi, const scalar* rhoSp,
                      scalar* dR) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            scalar src = rDt * dR0[c] * V;
            src -= V * divPhi[c];
            src += V * (-rhoSp[c]);
            dR[c] = src / (rDt * V);
        });
}

// sn = gamma_f sn magSf (fvc::laplacian's face values).
void laplacianFluxKernel(label nFaces, const scalar* gf, const scalar* magSf, scalar* sn) {
    parallel_for(nFaces, VELA_LAMBDA(label f) { sn[f] = gf[f] * sn[f] * magSf[f]; });
}

// a = b*c (cells or faces).
// o = a u (a free function: CUDA allows no device lambda in a constructor).
void scaleVectorKernel(label n, const scalar* a, const Vec3* u, Vec3* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] * u[i]; });
}

void productKernel(label n, const scalar* b, const scalar* c, scalar* a) {
    parallel_for(n, VELA_LAMBDA(label i) { a[i] = b[i] * c[i]; });
}

// pp = -rho*min(g.nHat, 0) and rho*gTan with gTan = g - nHat (g.nHat), on
// cells (count nCells) or faces.
void gravityKernel(label n, Vec3 g, const scalar* rho, const Vec3* nHat, scalar* pp, Vec3* rhoGTan) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar gn = dot(g, nHat[i]);
            const scalar gnc = gn < 0 ? gn : scalar(0);
            pp[i] = -rho[i] * gnc;
            rhoGTan[i] = rho[i] * (g - nHat[i] * gn);
        });
}

// pu = pPrimary - pSp - laplacian(sigma, delta); the laplacian's boundary
// values are its face cells' (extrapolatedCalculated).
void puKernel(const FvMeshView m, label nBoundary, const scalar* pP, const scalar* pPB, const scalar* pSp,
              const scalar* pSpB, const scalar* lap, scalar* pu, scalar* puB) {
    parallel_for(m.nCells, VELA_LAMBDA(label c) { pu[c] = (pP[c] - pSp[c]) - lap[c]; });
    parallel_for(nBoundary, VELA_LAMBDA(label b) { puB[b] = (pPB[b] - pSpB[b]) - lap[m.owner[m.nInternalFaces + b]]; });
}

// mappedFixedPushedInternalValue: the coupled patch's faces and their cells
// take the per-face values; the other patches (zeroGradient) take their
// face cells' values as they are when evaluated (in patch order).
template <class T>
void pushKernel(const FvMeshView m, label start, label n, const T* vals, T* in, T* bnd) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            in[m.owner[f]] = vals[k];
            bnd[f - m.nInternalFaces] = vals[k];
        });
}

// The momentum equation's own terms on top of fvm::div(phi, U):
//   fvm::ddt(deltaRho, U) + div == forces + laminar shear
// with forces = alpha grad(sigma) + contact force and shear
// -Sp(Cs) + Cs Up - Sp(Cw) + Cw Uw, in OpenFOAM's order of operations.
struct MomentumTerms {
    scalar rDt, Cf;
    const scalar *dR, *dR0, *rhoP, *mu, *delta, *alpha, *rhoSp;
    const Vec3 *U, *U0, *Up, *Uw, *gradSigma, *contact, *USp;
};
void momentumKernel(const FvMeshView m, MomentumTerms t, scalar* diag, Vec3* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar ddtD = t.rDt * t.dR[c] * V;
            const Vec3 ddtS = (t.rDt * t.dR0[c]) * t.U0[c] * V;
            const scalar Cs = t.Cf * t.rhoP[c] * mag(t.Up[c] - t.U[c]);
            scalar Cw = t.mu[c] / ((scalar(1) / scalar(3)) * (t.delta[c] + kSmall));
            if (Cw > scalar(5000)) Cw = scalar(5000);
            // -USp - rhoSp U (explicit), then the forces.
            const Vec3 sp = (Vec3{} - V * ((Vec3{} - t.USp[c]) - t.rhoSp[c] * t.U[c]));
            const Vec3 forces = (sp + (Vec3{} - V * (t.alpha[c] * t.gradSigma[c]))) + (Vec3{} - V * t.contact[c]);
            const scalar suD = -(V * Cs) - V * Cw;
            const Vec3 suS = (Vec3{} - V * (Cs * t.Up[c])) - V * (Cw * t.Uw[c]);
            diag[c] = (ddtD + diag[c]) - suD;
            src[c] = (ddtS + src[c]) - (forces + suS);
        });
}

// fvm::ddt(rho, delta): rDt rho V on the diagonal, rDt rho0 delta0 V in
// the source.
void thicknessDdtKernel(const FvMeshView m, scalar rDt, const scalar* rho, const scalar* rho0, const scalar* d0,
                        scalar* diag, scalar* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            diag[c] = rDt * rho[c] * V + diag[c];
            src[c] = rDt * rho0[c] * d0[c] * V + src[c];
        });
}

// The thickness equation's `== -rhoSp`: V (-rhoSp) added to the source.
void massSourceKernel(const FvMeshView m, const scalar* rhoSp, scalar* src) {
    parallel_for(m.nCells, VELA_LAMBDA(label c) { src[c] += m.V[c] * (-rhoSp[c]); });
}

// v -= nHat (nHat & v) on cells.
void projectKernel(label n, const Vec3* nHat, Vec3* v) {
    parallel_for(n, VELA_LAMBDA(label c) { v[c] = v[c] - nHat[c] * dot(nHat[c], v[c]); });
}

// U = rUA*H with rUA = 1/A; the assignable boundary faces take the result
// of their face cells (rUA and H are extrapolated to the boundary).
void rUAHKernel(label n, const scalar* A, const Vec3* H, scalar* rUA, Vec3* U) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            const scalar r = scalar(1) / A[c];
            rUA[c] = r;
            U[c] = r * H[c];
        });
}

// Face-cell values over all boundary faces.
template <class T>
void allFaceCellsKernel(const FvMeshView m, label nBoundary, const T* in, T* out) {
    parallel_for(nBoundary, VELA_LAMBDA(label b) { out[b] = in[m.owner[m.nInternalFaces + b]]; });
}

// delta*rUA on cells and faces (boundary: delta_b * rUA of the face cell).
void deltaRUAKernel(const FvMeshView m, label nBoundary, const scalar* d, const scalar* dB, const scalar* rUA,
                    scalar* o, scalar* oB) {
    parallel_for(m.nCells, VELA_LAMBDA(label c) { o[c] = d[c] * rUA[c]; });
    parallel_for(nBoundary, VELA_LAMBDA(label b) { oB[b] = dB[b] * rUA[m.owner[m.nInternalFaces + b]]; });
}

// U*rho on cells (count n).
void uRhoKernel(label n, const Vec3* U, const scalar* rho, Vec3* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = U[i] * rho[i]; });
}

// phiAdd = magSf (snGrad(pu) + snGrad(pp) delta_f) - flux(rho gTan);
// rec = -delta_f (magSf (snGrad(pu) + snGrad(pp) delta_f + snGrad(delta)
// pp_f) - flux(rho gTan)) (the momentum predictor's face field).
void phiAddKernel(label nFaces, const scalar* magSf, const scalar* snPu, const scalar* snPp, const scalar* df,
                  const scalar* snD, const scalar* ppf, const scalar* fG, scalar* phiAdd, scalar* rec) {
    parallel_for(
        nFaces, VELA_LAMBDA(label f) {
            if (phiAdd) phiAdd[f] = magSf[f] * (snPu[f] + snPp[f] * df[f]) - fG[f];
            if (rec) rec[f] = -df[f] * (magSf[f] * (snPu[f] + snPp[f] * df[f] + snD[f] * ppf[f]) - fG[f]);
        });
}

// v[i] = x on [0, n).
template <class T>
void fillKernel(label n, T x, T* v) {
    parallel_for(n, VELA_LAMBDA(label i) { v[i] = x; });
}

// Zero on the faces [start, start + n).
void zeroFacesKernel(label start, label n, scalar* v) {
    parallel_for(n, VELA_LAMBDA(label k) { v[start + k] = scalar(0); });
}

// phid = flux(U rho) - deltarUAf phiAdd rhof; ddrhorUAppf = delta_f
// deltarUAf rhof pp_f.
void phidKernel(label nFaces, const scalar* fUR, const scalar* dRUAf, const scalar* phiAdd, const scalar* rhof,
                const scalar* df, const scalar* ppf, scalar* phid, scalar* ddr) {
    parallel_for(
        nFaces, VELA_LAMBDA(label f) {
            phid[f] = fUR[f] - dRUAf[f] * phiAdd[f] * rhof[f];
            ddr[f] = df[f] * dRUAf[f] * rhof[f] * ppf[f];
        });
}

// phiAdd += pp_f snGrad(delta) magSf.
void phiAddCorrectionKernel(label nFaces, const scalar* ppf, const scalar* snD, const scalar* magSf, scalar* phiAdd) {
    parallel_for(nFaces, VELA_LAMBDA(label f) { phiAdd[f] = phiAdd[f] + ppf[f] * snD[f] * magSf[f]; });
}

// delta.max(0) on cells and faces.
void clipKernel(label n, scalar* v) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (!(v[i] >= scalar(0))) v[i] = v[i] > scalar(0) ? v[i] : scalar(0);
        });
}

// U -= r on cells.
void subtractKernel(label n, const Vec3* r, Vec3* U) {
    parallel_for(n, VELA_LAMBDA(label c) { U[c] = U[c] - r[c]; });
}

// sumPhi/(delta magSf) of the film Courant number, per cell (0 outside
// the cells with delta > deltaCoLimit and alpha > 0.5).
void courantKernel(const FvMeshView m, scalar limit, const scalar* sumMagPhi, const scalar* dR, const scalar* delta,
                   const scalar* alpha, const scalar* magSf, scalar* out) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar sumPhi = sumMagPhi[c] / (dR[c] + kRootVSmall);
            out[c] = (delta[c] > limit && alpha[c] > scalar(0.5)) ? sumPhi / (delta[c] * magSf[c]) : scalar(0);
        });
}

// fvc::surfaceSum(mag(phi)) per cell (faces in the cell's face order).
void sumMagPhiKernel(const FvMeshView m, const scalar* phi, scalar* out) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label i = m.cellFaceOffsets[c]; i < m.cellFaceOffsets[c + 1]; ++i) {
                const scalar p = phi[m.cellFaces[i]];
                s += p < 0 ? -p : p;
            }
            out[c] = s;
        });
}

// surfaceFilmModel::Tref.
constexpr double kTref = 298.15;

// alpha == pos0(delta - deltaWet) (thermoSingleLayer, not hydrophilic).
void alphaWetKernel(label n, scalar deltaWet, const scalar* delta, scalar* alpha) {
    parallel_for(n, VELA_LAMBDA(label i) { alpha[i] = delta[i] - deltaWet >= 0 ? scalar(1) : scalar(0); });
}

// Hydrophilic wetting: dry cells wet above hydrophilicWet, wet cells dry
// below hydrophilicDry (cells only).
void alphaHydrophilicKernel(label n, scalar dry, scalar wet, const scalar* delta, scalar* alpha) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (alpha[i] < scalar(0.5) && delta[i] > wet)
                alpha[i] = scalar(1);
            else if (alpha[i] > scalar(0.5) && delta[i] < dry)
                alpha[i] = scalar(0);
        });
}

// liquidFilmThermo: rho, sigma, Cp and kappa per cell at the film
// temperature (or the reference temperature); the boundary faces take
// their face cells' values (extrapolatedCalculated).
void liquidPropsKernel(const FvMeshView m, label nBoundary, thermo::LiquidProperties liq, bool useRef, double TRef,
                       const scalar* T, scalar* rho, scalar* sigma, scalar* Cp, scalar* kappa, scalar* rhoB,
                       scalar* sigmaB, scalar* CpB, scalar* kappaB) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const double t = useRef ? TRef : static_cast<double>(T[c]);
            rho[c] = static_cast<scalar>(liq.rho(t));
            sigma[c] = static_cast<scalar>(liq.sigma(t));
            Cp[c] = static_cast<scalar>(liq.Cp(t));
            kappa[c] = static_cast<scalar>(liq.kappa(t));
        });
    parallel_for(
        nBoundary, VELA_LAMBDA(label b) {
            const label c = m.owner[m.nInternalFaces + b];
            rhoB[b] = rho[c];
            sigmaB[b] = sigma[c];
            CpB[b] = Cp[c];
            kappaB[b] = kappa[c];
        });
}

// liquidViscosity: mu per cell at the film temperature, boundary from the
// face cells.
void liquidMuKernel(const FvMeshView m, label nBoundary, thermo::LiquidProperties liq, bool useRef, double TRef,
                    const scalar* T, scalar* mu, scalar* muB) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const double t = useRef ? TRef : static_cast<double>(T[c]);
            mu[c] = static_cast<scalar>(liq.mu(t));
        });
    parallel_for(nBoundary, VELA_LAMBDA(label b) { muB[b] = mu[m.owner[m.nInternalFaces + b]]; });
}

// hs = Cp (T - Tref) (count n: cells or boundary faces).
void hsKernel(label n, const scalar* Cp, const scalar* T, scalar* hs) {
    parallel_for(n, VELA_LAMBDA(label i) { hs[i] = Cp[i] * (T[i] - static_cast<scalar>(kTref)); });
}

// T = hs/Cp + Tref, limited to [Tmin, Tmax] (count n).
void tFromHsKernel(label n, scalar Tmin, scalar Tmax, const scalar* hs, const scalar* Cp, scalar* T) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            scalar t = hs[i] / Cp[i] + static_cast<scalar>(kTref);
            t = t < Tmax ? t : Tmax;
            t = t > Tmin ? t : Tmin;
            T[i] = t;
        });
}

// The energy equation's own terms on top of fvm::div(phi, hs):
//   fvm::ddt(deltaRho, hs) + div == -hsSp + q(hs)
//   q = -Sp(hS/Cp) + hS (hs/Cp + alpha (TPrimary - T))
//       -Sp(hW/Cp) + hW (hs/Cp + alpha (Tw - T))
// with hs the value at the start of the step (also its old time).
struct EnergyTerms {
    scalar rDt, hW;
    const scalar *hS, *dR, *dR0, *hs, *Cp, *alpha, *TP, *T, *Tw, *hsSp;
};
void energyKernel(const FvMeshView m, EnergyTerms t, scalar* diag, scalar* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar ddtD = t.rDt * t.dR[c] * V;
            const scalar ddtS = t.rDt * t.dR0[c] * t.hs[c] * V;
            const scalar hsCp = t.hs[c] / t.Cp[c];
            const scalar qS = t.hS[c] * (hsCp + t.alpha[c] * (t.TP[c] - t.T[c]));
            const scalar qW = t.hW * (hsCp + t.alpha[c] * (t.Tw[c] - t.T[c]));
            const scalar qD = -(V * (t.hS[c] / t.Cp[c])) - V * (t.hW / t.Cp[c]);
            const scalar qSrc = (-(V * (-t.hsSp[c])) - V * qS) - V * qW;
            diag[c] = (ddtD + diag[c]) - qD;
            src[c] = (ddtS + src[c]) - qSrc;
        });
}

// standardPhaseChange::correctModel: the mass evaporated (or boiled) per
// cell this step, limited to the mass above a film of thickness deltaMin,
// added to dMass, and dm hs (dm unlimited) to dEnergy.
struct PhaseChangeTerms {
    double deltaMin, L, TbFactor, Wliq, Wvap, dt;
    thermo::LiquidProperties liq;
    const scalar *delta, *pP, *T, *hs, *rho, *rhoP, *muP, *magSf, *YInf;
    const Vec3 *Up, *U;
};
void phaseChangeKernel(label n, PhaseChangeTerms t, const scalar* avail, scalar* dMass, scalar* dEnergy) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            const double limMass =
                std::max(0.0, static_cast<double>(avail[c]) -
                                  t.deltaMin * static_cast<double>(t.rho[c]) * static_cast<double>(t.magSf[c]));
            if (static_cast<double>(t.delta[c]) > t.deltaMin) {
                double dm = 0;
                const double pc = t.pP[c];
                const double Tc = t.T[c];
                const double Tb = t.liq.pvInvert(pc);
                const double Tloc = std::min(t.TbFactor * Tb, std::max(200.0, Tc));
                const double pSat = t.liq.pv(Tloc);
                const double hVap = t.liq.hl(Tloc);
                if (pSat >= 0.95 * pc) {
                    // Boiling.
                    const double Cp = t.liq.Cp(Tloc);
                    const double Tcorr = std::max(0.0, Tc - Tb);
                    dm = limMass * Cp * Tcorr / hVap;
                } else {
                    const double rhoInf = t.rhoP[c];
                    const double muInf = t.muP[c];
                    // UPrimary - Us, Us = sqrt(2) U (laminar film).
                    const Vec3 us = static_cast<scalar>(1.4142135623730951) * t.U[c];
                    const double dU = static_cast<double>(mag(t.Up[c] - us));
                    const double Re = rhoInf * dU * t.L / muInf;
                    const double Ys = t.Wliq * pSat / (t.Wliq * pSat + t.Wvap * (pc - pSat));
                    const double Dab = t.liq.D(pc, Tloc);
                    const double Sc = muInf / (rhoInf * (Dab + static_cast<double>(kRootVSmall)));
                    const double Sh =
                        Re < 5.0e5 ? 0.664 * std::sqrt(Re) * std::cbrt(Sc) : 0.037 * std::pow(Re, 0.8) * std::cbrt(Sc);
                    const double hm = Sh * Dab / (t.L + static_cast<double>(kRootVSmall));
                    dm = t.dt * static_cast<double>(t.magSf[c]) * rhoInf * hm * (Ys - static_cast<double>(t.YInf[c])) /
                         (1.0 - Ys);
                }
                dMass[c] = static_cast<scalar>(static_cast<double>(dMass[c]) + std::min(limMass, std::max(dm, 0.0)));
                dEnergy[c] = static_cast<scalar>(static_cast<double>(dEnergy[c]) + dm * static_cast<double>(t.hs[c]));
            }
        });
}

// After the phase change (cells): availableMass -= dMass; the vapour
// recoil pressure pSp -= (rMagSfDt dMass)^2/(2 rhoPrimary), rMagSfDt =
// (1/dt)/magSf.
void phaseChangeRecoilKernel(label n, scalar rDt, const scalar* magSf, const scalar* rhoP, const scalar* dMass,
                             scalar* avail, scalar* pSp) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            avail[c] -= dMass[c];
            const scalar r = rDt / magSf[c];
            const scalar x = r * dMass[c];
            pSp[c] -= x * x / (scalar(2) * rhoP[c]);
        });
}

// The same on the boundary faces of pSp: dMass and magSf take their face
// cells' values (zeroGradient), rhoPrimary its boundary value.
void phaseChangeRecoilBoundaryKernel(const FvMeshView m, label nBoundary, scalar rDt, const scalar* magSf,
                                     const scalar* rhoPB, const scalar* dMass, scalar* pSpB) {
    parallel_for(
        nBoundary, VELA_LAMBDA(label b) {
            const label c = m.owner[m.nInternalFaces + b];
            const scalar r = rDt / magSf[c];
            const scalar x = r * dMass[c];
            pSpB[b] -= x * x / (scalar(2) * rhoPB[b]);
        });
}

// mappedConvectiveHeatTransfer: convectiveHeatTransfer's htc on every
// primary sample face j (in double, as the host form did).
void convectiveHtcKernel(label nJ, label nIn, const label* faceJ, const label* ownerJ, const double* LJ, const Vec3* Uc,
                         const Vec3* Ub, const scalar* rhoB, const scalar* muB, const scalar* CpB, const scalar* kB,
                         double* hJ) {
    parallel_for(
        nJ, VELA_LAMBDA(label j) {
            const label b = faceJ[j] - nIn;
            const Vec3 dU = Uc[ownerJ[j]] - Ub[b];
            const double magU = std::sqrt(static_cast<double>(dU.x) * dU.x + static_cast<double>(dU.y) * dU.y +
                                          static_cast<double>(dU.z) * dU.z);
            const double L = LJ[j];
            const double mu = muB[b], Cp = CpB[b], kappa = kB[b];
            const double Pr = mu * Cp / kappa;
            const double Re = static_cast<double>(rhoB[b]) * magU * L / mu;
            hJ[j] = Re < 5.0e5 ? 0.664 * std::sqrt(Re) * std::cbrt(Pr) * kappa / L
                               : 0.037 * std::pow(Re, 0.8) * std::cbrt(Pr) * kappa / L;
        });
}
// Serial film link: the film cell of each coupled face k takes its primary
// face's value.
void scatterFilmKernel(label nK, const label* cellOfK, const label* jOfK, const double* vJ, scalar* out) {
    parallel_for(nK, VELA_LAMBDA(label k) { out[cellOfK[k]] = static_cast<scalar>(vJ[jOfK[k]]); });
}

// Film sources in the primary cells next to the coupled patch: per such
// cell (pcCells), its primary faces j (in j order) add the film cell's mass
// and energy transfer over (V dt), summed in double from 0 as the host form.
void primaryCellSourcesKernel(label nU, const label* pcCells, const label* pcOff, const label* pcFilmCell,
                              const scalar* V, double deltaT, const scalar* m, const scalar* e, scalar* srho,
                              scalar* sh) {
    parallel_for(
        nU, VELA_LAMBDA(label u) {
            const label c = pcCells[u];
            double r = 0, h = 0;
            for (label i = pcOff[u]; i < pcOff[u + 1]; ++i) {
                const label fc = pcFilmCell[i];
                r += static_cast<double>(m[fc]) / (static_cast<double>(V[c]) * deltaT);
                h += static_cast<double>(e[fc]) / (static_cast<double>(V[c]) * deltaT);
            }
            srho[c] = static_cast<scalar>(r);
            sh[c] = static_cast<scalar>(h);
        });
}
// The primary patch faces' mass transfer (0 where a face has no film face).
void primaryWallMassKernel(label nJ, label nIn, const label* faceJ, const label* filmCellJ, const scalar* m,
                           scalar* wallMass) {
    parallel_for(
        nJ, VELA_LAMBDA(label j) {
            const label fc = filmCellJ[j];
            wallMass[faceJ[j] - nIn] = fc >= 0 ? m[fc] : scalar(0);
        });
}

// The laminar film surface velocity sqrt(2) U per primary sample face j
// (0 where a face has no film face), in double as the host form.
void filmSurfaceVelocityKernel(label nJ, const label* filmCellJ, const Vec3* U, Vec3* UsJ) {
    parallel_for(
        nJ, VELA_LAMBDA(label j) {
            const label fc = filmCellJ[j];
            if (fc < 0) {
                UsJ[j] = Vec3{};
                return;
            }
            const double r2 = std::sqrt(2.0);
            const Vec3& v = U[fc];
            UsJ[j] = Vec3{static_cast<scalar>(r2 * double(v.x)), static_cast<scalar>(r2 * double(v.y)),
                          static_cast<scalar>(r2 * double(v.z))};
        });
}

// After the transfer models: rhoSp += rMagSfDt (cloudMassTrans +
// primaryMassTrans), hsSp += rMagSfDt (cloudMassTrans hs +
// primaryEnergyTrans) (cells; rhoSp's boundary from the face cells).
void transferSourcesKernel(label n, scalar rDt, const scalar* magSf, const scalar* cmt, const scalar* hs,
                           const scalar* dMass, const scalar* dEnergy, scalar* rhoSp, scalar* hsSp) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            const scalar r = rDt / magSf[c];
            rhoSp[c] += r * (cmt[c] + dMass[c]);
            hsSp[c] += r * (cmt[c] * hs[c] + dEnergy[c]);
        });
}
void transferSourcesBoundaryKernel(const FvMeshView m, label nBoundary, scalar rDt, const scalar* magSf,
                                   const scalar* cmt, const scalar* dMass, scalar* rhoSpB) {
    parallel_for(
        nBoundary, VELA_LAMBDA(label b) {
            const label c = m.owner[m.nInternalFaces + b];
            rhoSpB[b] += rDt / magSf[c] * (cmt[c] + dMass[c]);
        });
}

// thermoSingleLayer::updateSubmodels without phase change: rhoSp +=
// rMagSfDt (cloudMassTrans + 0), hsSp += rMagSfDt (cloudMassTrans hs + 0)
// (cells; rhoSp's boundary faces from their face cells).
void cloudSourcesThermoKernel(const FvMeshView m, label nc, label nBoundary, scalar rDt, const scalar* magSf,
                              const scalar* cmt, const scalar* hs, scalar* rhoSp, scalar* hsSp, scalar* rhoSpB) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar r = rDt / magSf[c];
            rhoSp[c] += r * (cmt[c] + scalar(0));
            hsSp[c] += r * (cmt[c] * hs[c] + scalar(0));
        });
    parallel_for(
        nBoundary, VELA_LAMBDA(label b) {
            const label c = m.owner[m.nInternalFaces + b];
            rhoSpB[b] += rDt / magSf[c] * (cmt[c] + scalar(0));
        });
}

// kinematicSingleLayer::updateSubmodels: rhoSp += cloudMassTrans/magSf/dt.
void cloudSourcesKinematicKernel(const FvMeshView m, label nc, label nBoundary, scalar dt, const scalar* magSf,
                                 const scalar* cmt, scalar* rhoSp, scalar* rhoSpB) {
    parallel_for(nc, VELA_LAMBDA(label c) { rhoSp[c] += cmt[c] / magSf[c] / dt; });
    parallel_for(
        nBoundary, VELA_LAMBDA(label b) {
            const label c = m.owner[m.nInternalFaces + b];
            rhoSpB[b] += cmt[c] / magSf[c] / dt;
        });
}

// face::areaNormal (triangles from the vertex average) of a polyMesh face.
Vec3 areaNormal(const PolyMesh& m, label f) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    Vec3 c{};
    for (label i = 0; i < n; ++i) c = c + m.points[static_cast<std::size_t>(v[i])];
    c = c / static_cast<scalar>(n);
    Vec3 a{};
    for (label i = 0; i < n; ++i) {
        const Vec3& p0 = m.points[static_cast<std::size_t>(v[i])];
        const Vec3& p1 = m.points[static_cast<std::size_t>(v[(i + 1) % n])];
        a = a + scalar(0.5) * cross(p1 - p0, c - p0);
    }
    return a;
}

// distributionModels::normal::sample (v1912): a truncated normal through
// an approximate inverse error function (a = 0.147).
double sampleNormal(lagrangian::CloudRandom& rnd, double minValue, double maxValue, double expectation,
                    double variance) {
    const double a = std::erf((minValue - expectation) / variance);
    const double b = std::erf((maxValue - expectation) / variance);
    const double y = rnd.sample01() * (b - a) + a;
    constexpr double ka = 0.147;
    const double k = 2.0 / (3.14159265358979323846 * ka) + 0.5 * std::log(1.0 - y * y);
    const double h = std::log(1.0 - y * y) / ka;
    double x = std::sqrt(-k + std::sqrt(k * k - h));
    if (y < 0.0) x *= -1.0;
    x = x * variance + expectation;
    return std::min(std::max(x, minValue), maxValue);
}

// distributionModels::normal::sample (v2412): mu and sigma, truncated
// through the normal CDF, the same approximate inverse error function.
double sampleNormalV2412(lagrangian::CloudRandom& rnd, double minValue, double maxValue, double mu, double sigma) {
    const double aPhi = 0.5 * (1.0 + std::erf((minValue - mu) / sigma / std::sqrt(2.0)));
    const double bPhi = 0.5 * (1.0 + std::erf((maxValue - mu) / sigma / std::sqrt(2.0)));
    const double p = rnd.sample01() * (bPhi - aPhi) + aPhi;
    const double y = 2.0 * p - 1.0;
    constexpr double ka = 0.147;
    const double k = 2.0 / (3.14159265358979323846 * ka) + 0.5 * std::log(1.0 - y * y);
    const double h = std::log(1.0 - y * y) / ka;
    double x = std::sqrt(-k + std::sqrt(k * k - h));
    if (y < 0.0) x *= -1.0;
    x = mu + sigma * std::sqrt(2.0) * x;
    return std::min(std::max(x, minValue), maxValue);
}

// The film's coupled faces (k) and the primary sample patch faces (j):
// values of one side for the faces of the other. Serial runs index
// directly; in decomposed runs a face's partner may be on another
// processor, and the values travel with RemoteCells (collective).
struct FilmLink {
    bool par = false;
    label nK = 0, nJ = 0;
    std::vector<label> jOfK, kOfJ;                          // serial
    std::unique_ptr<parallel::RemoteCells> toFilm, toPrim;  // decomposed
    std::vector<label> slotOfK, slotOfJ;
    Array<label> slotOfKDev;

    // partnerRank/partnerJ: the primary face of each film face k; nPrim:
    // this processor's primary patch faces. Collective when decomposed.
    void build(const std::vector<int>& partnerRank, const std::vector<label>& partnerJ, label nPrim) {
        par = parallel::active();
        nK = static_cast<label>(partnerJ.size());
        nJ = nPrim;
        if (!par) {
            jOfK = partnerJ;
            kOfJ.assign(static_cast<std::size_t>(nJ), -1);
            for (label k = 0; k < nK; ++k) kOfJ[static_cast<std::size_t>(partnerJ[static_cast<std::size_t>(k)])] = k;
            return;
        }
        const int me = parallel::myRank();
        const auto nr = static_cast<std::size_t>(parallel::nRanks());
        // Every processor's (rank, j) list, in its k order.
        std::vector<label> mine(2 * static_cast<std::size_t>(nK));
        for (label k = 0; k < nK; ++k) {
            mine[2 * static_cast<std::size_t>(k)] = partnerRank[static_cast<std::size_t>(k)];
            mine[2 * static_cast<std::size_t>(k) + 1] = partnerJ[static_cast<std::size_t>(k)];
        }
        std::vector<int> counts;
        const std::vector<label> all = parallel::allGathervOf(mine, &counts);
        // Primary -> film: processor q asks this one for its faces j.
        std::vector<std::vector<label>> sendJ(nr), sendK(nr);
        std::vector<label> recvFilm(nr, 0), recvPrim(nr, 0);
        std::size_t off = 0;
        for (std::size_t q = 0; q < nr; ++q) {
            for (int i = 0; i < counts[q]; i += 2) {
                const label r = all[off + static_cast<std::size_t>(i)];
                const label j = all[off + static_cast<std::size_t>(i) + 1];
                if (r == me) {
                    sendJ[q].push_back(j);
                    ++recvPrim[q];
                }
            }
            off += static_cast<std::size_t>(counts[q]);
        }
        for (label k = 0; k < nK; ++k) {
            const auto r = static_cast<std::size_t>(partnerRank[static_cast<std::size_t>(k)]);
            ++recvFilm[r];
            sendK[r].push_back(k);
        }
        toFilm = std::make_unique<parallel::RemoteCells>(std::move(sendJ), recvFilm, nJ, 7531);
        toPrim = std::make_unique<parallel::RemoteCells>(std::move(sendK), recvPrim, nK, 7533);
        slotOfK.assign(static_cast<std::size_t>(nK), -1);
        {
            std::vector<label> next(nr, 0);
            for (label k = 0; k < nK; ++k) {
                const int r = partnerRank[static_cast<std::size_t>(k)];
                slotOfK[static_cast<std::size_t>(k)] = toFilm->slotStart(r) + next[static_cast<std::size_t>(r)]++;
            }
        }
        slotOfJ.assign(static_cast<std::size_t>(nJ), -1);
        off = 0;
        for (std::size_t q = 0; q < nr; ++q) {
            label n = 0;
            for (int i = 0; i < counts[q]; i += 2) {
                if (all[off + static_cast<std::size_t>(i)] != me) continue;
                const label j = all[off + static_cast<std::size_t>(i) + 1];
                slotOfJ[static_cast<std::size_t>(j)] = toPrim->slotStart(static_cast<int>(q)) + n++;
            }
            off += static_cast<std::size_t>(counts[q]);
        }
        for (label s : slotOfJ)
            if (s < 0) throw std::runtime_error("surface film: a primary patch face has no film face");
        slotOfKDev.assign(slotOfK);
    }

    // Per film face k, the values of its primary face (perJ: nJ values).
    template <class T>
    std::vector<T> filmFromPrim(const std::vector<T>& perJ) const {
        std::vector<T> out(static_cast<std::size_t>(nK));
        if (!par) {
            for (label k = 0; k < nK; ++k)
                out[static_cast<std::size_t>(k)] = perJ[static_cast<std::size_t>(jOfK[static_cast<std::size_t>(k)])];
            return out;
        }
        std::vector<T> slots(static_cast<std::size_t>(toFilm->nSlots()));
        toFilm->fetchHost(perJ.data(), slots.data());
        for (label k = 0; k < nK; ++k)
            out[static_cast<std::size_t>(k)] = slots[static_cast<std::size_t>(slotOfK[static_cast<std::size_t>(k)])];
        return out;
    }
    // Per primary face j, the values of its film face (perK: nK values);
    // `fill` where a face has none (serial).
    template <class T>
    std::vector<T> primFromFilm(const std::vector<T>& perK, T fill) const {
        std::vector<T> out(static_cast<std::size_t>(nJ), fill);
        if (!par) {
            for (label j = 0; j < nJ; ++j) {
                const label k = kOfJ[static_cast<std::size_t>(j)];
                if (k >= 0) out[static_cast<std::size_t>(j)] = perK[static_cast<std::size_t>(k)];
            }
            return out;
        }
        std::vector<T> slots(static_cast<std::size_t>(toPrim->nSlots()));
        toPrim->fetchHost(perK.data(), slots.data());
        for (label j = 0; j < nJ; ++j)
            out[static_cast<std::size_t>(j)] = slots[static_cast<std::size_t>(slotOfJ[static_cast<std::size_t>(j)])];
        return out;
    }
};

// Decomposed mappedFixedInternalValue: the primary values next to each
// sample patch face (cell, face), gathered for the film; faces lists the
// FvMesh faces (the sample faces of every coupled patch, j order).
template <class T>
void packPrimaryFacesKernel(const FvMeshView m, label n, const label* faces, const T* primIn, const T* primBnd,
                            T* cellJ, T* bndJ) {
    parallel_for(
        n, VELA_LAMBDA(label j) {
            const label f = faces[j];
            cellJ[j] = primIn[m.owner[f]];
            bndJ[j] = primBnd[f - m.nInternalFaces];
        });
}
template <class T>
void unpackPrimaryKernel(const FvMeshView m, label start, label n, const label* slotOfK, const T* cellS, const T* bndS,
                         T* in, T* bnd) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            in[m.owner[f]] = cellS[slotOfK[k]];
            bnd[f - m.nInternalFaces] = bndS[slotOfK[k]];
        });
}

// Sums, minima and maxima over the processors (rank order; the values
// themselves in serial runs).
double gSum(double v) {
    if (!parallel::active()) return v;
    double t = 0;
    for (double x : parallel::allGathervOf(std::vector<double>{v})) t += x;
    return t;
}
double gMin(double v) {
    if (!parallel::active()) return v;
    double t = v;
    for (double x : parallel::allGathervOf(std::vector<double>{v})) t = std::min(t, x);
    return t;
}
double gMax(double v) {
    if (!parallel::active()) return v;
    double t = v;
    for (double x : parallel::allGathervOf(std::vector<double>{v})) t = std::max(t, x);
    return t;
}

std::string fmt(double x, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, x);
    return buf;
}

// A list stored in the region's outputProperties dictionary (the
// injection and transfer lists' patch totals): v1912 puts it there through
// text at the stream precision (writePrecision), so those running totals
// restart from the rounded values after each write (scalars keep theirs).
double stored(double x, int precision) { return std::stod(fmt(x, precision)); }

}  // namespace

namespace {
// OpenFOAM's ROOTVSMALL of the build's precision.
const scalar rootVSmall = static_cast<scalar>(sizeof(scalar) == sizeof(double) ? 1e-150 : 1e-18);
}  // namespace

struct SurfaceFilm::Impl {
    const fv::FvContext& pctx;
    Primary prim;
    std::ostream& log;
    Vec3 g{};
    int precision = 6;
    std::string region;
    std::unique_ptr<io::Case> rc;
    std::unique_ptr<FvMesh> rmesh;
    const PolyMesh* rpoly = nullptr;  // the region's polyMesh (function objects)
    std::unique_ptr<fv::FvContext> ctx;
    std::unique_ptr<fv::FvSchemes> schemes;
    io::FieldData Udata, deltaData;
    // Film inlet conditions (v1912 filmHeightInletVelocity and the
    // inclinedFilmNusselt pair): fixed values recomputed where OpenFOAM's
    // updateCoeffs runs.
    struct InletBC {
        enum Kind { nusseltHeight, nusseltVelocity, heightVelocity } kind;
        label patch = -1;
        std::unique_ptr<fv::Function1<scalar>> GammaMean, a, omega;
        bool rhoFilm = false;      // filmHeightInletVelocity: rhof (true) or the primary rho mapped (false)
        std::vector<label> cells;  // face cells
        std::vector<Vec3> Sf, Cf;
        mutable bool warned = false;
    };
    std::vector<InletBC> inletBCs;
    bool inletUUpdated = false;
    std::unique_ptr<fv::volVectorField> U, Up, rhoGTan, URho, contactForce;
    std::unique_ptr<fv::volScalarField> delta, alpha, rho, mu, sigma, deltaRho, pP, rhoP, pp, pu, dRUA;
    // Decomposed: the processor patch values of pPrimary and pSp. Their
    // correctBoundaryConditions sends each processor's cell values before
    // the mapped patch pushes the new ones (initEvaluate comes first), so
    // a processor patch holds the values across from before this step's
    // push; pu = pPrimary - pSp - laplacian(sigma, delta) takes them.
    std::vector<scalar> pPStale, pSpStale;
    void captureStaleGhosts(const fv::volScalarField& f, std::vector<scalar>& out) const {
        const label npg = ctx->nProcessorGhosts();
        if (npg == 0) return;
        f.updateGhosts();
        const std::vector<scalar> v = f.internal().toHost();
        const auto b = static_cast<std::size_t>(ctx->nCells() + ctx->processorGhostOffset());
        out.assign(v.begin() + static_cast<std::ptrdiff_t>(b),
                   v.begin() + static_cast<std::ptrdiff_t>(b + static_cast<std::size_t>(npg)));
    }
    std::unique_ptr<fv::volScalarField> magSfField;  // magSf (film area per cell), for function objects
    std::unique_ptr<fv::surfaceScalarField> phi;
    std::unique_ptr<linalg::LinearSolver> USolver, deltaSolver;
    // Film properties (filmThermoModel constant).
    scalar rho0 = 0, mu0 = 0, sigma0 = 0;
    // Coupled (wall) patches in patch order and the passive (top) patch of
    // each. The coupled faces of all of them, concatenated in that order,
    // are numbered k (cFace: their film faces, kOff: each patch's first k).
    // coupled: the first coupled patch (features that take a single one).
    label coupled = -1;
    std::vector<label> coupledP, passiveP, kOff, cFace;
    Array<label> primFace, primCell;  // serial: per coupled face, primary FvMesh face and its cell
    FilmLink link;                    // coupled faces <-> primary patch faces
    bool isCoupled(label i) const { return std::find(coupledP.begin(), coupledP.end(), i) != coupledP.end(); }
    label nK() const { return static_cast<label>(cFace.size()); }
    // Calls f(patch, first k) for every coupled patch.
    template <class F>
    void forCoupled(F&& f) const {
        for (std::size_t s = 0; s < coupledP.size(); ++s) f(patch(coupledP[s]), kOff[s]);
    }
    Array<Vec3> nHat, nHatB;  // cells, boundary faces (zeroGradient)
    Array<scalar> magSfC;     // film area per cell
    Array<scalar> rhoB0;      // rho old time (cells)
    Array<Vec3> U0, Uw;
    Array<scalar> delta0, dR0;
    // PISO controls.
    bool momentumPredictor = true;
    label nOuterCorr = 1, nCorr = 1, nNonOrthCorr = 0;
    scalar deltaCoLimit = scalar(1e-4);
    // Laminar film turbulence.
    scalar Cf = 0;
    // Forces.
    bool thermocapillary = false, contactAngle = false, distribution = false;
    scalar Ccf = 0, theta0 = 0;
    double minV = 0, maxV = 0, expectation = 0, variance = 0;
    bool normalV2412 = false;  // v2412 normal: expectation/variance hold mu/sigma
    lagrangian::CloudRandom rnd{123456};
    std::vector<label> hOwner, hNeighbour;  // film mesh, host
    std::vector<scalar> hDeltaCoeffs, hMagSf;
    std::vector<Vec3> hSf;
    std::vector<Array<scalar>> zeros;
    // thermoSingleLayer.
    std::string model = "kinematicSingleLayer";
    bool thermo = false;
    thermo::LiquidProperties liq;
    bool useRef = false;
    double TRef = 0;
    scalar deltaWet = 0;
    bool hydrophilic = false;
    scalar hDry = 0, hWet = 0;
    scalar hS = 0, hW = 0;  // constant heat transfer coefficients (upper, lower surface)
    // The upper surface's coefficient per cell (constant: hS everywhere;
    // mappedConvectiveHeatTransfer: the primary htcConv on the coupled
    // faces, pushed into their cells), and for the mapped model the
    // primary htcConv field (read, recomputed on the coupled patches with
    // convectiveHeatTransfer each step, written with the primary fields)
    // and its length scale L per primary sample patch.
    Array<scalar> hSC;
    bool hSMapped = false;
    // Tsf and Usf on the primary sample patches (j order) for primary
    // `mapped` conditions sampling the film (FieldRegistry::
    // regionPatchValues): until the first step the coupled faces' Tf and Uf
    // values (Ts_ and Us_ are built from T_ and U_ with their boundary
    // values), then Ts (the cells' T at the last energy solve) and the
    // laminar Us = sqrt(2) U of the cells.
    bool evolved = false;
    std::vector<double> TsInitK;
    std::vector<Vec3> UsInitK;
    Array<scalar> TsJ;
    Array<Vec3> UsJ;
    const void* regionPatchValues(label patchi, const std::string& field) {
        std::size_t s = 0;
        while (s < primP.size() && primP[s] != patchi) ++s;
        if (s == primP.size()) return nullptr;
        if (link.par) {
            // Decomposed: the values refreshParPatchValues gathered at the
            // film's last step (collective there, not here).
            if (field == "Tsf" && thermo) return TsJ.data() + jOff[s];
            if (field == "Usf") return UsJ.data() + jOff[s];
            return nullptr;
        }
        const std::size_t nk = cFace.size();
        if (field == "Tsf" && thermo) {
            std::vector<double> k(nk);
            for (std::size_t i = 0; i < nk; ++i)
                k[i] = evolved && !Ts.empty() ? Ts[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(cFace[i])])]
                                              : TsInitK[i];
            const std::vector<double> j = link.primFromFilm(k, 0.0);
            TsJ.assign(std::vector<scalar>(j.begin(), j.end()));
            return TsJ.data() + jOff[s];
        }
        if (field == "Usf") {
            if (evolved) {
                // On the device: sqrt(2) U of each face's film cell.
                if (UsJ.size() != link.nJ) UsJ = Array<Vec3>(link.nJ);
                filmSurfaceVelocityKernel(link.nJ, filmCellOfJ(), U->internal().data(), UsJ.data());
                return UsJ.data() + jOff[s];
            }
            std::vector<Vec3> k(nk);
            if (evolved) {
                const std::vector<Vec3> u = U->internal().toHost();
                const double r2 = std::sqrt(2.0);
                for (std::size_t i = 0; i < nk; ++i) {
                    const Vec3& v = u[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(cFace[i])])];
                    k[i] = Vec3{static_cast<scalar>(r2 * double(v.x)), static_cast<scalar>(r2 * double(v.y)),
                                static_cast<scalar>(r2 * double(v.z))};
                }
            } else {
                k = UsInitK;
            }
            UsJ.assign(link.primFromFilm(k, Vec3{}));
            return UsJ.data() + jOff[s];
        }
        return nullptr;
    }
    // Decomposed runs: Tsf and Usf of every sample face j from the film
    // faces (on whichever processor), as regionPatchValues gives them in
    // serial. Collective: after the film is built and after each step.
    void refreshParPatchValues() {
        if (!link.par) return;
        const std::size_t nk = cFace.size();
        if (thermo) {
            std::vector<double> k(nk);
            for (std::size_t i = 0; i < nk; ++i)
                k[i] = evolved && !Ts.empty() ? Ts[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(cFace[i])])]
                                              : TsInitK[i];
            const std::vector<double> j = link.primFromFilm(k, 0.0);
            TsJ.assign(std::vector<scalar>(j.begin(), j.end()));
        }
        std::vector<Vec3> k(nk);
        if (evolved) {
            const std::vector<Vec3> u = U->internal().toHost();
            const double r2 = std::sqrt(2.0);
            for (std::size_t i = 0; i < nk; ++i) {
                const Vec3& v = u[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(cFace[i])])];
                k[i] = Vec3{static_cast<scalar>(r2 * double(v.x)), static_cast<scalar>(r2 * double(v.y)),
                            static_cast<scalar>(r2 * double(v.z))};
            }
        } else {
            k = UsInitK;
        }
        UsJ.assign(link.primFromFilm(k, Vec3{}));
    }
    const io::Case* pcase = nullptr;
    io::FieldData htcData;
    std::vector<double> htcL;
    scalar Tmin = std::numeric_limits<scalar>::lowest(), Tmax = std::numeric_limits<scalar>::max();
    io::FieldData Tdata;
    std::unique_ptr<fv::volScalarField> T, hs, Cp, kappa, TP;
    Array<scalar> Tw;
    std::vector<double> Ts;  // film T when the energy was last solved (cells, host)
    bool mappedT = false;    // Tf on the coupled patch is a mappedField (Primary::wallT)
    std::vector<std::size_t> mappedTPatches;  // its patches (written back as mappedField)
    std::unique_ptr<linalg::LinearSolver> hsSolver;
    // Sources from the cloud (addSources), per coupled face, accumulated on
    // the primary faces until the film's next step.
    // The primary sample patches (one per coupled patch, j numbered over
    // them in that order: jOff, primFaceJ the FvMesh face of each j).
    label primPatch = -1;
    std::vector<label> primP, jOff, primFaceJ;
    Array<label> primFaceJDev;                      // primFaceJ on the device (decomposed transfer)
    std::vector<label> primOwnerJ;                  // primary patch faces' cells
    std::vector<double> primMagSf;                  // primary patch faces' areas
    std::vector<double> rhoSpH, pSpH, hsSpH, USpH;  // per primary patch face; USpH: 3 per face
    Array<scalar> rhoSpK, pSpK, hsSpK;
    Array<Vec3> USpK;
    std::unique_ptr<fv::volScalarField> rhoSp, pSp, hsSpF;
    std::unique_ptr<fv::volVectorField> USp;
    double addedStored = 0, addedSince = 0;
    // standardPhaseChange (thermoSingleLayer): the mass leaving the film per
    // cell this step (primaryMassTrans) and its energy (primaryEnergyTrans),
    // the primary vapour mass fraction and viscosity next to the wall.
    bool phaseChange = false;
    double pcDeltaMin = 0, pcL = 0, pcTbFactor = 1.1, Wvap = 0;
    bool YInfZero = false;
    label vapId = -1;
    std::unique_ptr<fv::volScalarField> muP, YvP;
    Array<scalar> availMass, pmt, pet, zeroC;
    double pcLatest = 0, pcSince = 0, pcStored = 0;           // phase change mass
    std::vector<double> transferredSince, transferredStored;  // transferModelList massTransferred, per coupled patch
    // VoFPatchTransfer (compressibleInterFilmFoam): film <-> VOF liquid on
    // the coupled patch.
    bool vof = false;
    double vofDeltaToVoF = 1, vofDeltaToFilm = 0.5, vofAlphaToVoF = 0.5, vofAlphaToFilm = 0.1, vofRate = 0.1;
    double vofSince = 0, vofStored = 0;                 // transferredMass (net, the last dMass of each cell)
    std::vector<double> vofPatchSince, vofPatchStored;  // patchTransferredMasses, per film patch
    bool transfers() const { return phaseChange || vof; }
    // injectionModels (curvatureSeparation, drippingInjection), in list
    // order: the mass and parcel diameter each cell ejects into the cloud
    // this step (cloudMassTrans, cloudDiameterTrans: -1 until the first
    // step), the surface velocity sqrt(2) U of the step's start per coupled
    // face (Us, read by the cloud), the injectionModelList's patch total.
    struct InjModel {
        bool dripping = false;
        std::string name;
        double deltaByR1Min = 0;
        std::vector<std::pair<label, double>> radii;  // definedPatchRadii: patch, radius
        double deltaStable = 0, ppp = 0;
        int dist = 0;  // parcelDistribution: 0 RosinRammler, 1 uniform, 2 fixedValue
        double dMin = 0, dMax = 0, rrD = 0, rrN = 0, value = 0;
        bool rrV2412 = false;  // RosinRammler: v2412's lambda form
        lagrangian::CloudRandom rnd{123456};
        std::vector<double> diam;      // per cell, -1: not drawn yet
        double since = 0, stored = 0;  // injectedMass
        double sample() {
            if (dist == 0 && rrV2412) {
                // v2412: lambda, truncated by the cumulative distribution.
                const double u = rnd.sample01();
                const double qMin = std::pow(dMin / rrD, rrN);
                const double qMax = std::pow(dMax / rrD, rrN);
                const double r = 1.0 - std::exp(-qMax + qMin);
                return rrD * std::pow(qMin - std::log(1.0 - u * r), 1.0 / rrN);
            }
            if (dist == 0) {
                const double K = 1.0 - std::exp(-std::pow((dMax - dMin) / rrD, rrN));
                const double y = rnd.sample01();
                return dMin + rrD * std::pow(-std::log(1.0 - y * K), 1.0 / rrN);
            }
            if (dist == 1) return dMin + rnd.sample01() * (dMax - dMin);
            return value;
        }
    };
    std::vector<InjModel> injModels;
    std::vector<Tensor> gradNHat;  // curvatureSeparation: fvc::grad(nHat) at construction
    Array<scalar> cmt, cdt;
    std::vector<Vec3> UsK;
    std::vector<double> injSince, injStored;  // injectionModelList massInjected, per coupled patch
    // The cell values summed over each coupled patch's faces (face cells).
    template <class V>
    void addPerCoupled(const std::vector<V>& v, std::vector<double>& to) const {
        for (std::size_t s = 0; s < coupledP.size(); ++s) {
            const Patch& p = patch(coupledP[s]);
            double sum = 0;
            for (label k = 0; k < p.size; ++k)
                sum += static_cast<double>(v[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(p.start + k)])]);
            to[s] = to[s] + sum;
        }
    }
    // addPerCoupled of a device cell array: only the coupled patches'
    // owner cells are gathered (same sums, same order).
    Array<label> coupledOwnersD;
    void addPerCoupledCells(const Array<scalar>& v, std::vector<double>& to) {
        std::size_t n = 0;
        for (const label pi : coupledP) n += static_cast<std::size_t>(patch(pi).size);
        if (n == 0) {
            addPerCoupled(std::vector<scalar>{}, to);
            return;
        }
        if (coupledOwnersD.size() != static_cast<label>(n)) {
            std::vector<label> o;
            o.reserve(n);
            for (const label pi : coupledP) {
                const Patch& p = patch(pi);
                for (label k = 0; k < p.size; ++k) o.push_back(hOwner[static_cast<std::size_t>(p.start + k)]);
            }
            coupledOwnersD.assign(o);
        }
        Array<scalar> g(static_cast<label>(n));
        const label* oi = coupledOwnersD.data();
        const scalar* vp = v.data();
        scalar* gp = g.data();
        parallel_for(static_cast<label>(n), VELA_LAMBDA(label i) { gp[i] = vp[oi[i]]; });
        const std::vector<scalar> gh = g.toHost();
        std::size_t at = 0;
        for (std::size_t s = 0; s < coupledP.size(); ++s) {
            const Patch& p = patch(coupledP[s]);
            double sum = 0;
            for (label k = 0; k < p.size; ++k) sum += static_cast<double>(gh[at++]);
            to[s] = to[s] + sum;
        }
    }
    bool injecting() const { return !injModels.empty(); }

    Impl(const fv::FvContext& c, const Primary& p, std::ostream& l) : pctx(c), prim(p), log(l) {}

    label nb() const { return ctx->nBoundaryFaces(); }
    FvMeshView view() const { return rmesh->view(); }
    const Patch& patch(label i) const { return ctx->patches()[static_cast<std::size_t>(i)]; }

    // UPrimary/pPrimary/rhoPrimary.correctBoundaryConditions(): the patches
    // evaluated in order, the zeroGradient ones from the cells as they are
    // at that moment, the coupled one mapping the primary values.
    template <class T>
    void transfer(const fv::VolField<T>& src, fv::VolField<T>& dst) {
        const FvMeshView m = view();
        // Decomposed runs: the primary values of every sample patch face
        // (j over all of them), fetched once for all coupled patches
        // (collective, also on a processor without coupled faces).
        Array<T> cellS, bndS;
        if (link.par) {
            const label nJ = link.nJ;
            if (primFaceJDev.size() != nJ) primFaceJDev.assign(primFaceJ);
            Array<T> cellJ(std::max<label>(nJ, 1)), bndJ(std::max<label>(nJ, 1));
            packPrimaryFacesKernel(pctx.mesh().view(), nJ, primFaceJDev.data(), src.internal().data(),
                                   src.boundary().data(), cellJ.data(), bndJ.data());
            const label ns = link.toFilm->nSlots();
            cellS = Array<T>(std::max<label>(ns, 1));
            bndS = Array<T>(std::max<label>(ns, 1));
            link.toFilm->fetch(cellJ.data(), cellS.data());
            link.toFilm->fetch(bndJ.data(), bndS.data());
        }
        for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
            const Patch& p = patch(i);
            if (p.size == 0) continue;
            if (link.par && isCoupled(i)) {
                const label o =
                    kOff[static_cast<std::size_t>(std::find(coupledP.begin(), coupledP.end(), i) - coupledP.begin())];
                unpackPrimaryKernel(m, p.start, p.size, link.slotOfKDev.data() + o, cellS.data(), bndS.data(),
                                    dst.internal().data(), dst.boundary().data());
            } else if (isCoupled(i)) {
                const label o =
                    kOff[static_cast<std::size_t>(std::find(coupledP.begin(), coupledP.end(), i) - coupledP.begin())];
                mapPrimaryKernel(m, p.start, p.size, primFace.data() + o, primCell.data() + o, pctx.nInternalFaces(),
                                 src.internal().data(), src.boundary().data(), dst.internal().data(),
                                 dst.boundary().data());
            } else {
                faceCellValuesKernel(m, p.start, p.size, dst.internal().data(), dst.boundary().data());
            }
        }
    }

    // mappedFixedPushedInternalValue fields from per coupled face values.
    template <class T>
    void push(const Array<T>& vals, fv::VolField<T>& dst) {
        const FvMeshView m = view();
        for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
            const Patch& p = patch(i);
            if (p.size == 0) continue;
            if (isCoupled(i))
                pushKernel(m, p.start, p.size,
                           vals.data() + kOff[static_cast<std::size_t>(std::find(coupledP.begin(), coupledP.end(), i) -
                                                                       coupledP.begin())],
                           dst.internal().data(), dst.boundary().data());
            else
                faceCellValuesKernel(m, p.start, p.size, dst.internal().data(), dst.boundary().data());
        }
    }

    // transferPrimaryRegionSourceFields: the accumulated sources per unit
    // area and time, pushed into the film.
    void transferSources(double deltaT) {
        const std::size_t n = primMagSf.size();
        std::vector<scalar> r(n), pp(n), h(n);
        std::vector<Vec3> u(n);
        for (std::size_t j = 0; j < n; ++j) {
            const double f = (1.0 / deltaT) / primMagSf[j];
            r[j] = static_cast<scalar>(rhoSpH[j] * f);
            pp[j] = static_cast<scalar>(pSpH[j] * f);
            h[j] = static_cast<scalar>(hsSpH[j] * f);
            u[j] = Vec3{static_cast<scalar>(USpH[3 * j] * f), static_cast<scalar>(USpH[3 * j + 1] * f),
                        static_cast<scalar>(USpH[3 * j + 2] * f)};
        }
        rhoSpK.assign(link.filmFromPrim(r));
        pSpK.assign(link.filmFromPrim(pp));
        hsSpK.assign(link.filmFromPrim(h));
        USpK.assign(link.filmFromPrim(u));
        push(rhoSpK, *rhoSp);
        push(USpK, *USp);
        captureStaleGhosts(*pSp, pSpStale);
        push(pSpK, *pSp);
        if (thermo) push(hsSpK, *hsSpF);
    }
    // transferPrimaryRegionThermoFields of the phase change: thermo:mu and
    // the vapour mass fraction next to the wall.
    void transferPhaseChangeFields() {
        transfer(prim.thermo->mu(), *muP);
        transfer(prim.thermo->Y(vapId), *YvP);
    }
    void resetSources() {
        std::fill(rhoSpH.begin(), rhoSpH.end(), 0.0);
        std::fill(pSpH.begin(), pSpH.end(), 0.0);
        std::fill(hsSpH.begin(), hsSpH.end(), 0.0);
        std::fill(USpH.begin(), USpH.end(), 0.0);
    }

    // Writes host values into the boundary values of patch `pi` of `f`.
    template <class T>
    void setPatchValues(fv::VolField<T>& f, label pi, const std::vector<T>& v) {
        const Patch& p = patch(pi);
        if (p.size == 0) return;
        mem::copyHostToBackend(f.boundary().data() + (p.start - ctx->nInternalFaces()), v.data(), v.size() * sizeof(T));
        // A fixedValue patch evaluates to its reference value.
        if (auto* mp = dynamic_cast<fv::MixedPatchField<T>*>(&f.patchField(pi)))
            mem::copyHostToBackend(mp->refValue().data(), v.data(), v.size() * sizeof(T));
    }
    // The inclinedFilmNusselt height (scalar) or velocity of an inlet at time t:
    // G = GammaMean + a sin(omega 2 pi d), d the face centre along the inlet
    // (nHat x n), Re = max(G, 0)/mu, gTan & n with n into the film.
    void nusselt(const InletBC& b, double t, std::vector<scalar>* h, std::vector<Vec3>* u) const {
        const std::vector<Vec3> nh = nHat.toHost();
        const std::vector<scalar> muH = mu->internal().toHost();
        const std::vector<scalar> rhoH = rho->internal().toHost();
        const scalar GM = b.GammaMean->value(t), A = b.a->value(t), om = b.omega->value(t);
        const double twoPi = 2.0 * 3.14159265358979323846;
        const std::size_t n = b.cells.size();
        if (h) h->resize(n);
        if (u) u->resize(n);
        bool inclined = false;
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3 nf = -(b.Sf[k] / mag(b.Sf[k]));
            const Vec3 nHp = nh[static_cast<std::size_t>(b.cells[k])];
            const Vec3 gT = g - nHp * dot(g, nHp);
            const scalar gTan = dot(gT, nf);
            if (std::abs(gTan) >= scalar(1e-15)) inclined = true;
            Vec3 nTan = cross(nHp, nf);
            nTan = nTan / (mag(nTan) + rootVSmall);
            const scalar d = dot(nTan, b.Cf[k]);
            const scalar G = GM + A * std::sin(om * static_cast<scalar>(twoPi) * d);
            const scalar mup = muH[static_cast<std::size_t>(b.cells[k])];
            const scalar rhop = rhoH[static_cast<std::size_t>(b.cells[k])];
            const scalar Re = std::max(G, scalar(0)) / mup;
            if (h) {
                const scalar r = mup / rhop;
                (*h)[k] = std::cbrt(3 * (r * r) / (gTan + rootVSmall)) * std::cbrt(Re);
            }
            if (u) (*u)[k] = nf * (std::cbrt(gTan * mup / (3 * rhop)) * std::pow(Re, scalar(2.0 / 3.0)));
        }
        if (n > 0 && !inclined && !b.warned) {
            b.warned = true;
            log << "Warning: region " << region << ": patch " << patch(b.patch).name
                << ": inclinedFilmNusselt conditions are designed for patches inclined with respect to gravity\n";
        }
    }
    // updateCoeffs of the inclinedFilmNusseltHeight patches of deltaf.
    void updateInletDelta(double t) {
        for (const InletBC& b : inletBCs) {
            if (b.kind != InletBC::nusseltHeight) continue;
            std::vector<scalar> h;
            nusselt(b, t, &h, nullptr);
            setPatchValues(*delta, b.patch, h);
        }
    }
    // updateCoeffs of the inlet velocity patches of Uf.
    void updateInletU(double t) {
        std::vector<scalar> phiB, rhoB, dB;
        for (const InletBC& b : inletBCs) {
            if (b.kind == InletBC::nusseltHeight) continue;
            std::vector<Vec3> u;
            if (b.kind == InletBC::nusseltVelocity) {
                nusselt(b, t, nullptr, &u);
            } else {
                // n phi/(rho magSf deltaf + ROOTVSMALL), boundary values.
                if (phiB.empty()) {
                    phiB = phi->values().toHost();
                    dB = delta->boundary().toHost();
                }
                rhoB = (b.rhoFilm ? rho : rhoP)->boundary().toHost();
                const Patch& p = patch(b.patch);
                const label nInt = ctx->nInternalFaces();
                u.resize(b.cells.size());
                for (std::size_t k = 0; k < u.size(); ++k) {
                    const std::size_t bf = static_cast<std::size_t>(p.start - nInt) + k;
                    const scalar magSf = mag(b.Sf[k]);
                    const Vec3 nf = b.Sf[k] / magSf;
                    u[k] =
                        nf * (phiB[static_cast<std::size_t>(p.start) + k] / (rhoB[bf] * magSf * dB[bf] + rootVSmall));
                }
            }
            setPatchValues(*U, b.patch, u);
        }
    }
    // U.correctBoundaryConditions(): the inlet patches recompute unless the
    // momentum matrix already did since the last evaluation.
    void correctInletU(double t) {
        if (!inletUUpdated) updateInletU(t);
        inletUUpdated = false;
    }
    // U = rUA*H: fixedValue ignores the assignment, but
    // filmHeightInletVelocity::operator= takes the normal part of the
    // assigned (face cell) values.
    void assignInletU() {
        std::vector<Vec3> uc;
        for (const InletBC& b : inletBCs) {
            if (b.kind != InletBC::heightVelocity || b.cells.empty()) continue;
            if (uc.empty()) uc = U->internal().toHost();
            std::vector<Vec3> u(b.cells.size());
            for (std::size_t k = 0; k < u.size(); ++k) {
                const Vec3 nf = b.Sf[k] / mag(b.Sf[k]);
                u[k] = nf * dot(nf, uc[static_cast<std::size_t>(b.cells[k])]);
            }
            setPatchValues(*U, b.patch, u);
        }
    }

    void setUniform(fv::volScalarField& f, scalar v) {
        fillKernel(ctx->nCells(), v, f.internal().data());
        fillKernel(nb(), v, f.boundary().data());
    }

    void updateAlpha() {
        if (!thermo) {
            alphaKernel(ctx->nCells(), delta->internal().data(), alpha->internal().data());
            alphaKernel(nb(), delta->boundary().data(), alpha->boundary().data());
        } else if (hydrophilic) {
            alphaHydrophilicKernel(ctx->nCells(), hDry, hWet, delta->internal().data(), alpha->internal().data());
            allFaceCellsKernel(view(), nb(), alpha->internal().data(), alpha->boundary().data());
        } else {
            alphaWetKernel(ctx->nCells(), deltaWet, delta->internal().data(), alpha->internal().data());
            alphaWetKernel(nb(), deltaWet, delta->boundary().data(), alpha->boundary().data());
        }
    }

    // The fixed values of a field's fixedValue patches from its boundary
    // values (a forced assignment, OpenFOAM's ==).
    void setFixedValues(fv::volScalarField& f) {
        for (label i = 0; i < f.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&f.patchField(i));
            if (!mp || mp->kind() != fv::MixedPatchField<scalar>::Kind::fixedValue) continue;
            const Patch& p = patch(i);
            if (p.size == 0) continue;
            mem::copyBackendToBackend(mp->refValue().data(), f.boundary().data() + (p.start - ctx->nInternalFaces()),
                                      static_cast<std::size_t>(p.size) * sizeof(scalar));
        }
    }

    // correctThermoFields (thermoSingleLayer): rho, sigma, Cp, kappa at the
    // film temperature.
    void thermoProps() {
        liquidPropsKernel(view(), nb(), liq, useRef, TRef, T->internal().data(), rho->internal().data(),
                          sigma->internal().data(), Cp->internal().data(), kappa->internal().data(),
                          rho->boundary().data(), sigma->boundary().data(), Cp->boundary().data(),
                          kappa->boundary().data());
    }
    // filmViscosityModel liquid.
    void updateMu() {
        liquidMuKernel(view(), nb(), liq, useRef, TRef, T->internal().data(), mu->internal().data(),
                       mu->boundary().data());
    }
    // updateSurfaceTemperatures: T's boundary evaluated, Tw = T on the
    // coupled patch.
    void updateSurfaceTemperatures() {
        // correctHsForMappedT: the mapped T sampled now, and hs on that
        // patch fixed to hs(T) of its boundary.
        if (mappedT) {
            const Patch& cp = patch(coupled);
            const std::vector<double> w = link.filmFromPrim(prim.wallT());
            std::vector<scalar> tb = T->boundary().toHost();
            const std::vector<scalar> cpB = Cp->boundary().toHost();
            std::vector<scalar> hb = hs->boundary().toHost();
            for (label k = 0; k < cp.size; ++k) {
                const std::size_t b = static_cast<std::size_t>(cp.start + k - ctx->nInternalFaces());
                tb[b] = static_cast<scalar>(w[static_cast<std::size_t>(k)]);
                hb[b] = cpB[b] * (tb[b] - static_cast<scalar>(kTref));
            }
            T->boundary().assign(tb);
            setFixedValues(*T);
            hs->boundary().assign(hb);
            setFixedValues(*hs);
        }
        T->correctBoundaryConditions();
        // Ts = T (zeroGradient on every patch).
        const auto th = T->internal().toHost();
        Ts.assign(th.begin(), th.end());
        const FvMeshView m = view();
        scalar* tw = Tw.data();
        const scalar* tb = T->boundary().data();
        for (const label ci : coupledP) {
            const label start = patch(ci).start;
            parallel_for(
                patch(ci).size, VELA_LAMBDA(label k) {
                    const label f = start + k;
                    tw[m.owner[f]] = tb[f - m.nInternalFaces];
                });
        }
    }
    // mappedConvectiveHeatTransfer::correct: htcConvPrimary's
    // convectiveHeatTransfer faces from the primary state (Re = rho |Uc -
    // Uw| L/mu, Pr = mu Cp/kappaEff; 0.664 Re^1/2 Pr^1/3 kappaEff/L below
    // Re 5e5, 0.037 Re^0.8 Pr^1/3 kappaEff/L above), then htcConvFilm
    // (mappedFixedPushedInternalValue) takes them on the coupled faces and
    // their cells.
    // The htc per primary sample face on the device (htcJ), pushed into the
    // film cells; htcData's patch values (written with the primary fields)
    // are filled from htcJ when they are written.
    Array<label> primFaceJD, primOwnerJD, jOfKD, cellOfKD;
    Array<double> htcLJ, htcJ;
    bool htcComputed = false;
    // primarySourcesDevice: the primary cells next to the coupled patch
    // (CSR over their faces j, giving the film cell of each), and the film
    // cell of each j (-1: none).
    Array<label> pcCellsD, pcOffD, pcFilmCellD, filmCellJD;
    label nPc = -1;
    // Serial: the film cell of each primary sample face j (-1: none).
    const label* filmCellOfJ() {
        if (filmCellJD.size() != link.nJ) {
            std::vector<label> fcJ(static_cast<std::size_t>(link.nJ), -1);
            for (label j = 0; j < link.nJ; ++j) {
                const label k = link.kOfJ[static_cast<std::size_t>(j)];
                if (k >= 0)
                    fcJ[static_cast<std::size_t>(j)] =
                        hOwner[static_cast<std::size_t>(cFace[static_cast<std::size_t>(k)])];
            }
            filmCellJD.assign(fcJ);
        }
        return filmCellJD.data();
    }
    void correctHtc() {
        if (!hSMapped) return;
        const label nJ = static_cast<label>(primFaceJ.size());
        if (primFaceJD.size() != nJ) {
            primFaceJD.assign(primFaceJ);
            primOwnerJD.assign(primOwnerJ);
            std::vector<double> L(primFaceJ.size());
            for (std::size_t s = 0; s < primP.size(); ++s) {
                const Patch& pp = pctx.patches()[static_cast<std::size_t>(primP[s])];
                for (label i = 0; i < pp.size; ++i) L[static_cast<std::size_t>(jOff[s] + i)] = htcL[s];
            }
            htcLJ.assign(L);
            htcJ = Array<double>(nJ);
            if (!link.par) {
                std::vector<label> ck(cFace.size());
                for (std::size_t k = 0; k < cFace.size(); ++k) ck[k] = hOwner[static_cast<std::size_t>(cFace[k])];
                cellOfKD.assign(ck);
                jOfKD.assign(link.jOfK);
            }
        }
        const Array<scalar> CpB = prim.thermo->CpBoundary();
        const Array<scalar> kB = prim.thermo->kappaEffBoundary(prim.alphat());
        convectiveHtcKernel(nJ, pctx.nInternalFaces(), primFaceJD.data(), primOwnerJD.data(), htcLJ.data(),
                            prim.U->internal().data(), prim.U->boundary().data(), prim.rho->boundary().data(),
                            prim.thermo->mu().boundary().data(), CpB.data(), kB.data(), htcJ.data());
        htcComputed = true;
        if (!link.par) {
            scatterFilmKernel(nK(), cellOfKD.data(), jOfKD.data(), htcJ.data(), hSC.data());
            return;
        }
        const std::vector<double> hK = link.filmFromPrim(htcJ.toHost());
        std::vector<scalar> hc = hSC.toHost();
        for (std::size_t k = 0; k < cFace.size(); ++k)
            hc[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(cFace[k])])] = static_cast<scalar>(hK[k]);
        hSC.assign(hc);
    }
    // htcData's coupled patch values from the last correctHtc.
    void fillHtcData() {
        if (!htcComputed) return;
        const std::vector<double> hJ = htcJ.toHost();
        for (std::size_t s = 0; s < primP.size(); ++s) {
            const Patch& pp = pctx.patches()[static_cast<std::size_t>(primP[s])];
            io::PatchFieldData& pd = *const_cast<io::PatchFieldData*>(htcData.findPatch(pp.name));
            pd.value.assign(hJ.begin() + jOff[s], hJ.begin() + jOff[s] + pp.size);
            pd.valueUniform = false;
            pd.hasValue = true;
        }
    }
    // solveEnergy.
    void solveEnergy(scalar rDt) {
        fv::fvScalarMatrix hEqn = fv::fvm::div(*phi, *hs, schemes->div("div(phi,hf)"));
        EnergyTerms t;
        t.rDt = rDt;
        t.hS = hSC.data();
        t.hW = hW;
        t.dR = deltaRho->internal().data();
        t.dR0 = dR0.data();
        t.hs = hs->internal().data();
        t.Cp = Cp->internal().data();
        t.alpha = alpha->internal().data();
        t.TP = TP->internal().data();
        t.T = T->internal().data();
        t.Tw = Tw.data();
        t.hsSp = hsSpF->internal().data();
        energyKernel(view(), t, hEqn.ldu().diag().data(), hEqn.source().data());
        for (const auto& perf : hEqn.solve(*hsSolver)) log << perf.str(precision) << "\n";
        hs->correctBoundaryConditions();
        // correctThermoFields: T has not changed, nor have the properties.
        updateMu();
        updateSurfaceTemperatures();
    }

    // updateSubmodels of thermoSingleLayer with standardPhaseChange:
    // phaseChange.correct, the vapour recoil pressure, transfer.correct
    // (no transfer models: the mass transferred to the primary region is
    // accumulated) and the film sources.
    // injectionModelList::correct (on the host: the models run cell by cell
    // in OpenFOAM's order, the dripping model drawing its diameters).
    void correctInjection(bool writeTime) {
        const label nc = ctx->nCells();
        const std::size_t n = static_cast<std::size_t>(nc);
        std::vector<scalar> av = availMass.toHost();
        const std::vector<scalar> dl = delta->internal().toHost();
        const std::vector<scalar> rh = rho->internal().toHost();
        const std::vector<scalar> sg = sigma->internal().toHost();
        const std::vector<Vec3> u = U->internal().toHost();
        const std::vector<Vec3> nh = nHat.toHost();
        const std::vector<scalar> ms = magSfC.toHost();
        std::vector<double> mi(n, 0.0), di(n, 0.0);  // cloudMassTrans, cloudDiameterTrans (reset to 0)
        std::vector<double> a(n);
        for (std::size_t c = 0; c < n; ++c) a[c] = double(av[c]);
        const double pi = 3.14159265358979323846;
        for (InjModel& md : injModels) {
            if (!md.dripping) {
                // curvatureSeparation: invR1 = UHat & (UHat & grad(nHat)),
                // the defined patch radii on their face cells, |invR1| <
                // 1e-6 -> -1; cosAngle of the face with the largest outflow.
                std::vector<double> invR1(n), cosA(n, 0.0), phiMax(n, -1e300);
                for (std::size_t c = 0; c < n; ++c) {
                    const double ux = u[c].x, uy = u[c].y, uz = u[c].z;
                    const double mu = std::sqrt(ux * ux + uy * uy + uz * uz) + 1e-150;
                    const double hx = ux / mu, hy = uy / mu, hz = uz / mu;
                    const Tensor& t = gradNHat[c];
                    const double vx = hx * double(t.xx) + hy * double(t.yx) + hz * double(t.zx);
                    const double vy = hx * double(t.xy) + hy * double(t.yy) + hz * double(t.zy);
                    const double vz = hx * double(t.xz) + hy * double(t.yz) + hz * double(t.zz);
                    invR1[c] = hx * vx + hy * vy + hz * vz;
                }
                for (const auto& pr : md.radii) {
                    const double v = 1.0 / std::max(1e-6, pr.second);
                    const Patch& pp = patch(pr.first);
                    for (label k = 0; k < pp.size; ++k)
                        invR1[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(pp.start + k)])] = v;
                }
                for (std::size_t c = 0; c < n; ++c)
                    if (std::abs(invR1[c]) < 1.0 / 1e6) invR1[c] = -1.0;
                const std::vector<scalar> ph = phi->values().toHost();
                const double gm =
                    std::sqrt(double(g.x) * double(g.x) + double(g.y) * double(g.y) + double(g.z) * double(g.z));
                const double gx = double(g.x) / gm, gy = double(g.y) / gm, gz = double(g.z) / gm;
                const auto cosOf = [&](label f, double sgn) {
                    const Vec3& S = hSf[static_cast<std::size_t>(f)];
                    const double m = hMagSf[static_cast<std::size_t>(f)];
                    const double nx = sgn * (double(S.x) / m), ny = sgn * (double(S.y) / m),
                                 nz = sgn * (double(S.z) / m);
                    return -gx * nx + -gy * ny + -gz * nz;
                };
                // Decomposed: the faces past nPolyInternalFaces are processor
                // faces (to ghost cells); OpenFOAM visits them with their
                // processor patch, after the other patches.
                const label npif = rmesh->nPolyInternalFaces();
                for (label f = 0; f < npif; ++f) {
                    const auto o = static_cast<std::size_t>(hOwner[static_cast<std::size_t>(f)]);
                    const auto nb = static_cast<std::size_t>(hNeighbour[static_cast<std::size_t>(f)]);
                    const double pf = ph[static_cast<std::size_t>(f)];
                    if (pf > phiMax[o]) {
                        phiMax[o] = pf;
                        cosA[o] = cosOf(f, 1.0);
                    }
                    if (-pf > phiMax[nb]) {
                        phiMax[nb] = -pf;
                        cosA[nb] = cosOf(f, -1.0);
                    }
                }
                for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
                    const Patch& pp = patch(i);
                    if (pp.type == "empty") continue;
                    const bool proc = rmesh->coupledPatch(i);
                    for (label k = 0; k < pp.size; ++k) {
                        const label f = proc ? rmesh->coupledFace(i, k) : pp.start + k;
                        const auto c = static_cast<std::size_t>(hOwner[static_cast<std::size_t>(f)]);
                        const double pf = ph[static_cast<std::size_t>(f)];
                        if (pf > phiMax[c]) {
                            phiMax[c] = pf;
                            cosA[c] = cosOf(f, 1.0);
                        }
                    }
                }
                for (double& v : cosA) v = std::max(std::min(v, 1.0), -1.0);
                const double Fthreshold = 1e-10;
                std::vector<double> sep(n, 0.0);
                for (std::size_t c = 0; c < n; ++c) {
                    const double d = dl[c];
                    if (invR1[c] > 0 && d * invR1[c] > md.deltaByR1Min) {
                        const double R1 = 1.0 / (invR1[c] + 1e-150);
                        const double R2 = R1 + d;
                        const double r = rh[c];
                        const double magSqrU = double(u[c].x) * double(u[c].x) + double(u[c].y) * double(u[c].y) +
                                               double(u[c].z) * double(u[c].z);
                        const double Fi = -d * r * magSqrU * 72.0 / 60.0 * invR1[c];
                        const double Fb = -0.5 * r * gm * invR1[c] * (R1 * R1 - R2 * R2) * cosA[c];
                        const double Fs = double(sg[c]) / R2;
                        const double Fnet = Fi + Fb + Fs;
                        if (Fnet + Fthreshold < 0) sep[c] = 1.0;
                    }
                }
                // massToInject = separated*availableMass (every cell),
                // diameterToInject = separated*delta; the injected mass it
                // records is taken after availableMass is reduced (0).
                for (std::size_t c = 0; c < n; ++c) {
                    mi[c] = sep[c] * a[c];
                    di[c] = sep[c] * double(dl[c]);
                }
                for (std::size_t c = 0; c < n; ++c) a[c] -= sep[c] * a[c];
                double z = 0;
                for (std::size_t c = 0; c < n; ++c) z += sep[c] * a[c];
                md.since += z;
            } else {
                // drippingInjection: where gravity pulls off the wall, the
                // mass above deltaStable leaves once it makes a parcel of
                // particlesPerParcel drops of the cell's drawn diameter.
                for (std::size_t c = 0; c < n; ++c) {
                    const double gn =
                        double(g.x) * double(nh[c].x) + double(g.y) * double(nh[c].y) + double(g.z) * double(nh[c].z);
                    double drip = 0;
                    if (gn > 1e-15) {
                        const double dd = std::max(0.0, double(dl[c]) - md.deltaStable);
                        drip += std::min(a[c], std::max(0.0, dd * double(rh[c]) * double(ms[c])));
                    }
                    if (drip > 0) {
                        if (md.diam[c] < 0) md.diam[c] = md.sample();
                        double& diam = md.diam[c];
                        const double minMass = md.ppp * double(rh[c]) * pi / 6 * (diam * diam * diam);
                        if (drip > minMass) {
                            mi[c] += drip;
                            a[c] -= drip;
                            di[c] = diam;
                            diam = md.sample();
                            md.since += drip;
                        } else {
                            mi[c] = 0;
                            di[c] = 0;
                        }
                    } else {
                        mi[c] = 0;
                        di[c] = 0;
                    }
                }
            }
            // injectionModel::correct
            if (writeTime) {
                md.stored += md.since;
                md.since = 0;
            }
        }
        // The coupled patch's values (face cells) summed.
        addPerCoupled(mi, injSince);
        std::vector<scalar> mS(n), dS(n);
        for (std::size_t c = 0; c < n; ++c) {
            av[c] = static_cast<scalar>(a[c]);
            mS[c] = static_cast<scalar>(mi[c]);
            dS[c] = static_cast<scalar>(di[c]);
        }
        availMass.assign(av);
        cmt.assign(mS);
        cdt.assign(dS);
    }

    void correctPhaseChange(double deltaT, scalar rDt, bool writeTime) {
        const label nc = ctx->nCells();
        PhaseChangeTerms t;
        t.deltaMin = pcDeltaMin;
        t.L = pcL;
        t.TbFactor = pcTbFactor;
        t.Wliq = liq.W;
        t.Wvap = Wvap;
        t.dt = deltaT;
        t.liq = liq;
        t.delta = delta->internal().data();
        t.pP = pP->internal().data();
        t.T = T->internal().data();
        t.hs = hs->internal().data();
        t.rho = rho->internal().data();
        t.rhoP = rhoP->internal().data();
        t.muP = muP->internal().data();
        t.magSf = magSfC.data();
        t.YInf = YInfZero ? zeroC.data() : YvP->internal().data();
        t.Up = Up->internal().data();
        t.U = U->internal().data();
        phaseChangeKernel(nc, t, availMass.data(), pmt.data(), pet.data());
        // phaseChangeModel::correct: the mass of this step (sum over the
        // cells in order) and its totals.
        double latest = 0;
        for (scalar v : pmt.toHost()) latest += static_cast<double>(v);
        pcLatest = latest;
        pcSince += latest;
        if (writeTime) {
            pcStored += gSum(pcSince);
            pcSince = 0;
        }
        phaseChangeRecoilKernel(nc, rDt, magSfC.data(), rhoP->internal().data(), pmt.data(), availMass.data(),
                                pSp->internal().data());
        phaseChangeRecoilBoundaryKernel(view(), nb(), rDt, magSfC.data(), rhoP->boundary().data(), pmt.data(),
                                        pSp->boundary().data());
    }

    // VoFPatchTransfer::correct (OpenFOAM v1912, compressibleInterFilmFoam):
    // per film cell of the coupled patch, film mass goes to the VOF liquid
    // where the film is thicker than 2 deltaFactorToVoF/deltaCoeffs or the
    // liquid fraction at the wall exceeds alphaToVoF, and VOF liquid comes
    // back where a thin film meets a little liquid. Both branches add to the
    // transfer fields; the masses logged take the last one.
    void vofTransfer(bool writeTime) {
        const Patch& p = patch(coupled);
        const std::size_t n = static_cast<std::size_t>(p.size);
        const std::vector<label> pf = primFace.toHost(), pcell = primCell.toHost();
        const label nIntP = pctx.nInternalFaces();
        const std::vector<scalar> dc = [&] {
            Array<scalar> a(pctx.nFaces());
            mem::copyBackendToBackend(a.data(), pctx.mesh().view().deltaCoeffs,
                                      static_cast<std::size_t>(pctx.nFaces()) * sizeof(scalar));
            return a.toHost();
        }();
        const std::vector<scalar> Vp = [&] {
            Array<scalar> a(pctx.nCells());
            mem::copyBackendToBackend(a.data(), pctx.mesh().view().V,
                                      static_cast<std::size_t>(pctx.nCells()) * sizeof(scalar));
            return a.toHost();
        }();
        const std::vector<scalar> aB = prim.alpha1->boundary().toHost();
        const std::vector<scalar> rB = prim.rho1->boundary().toHost();
        const std::vector<scalar> hB = prim.he1->boundary().toHost();
        const std::vector<scalar> d = delta->internal().toHost();
        const std::vector<scalar> r = rho->internal().toHost();
        const std::vector<scalar> h = hs->internal().toHost();
        const std::vector<scalar> ms = magSfC.toHost();
        std::vector<scalar> m = pmt.toHost(), e = pet.toHost(), av = availMass.toHost();
        double dMassPatch = 0;
        for (std::size_t k = 0; k < n; ++k) {
            const auto c = static_cast<std::size_t>(hOwner[static_cast<std::size_t>(p.start) + k]);
            const auto b = static_cast<std::size_t>(pf[k] - nIntP);
            const double dcf = dc[static_cast<std::size_t>(pf[k])];
            const double alphap = aB[b];
            const double dl = d[c];
            double dMass = 0;
            if (dl > 2 * vofDeltaToVoF / dcf || alphap > vofAlphaToVoF) {
                dMass = vofRate * dl * static_cast<double>(r[c]) * static_cast<double>(ms[c]);
                m[c] = static_cast<scalar>(static_cast<double>(m[c]) + dMass);
                e[c] = static_cast<scalar>(static_cast<double>(e[c]) + dMass * static_cast<double>(h[c]));
            }
            if (alphap > 0 && dl > 0 && dl < 2 * vofDeltaToFilm / dcf && alphap < vofAlphaToFilm) {
                dMass = -vofRate * alphap * static_cast<double>(rB[b]) *
                        static_cast<double>(Vp[static_cast<std::size_t>(pcell[k])]);
                m[c] = static_cast<scalar>(static_cast<double>(m[c]) + dMass);
                e[c] = static_cast<scalar>(static_cast<double>(e[c]) + dMass * static_cast<double>(hB[b]));
            }
            av[c] = static_cast<scalar>(static_cast<double>(av[c]) - dMass);
            dMassPatch += dMass;
        }
        pmt.assign(m);
        pet.assign(e);
        availMass.assign(av);
        vofPatchSince[static_cast<std::size_t>(coupled)] += dMassPatch;
        vofSince += dMassPatch;
        if (writeTime) {
            vofStored += vofSince;
            vofSince = 0;
            for (std::size_t i = 0; i < vofPatchStored.size(); ++i) {
                vofPatchStored[i] += vofPatchSince[i];
                vofPatchSince[i] = 0;
            }
        }
    }

    // The rest of updateSubmodels after the phase change: the transfer
    // models, then rhoSp and hsSp from the transfer fields, and
    // transferModelList's sum over the coupled patch.
    void correctTransfer(scalar rDt, bool writeTime) {
        if (vof) vofTransfer(writeTime);
        const label nc = ctx->nCells();
        transferSourcesKernel(nc, rDt, magSfC.data(), cmt.data(), hs->internal().data(), pmt.data(), pet.data(),
                              rhoSp->internal().data(), hsSpF->internal().data());
        transferSourcesBoundaryKernel(view(), nb(), rDt, magSfC.data(), cmt.data(), pmt.data(),
                                      rhoSp->boundary().data());
        addPerCoupled(pmt.toHost(), transferredSince);
    }

    // Uw on the cells: U's values on the coupled patch, projected.
    void updateSurfaceVelocities() {
        const FvMeshView m = view();
        Vec3* uw = Uw.data();
        const Vec3* ub = U->boundary().data();
        for (const label ci : coupledP) {
            const label start = patch(ci).start;
            parallel_for(
                patch(ci).size, VELA_LAMBDA(label k) {
                    const label f = start + k;
                    uw[m.owner[f]] = ub[f - m.nInternalFaces];
                });
        }
        projectKernel(ctx->nCells(), nHat.data(), Uw.data());
        if (!UsK.empty()) {
            // Us = sqrt(2) U (laminar film), as the cloud reads it on the
            // coupled patch (zeroGradient: the face cells').
            const std::vector<Vec3> u = U->internal().toHost();
            const double r2 = std::sqrt(2.0);
            for (label k = 0; k < nK(); ++k) {
                const Vec3& v =
                    u[static_cast<std::size_t>(hOwner[static_cast<std::size_t>(cFace[static_cast<std::size_t>(k)])])];
                UsK[static_cast<std::size_t>(k)] =
                    Vec3{static_cast<scalar>(r2 * double(v.x)), static_cast<scalar>(r2 * double(v.y)),
                         static_cast<scalar>(r2 * double(v.z))};
            }
        }
    }

    void solveContinuity(scalar rDt) {
        fv::volScalarField d = fv::fvc::div(*phi);
        continuityKernel(view(), rDt, dR0.data(), d.internal().data(), rhoSp->internal().data(),
                         deltaRho->internal().data());
        allFaceCellsKernel(view(), nb(), deltaRho->internal().data(), deltaRho->boundary().data());
        log << "diagonal:  Solving for " << deltaRho->name()
            << ", Initial residual = 0, Final residual = 0, No Iterations 0\n";
    }

    // contactAngleForce::correct: the force per film area on the cells next
    // to the contact line (alpha crossing 0.5 across a face).
    double sampleTheta() {
        return normalV2412 ? sampleNormalV2412(rnd, minV, maxV, expectation, variance)
                           : sampleNormal(rnd, minV, maxV, expectation, variance);
    }
    void contactForceValues() {
        const label nc = ctx->nCells();
        std::vector<Vec3> force(static_cast<std::size_t>(nc), Vec3{});
        if (contactAngle) {
            // theta: a sample per cell, then per face of the non-coupled patches.
            std::vector<scalar> theta(static_cast<std::size_t>(nc), theta0);
            std::vector<scalar> thetaB(static_cast<std::size_t>(nb()), theta0);
            if (distribution) {
                for (label c = 0; c < nc; ++c) theta[static_cast<std::size_t>(c)] = static_cast<scalar>(sampleTheta());
                for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
                    if (isCoupled(i)) continue;
                    const Patch& p = patch(i);
                    for (label k = 0; k < p.size; ++k)
                        thetaB[static_cast<std::size_t>(p.start + k - ctx->nInternalFaces())] =
                            static_cast<scalar>(sampleTheta());
                }
            }
            // Decomposed: the cells across processor faces (ghosts).
            alpha->updateGhosts();
            sigma->updateGhosts();
            const std::vector<scalar> a = alpha->internal().toHost();
            const std::vector<scalar> aB = alpha->boundary().toHost();
            const std::vector<scalar> sg = sigma->internal().toHost();
            const std::vector<scalar> sgB = sigma->boundary().toHost();
            const fv::volVectorField gA = fv::fvc::grad(*alpha, schemes->grad("grad(alpha)"));
            const std::vector<Vec3> gradAlpha = gA.internal().toHost();
            constexpr double kPi = 3.14159265358979323846;
            const auto add = [&](label c, scalar th, scalar sig, scalar invDx) {
                const Vec3 ga = gradAlpha[static_cast<std::size_t>(c)];
                const Vec3 n = ga / (mag(ga) + kRootVSmall);
                // degToRad: deg*pi/180.
                const scalar cosTheta = static_cast<scalar>(std::cos(static_cast<double>(th) * kPi / 180.0));
                force[static_cast<std::size_t>(c)] =
                    force[static_cast<std::size_t>(c)] + Ccf * n * sig * (scalar(1) - cosTheta) / invDx;
            };
            const label nif = ctx->nInternalFaces();
            const label npif = rmesh->nPolyInternalFaces();
            for (label f = 0; f < npif; ++f) {
                const label o = hOwner[static_cast<std::size_t>(f)], nn = hNeighbour[static_cast<std::size_t>(f)];
                const scalar ao = a[static_cast<std::size_t>(o)], an = a[static_cast<std::size_t>(nn)];
                label c = -1;
                if (ao > scalar(0.5) && an < scalar(0.5))
                    c = o;
                else if (ao < scalar(0.5) && an > scalar(0.5))
                    c = nn;
                if (c != -1)
                    add(c, theta[static_cast<std::size_t>(c)], sg[static_cast<std::size_t>(c)],
                        hDeltaCoeffs[static_cast<std::size_t>(f)]);
            }
            for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
                if (isCoupled(i)) continue;
                const Patch& p = patch(i);
                // Processor patches: v1912's patch values there are the
                // neighbour cells' (processorFvPatchField), and the face's
                // delta coefficient that of the coupled face.
                const bool proc = rmesh->coupledPatch(i);
                for (label k = 0; k < p.size; ++k) {
                    const label f = p.start + k;
                    const label o = hOwner[static_cast<std::size_t>(f)];
                    const std::size_t b = static_cast<std::size_t>(f - nif);
                    if (proc) {
                        const label cf = rmesh->coupledFace(i, k);
                        const auto g = static_cast<std::size_t>(hNeighbour[static_cast<std::size_t>(cf)]);
                        if (a[static_cast<std::size_t>(o)] > scalar(0.5) && a[g] < scalar(0.5))
                            add(o, thetaB[b], sg[g], hDeltaCoeffs[static_cast<std::size_t>(cf)]);
                        continue;
                    }
                    if (a[static_cast<std::size_t>(o)] > scalar(0.5) && aB[b] < scalar(0.5))
                        add(o, thetaB[b], sgB[b], hDeltaCoeffs[static_cast<std::size_t>(f)]);
                }
            }
            const std::vector<scalar> ms = magSfC.toHost();
            for (label c = 0; c < nc; ++c)
                force[static_cast<std::size_t>(c)] =
                    force[static_cast<std::size_t>(c)] / ms[static_cast<std::size_t>(c)];
        }
        contactForce->setInternal(force);
    }
};

std::unique_ptr<SurfaceFilm> SurfaceFilm::New(const io::Case& primary, const fv::FvContext& ctx, const Vec3& g,
                                              const Primary& fields, const std::string& startTime, std::ostream& log) {
    const std::string f = primary.constantDir() + "/surfaceFilmProperties";
    if (!io::fileExists(f)) return nullptr;
    static thread_local io::Dictionary sf;
    sf = io::readDictionary(f, primary.parseOptions());
    const std::string m = sf.getOrDefault<std::string>("surfaceFilmModel", "none");
    if (m == "none") {
        markAllUsed(sf);
        return nullptr;
    }
    if (!sf.getOrDefault<bool>("active", true)) {
        markAllUsed(sf);
        return nullptr;
    }
    if (m != "kinematicSingleLayer" && m != "thermoSingleLayer")
        io::refuse("surfaceFilmProperties", "surface film model " + m +
                                                " is not supported yet (kinematicSingleLayer and thermoSingleLayer "
                                                "are supported)");
    return std::make_unique<SurfaceFilm>(primary, ctx, g, fields, startTime, log);
}

SurfaceFilm::~SurfaceFilm() {
    if (impl_) impl_->pctx.registry().setRegionPatchValues(nullptr);
}

SurfaceFilm::SurfaceFilm(const io::Case& primary, const fv::FvContext& pctx, const Vec3& g, const Primary& fields,
                         const std::string& startTime, std::ostream& log)
    : impl_(std::make_unique<Impl>(pctx, fields, log)) {
    Impl& im = *impl_;
    im.g = g;
    im.precision = std::max(1, primary.control().writePrecision);
    if (parallel::active() && fields.alpha1)
        io::refuse("surfaceFilmProperties",
                   "a surface film coupled to a VOF liquid (compressibleInterFilmFoam) is not supported in "
                   "decomposed runs yet; run the case serially");
    const io::Dictionary sf =
        io::readDictionary(primary.constantDir() + "/surfaceFilmProperties", primary.parseOptions());
    const std::string where = "surfaceFilmProperties: ";
    im.region = sf.get<std::string>("region");
    sf.getOrDefault<bool>("active", true);
    im.model = sf.get<std::string>("surfaceFilmModel");
    im.thermo = im.model == "thermoSingleLayer";
    sf.getOrDefault<bool>("infoOutput", true);
    if (const io::Entry* e = sf.findEntry("regionModelFunctions")) {
        e->markUsed();
        if (!e->isDict() || !e->dict().keys().empty())
            io::refuse("surfaceFilmProperties", where + "regionModelFunctions are not supported yet");
    }
    const io::Dictionary& co = sf.subDict(im.model + "Coeffs");
    log << "\nConstructing surface film model\nSelecting surfaceFilmModel " << im.model << "\n";

    // Region mesh, fields and dictionaries.
    im.rc = std::make_unique<io::Case>(primary.dir(), im.region);
    // The region reads the primary's controlDict again; the primary solver
    // reports its own copy's unread keywords.
    markAllUsed(im.rc->control().dict);
    const PolyMesh& rpm = im.rc->readMesh();
    im.rpoly = &rpm;
    // Decomposed runs: the film's processor patches become coupled faces to
    // ghost cells filled from the neighbouring processors.
    const std::vector<parallel::ProcessorPatch> procPatches = parallel::processorPatches(rpm, im.rc->meshExtras());
    label haloOffset = 0;
    // (decomposed: every process takes the coupled path, whose set-up has
    // collectives, also for a mesh, e.g. a region, with no processor patch)
    if (procPatches.empty() && !parallel::active()) {
        im.rmesh = std::make_unique<FvMesh>(rpm);
    } else {
        const MeshGeometry rg = computeGeometry(rpm);
        Couplings cpl = buildCouplings(rpm, rg, std::vector<char>(rpm.patches.size(), 0));
        haloOffset = parallel::addProcessorCouplings(cpl, rpm, rg, procPatches);
        im.rmesh = std::make_unique<FvMesh>(rpm, std::move(cpl));
    }
    im.ctx = std::make_unique<fv::FvContext>(*im.rmesh);
    if (!procPatches.empty())
        im.ctx->setProcessorHalo(std::make_shared<const parallel::ProcessorHalo>(
                                     procPatches, parallel::processorFaceCells(rpm, procPatches), rpm.nCells),
                                 haloOffset);
    im.ctx->registry().setTime(pctx.registry().time());
    im.schemes = std::make_unique<fv::FvSchemes>(im.rc->fvSchemes());
    if (const io::Dictionary* is = im.rc->fvSchemes().findDict("interpolationSchemes")) {
        for (const std::string& k : is->keys())
            if (is->get<std::string>(k) != "linear")
                io::refuse("interpolationSchemes", "region " + im.region + ": interpolation scheme " + k + " " +
                                                       is->get<std::string>(k) + " (linear is supported in the film)");
    }
    if (im.schemes->ddt("ddt(deltaf)").kind != fv::DdtScheme::Kind::Euler)
        io::refuse("ddtSchemes", "region " + im.region + ": only the Euler time scheme is supported in the film");
    for (const char* t : {"snGrad(p)", "snGrad(deltaf)"}) {
        const fv::SnGradScheme s = im.schemes->snGrad(t);
        if (s.kind != fv::SnGradScheme::Kind::orthogonal && s.kind != fv::SnGradScheme::Kind::uncorrected)
            io::refuse("snGradSchemes", "region " + im.region + ": " + t +
                                            " must be orthogonal or uncorrected in the film (non-orthogonal "
                                            "corrections are not supported yet)");
    }
    for (const char* t : {"laplacian(sigmaf,deltaf)", "laplacian(deltaCoeff,deltaf)"}) {
        const fv::LaplacianScheme s = im.schemes->laplacian(t);
        if (s.snGrad.kind != fv::SnGradScheme::Kind::orthogonal && s.snGrad.kind != fv::SnGradScheme::Kind::uncorrected)
            io::refuse("laplacianSchemes",
                       "region " + im.region + ": " + t + " must be orthogonal or uncorrected in the film");
    }
    const io::Dictionary& sol = im.rc->fvSolution();
    const io::Dictionary& piso = sol.subDict("PISO");
    im.momentumPredictor = piso.get<bool>("momentumPredictor");
    im.nOuterCorr = piso.getOrDefault<label>("nOuterCorr", 1);
    im.nCorr = piso.get<label>("nCorr");
    im.nNonOrthCorr = piso.get<label>("nNonOrthCorr");
    // dfMin (older releases' minimum thickness) is not read by v1912.
    if (const io::Entry* e = piso.findEntry("dfMin")) e->markUsed();
    im.deltaCoLimit = static_cast<scalar>(sol.getOrDefault<double>("deltaCoLimit", 1e-4));

    // Coupled patches: the mappedWall patches sampling the primary region.
    const auto& extras = im.rc->meshExtras().patches;
    for (std::size_t i = 0; i < rpm.patches.size(); ++i) {
        const Patch& p = rpm.patches[i];
        if (p.type != "mappedWall" && p.type != "mappedPatch") continue;
        im.coupledP.push_back(static_cast<label>(i));
    }
    if (im.coupledP.empty())
        throw std::runtime_error("region " + im.region +
                                 ": the film mesh has no mapped patch coupled to the primary region");
    im.coupled = im.coupledP.front();
    const bool par = parallel::active();
    // Per coupled patch: its sample patch, the film faces (k) and the
    // primary faces (j) numbered on from the previous patches'.
    std::vector<int> partnerRank;
    std::vector<label> partnerJ;
    {
        label nk = 0;
        for (const label ci : im.coupledP) nk += rpm.patches[static_cast<std::size_t>(ci)].size;
        if (nk != rpm.nCells)
            throw std::runtime_error(
                "region " + im.region +
                ": number of primary region coupled boundary faces not equal to the number of cells in the film");
    }
    const auto& Cp = pctx.mesh().hostGeometry().faceCentres;
    const auto& Cr = im.rmesh->hostGeometry().faceCentres;
    Array<label> primOwnerAll(pctx.nFaces());
    mem::copyBackendToBackend(primOwnerAll.data(), pctx.mesh().view().owner,
                              static_cast<std::size_t>(pctx.nFaces()) * sizeof(label));
    const std::vector<label> primOwnerH = primOwnerAll.toHost();
    label nJ = 0;
    for (const label ci : im.coupledP) {
        const Patch& cp = rpm.patches[static_cast<std::size_t>(ci)];
        const io::Dictionary& cd = extras[static_cast<std::size_t>(ci)].dict;
        const std::string mode = cd.getOrDefault<std::string>("sampleMode", "nearestPatchFace");
        if (mode != "nearestPatchFace")
            io::refuse("surfaceFilmProperties",
                       where + "film patch " + cp.name + ": sampleMode " + mode + " (nearestPatchFace is supported)");
        const std::string samplePatch = cd.get<std::string>("samplePatch");
        label pp = -1;
        for (std::size_t i = 0; i < pctx.patches().size(); ++i)
            if (pctx.patches()[i].name == samplePatch) pp = static_cast<label>(i);
        if (pp < 0) throw std::runtime_error("region " + im.region + ": sample patch " + samplePatch + " not found");
        if (std::find(im.primP.begin(), im.primP.end(), pp) != im.primP.end())
            io::refuse("surfaceFilmProperties",
                       where + "two film patches sample the primary patch " + samplePatch + " (not supported)");
        const Patch& prim = pctx.patches()[static_cast<std::size_t>(pp)];
        {
            const long long np = par ? parallel::sum(static_cast<long long>(prim.size)) : prim.size;
            const long long nf = par ? parallel::sum(static_cast<long long>(cp.size)) : cp.size;
            if (np != nf)
                throw std::runtime_error("region " + im.region + ": film patch " + cp.name + " and primary patch " +
                                         samplePatch + " differ in size");
        }
        im.kOff.push_back(static_cast<label>(im.cFace.size()));
        im.jOff.push_back(nJ);
        im.primP.push_back(pp);
        // cFace: FvMesh face numbers (processor faces come after the
        // boundary patches there, so PolyMesh starts differ in parallel).
        const Patch& cpf = im.ctx->patches()[static_cast<std::size_t>(ci)];
        for (label k = 0; k < cpf.size; ++k) im.cFace.push_back(cpf.start + k);

        // Nearest primary face to each coupled film face (coincident faces:
        // matched on rounded centres, any remaining one by search).
        // Decomposed runs: the primary faces of every processor are
        // candidates; the partner of a film face is (processor, patch face).
        std::vector<Vec3> primC(static_cast<std::size_t>(prim.size));
        for (label j = 0; j < prim.size; ++j)
            primC[static_cast<std::size_t>(j)] = Cp[static_cast<std::size_t>(prim.start + j)];
        std::vector<int> primCounts{static_cast<int>(prim.size)};
        const std::vector<Vec3> allC = par ? parallel::allGathervOf(primC, &primCounts) : primC;
        // Each processor numbers its primary faces (j) on from its own
        // previous patches: this patch's first j on every processor.
        const std::vector<long long> jStart =
            par ? parallel::allGather(static_cast<long long>(nJ)) : std::vector<long long>{static_cast<long long>(nJ)};
        std::vector<int> allRank(allC.size(), 0);
        std::vector<label> allJ(allC.size(), 0);
        {
            std::size_t i = 0;
            for (std::size_t r = 0; r < primCounts.size(); ++r)
                for (int j = 0; j < primCounts[r]; ++j, ++i) {
                    allRank[i] = static_cast<int>(r);
                    allJ[i] = j;
                }
        }
        constexpr scalar big = std::numeric_limits<scalar>::max();
        Vec3 lo{big, big, big}, hi{-big, -big, -big};
        for (const Vec3& x : allC) {
            lo = Vec3{std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
            hi = Vec3{std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
        }
        const double tol = std::max(1e-12, 1e-9 * static_cast<double>(mag(hi - lo)));
        const auto key = [&](const Vec3& x) {
            return std::make_tuple(std::llround(x.x / tol), std::llround(x.y / tol), std::llround(x.z / tol));
        };
        std::map<std::tuple<long long, long long, long long>, std::size_t> byKey;
        for (std::size_t i = 0; i < allC.size(); ++i) byKey[key(allC[i])] = i;
        for (label k = 0; k < cp.size; ++k) {
            const Vec3 x = Cr[static_cast<std::size_t>(cpf.start + k)];
            auto it = byKey.find(key(x));
            std::size_t best = it != byKey.end() ? it->second : allC.size();
            if (best == allC.size()) {
                scalar d = std::numeric_limits<scalar>::max();
                for (std::size_t i = 0; i < allC.size(); ++i) {
                    const scalar dd = magSqr(allC[i] - x);
                    if (dd < d) {
                        d = dd;
                        best = i;
                    }
                }
            }
            if (best == allC.size())
                throw std::runtime_error("region " + im.region + ": no primary face for film patch " + cp.name);
            partnerRank.push_back(allRank[best]);
            partnerJ.push_back(static_cast<label>(jStart[static_cast<std::size_t>(allRank[best])]) + allJ[best]);
        }
        // Primary owner cells and areas of the sample patch faces.
        for (label j = 0; j < prim.size; ++j) {
            const auto f = static_cast<std::size_t>(prim.start + j);
            im.primFaceJ.push_back(prim.start + j);
            im.primOwnerJ.push_back(primOwnerH[f]);
            im.primMagSf.push_back(static_cast<double>(mag(pctx.mesh().hostGeometry().faceAreas[f])));
        }
        nJ += prim.size;
    }
    im.link.build(partnerRank, partnerJ, nJ);
    if (!par) {
        std::vector<label> pf(im.cFace.size()), pc(im.cFace.size());
        for (std::size_t k = 0; k < im.cFace.size(); ++k) {
            const auto j = static_cast<std::size_t>(partnerJ[k]);
            pf[k] = im.primFaceJ[j];
            pc[k] = im.primOwnerJ[j];
        }
        im.primFace.assign(pf);
        im.primCell.assign(pc);
    }
    im.primPatch = im.primP.front();
    im.rhoSpH.assign(static_cast<std::size_t>(nJ), 0.0);
    im.pSpH.assign(static_cast<std::size_t>(nJ), 0.0);
    im.hsSpH.assign(static_cast<std::size_t>(nJ), 0.0);
    im.USpH.assign(3 * static_cast<std::size_t>(nJ), 0.0);
    im.injSince.assign(im.coupledP.size(), 0.0);
    im.injStored.assign(im.coupledP.size(), 0.0);
    im.transferredSince.assign(im.coupledP.size(), 0.0);
    im.transferredStored.assign(im.coupledP.size(), 0.0);

    // Film mesh host topology and geometry.
    {
        const FvMeshView m = im.rmesh->view();
        const label nf = im.ctx->nFaces();
        Array<label> o(nf), n(im.ctx->nInternalFaces());
        Array<scalar> dc(nf), ms(nf);
        mem::copyBackendToBackend(o.data(), m.owner, static_cast<std::size_t>(nf) * sizeof(label));
        if (im.ctx->nInternalFaces() > 0)
            mem::copyBackendToBackend(n.data(), m.neighbour,
                                      static_cast<std::size_t>(im.ctx->nInternalFaces()) * sizeof(label));
        mem::copyBackendToBackend(dc.data(), m.deltaCoeffs, static_cast<std::size_t>(nf) * sizeof(scalar));
        mem::copyBackendToBackend(ms.data(), m.magSf, static_cast<std::size_t>(nf) * sizeof(scalar));
        im.hOwner = o.toHost();
        im.hNeighbour = n.toHost();
        im.hDeltaCoeffs = dc.toHost();
        im.hMagSf = ms.toHost();
        Array<Vec3> sfa(nf);
        mem::copyBackendToBackend(sfa.data(), m.Sf, static_cast<std::size_t>(nf) * sizeof(Vec3));
        im.hSf = sfa.toHost();
    }
    // nHat and the film area per cell (singleLayerRegion::initialise): the
    // coupled face's unit normal and |Sf|, the area averaged with the
    // opposing (passive) face's.
    {
        const label nc = rpm.nCells;
        std::vector<Vec3> n(static_cast<std::size_t>(nc), Vec3{});
        std::vector<scalar> a(static_cast<std::size_t>(nc), 0), ap(static_cast<std::size_t>(nc), 0);
        // FvMesh geometry: boundary faces shifted by the ghosts (coupled faces).
        const auto& Sf = im.rmesh->hostGeometry().faceAreas;
        const label sh = im.rmesh->nGhosts();
        for (const label ff : im.cFace) {
            const label f = ff - sh;  // cFace: FvMesh numbering
            const label c = rpm.owner[static_cast<std::size_t>(f)];
            const Vec3 an = areaNormal(rpm, f);
            n[static_cast<std::size_t>(c)] = an / mag(an);
            a[static_cast<std::size_t>(c)] = mag(Sf[static_cast<std::size_t>(ff)]);
        }
        // The passive patch of each coupled patch: the patch of the face
        // opposite its first face in its cell (no shared point, same size).
        for (const label ci : im.coupledP) {
            const label f0 = rpm.patches[static_cast<std::size_t>(ci)].start;
            if (rpm.patches[static_cast<std::size_t>(ci)].size == 0) {
                im.passiveP.push_back(-1);
                continue;
            }
            const label c0 = rpm.owner[static_cast<std::size_t>(f0)];
            std::vector<label> pts(rpm.face(f0), rpm.face(f0) + rpm.faceSize(f0));
            label opp = -1;
            for (label f = 0; f < rpm.nFaces() && opp < 0; ++f) {
                if (f == f0) continue;
                const bool mine = rpm.owner[static_cast<std::size_t>(f)] == c0 ||
                                  (f < rpm.nInternalFaces() && rpm.neighbour[static_cast<std::size_t>(f)] == c0);
                if (!mine || rpm.faceSize(f) != rpm.faceSize(f0)) continue;
                bool shared = false;
                for (label j = 0; j < rpm.faceSize(f); ++j)
                    if (std::find(pts.begin(), pts.end(), rpm.face(f)[j]) != pts.end()) shared = true;
                if (!shared) opp = f;
            }
            if (opp < rpm.nInternalFaces())
                throw std::runtime_error("region " + im.region + ": the film is not a single layer of cells");
            label passive = -1;
            for (std::size_t i = 0; i < rpm.patches.size(); ++i)
                if (opp >= rpm.patches[i].start && opp < rpm.patches[i].start + rpm.patches[i].size)
                    passive = static_cast<label>(i);
            im.passiveP.push_back(passive);
            const Patch& ps = rpm.patches[static_cast<std::size_t>(passive)];
            for (label k = 0; k < ps.size; ++k) {
                const label f = ps.start + k;
                ap[static_cast<std::size_t>(rpm.owner[static_cast<std::size_t>(f)])] =
                    mag(Sf[static_cast<std::size_t>(f + sh)]);
            }
        }
        for (label c = 0; c < nc; ++c)
            a[static_cast<std::size_t>(c)] =
                scalar(0.5) * (a[static_cast<std::size_t>(c)] + ap[static_cast<std::size_t>(c)]);
        std::vector<Vec3> nb(static_cast<std::size_t>(im.ctx->nBoundaryFaces()));
        for (label b = 0; b < im.ctx->nBoundaryFaces(); ++b)
            nb[static_cast<std::size_t>(b)] =
                n[static_cast<std::size_t>(im.hOwner[static_cast<std::size_t>(im.ctx->nInternalFaces() + b)])];
        im.nHat.assign(n);
        im.nHatB.assign(nb);
        im.magSfC.assign(a);
        im.magSfField = std::make_unique<fv::volScalarField>(*im.ctx, "magSf", scalar(0), "calculated");
        im.magSfField->internal().assign(a);
    }

    // Film thermo: constant (kinematic film) or liquid (thermo film).
    const std::string thermoModel = co.get<std::string>("filmThermoModel");
    if (thermoModel != (im.thermo ? "liquid" : "constant"))
        io::refuse("surfaceFilmProperties", where + "filmThermoModel " + thermoModel + " is not supported yet with " +
                                                im.model + " (" + (im.thermo ? "liquid" : "constant") +
                                                " is supported)");
    log << "    Selecting filmThermoModel " << thermoModel << "\n";
    if (im.thermo) {
        const io::Dictionary& lc = co.subDict("liquidCoeffs");
        const std::string name = lc.get<std::string>("liquid");
        im.useRef = lc.get<bool>("useReferenceValues");
        if (im.useRef) {
            lc.get<double>("pRef");
            im.TRef = lc.get<double>("TRef");
        }
        // The liquid of the primary thermo (SLGThermo), with its coefficients.
        const io::Dictionary th = io::readDictionary(
            fields.thermoFile.empty() ? primary.constantDir() + "/thermophysicalProperties" : fields.thermoFile,
            primary.parseOptions());
        const io::Dictionary* lq = th.findDict("liquids");
        bool found = false;
        if (lq) {
            const thermo::LiquidMixture mix = thermo::readLiquidMixture(*lq);
            for (std::size_t i = 0; i < mix.names.size(); ++i)
                if (mix.names[i] == name) {
                    im.liq = mix.liquids[i];
                    found = true;
                }
        }
        if (!found)
            io::refuse("surfaceFilmProperties",
                       where + "film liquid " + name + " is not a liquid of thermophysicalProperties");
        const std::string visc = co.get<std::string>("filmViscosityModel");
        if (visc != "liquid")
            io::refuse("surfaceFilmProperties",
                       where + "filmViscosityModel " + visc + " is not supported yet (liquid is supported)");
        im.deltaWet = static_cast<scalar>(co.get<double>("deltaWet"));
        im.hydrophilic = co.get<bool>("hydrophilic");
        if (im.hydrophilic) {
            im.hDry = static_cast<scalar>(co.get<double>("hydrophilicDryScale")) * im.deltaWet;
            im.hWet = static_cast<scalar>(co.get<double>("hydrophilicWetScale")) * im.deltaWet;
        }
        {
            const std::string v = co.get<std::string>("radiationModel");
            if (v != "none")
                io::refuse("surfaceFilmProperties", where + "radiationModel " + v + " is not supported yet");
        }
        {
            const std::string v = co.get<std::string>("phaseChangeModel");
            if (v == "standardPhaseChange") {
                const io::Dictionary& pc = co.subDict("standardPhaseChangeCoeffs");
                im.phaseChange = true;
                im.pcDeltaMin = pc.get<double>("deltaMin");
                im.pcL = pc.get<double>("L");
                im.pcTbFactor = pc.getOrDefault<double>("TbFactor", 1.1);
                im.YInfZero = pc.getOrDefault<bool>("YInfZero", false);
                // The vapour: the carrier specie of the film liquid's name.
                const thermo::FluidThermo* gas = fields.thermo;
                if (!gas)
                    io::refuse("surfaceFilmProperties", where + "standardPhaseChange needs a multi-specie primary gas");
                if (gas)
                    for (std::size_t i = 0; i < gas->settings().species.size(); ++i)
                        if (gas->settings().species[i] == name) im.vapId = static_cast<label>(i);
                if (im.vapId < 0)
                    io::refuse("surfaceFilmProperties",
                               where + "standardPhaseChange: the film liquid " + name + " is not a carrier specie");
                im.Wvap = static_cast<double>(gas->settings().speciesProps[static_cast<std::size_t>(im.vapId)].W);
            } else if (v != "none") {
                io::refuse("surfaceFilmProperties", where + "phaseChangeModel " + v +
                                                        " is not supported yet (none and standardPhaseChange are)");
            }
        }
        const auto htc = [&](const char* k, bool mappedOk) {
            const io::Dictionary& d = co.subDict(k);
            const std::string t = d.get<std::string>("heatTransferModel");
            if (mappedOk && t == "mappedConvectiveHeatTransfer") {
                im.hSMapped = true;
                return scalar(0);
            }
            if (t != "constant")
                io::refuse("surfaceFilmProperties",
                           where + k + ": heatTransferModel " + t + " is not supported yet (constant" +
                               (mappedOk ? " and mappedConvectiveHeatTransfer are" : " is") + " supported)");
            return static_cast<scalar>(d.subDict("constantCoeffs").get<double>("c0"));
        };
        im.hS = htc("upperSurfaceModels", true);
        im.hW = htc("lowerSurfaceModels", false);
        im.hSC = Array<scalar>(rpm.nCells);
        fillKernel(rpm.nCells, im.hS, im.hSC.data());
        if (im.hSMapped) {
            // mappedConvectiveHeatTransfer: the primary htcConv (MUST_READ),
            // convectiveHeatTransfer on every sample patch.
            if (!fields.thermo || !fields.alphat)
                io::refuse("surfaceFilmProperties",
                           where + "mappedConvectiveHeatTransfer needs a compressible turbulent primary region");
            im.pcase = &primary;
            im.htcData = primary.readField("htcConv", startTime);
            for (const label pp : im.primP) {
                const std::string& pn = pctx.patches()[static_cast<std::size_t>(pp)].name;
                const io::PatchFieldData* pd = im.htcData.findPatch(pn);
                if (!pd || pd->type != "convectiveHeatTransfer")
                    io::refuse("htcConv", "patch " + pn + ": " + (pd ? pd->type : std::string("no entry")) +
                                              " (mappedConvectiveHeatTransfer: convectiveHeatTransfer is supported)");
                im.htcL.push_back(pd->dict.get<double>("L"));
            }
        }
        if (co.found("Tmin")) im.Tmin = static_cast<scalar>(co.get<double>("Tmin"));
        if (co.found("Tmax")) im.Tmax = static_cast<scalar>(co.get<double>("Tmax"));
        if (!fields.T) io::refuse("surfaceFilmProperties", where + "thermoSingleLayer needs the primary temperature");
    } else {
        const io::Dictionary& cc = co.subDict("constantCoeffs");
        markAllUsed(cc);
        im.rho0 = static_cast<scalar>(cc.get<double>("rho0"));
        im.mu0 = static_cast<scalar>(cc.get<double>("mu0"));
        im.sigma0 = static_cast<scalar>(cc.get<double>("sigma0"));
    }
    // Transfer models: VoFPatchTransfer (compressibleInterFilmFoam, thermo
    // films).
    log << "    Selecting film transfer models\n";
    if (co.found("transferModels")) {
        const std::vector<std::string> models = co.get<std::vector<std::string>>("transferModels");
        for (const std::string& tm : models) {
            if (tm != "VoFPatchTransfer")
                io::refuse("surfaceFilmProperties",
                           where + "transfer model " + tm + " is not supported yet (VoFPatchTransfer is)");
            if (!im.thermo || !fields.alpha1)
                io::refuse("surfaceFilmProperties",
                           where + "VoFPatchTransfer needs a thermoSingleLayer film under compressibleInterFilmFoam");
            if (im.vof) continue;
            if (im.coupledP.size() > 1)
                io::refuse("surfaceFilmProperties",
                           where + "VoFPatchTransfer with more than one coupled film patch is not supported yet");
            im.vof = true;
            const io::Dictionary* vc = co.findDict("VoFPatchTransferCoeffs");
            static const io::Dictionary none;
            if (!vc) vc = &none;
            im.vofDeltaToVoF = vc->getOrDefault<double>("deltaFactorToVoF", 1.0);
            im.vofDeltaToFilm = vc->getOrDefault<double>("deltaFactorToFilm", 0.5);
            im.vofAlphaToVoF = vc->getOrDefault<double>("alphaToVoF", 0.5);
            im.vofAlphaToFilm = vc->getOrDefault<double>("alphaToFilm", 0.1);
            im.vofRate = vc->getOrDefault<double>("transferRateCoeff", 0.1);
            if (vc->found("patches"))
                io::refuse("surfaceFilmProperties", where + "VoFPatchTransfer patches (all patches are supported)");
            log << "            applying to all patches\n";
        }
        if (models.empty()) log << "        none\n";
    } else {
        log << "        none\n";
    }
    // Injection models: curvatureSeparation, drippingInjection (in list
    // order).
    if (co.found("injectionModels")) {
        const io::TokenList& tl = co.lookupStream("injectionModels");
        std::vector<std::string> models;
        for (const io::Token& t : tl)
            if (t.isWord()) models.push_back(t.text);
        if (!models.empty()) im.log << "    Selecting film injection models\n";
        const std::vector<Patch>& ps = im.ctx->patches();
        for (const std::string& name : models) {
            im.log << "        " << name << "\n";
            SurfaceFilm::Impl::InjModel md;
            md.name = name;
            const std::string rel = where + name + "Coeffs: ";
            if (name == "curvatureSeparation") {
                const io::Dictionary& cd = co.subDict("curvatureSeparationCoeffs");
                md.deltaByR1Min = cd.getOrDefault<double>("deltaByR1Min", 0.0);
                // definedPatchRadii ((patch-or-regex radius) ...): the later
                // entries win (read in reverse, each patch once).
                const io::TokenList& rl = cd.lookupStream("definedPatchRadii");
                std::vector<std::pair<io::Token, double>> in;
                for (std::size_t k = 0; k + 3 < rl.size(); ++k)
                    if (rl[k].isPunct('(') && rl[k + 1].isStringOrWord() && rl[k + 2].isNumber() &&
                        rl[k + 3].isPunct(')'))
                        in.emplace_back(rl[k + 1], rl[k + 2].number());
                std::vector<char> seen(ps.size(), 0);
                for (std::size_t r = in.size(); r-- > 0;) {
                    const io::Token& key = in[r].first;
                    for (std::size_t q = 0; q < ps.size(); ++q) {
                        bool hit = ps[q].name == key.text;
                        if (!hit && key.isString())
                            hit = std::regex_match(ps[q].name, std::regex(key.text, std::regex::extended));
                        if (hit && !seen[q]) {
                            md.radii.emplace_back(static_cast<label>(q), in[r].second);
                            seen[q] = 1;
                        }
                    }
                }
                if (std::sqrt(double(g.x) * double(g.x) + double(g.y) * double(g.y) + double(g.z) * double(g.z)) <
                    1e-150)
                    throw std::runtime_error(rel + "acceleration due to gravity must be non-zero");
                markAllUsed(cd);
            } else if (name == "drippingInjection") {
                md.dripping = true;
                const io::Dictionary& dd = co.subDict("drippingInjectionCoeffs");
                md.deltaStable = dd.get<double>("deltaStable");
                md.ppp = dd.get<double>("particlesPerParcel");
                const io::Dictionary& pd = dd.subDict("parcelDistribution");
                const std::string type = pd.get<std::string>("type");
                const io::Dictionary& td = pd.subDict(type + "Distribution");
                if (type == "RosinRammler") {
                    md.dist = 0;
                    md.dMin = td.get<double>("minValue");
                    md.dMax = td.get<double>("maxValue");
                    // From v2112 RosinRammler reads lambda (d is its older
                    // name) and samples by its own formula.
                    md.rrV2412 = io::esiSince(2112) || td.found("lambda");
                    md.rrD = td.found("lambda") ? td.get<double>("lambda") : td.get<double>("d");
                    md.rrN = td.get<double>("n");
                } else if (type == "uniform") {
                    md.dist = 1;
                    md.dMin = td.get<double>("minValue");
                    md.dMax = td.get<double>("maxValue");
                } else if (type == "fixedValue") {
                    md.dist = 2;
                    md.value = td.get<double>("value");
                } else {
                    io::refuse("surfaceFilmProperties",
                               rel + "parcelDistribution " + type +
                                   " is not supported yet (RosinRammler, uniform, fixedValue)");
                }
                md.diam.assign(static_cast<std::size_t>(im.ctx->nCells()), -1.0);
                markAllUsed(dd);
            } else {
                io::refuse("surfaceFilmProperties",
                           where + "injection model " + name +
                               " is not supported yet (curvatureSeparation, drippingInjection)");
            }
            im.injModels.push_back(std::move(md));
        }
    }
    for (const char* k : std::initializer_list<const char*>{}) {
        if (!co.found(k)) continue;
        std::vector<std::string> models;
        try {
            models = co.get<std::vector<std::string>>(k);
        } catch (const std::exception&) {
            models.assign(1, "?");
        }
        if (!models.empty()) io::refuse("surfaceFilmProperties", where + std::string(k) + " are not supported yet");
    }
    // Film turbulence: laminar.
    const std::string turb = co.get<std::string>("turbulence");
    if (turb != "laminar")
        io::refuse("surfaceFilmProperties",
                   where + "film turbulence " + turb + " is not supported yet (laminar is supported)");
    im.Cf = static_cast<scalar>(co.subDict("laminarCoeffs").get<double>("Cf"));
    log << "    Selecting filmTurbulenceModel laminar\n    Selecting film force models\n";
    // Forces.
    for (const std::string& fm : co.get<std::vector<std::string>>("forces")) {
        log << "        " << fm << "\n";
        if (fm == "thermocapillary") {
            im.thermocapillary = true;
        } else if (fm == "contactAngle" || fm == "distributionContactAngle") {
            if (im.contactAngle)
                io::refuse("surfaceFilmProperties", where + "more than one contact angle force is not supported");
            im.contactAngle = true;
            const io::Dictionary& fd = co.subDict(fm + "Coeffs");
            im.Ccf = static_cast<scalar>(fd.get<double>("Ccf"));
            std::vector<std::string> zfp;
            if (fd.found("zeroForcePatches")) zfp = fd.get<std::vector<std::string>>("zeroForcePatches");
            if (!zfp.empty())
                io::refuse("surfaceFilmProperties", where + fm + ": zeroForcePatches are not supported yet");
            if (fm == "contactAngle") {
                im.theta0 = static_cast<scalar>(fd.get<double>("theta"));
            } else if (fd.subDict("distribution").get<std::string>("type") == "fixedValue") {
                // distributionModels::fixedValue: every sample is the value
                // (no random draw), as a uniform contact angle.
                im.theta0 = static_cast<scalar>(
                    fd.subDict("distribution").subDict("fixedValueDistribution").get<double>("value"));
            } else {
                im.distribution = true;
                const io::Dictionary& dd = fd.subDict("distribution");
                const std::string t = dd.get<std::string>("type");
                if (t != "normal")
                    io::refuse("surfaceFilmProperties", where + fm + ": distribution " + t +
                                                            " is not supported yet (normal and fixedValue are "
                                                            "supported)");
                const io::Dictionary& nd = dd.subDict("normalDistribution");
                im.minV = nd.get<double>("minValue");
                im.maxV = nd.get<double>("maxValue");
                if (io::esiSince(2112)) {
                    // From v2112 normal reads mu and sigma (expectation and
                    // variance are its older names for the same two values).
                    im.normalV2412 = true;
                    im.expectation = nd.found("mu") ? nd.get<double>("mu") : nd.get<double>("expectation");
                    im.variance = nd.found("sigma") ? nd.get<double>("sigma") : nd.get<double>("variance");
                    if (im.variance == 0)
                        io::refuse("surfaceFilmProperties", where + fm + ": normal distribution with sigma 0");
                } else {
                    im.expectation = nd.get<double>("expectation");
                    im.variance = nd.get<double>("variance");
                }
            }
        } else {
            io::refuse("surfaceFilmProperties", where + "film force " + fm +
                                                    " is not supported yet (thermocapillary, contactAngle, "
                                                    "distributionContactAngle)");
        }
    }

    // Fields.
    const fv::FvContext& ctx = *im.ctx;
    im.deltaData = im.rc->readField("deltaf", startTime);
    im.Udata = im.rc->readField("Uf", startTime);
    // The film inlet conditions are fixed values the film sets (the files
    // keep their own types for writing).
    io::FieldData deltaRead = im.deltaData, URead = im.Udata;
    {
        const auto inletBC = [&](io::PatchFieldData& pd, label pi, const std::string& field) {
            using K = Impl::InletBC;
            const std::string w = "region " + im.region + ": patch " + pd.name + ": " + pd.type + ": ";
            Impl::InletBC b;
            if (field == "deltaf" && pd.type == "inclinedFilmNusseltHeight")
                b.kind = K::nusseltHeight;
            else if (field == "Uf" && pd.type == "inclinedFilmNusseltInletVelocity")
                b.kind = K::nusseltVelocity;
            else if (field == "Uf" && pd.type == "filmHeightInletVelocity")
                b.kind = K::heightVelocity;
            else
                return;
            const io::Dictionary& d = pd.dict;
            if (!pd.hasValue) io::refuse(field, w + "a value entry is required (OpenFOAM reads it)");
            if (b.kind == K::heightVelocity) {
                if (d.getOrDefault<std::string>("phi", "phi") != "phi")
                    io::refuse(field, w + "phi " + d.get<std::string>("phi") + " (the film flux phi is supported)");
                if (d.getOrDefault<std::string>("deltaf", "deltaf") != "deltaf")
                    io::refuse(field, w + "deltaf " + d.get<std::string>("deltaf") + " (deltaf is supported)");
                const std::string rn = d.getOrDefault<std::string>("rho", "rho");
                if (rn != "rho" && rn != "rhof")
                    io::refuse(field, w + "rho " + rn +
                                          " (rho, the primary density mapped onto the film, and rhof are supported)");
                b.rhoFilm = rn == "rhof";
            } else {
                if (d.getOrDefault<std::string>("filmRegion", "surfaceFilmProperties") != "surfaceFilmProperties")
                    io::refuse(field, w + "filmRegion " + d.get<std::string>("filmRegion") +
                                          " (the film model surfaceFilmProperties is supported)");
                b.GammaMean = fv::Function1<scalar>::New("GammaMean", d);
                b.a = fv::Function1<scalar>::New("a", d);
                b.omega = fv::Function1<scalar>::New("omega", d);
            }
            for (const io::Entry* e : d.entries()) e->markUsed();
            b.patch = pi;
            const Patch& p = im.patch(pi);
            const auto& geo = im.rmesh->hostGeometry();
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                b.cells.push_back(rpm.owner[static_cast<std::size_t>(f)]);
                b.Sf.push_back(geo.faceAreas[static_cast<std::size_t>(f)]);
                b.Cf.push_back(geo.faceCentres[static_cast<std::size_t>(f)]);
            }
            im.inletBCs.push_back(std::move(b));
            pd.type = "fixedValue";
        };
        for (std::size_t i = 0; i < deltaRead.patches.size(); ++i)
            inletBC(deltaRead.patches[i], static_cast<label>(i), "deltaf");
        for (std::size_t i = 0; i < URead.patches.size(); ++i) inletBC(URead.patches[i], static_cast<label>(i), "Uf");
    }
    im.delta = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, deltaRead));
    im.U = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, URead));
    const auto calc = [&](const std::string& n) {
        return std::make_unique<fv::volScalarField>(ctx, n, scalar(0), "calculated");
    };
    im.rho = std::make_unique<fv::volScalarField>(ctx, "rhof", scalar(0), "zeroGradient");
    im.mu = std::make_unique<fv::volScalarField>(ctx, "muf", scalar(0), "zeroGradient");
    im.sigma = std::make_unique<fv::volScalarField>(ctx, "sigmaf", scalar(0), "zeroGradient");
    im.alpha = std::make_unique<fv::volScalarField>(ctx, "alpha", scalar(0), "zeroGradient");
    im.deltaRho = calc("deltaf*rhof");
    im.pP = calc("p");
    im.rhoP = calc("rho");
    im.pp = calc("pp");
    im.pu = calc("pu");
    im.dRUA = calc("deltaf*rUA");
    im.Up = std::make_unique<fv::volVectorField>(ctx, "U", Vec3{}, "calculated");
    im.rhoGTan = std::make_unique<fv::volVectorField>(ctx, "rho*gTan", Vec3{}, "calculated");
    im.URho = std::make_unique<fv::volVectorField>(ctx, "Uf*rhof", Vec3{}, "calculated");
    im.contactForce = std::make_unique<fv::volVectorField>(ctx, "contactAngle:contactForce", Vec3{}, "calculated");
    im.phi = std::make_unique<fv::surfaceScalarField>(ctx, "phi", scalar(0));
    // The film's own registry: inletOutlet conditions of the film fields
    // switch on its phi.
    im.ctx->registry().add(*im.phi);
    im.rhoSp = calc("rhoSp");
    im.pSp = calc("pSp");
    im.USp = std::make_unique<fv::volVectorField>(ctx, "USp", Vec3{}, "calculated");
    im.vofPatchSince.assign(ctx.patches().size(), 0.0);
    im.vofPatchStored.assign(ctx.patches().size(), 0.0);
    // cloudMassTrans 0, cloudDiameterTrans -1 until the first step.
    im.cmt = Array<scalar>(ctx.nCells());
    im.cdt = Array<scalar>(ctx.nCells());
    fillKernel(ctx.nCells(), scalar(0), im.cmt.data());
    fillKernel(ctx.nCells(), scalar(-1), im.cdt.data());
    if (im.injecting()) {
        if (!im.availMass.size()) im.availMass = Array<scalar>(ctx.nCells());
        im.UsK.assign(static_cast<std::size_t>(im.nK()), Vec3{});
        for (const SurfaceFilm::Impl::InjModel& md : im.injModels)
            if (!md.dripping) {
                // curvatureSeparation's constructor: fvc::grad(nHat).
                fv::volVectorField nh(ctx, "nHat", Vec3{}, "zeroGradient");
                mem::copyBackendToBackend(nh.internal().data(), im.nHat.data(),
                                          static_cast<std::size_t>(ctx.nCells()) * sizeof(Vec3));
                mem::copyBackendToBackend(nh.boundary().data(), im.nHatB.data(),
                                          static_cast<std::size_t>(im.nb()) * sizeof(Vec3));
                im.gradNHat = fv::fvc::grad(nh, im.schemes->grad("grad(nHat)")).internal().toHost();
                break;
            }
    }
    {
        // addedMassTotal of a restart.
        const std::string f = im.rc->dataDir() + "/" + startTime + "/uniform/regionModels/" + im.region + "/" +
                              im.region + "OutputProperties";
        if (io::fileExists(f)) {
            const io::Dictionary op = io::readDictionary(f, im.rc->parseOptions());
            im.addedStored = op.getOrDefault<double>("addedMassTotal", 0.0);
            if (const io::Dictionary* pc = op.findDict("phaseChangeModel"))
                if (const io::Dictionary* sp = pc->findDict("standardPhaseChange"))
                    im.pcStored = sp->getOrDefault<double>("phaseChangeMass", 0.0);
            if (const io::Dictionary* tm = op.findDict("transferModel"))
                if (const io::Dictionary* v = tm->findDict("VoFPatchTransfer")) {
                    im.vofStored = v->getOrDefault<double>("transferredMass", 0.0);
                    if (v->found("patchTransferredMasses")) {
                        const std::vector<double> m = v->get<std::vector<double>>("patchTransferredMasses");
                        for (std::size_t i = 0; i < m.size() && i < im.vofPatchStored.size(); ++i)
                            im.vofPatchStored[i] = m[i];
                    }
                }
            if (const io::Dictionary* ij = op.findDict("injectionModel"))
                for (SurfaceFilm::Impl::InjModel& md : im.injModels)
                    if (const io::Dictionary* d = ij->findDict(md.name))
                        md.stored = d->getOrDefault<double>("injectedMass", 0.0);
            if (const io::Dictionary* il = op.findDict("injectionModelList")) {
                if (il->found("massInjected")) {
                    const std::vector<double> m = il->get<std::vector<double>>("massInjected");
                    for (std::size_t i = 0; i < std::min(m.size(), im.injStored.size()); ++i) im.injStored[i] = m[i];
                }
            }
            if (const io::Dictionary* tm = op.findDict("transferModelList")) {
                if (tm->found("massTransferred")) {
                    const std::vector<double> m = tm->get<std::vector<double>>("massTransferred");
                    for (std::size_t i = 0; i < std::min(m.size(), im.transferredStored.size()); ++i)
                        im.transferredStored[i] = m[i];
                }
            }
            markAllUsed(op);
        }
    }
    im.Uw = Array<Vec3>(ctx.nCells());
    fillKernel(ctx.nCells(), Vec3{}, im.Uw.data());
    im.U0 = Array<Vec3>(ctx.nCells());
    im.delta0 = Array<scalar>(ctx.nCells());
    im.dR0 = Array<scalar>(ctx.nCells());
    im.rhoB0 = Array<scalar>(ctx.nCells());
    im.USolver = linalg::makeSolver(fv::solverControls(io::solverDict(sol, "Uf")));
    if (im.thermo) {
        im.Tdata = im.rc->readField("Tf", startTime);
        std::vector<std::size_t> mappedTPatches;
        for (std::size_t i = 0; i < im.Tdata.patches.size(); ++i) {
            io::PatchFieldData& pd = im.Tdata.patches[i];
            if (pd.type != "mappedField" || !im.isCoupled(static_cast<label>(i))) continue;
            const std::string w = "region " + im.region + ": patch " + pd.name + ": mappedField: ";
            if (im.coupledP.size() > 1) io::refuse("Tf", w + "a film with more than one coupled patch");
            const io::Dictionary& d = pd.dict;
            if (!fields.wallT || d.getOrDefault<std::string>("sampleRegion", "") != fields.mappedRegion)
                io::refuse("Tf", w + "sampleRegion " + d.getOrDefault<std::string>("sampleRegion", "") +
                                     " (only the pyrolysis region of fireFoam is supported)");
            if (d.getOrDefault<std::string>("field", "Tf") != "T")
                io::refuse("Tf", w + "field " + d.getOrDefault<std::string>("field", "Tf") + " (T is supported)");
            if (d.getOrDefault<std::string>("sampleMode", "") != "nearestPatchFace")
                io::refuse("Tf", w + "sampleMode " + d.getOrDefault<std::string>("sampleMode", "") +
                                     " (nearestPatchFace is supported)");
            if (d.getOrDefault<bool>("setAverage", false)) io::refuse("Tf", w + "setAverage true is not supported");
            for (const io::Entry* e : d.entries()) e->markUsed();
            pd.type = "fixedValue";
            mappedTPatches.push_back(i);
            im.mappedT = true;
        }
        // inletOutlet (on the film's phi) for T is, as any mixed condition,
        // a fixed value for hs.
        std::vector<char> inletOutletT(im.Tdata.patches.size(), 0);
        for (std::size_t i = 0; i < im.Tdata.patches.size(); ++i)
            inletOutletT[i] = im.Tdata.patches[i].type == "inletOutlet";
        for (const io::PatchFieldData& pd : im.Tdata.patches)
            if (pd.type != "fixedValue" && pd.type != "zeroGradient" && pd.type != "empty" &&
                pd.type != "inletOutlet" && pd.type != "processor" && pd.type != "processorCyclic")
                io::refuse("Tf", "region " + im.region + ": patch " + pd.name + " of type " + pd.type +
                                     " (fixedValue, zeroGradient, inletOutlet and, on the wall, a mappedField of "
                                     "the pyrolysis region's T are supported for the film temperature)");
        im.T = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, im.Tdata));
        im.mappedTPatches = mappedTPatches;
        // hs: fixedValue where Tf fixes its value, Tf's type elsewhere.
        io::FieldData hd = im.Tdata;
        hd.name = "hf";
        for (std::size_t i = 0; i < hd.patches.size(); ++i)
            if (inletOutletT[i]) hd.patches[i].type = "fixedValue";
        im.hs = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, hd));
        im.Cp = std::make_unique<fv::volScalarField>(ctx, "Cp", scalar(0), "zeroGradient");
        im.kappa = std::make_unique<fv::volScalarField>(ctx, "kappa", scalar(0), "zeroGradient");
        im.TP = calc("T");
        im.Tw = Array<scalar>(ctx.nCells());
        mem::copyBackendToBackend(im.Tw.data(), im.T->internal().data(),
                                  static_cast<std::size_t>(ctx.nCells()) * sizeof(scalar));
        im.hsSpF = calc("hsSp");
        if (im.phaseChange) {
            im.muP = calc("thermo:mu");
            im.YvP = calc(fields.thermo->settings().species[static_cast<std::size_t>(im.vapId)]);
        }
        if (im.transfers()) {
            im.availMass = Array<scalar>(ctx.nCells());
            im.pmt = Array<scalar>(ctx.nCells());
            im.pet = Array<scalar>(ctx.nCells());
            im.zeroC = Array<scalar>(ctx.nCells());
            fillKernel(ctx.nCells(), scalar(0), im.pmt.data());
            fillKernel(ctx.nCells(), scalar(0), im.pet.data());
            fillKernel(ctx.nCells(), scalar(0), im.zeroC.data());
        }
        im.hsSolver = linalg::makeSolver(fv::solverControls(io::solverDict(sol, "hf")));
    }
    im.deltaSolver = linalg::makeSolver(fv::solverControls(io::solverDict(sol, "deltaf")));

    // Constructor: transferPrimaryRegionThermoFields, correctAlpha,
    // correctThermoFields, deltaRho == delta*rho, phi = flux(deltaRho*U).
    im.transfer(*fields.U, *im.Up);
    im.transfer(*fields.p, *im.pP);
    im.transfer(*fields.rho, *im.rhoP);
    if (im.thermo) im.transfer(*fields.T, *im.TP);
    if (im.phaseChange) im.transferPhaseChangeFields();
    im.updateAlpha();
    if (im.thermo) {
        im.thermoProps();
        // hs == hs(T), boundary values included (the fixed ones keep them).
        hsKernel(ctx.nCells(), im.Cp->internal().data(), im.T->internal().data(), im.hs->internal().data());
        hsKernel(im.nb(), im.Cp->boundary().data(), im.T->boundary().data(), im.hs->boundary().data());
        im.setFixedValues(*im.hs);
        const auto th = im.T->internal().toHost();
        im.Ts.assign(th.begin(), th.end());
    } else {
        im.setUniform(*im.rho, im.rho0);
        im.setUniform(*im.mu, im.mu0);
        im.setUniform(*im.sigma, im.sigma0);
    }
    productKernel(ctx.nCells(), im.delta->internal().data(), im.rho->internal().data(), im.deltaRho->internal().data());
    productKernel(im.nb(), im.delta->boundary().data(), im.rho->boundary().data(), im.deltaRho->boundary().data());
    {
        fv::volVectorField dRU(ctx, "deltaRho*U", Vec3{}, "calculated");
        const scalar* dr = im.deltaRho->internal().data();
        const scalar* drb = im.deltaRho->boundary().data();
        const Vec3* u = im.U->internal().data();
        const Vec3* ub = im.U->boundary().data();
        Vec3* o = dRU.internal().data();
        Vec3* ob = dRU.boundary().data();
        scaleVectorKernel(ctx.nCells(), dr, u, o);
        scaleVectorKernel(im.nb(), drb, ub, ob);
        *im.phi = fv::fvc::flux(dRU);
        im.phi->setName("phi");
        // phi0 is READ_IF_PRESENT: a restart takes the written flux.
        if (im.rc->hasField("phi", startTime)) {
            *im.phi = makeSurfaceField(ctx, im.rc->readField("phi", startTime));
            im.phi->setName("phi");
        }
    }
    if (im.thermo) im.updateMu();
    {
        // Tsf/Usf for primary mapped conditions sampling the film.
        const label nIn = ctx.nInternalFaces();
        const std::vector<Vec3> ub = im.U->boundary().toHost();
        std::vector<scalar> tb;
        if (im.thermo) tb = im.T->boundary().toHost();
        for (const label f : im.cFace) {
            const auto b = static_cast<std::size_t>(f - nIn);
            im.UsInitK.push_back(ub[b]);
            if (im.thermo) im.TsInitK.push_back(static_cast<double>(tb[b]));
        }
        Impl* ip = impl_.get();
        const std::string region = im.region;
        pctx.registry().setRegionPatchValues(
            [ip, region](label patchi, const std::string& r, const std::string& field) -> const void* {
                return r == region ? ip->regionPatchValues(patchi, field) : nullptr;
            });
        im.refreshParPatchValues();
    }
    mem::synchronize();
}

double SurfaceFilm::courantNumber(double deltaT) {
    Impl& im = *impl_;
    const fv::FvContext& ctx = *im.ctx;
    double co = 0;
    if (ctx.nInternalFaces() > 0) {
        Array<scalar> sum(ctx.nCells());
        sumMagPhiKernel(im.view(), im.phi->values().data(), sum.data());
        Array<scalar> c(ctx.nCells());
        courantKernel(im.view(), im.deltaCoLimit, sum.data(), im.deltaRho->internal().data(),
                      im.delta->internal().data(), im.alpha->internal().data(), im.magSfC.data(), c.data());
        const scalar* cp = c.data();
        // max from 0 (as std::max over the cells: NaN cells are skipped)
        co = parallel_max(ctx.nCells(), VELA_LAMBDA(label i) { return static_cast<double>(cp[i]); }, 0.0);
        co *= 0.5 * deltaT;
    }
    co = gMax(co);
    im.log << "Film max Courant number: " << fmt(co, im.precision) << "\n";
    return co;
}

label SurfaceFilm::primaryPatch() const { return impl_->primPatch; }
const std::vector<label>& SurfaceFilm::primaryPatches() const { return impl_->primP; }

const std::string& SurfaceFilm::regionName() const { return impl_->region; }
const PolyMesh& SurfaceFilm::regionPolyMesh() const { return *impl_->rpoly; }
const fv::FvContext& SurfaceFilm::regionContext() const { return *impl_->ctx; }
const fv::FvSchemes& SurfaceFilm::regionSchemes() const { return *impl_->schemes; }

const fv::volScalarField* SurfaceFilm::findScalarField(const std::string& name) const {
    const Impl& im = *impl_;
    for (const auto* f :
         {&im.delta, &im.alpha, &im.rho, &im.mu, &im.sigma, &im.T, &im.hs, &im.Cp, &im.kappa, &im.magSfField})
        if (*f && (*f)->name() == name) return f->get();
    return nullptr;
}

const fv::volVectorField* SurfaceFilm::findVectorField(const std::string& name) const {
    const Impl& im = *impl_;
    if (im.U && im.U->name() == name) return im.U.get();
    return nullptr;
}

void SurfaceFilm::addSources(label primaryFace, double mass, const Vec3& momentum, double pressure, double energy) {
    Impl& im = *impl_;
    label j = -1;
    for (std::size_t s = 0; s < im.primP.size() && j < 0; ++s) {
        const Patch& pp = im.pctx.patches()[static_cast<std::size_t>(im.primP[s])];
        if (primaryFace >= pp.start && primaryFace < pp.start + pp.size) j = im.jOff[s] + primaryFace - pp.start;
    }
    if (j < 0 || (!im.link.par && im.link.kOfJ[static_cast<std::size_t>(j)] < 0))
        throw std::runtime_error("surface film: face " + std::to_string(primaryFace) + " is not a film face");
    const auto k = static_cast<std::size_t>(j);
    im.rhoSpH[k] -= mass;
    im.USpH[3 * k] -= static_cast<double>(momentum.x);
    im.USpH[3 * k + 1] -= static_cast<double>(momentum.y);
    im.USpH[3 * k + 2] -= static_cast<double>(momentum.z);
    im.pSpH[k] -= pressure;
    if (im.thermo) im.hsSpH[k] -= energy;
    im.addedSince += mass;
}

bool SurfaceFilm::phaseChange() const { return impl_->phaseChange; }

bool SurfaceFilm::transfersMass() const { return impl_->transfers(); }

label SurfaceFilm::vapourSpecie() const { return impl_->vapId; }

void SurfaceFilm::addPrimarySources(double deltaT, std::vector<double>& srho, std::vector<double>& sh) const {
    const Impl& im = *impl_;
    if (!im.transfers()) return;
    // primaryMassTrans and primaryEnergyTrans on the coupled patch (their
    // face cells' values), in the primary patch's face order.
    const label npc = im.pctx.nCells();
    Array<scalar> Vd(npc);
    mem::copyBackendToBackend(Vd.data(), im.pctx.mesh().view().V, static_cast<std::size_t>(npc) * sizeof(scalar));
    const std::vector<scalar> V = Vd.toHost();
    const std::vector<scalar> m = im.pmt.toHost();
    const std::vector<scalar> e = im.pet.toHost();
    std::vector<scalar> mk(im.cFace.size()), ek(im.cFace.size());
    for (label k = 0; k < im.nK(); ++k) {
        const auto fc =
            static_cast<std::size_t>(im.hOwner[static_cast<std::size_t>(im.cFace[static_cast<std::size_t>(k)])]);
        mk[static_cast<std::size_t>(k)] = m[fc];
        ek[static_cast<std::size_t>(k)] = e[fc];
    }
    const std::vector<scalar> mj = im.link.primFromFilm(mk, scalar(0));
    const std::vector<scalar> ej = im.link.primFromFilm(ek, scalar(0));
    for (label j = 0; j < im.link.nJ; ++j) {
        if (!im.link.par && im.link.kOfJ[static_cast<std::size_t>(j)] < 0) continue;
        const auto c = static_cast<std::size_t>(im.primOwnerJ[static_cast<std::size_t>(j)]);
        srho[c] += static_cast<double>(mj[static_cast<std::size_t>(j)]) / (static_cast<double>(V[c]) * deltaT);
        sh[c] += static_cast<double>(ej[static_cast<std::size_t>(j)]) / (static_cast<double>(V[c]) * deltaT);
    }
}

std::vector<scalar> SurfaceFilm::primaryPatchMassTransfer() const {
    const Impl& im = *impl_;
    if (!im.transfers()) return std::vector<scalar>(static_cast<std::size_t>(im.link.nJ), scalar(0));
    const std::vector<scalar> m = im.pmt.toHost();
    std::vector<scalar> mk(im.cFace.size());
    for (std::size_t k = 0; k < im.cFace.size(); ++k)
        mk[k] = m[static_cast<std::size_t>(im.hOwner[static_cast<std::size_t>(im.cFace[k])])];
    return im.link.primFromFilm(mk, scalar(0));
}

bool SurfaceFilm::primarySourcesDevice(double deltaT, Array<scalar>& srho, Array<scalar>& sh,
                                       Array<scalar>& wallMass) const {
    Impl& im = *impl_;
    if (im.link.par) return false;
    const label npc = im.pctx.nCells(), nb = im.pctx.nBoundaryFaces();
    const label nJ = im.link.nJ;
    if (im.nPc < 0) {
        // Built once: per j its film cell, per primary cell its faces j.
        std::vector<label> fcJ(static_cast<std::size_t>(nJ), -1);
        std::map<label, std::vector<label>> byCell;
        for (label j = 0; j < nJ; ++j) {
            const label k = im.link.kOfJ[static_cast<std::size_t>(j)];
            if (k < 0) continue;
            fcJ[static_cast<std::size_t>(j)] =
                im.hOwner[static_cast<std::size_t>(im.cFace[static_cast<std::size_t>(k)])];
            byCell[im.primOwnerJ[static_cast<std::size_t>(j)]].push_back(j);
        }
        std::vector<label> cells, off{0}, fc;
        for (const auto& [c, js] : byCell) {
            cells.push_back(c);
            for (const label j : js) fc.push_back(fcJ[static_cast<std::size_t>(j)]);
            off.push_back(static_cast<label>(fc.size()));
        }
        im.nPc = static_cast<label>(cells.size());
        im.pcCellsD.assign(cells);
        im.pcOffD.assign(off);
        im.pcFilmCellD.assign(fc);
        if (im.primFaceJD.size() != nJ) im.primFaceJD.assign(im.primFaceJ);
    }
    if (srho.size() != npc) srho.assign(std::vector<scalar>(static_cast<std::size_t>(npc), scalar(0)));
    if (sh.size() != npc) sh.assign(std::vector<scalar>(static_cast<std::size_t>(npc), scalar(0)));
    if (wallMass.size() != nb) wallMass.assign(std::vector<scalar>(static_cast<std::size_t>(nb), scalar(0)));
    const bool tr = im.transfers();
    if (tr)
        primaryCellSourcesKernel(im.nPc, im.pcCellsD.data(), im.pcOffD.data(), im.pcFilmCellD.data(),
                                 im.pctx.mesh().view().V, deltaT, im.pmt.data(), im.pet.data(), srho.data(), sh.data());
    if (tr)
        primaryWallMassKernel(nJ, im.pctx.nInternalFaces(), im.primFaceJD.data(), im.filmCellOfJ(), im.pmt.data(),
                              wallMass.data());
    return true;
}

bool SurfaceFilm::thermal() const { return impl_->thermo; }

SurfaceFilm::WallData SurfaceFilm::wallData() const {
    const Impl& im = *impl_;
    if (!im.thermo) throw std::runtime_error("surface film " + im.region + ": the wall data need thermoSingleLayer");
    const std::vector<scalar> d = primaryPatchDelta();
    WallData w;
    w.delta.assign(d.begin(), d.end());
    w.htcw.assign(static_cast<std::size_t>(im.link.nJ), static_cast<double>(im.hW));
    std::vector<double> tk(im.cFace.size());
    for (std::size_t k = 0; k < im.cFace.size(); ++k)
        tk[k] = im.Ts[static_cast<std::size_t>(im.hOwner[static_cast<std::size_t>(im.cFace[k])])];
    w.Ts = im.link.primFromFilm(tk, 0.0);
    return w;
}

std::vector<double> SurfaceFilm::primaryPatchAlpha() const {
    const Impl& im = *impl_;
    const Patch& cp = im.patch(im.coupled);
    const Patch& pp = im.pctx.patches()[static_cast<std::size_t>(im.primPatch)];
    const std::vector<scalar> ab = im.alpha->boundary().toHost();
    const std::vector<label> pf = im.primFace.toHost();
    std::vector<double> out(static_cast<std::size_t>(pp.size), 0.0);
    for (label k = 0; k < cp.size; ++k)
        out[static_cast<std::size_t>(pf[static_cast<std::size_t>(k)] - pp.start)] =
            ab[static_cast<std::size_t>(cp.start + k - im.ctx->nInternalFaces())];
    return out;
}

std::vector<double> SurfaceFilm::primaryPatchUs() const {
    const Impl& im = *impl_;
    const Patch& cp = im.patch(im.coupled);
    const Patch& pp = im.pctx.patches()[static_cast<std::size_t>(im.primPatch)];
    const std::vector<Vec3> u = im.U->internal().toHost();
    const std::vector<label> pf = im.primFace.toHost();
    const std::vector<label>& own = im.hOwner;
    const scalar s2 = static_cast<scalar>(std::sqrt(2.0));
    std::vector<double> out(3 * static_cast<std::size_t>(pp.size), 0.0);
    for (label k = 0; k < cp.size; ++k) {
        const Vec3 us = s2 * u[static_cast<std::size_t>(own[static_cast<std::size_t>(cp.start + k)])];
        const std::size_t j = static_cast<std::size_t>(pf[static_cast<std::size_t>(k)] - pp.start);
        out[3 * j] = us.x;
        out[3 * j + 1] = us.y;
        out[3 * j + 2] = us.z;
    }
    return out;
}

std::vector<scalar> SurfaceFilm::primaryPatchDelta() const {
    const Impl& im = *impl_;
    const std::vector<scalar> db = im.delta->boundary().toHost();
    std::vector<scalar> dk(im.cFace.size());
    for (std::size_t k = 0; k < im.cFace.size(); ++k)
        dk[k] = db[static_cast<std::size_t>(im.cFace[k] - im.ctx->nInternalFaces())];
    return im.link.primFromFilm(dk, scalar(0));
}

bool SurfaceFilm::injection() const { return impl_->injecting(); }

SurfaceFilm::Ejection SurfaceFilm::primaryPatchEjection() const {
    const Impl& im = *impl_;
    if (!im.thermo)
        throw std::runtime_error(
            "surface film: the cloud's film injection needs the film temperature (Ts), "
            "not available for kinematicSingleLayer");
    const std::vector<scalar> m = im.cmt.toHost(), d = im.cdt.toHost();
    const std::vector<scalar> rb = im.rho->boundary().toHost(), cb = im.Cp->boundary().toHost();
    const std::vector<scalar> T = im.T->internal().toHost();
    // Per coupled film face k, then onto the primary faces j (through the
    // processors in decomposed runs).
    const std::size_t nk = static_cast<std::size_t>(im.nK());
    std::vector<double> mk(nk), dk(nk), rk(nk), tk(nk), ck(nk);
    std::vector<Vec3> uk(nk);
    const label nIn = im.ctx->nInternalFaces();
    for (std::size_t k = 0; k < nk; ++k) {
        const label f = im.cFace[k];
        const auto c = static_cast<std::size_t>(im.hOwner[static_cast<std::size_t>(f)]);
        const auto b = static_cast<std::size_t>(f - nIn);
        mk[k] = double(m[c]);
        dk[k] = double(d[c]);
        uk[k] = im.UsK.empty() ? Vec3{} : im.UsK[k];
        rk[k] = double(rb[b]);
        tk[k] = double(im.Ts.empty() ? T[c] : scalar(im.Ts[c]));
        ck[k] = double(cb[b]);
    }
    Ejection e;
    e.mass = im.link.primFromFilm(mk, 0.0);
    e.diameter = im.link.primFromFilm(dk, 0.0);
    e.rho = im.link.primFromFilm(rk, 0.0);
    e.T = im.link.primFromFilm(tk, 0.0);
    e.Cp = im.link.primFromFilm(ck, 0.0);
    e.U = im.link.primFromFilm(uk, Vec3{});
    return e;
}

void SurfaceFilm::evolve(double deltaT, bool writeTime) {
    Impl& im = *impl_;
    const fv::FvContext& ctx = *im.ctx;
    const label nc = ctx.nCells();
    const label nb = im.nb();
    const label nf = ctx.nFaces();
    const FvMeshView m = im.view();
    const scalar rDt = static_cast<scalar>(1.0 / deltaT);
    const double t = im.pctx.registry().time();
    im.log << "\nEvolving " << im.model << " for region " << im.region << "\n";
    im.evolved = true;
    // Old-time levels: the values at the start of the step.
    mem::copyBackendToBackend(im.U0.data(), im.U->internal().data(), static_cast<std::size_t>(nc) * sizeof(Vec3));
    mem::copyBackendToBackend(im.delta0.data(), im.delta->internal().data(),
                              static_cast<std::size_t>(nc) * sizeof(scalar));
    mem::copyBackendToBackend(im.dR0.data(), im.deltaRho->internal().data(),
                              static_cast<std::size_t>(nc) * sizeof(scalar));
    mem::copyBackendToBackend(im.rhoB0.data(), im.rho->internal().data(),
                              static_cast<std::size_t>(nc) * sizeof(scalar));

    // preEvolveRegion.
    im.transfer(*im.prim.U, *im.Up);
    im.captureStaleGhosts(*im.pP, im.pPStale);
    im.transfer(*im.prim.p, *im.pP);
    im.transfer(*im.prim.rho, *im.rhoP);
    if (im.thermo) {
        im.transfer(*im.prim.T, *im.TP);
        if (im.phaseChange) im.transferPhaseChangeFields();
        im.thermoProps();
    } else {
        im.setUniform(*im.rho, im.rho0);
        im.setUniform(*im.mu, im.mu0);
        im.setUniform(*im.sigma, im.sigma0);
    }
    im.transferSources(deltaT);
    if (writeTime) {
        im.addedStored += gSum(im.addedSince);
        im.addedSince = 0;
    }
    im.updateSurfaceVelocities();
    im.updateAlpha();
    if (im.transfers() || im.injecting()) {
        // availableMass = mass() = deltaRho magSf; cloudMassTrans,
        // cloudDiameterTrans, primaryMassTrans and primaryEnergyTrans = 0.
        productKernel(nc, im.deltaRho->internal().data(), im.magSfC.data(), im.availMass.data());
        fillKernel(nc, scalar(0), im.cmt.data());
        fillKernel(nc, scalar(0), im.cdt.data());
    }
    if (im.transfers()) {
        fillKernel(nc, scalar(0), im.pmt.data());
        fillKernel(nc, scalar(0), im.pet.data());
    }

    // evolveRegion (thermoSingleLayer: continuity before and after the
    // submodels; kinematicSingleLayer: the submodels, then continuity).
    if (!im.thermo && im.injecting()) {
        // updateSubmodels: injection, transfer (the transfer list sums the
        // injected mass too), rhoSp += cloudMassTrans/magSf/dt.
        im.correctInjection(writeTime);
        im.addPerCoupledCells(im.cmt, im.transferredSince);
        cloudSourcesKinematicKernel(m, nc, nb, static_cast<scalar>(deltaT), im.magSfC.data(), im.cmt.data(),
                                    im.rhoSp->internal().data(), im.rhoSp->boundary().data());
    }
    im.solveContinuity(rDt);
    if (im.thermo) im.correctHtc();
    if (im.thermo && im.injecting()) im.correctInjection(writeTime);
    if (im.phaseChange) im.correctPhaseChange(deltaT, rDt, writeTime);
    if (im.transfers())
        im.correctTransfer(rDt, writeTime);
    else if (im.thermo && im.injecting())
        cloudSourcesThermoKernel(m, nc, nb, rDt, im.magSfC.data(), im.cmt.data(), im.hs->internal().data(),
                                 im.rhoSp->internal().data(), im.hsSpF->internal().data(), im.rhoSp->boundary().data());
    if (im.thermo) im.solveContinuity(rDt);
    gravityKernel(nc, im.g, im.rho->internal().data(), im.nHat.data(), im.pp->internal().data(),
                  im.rhoGTan->internal().data());
    gravityKernel(nb, im.g, im.rho->boundary().data(), im.nHatB.data(), im.pp->boundary().data(),
                  im.rhoGTan->boundary().data());
    const fv::SnGradScheme snP = im.schemes->snGrad("snGrad(p)");
    const fv::SnGradScheme snD = im.schemes->snGrad("snGrad(deltaf)");
    for (label oCorr = 1; oCorr <= im.nOuterCorr; ++oCorr) {
        {
            // fvc::laplacian(sigma, delta) = div(sigma_f snGrad(delta) magSf)
            // (OpenFOAM's order of the face products).
            const fv::surfaceScalarField sf = fv::fvc::interpolate(*im.sigma);
            fv::surfaceScalarField sn =
                fv::fvc::snGrad(*im.delta, im.schemes->laplacian("laplacian(sigmaf,deltaf)").snGrad);
            laplacianFluxKernel(nf, sf.values().data(), m.magSf, sn.values().data());
            const fv::volScalarField lap = fv::fvc::div(sn);
            puKernel(m, nb, im.pP->internal().data(), im.pP->boundary().data(), im.pSp->internal().data(),
                     im.pSp->boundary().data(), lap.internal().data(), im.pu->internal().data(),
                     im.pu->boundary().data());
            if (const label npg = ctx.nProcessorGhosts(); npg > 0) {
                // pu on the processor patches (see pPStale).
                lap.updateGhosts();
                const std::vector<scalar> lv = lap.internal().toHost();
                const auto b = static_cast<std::size_t>(nc + ctx.processorGhostOffset());
                std::vector<scalar> g(static_cast<std::size_t>(npg));
                for (std::size_t k = 0; k < g.size(); ++k) {
                    const scalar pPk = im.pPStale.empty() ? scalar(0) : im.pPStale[k];
                    const scalar pSk = im.pSpStale.empty() ? scalar(0) : im.pSpStale[k];
                    g[k] = (pPk - pSk) - lv[b + k];
                }
                if (ctx.ghostsPinned(im.pu->internal().data())) ctx.unpinGhosts(im.pu->internal().data());
                ctx.pinGhosts(im.pu->internal().data(), ctx.processorGhostOffset(), g);
            }
        }
        // solveMomentum.
        im.contactForceValues();
        Array<Vec3> gradSigma(nc);
        if (im.thermocapillary) {
            const fv::volVectorField gs = fv::fvc::grad(*im.sigma, im.schemes->grad("grad(sigmaf)"));
            mem::copyBackendToBackend(gradSigma.data(), gs.internal().data(),
                                      static_cast<std::size_t>(nc) * sizeof(Vec3));
        } else {
            fillKernel(nc, Vec3{}, gradSigma.data());
        }
        // The momentum matrix updates the velocity conditions.
        im.updateInletU(t);
        im.inletUUpdated = true;
        fv::fvVectorMatrix UEqn = fv::fvm::div(*im.phi, *im.U, im.schemes->div("div(phi,Uf)"));
        {
            MomentumTerms t;
            t.rDt = rDt;
            t.Cf = im.Cf;
            t.dR = im.deltaRho->internal().data();
            t.dR0 = im.dR0.data();
            t.rhoP = im.rhoP->internal().data();
            t.mu = im.mu->internal().data();
            t.delta = im.delta->internal().data();
            t.alpha = im.alpha->internal().data();
            t.U = im.U->internal().data();
            t.U0 = im.U0.data();
            t.Up = im.Up->internal().data();
            t.Uw = im.Uw.data();
            t.gradSigma = gradSigma.data();
            t.contact = im.contactForce->internal().data();
            t.rhoSp = im.rhoSp->internal().data();
            t.USp = im.USp->internal().data();
            momentumKernel(m, t, UEqn.ldu().diag().data(), UEqn.source().data());
        }
        const double a = fv::relaxFactor(im.rc->fvSolution(), "equations", im.U->name(), false);
        if (a > 0) UEqn.relax(static_cast<scalar>(a));
        if (im.momentumPredictor) {
            const fv::surfaceScalarField df = fv::fvc::interpolate(*im.delta);
            const fv::surfaceScalarField ppf = fv::fvc::interpolate(*im.pp);
            const fv::surfaceScalarField snPu = fv::fvc::snGrad(*im.pu, snP);
            const fv::surfaceScalarField snPp = fv::fvc::snGrad(*im.pp, snP);
            const fv::surfaceScalarField snDelta = fv::fvc::snGrad(*im.delta, snD);
            const fv::surfaceScalarField fG = fv::fvc::flux(*im.rhoGTan);
            fv::surfaceScalarField rec(ctx, "rec");
            phiAddKernel(nf, m.magSf, snPu.values().data(), snPp.values().data(), df.values().data(),
                         snDelta.values().data(), ppf.values().data(), fG.values().data(), nullptr,
                         rec.values().data());
            const fv::volVectorField R = fv::fvc::reconstruct(rec);
            for (const auto& perf : UEqn.solve(*im.USolver, R.internal())) im.log << perf.str(im.precision) << "\n";
            projectKernel(nc, im.nHat.data(), im.U->internal().data());
            im.U->correctBoundaryConditions();
            im.correctInletU(t);
        }
        if (im.thermo) im.solveEnergy(rDt);
        for (label corr = 1; corr <= im.nCorr; ++corr) {
            // solveThickness.
            const Array<scalar> A = UEqn.A();
            const Array<Vec3> H = UEqn.H();
            Array<scalar> rUA(nc);
            rUAHKernel(nc, A.data(), H.data(), rUA.data(), im.U->internal().data());
            {
                Array<Vec3> fc(nb);
                allFaceCellsKernel(m, nb, im.U->internal().data(), fc.data());
                for (label i = 0; i < im.U->nPatches(); ++i) {
                    const fv::PatchField<Vec3>& pf = im.U->patchField(i);
                    if (pf.assignable()) pf.assign(fc.data(), im.U->boundary().data());
                }
                im.assignInletU();
            }
            deltaRUAKernel(m, nb, im.delta->internal().data(), im.delta->boundary().data(), rUA.data(),
                           im.dRUA->internal().data(), im.dRUA->boundary().data());
            const fv::surfaceScalarField dRUAf = fv::fvc::interpolate(*im.dRUA);
            const fv::surfaceScalarField rhof = fv::fvc::interpolate(*im.rho);
            const fv::surfaceScalarField df = fv::fvc::interpolate(*im.delta);
            const fv::surfaceScalarField ppf = fv::fvc::interpolate(*im.pp);
            const fv::surfaceScalarField snPu = fv::fvc::snGrad(*im.pu, snP);
            const fv::surfaceScalarField snPp = fv::fvc::snGrad(*im.pp, snP);
            const fv::surfaceScalarField fG = fv::fvc::flux(*im.rhoGTan);
            fv::surfaceScalarField phiAdd(ctx, "phiAdd");
            phiAddKernel(nf, m.magSf, snPu.values().data(), snPp.values().data(), df.values().data(), nullptr,
                         ppf.values().data(), fG.values().data(), phiAdd.values().data(), nullptr);
            const auto zeroCP = [&](scalar* v) {
                for (std::size_t s = 0; s < im.coupledP.size(); ++s) {
                    zeroFacesKernel(im.patch(im.coupledP[s]).start, im.patch(im.coupledP[s]).size, v);
                    if (im.passiveP[s] >= 0)
                        zeroFacesKernel(im.patch(im.passiveP[s]).start, im.patch(im.passiveP[s]).size, v);
                }
            };
            zeroCP(phiAdd.values().data());
            uRhoKernel(nc, im.U->internal().data(), im.rho->internal().data(), im.URho->internal().data());
            uRhoKernel(nb, im.U->boundary().data(), im.rho->boundary().data(), im.URho->boundary().data());
            const fv::surfaceScalarField fUR = fv::fvc::flux(*im.URho);
            fv::surfaceScalarField phid(ctx, "phid"), ddr(ctx, "deltaCoeff");
            phidKernel(nf, fUR.values().data(), dRUAf.values().data(), phiAdd.values().data(), rhof.values().data(),
                       df.values().data(), ppf.values().data(), phid.values().data(), ddr.values().data());
            zeroCP(phid.values().data());
            for (label nonOrth = 0; nonOrth <= im.nNonOrthCorr; ++nonOrth) {
                im.updateInletDelta(t);
                fv::fvScalarMatrix deltaEqn = fv::fvm::div(phid, *im.delta, im.schemes->div("div(phid,deltaf)"));
                thicknessDdtKernel(m, rDt, im.rho->internal().data(), im.rhoB0.data(), im.delta0.data(),
                                   deltaEqn.ldu().diag().data(), deltaEqn.source().data());
                deltaEqn -= fv::fvm::laplacian(ddr, *im.delta, im.schemes->laplacian("laplacian(deltaCoeff,deltaf)"));
                massSourceKernel(m, im.rhoSp->internal().data(), deltaEqn.source().data());
                for (const auto& perf : deltaEqn.solve(*im.deltaSolver)) im.log << perf.str(im.precision) << "\n";
                if (nonOrth == im.nNonOrthCorr) {
                    const fv::surfaceScalarField snDelta = fv::fvc::snGrad(*im.delta, snD);
                    phiAddCorrectionKernel(nf, ppf.values().data(), snDelta.values().data(), m.magSf,
                                           phiAdd.values().data());
                    *im.phi = deltaEqn.flux();
                    im.phi->setName("phi");
                }
            }
            clipKernel(nc, im.delta->internal().data());
            clipKernel(nb, im.delta->boundary().data());
            {
                fv::surfaceScalarField r(ctx, "deltarUAf*phiAdd");
                productKernel(nf, dRUAf.values().data(), phiAdd.values().data(), r.values().data());
                const fv::volVectorField R = fv::fvc::reconstruct(r);
                subtractKernel(nc, R.internal().data(), im.U->internal().data());
            }
            projectKernel(nc, im.nHat.data(), im.U->internal().data());
            im.U->correctBoundaryConditions();
            im.correctInletU(t);
            im.updateSurfaceVelocities();
            // continuityCheck.
            im.solveContinuity(rDt);
        }
    }
    productKernel(nc, im.delta->internal().data(), im.rho->internal().data(), im.deltaRho->internal().data());
    productKernel(nb, im.delta->boundary().data(), im.rho->boundary().data(), im.deltaRho->boundary().data());
    if (im.thermo) {
        // T == T(hs), boundary values included.
        tFromHsKernel(nc, im.Tmin, im.Tmax, im.hs->internal().data(), im.Cp->internal().data(),
                      im.T->internal().data());
        tFromHsKernel(nb, im.Tmin, im.Tmax, im.hs->boundary().data(), im.Cp->boundary().data(),
                      im.T->boundary().data());
        im.setFixedValues(*im.T);
    }

    // info().
    {
        const std::vector<scalar> dR = im.deltaRho->internal().toHost();
        const std::vector<scalar> ms = im.magSfC.toHost();
        const std::vector<Vec3> u = im.U->internal().toHost();
        const std::vector<scalar> d = im.delta->internal().toHost();
        const std::vector<scalar> al = im.alpha->internal().toHost();
        double mass = 0, cov = 0, area = 0;
        double umin = 1e300, umax = -1e300, dmin = 1e300, dmax = -1e300;
        for (std::size_t c = 0; c < static_cast<std::size_t>(nc); ++c) {
            mass += static_cast<double>(dR[c] * ms[c]);
            cov += static_cast<double>(al[c] * ms[c]);
            area += static_cast<double>(ms[c]);
            const double mu = static_cast<double>(mag(u[c]));
            umin = std::min(umin, mu);
            umax = std::max(umax, mu);
            dmin = std::min(dmin, static_cast<double>(d[c]));
            dmax = std::max(dmax, static_cast<double>(d[c]));
        }
        mass = gSum(mass);
        cov = gSum(cov);
        area = gSum(area);
        umin = gMin(umin);
        umax = gMax(umax);
        dmin = gMin(dmin);
        dmax = gMax(dmax);
        // Decomposed: the totals since the last write are summed over the
        // processors (the written totals are global already).
        const double added = gSum(im.addedSince), vofS = gSum(im.vofSince);
        std::vector<double> trS = im.transferredSince;
        for (double& v : trS) v = gSum(v);
        const int p = im.precision;
        double injTotal = 0;
        for (const SurfaceFilm::Impl::InjModel& md : im.injModels) injTotal += md.stored + md.since;
        im.log << "\nSurface film: " << im.model << "\n"
               << "    added mass         = " << fmt(im.addedStored + added, p) << "\n"
               << "    current mass       = " << fmt(mass, p) << "\n"
               << "    min/max(mag(U))    = " << fmt(umin, p) << ", " << fmt(umax, p) << "\n"
               << "    min/max(delta)     = " << fmt(dmin, p) << ", " << fmt(dmax, p) << "\n"
               << "    coverage           = " << fmt(cov / area, p) << "\n"
               << "    injected mass      = " << fmt(injTotal, p) << "\n";
        for (std::size_t s = 0; s < im.coupledP.size(); ++s)
            im.log << "      - patch: " << im.patch(im.coupledP[s]).name << ": "
                   << fmt(im.injStored[s] + im.injSince[s], p) << "\n";
        im.log << "    transferred mass      = " << fmt(im.vofStored + vofS, p) << "\n";
        for (std::size_t i = 0; i < im.vofPatchStored.size(); ++i) {
            const double v = im.vofPatchStored[i] + im.vofPatchSince[i];
            if (std::abs(v) > 1e-300)
                im.log << "        from patch " << im.patch(static_cast<label>(i)).name << " = " << fmt(v, p) << "\n";
        }
        for (std::size_t s = 0; s < im.coupledP.size(); ++s)
            im.log << "      - patch: " << im.patch(im.coupledP[s]).name << ": "
                   << fmt(im.transferredStored[s] + trS[s], p) << "\n";
        if (writeTime)
            for (std::size_t s = 0; s < im.coupledP.size(); ++s) {
                im.transferredStored[s] += trS[s];
                im.transferredSince[s] = 0;
                im.injStored[s] = stored(im.injSince[s] + im.injStored[s], im.precision);
                im.injSince[s] = 0;
            }
        if (im.thermo) {
            const std::vector<scalar> t = im.T->internal().toHost();
            double tmin = 1e300, tmax = -1e300, tsum = 0;
            for (std::size_t c = 0; c < static_cast<std::size_t>(nc); ++c) {
                const scalar v = t[c];
                tmin = std::min(tmin, static_cast<double>(v));
                tmax = std::max(tmax, static_cast<double>(v));
                tsum += static_cast<double>(v);
            }
            tmin = gMin(tmin);
            tmax = gMax(tmax);
            tsum = gSum(tsum);
            const double ncells = gSum(static_cast<double>(nc));
            im.log << "    min/mean/max(T)    = " << fmt(tmin, p) << ", " << fmt(tsum / ncells, p) << ", "
                   << fmt(tmax, p) << "\n"
                   << "    mass phase change  = " << fmt(im.pcStored + gSum(im.pcSince), p) << "\n"
                   << "    vapourisation rate = " << fmt(gSum(im.pcLatest) / deltaT, p) << "\n";
        }
        im.log << "\n";
    }
    // postEvolveRegion: resetPrimaryRegionSourceTerms.
    im.resetSources();
    im.refreshParPatchValues();
    mem::synchronize();
}

void SurfaceFilm::write(double time, long long timeIndex, double deltaT) {
    Impl& im = *impl_;
    const io::FieldData Ud = toFieldData(*im.U, im.Udata);
    const io::FieldData dd = toFieldData(*im.delta, im.deltaData);
    const io::FieldData ad = toFieldData(*im.alpha, io::DimensionSet{}, "zeroGradient");
    const io::FieldData rd = toFieldData(*im.rho, dimensions(1, -3, 0), "zeroGradient");
    io::DimensionSet muDims = dimensions(1, -1, -1);
    const io::FieldData md = toFieldData(*im.mu, muDims, "zeroGradient");
    const io::FieldData sd = toFieldData(*im.sigma, dimensions(1, 0, -2), "zeroGradient");
    const io::FieldData cd = toFieldData(*im.contactForce, dimensions(1, -1, -2), "calculated");
    const io::FieldData pd = toFieldData(*im.phi, dimensions(1, 1, -1));
    std::vector<const io::FieldData*> out{&Ud, &dd, &ad, &rd, &md, &sd, &pd};
    // contactAngle:contactForce exists only with a contact angle force.
    if (im.contactAngle) out.push_back(&cd);
    io::FieldData Td, Cpd, kd;
    if (im.thermo) {
        Td = toFieldData(*im.T, im.Tdata);
        // The wall's mappedField is written back as such (a fixedValue would
        // freeze the wall temperature of a restart).
        for (std::size_t i : im.mappedTPatches) Td.patches[i].type = "mappedField";
        io::DimensionSet cpDims = dimensions(0, 2, -2), kDims = dimensions(1, 1, -3);
        cpDims.exponents[3] = -1;
        kDims.exponents[3] = -1;
        Cpd = toFieldData(*im.Cp, cpDims, "zeroGradient");
        kd = toFieldData(*im.kappa, kDims, "zeroGradient");
        out.insert(out.end(), {&Td, &Cpd, &kd});
    }
    im.rc->writeTime(time, out, timeIndex, deltaT);
    if (im.hSMapped) {
        im.fillHtcData();
        // htcConvPrimary (AUTO_WRITE): in the primary time directory.
        const std::string ptn = io::timeName(time, im.pcase->control());
        io::writeField(im.pcase->dataDir() + "/" + ptn + "/htcConv", im.htcData, ptn,
                       im.pcase->control().writeOptions());
    }
    // uniform/regionModels/<region>/<region>OutputProperties.
    const std::string tn = io::timeName(time, im.rc->control());
    const std::string dir = im.rc->dataDir() + "/" + tn + "/uniform/regionModels/" + im.region;
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    io::WriteOptions wo;
    std::ofstream os(dir + "/" + im.region + "OutputProperties");
    os << io::fileHeader("dictionary", tn + "/uniform/regionModels/" + im.region, im.region + "OutputProperties", wo)
       << "addedMassTotal  " << fmt(im.addedStored, im.precision) << ";\n\n";
    if (im.injecting()) {
        os << "injectionModel\n{\n";
        for (const SurfaceFilm::Impl::InjModel& md : im.injModels)
            os << "    " << md.name << "\n    {\n        injectedMass    " << fmt(md.stored, im.precision)
               << ";\n    }\n";
        os << "}\n\n";
    }
    if (im.phaseChange)
        os << "phaseChangeModel\n{\n    standardPhaseChange\n    {\n        phaseChangeMass "
           << fmt(im.pcStored, im.precision) << ";\n    }\n}\n\n";
    if (im.vof) {
        os << "transferModel\n{\n    VoFPatchTransfer\n    {\n        transferredMass "
           << fmt(im.vofStored, im.precision) << ";\n        patchTransferredMasses " << im.vofPatchStored.size()
           << " (";
        for (double v : im.vofPatchStored) os << " " << fmt(v, im.precision);
        os << " );\n    }\n}\n\n";
    }
    os << "injectionModelList\n{\n    massInjected    " << im.injStored.size() << " (";
    for (double v : im.injStored) os << " " << fmt(v, im.precision);
    os << " );\n}\n\ntransferModelList\n{\n    massTransferred " << im.transferredStored.size() << " (";
    for (double v : im.transferredStored) os << " " << fmt(v, im.precision);
    os << " );\n}\n" << io::fileFooter();
}

}  // namespace vela::solvers
