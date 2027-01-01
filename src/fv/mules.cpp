// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// MULES limiter (vela/fv/mules.hpp). Every cell quantity is a gather over
// the cell's faces in increasing face order; face quantities are written by
// face loops.
#include "vela/fv/mules.hpp"

#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/io/case.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv::mules {

namespace {

// Sub-cycle volumes (SubCycleVolumes); null outside a sub-cycle.
thread_local const scalar* tlVsc = nullptr;
thread_local const scalar* tlVsc0 = nullptr;

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kRootVSmall = 1e-18f;  // OpenFOAM ROOTVSMALL (float)
constexpr scalar kSmallSqr = 1e-12f;    // SMALL*SMALL (float)
#else
constexpr scalar kRootVSmall = 1e-150;  // OpenFOAM ROOTVSMALL (double)
constexpr scalar kSmallSqr = 1e-30;     // SMALL*SMALL (double)
#endif
constexpr scalar kSmall = std::numeric_limits<scalar>::epsilon() > 1e-10 ? scalar(1e-6) : scalar(1e-15);

VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// Boundary face kinds for the limiter.
// kOverset: OpenFOAM v2412's overset patch, a coupled patch with a zero
// neighbour value (bounds include 0, lambda limited both ways).
enum : int { kOther = 0, kFixesValue = 1, kWedge = 2, kSkip = 3, kOverset = 4 };

Array<int> boundaryKinds(const volScalarField& psi) {
    const FvContext& ctx = psi.context();
    const label nb = ctx.nBoundaryFaces();
    Array<int> kinds(nb);
    int* k = kinds.data();
    parallel_for(nb, VELA_LAMBDA(label b) { k[b] = kOther; });
    const auto& patches = ctx.patches();
    for (label i = 0; i < psi.nPatches(); ++i) {
        const PatchField<scalar>& pf = psi.patchField(i);
        if (pf.size() == 0) continue;
        int kind = kOther;
        // Coupled patches take part as internal faces with ghost cells;
        // their boundary copies are skipped like empty faces.
        if (pf.isEmpty() || pf.coupled()) {
            kind = kSkip;
        } else if (pf.type() == "overset" && io::esiSince(2212)) {
            kind = kOverset;
        } else if (patches[i].type == "wedge") {
            kind = kWedge;
        } else if (pf.fixesValue()) {
            kind = kFixesValue;
        }
        if (kind == kOther) continue;
        const label b0 = pf.boundaryStart();
        parallel_for(pf.size(), VELA_LAMBDA(label j) { k[b0 + j] = kind; });
    }
    return kinds;
}

struct LimiterArgs {
    const scalar* psi;      // cells with ghosts
    const scalar* psiB;     // boundary values
    const scalar* psi0;     // explicit form: old-time cells; null in the corrector form
    const scalar* phiBD;    // explicit form: bounded flux; null otherwise
    const scalar* phi;      // corrector form: total flux for the outflow test; null otherwise
    const scalar* phiCorr;  // correction flux
    const int* kinds;       // per boundary face
    scalar rDeltaT, psiMax, psiMin;
    const scalar* rDeltaTc;  // per-cell 1/deltaT (local time stepping), or null
    const scalar* Sp;        // implicit source coefficient per cell, or null (zero)
    const scalar* Su;        // explicit source per cell, or null (zero)
    // The density of the transported quantity (MPPICInterFoam's alphac) and
    // its old-time value, per cell; null is one.
    const scalar* rho = nullptr;
    const scalar* rho0 = nullptr;
    const scalar* psiMaxc = nullptr;  // per-cell psiMax, or null (psiMax)
};

// lambda (nFaces) limiting phiCorr; OpenFOAM's MULES::limiter (explicit
// form) and MULES::limiterCorr (corrector form).
void limiter(const FvContext& ctx, const LimiterArgs& a, const Controls& c, Array<scalar>& lambda) {
    const FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const label nGhostCells = ctx.nCellsWithGhosts();
    const bool corrector = a.psi0 == nullptr;
    const bool moving = v.m.V0 != v.m.V;
    const scalar* Vsc = moving && tlVsc ? tlVsc : v.m.V;
    const scalar* Vsc0 = moving && tlVsc0 ? tlVsc0 : v.m.V0;
    const scalar boundaryDeltaExtrema = maxS(c.boundaryExtremaCoeff - c.extremaCoeff, scalar(0));
    const scalar extremaCoeff = c.extremaCoeff, smoothLimiter = c.smoothLimiter;

    // Allowed increase (psiMaxn) and decrease (psiMinn) of each cell's
    // content, and the sums of its positive / negative corrections.
    Array<scalar> psiMaxn(nc), psiMinn(nc), sumPhip(nc), mSumPhim(nc);
    {
        scalar* pMax = psiMaxn.data();
        scalar* pMin = psiMinn.data();
        scalar* sp = sumPhip.data();
        scalar* sm = mSumPhim.data();
        const LimiterArgs A = a;
        parallel_for(
            nc, VELA_LAMBDA(label cell) {
                const scalar pMx = A.psiMaxc ? A.psiMaxc[cell] : A.psiMax;
                scalar mx = A.psiMin, mn = pMx, sumBD = 0, p = 0, m = 0;
                for (label k = v.m.cellFaceOffsets[cell]; k < v.m.cellFaceOffsets[cell + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    const scalar pc = A.phiCorr[f];
                    if (f < v.m.nInternalFaces) {
                        const bool own = v.m.owner[f] == cell;
                        const scalar other = A.psi[own ? v.m.neighbour[f] : v.m.owner[f]];
                        mx = maxS(mx, other);
                        mn = minS(mn, other);
                        if (A.phiBD) sumBD += own ? A.phiBD[f] : -A.phiBD[f];
                        if (own) {
                            if (pc > 0)
                                p += pc;
                            else
                                m -= pc;
                        } else {
                            if (pc > 0)
                                m += pc;
                            else
                                p -= pc;
                        }
                    } else {
                        const label b = f - v.m.nInternalFaces;
                        const int kind = A.kinds[b];
                        if (kind == kSkip) continue;
                        if (kind == kFixesValue) {
                            mx = maxS(mx, A.psiB[b]);
                            mn = minS(mn, A.psiB[b]);
                        } else if (kind == kOverset) {
                            mx = maxS(mx, scalar(0));
                            mn = minS(mn, scalar(0));
                        } else if (boundaryDeltaExtrema > 0) {
                            const scalar extrema = boundaryDeltaExtrema * (pMx - A.psiMin);
                            mx += extrema;
                            mn -= extrema;
                        }
                        if (A.phiBD) sumBD += A.phiBD[f];
                        if (pc > 0)
                            p += pc;
                        else
                            m -= pc;
                    }
                }
                mx = minS(mx + extremaCoeff * (pMx - A.psiMin), pMx);
                mn = maxS(mn - extremaCoeff * (pMx - A.psiMin), A.psiMin);
                const scalar psiC = A.psi[cell];
                if (smoothLimiter > kSmall) {
                    mx = minS(smoothLimiter * psiC + (1 - smoothLimiter) * mx, pMx);
                    mn = maxS(smoothLimiter * psiC + (1 - smoothLimiter) * mn, A.psiMin);
                }
                const scalar V = Vsc[cell];
                const scalar rdt = A.rDeltaTc ? A.rDeltaTc[cell] : A.rDeltaT;
                // (rho rDeltaT - Sp) psiMaxn - Su - rho.oldTime rDeltaT psi0
                // (rho = 1), as OpenFOAM; with no sources the same values
                // as rDeltaT (psiMaxn - psi0).
                const scalar srcP = A.Sp ? A.Sp[cell] : scalar(0);
                const scalar srcU = A.Su ? A.Su[cell] : scalar(0);
                if (A.rho) {
                    // OpenFOAM's expressions with a density field.
                    const scalar r = A.rho[cell];
                    const scalar k = r * rdt - srcP;
                    if (A.psi0) {
                        const scalar p0 = A.psi0[cell];
                        const scalar r0 = A.rho0[cell];
                        pMax[cell] = V * (k * mx - srcU - (r0 * rdt) * p0) + sumBD;
                        pMin[cell] = V * (srcU - k * mn + (r0 * rdt) * p0) - sumBD;
                    } else {
                        pMax[cell] = V * (k * mx - srcU - r * psiC * rdt);
                        pMin[cell] = V * (srcU - k * mn + r * psiC * rdt);
                    }
                    sp[cell] = p;
                    sm[cell] = m;
                    return;
                }
                const scalar k = rdt - srcP;
                if (A.psi0 && moving) {
                    // Moving mesh: the old value fills the old volume.
                    const scalar p0 = A.psi0[cell];
                    const scalar V0r = Vsc0[cell] * rdt;
                    pMax[cell] = V * (k * mx - srcU) - V0r * p0 + sumBD;
                    pMin[cell] = V * (srcU - k * mn) + V0r * p0 - sumBD;
                } else if (A.psi0) {
                    const scalar p0 = A.psi0[cell];
                    pMax[cell] = V * (k * mx - srcU - rdt * p0) + sumBD;
                    pMin[cell] = V * (srcU - k * mn + rdt * p0) - sumBD;
                } else {
                    pMax[cell] = V * (k * mx - srcU - psiC * rdt);
                    pMin[cell] = V * (srcU - k * mn + psiC * rdt);
                }
                sp[cell] = p;
                sm[cell] = m;
            });
    }

    // cyclicAMI faces (per coupled face): v1912 limits each half with its own
    // cell's factor only (it is not a coupledPolyPatch, so syncFaceList does
    // not take the minimum over the two halves).
    const FvMesh& fm = ctx.mesh();
    const label nPolyInt = fm.nPolyInternalFaces();
    Array<int> amiFace;
    {
        const Couplings& cpl = fm.couplings();
        std::vector<int> h(static_cast<std::size_t>(cpl.nGhosts), 0);
        bool any = false;
        for (std::size_t i = 0; i < fm.patches().size(); ++i) {
            const Patch& p = fm.patches()[i];
            if (cpl.patchGhostStart.size() <= i || cpl.patchGhostStart[i] < 0) continue;
            if (p.type != "cyclicAMI" && p.type != "cyclicACMI" && p.type != "cyclicPeriodicAMI") continue;
            for (label j = 0; j < p.size; ++j) h[static_cast<std::size_t>(cpl.patchGhostStart[i] + j)] = 1;
            any = any || p.size > 0;
        }
        if (any) amiFace.assign(h);
    }
    const int* ami = amiFace.size() > 0 ? amiFace.data() : nullptr;

    lambda = Array<scalar>(nf);
    scalar* lam = lambda.data();
    parallel_for(nf, VELA_LAMBDA(label f) { lam[f] = 1; });
    // Cell factors, with ghost copies for the coupled faces.
    Array<scalar> lambdaM(nGhostCells), lambdaP(nGhostCells);
    for (label it = 0; it < c.nLimiterIter; ++it) {
        {
            scalar* lm = lambdaM.data();
            scalar* lp = lambdaP.data();
            const scalar* pMax = psiMaxn.data();
            const scalar* pMin = psiMinn.data();
            const scalar* sp = sumPhip.data();
            const scalar* sm = mSumPhim.data();
            const scalar* pcorr = a.phiCorr;
            const int* kinds = a.kinds;
            parallel_for(
                nc, VELA_LAMBDA(label cell) {
                    scalar slp = 0, mslm = 0;
                    for (label k = v.m.cellFaceOffsets[cell]; k < v.m.cellFaceOffsets[cell + 1]; ++k) {
                        const label f = v.m.cellFaces[k];
                        const scalar lpc = lam[f] * pcorr[f];
                        if (f < v.m.nInternalFaces) {
                            if (v.m.owner[f] == cell) {
                                if (lpc > 0)
                                    slp += lpc;
                                else
                                    mslm -= lpc;
                            } else {
                                if (lpc > 0)
                                    mslm += lpc;
                                else
                                    slp -= lpc;
                            }
                        } else {
                            if (kinds[f - v.m.nInternalFaces] == kSkip) continue;
                            if (lpc > 0)
                                slp += lpc;
                            else
                                mslm -= lpc;
                        }
                    }
                    lm[cell] = maxS(minS((slp + pMax[cell]) / (sm[cell] + kRootVSmall), scalar(1)), scalar(0));
                    lp[cell] = maxS(minS((mslm + pMin[cell]) / (sp[cell] + kRootVSmall), scalar(1)), scalar(0));
                });
            if (ctx.nGhosts() > 0) {
                ctx.fillGhosts(lambdaM.data());
                ctx.fillGhosts(lambdaP.data());
            }
        }
        {
            const scalar* lm = lambdaM.data();
            const scalar* lp = lambdaP.data();
            const scalar* pcorr = a.phiCorr;
            const scalar* phi = a.phi;
            const int* kinds = a.kinds;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (f < v.m.nInternalFaces) {
                        const label o = v.m.owner[f], n = v.m.neighbour[f];
                        if (ami && f >= nPolyInt && ami[f - nPolyInt]) {
                            lam[f] = minS(lam[f], pcorr[f] > 0 ? lp[o] : lm[o]);
                            return;
                        }
                        lam[f] = minS(lam[f], pcorr[f] > 0 ? minS(lp[o], lm[n]) : minS(lm[o], lp[n]));
                        return;
                    }
                    const int kind = kinds[f - v.m.nInternalFaces];
                    if (kind == kSkip) return;
                    // OpenFOAM v1912 means to zero lambda on wedge patches,
                    // but assigns through a sliced patch field whose
                    // operator= is a no-op: wedge faces keep lambda = 1 and
                    // skip the outflow limiting.
                    if (kind == kWedge) return;
                    if (kind == kOverset) {
                        const label o = v.m.owner[f];
                        lam[f] = minS(lam[f], pcorr[f] > 0 ? lp[o] : lm[o]);
                        return;
                    }
                    // Corrector form: outflow faces of non-coupled patches.
                    if (corrector && phi[f] + pcorr[f] > kSmallSqr) {
                        const label o = v.m.owner[f];
                        lam[f] = minS(lam[f], pcorr[f] > 0 ? lp[o] : lm[o]);
                    }
                });
        }
    }
}

// OpenFOAM Foundation's MULES::limiter (Controls::foundation): lambda
// (nFaces) limiting phiCorr. The explicit form passes psi0 and phiBD, the
// corrector form phi (the flux for the outflow test, OpenFOAM's phiBD).
void limiterFoundation(const FvContext& ctx, const LimiterArgs& a, const Controls& c, Array<scalar>& lambda) {
    const FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const label nGhostCells = ctx.nCellsWithGhosts();
    const bool corrector = a.psi0 == nullptr;
    const bool moving = v.m.V0 != v.m.V;
    const scalar* Vsc = moving && tlVsc ? tlVsc : v.m.V;
    const scalar* Vsc0 = moving && tlVsc0 ? tlVsc0 : v.m.V0;
    const scalar boundaryDeltaExtrema = maxS(c.boundaryExtremaCoeff - c.extremaCoeff, scalar(0));
    const scalar extremaCoeff = c.extremaCoeff, smoothing = c.smoothLimiter;
    const bool globalBounds = c.globalBounds;
    const bool rhoF = c.foundationRho && a.rho && corrector;

    Array<scalar> psiMaxn(nc), psiMinn(nc), sumPhip(nc), mSumPhim(nc), corrNorm(nGhostCells);
    {
        scalar* pMax = psiMaxn.data();
        scalar* pMin = psiMinn.data();
        scalar* sp = sumPhip.data();
        scalar* sm = mSumPhim.data();
        scalar* nrm = corrNorm.data();
        const LimiterArgs A = a;
        parallel_for(
            nc, VELA_LAMBDA(label cell) {
                const scalar pMx = A.psiMaxc ? A.psiMaxc[cell] : A.psiMax;
                const scalar V = Vsc[cell];
                const scalar rdt = A.rDeltaTc ? A.rDeltaTc[cell] : A.rDeltaT;
                const scalar srcP = A.Sp ? A.Sp[cell] : scalar(0);
                const scalar srcU = A.Su ? A.Su[cell] : scalar(0);
                const scalar psiC = A.psi[cell];
                // rho rDeltaT (foundationRho: OpenFOAM 14's corrector with a
                // density).
                const scalar rrdt = rhoF ? A.rho[cell] * rdt : rdt;
                // Correction equation source SuCorr.
                scalar suCorr;
                if (corrector)
                    suCorr = V * (rrdt - srcP) * psiC;
                else if (moving)
                    suCorr = (Vsc0[cell] * rdt) * A.psi0[cell] + V * srcU;
                else
                    suCorr = V * (rdt * A.psi0[cell] + srcU);
                scalar mx = globalBounds ? pMx : A.psiMin, mn = globalBounds ? A.psiMin : pMx, p = 0, m = 0;
                for (label k = v.m.cellFaceOffsets[cell]; k < v.m.cellFaceOffsets[cell + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    const scalar pc = A.phiCorr[f];
                    if (f < v.m.nInternalFaces) {
                        const bool own = v.m.owner[f] == cell;
                        if (!globalBounds) {
                            const scalar other = A.psi[own ? v.m.neighbour[f] : v.m.owner[f]];
                            mx = maxS(mx, other);
                            mn = minS(mn, other);
                        }
                        if (A.phiBD) suCorr += own ? -A.phiBD[f] : A.phiBD[f];
                        if (own) {
                            if (pc > 0)
                                p += pc;
                            else
                                m -= pc;
                        } else {
                            if (pc > 0)
                                m += pc;
                            else
                                p -= pc;
                        }
                    } else {
                        const label b = f - v.m.nInternalFaces;
                        const int kind = A.kinds[b];
                        if (kind == kSkip) continue;
                        if (!globalBounds) {
                            if (kind == kFixesValue) {
                                mx = maxS(mx, A.psiB[b]);
                                mn = minS(mn, A.psiB[b]);
                            } else if (boundaryDeltaExtrema > 0) {
                                const scalar extrema = boundaryDeltaExtrema * (pMx - A.psiMin);
                                mx += extrema;
                                mn -= extrema;
                            }
                        }
                        if (A.phiBD) suCorr -= A.phiBD[f];
                        if (pc > 0)
                            p += pc;
                        else
                            m -= pc;
                    }
                }
                if (!globalBounds) {
                    if (extremaCoeff > 0) {
                        mx = minS(mx + extremaCoeff * (pMx - A.psiMin), pMx);
                        mn = maxS(mn - extremaCoeff * (pMx - A.psiMin), A.psiMin);
                    } else {
                        mx = minS(mx, pMx);
                        mn = maxS(mn, A.psiMin);
                    }
                    if (smoothing > kSmall) {
                        mx = minS(smoothing * psiC + (1 - smoothing) * mx, pMx);
                        mn = maxS(smoothing * psiC + (1 - smoothing) * mn, A.psiMin);
                    }
                }
                const scalar k = rrdt - srcP;
                pMax[cell] = V * (k * mx) - suCorr;
                pMin[cell] = suCorr - V * (k * mn);
                sp[cell] = p;
                sm[cell] = m;
                nrm[cell] = V * k;
            });
        if (ctx.nGhosts() > 0) ctx.fillGhosts(corrNorm.data());
    }

    lambda = Array<scalar>(nf);
    scalar* lam = lambda.data();
    parallel_for(nf, VELA_LAMBDA(label f) { lam[f] = 1; });
    Array<scalar> lambdaM(nGhostCells), lambdaP(nGhostCells);
    Array<scalar> delta(nf);
    Array<scalar> procLam0, procNbr, procPrev;  // processor faces: own, neighbour, last value
    for (label it = 0; it < c.nLimiterIter; ++it) {
        {
            scalar* lm = lambdaM.data();
            scalar* lp = lambdaP.data();
            const scalar* pMax = psiMaxn.data();
            const scalar* pMin = psiMinn.data();
            const scalar* sp = sumPhip.data();
            const scalar* sm = mSumPhim.data();
            const scalar* pcorr = a.phiCorr;
            const int* kinds = a.kinds;
            const bool first = it == 0;
            parallel_for(
                nc, VELA_LAMBDA(label cell) {
                    scalar slp = 0, mslm = 0;
                    if (!first) {
                        for (label k = v.m.cellFaceOffsets[cell]; k < v.m.cellFaceOffsets[cell + 1]; ++k) {
                            const label f = v.m.cellFaces[k];
                            const scalar lpc = lam[f] * pcorr[f];
                            if (f < v.m.nInternalFaces) {
                                if (v.m.owner[f] == cell) {
                                    if (lpc > 0)
                                        slp += lpc;
                                    else
                                        mslm -= lpc;
                                } else {
                                    if (lpc > 0)
                                        mslm += lpc;
                                    else
                                        slp -= lpc;
                                }
                            } else {
                                if (kinds[f - v.m.nInternalFaces] == kSkip) continue;
                                if (lpc > 0)
                                    slp += lpc;
                                else
                                    mslm -= lpc;
                            }
                        }
                        lm[cell] = maxS(minS((slp + pMax[cell]) / (sm[cell] + kRootVSmall), scalar(1)), scalar(0));
                        lp[cell] = maxS(minS((mslm + pMin[cell]) / (sp[cell] + kRootVSmall), scalar(1)), scalar(0));
                    } else {
                        lm[cell] = maxS(minS(pMax[cell] / (sm[cell] + kRootVSmall), scalar(1)), scalar(0));
                        lp[cell] = maxS(minS(pMin[cell] / (sp[cell] + kRootVSmall), scalar(1)), scalar(0));
                    }
                });
            if (ctx.nGhosts() > 0) {
                ctx.fillGhosts(lambdaM.data());
                ctx.fillGhosts(lambdaP.data());
            }
        }
        {
            const scalar* lm = lambdaM.data();
            const scalar* lp = lambdaP.data();
            const scalar* pcorr = a.phiCorr;
            const scalar* phi = corrector ? a.phi : a.phiBD;
            const scalar* nrm = corrNorm.data();
            const int* kinds = a.kinds;
            const scalar tol = c.tol;
            scalar* dl = delta.data();
            // Processor faces: each side takes the limiter of its own face
            // cell, chosen by its own correction flux, and the face keeps the
            // smaller of the two sides' values (OpenFOAM 13/14 MULES limiter,
            // coupledNeighbourField). The two sides' fluxes need not be
            // opposite (processor values not yet evaluated), so the
            // neighbour's choice is not the mirror of ours.
            // Control (gates): VELA_MULES_PROCESSOR_MIRROR=1 takes the
            // neighbour's limiter as the mirror of ours (the earlier rule).
            static const bool mirror = [] {
                const char* e = std::getenv("VELA_MULES_PROCESSOR_MIRROR");
                return e && std::string(e) == "1";
            }();
            const label nPg = mirror ? 0 : ctx.nProcessorGhosts();
            const label pf0 = v.m.nInternalFaces - ctx.nGhosts() + ctx.processorGhostStart();
            const label pf1 = pf0 + nPg;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    dl[f] = 0;
                    const scalar l0 = lam[f];
                    scalar res = 0;
                    if (f >= pf0 && f < pf1) {
                        const label o = v.m.owner[f];
                        lam[f] = pcorr[f] > 0 ? lp[o] : lm[o];
                        return;
                    }
                    if (f < v.m.nInternalFaces) {
                        const label o = v.m.owner[f], n = v.m.neighbour[f];
                        lam[f] = pcorr[f] > 0 ? minS(lp[o], lm[n]) : minS(lm[o], lp[n]);
                        if (tol > 0) res = (pcorr[f] < 0 ? -pcorr[f] : pcorr[f]) / minS(nrm[o], nrm[n]);
                    } else {
                        const int kind = kinds[f - v.m.nInternalFaces];
                        if (kind == kSkip) return;
                        if (kind == kWedge) {
                            lam[f] = 0;
                            return;
                        }
                        // Outflow faces only.
                        if (phi[f] + pcorr[f] <= kSmallSqr) return;
                        const label o = v.m.owner[f];
                        lam[f] = pcorr[f] > 0 ? lp[o] : lm[o];
                        if (tol > 0) res = (pcorr[f] < 0 ? -pcorr[f] : pcorr[f]) / nrm[o];
                    }
                    if (tol > 0 && res > tol) {
                        const scalar d = lam[f] - l0;
                        dl[f] = (d < 0 ? -d : d) * res;
                    }
                });
            if (parallel::active() && !mirror) {
                if (procLam0.size() != nPg) {
                    procLam0 = Array<scalar>(nPg);
                    procNbr = Array<scalar>(nPg);
                }
                scalar* own = procLam0.data();
                parallel_for(nPg, VELA_LAMBDA(label s) { own[s] = lam[pf0 + s]; });
                ctx.exchangeProcessorFaces(own, procNbr.data());
                const scalar* nbr = procNbr.data();
                const scalar* lam0 = procPrev.data();
                const bool havePrev = procPrev.size() == nPg;
                parallel_for(
                    nPg, VELA_LAMBDA(label s) {
                        const label f = pf0 + s;
                        lam[f] = minS(own[s], nbr[s]);
                        if (tol > 0) {
                            const label o = v.m.owner[f];
                            const scalar res = (pcorr[f] < 0 ? -pcorr[f] : pcorr[f]) / nrm[o];
                            if (res > tol) {
                                const scalar d = lam[f] - (havePrev ? lam0[s] : scalar(1));
                                dl[f] = (d < 0 ? -d : d) * res;
                            }
                        }
                    });
                if (procPrev.size() != nPg) procPrev = Array<scalar>(nPg);
                scalar* pv = procPrev.data();
                parallel_for(nPg, VELA_LAMBDA(label s) { pv[s] = lam[pf0 + s]; });
            }
        }
        if (c.tol != 0) {
            const scalar* dl = delta.data();
            const scalar mx = parallel::max(parallel_max<scalar>(nf, VELA_LAMBDA(label f) { return dl[f]; }, scalar(0)));
            if (mx < c.tol) break;
        }
    }
}

}  // namespace

Controls readFoundationControls(const io::Dictionary& d) {
    Controls c;
    c.foundation = true;
    const io::Dictionary* m = d.findDict("MULES");
    const io::Dictionary& md = m ? *m : d;
    c.globalBounds = md.getOrDefault<bool>("globalBounds", false);
    c.smoothLimiter = md.getOrDefault<scalar>("smoothingCoeff", 0);
    c.extremaCoeff = md.getOrDefault<scalar>("extremaCoeff", 0);
    c.boundaryExtremaCoeff = md.getOrDefault<scalar>("boundaryExtremaCoeff", 0);
    c.nLimiterIter = md.getOrDefault<label>(m ? "nIter" : "nLimiterIter", 3);
    c.tol = c.nLimiterIter == 1 ? scalar(0) : md.getOrDefault<scalar>(m ? "tolerance" : "MULEStolerance", 0);
    return c;
}

Controls readControls(const io::Dictionary& d, bool corrector) {
    Controls c;
    if (corrector) {
        if (!d.found("nLimiterIter"))
            throw std::runtime_error(d.sourceName() + ": nLimiterIter is required by the MULES corrector (MULESCorr)");
        c.nLimiterIter = d.get<label>("nLimiterIter");
    } else {
        c.nLimiterIter = d.getOrDefault<label>("nLimiterIter", 3);
    }
    c.smoothLimiter = d.getOrDefault<scalar>("smoothLimiter", 0);
    c.extremaCoeff = d.getOrDefault<scalar>("extremaCoeff", 0);
    c.boundaryExtremaCoeff = d.getOrDefault<scalar>("boundaryExtremaCoeff", c.extremaCoeff);
    return c;
}

void correct(volScalarField& psi, scalar rDeltaT, const surfaceScalarField& phi, surfaceScalarField& phiCorr,
             scalar psiMax, scalar psiMin, const Controls& c, const scalar* rDeltaTc, const scalar* Sp,
             const scalar* Su, const scalar* rho, Array<scalar>* lambdaOut) {
    const FvContext& ctx = psi.context();
    psi.updateGhosts();
    const Array<int> kinds = boundaryKinds(psi);
    LimiterArgs a{psi.internal().data(),
                  psi.boundary().data(),
                  nullptr,
                  nullptr,
                  phi.values().data(),
                  phiCorr.values().data(),
                  kinds.data(),
                  rDeltaT,
                  psiMax,
                  psiMin,
                  rDeltaTc,
                  Sp,
                  Su,
                  rho,
                  nullptr};
    // OpenFOAM 14's corrector with a density (foundationRho) has no old
    // level: the mesh motion does not enter it.
    if (rho && (rDeltaTc || (ctx.view().m.V0 != ctx.view().m.V && !(c.foundation && c.foundationRho))))
        throw std::logic_error("MULES with a density: local time stepping or a moving mesh is not supported");
    Array<scalar> lambda;
    if (c.foundation)
        limiterFoundation(ctx, a, c, lambda);
    else
        limiter(ctx, a, c, lambda);
    const FvView v = ctx.view();
    {
        scalar* pc = phiCorr.values().data();
        const scalar* lam = lambda.data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { pc[f] *= lam[f]; });
    }
    if (lambdaOut) *lambdaOut = lambda.clone();
    // psi = (psi rDeltaT - surfaceIntegrate(phiCorr)) / rDeltaT
    {
        // surfaceIntegrate divides by mesh.Vsc() (sub-cycle volumes).
        const scalar* Vi = Vsc(ctx);
        scalar* p = psi.internal().data();
        const scalar* pc = phiCorr.values().data();
        const int* k = kinds.data();
        const bool foundation = c.foundation;
        const bool foundationRho = c.foundation && c.foundationRho;
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label cell) {
                scalar s = 0;
                for (label j = v.m.cellFaceOffsets[cell]; j < v.m.cellFaceOffsets[cell + 1]; ++j) {
                    const label f = v.m.cellFaces[j];
                    if (f < v.m.nInternalFaces) {
                        s += v.m.owner[f] == cell ? pc[f] : -pc[f];
                    } else if (k[f - v.m.nInternalFaces] != kSkip) {
                        s += pc[f];
                    }
                }
                s /= Vi[cell];
                const scalar rdt = rDeltaTc ? rDeltaTc[cell] : rDeltaT;
                if (rho && foundationRho) {
                    const scalar k = rho[cell] * rdt - (Sp ? Sp[cell] : scalar(0));
                    p[cell] = (k * p[cell] - s) / k;
                } else if (rho) {
                    const scalar su = Su ? Su[cell] : scalar(0);
                    const scalar r = rho[cell];
                    p[cell] = (r * p[cell] * rdt + su - s) / (r * rdt - (Sp ? Sp[cell] : scalar(0)));
                } else if (foundation) {
                    // ((rDeltaT - Sp) psi - div(phiCorr))/(rDeltaT - Sp).
                    const scalar k = rdt - (Sp ? Sp[cell] : scalar(0));
                    p[cell] = (k * p[cell] - s) / k;
                } else if (Sp || Su) {
                    const scalar su = Su ? Su[cell] : scalar(0);
                    p[cell] = (p[cell] * rdt + su - s) / (rdt - (Sp ? Sp[cell] : scalar(0)));
                } else {
                    p[cell] = (p[cell] * rdt - s) / rdt;
                }
            });
    }
    psi.correctBoundaryConditions();
}

void limitCorrector(volScalarField& psi, scalar rDeltaT, const surfaceScalarField& phiBD, surfaceScalarField& phiCorr,
                    scalar psiMax, scalar psiMin, const Controls& c, const scalar* Sp, const scalar* psiMaxCells) {
    const FvContext& ctx = psi.context();
    if (!c.foundation) throw std::logic_error("MULES limitCorrector: OpenFOAM Foundation controls only");
    psi.updateGhosts();
    const Array<int> kinds = boundaryKinds(psi);
    LimiterArgs a{psi.internal().data(),
                  psi.boundary().data(),
                  nullptr,
                  nullptr,
                  phiBD.values().data(),
                  phiCorr.values().data(),
                  kinds.data(),
                  rDeltaT,
                  psiMax,
                  psiMin,
                  nullptr,
                  Sp,
                  nullptr,
                  nullptr,
                  nullptr};
    a.psiMaxc = psiMaxCells;
    Array<scalar> lambda;
    limiterFoundation(ctx, a, c, lambda);
    scalar* pc = phiCorr.values().data();
    const scalar* lam = lambda.data();
    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { pc[f] *= lam[f]; });
}

void correctUnlimited(volScalarField& psi, scalar rDeltaT, const surfaceScalarField& phiCorr, const scalar* Sp) {
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    const Array<int> kinds = boundaryKinds(psi);
    const scalar* Vi = Vsc(ctx);
    scalar* p = psi.internal().data();
    const scalar* pc = phiCorr.values().data();
    const int* k = kinds.data();
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label cell) {
            scalar s = 0;
            for (label j = v.m.cellFaceOffsets[cell]; j < v.m.cellFaceOffsets[cell + 1]; ++j) {
                const label f = v.m.cellFaces[j];
                if (f < v.m.nInternalFaces) {
                    s += v.m.owner[f] == cell ? pc[f] : -pc[f];
                } else if (k[f - v.m.nInternalFaces] != kSkip) {
                    s += pc[f];
                }
            }
            s /= Vi[cell];
            const scalar kk = rDeltaT - (Sp ? Sp[cell] : scalar(0));
            p[cell] = (kk * p[cell] - s) / kk;
        });
    psi.correctBoundaryConditions();
}

void explicitSolve(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phi,
                   surfaceScalarField& phiPsi, scalar psiMax, scalar psiMin, const Controls& c, const scalar* rDeltaTc,
                   const scalar* Sp, const scalar* Su, const scalar* rho, const scalar* rho0) {
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    psi.correctBoundaryConditions();
    psi.updateGhosts();
    const Array<int> kinds = boundaryKinds(psi);
    const label nf = ctx.nFaces();
    // Bounded flux: upwind on internal (and coupled) faces, the given flux
    // on boundary faces; the correction is the rest.
    Array<scalar> phiBD(nf);
    {
        scalar* bd = phiBD.data();
        scalar* pp = phiPsi.values().data();
        const scalar* ph = phi.values().data();
        const scalar* pi = psi.internal().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (f < v.m.nInternalFaces) {
                    bd[f] = ph[f] * (ph[f] >= 0 ? pi[v.m.owner[f]] : pi[v.m.neighbour[f]]);
                } else {
                    bd[f] = pp[f];
                }
                pp[f] -= bd[f];
            });
    }
    LimiterArgs a{psi.internal().data(),
                  psi.boundary().data(),
                  psi0.data(),
                  phiBD.data(),
                  nullptr,
                  phiPsi.values().data(),
                  kinds.data(),
                  rDeltaT,
                  psiMax,
                  psiMin,
                  rDeltaTc,
                  Sp,
                  Su,
                  rho,
                  rho0};
    if (rho && (rDeltaTc || v.m.V0 != v.m.V))
        throw std::logic_error("MULES with a density: local time stepping or a moving mesh is not supported");
    Array<scalar> lambda;
    if (c.foundation)
        limiterFoundation(ctx, a, c, lambda);
    else
        limiter(ctx, a, c, lambda);
    {
        scalar* pp = phiPsi.values().data();
        const scalar* bd = phiBD.data();
        const scalar* lam = lambda.data();
        parallel_for(nf, VELA_LAMBDA(label f) { pp[f] = bd[f] + lam[f] * pp[f]; });
    }
    // psi = (psi0 rDeltaT - surfaceIntegrate(phiPsi)) / rDeltaT
    {
        const bool moving = v.m.V0 != v.m.V;
        const scalar* Vsc = moving && tlVsc ? tlVsc : v.m.V;
        const scalar* Vsc0 = moving && tlVsc0 ? tlVsc0 : v.m.V0;
        // surfaceIntegrate divides by mesh.Vsc() too.
        const scalar* Vi = Vsc;
        scalar* p = psi.internal().data();
        const scalar* p0 = psi0.data();
        const scalar* pp = phiPsi.values().data();
        const int* k = kinds.data();
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label cell) {
                scalar s = 0;
                for (label j = v.m.cellFaceOffsets[cell]; j < v.m.cellFaceOffsets[cell + 1]; ++j) {
                    const label f = v.m.cellFaces[j];
                    if (f < v.m.nInternalFaces) {
                        s += v.m.owner[f] == cell ? pp[f] : -pp[f];
                    } else if (k[f - v.m.nInternalFaces] != kSkip) {
                        s += pp[f];
                    }
                }
                s /= Vi[cell];
                const scalar rdt = rDeltaTc ? rDeltaTc[cell] : rDeltaT;
                // Moving mesh: the old value scaled by V0/V.
                const scalar p0r = moving ? Vsc0[cell] * p0[cell] * rdt / Vsc[cell] : p0[cell] * rdt;
                if (rho) {
                    const scalar su = Su ? Su[cell] : scalar(0);
                    p[cell] = (rho0[cell] * p0[cell] * rdt + su - s) / (rho[cell] * rdt - (Sp ? Sp[cell] : scalar(0)));
                } else if (Sp || Su) {
                    const scalar su = Su ? Su[cell] : scalar(0);
                    p[cell] = (p0r + su - s) / (rdt - (Sp ? Sp[cell] : scalar(0)));
                } else {
                    p[cell] = (p0r - s) / rdt;
                }
            });
    }
    psi.correctBoundaryConditions();
}

void limitCorr(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phi,
               surfaceScalarField& phiPsi, scalar psiMax, scalar psiMin, const Controls& c, const scalar* psiMaxCells,
               const scalar* rDeltaTc, const scalar* Sp, const scalar* Su) {
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    psi.updateGhosts();
    const Array<int> kinds = boundaryKinds(psi);
    const label nf = ctx.nFaces();
    Array<scalar> phiBD(nf);
    {
        scalar* bd = phiBD.data();
        scalar* pp = phiPsi.values().data();
        const scalar* ph = phi.values().data();
        const scalar* pi = psi.internal().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (f < v.m.nInternalFaces) {
                    bd[f] = ph[f] * (ph[f] >= 0 ? pi[v.m.owner[f]] : pi[v.m.neighbour[f]]);
                } else {
                    bd[f] = pp[f];
                }
                pp[f] -= bd[f];
            });
    }
    LimiterArgs a{psi.internal().data(),
                  psi.boundary().data(),
                  psi0.data(),
                  phiBD.data(),
                  nullptr,
                  phiPsi.values().data(),
                  kinds.data(),
                  rDeltaT,
                  psiMax,
                  psiMin,
                  rDeltaTc,
                  Sp,
                  Su};
    a.psiMaxc = psiMaxCells;
    Array<scalar> lambda;
    if (c.foundation)
        limiterFoundation(ctx, a, c, lambda);
    else
        limiter(ctx, a, c, lambda);
    scalar* pp = phiPsi.values().data();
    const scalar* lam = lambda.data();
    parallel_for(nf, VELA_LAMBDA(label f) { pp[f] *= lam[f]; });
}

void limitCorrBD(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phiBD,
                 surfaceScalarField& psiPhi, scalar psiMax, scalar psiMin, const Controls& c, const scalar* Sp,
                 const scalar* Su, const scalar* psiMaxCells) {
    const FvContext& ctx = psi.context();
    if (!c.foundation) throw std::logic_error("MULES limitCorrBD: OpenFOAM Foundation controls only");
    psi.updateGhosts();
    const Array<int> kinds = boundaryKinds(psi);
    const label nf = ctx.nFaces();
    {
        scalar* pp = psiPhi.values().data();
        const scalar* bd = phiBD.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { pp[f] -= bd[f]; });
    }
    LimiterArgs a{psi.internal().data(),
                  psi.boundary().data(),
                  psi0.data(),
                  phiBD.values().data(),
                  nullptr,
                  psiPhi.values().data(),
                  kinds.data(),
                  rDeltaT,
                  psiMax,
                  psiMin,
                  nullptr,
                  Sp,
                  Su};
    a.psiMaxc = psiMaxCells;
    Array<scalar> lambda;
    limiterFoundation(ctx, a, c, lambda);
    scalar* pp = psiPhi.values().data();
    const scalar* lam = lambda.data();
    parallel_for(nf, VELA_LAMBDA(label f) { pp[f] *= lam[f]; });
}

Array<scalar> explicitLimiter(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT,
                              const surfaceScalarField& phiBD, const surfaceScalarField& phiCorr, scalar psiMax,
                              scalar psiMin, const Controls& c) {
    psi.updateGhosts();
    const Array<int> kinds = boundaryKinds(psi);
    LimiterArgs a{psi.internal().data(),
                  psi.boundary().data(),
                  psi0.data(),
                  phiBD.values().data(),
                  nullptr,
                  phiCorr.values().data(),
                  kinds.data(),
                  rDeltaT,
                  psiMax,
                  psiMin,
                  nullptr,
                  nullptr,
                  nullptr};
    Array<scalar> lambda;
    limiter(psi.context(), a, c, lambda);
    return lambda;
}

namespace {
constexpr int kMaxPhases = 16;
struct CorrPtrs {
    scalar* p[kMaxPhases];
    int n;
};
}  // namespace

void limitSum(const std::vector<surfaceScalarField*>& phiCorrs) {
    if (phiCorrs.empty()) return;
    if (phiCorrs.size() > static_cast<std::size_t>(kMaxPhases))
        throw std::runtime_error("MULES limitSum: at most 16 phases are supported");
    CorrPtrs c{};
    c.n = static_cast<int>(phiCorrs.size());
    for (int i = 0; i < c.n; ++i) c.p[i] = phiCorrs[i]->values().data();
        // Boundary corrections are zero except on coupled faces, so the same
        // rule applies to every face.
#ifdef VELA_SINGLE_PRECISION
    const scalar vSmall = 1e-37f;  // OpenFOAM VSMALL (float)
#else
    const scalar vSmall = 1e-300;  // OpenFOAM VSMALL (double)
#endif
    parallel_for(
        phiCorrs[0]->context().nFaces(), VELA_LAMBDA(label f) {
            scalar sumPos = 0, sumNeg = 0;
            for (int i = 0; i < c.n; ++i) {
                const scalar x = c.p[i][f];
                if (x > 0) {
                    sumPos += x;
                } else {
                    sumNeg += x;
                }
            }
            const scalar sum = sumPos + sumNeg;
            if (sum > 0 && sumPos > vSmall) {
                const scalar lambda = -sumNeg / sumPos;
                for (int i = 0; i < c.n; ++i)
                    if (c.p[i][f] > 0) c.p[i][f] *= lambda;
            } else if (sum < 0 && sumNeg < -vSmall) {
                const scalar lambda = -sumPos / sumNeg;
                for (int i = 0; i < c.n; ++i)
                    if (c.p[i][f] < 0) c.p[i][f] *= lambda;
            }
        });
}

void explicitUpdate(volScalarField& psi, const Array<scalar>& psi0, scalar rDeltaT, const surfaceScalarField& phiPsi,
                    const scalar* Sp, const scalar* Su, const scalar* rDeltaTc) {
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    const Array<int> kinds = boundaryKinds(psi);
    const scalar* Vi = Vsc(ctx);
    // A deforming mesh scales the old value by Vsc0/Vsc (OpenFOAM's
    // MULES::explicitSolve); a static or rigidly moving one has V0 == V.
    static const bool staticOld = std::getenv("VELA_MULES_EXPLICIT_STATIC_OLD") != nullptr;
    const bool moving = !staticOld && v.m.V0 != v.m.V;
    const scalar* Vsc0 = moving && tlVsc0 ? tlVsc0 : v.m.V0;
    scalar* p = psi.internal().data();
    const scalar* p0 = psi0.data();
    const scalar* pp = phiPsi.values().data();
    const int* k = kinds.data();
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label cell) {
            scalar s = 0;
            for (label j = v.m.cellFaceOffsets[cell]; j < v.m.cellFaceOffsets[cell + 1]; ++j) {
                const label f = v.m.cellFaces[j];
                if (f < v.m.nInternalFaces) {
                    s += v.m.owner[f] == cell ? pp[f] : -pp[f];
                } else if (k[f - v.m.nInternalFaces] != kSkip) {
                    s += pp[f];
                }
            }
            s /= Vi[cell];
            const scalar rdt = rDeltaTc ? rDeltaTc[cell] : rDeltaT;
            const scalar p0r = moving ? Vsc0[cell] * p0[cell] * rdt / Vi[cell] : p0[cell] * rdt;
            if (Sp || Su) {
                const scalar su = Su ? Su[cell] : scalar(0);
                const scalar sp = Sp ? Sp[cell] : scalar(0);
                p[cell] = (p0r + su - s) / (rdt - sp);
            } else {
                p[cell] = (p0r - s) / rdt;
            }
        });
    psi.correctBoundaryConditions();
}

namespace {

// V0 + f (V - V0) per cell. A free function: nvcc allows no device lambda in
// a constructor.
void interpolateVolumes(label nc, const scalar* V0, const scalar* V, scalar f, scalar* out) {
    parallel_for(nc, VELA_LAMBDA(label c) { out[c] = V0[c] + f * (V[c] - V0[c]); });
}

}  // namespace

SubCycleVolumes::SubCycleVolumes(const FvContext& ctx, double tFrac, double t0Frac) : prevV_(tlVsc), prevV0_(tlVsc0) {
    const FvView v = ctx.view();
    if (v.m.V0 == v.m.V) return;
    constexpr double small = 1e-15;
    const label nc = ctx.nCells();
    const scalar* V = v.m.V;
    const scalar* V0 = v.m.V0;
    if (tFrac < 1 - small) {
        V_ = Array<scalar>(nc);
        interpolateVolumes(nc, V0, V, static_cast<scalar>(tFrac), V_.data());
        tlVsc = V_.data();
    } else {
        tlVsc = nullptr;
    }
    if (t0Frac > small) {
        V0_ = Array<scalar>(nc);
        interpolateVolumes(nc, V0, V, static_cast<scalar>(t0Frac), V0_.data());
        tlVsc0 = V0_.data();
    } else {
        tlVsc0 = nullptr;
    }
}

const scalar* Vsc(const FvContext& ctx) {
    const FvView v = ctx.view();
    return v.m.V0 != v.m.V && tlVsc ? tlVsc : v.m.V;
}

SubCycleVolumes::~SubCycleVolumes() {
    tlVsc = prevV_;
    tlVsc0 = prevV0_;
}

}  // namespace vela::fv::mules
