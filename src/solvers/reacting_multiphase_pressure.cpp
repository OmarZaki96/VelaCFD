// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingMultiphaseEulerFoam cases: the N-phase pressure corrector.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

// MomentumTransferPhaseSystem::partialElimination(f): per cell (or face) the
// drag system A x = b with A_ii = 1 and A_ij = -rAU_i K_ij (KdByA, or its
// interpolate phiKd on the faces), decomposed in v1912's order (no pivoting,
// row i scaled after the rows below it took its unscaled entries), then
// forward and back substitution on the phases' velocities or fluxes.
constexpr int kMaxPePhases = 8;
template <class T>
struct PeSystem {
    int n = 0;
    const scalar* a[kMaxPePhases][kMaxPePhases] = {};
    T* x[kMaxPePhases] = {};
    // Optional, per phase: entries with mask 0 keep their values (v1912's
    // arithmetic on fixed-value boundary faces does nothing).
    const scalar* mask[kMaxPePhases] = {};
    // Stationary phases: their rows are not solved (the values stay zero).
    bool fixed[kMaxPePhases] = {};
};

template <class T>
void partialEliminationSolve(label count, const PeSystem<T>& s) {
    parallel_for(
        count, VELA_LAMBDA(label k) {
            const int n = s.n;
            scalar A[kMaxPePhases][kMaxPePhases];
            T X[kMaxPePhases];
            for (int i = 0; i < n; ++i) {
                X[i] = s.x[i][k];
                for (int j = 0; j < n; ++j) A[i][j] = i == j ? scalar(1) : s.a[i][j] ? s.a[i][j][k] : scalar(0);
            }
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j) {
                    A[i][j] = A[i][j] / A[i][i];
                    for (int m = i + 1; m < n; ++m) A[j][m] = A[j][m] - A[j][i] * A[i][m];
                }
            bool on[kMaxPePhases];
            for (int i = 0; i < n; ++i) on[i] = !s.fixed[i] && (!s.mask[i] || s.mask[i][k] != 0);
            for (int i = 1; i < n; ++i)
                for (int j = 0; j < i && on[i]; ++j) X[i] = X[i] - A[i][j] * X[j];
            for (int i = n - 1; i >= 0; --i) {
                if (!on[i]) continue;
                for (int j = n - 1; j > i; --j) X[i] = X[i] - A[i][j] * X[j];
                X[i] = X[i] / A[i][i];
            }
            for (int i = 0; i < n; ++i) s.x[i][k] = X[i];
        });
}

}  // namespace

// ============================================================== pressure

void TwoPhaseEulerSolver::correctPressureMultiphaseN(const std::vector<PhaseTransfer>& pt, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const RDt rt = rdt();
    const label* own = v.m.owner;
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    const int np = nPhases();
    const std::size_t nps = phases_.size();
    const bool mrf = !mrf_->empty();

    // alphaf_i = interpolate(alpha_i).
    std::vector<fv::surfaceScalarField> af;
    for (const Phase& ph : phases_) af.push_back(fv::fvc::interpolate(*ph.alpha));

    // rAU_i = 1/(A_i + byDt(max(residualAlpha - alpha, 0) rho)),
    // alpharAUf_i = interpolate(max(alpha, residualAlpha) rAU_i).
    std::vector<std::unique_ptr<fv::volScalarField>> rAU(nps);
    std::vector<std::unique_ptr<fv::surfaceScalarField>> alpharAUf(nps);
    // faceMomentum (pUf/pEqn.H): rAUf_i = 1/(byDt(alphaRho0f_i) +
    // interpolate(A_i) + AFf_i), alpharAUf_i = max(alphaf_i, residualAlpha_i)
    // rAUf_i.
    const bool face = faceMomentum_;
    std::vector<std::unique_ptr<fv::surfaceScalarField>> rAUfi, aRho0f;
    if (face) {
        multiphaseFaceCoefficients(rAUfi, aRho0f);
        for (int i = 0; i < np; ++i) {
            alpharAUf[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "alpharAUf", scalar(0));
            scalar* o = alpharAUf[I(i)]->values().data();
            const scalar* a = af[I(i)].values().data();
            const scalar* r = rAUfi[I(i)]->values().data();
            const scalar ra = phases_[I(i)].residualAlpha;
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = maxS(a[f], ra) * r[f]; });
        }
    }
    for (int i = 0; i < np && !face; ++i) {
        const Phase& ph = phases_[I(i)];
        rAU[I(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "rAU." + ph.name));
        if (ph.stationary) {
            // fillFields: rAU and alpharAUf zero.
            const SW o = wr(*rAU[I(i)]);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(0); });
            alpharAUf[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "alpharAUf", scalar(0));
            continue;
        }
        const Array<scalar> A = UEqn_[I(i)]->A();
        const scalar* pa = A.data();
        const SP al = rd(*ph.alpha);
        const SP rho = rd(*ph.thermo->rhoField());
        const scalar ra = ph.residualAlpha;
        {
            const SW o = wr(*rAU[I(i)]);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const scalar Ak = pa[b ? own[ni + k] : k];
                    o(k, b) = scalar(1) / (Ak + rt.byDt(maxS(ra - al(k, b), scalar(0)) * rho(k, b), k, b));
                });
        }
        fv::volScalarField x = calculated(ctx, "alpharAU");
        {
            const SP rr = rd(*rAU[I(i)]);
            const SW ox = wr(x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { ox(k, b) = maxS(al(k, b), ra) * rr(k, b); });
        }
        alpharAUf[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
    }

    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    const label nCorr = pd ? pd->getOrDefault<label>("nCorrectors", 1) : 1;
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");

    // Explicit force fluxes (lift, wall lubrication), once before the loop.
    std::vector<std::unique_ptr<fv::surfaceScalarField>> phiF;
    if (face)
        multiphaseFaceForceFluxes(rAUfi, phiF);
    else
        multiphaseForceFluxes(rAU, phiF);

    for (label corr = 1; corr <= nCorr; ++corr) {
        const bool finalCorr = corr == nCorr;
        for (int i = 0; i < np; ++i) continuityErrors(i);
        mixtureDensity();
        pRghFromP();
        // MRF.correctBoundaryFlux: the fixed boundary fluxes of each phase
        // from its velocity, relative to the rotating frames.
        if (nb > 0)
            for (Phase& ph : phases_) {
                if (ph.stationary) continue;
                Array<scalar> fb(nb);
                scalar* o = fb.data();
                const Vec3* ub = ph.U->boundary().data();
                parallel_for(nb, VELA_LAMBDA(label b) { o[b] = dot(v.m.Sf[ni + b], ub[b]); });
                if (mrf) mrf_->makeRelativeBoundary(fb);
                scalar* pf = ph.phi->values().data();
                const scalar* fx = ph.phiFixed.data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0) pf[ni + b] = o[b];
                    });
            }
        if (!hasPRghOld_) {
            pRghOld_ = p.internal().clone();
            hasPRghOld_ = true;
        }

        // phigF_i = alpharAUf_i (ghSnGradRho - interpolate(rho_i - rho) (g & Sf)
        // - surfaceTension_i |Sf|) (laminar phases have no phase pressure).
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        std::vector<std::unique_ptr<fv::surfaceScalarField>> phig(nps);
        for (int i = 0; i < np; ++i) {
            const Phase& ph = phases_[I(i)];
            fv::volScalarField dr = calculated(ctx, "rhoDiff");
            {
                const SP a = rd(*ph.thermo->rhoField());
                const SP m = rd(*rho_);
                const SW o = wr(dr);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) - m(k, b); });
            }
            const fv::surfaceScalarField drf = fv::fvc::interpolate(dr);
            Array<scalar> st;
            const bool hasSt = surfaceTensionFlux(i, st);
            phig[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "phigF." + ph.name, scalar(0));
            scalar* o = phig[I(i)]->values().data();
            const scalar* ar = alpharAUf[I(i)]->values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* d = drf.values().data();
            const scalar* sp = hasSt ? st.data() : nullptr;
            const scalar* pF = phiF[I(i)] ? phiF[I(i)]->values().data() : nullptr;
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    const scalar x = ghs - d[f] * dot(g, v.m.Sf[f]);
                    o[f] = ar[f] * (sp ? x - sp[f] * v.m.magSf[f] : x);
                    if (pF) o[f] += pF[f];
                });
        }

        std::vector<std::unique_ptr<fv::volVectorField>> HbyA(nps);
        std::vector<std::unique_ptr<fv::surfaceScalarField>> phiHbyAi(nps);
        // partialElimination: the explicit drag fluxes, subtracted from the
        // mixture flux only (alphaf_i phiKdPhi_i).
        std::vector<std::unique_ptr<fv::surfaceScalarField>> kdPhiPE(nps);
        if (face) {
            // phiHbyA_i = rAUf_i (flux(H_i) + alphaRho0f_i
            // byDt(MRF.absolute(phi_i.oldTime()))) - phigF_i, then -=
            // phiKdPhif_i = sum -rAUf_i Kdf MRF.absolute(phi_o) (pairs).
            std::vector<Array<scalar>> phiAbs(nps);
            for (int i = 0; i < np; ++i) {
                phiAbs[I(i)] = phases_[I(i)].phi->values().clone();
                if (mrf) mrf_->makeAbsolute(phiAbs[I(i)]);
            }
            for (int i = 0; i < np; ++i) {
                const Phase& ph = phases_[I(i)];
                if (ph.stationary) {
                    // fillFields: phiHbyA zero.
                    phiHbyAi[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "phiHbyA." + ph.name, scalar(0));
                    continue;
                }
                const Array<Vec3> H = UEqn_[I(i)]->H();
                fv::volVectorField Hv = calculatedV(ctx, "H");
                {
                    const Vec3* h = H.data();
                    const VW o = wr(Hv);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = h[b ? own[ni + k] : k]; });
                }
                evaluateSymmetryPatches(Hv);
                const fv::surfaceScalarField fH = fv::fvc::flux(Hv);
                Array<scalar> p0 = ph.phi0.clone();
                if (mrf) mrf_->makeAbsolute(p0);
                phiHbyAi[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "phiHbyA." + ph.name, scalar(0));
                scalar* o = phiHbyAi[I(i)]->values().data();
                const scalar* r = rAUfi[I(i)]->values().data();
                const scalar* ar = aRho0f[I(i)]->values().data();
                const scalar* q0 = p0.data();
                const scalar* fh = fH.values().data();
                const scalar* pg = phig[I(i)]->values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        o[f] = v.active(f) != 0 ? r[f] * (fh[f] + ar[f] * (q0[f] / dt)) - pg[f] : scalar(0);
                    });
            }
            for (int i = 0; i < np; ++i) {
                // Stationary phases: rAUf is zero, so is their phiKdPhif.
                if (phases_[I(i)].stationary) continue;
                bool first = true;
                fv::surfaceScalarField kdPhi(ctx, "phiKdPhif", scalar(0));
                for (std::size_t q = 0; q < mpairs_.size(); ++q) {
                    if (!mKdf_[q]) continue;
                    const MPair& pr = mpairs_[q];
                    if (pr.a != i && pr.b != i) continue;
                    const int o2 = pr.a == i ? pr.b : pr.a;
                    scalar* o = kdPhi.values().data();
                    const scalar* r = rAUfi[I(i)]->values().data();
                    const scalar* k = mKdf_[q]->values().data();
                    const scalar* fo = phiAbs[I(o2)].data();
                    if (first)
                        parallel_for(
                            nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ((-r[f]) * k[f]) * fo[f] : scalar(0); });
                    else
                        parallel_for(
                            nf, VELA_LAMBDA(label f) {
                                if (v.active(f) != 0) o[f] = o[f] + ((-r[f]) * k[f]) * fo[f];
                            });
                    first = false;
                }
                if (first) continue;
                if (partialElimination_) {
                    // Partial elimination: only the mixture flux takes it.
                    kdPhiPE[I(i)] = std::make_unique<fv::surfaceScalarField>(std::move(kdPhi));
                    continue;
                }
                scalar* o = phiHbyAi[I(i)]->values().data();
                const scalar* kp = kdPhi.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) != 0) o[f] = o[f] - kp[f];
                    });
            }
        }
        if (!face) {
        // HbyA_i = rAU_i (H_i + byDt(max(residualAlpha - alpha, 0) rho) U_i.oldTime());
        // the faces of U's fixed conditions keep U's values.
        for (int i = 0; i < np; ++i) {
            const Phase& ph = phases_[I(i)];
            HbyA[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "HbyA." + ph.name));
            if (ph.stationary) continue;  // fillFields: zero
            const Array<Vec3> H = UEqn_[I(i)]->H();
            const Vec3* hh = H.data();
            const SP al = rd(*ph.alpha);
            const SP rho = rd(*ph.thermo->rhoField());
            const SP r = rd(*rAU[I(i)]);
            const VP u0 = {ph.U->oldTime().data(), ph.U0B.data()};
            const scalar ra = ph.residualAlpha;
            fv::volVectorField& Hb = *HbyA[I(i)];
            Hb.boundary() = ph.U->boundary().clone();
            Array<Vec3> tb(nb);
            const VW o = {Hb.internal().data(), tb.data()};
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const Vec3 Hk = hh[b ? own[ni + k] : k];
                    o(k, b) = r(k, b) * (Hk + rt.byDt(maxS(ra - al(k, b), scalar(0)) * rho(k, b), k, b) * u0(k, b));
                });
            assignBoundaryLike(*ph.U, Hb.boundary().data(), tb);
            evaluateSymmetryPatches(Hb);
        }

        // ddtCorrByA_i = -pos0(alphafBar_i - 0.99) (phi_i.oldTime() -
        // flux(U_i.oldTime())) interpolate(byDt(alpha0 rho0 rAU_i)), zero on
        // the boundary; alphafBar_i = interpolate(average(interpolate(alpha_i))).
        std::vector<Array<scalar>> bar(nps);
        for (int i = 0; i < np; ++i) {
            fv::volScalarField avg(ctx, "average(alphaf)", scalar(0), "zeroGradient");
            const scalar* a = af[I(i)].values().data();
            scalar* o = avg.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar sn = 0, sd = 0;
                    for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                        const label f = v.m.cellFaces[k];
                        if (f >= ni && v.boundaryActive[f - ni] == 0) continue;
                        sn += v.m.magSf[f] * a[f];
                        sd += v.m.magSf[f];
                    }
                    o[c] = sn / sd;
                });
            avg.correctBoundaryConditions();
            const fv::surfaceScalarField x = fv::fvc::interpolate(avg);
            bar[I(i)] = x.values().clone();
        }

        // phiHbyA_i = flux(HbyA_i) - phigF_i - ddtCorrByA_i; the correction
        // takes MRF.absolute(phi_i.oldTime()).
        for (int i = 0; i < np; ++i) {
            const Phase& ph = phases_[I(i)];
            if (ph.stationary) {
                phiHbyAi[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "phiHbyA." + ph.name, scalar(0));
                continue;
            }
            phiHbyAi[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*HbyA[I(i)]));
            fv::volVectorField U0 = calculatedV(ctx, "U0");
            U0.internal() = ph.U->oldTime().clone();
            U0.boundary() = ph.U0B.clone();
            const fv::surfaceScalarField flU0 = fv::fvc::flux(U0);
            fv::volScalarField arrDt = calculated(ctx, "byDt(alphaRhorAU0)");
            {
                const SP a0 = rd(ph.alpha0, ph.alpha0B);
                const SP r0 = rd(ph.rho0, ph.rho0B);
                const SP r = rd(*rAU[I(i)]);
                const SW o = wr(arrDt);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = rt.byDt(a0(k, b) * r0(k, b) * r(k, b), k, b); });
            }
            const fv::surfaceScalarField wf = fv::fvc::interpolate(arrDt);
            scalar* o = phiHbyAi[I(i)]->values().data();
            const scalar* w = wf.values().data();
            Array<scalar> phi0a = ph.phi0.clone();
            if (mrf) mrf_->makeAbsolute(phi0a);
            const scalar* phi0 = phi0a.data();
            const scalar* fu0 = flU0.values().data();
            const scalar* pg = phig[I(i)]->values().data();
            const scalar* bi = bar[I(i)].data();
            // phiCorrCoeff is zero on cyclicAMI faces too (v1912
            // MomentumTransferPhaseSystem::ddtCorrByAs).
            const scalar* gm = ddtCorrGhostMask();
            const label npi = mesh_->nPolyInternalFaces();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    scalar coeff = f < ni && bi[f] - scalar(0.99) >= 0 ? scalar(1) : scalar(0);
                    if (gm != nullptr && f >= npi && f < ni) coeff *= gm[f - npi];
                    const scalar ddtCorr = (-coeff * (phi0[f] - fu0[f])) * w[f];
                    o[f] = (o[f] - pg[f]) - ddtCorr;
                });
        }

        // Explicit drag (the momentum equations' K of each pair):
        // KdUByA_i = sum -rAU_i K U_o, phiKdPhi_i = sum -interpolate(rAU_i K)
        // MRF.absolute(phi_o); HbyA_i -= KdUByA_i, phiHbyA_i -= phiKdPhi_i.
        std::vector<Array<scalar>> phiAbs(nps);
        for (int i = 0; i < np; ++i) {
            phiAbs[I(i)] = phases_[I(i)].phi->values().clone();
            if (mrf) mrf_->makeAbsolute(phiAbs[I(i)]);
        }
        for (int i = 0; i < np; ++i) {
            const std::vector<std::pair<const fv::volScalarField*, int>>& drags = pt[I(i)].drags;
            if (drags.empty() || phases_[I(i)].stationary) continue;
            fv::volVectorField kdU = calculatedV(ctx, "KdUByA");
            fv::surfaceScalarField kdPhi(ctx, "phiKdPhi", scalar(0));
            for (std::size_t q = 0; q < drags.size(); ++q) {
                const Phase& po = phases_[I(drags[q].second)];
                const bool first = q == 0;
                fv::volScalarField rk = calculated(ctx, "rAUKd");
                {
                    const SP r = rd(*rAU[I(i)]);
                    const SP k = rd(*drags[q].first);
                    const SW o = wr(rk);
                    cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = r(j, b) * k(j, b); });
                }
                {
                    const SP x = rd(rk);
                    const VP uo = rd(*po.U);
                    const VW o = wr(kdU);
                    cellsAndFaces(
                        ctx, VELA_LAMBDA(label j, bool b) {
                            const Vec3 t = -(x(j, b) * uo(j, b));
                            o(j, b) = first ? t : o(j, b) + t;
                        });
                }
                const fv::surfaceScalarField rkf = fv::fvc::interpolate(rk);
                scalar* o = kdPhi.values().data();
                const scalar* x = rkf.values().data();
                const scalar* fo = phiAbs[I(drags[q].second)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        const scalar t = v.active(f) != 0 ? -(x[f] * fo[f]) : scalar(0);
                        o[f] = first ? t : o[f] + t;
                    });
            }
            if (partialElimination_) {
                kdPhiPE[I(i)] = std::make_unique<fv::surfaceScalarField>(std::move(kdPhi));
                continue;
            }
            {
                const Array<scalar>& upd = reactingArithmeticFaces(*phases_[I(i)].U);
                const scalar* u = upd.data();
                const VP kd = rd(kdU);
                const VW o = wr(*HbyA[I(i)]);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label j, bool b) {
                        if (b && u[j] == 0) return;
                        o(j, b) = o(j, b) - kd(j, b);
                    });
            }
            scalar* o = phiHbyAi[I(i)]->values().data();
            const scalar* kp = kdPhi.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] = o[f] - kp[f];
                });
        }
        }  // !face

        // phiHbyA = sum alphaf_i phiHbyA_i (relative to the rotating frames);
        // rAUf = mag(sum alphaf_i alpharAUf_i).
        fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(0));
        for (int i = 0; i < np; ++i) {
            scalar* o = phiHbyA.values().data();
            scalar* orf = rAUf.values().data();
            const scalar* a = af[I(i)].values().data();
            const scalar* h = phiHbyAi[I(i)]->values().data();
            const scalar* r = alpharAUf[I(i)]->values().data();
            const bool last = i == np - 1;
            // The first phase sets the sums and the others add to them: two
            // kernels, since nvcc 12.6 never finishes compiling this kernel
            // when the choice is made inside it.
            if (i == 0) {
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        const bool on = v.active(f) != 0;
                        o[f] = on ? a[f] * h[f] : scalar(0);
                        const scalar x = on ? a[f] * r[f] : scalar(0);
                        orf[f] = last ? absS(x) : x;
                    });
            } else {
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        const bool on = v.active(f) != 0;
                        o[f] = on ? o[f] + a[f] * h[f] : scalar(0);
                        const scalar x = on ? orf[f] + a[f] * r[f] : scalar(0);
                        orf[f] = last ? absS(x) : x;
                    });
            }
        }
        for (int i = 0; i < np; ++i) {
            if (!kdPhiPE[I(i)]) continue;
            scalar* o = phiHbyA.values().data();
            const scalar* a = af[I(i)].values().data();
            const scalar* kp = kdPhiPE[I(i)]->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] = o[f] - a[f] * kp[f];
                });
        }
        if (mrf) mrf_->makeRelative(phiHbyA);
        // fixedFluxPressure: snGrad = (phiHbyA - sum alphaf_i phi_i)/(|Sf| rAUf).
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
            if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
            const label s0 = mp->start();
            const scalar* ph = phiHbyA.values().data();
            const scalar* ra = rAUf.values().data();
            Array<scalar> phib(mp->size());
            scalar* pb = phib.data();
            for (int j = 0; j < np; ++j) {
                const scalar* a = af[I(j)].values().data();
                const scalar* fj = phases_[I(j)].phi->values().data();
                const bool first = j == 0;
                parallel_for(
                    mp->size(), VELA_LAMBDA(label k) {
                        const label f = s0 + k;
                        pb[k] = first ? a[f] * fj[f] : pb[k] + a[f] * fj[f];
                    });
            }
            scalar* g = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    g[k] = (ph[f] - pb[k]) / (v.m.magSf[f] * ra[f]);
                });
        }

        // The compressibility parts (the conditions updated first, as the
        // matrix constructors of OpenFOAM do: prghPressure and
        // prghTotalPressure take their values).
        p.updateCoeffs();
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* pp = dynamic_cast<fv::PrghPressurePatchField*>(&p.patchField(i));
            if (!pp || pp->size() == 0) continue;
            const scalar* rv = pp->refValue().data();
            scalar* pb = p.boundary().data() + pp->boundaryStart();
            parallel_for(pp->size(), VELA_LAMBDA(label k) { pb[k] = rv[k]; });
        }
        std::vector<Array<scalar>> dc(nps), sc(nps);
        for (int i = 0; i < np; ++i) {
            phaseCompressibility(i, dc[I(i)], sc[I(i)], finalIter);
            addOptionMassToPressure(i, sc[I(i)]);
            // pEqnComp_i -= dmdt_i/rho_i (the phase-change pairs).
            // (PhaseTransferPhaseSystem, PopulationBalancePhaseSystem: the
            // pDmdt of the velocity group pairs.)
            Array<scalar> md;
            if (phaseMassTransferDmdt(i, md)) {
                scalar* S = sc[I(i)].data();
                const scalar* m = md.data();
                const scalar* r = phases_[I(i)].thermo->rhoField()->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (m[c] / r[c]); });
            }
        }
        const Array<scalar> pRgh0 = p.internal().clone();
        const Array<scalar> pRgh0B = p.boundary().clone();

        const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            const bool finalNonOrth = nonOrth == nNonOrth;
            // pEqnIncomp = div(phiHbyA) - laplacian(rAUf, p_rgh); pEqn =
            // pEqnIncomp + pEqnComp_1 + pEqnComp_2 + ...
            fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
            M.negate();
            // (The compressibility parts only change the diagonal and the
            // source, so M's face fluxes stay those of pEqnIncomp.)
            std::unique_ptr<fv::fvScalarMatrix> Mt;
            if (transonic_) {
                M.addSource(divPhiHbyA.internal(), -1);
                std::vector<const Array<scalar>*> srcs;
                for (int i = 0; i < np; ++i) srcs.push_back(&sc[I(i)]);
                Mt = transonicPressureMatrix(M, srcs, true);
            } else {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* dv = divPhiHbyA.internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * dv[c]; });
                for (int i = 0; i < np; ++i) {
                    const scalar* a = dc[I(i)].data();
                    const scalar* sa = sc[I(i)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            D[c] = D[c] + a[c];
                            S[c] = S[c] + sa[c];
                        });
                }
            }
            // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
            (void)finalIter;
            const bool finalInner = finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            logSolve((Mt ? *Mt : M).solve(linearSolver(finalInner ? pName + "Final" : pName)));
            profileMark("pressure solve");
            if (!finalNonOrth) continue;

            // phi = phiHbyA + pEqnIncomp.flux(); mSfGradp = flux/rAUf.
            const auto fl = M.flux();
            fv::surfaceScalarField mSfGradp(ctx, "mSfGradp", scalar(0));
            {
                const scalar* a = phiHbyA.values().data();
                const scalar* b = fl.values().data();
                const scalar* ra = rAUf.values().data();
                scalar* out = phi_->values().data();
                scalar* m = mSfGradp.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        out[f] = v.active(f) != 0 ? a[f] + b[f] : scalar(0);
                        m[f] = v.active(f) != 0 ? b[f] / ra[f] : scalar(0);
                    });
            }
            for (int i = 0; i < np; ++i) {
                Phase& ph = phases_[I(i)];
                if (ph.stationary) continue;
                // phi_i = phiHbyA_i + alpharAUf_i mSfGradp (fixed faces keep theirs).
                {
                    const scalar* h = phiHbyAi[I(i)]->values().data();
                    const scalar* r = alpharAUf[I(i)]->values().data();
                    const scalar* m = mSfGradp.values().data();
                    const scalar* fx = ph.phiFixed.data();
                    scalar* o = ph.phi->values().data();
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) == 0) return;
                            if (f >= ni && fx[f - ni] != 0) return;
                            o[f] = h[f] + r[f] * m[f];
                        });
                }
                // divU_i = -(pEqnComp_i & p_rgh).
                ph.divU = Array<scalar>(nc);
                {
                    scalar* g = ph.divU.data();
                    const Array<scalar> ci = compressibilityApply(i, dc[I(i)], sc[I(i)]);
                    const scalar* m = ci.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { g[c] = -m[c]; });
                }
            }
            if (partialElimination_ && face) partialEliminationFaces(rAUfi);
            // faceMomentum: U_i = reconstruct(MRF.absolute(phi_i)).
            for (int i = 0; i < np && face; ++i) {
                Phase& ph = phases_[I(i)];
                if (ph.stationary) continue;
                fv::surfaceScalarField q(ctx, ph.phi->name(), scalar(0));
                q.values() = ph.phi->values().clone();
                if (mrf) mrf_->makeAbsolute(q);
                const fv::volVectorField rec = fv::fvc::reconstruct(q, emulateV1912Aliasing());
                ph.U->internal() = rec.internal().clone();
                assignBoundary(*ph.U, rec.boundary());
            }
            // U_i = HbyA_i + reconstruct(alpharAUf_i mSfGradp - phigF_i).
            for (int i = 0; i < np && !face; ++i) {
                Phase& ph = phases_[I(i)];
                if (ph.stationary) continue;
                fv::surfaceScalarField q(ctx, "alpharAUfmSfGradp-phigF", scalar(0));
                {
                    scalar* o = q.values().data();
                    const scalar* r = alpharAUf[I(i)]->values().data();
                    const scalar* m = mSfGradp.values().data();
                    const scalar* pg = phig[I(i)]->values().data();
                    parallel_for(
                        nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * m[f] - pg[f] : scalar(0); });
                }
                const fv::volVectorField rec = fv::fvc::reconstruct(q, emulateV1912Aliasing());
                const VP h = rd(*HbyA[I(i)]);
                const VP rc = rd(rec);
                Array<Vec3> tb(nb);
                const VW o = {ph.U->internal().data(), tb.data()};
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = h(k, b) + rc(k, b); });
                assignBoundary(*ph.U, tb);
            }
            if (partialElimination_ && !face) partialEliminationCells(pt, rAU);
            for (Phase& ph : phases_)
                if (!ph.stationary) ph.U->correctBoundaryConditions();
            mixtureVelocity();
        }

        // p = max(p_rgh + rho gh, pMin); p_rgh = p - rho gh.
        {
            const scalar pMin = pMin_;
            const SP pr = rd(p);
            const SP r = rd(*rho_);
            const SP gh = rd(*gh_);
            Array<scalar> tb(nb);
            const SW o = {pStatic_->internal().data(), tb.data()};
            const scalar pRef = foundationPRef_;
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(pr(k, b) + r(k, b) * gh(k, b) + pRef, pMin); });
            assignBoundary(*pStatic_, tb);
        }
        pRghFromP();
        // rho_i += psi_i (p_rgh - p_rgh_0)
        for (Phase& ph : phases_) {
            thermo::FluidThermo& th = *ph.thermo;
            Array<scalar> dcell(nc), db(nb);
            scalar* oc = dcell.data();
            scalar* ob = db.data();
            const scalar* psc = th.psi().internal().data();
            const scalar* psb = th.psi().boundary().data();
            const scalar* pi = p.internal().data();
            const scalar* pb = p.boundary().data();
            const scalar* qi = pRgh0.data();
            const scalar* qb = pRgh0B.data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * (pi[c] - qi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = psb[b] * (pb[b] - qb[b]); });
            th.correctRho(dcell, db, -std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max());
        }
        mixtureDensity();
        pRghFromP();
        p.correctBoundaryConditions();
    }
}

void TwoPhaseEulerSolver::partialEliminationCells(const std::vector<PhaseTransfer>& pt,
                                                  const std::vector<std::unique_ptr<fv::volScalarField>>& rAU) {
    // KdByA_ij = -rAU_i K (cells and boundary faces), phiKd_ij =
    // interpolate(KdByA_ij); the velocities (cells, and the boundary faces
    // v1912's field arithmetic changes) and the fluxes (all faces).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const int np = nPhases();
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    if (np > kMaxPePhases)
        io::refuse("reactingPartialElimination", "PIMPLE partialElimination with more than " +
                                                     std::to_string(kMaxPePhases) + " phases is not implemented");
    log_ << "Inverting drag systems: ";
    std::vector<std::unique_ptr<fv::volScalarField>> kd;
    std::vector<fv::surfaceScalarField> kdf;
    PeSystem<Vec3> cu, bu;
    PeSystem<scalar> fp;
    cu.n = bu.n = fp.n = np;
    std::vector<int> slot(I(np * np), -1);
    for (int i = 0; i < np; ++i)
        for (const auto& [K, o] : pt[I(i)].drags) {
            auto x = std::make_unique<fv::volScalarField>(calculated(ctx, "KdByA"));
            const SP r = rd(*rAU[I(i)]);
            const SP k = rd(*K);
            const SW w = wr(*x);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { w(j, b) = -(r(j, b) * k(j, b)); });
            slot[I(i * np + o)] = static_cast<int>(kd.size());
            kd.push_back(std::move(x));
        }
    kdf.reserve(kd.size());
    for (const auto& x : kd) kdf.push_back(fv::fvc::interpolate(*x));
    for (int i = 0; i < np; ++i) {
        for (int o = 0; o < np; ++o) {
            const int q = slot[I(i * np + o)];
            if (q < 0) continue;
            cu.a[i][o] = kd[I(q)]->internal().data();
            bu.a[i][o] = kd[I(q)]->boundary().data();
            fp.a[i][o] = kdf[I(q)].values().data();
        }
        cu.fixed[i] = bu.fixed[i] = fp.fixed[i] = phases_[I(i)].stationary;
        cu.x[i] = phases_[I(i)].U->internal().data();
        bu.x[i] = phases_[I(i)].U->boundary().data();
        fp.x[i] = phases_[I(i)].phi->values().data();
    }
    partialEliminationSolve(nc, cu);
    // The boundary faces: v1912's arithmetic leaves fixed-value faces as
    // they are.
    if (nb > 0) {
        for (int i = 0; i < np; ++i) {
            bu.mask[i] = reactingArithmeticFaces(*phases_[I(i)].U).data();
        }
        partialEliminationSolve(nb, bu);
    }
    partialEliminationSolve(nf, fp);
    log_ << "done\n";
}

void TwoPhaseEulerSolver::partialEliminationFaces(const std::vector<std::unique_ptr<fv::surfaceScalarField>>& rAUf) {
    // partialEliminationf: phiKdf_ij = -rAUf_i Kdf (each pair's face drag).
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    const int np = nPhases();
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    if (np > kMaxPePhases)
        io::refuse("reactingPartialElimination", "PIMPLE partialElimination with more than " +
                                                     std::to_string(kMaxPePhases) + " phases is not implemented");
    log_ << "Inverting drag system: ";
    std::vector<Array<scalar>> kdf;
    PeSystem<scalar> fp;
    fp.n = np;
    std::vector<std::pair<int, int>> where;
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        if (!mKdf_[q]) continue;
        const MPair& pr = mpairs_[q];
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, o = side == 0 ? pr.b : pr.a;
            Array<scalar> x(nf);
            scalar* w = x.data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* k = mKdf_[q]->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { w[f] = -(r[f] * k[f]); });
            kdf.push_back(std::move(x));
            where.emplace_back(i, o);
        }
    }
    for (std::size_t q = 0; q < kdf.size(); ++q) fp.a[where[q].first][where[q].second] = kdf[q].data();
    for (int i = 0; i < np; ++i) {
        fp.x[i] = phases_[I(i)].phi->values().data();
        fp.fixed[i] = phases_[I(i)].stationary;
    }
    partialEliminationSolve(nf, fp);
    log_ << "done\n";
}

}  // namespace vela::solvers
