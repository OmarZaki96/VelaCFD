// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingMultiphaseEulerFoam's algorithm for a basicMultiphaseSystem of two
// phases (TwoPhaseEulerSolver::multiphaseSystem()): the phase-fraction
// solution of multiphaseSystem::solve and the pressure corrector of
// pU/pEqn.H without partial elimination. The interfacial models, the
// momentum and the energy equations are those of the reacting two-phase
// mode.
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <type_traits>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

namespace {

using namespace euler;  // NOLINT(google-build-using-namespace)

// 1 on boundary faces whose value an arithmetic update (+=, -=, *=) changes:
// OpenFOAM's fixedValue, mixed and directionMixed conditions (and the ones
// derived from them) ignore these updates.
template <class T>
Array<scalar> arithmeticFaces(const fv::VolField<T>& f) {
    std::vector<scalar> m(static_cast<std::size_t>(f.context().nBoundaryFaces()), scalar(1));
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        bool ignores = pf.fixesValue() && !pf.assignable();
        if (auto* mp = dynamic_cast<const fv::MixedPatchField<T>*>(&pf)) {
            using K = typename fv::MixedPatchField<T>::Kind;
            const K k = mp->kind();
            ignores = k == K::fixedValue || k == K::mixed || k == K::inletOutlet || k == K::outletInlet;
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            if (dynamic_cast<const fv::PressureInletOutletVelocityPatchField*>(&pf)) ignores = true;
        }
        if (!ignores) continue;
        for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
    }
    return Array<scalar>(m);
}

}  // namespace

// ============================================================== alpha

void TwoPhaseEulerSolver::solveAlphasMultiphase() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const double dt = time_->deltaT();
    const label nSub = nAlphaSubCycles_;
    std::array<Array<scalar>, 2> psi0;
    if (nSub > 1) {
        // OpenFOAM v1912 sub-cycles the time itself, which changes the time
        // index: alpha's old level is stored again at every sub-cycle (and
        // on the next outer corrector), so each sub-cycle starts from the
        // phase fractions it is given.
        std::array<fv::surfaceScalarField, 2> sums = {fv::surfaceScalarField(ctx, "phiSumalpha1", scalar(0)),
                                                      fv::surfaceScalarField(ctx, "phiSumalpha2", scalar(0))};
        const scalar dts = static_cast<scalar>(dt / static_cast<double>(nSub));
        for (label k = 0; k < nSub; ++k) {
            for (int i = 0; i < 2; ++i) psi0[static_cast<std::size_t>(i)] = phases_[static_cast<std::size_t>(i)].alpha->internal().clone();
            solveAlphasMultiphaseOnce(dts, psi0);
            for (int i = 0; i < 2; ++i) {
                scalar* s = sums[static_cast<std::size_t>(i)].values().data();
                const scalar* a = phases_[static_cast<std::size_t>(i)].alphaPhi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { s[f] += a[f]; });
            }
        }
        const scalar n = static_cast<scalar>(nSub);
        for (int i = 0; i < 2; ++i) {
            scalar* o = phases_[static_cast<std::size_t>(i)].alphaPhi->values().data();
            const scalar* s = sums[static_cast<std::size_t>(i)].values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = s[f] / n; });
        }
    } else {
        for (int i = 0; i < 2; ++i) psi0[static_cast<std::size_t>(i)] = phases_[static_cast<std::size_t>(i)].alpha0.clone();
        solveAlphasMultiphaseOnce(static_cast<scalar>(dt), psi0);
    }

    for (Phase& ph : phases_) {
        // alphaRhoPhi = interpolate(rho) alphaPhi.
        const auto rf = fv::fvc::interpolate(*ph.thermo->rhoField());
        const scalar* r = rf.values().data();
        const scalar* ap = ph.alphaPhi->values().data();
        scalar* o = ph.alphaRhoPhi->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * ap[f] : scalar(0); });
        // The sub-cycled time leaves alpha's old level at the solution
        // before clip(0, 1) (see above).
        if (nSub > 1) {
            ph.alpha0 = ph.alpha->internal().clone();
            ph.alpha0B = ph.alpha->boundary().clone();
            ph.hasAlpha0 = true;
        }
        // clip(0, 1), boundary values included.
        const SW a = wr(*ph.alpha);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { a(k, b) = minS(maxS(a(k, b), scalar(0)), scalar(1)); });
    }
    (void)nb;
    profileMark("alpha equation");
}

void TwoPhaseEulerSolver::solveAlphasMultiphaseOnce(scalar dt, const std::array<Array<scalar>, 2>& psi0) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const fv::surfaceScalarField& phi = *phi_;
    const scalar rDt = static_cast<scalar>(1.0 / static_cast<double>(dt));
    for (Phase& ph : phases_) ph.alpha->correctBoundaryConditions();

    // Limited high-order corrections: flux(phi, alpha_i) +
    // flux(-flux(-phir, alpha_j), alpha_i), phir = phi_i - phi_j.
    std::array<fv::surfaceScalarField, 2> corrs = {fv::surfaceScalarField(ctx, "alphaPhiCorr1", scalar(0)),
                                                   fv::surfaceScalarField(ctx, "alphaPhiCorr2", scalar(0))};
    for (int i = 0; i < 2; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        const Phase& pj = phases_[static_cast<std::size_t>(1 - i)];
        fv::volScalarField& ai = *pi.alpha;
        const fv::volScalarField& aj = *pj.alpha;
        const fv::GradScheme gradI = schemes_.grad("grad(" + ai.name() + ")");
        const fv::GradScheme gradJ = schemes_.grad("grad(" + aj.name() + ")");
        const fv::DivScheme alphaScheme = schemes_.div("div(phi," + ai.name() + ")");
        const fv::DivScheme phirScheme = schemes_.div("div(phir," + aj.name() + "," + ai.name() + ")");
        fv::surfaceScalarField& c = corrs[static_cast<std::size_t>(i)];
        {
            const auto aif = fv::fvc::interpolate(phi, ai, alphaScheme.interp, gradI);
            scalar* o = c.values().data();
            const scalar* ph = phi.values().data();
            const scalar* af = aif.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * af[f] : scalar(0); });
        }
        fv::surfaceScalarField mphir(ctx, "-phir", scalar(0));
        {
            scalar* m = mphir.values().data();
            const scalar* p1 = pi.phi->values().data();
            const scalar* p2 = pj.phi->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p1[f] - p2[f]) : scalar(0); });
        }
        const auto ajf = fv::fvc::interpolate(mphir, aj, phirScheme.interp, gradJ);
        fv::surfaceScalarField mflux(ctx, "-flux(-phir,alpha)", scalar(0));
        {
            scalar* m = mflux.values().data();
            const scalar* p = mphir.values().data();
            const scalar* a = ajf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
        }
        const auto air = fv::fvc::interpolate(mflux, ai, phirScheme.interp, gradI);
        {
            scalar* o = c.values().data();
            const scalar* m = mflux.values().data();
            const scalar* a = air.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += m[f] * a[f];
                });
        }
        // correctInflowOutflow: boundary faces take phi_i alpha_i.
        if (nb > 0) {
            scalar* o = c.values().data();
            const scalar* p = pi.phi->values().data();
            const scalar* ab = ai.boundary().data();
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (v.boundaryActive[b] != 0) o[ni + b] = p[ni + b] * ab[b];
                });
        }
        fv::mules::limitCorr(ai, psi0[static_cast<std::size_t>(i)], rDt, phi, c, pi.alphaMax, scalar(0),
                             mulesControls_);
    }
    // MULES::limitSum(alphafs, corrs, fixed = none) on internal faces: the
    // corrections are shifted by lambda alphaf_i, lambda = -sum corr/sum
    // alphaf, alphaf_i the upwind face values of the phase fractions.
    {
        scalar* c1 = corrs[0].values().data();
        scalar* c2 = corrs[1].values().data();
        const scalar* a1 = phases_[0].alpha->internal().data();
        const scalar* a2 = phases_[1].alpha->internal().data();
        const scalar* ph = phi.values().data();
        parallel_for(
            ni, VELA_LAMBDA(label f) {
                const label c = ph[f] >= 0 ? v.m.owner[f] : v.m.neighbour[f];
                const scalar af1 = a1[c], af2 = a2[c];
                const scalar sumCorr = (c1[f] + c2[f]) + scalar(0);
                const scalar lambda = -sumCorr / (af1 + af2);
                c1[f] += lambda * af1;
                c2[f] += lambda * af2;
            });
    }

    // The phases one after the other (the second sees the first's new
    // fraction in its dilatation terms).
    const fv::volScalarField divPhi = fv::fvc::div(phi);
    for (int i = 0; i < 2; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        const Phase& pj = phases_[static_cast<std::size_t>(1 - i)];
        fv::volScalarField& ai = *pi.alpha;
        fv::surfaceScalarField& ap = corrs[static_cast<std::size_t>(i)];
        {
            // += upwind flux(phi, alpha_i); boundary faces then take
            // phi_i alpha_i (correctInflowOutflow).
            scalar* o = ap.values().data();
            const scalar* ph = phi.values().data();
            const scalar* pp = pi.phi->values().data();
            const scalar* a = ai.internal().data();
            const scalar* ab = ai.boundary().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    if (f < ni) {
                        o[f] += ph[f] * (ph[f] >= 0 ? a[v.m.owner[f]] : a[v.m.neighbour[f]]);
                    } else {
                        o[f] = pp[f] * ab[f - ni];
                    }
                });
        }
        // Sp, Su: min(alpha, 1) div(phi) and the dilatation rates.
        Array<scalar> Sp(nc), Su(nc);
        {
            scalar* sp = Sp.data();
            scalar* su = Su.data();
            const scalar* a = ai.internal().data();
            const scalar* a2 = pj.alpha->internal().data();
            const scalar* dp = divPhi.internal().data();
            const bool own = !pi.divU.empty(), other = !pj.divU.empty();
            const scalar* g = own ? pi.divU.data() : nullptr;
            const scalar* g2 = other ? pj.divU.data() : nullptr;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar s = 0;
                    scalar u = minS(a[c], scalar(1)) * dp[c];
                    if (own) {
                        if (g[c] > 0) {
                            s -= g[c];
                            u += g[c];
                        } else if (g[c] < 0) {
                            s += g[c] * (scalar(1) - a[c]) / maxS(a[c], scalar(1e-4));
                        }
                    }
                    if (other) {
                        if (g2[c] < 0) {
                            s += g2[c] * (scalar(1) - a2[c]) / maxS(a2[c], scalar(1e-4));
                            u -= g2[c] * a[c] / maxS(a2[c], scalar(1e-4));
                        } else if (g2[c] > 0) {
                            s -= g2[c];
                        }
                    }
                    sp[c] = s;
                    su[c] = u;
                });
        }
        fv::mules::explicitUpdate(ai, psi0[static_cast<std::size_t>(i)], rDt, ap, Sp.data(), Su.data());
        pi.alphaPhi->values() = ap.values().clone();
    }

    // Report, then alpha_i *= 1/(alpha_1 + alpha_2) against drift.
    Array<scalar> sumI(nc), sumB(nb);
    {
        const SP a1 = rd(*phases_[0].alpha);
        const SP a2 = rd(*phases_[1].alpha);
        const SW o = {sumI.data(), sumB.data()};
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a1(k, b) + a2(k, b); });
    }
    {
        const scalar big = std::numeric_limits<scalar>::max();
        const auto stats = [&](const scalar* a, scalar& mean, scalar& mn, scalar& mx) {
            scalar s[2] = {parallel_sum<scalar>(
                               nc, VELA_LAMBDA(label c) { return a[c] * v.m.V[c]; }),
                           parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; })};
            parallel::sum(s, 2);
            mean = s[0] / s[1];
            mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return a[c]; }, -big));
            mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -a[c]; }, -big));
        };
        scalar mean = 0, mn = 0, mx = 0;
        for (const Phase& ph : phases_) {
            stats(ph.alpha->internal().data(), mean, mn, mx);
            log_ << ph.name << " fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
        }
        // OpenFOAM reports sumAlphaMoving + 1 - alphaVoid.
        Array<scalar> rep(nc);
        {
            scalar* o = rep.data();
            const scalar* si = sumI.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (si[c] + scalar(1)) - scalar(1); });
        }
        stats(rep.data(), mean, mn, mx);
        log_ << "Phase-sum volume fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
    }
    for (Phase& ph : phases_) {
        fv::volScalarField& a = *ph.alpha;
        const Array<scalar> upd = arithmeticFaces(a);
        scalar* x = a.internal().data();
        scalar* xb = a.boundary().data();
        const scalar* u = upd.data();
        const scalar* si = sumI.data();
        const scalar* sb = sumB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { x[c] *= scalar(1) / si[c]; });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (u[b] != 0) xb[b] *= scalar(1) / sb[b];
                });
    }
}

// ============================================================== pressure

void TwoPhaseEulerSolver::correctPressureMultiphase(const fv::volScalarField& Kd, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const label* own = v.m.owner;
    const auto I = [](int i) { return static_cast<std::size_t>(i); };

    // alphaf_i = interpolate(alpha_i).
    std::array<fv::surfaceScalarField, 2> af = {fv::fvc::interpolate(*phases_[0].alpha),
                                                fv::fvc::interpolate(*phases_[1].alpha)};

    // rAU_i = 1/(A_i + byDt(max(residualAlpha - alpha, 0) rho)),
    // alpharAUf_i = interpolate(max(alpha, residualAlpha) rAU_i).
    std::array<std::unique_ptr<fv::volScalarField>, 2> rAU;
    std::array<std::unique_ptr<fv::surfaceScalarField>, 2> alpharAUf;
    for (int i = 0; i < 2; ++i) {
        const Phase& ph = phases_[I(i)];
        rAU[I(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "rAU." + ph.name));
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
                    o(k, b) = scalar(1) / (Ak + maxS(ra - al(k, b), scalar(0)) * rho(k, b) / dt);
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

    for (label corr = 1; corr <= nCorr; ++corr) {
        const bool finalCorr = corr == nCorr;
        for (int i = 0; i < 2; ++i) continuityErrors(i);
        mixtureDensity();
        pRghFromP();
        // MRF.correctBoundaryFlux (no zones): the fixed boundary fluxes of
        // each phase from its velocity.
        if (nb > 0)
            for (Phase& ph : phases_) {
                scalar* pf = ph.phi->values().data();
                const scalar* fx = ph.phiFixed.data();
                const Vec3* ub = ph.U->boundary().data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0) pf[ni + b] = dot(v.m.Sf[ni + b], ub[b]);
                    });
            }
        if (!hasPRghOld_) {
            pRghOld_ = p.internal().clone();
            hasPRghOld_ = true;
        }

        // phigF_i = alpharAUf_i (ghSnGradRho - interpolate(rho_i - rho) (g & Sf))
        // (no surface tension without interface compression; laminar
        // phases have no phase pressure).
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> phig;
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[I(i)];
            fv::volScalarField dr = calculated(ctx, "rhoDiff");
            {
                const SP a = rd(*ph.thermo->rhoField());
                const SP m = rd(*rho_);
                const SW o = wr(dr);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) - m(k, b); });
            }
            const fv::surfaceScalarField drf = fv::fvc::interpolate(dr);
            phig[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "phigF." + ph.name, scalar(0));
            scalar* o = phig[I(i)]->values().data();
            const scalar* ar = alpharAUf[I(i)]->values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* d = drf.values().data();
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    o[f] = ar[f] * (ghs - d[f] * dot(g, v.m.Sf[f]));
                });
        }

        // HbyA_i = rAU_i (H_i + byDt(max(residualAlpha - alpha, 0) rho) U_i.oldTime());
        // the faces of U's fixed conditions keep U's values.
        std::array<std::unique_ptr<fv::volVectorField>, 2> HbyA;
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[I(i)];
            HbyA[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "HbyA." + ph.name));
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
                    o(k, b) = r(k, b) * (Hk + (maxS(ra - al(k, b), scalar(0)) * rho(k, b) / dt) * u0(k, b));
                });
            assignBoundaryLike(*ph.U, Hb.boundary().data(), tb);
        }

        // ddtCorrByA_i = -pos0(alphafBar_i - 0.99) (phi_i.oldTime() -
        // flux(U_i.oldTime())) interpolate(byDt(alpha0 rho0 rAU_i)), zero on
        // the boundary; alphafBar_i = interpolate(average(interpolate(alpha_i))).
        std::array<Array<scalar>, 2> bar;
        for (int i = 0; i < 2; ++i) {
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

        // phiHbyA_i = flux(HbyA_i) - phigF_i - ddtCorrByA_i.
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> phiHbyAi;
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[I(i)];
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
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a0(k, b) * r0(k, b) * r(k, b) / dt; });
            }
            const fv::surfaceScalarField wf = fv::fvc::interpolate(arrDt);
            scalar* o = phiHbyAi[I(i)]->values().data();
            const scalar* w = wf.values().data();
            const scalar* phi0 = ph.phi0.data();
            const scalar* fu0 = flU0.values().data();
            const scalar* pg = phig[I(i)]->values().data();
            const scalar* bi = bar[I(i)].data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar coeff = f < ni && bi[f] - scalar(0.99) >= 0 ? scalar(1) : scalar(0);
                    const scalar ddtCorr = (-coeff * (phi0[f] - fu0[f])) * w[f];
                    o[f] = (o[f] - pg[f]) - ddtCorr;
                });
        }

        // Explicit drag (the momentum equations' Kd): HbyA_i -= -rAU_i Kd U_o,
        // phiHbyA_i -= -interpolate(rAU_i Kd) phi_o.
        for (int i = 0; i < 2; ++i) {
            const Phase& po = phases_[I(1 - i)];
            fv::volScalarField rk = calculated(ctx, "rAUKd");
            {
                const SP r = rd(*rAU[I(i)]);
                const SP k = rd(Kd);
                const SW o = wr(rk);
                cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = r(j, b) * k(j, b); });
            }
            {
                const Array<scalar> upd = arithmeticFaces(*phases_[I(i)].U);
                const scalar* u = upd.data();
                const SP x = rd(rk);
                const VP uo = rd(*po.U);
                const VW o = wr(*HbyA[I(i)]);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label j, bool b) {
                        if (b && u[j] == 0) return;
                        o(j, b) = o(j, b) - (-(x(j, b) * uo(j, b)));
                    });
            }
            const fv::surfaceScalarField rkf = fv::fvc::interpolate(rk);
            scalar* o = phiHbyAi[I(i)]->values().data();
            const scalar* x = rkf.values().data();
            const scalar* fo = po.phi->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] = o[f] - (-(x[f] * fo[f]));
                });
        }

        // phiHbyA = sum alphaf_i phiHbyA_i; rAUf = mag(sum alphaf_i alpharAUf_i).
        fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(0));
        {
            scalar* o = phiHbyA.values().data();
            scalar* orf = rAUf.values().data();
            const scalar* a1 = af[0].values().data();
            const scalar* a2 = af[1].values().data();
            const scalar* h1 = phiHbyAi[0]->values().data();
            const scalar* h2 = phiHbyAi[1]->values().data();
            const scalar* r1 = alpharAUf[0]->values().data();
            const scalar* r2 = alpharAUf[1]->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        orf[f] = 0;
                        return;
                    }
                    o[f] = a1[f] * h1[f] + a2[f] * h2[f];
                    orf[f] = absS(a1[f] * r1[f] + a2[f] * r2[f]);
                });
        }
        // fixedFluxPressure: snGrad = (phiHbyA - sum alphaf_i phi_i)/(|Sf| rAUf).
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
            if (!mp || mp->type() != "fixedFluxPressure" || mp->size() == 0) continue;
            const label s0 = mp->start();
            const scalar* ph = phiHbyA.values().data();
            const scalar* a1 = af[0].values().data();
            const scalar* a2 = af[1].values().data();
            const scalar* f1 = phases_[0].phi->values().data();
            const scalar* f2 = phases_[1].phi->values().data();
            const scalar* ra = rAUf.values().data();
            scalar* g = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    g[k] = (ph[f] - (a1[f] * f1[f] + a2[f] * f2[f])) / (v.m.magSf[f] * ra[f]);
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
        std::array<Array<scalar>, 2> dc, sc;
        for (int i = 0; i < 2; ++i) phaseCompressibility(i, dc[I(i)], sc[I(i)]);
        const Array<scalar> pRgh0 = p.internal().clone();
        const Array<scalar> pRgh0B = p.boundary().clone();

        const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            const bool finalNonOrth = nonOrth == nNonOrth;
            // pEqnIncomp = div(phiHbyA) - laplacian(rAUf, p_rgh); pEqn =
            // pEqnIncomp + pEqnComp_1 + pEqnComp_2.
            fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
            M.negate();
            // (The compressibility parts only change the diagonal and the
            // source, so M's face fluxes stay those of pEqnIncomp.)
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* dv = divPhiHbyA.internal().data();
                const scalar* a = dc[0].data();
                const scalar* b = dc[1].data();
                const scalar* sa = sc[0].data();
                const scalar* sb = sc[1].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        S[c] -= v.m.V[c] * dv[c];
                        D[c] = (D[c] + a[c]) + b[c];
                        S[c] = (S[c] + sa[c]) + sb[c];
                    });
            }
            const bool finalInner = finalIter && finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            logSolve(M.solve(linearSolver(finalInner ? pName + "Final" : pName)));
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
            for (int i = 0; i < 2; ++i) {
                Phase& ph = phases_[I(i)];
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
                    const scalar* pr = p.internal().data();
                    const scalar* d = dc[I(i)].data();
                    const scalar* s = sc[I(i)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) { g[c] = -((-d[c] * pr[c] + s[c]) / (-v.m.V[c])); });
                }
            }
            // U_i = HbyA_i + reconstruct(alpharAUf_i mSfGradp - phigF_i).
            for (int i = 0; i < 2; ++i) {
                Phase& ph = phases_[I(i)];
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
                ph.U->correctBoundaryConditions();
            }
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
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(pr(k, b) + r(k, b) * gh(k, b), pMin); });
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

// ============================================================== Courant

void TwoPhaseEulerSolver::courantMultiphase(scalar& mean, scalar& co) const {
    // sumPhi = max(surfaceSum|phi|, surfaceSum|phi_i|) per cell;
    // Co = 0.5 max(sumPhi/V) deltaT, mean = 0.5 sum(sumPhi)/sum(V) deltaT.
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const scalar* p1 = phases_[0].phi->values().data();
    const scalar* p2 = phases_[1].phi->values().data();
    const label nc = v.m.nCells;
    Array<scalar> sp(nc);
    scalar* s = sp.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar a = 0, b = 0, d = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                a += v.active(f) * absS(phi[f]);
                b += v.active(f) * absS(p1[f]);
                d += v.active(f) * absS(p2[f]);
            }
            s[c] = maxS(maxS(a, b), d);
        });
    const scalar mx = parallel::max(parallel_max<scalar>(
        nc, VELA_LAMBDA(label c) { return s[c] / v.m.V[c]; }, std::numeric_limits<scalar>::lowest()));
    scalar sums[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return s[c]; }),
                      parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; })};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    co = scalar(0.5) * mx * dt;
    mean = scalar(0.5) * (sums[0] / sums[1]) * dt;
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
}

}  // namespace vela::solvers
