// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingMultiphaseEulerFoam cases: the phase fraction equations (MULES,
// limitSum, sub-cycles) and the surface tension fluxes.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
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
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

// ============================================================== alpha

void TwoPhaseEulerSolver::solveAlphasMultiphase() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const double dt = time_->deltaT();
    const label nSub = nAlphaSubCycles_;
    const std::size_t np = phases_.size();
    std::vector<Array<scalar>> psi0(np);
    // LTS: rDeltaT, or nAlphaSubCycles rDeltaT (localRSubDeltaT).
    Array<scalar> rSub;
    const scalar* rDtc = nullptr;
    if (lts_) {
        rDtc = rDeltaT_->internal().data();
        if (nSub > 1) {
            const label nc = ctx.nCells();
            rSub = Array<scalar>(nc);
            scalar* o = rSub.data();
            const scalar n = static_cast<scalar>(nSub);
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = n * rDtc[c]; });
            rDtc = rSub.data();
        }
    }
    if (nSub > 1) {
        // OpenFOAM v1912 sub-cycles the time itself, which changes the time
        // index: alpha's old level is stored again at every sub-cycle (and
        // on the next outer corrector), so each sub-cycle starts from the
        // phase fractions it is given.
        std::vector<fv::surfaceScalarField> sums;
        for (const Phase& ph : phases_) sums.emplace_back(ctx, "phiSum" + ph.alpha->name(), scalar(0));
        const scalar dts = static_cast<scalar>(dt / static_cast<double>(nSub));
        for (label k = 0; k < nSub; ++k) {
            // Crank-Nicolson: every store of the old level also moves it to
            // the old-old one, so after the sub-cycles (and the store at
            // clip) alpha's old-old level is the result of sub-cycle n - 1.
            if (cn_ && k == nSub - 1)
                for (Phase& ph : phases_)
                    if (ph.alpha00.has) ph.alpha00.v = ph.alpha->internal().clone();
            // The first sub-cycle of a later outer corrector starts from the
            // old level, which is the previous corrector's solution before
            // clip (0, 1) / clamp_range (SMALL, 1 - SMALL): the clip stores
            // the old level, so the sub-cycle does not store it again.
            for (std::size_t i = 0; i < np; ++i)
                psi0[i] =
                    (k == 0 && phases_[i].hasAlpha0) ? phases_[i].alpha0.clone() : phases_[i].alpha->internal().clone();
            solveAlphasMultiphaseOnce(dts, psi0, rDtc);
            for (std::size_t i = 0; i < np; ++i) {
                scalar* s = sums[i].values().data();
                const scalar* a = phases_[i].alphaPhi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { s[f] += a[f]; });
            }
        }
        const scalar n = static_cast<scalar>(nSub);
        for (std::size_t i = 0; i < np; ++i) {
            scalar* o = phases_[i].alphaPhi->values().data();
            const scalar* s = sums[i].values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = s[f] / n; });
        }
    } else {
        for (std::size_t i = 0; i < np; ++i) psi0[i] = phases_[i].alpha0.clone();
        solveAlphasMultiphaseOnce(static_cast<scalar>(dt), psi0, rDtc);
    }

    for (Phase& ph : phases_) {
        if (ph.stationary) continue;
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
        // clip(0, 1), boundary values included (ESI since v2012:
        // clip(SMALL, 1 - SMALL)).
        const SW a = wr(*ph.alpha);
        const scalar lo = io::esiSince(2012) ? kSmallValue : scalar(0);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { a(k, b) = minS(maxS(a(k, b), lo), scalar(1) - lo); });
    }
    (void)nb;
    profileMark("alpha equation");
}

void TwoPhaseEulerSolver::solveAlphasMultiphaseOnce(scalar dt, const std::vector<Array<scalar>>& psi0,
                                                    const scalar* rDtc) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const fv::surfaceScalarField& phi = *phi_;
    const scalar rDt = static_cast<scalar>(1.0 / static_cast<double>(dt));
    for (Phase& ph : phases_) ph.alpha->correctBoundaryConditions();

    // Limited high-order corrections: flux(phi, alpha_i) + sum over the
    // other phases of flux(-flux(-phir, alpha_j), alpha_i), phir = phi_i -
    // phi_j, plus min(cAlpha phic, max(phic)) nHatf(alpha_i, alpha_j) for
    // pairs with interface compression, phic = (|phi| + |phir|)/|Sf|.
    const int np = nPhases();
    // Stationary phases (StationaryPhaseModel): alphaVoid = 1 - their sum
    // (cells and boundary faces), the moving phases' limit is min(alphaVoid,
    // alphaMax) and their correction is the negated upwind flux.
    bool anyStationary = false;
    for (const Phase& ph : phases_) anyStationary = anyStationary || ph.stationary;
    Array<scalar> voidI, voidB;
    if (anyStationary) {
        voidI = Array<scalar>(nc);
        voidB = Array<scalar>(nb);
        const SW o = {voidI.data(), voidB.data()};
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(1); });
        for (const Phase& ph : phases_) {
            if (!ph.stationary) continue;
            const SP a = rd(*ph.alpha);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) - a(k, b); });
        }
    }
    std::vector<fv::surfaceScalarField> corrs;
    for (const Phase& ph : phases_) corrs.emplace_back(ctx, "alphaPhiCorr." + ph.name, scalar(0));
    for (int i = 0; i < np; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        if (pi.stationary) {
            // - upwind flux(phi, alpha_s), boundary faces phi_b alpha_b.
            scalar* o = corrs[static_cast<std::size_t>(i)].values().data();
            const scalar* ph = phi.values().data();
            const scalar* a = pi.alpha->internal().data();
            const scalar* ab = pi.alpha->boundary().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    if (f < ni) {
                        o[f] = -(ph[f] * (ph[f] >= 0 ? a[v.m.owner[f]] : a[v.m.neighbour[f]]));
                    } else {
                        o[f] = -(ph[f] * ab[f - ni]);
                    }
                });
            continue;
        }
        fv::volScalarField& ai = *pi.alpha;
        const fv::GradScheme gradI = schemes_.grad("grad(" + ai.name() + ")");
        const fv::DivScheme alphaScheme = schemes_.div("div(phi," + ai.name() + ")");
        fv::surfaceScalarField& c = corrs[static_cast<std::size_t>(i)];
        {
            const auto aif = fv::fvc::interpolate(phi, ai, alphaScheme.interp, gradI);
            scalar* o = c.values().data();
            const scalar* ph = phi.values().data();
            const scalar* af = aif.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * af[f] : scalar(0); });
        }
        for (int j = 0; j < np; ++j) {
            if (j == i) continue;
            const Phase& pj = phases_[static_cast<std::size_t>(j)];
            const fv::volScalarField& aj = *pj.alpha;
            const fv::GradScheme gradJ = schemes_.grad("grad(" + aj.name() + ")");
            const fv::DivScheme phirScheme = schemes_.div("div(phir," + aj.name() + "," + ai.name() + ")");
            fv::surfaceScalarField mphir(ctx, "-phir", scalar(0));
            {
                scalar* m = mphir.values().data();
                const scalar* p1 = pi.phi->values().data();
                const scalar* p2 = pj.phi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p1[f] - p2[f]) : scalar(0); });
            }
            const MPair* pr = nullptr;
            for (const MPair& q : mpairs_)
                if ((q.a == i && q.b == j) || (q.a == j && q.b == i)) pr = &q;
            if (pr && pr->cAlpha > 0) interfaceCompression(i, j, pr->cAlpha, mphir);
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
        Array<scalar> mxCells;
        if (anyStationary) {
            mxCells = Array<scalar>(nc);
            scalar* o = mxCells.data();
            const scalar* vd = voidI.data();
            const scalar am = pi.alphaMax;
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = minS(vd[c], am); });
        }
        fv::mules::limitCorr(ai, psi0[static_cast<std::size_t>(i)], rDt, phi, c, pi.alphaMax, scalar(0), mulesControls_,
                             anyStationary ? mxCells.data() : nullptr, rDtc);
    }
    // MULES::limitSum(alphafs, corrs, fixed = none) on internal faces: the
    // corrections are shifted by lambda alphaf_i, lambda = -sum corr/sum
    // alphaf, alphaf_i the upwind face values of the phase fractions (sums
    // in the phases' order).
    {
        Array<scalar> sumC(ni), sumA(ni);
        scalar* sc = sumC.data();
        scalar* sa = sumA.data();
        const scalar* ph = phi.values().data();
        // Moving phases first (alphaNotFixed, corrNotFixed), then the fixed
        // stationary corrections: lambda = -(corrNotFixed + corrFixed)/
        // alphaNotFixed, applied to the moving phases only.
        Array<scalar> sumF(ni);
        scalar* sf = sumF.data();
        parallel_for(ni, VELA_LAMBDA(label f) { sf[f] = scalar(0); });
        for (int i = 0; i < np; ++i) {
            if (!phases_[static_cast<std::size_t>(i)].stationary) continue;
            const scalar* c = corrs[static_cast<std::size_t>(i)].values().data();
            parallel_for(ni, VELA_LAMBDA(label f) { sf[f] = sf[f] + c[f]; });
        }
        bool firstMoving = true;
        for (int i = 0; i < np; ++i) {
            if (phases_[static_cast<std::size_t>(i)].stationary) continue;
            const bool first = firstMoving;
            firstMoving = false;
            const scalar* c = corrs[static_cast<std::size_t>(i)].values().data();
            const scalar* a = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
            // The first phase sets the sums and the others add to them: two
            // kernels, since nvcc 12.6 never finishes compiling this kernel
            // when the choice is made inside it.
            if (first) {
                parallel_for(
                    ni, VELA_LAMBDA(label f) {
                        sc[f] = c[f];
                        sa[f] = a[ph[f] >= 0 ? v.m.owner[f] : v.m.neighbour[f]];
                    });
            } else {
                parallel_for(
                    ni, VELA_LAMBDA(label f) {
                        const label cl = ph[f] >= 0 ? v.m.owner[f] : v.m.neighbour[f];
                        sc[f] = sc[f] + c[f];
                        sa[f] = sa[f] + a[cl];
                    });
            }
        }
        for (int i = 0; i < np; ++i) {
            if (phases_[static_cast<std::size_t>(i)].stationary) continue;
            scalar* c = corrs[static_cast<std::size_t>(i)].values().data();
            const scalar* a = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
            parallel_for(
                ni, VELA_LAMBDA(label f) {
                    const label cl = ph[f] >= 0 ? v.m.owner[f] : v.m.neighbour[f];
                    const scalar lambda = -(sc[f] + sf[f]) / sa[f];
                    c[f] += lambda * a[cl];
                });
        }
    }

    // The phases one after the other (the second sees the first's new
    // fraction in its dilatation terms).
    const fv::volScalarField divPhi = fv::fvc::div(phi);
    for (int i = 0; i < np; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        if (pi.stationary) continue;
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
            const scalar* dp = divPhi.internal().data();
            const bool own = !pi.divU.empty();
            const scalar* g = own ? pi.divU.data() : nullptr;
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
                    sp[c] = s;
                    su[c] = u;
                });
            for (int j = 0; j < np; ++j) {
                const Phase& pj = phases_[static_cast<std::size_t>(j)];
                if (j == i || pj.divU.empty()) continue;
                const scalar* a2 = pj.alpha->internal().data();
                const scalar* g2 = pj.divU.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        if (g2[c] < 0) {
                            sp[c] += g2[c] * (scalar(1) - a2[c]) / maxS(a2[c], scalar(1e-4));
                            su[c] -= g2[c] * a[c] / maxS(a2[c], scalar(1e-4));
                        } else if (g2[c] > 0) {
                            sp[c] -= g2[c];
                        }
                    });
            }
        }
        fv::mules::explicitUpdate(ai, psi0[static_cast<std::size_t>(i)], rDt, ap, Sp.data(), Su.data(), rDtc);
        pi.alphaPhi->values() = ap.values().clone();
    }

    // Report, then alpha_i *= 1/sum(alpha) against drift.
    Array<scalar> sumI(nc), sumB(nb);
    {
        const SW o = {sumI.data(), sumB.data()};
        // sumAlphaMoving (the moving phases only).
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(0); });
        for (int i = 0; i < np; ++i) {
            if (phases_[static_cast<std::size_t>(i)].stationary) continue;
            const SP a = rd(*phases_[static_cast<std::size_t>(i)].alpha);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + a(k, b); });
        }
    }
    {
        const scalar big = std::numeric_limits<scalar>::max();
        const auto stats = [&](const scalar* a, scalar& mean, scalar& mn, scalar& mx) {
            // Sums, max and -min in one reduction (one host wait instead of
            // four; the same values as separate reductions).
            const SumsMaxes<2> r = parallel_sum<SumsMaxes<2>>(
                nc, VELA_LAMBDA(label c) {
                    SumsMaxes<2> e;
                    e.v[0] = a[c] * v.m.V[c];
                    e.v[1] = v.m.V[c];
                    e.v[2] = a[c];
                    e.v[3] = -a[c];
                    return e;
                });
            scalar s[2] = {r.v[0], r.v[1]};
            parallel::sum(s, 2);
            mean = s[0] / s[1];
            mx = parallel::max(nc > 0 ? r.v[2] : -big);
            mn = -parallel::max(nc > 0 ? r.v[3] : -big);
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
            const scalar* vd = anyStationary ? voidI.data() : nullptr;
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (si[c] + scalar(1)) - (vd ? vd[c] : scalar(1)); });
        }
        stats(rep.data(), mean, mn, mx);
        log_ << "Phase-sum volume fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
    }
    // alpha_i *= alphaVoid/sumAlphaMoving (alphaVoid = 1 without
    // stationary phases).
    for (Phase& ph : phases_) {
        if (ph.stationary) continue;
        fv::volScalarField& a = *ph.alpha;
        const Array<scalar>& upd = reactingArithmeticFaces(a);
        scalar* x = a.internal().data();
        scalar* xb = a.boundary().data();
        const scalar* u = upd.data();
        const scalar* si = sumI.data();
        const scalar* sb = sumB.data();
        const scalar* vd = anyStationary ? voidI.data() : nullptr;
        const scalar* vb = anyStationary ? voidB.data() : nullptr;
        parallel_for(nc, VELA_LAMBDA(label c) { x[c] *= (vd ? vd[c] : scalar(1)) / si[c]; });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (u[b] != 0) xb[b] *= (vb ? vb[b] : scalar(1)) / sb[b];
                });
        // A calculated patch keeps the value it was given (OpenFOAM's
        // calculated evaluate changes nothing): store it as the patch's
        // value, which the next evaluation would otherwise restore.
        for (label pi = 0; pi < a.nPatches(); ++pi) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&a.patchField(pi));
            if (!mp || mp->kind() != fv::MixedPatchField<scalar>::Kind::calculated || mp->size() == 0) continue;
            scalar* rv = mp->refValue().data();
            const label b0 = mp->boundaryStart();
            parallel_for(mp->size(), VELA_LAMBDA(label k) { rv[k] = xb[b0 + k]; });
        }
    }
}

// ============================================================== surface tension

void TwoPhaseEulerSolver::interfaceCompression(int i, int j, scalar cAlpha, fv::surfaceScalarField& mphir) const {
    // mphir holds -phir; phir += min(cAlpha phic, max(phic)) nHatf(i, j),
    // the maximum over every (non-empty) face.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    fv::surfaceScalarField nh(ctx, "nHatf", scalar(0));
    pairNHatf(i, j, nh);
    Array<scalar> phic(nf);
    scalar* pc = phic.data();
    const scalar* m = mphir.values().data();
    const scalar* ph = phi_->values().data();
    parallel_for(
        nf,
        VELA_LAMBDA(label f) { pc[f] = v.active(f) != 0 ? (absS(ph[f]) + absS(-m[f])) / v.m.magSf[f] : scalar(0); });
    const scalar mx = parallel::max(
        parallel_max<scalar>(nf, VELA_LAMBDA(label f) { return v.active(f) != 0 ? pc[f] : scalar(0); }, scalar(0)));
    scalar* o = mphir.values().data();
    const scalar* n = nh.values().data();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) return;
            const scalar phir = -o[f];
            o[f] = -(phir + minS(cAlpha * pc[f], mx) * n[f]);
        });
}

void TwoPhaseEulerSolver::pairCurvature(int i, int j, fv::volScalarField& K) const {
    // K = -div(nHatf).
    const fv::FvContext& ctx = *ctx_;
    fv::surfaceScalarField nf(ctx, "nHatf", scalar(0));
    pairNHatf(i, j, nf);
    if (of13_) of13ContactAngle(i, j, nf);
    const auto divN = fv::fvc::div(nf);
    const SP d = rd(divN);
    const SW k = wr(K);
    cellsAndFaces(ctx, VELA_LAMBDA(label c, bool b) { k(c, b) = -d(c, b); });
}

void TwoPhaseEulerSolver::pairNHatf(int i, int j, fv::surfaceScalarField& nf) const {
    // nHatf = nHatfv & Sf, nHatfv = gradAlphaf/(|gradAlphaf| + deltaN),
    // gradAlphaf = interpolate(alpha_j) interpolate(grad(alpha_i)) -
    // interpolate(alpha_i) interpolate(grad(alpha_j)).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
    const auto gi = fv::fvc::interpolate(fv::fvc::grad(ai, schemes_.grad("grad(" + ai.name() + ")")));
    const auto gj = fv::fvc::interpolate(fv::fvc::grad(aj, schemes_.grad("grad(" + aj.name() + ")")));
    const auto aif = fv::fvc::interpolate(ai);
    const auto ajf = fv::fvc::interpolate(aj);
    scalar* o = nf.values().data();
    const Vec3* gip = gi.values().data();
    const Vec3* gjp = gj.values().data();
    const scalar* aip = aif.values().data();
    const scalar* ajp = ajf.values().data();
    const scalar dN = deltaN_;
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                o[f] = 0;
                return;
            }
            const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
            const Vec3 n = g / (magV(g) + dN);
            o[f] = dot(n, v.m.Sf[f]);
        });
}

bool TwoPhaseEulerSolver::surfaceTensionFlux(int i, Array<scalar>& out) const {
    // multiphaseSystem::surfaceTension: sum over the pairs (i, j) with an
    // interfaceCompression entry of interpolate(sigma K) (interpolate(alpha_j)
    // snGrad(alpha_i) - interpolate(alpha_i) snGrad(alpha_j)).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    bool any = false;
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    for (int j = 0; j < nPhases(); ++j) {
        if (j == i) continue;
        const MPair* pr = nullptr;
        for (const MPair& q : mpairs_)
            if ((q.a == i && q.b == j) || (q.a == j && q.b == i)) pr = &q;
        if (!pr || !pr->hasCAlpha || pr->sigma == 0) continue;
        if (!any) {
            zeroedArrayS(out, nf);
            any = true;
        }
        const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
        fv::volScalarField sK = calculated(ctx, "sigmaK");
        pairCurvature(i, j, sK);
        {
            const scalar sg = pr->sigma;
            const SW o = wr(sK);
            cellsAndFaces(ctx, VELA_LAMBDA(label c, bool b) { o(c, b) = sg * o(c, b); });
        }
        const auto Kf = fv::fvc::interpolate(sK);
        const auto aif = fv::fvc::interpolate(ai);
        const auto ajf = fv::fvc::interpolate(aj);
        const auto sni =
            fv::fvc::snGrad(ai, schemes_.snGrad("snGrad(" + ai.name() + ")"), schemes_.grad("grad(" + ai.name() + ")"));
        const auto snj =
            fv::fvc::snGrad(aj, schemes_.snGrad("snGrad(" + aj.name() + ")"), schemes_.grad("grad(" + aj.name() + ")"));
        scalar* o = out.data();
        const scalar* k = Kf.values().data();
        const scalar* ip = aif.values().data();
        const scalar* jp = ajf.values().data();
        const scalar* si = sni.values().data();
        const scalar* sj = snj.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) o[f] += k[f] * (jp[f] * si[f] - ip[f] * sj[f]);
            });
    }
    return any;
}

}  // namespace vela::solvers
