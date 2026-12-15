// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingMultiphaseEulerFoam with PIMPLE faceMomentum yes: the phase
// momentum equations without their time derivatives (pUf/UEqns.H), the
// pairs' face drag and virtual mass (implicit in each phase's face
// coefficient rAUf), and the explicit face force fluxes of pUf/pEqn.H.
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

std::size_t I(int i) { return static_cast<std::size_t>(i); }

void zeroFixed(fv::surfaceScalarField& x, const Array<scalar>& fixed) {
    const fv::FvContext& ctx = x.context();
    const label ni = ctx.nInternalFaces(), nb = ctx.nBoundaryFaces();
    if (nb == 0) return;
    scalar* o = x.values().data();
    const scalar* fx = fixed.data();
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            if (fx[b] != 0) o[ni + b] = 0;
        });
}

// o += max(interpolate(alpha), residual) interpolate(Ki) f (residual < 0:
// without the limit).
void addDispersedKf(fv::surfaceScalarField& o, const fv::volScalarField& alpha, scalar residual,
                    const fv::volScalarField& Ki, const fv::surfaceScalarField& f) {
    const fv::surfaceScalarField af = fv::fvc::interpolate(alpha);
    const fv::surfaceScalarField kf = fv::fvc::interpolate(Ki);
    const label nf = alpha.context().nFaces();
    scalar* x = o.values().data();
    const scalar* a = af.values().data();
    const scalar* k = kf.values().data();
    const scalar* w = f.values().data();
    const bool lim = residual >= 0;
    parallel_for(nf, VELA_LAMBDA(label j) { x[j] += ((lim ? maxS(a[j], residual) : a[j]) * k[j]) * w[j]; });
}

// AFf += k/div (the first term sets it).
void addAF(std::unique_ptr<fv::surfaceScalarField>& out, const fv::surfaceScalarField& k, scalar div,
           const fv::FvContext& ctx) {
    const label nf = ctx.nFaces();
    const scalar* x = k.values().data();
    if (!out) {
        out = std::make_unique<fv::surfaceScalarField>(ctx, "AFf", scalar(0));
        scalar* o = out->values().data();
        if (div == scalar(1))
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = x[f]; });
        else
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = x[f] / div; });
        return;
    }
    scalar* o = out->values().data();
    if (div == scalar(1))
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + x[f]; });
    else
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + x[f] / div; });
}

}  // namespace

void TwoPhaseEulerSolver::pairFaceDrag(const MPair& pr, fv::surfaceScalarField& Kf) const {
    // Kseg_f (1 - f1 - f2) + Kf_(a in b) f1 + Kf_(b in a) f2 with the
    // blending interpolated, Kf = max(interpolate(alpha_d), residualAlpha_d)
    // interpolate(Ki) (segregated: interpolate(K)); zero on the boundary
    // faces where phase a's flux is fixed.
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(0, pr, f1, f2);
    const fv::surfaceScalarField f1f = fv::fvc::interpolate(f1);
    const fv::surfaceScalarField f2f = fv::fvc::interpolate(f2);
    {
        scalar* o = Kf.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    }
    if (pr.segregated) {
        fv::volScalarField Ks = calculated(ctx, "Ks");
        segregatedDrag(pr.a, pr.b, pr.segM, pr.segN, Ks);
        const fv::surfaceScalarField Ksf = fv::fvc::interpolate(Ks);
        scalar* o = Kf.values().data();
        const scalar* k = Ksf.values().data();
        const scalar* a = f1f.values().data();
        const scalar* b = f2f.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] += k[f] * ((scalar(1) - a[f]) - b[f]); });
    }
    for (int k = 0; k < 2; ++k) {
        if (!pr.drag[k]) continue;
        const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
        fv::volScalarField Ki = calculated(ctx, "Ki");
        dragOrCdRe(d, c, pr.dragM[k], pr.aspect[k], pr.sigma, Ki, 2);
        const Phase& pd = phases_[I(d)];
        if (pr.dragM[k].type == 14) {
            // AttouFerschneider::Kf = interpolate(K).
            const fv::surfaceScalarField kf = fv::fvc::interpolate(Ki);
            const fv::surfaceScalarField& w = k == 0 ? f1f : f2f;
            scalar* x = Kf.values().data();
            const scalar* kv = kf.values().data();
            const scalar* wv = w.values().data();
            parallel_for(nf, VELA_LAMBDA(label j) { x[j] += kv[j] * wv[j]; });
            continue;
        }
        addDispersedKf(Kf, *pd.alpha, pd.residualAlpha, Ki, k == 0 ? f1f : f2f);
    }
    zeroFixed(Kf, phases_[I(pr.a)].phiFixed);
}

void TwoPhaseEulerSolver::pairFaceVirtualMass(const MPair& pr, fv::surfaceScalarField& Vmf) const {
    // Blended interpolate(alpha_d) interpolate(Cvm rho_c).
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(1, pr, f1, f2);
    const fv::surfaceScalarField f1f = fv::fvc::interpolate(f1);
    const fv::surfaceScalarField f2f = fv::fvc::interpolate(f2);
    {
        scalar* o = Vmf.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    }
    for (int k = 0; k < 2; ++k) {
        if (!pr.vm[k]) continue;
        const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
        fv::volScalarField Ki = calculated(ctx, "Ki");
        {
            fv::volScalarField Cvm = calculated(ctx, "Cvm");
            virtualMassCvm(pr.vmLamb[k], pr.Cvm[k], d, c, pr.aspect[k], pr.sigma, Cvm);
            const SP cv = rd(Cvm);
            const SP r = rd(*phases_[I(c)].thermo->rhoField());
            const SW o = wr(Ki);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = cv(j, b) * r(j, b); });
        }
        addDispersedKf(Vmf, *phases_[I(d)].alpha, scalar(-1), Ki, k == 0 ? f1f : f2f);
    }
    zeroFixed(Vmf, phases_[I(pr.a)].phiFixed);
}

bool TwoPhaseEulerSolver::pairFaceForce(int model, const MPair& pr, fv::surfaceScalarField& Ff) {
    // Ff = Ff_(a in b) f1 - Ff_(b in a) f2, Ff = interpolate(alpha_d)
    // flux(Fi), blending interpolated; then the stored pair's orientation,
    // zero where the blended model's first phase has a fixed flux.
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
    if (!ms[0].present && !ms[1].present) return false;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(model, pr, f1, f2);
    const fv::surfaceScalarField f1f = fv::fvc::interpolate(f1);
    const fv::surfaceScalarField f2f = fv::fvc::interpolate(f2);
    scalar* o = Ff.values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    for (int k = 0; k < 2; ++k) {
        if (!ms[k].present) continue;
        const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
        fv::volVectorField Fi = calculatedV(ctx, "Fi");
        pairForce(model, ms[k], d, c, pr.aspect[k], pr.sigma, Fi, true);
        const fv::surfaceScalarField fl = fv::fvc::flux(Fi);
        const fv::surfaceScalarField ad = fv::fvc::interpolate(*phases_[I(d)].alpha);
        // wallDamped lift: interpolate(limiter) Ff.
        fv::surfaceScalarField lim(ctx, "limiter", scalar(1));
        const ForceModel& m = ms[k];
        const bool damped = model == 3 && m.type == 4 && m.damping != 0;
        if (damped) {
            ensureWallDistance();
            fv::volScalarField dd = calculated(ctx, "d");
            phaseDiameter(d, dd);
            fv::volScalarField l = calculated(ctx, "limiter");
            const SP dp = rd(dd);
            const SP y = rd(*yWall_);
            const scalar Cd = m.c4;
            const int damping = m.damping;
            const scalar pi = scalar(3.14159265358979323846);
            const SW ol = wr(l);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label kk, bool b) {
                    const scalar r = minS(y(kk, b) / (Cd * dp(kk, b)), scalar(1));
                    ol(kk, b) = damping == 1   ? r
                                : damping == 2 ? scalar(0.5) * (scalar(1) - std::cos(pi * r))
                                               : std::sin(pi / scalar(2) * r);
                });
            lim = fv::fvc::interpolate(l);
        }
        const scalar* a = ad.values().data();
        const scalar* x = fl.values().data();
        const scalar* li = lim.values().data();
        const scalar* w = (k == 0 ? f1f : f2f).values().data();
        if (k == 0)
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] += (damped ? li[f] * (a[f] * x[f]) : a[f] * x[f]) * w[f]; });
        else
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= (damped ? li[f] * (a[f] * x[f]) : a[f] * x[f]) * w[f]; });
    }
    const int wi = model - 3;
    if (pr.forceSign[wi] < 0) parallel_for(nf, VELA_LAMBDA(label f) { o[f] = -o[f]; });
    zeroFixed(Ff, phases_[I(pr.fixedPhase[wi])].phiFixed);
    return true;
}

void TwoPhaseEulerSolver::multiphaseFaceCoefficients(std::vector<std::unique_ptr<fv::surfaceScalarField>>& rAUf,
                                                     std::vector<std::unique_ptr<fv::surfaceScalarField>>& alphaRho0f) {
    // alphaRho0f_i = interpolate(max(alpha_i.oldTime(), residualAlpha_i)
    // rho_i.oldTime()); rAUf_i = 1/(byDt(alphaRho0f_i) + interpolate(A_i) +
    // AFf_i), AFf_i = sum Kdf (pairs of i) + sum byDt(Vmf) (pairs of i).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const label* own = v.m.owner;
    const int np = nPhases();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    rAUf.clear();
    rAUf.resize(I(np));
    alphaRho0f.clear();
    alphaRho0f.resize(I(np));
    std::vector<std::unique_ptr<fv::surfaceScalarField>> AFf(I(np));
    for (std::size_t q = 0; q < mpairs_.size(); ++q)
        if (mKdf_[q])
            for (int i : {mpairs_[q].a, mpairs_[q].b}) addAF(AFf[I(i)], *mKdf_[q], scalar(1), ctx);
    for (std::size_t q = 0; q < mpairs_.size(); ++q)
        if (mVmf_[q])
            for (int i : {mpairs_[q].a, mpairs_[q].b}) addAF(AFf[I(i)], *mVmf_[q], dt, ctx);
    for (int i = 0; i < np; ++i) {
        const Phase& ph = phases_[I(i)];
        {
            fv::volScalarField x = calculated(ctx, "alphaRho0");
            const SP a0 = rd(ph.alpha0, ph.alpha0B);
            const SP r0 = rd(ph.rho0, ph.rho0B);
            const scalar ra = ph.residualAlpha;
            const SW o = wr(x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(a0(k, b), ra) * r0(k, b); });
            alphaRho0f[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
        }
        rAUf[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "rAUf." + ph.name, scalar(0));
        // Stationary phases: fillFields, rAUf zero.
        if (ph.stationary) continue;
        fv::volScalarField Af = calculated(ctx, "A");
        {
            const Array<scalar> A = UEqn_[I(i)]->A();
            const scalar* pa = A.data();
            const SW o = wr(Af);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = pa[b ? own[ni + k] : k]; });
        }
        const fv::surfaceScalarField Aff = fv::fvc::interpolate(Af);
        scalar* o = rAUf[I(i)]->values().data();
        const scalar* ar = alphaRho0f[I(i)]->values().data();
        const scalar* aa = Aff.values().data();
        const scalar* af = AFf[I(i)] ? AFf[I(i)]->values().data() : nullptr;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const scalar d = ar[f] / dt + aa[f];
                o[f] = scalar(1.0) / (af ? d + af[f] : d);
            });
    }
}

void TwoPhaseEulerSolver::multiphaseFaceForceFluxes(const std::vector<std::unique_ptr<fv::surfaceScalarField>>& rAUf,
                                                    std::vector<std::unique_ptr<fv::surfaceScalarField>>& phiFf) {
    // MomentumTransferPhaseSystem::phiFfs: the explicit virtual mass
    // -rAUf_i Vmf (byDt(MRF.absolute(phi_i.oldTime())) + DUDtf_other) of
    // every pair, then +-rAUf Ff of every lift and wall-lubrication pair,
    // then the turbulent dispersion +-rAUf_i interpolate(D)
    // snGrad(alpha_s1)|Sf| (s1 the stored pair's first phase).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const bool mrf = !mrf_->empty();
    phiFf.clear();
    phiFf.resize(phases_.size());
    const auto target = [&](int i) -> scalar* {
        std::unique_ptr<fv::surfaceScalarField>& out = phiFf[I(i)];
        if (!out) out = std::make_unique<fv::surfaceScalarField>(ctx, "phiFf", scalar(0));
        return out->values().data();
    };
    std::vector<Array<scalar>> phi0Abs(phases_.size());
    if (mrf)
        for (std::size_t i = 0; i < phases_.size(); ++i) {
            phi0Abs[i] = phases_[i].phi0.clone();
            mrf_->makeAbsolute(phi0Abs[i]);
        }
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        if (!mVmf_[q]) continue;
        const MPair& pr = mpairs_[q];
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
            const Array<scalar>& dd = faceDUDt(j);
            scalar* o = target(i);
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* vm = mVmf_[q]->values().data();
            const scalar* p0 = mrf ? phi0Abs[I(i)].data() : phases_[I(i)].phi0.data();
            const scalar* d = dd.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += ((-r[f]) * vm[f]) * (p0[f] / dt + d[f]);
                });
        }
    }
    for (int model = 3; model <= 4; ++model) {
        for (const MPair& pr : mpairs_) {
            fv::surfaceScalarField Ff(ctx, "Ff", scalar(0));
            if (!pairFaceForce(model, pr, Ff)) continue;
            for (int side = 0; side < 2; ++side) {
                const int i = side == 0 ? pr.a : pr.b;
                scalar* o = target(i);
                const scalar* r = rAUf[I(i)]->values().data();
                const scalar* x = Ff.values().data();
                if (side == 0)
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) != 0) o[f] += r[f] * x[f];
                        });
                else
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) != 0) o[f] += (-r[f]) * x[f];
                        });
            }
        }
    }
    for (const MPair& pr : mpairs_) {
        if (!pr.td[0].present && !pr.td[1].present) continue;
        fv::volScalarField D = calculated(ctx, "D");
        pairTurbulentDispersion(pr, D);
        const fv::surfaceScalarField Df = fv::fvc::interpolate(D);
        const int s1 = pr.tdStored, s2 = s1 == pr.a ? pr.b : pr.a;
        const fv::volScalarField& a1 = *phases_[I(s1)].alpha;
        const fv::surfaceScalarField sn =
            fv::fvc::snGrad(a1, schemes_.snGrad("snGrad(" + a1.name() + ")"), schemes_.grad("grad(" + a1.name() + ")"));
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? s1 : s2;
            scalar* o = target(i);
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* d = Df.values().data();
            const scalar* g = sn.values().data();
            if (side == 0)
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) != 0) o[f] += (r[f] * d[f]) * (g[f] * v.m.magSf[f]);
                    });
            else
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) != 0) o[f] += -((r[f] * d[f]) * (g[f] * v.m.magSf[f]));
                    });
        }
    }
}

void TwoPhaseEulerSolver::stepMultiphaseFace(bool final, const io::Dictionary* d) {
    // fluid.solve(), fluid.correct(), pUf/UEqns.H (momentumTransfer() then
    // momentumTransferf()), EEqns, pUf/pEqn.H, fluid.correctKinematics().
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const int np = nPhases();
    const std::size_t nps = phases_.size();
    if (dudtf_.size() != nps) {
        dudtf_.clear();
        dudtf_.resize(nps);
        dudtfValid_.assign(nps, false);
        ugradUPsi_.clear();
        ugradUPsi_.resize(nps);
    }
    solveAlphasMultiphase();
    // PopulationBalancePhaseSystem::solve(): the size groups after the
    // phase fractions.
    solvePopulationBalance(final);
    correctDiameters();
    if (!mrf_->empty())
        for (Phase& ph : phases_)
            if (!ph.stationary) mrf_->correctBoundaryVelocity(*ph.U);
    for (int i = 0; i < np; ++i) continuityErrors(i);
    // PhaseTransferPhaseSystem::correct(): the phase transfer rates.
    correctPhaseTransfer();
    // YEqns.H: the multi-component phases' species.
    solveSpecies(final);
    log_ << "Constructing face momentum equations\n";
    for (Phase& ph : phases_) ph.U->updateCoeffs();
    lazyFirstKinematics();
    // momentumTransfer(): the pairs' face drag and virtual mass (Kdfs_,
    // Vmfs_) and cell virtual mass.
    mKdf_.clear();
    mVmf_.clear();
    mKdf_.resize(mpairs_.size());
    mVmf_.resize(mpairs_.size());
    std::vector<Array<scalar>> Vm(nps);
    for (int i = 0; i < np; ++i) zeroedArrayS(Vm[I(i)], nc);
    std::vector<Array<scalar>> pairVm(mpairs_.size());
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        const MPair& pr = mpairs_[q];
        if (pr.segregated || pr.drag[0] || pr.drag[1]) {
            mKdf_[q] = std::make_unique<fv::surfaceScalarField>(ctx, "Kdf", scalar(0));
            pairFaceDrag(pr, *mKdf_[q]);
        }
        if (pr.vm[0] || pr.vm[1]) {
            mVmf_[q] = std::make_unique<fv::surfaceScalarField>(ctx, "Vmf", scalar(0));
            pairFaceVirtualMass(pr, *mVmf_[q]);
            pairVirtualMass(pr, pairVm[q]);
        }
    }
    // UgradU_i & U_i, UgradU_i = fvm::div(phi_i, U_i) - fvm::Sp(fvc::div(phi_i),
    // U_i) + MRF.DDt(U_i).
    for (int i = 0; i < np; ++i) {
        Phase& ph = phases_[I(i)];
        // Stationary phases have no UgradU (pairs with virtual mass are refused).
        if (ph.stationary) continue;
        fv::volVectorField& U = *ph.U;
        const std::string un = U.name();
        fv::fvVectorMatrix B = fv::fvm::div(*ph.phi, U, schemes_.div("div(" + ph.phi->name() + "," + un + ")"),
                                            schemes_.grad("grad(" + un + ")"));
        const auto divPhi = fv::fvc::div(*ph.phi);
        const fv::FvView v = ctx.view();
        scalar* D = B.ldu().diag().data();
        const scalar* dp = divPhi.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] = D[c] - v.m.V[c] * dp[c]; });
        if (!mrf_->empty()) {
            Array<Vec3> acc(nc);
            Vec3* ac = acc.data();
            parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = Vec3{}; });
            mrf_->addAcceleration(U, acc);
            Vec3* S = B.source().data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * ac[c]; });
        }
        ugradUPsi_[I(i)] = B.applyToPsi();
    }
    // Each phase's virtual mass: sum Vm (pairs) times UgradU_i, and
    // sum Vm (UgradU_j & U_j) of the other phases.
    std::vector<Array<Vec3>> vmOther(nps);
    for (int i = 0; i < np; ++i) {
        vmOther[I(i)] = Array<Vec3>(nc);
        Vec3* x = vmOther[I(i)].data();
        parallel_for(nc, VELA_LAMBDA(label c) { x[c] = Vec3{}; });
    }
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        if (!mVmf_[q]) continue;
        const MPair& pr = mpairs_[q];
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
            scalar* vs = Vm[I(i)].data();
            Vec3* vo = vmOther[I(i)].data();
            const scalar* vm = pairVm[q].data();
            const Vec3* dd = ugradUPsi_[I(j)].data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    vs[c] += vm[c];
                    vo[c] = vo[c] + vm[c] * dd[c];
                });
        }
    }
    Array<scalar> noDrag;
    zeroedArrayS(noDrag, nc);
    for (int i = 0; i < np; ++i)
        if (!phases_[I(i)].stationary) assembleMomentum(i, noDrag, Vm[I(i)], final, &vmOther[I(i)], nullptr);
    profileMark("momentum");
    const label nE = std::max<label>(1, d->getOrDefault<label>("nEnergyCorrectors", 1));
    for (label e = 0; e < nE; ++e) {
        solveEnergy(final);
        // fluid.correct() at the end of EEqns.H: the diameters again.
        correctLinearTsubDiameters();
        for (int i = 0; i < np; ++i) continuityErrors(i);
        correctPhaseTransfer();
    }
    const std::vector<PhaseTransfer> none;
    correctPressureMultiphaseN(none, final);
    // correctKinematics: DUDt, DUDtf (once they exist), K, dpdt.
    for (int i = 0; i < np; ++i) substantiveDerivative(i, false);
    for (int i = 0; i < np; ++i) {
        if (!dudtfValid_[I(i)]) continue;
        dudtfValid_[I(i)] = false;
        (void)faceDUDt(i);
    }
    for (int i = 0; i < np; ++i) updateKineticEnergy(i);
    updateDpdt();
    if (final) correctPhaseTurbulence(final);
}

}  // namespace vela::solvers
