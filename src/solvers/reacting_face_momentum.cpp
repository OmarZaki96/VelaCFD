// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam with PIMPLE faceMomentum yes: the phase momentum
// equations without their time derivatives, whose diagonal and source the
// pressure corrector takes on the faces (the drag and virtual mass implicit
// in the face coefficients rAUf), and phase velocities reconstructed from
// the corrected phase fluxes.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

std::size_t I(int i) { return static_cast<std::size_t>(i); }

// max(interpolate(alpha), residualAlpha) interpolate(Ki), or without the
// limit (residual < 0): a dispersed model's Kf.
fv::surfaceScalarField dispersedKf(const fv::volScalarField& alpha, scalar residual, const fv::volScalarField& Ki) {
    const fv::surfaceScalarField af = fv::fvc::interpolate(alpha);
    fv::surfaceScalarField out = fv::fvc::interpolate(Ki);
    const label nf = alpha.context().nFaces();
    scalar* o = out.values().data();
    const scalar* a = af.values().data();
    const bool lim = residual >= 0;
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = (lim ? maxS(a[f], residual) : a[f]) * o[f]; });
    return out;
}

// x += k f (or x = k (1 - f1 - f2) for the segregated model), x starting at
// zero as the blended model's sum.
void addBlended(fv::surfaceScalarField& x, const fv::surfaceScalarField& k, const fv::surfaceScalarField& f) {
    const label nf = x.context().nFaces();
    scalar* o = x.values().data();
    const scalar* kk = k.values().data();
    const scalar* ff = f.values().data();
    parallel_for(nf, VELA_LAMBDA(label j) { o[j] += kk[j] * ff[j]; });
}

// 1 - f (twoPhaseEulerFoam's weight of the "1 in 2" model).
fv::surfaceScalarField oneMinus(const fv::surfaceScalarField& f) {
    fv::surfaceScalarField out(f.context(), "1-f1", scalar(0));
    const label nf = f.context().nFaces();
    scalar* o = out.values().data();
    const scalar* a = f.values().data();
    parallel_for(nf, VELA_LAMBDA(label j) { o[j] = scalar(1) - a[j]; });
    return out;
}

}  // namespace

void TwoPhaseEulerSolver::refuseFaceMomentum() const {
    // v1912's momentumTransferf() builds UgradU only for moving phases and
    // reads the stationary partner's in a virtual mass pair (no reference).
    for (const MPair& pr : mpairs_)
        if ((pr.vm[0] || pr.vm[1]) && (phases_[I(pr.a)].stationary || phases_[I(pr.b)].stationary))
            io::refuse("twoPhaseEulerFoamFaceMomentum",
                       "PIMPLE faceMomentum yes with a virtual mass model between a stationary and a moving phase "
                       "has no reference behaviour (OpenFOAM v1912 aborts: it reads the stationary phase's "
                       "unset UgradU matrix)");
}

void TwoPhaseEulerSolver::faceDragCoefficient(fv::surfaceScalarField& Kdf) const {
    // Blended Kf: Kseg_f (1 - f1 - f2) + Kf_1in2 f1 + Kf_2in1 f2, f1 and f2
    // interpolated, Kf = max(interpolate(alpha_d), residualAlpha_d)
    // interpolate(Ki) (segregated: interpolate(K)); zero on the boundary
    // faces where phase 1's flux is fixed.
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(0, f1, f2);
    const fv::surfaceScalarField f1f = fv::fvc::interpolate(f1);
    const fv::surfaceScalarField f2f = fv::fvc::interpolate(f2);
    {
        scalar* o = Kdf.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    }
    if (segregated_) {
        fv::volScalarField Ks = calculated(ctx, "Ks");
        segregatedDrag(Ks);
        const fv::surfaceScalarField Ksf = fv::fvc::interpolate(Ks);
        fv::surfaceScalarField w(ctx, "1-f1-f2", scalar(0));
        scalar* o = w.values().data();
        const scalar* a = f1f.values().data();
        const scalar* b = f2f.values().data();
        // twoPhaseEulerFoam: f1 - f2.
        if (reacting_)
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = (scalar(1) - a[f]) - b[f]; });
        else
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = a[f] - b[f]; });
        addBlended(Kdf, Ksf, w);
    }
    // twoPhaseEulerFoam weights the "1 in 2" model by 1 - f1.
    const fv::surfaceScalarField w12 = reacting_ ? fv::surfaceScalarField(ctx, "f1", scalar(0)) : oneMinus(f1f);
    for (int disp = 0; disp < 2; ++disp) {
        const DragModel& m = drag_[I(disp)];
        if (!m.present) continue;
        fv::volScalarField Ki = calculated(ctx, "Ki");
        dragOrCdRe(disp, 1 - disp, m, aspect_[I(disp)], sigma_, Ki, 2);
        const Phase& pd = phases_[I(disp)];
        addBlended(Kdf, dispersedKf(*pd.alpha, pd.residualAlpha, Ki), disp == 0 ? (reacting_ ? f1f : w12) : f2f);
    }
    // twoPhaseEulerFoam keeps the drag on fixed-flux faces.
    if (!reacting_) return;
    const scalar* fx = phases_[0].phiFixed.data();
    scalar* o = Kdf.values().data();
    const label nb = ctx.nBoundaryFaces();
    if (nb > 0)
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fx[b] != 0) o[ni + b] = 0;
            });
}

void TwoPhaseEulerSolver::faceVirtualMassCoefficient(fv::surfaceScalarField& Vmf) const {
    // Blended Kf = interpolate(alpha_d) interpolate(Cvm rho_c).
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces(), nb = ctx.nBoundaryFaces();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(1, f1, f2);
    const fv::surfaceScalarField f1f = fv::fvc::interpolate(f1);
    const fv::surfaceScalarField f2f = fv::fvc::interpolate(f2);
    {
        scalar* o = Vmf.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    }
    const fv::surfaceScalarField w12 = reacting_ ? fv::surfaceScalarField(ctx, "f1", scalar(0)) : oneMinus(f1f);
    bool any = false;
    for (int disp = 0; disp < 2; ++disp) {
        if (!vmPresent_[I(disp)]) continue;
        any = true;
        fv::volScalarField Ki = calculated(ctx, "Ki");
        {
            fv::volScalarField Cvm = calculated(ctx, "Cvm");
            virtualMassCvm(vmLamb_[I(disp)], Cvm_[I(disp)], disp, 1 - disp, aspect_[I(disp)], sigma_, Cvm);
            const SP cv = rd(Cvm);
            const SP r = rd(*phases_[I(1 - disp)].thermo->rhoField());
            const SW o = wr(Ki);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = cv(k, b) * r(k, b); });
        }
        addBlended(Vmf, dispersedKf(*phases_[I(disp)].alpha, scalar(-1), Ki),
                   disp == 0 ? (reacting_ ? f1f : w12) : f2f);
    }
    if (!any || nb == 0) return;
    const scalar* fx = phases_[0].phiFixed.data();
    scalar* o = Vmf.values().data();
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            if (fx[b] != 0) o[ni + b] = 0;
        });
}

bool TwoPhaseEulerSolver::blendedFaceForce(int model, fv::surfaceScalarField& Ff) {
    // x = Ff_(1 in 2) f1 - Ff_(2 in 1) f2 with interpolated blending, Ff =
    // interpolate(alpha_d) flux(Fi); then the stored pair's orientation and
    // zero on the faces where its first phase's flux is fixed.
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces(), nb = ctx.nBoundaryFaces();
    const std::array<ForceModel, 2>& ms = model == 3 ? lift_ : wallLub_;
    if (!ms[0].present && !ms[1].present) return false;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(model, f1, f2);
    const fv::surfaceScalarField f1f = fv::fvc::interpolate(f1);
    const fv::surfaceScalarField f2f = fv::fvc::interpolate(f2);
    scalar* o = Ff.values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = ms[I(k)];
        if (!m.present) continue;
        fv::volVectorField Fi = calculatedV(ctx, "Fi");
        pairForce(model, m, k, 1 - k, aspect_[I(k)], sigma_, Fi, true);
        const fv::surfaceScalarField fl = fv::fvc::flux(Fi);
        const fv::surfaceScalarField ad = fv::fvc::interpolate(*phases_[I(k)].alpha);
        // wallDamped lift: damp(Ff) = interpolate(limiter) Ff.
        fv::surfaceScalarField lim(ctx, "limiter", scalar(1));
        const bool damped = model == 3 && m.type == 4 && m.damping != 0;
        if (damped) {
            ensureWallDistance();
            fv::volScalarField d = calculated(ctx, "d");
            phaseDiameter(k, d);
            fv::volScalarField l = calculated(ctx, "limiter");
            const SP dd = rd(d);
            const SP y = rd(*yWall_);
            const scalar Cd = m.c4;
            const int damping = m.damping;
            const scalar pi = scalar(3.14159265358979323846);
            const SW ol = wr(l);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label kk, bool b) {
                    const scalar r = minS(y(kk, b) / (Cd * dd(kk, b)), scalar(1));
                    ol(kk, b) = damping == 1   ? r
                                : damping == 2 ? scalar(0.5) * (scalar(1) - std::cos(pi * r))
                                               : std::sin(pi / scalar(2) * r);
                });
            lim = fv::fvc::interpolate(l);
        }
        const scalar* a = ad.values().data();
        const scalar* x = fl.values().data();
        const scalar* li = lim.values().data();
        // twoPhaseEulerFoam weights the "1 in 2" model by 1 - f1.
        const fv::surfaceScalarField w12 =
            k == 0 && !reacting_ ? oneMinus(f1f) : fv::surfaceScalarField(ctx, "w", scalar(0));
        const scalar* w = (k == 0 ? (reacting_ ? f1f : w12) : f2f).values().data();
        if (k == 0)
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] += (damped ? li[f] * (a[f] * x[f]) : a[f] * x[f]) * w[f]; });
        else
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= (damped ? li[f] * (a[f] * x[f]) : a[f] * x[f]) * w[f]; });
    }
    const std::size_t wi = model == 3 ? 0 : 1;
    if (reacting_ && forceSign_[wi] < 0) parallel_for(nf, VELA_LAMBDA(label f) { o[f] = -o[f]; });
    const scalar* fx = phases_[I(reacting_ ? forceFixedPhase_[wi] : 0)].phiFixed.data();
    if (nb > 0)
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fx[b] != 0) o[ni + b] = 0;
            });
    return true;
}

const Array<scalar>& TwoPhaseEulerSolver::faceDUDt(int i) {
    if (!dudtfValid_[I(i)]) {
        const Phase& ph = phases_[I(i)];
        const label nf = ctx_->nFaces();
        const scalar dt = static_cast<scalar>(time_->deltaT());
        dudtf_[I(i)] = Array<scalar>(nf);
        scalar* o = dudtf_[I(i)].data();
        const scalar* p = ph.phi->values().data();
        const scalar* p0 = ph.phi0.data();
        const scalar* rf = lts_ ? rDeltaTf_.data() : nullptr;
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = byDtf(rf, f, p[f] - p0[f], dt); });
        dudtfValid_[I(i)] = true;
    }
    return dudtf_[I(i)];
}

void TwoPhaseEulerSolver::stepFaceMomentum(bool final, const io::Dictionary& pimple) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    log_ << "Constructing face momentum equations\n";
    for (Phase& ph : phases_) ph.U->updateCoeffs();
    lazyFirstKinematics();
    // fluid.momentumTransfer() and momentumTransferf(): the virtual mass
    // (cells) and the face drag and virtual mass of this corrector.
    if (!KdfU_) KdfU_ = std::make_unique<fv::surfaceScalarField>(ctx, "Kdf", scalar(0));
    if (!VmfU_) VmfU_ = std::make_unique<fv::surfaceScalarField>(ctx, "Vmf", scalar(0));
    faceDragCoefficient(*KdfU_);
    faceVirtualMassCoefficient(*VmfU_);
    Array<scalar> Vm;
    virtualMassCoefficient(Vm);
    // UgradU_i & U_i, UgradU_i = fvm::div(phi_i, U_i) - fvm::Sp(fvc::div(phi_i), U_i).
    for (int i = 0; i < 2; ++i) {
        Phase& ph = phases_[I(i)];
        fv::volVectorField& U = *ph.U;
        const std::string un = U.name();
        fv::fvVectorMatrix B = fv::fvm::div(*ph.phi, U, schemes_.div("div(" + ph.phi->name() + "," + un + ")"),
                                            schemes_.grad("grad(" + un + ")"));
        const auto divPhi = fv::fvc::div(*ph.phi);
        const fv::FvView v = ctx.view();
        scalar* D = B.ldu().diag().data();
        const scalar* dp = divPhi.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] = D[c] - v.m.V[c] * dp[c]; });
        // + MRF.DDt(U): the frame acceleration Omega x U as an explicit
        // source, part of the matrix's residual (A psi - b).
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
    Array<scalar> noDrag(nc);
    {
        scalar* z = noDrag.data();
        parallel_for(nc, VELA_LAMBDA(label c) { z[c] = 0; });
    }
    for (int i = 0; i < 2; ++i) assembleMomentum(i, noDrag, Vm, final);
    profileMark("momentum");
    const label nE = std::max<label>(1, pimple.getOrDefault<label>("nEnergyCorrectors", 1));
    for (label e = 0; e < nE; ++e) {
        solveEnergy(final);
        // fluid.correct() at the end of EEqns.H: IATE again, then the
        // continuity errors.
        for (int i = 0; i < 2; ++i)
            if (phases_[static_cast<std::size_t>(i)].iate) correctIATEReacting(i, final);
        correctLinearTsubDiameters();
        for (int i = 0; i < 2; ++i) continuityErrors(i);
        correctPhaseTransfer();
    }
    correctPressureFace(final);
    // fluid.correctKinematics(): DUDt, DUDtf (once they exist), K, dpdt.
    for (int i = 0; i < 2; ++i) substantiveDerivative(i, false);
    for (int i = 0; i < 2; ++i) {
        if (!dudtfValid_[I(i)]) continue;
        dudtfValid_[I(i)] = false;
        (void)faceDUDt(i);
    }
    (void)nf;
    for (int i = 0; i < 2; ++i) updateKineticEnergy(i);
    updateDpdt();
    if (final || turbulenceEveryOuter_) correctPhaseTurbulence(final);
}

void TwoPhaseEulerSolver::correctPressureFace(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    Phase& p1 = phases_[0];
    Phase& p2 = phases_[1];
    const label* own = v.m.owner;
    const bool mrf = !mrf_->empty();
    // MRF.absolute(phi_i.oldTime()).
    std::array<Array<scalar>, 2> phi0Abs;
    if (mrf)
        for (int i = 0; i < 2; ++i) {
            phi0Abs[I(i)] = phases_[I(i)].phi0.clone();
            mrf_->makeAbsolute(phi0Abs[I(i)]);
        }

    // alphaf1, alphaf2 = 1 - alphaf1.
    const fv::surfaceScalarField af1 = fv::fvc::interpolate(*p1.alpha);
    fv::surfaceScalarField af2(ctx, "alphaf2", scalar(0));
    {
        const scalar* a = af1.values().data();
        scalar* o = af2.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = scalar(1) - a[f]; });
    }
    const std::array<const fv::surfaceScalarField*, 2> af = {&af1, &af2};

    // alphaRhof0_i = interpolate(max(alpha_i.oldTime(), residualAlpha_i) rho_i.oldTime()).
    std::array<std::unique_ptr<fv::surfaceScalarField>, 2> aRho0f;
    for (int i = 0; i < 2; ++i) {
        const Phase& ph = phases_[I(i)];
        fv::volScalarField x = calculated(ctx, "alphaRho0");
        const SP a0 = rd(ph.alpha0, ph.alpha0B);
        const SP r0 = rd(ph.rho0, ph.rho0B);
        const scalar ra = ph.residualAlpha;
        const SW o = wr(x);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(a0(k, b), ra) * r0(k, b); });
        aRho0f[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
    }

    // Kdf = fluid.Kdf() (after the energy equations); the momentum
    // equations' face drag and virtual mass (Kdfs_, Vmfs_) enter AFf and the
    // explicit fluxes.
    fv::surfaceScalarField Kdf(ctx, "Kdf", scalar(0));
    faceDragCoefficient(Kdf);
    const fv::surfaceScalarField& KdfU = *KdfU_;
    const fv::surfaceScalarField& VmfU = *VmfU_;

    // rAUf_i = 1/(byDt(alphaRhof0_i) + interpolate(A_i) + AFf), AFf = Kdf +
    // byDt(Vmf) (v1912 uses the first phase's AFf for both phases: the same
    // field with two phases).
    std::array<std::unique_ptr<fv::surfaceScalarField>, 2> rAUf;
    for (int i = 0; i < 2; ++i) {
        fv::volScalarField Af = calculated(ctx, "A");
        {
            const Array<scalar> A = UEqn_[I(i)]->A();
            const scalar* pa = A.data();
            const SW o = wr(Af);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = pa[b ? own[ni + k] : k]; });
        }
        const fv::surfaceScalarField Aff = fv::fvc::interpolate(Af);
        rAUf[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "rAUf." + phases_[I(i)].name, scalar(0));
        scalar* o = rAUf[I(i)]->values().data();
        const scalar* ar = aRho0f[I(i)]->values().data();
        const scalar* aa = Aff.values().data();
        const scalar* kd = KdfU.values().data();
        const scalar* vm = VmfU.values().data();
        const scalar* rf = lts_ ? rDeltaTf_.data() : nullptr;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar AFf = kd[f] + byDtf(rf, f, vm[f], dt);
                o[f] = v.active(f) != 0 ? scalar(1.0) / ((byDtf(rf, f, ar[f], dt) + aa[f]) + AFf) : scalar(0);
            });
    }

    // phiFf_i: the explicit part of the virtual mass,
    // -rAUf_i Vmf (byDt(phi_i.oldTime()) + DUDtf_other).
    std::array<fv::surfaceScalarField, 2> phiFf = {fv::surfaceScalarField(ctx, "phiFf1", scalar(0)),
                                                   fv::surfaceScalarField(ctx, "phiFf2", scalar(0))};
    if (vmPresent_[0] || vmPresent_[1]) {
        for (int i = 0; i < 2; ++i) {
            const Array<scalar>& dd = faceDUDt(1 - i);
            scalar* o = phiFf[I(i)].values().data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* vm = VmfU.values().data();
            const scalar* p0 = mrf ? phi0Abs[I(i)].data() : phases_[I(i)].phi0.data();
            const scalar* d = dd.data();
            const scalar* rf = lts_ ? rDeltaTf_.data() : nullptr;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    o[f] = v.active(f) != 0 ? ((-r[f]) * vm[f]) * (byDtf(rf, f, p0[f], dt) + d[f]) : scalar(0);
                });
        }
    }

    // + rAUf_1 Ff on phase 1, - rAUf_2 Ff on phase 2, for lift then wall
    // lubrication (Ff with v1912's pair-orientation sign, as the cell force
    // of the pU corrector takes it).
    for (const int model : {3, 4}) {
        fv::surfaceScalarField Ff(ctx, "Ff", scalar(0));
        if (!blendedFaceForce(model, Ff)) continue;
        const int s1 = 0;
        for (int i = 0; i < 2; ++i) {
            scalar* o = phiFf[I(i)].values().data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* x = Ff.values().data();
            if (i == s1)
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] += v.active(f) != 0 ? r[f] * x[f] : scalar(0); });
            else
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] += v.active(f) != 0 ? (-r[f]) * x[f] : scalar(0); });
        }
    }
    // Phase pressure: + rAUf_i interpolate(pPrime_i) snGrad(alpha_i)|Sf| on
    // each phase; DByAf_i = rAUf_i interpolate(pPrime_i) for the implicit
    // phase pressure of the next alpha solve.
    const bool pPrimeImplicit = hasPhasePressure() && implicitPhasePressure_;
    std::array<fv::surfaceScalarField, 2> DByAf = {fv::surfaceScalarField(ctx, "DByAf1", scalar(0)),
                                                   fv::surfaceScalarField(ctx, "DByAf2", scalar(0))};
    if (hasPhasePressure()) {
        for (int i = 0; i < 2; ++i) {
            fv::volScalarField pp = calculated(ctx, "pPrime");
            phasePPrime(i, pp);
            const fv::surfaceScalarField ppf = fv::fvc::interpolate(pp);
            const fv::volScalarField& ai = *phases_[I(i)].alpha;
            const fv::surfaceScalarField sn = fv::fvc::snGrad(ai, schemes_.snGrad("snGrad(" + ai.name() + ")"),
                                                              schemes_.grad("grad(" + ai.name() + ")"));
            scalar* o = phiFf[I(i)].values().data();
            scalar* od = DByAf[I(i)].values().data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* q = ppf.values().data();
            const scalar* g = sn.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    const scalar pb = r[f] * q[f];
                    o[f] += pb * (g[f] * v.m.magSf[f]);
                    od[f] = pb;
                });
        }
    }
    // Turbulent dispersion: + rAUf_1 interpolate(D) snGrad(alpha_1)|Sf| on
    // the stored pair's first phase, - rAUf_2 interpolate(D) snGrad(alpha_1)
    // |Sf| on the other; with the implicit phase pressure, DByAf of the
    // stored first phase gains rAUf_1 interpolate(D).
    if (hasTurbulentDispersion()) {
        fv::volScalarField D = calculated(ctx, "D");
        turbulentDispersion(D);
        const fv::surfaceScalarField Df = fv::fvc::interpolate(D);
        const int s1 = tdStoredSecond_ ? 1 : 0;
        const fv::volScalarField& a1 = *phases_[I(s1)].alpha;
        const fv::surfaceScalarField sn =
            fv::fvc::snGrad(a1, schemes_.snGrad("snGrad(" + a1.name() + ")"), schemes_.grad("grad(" + a1.name() + ")"));
        for (int i = 0; i < 2; ++i) {
            scalar* o = phiFf[I(i)].values().data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* d = Df.values().data();
            const scalar* g = sn.values().data();
            const scalar sgn = i == s1 ? scalar(1) : scalar(-1);
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += sgn * ((r[f] * d[f]) * (g[f] * v.m.magSf[f]));
                });
        }
        if (pPrimeImplicit) {
            scalar* o = DByAf[I(s1)].values().data();
            const scalar* r = rAUf[I(s1)]->values().data();
            const scalar* d = Df.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] = o[f] + r[f] * d[f];
                });
        }
    }
    // twoPhaseSystem::solve's DbyA = DByAf_1 + DByAf_2.
    if (pPrimeImplicit) {
        if (!pPrimeByA_) pPrimeByA_ = std::make_unique<fv::surfaceScalarField>(ctx, "pPrimeByA", scalar(0));
        scalar* o = pPrimeByA_->values().data();
        const scalar* d1 = DByAf[0].values().data();
        const scalar* d2 = DByAf[1].values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? d1[f] + d2[f] : scalar(0); });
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
        // MRF.correctBoundaryFlux: the fixed boundary fluxes from the
        // velocities, relative to the rotating frames.
        if (nb > 0)
            for (Phase& ph : phases_) {
                Array<scalar> fb(nb);
                scalar* ob = fb.data();
                const Vec3* ub = ph.U->boundary().data();
                parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = dot(v.m.Sf[ni + b], ub[b]); });
                if (mrf) mrf_->makeRelativeBoundary(fb);
                scalar* pf = ph.phi->values().data();
                const scalar* fx = ph.phiFixed.data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0) pf[ni + b] = ob[b];
                    });
            }
        if (!hasPRghOld_) {
            pRghOld_ = p.internal().clone();
            hasPRghOld_ = true;
        }
        std::array<const fv::surfaceScalarField*, 2> rhof;
        const fv::surfaceScalarField rhof1 = fv::fvc::interpolate(*p1.thermo->rhoField());
        const fv::surfaceScalarField rhof2 = fv::fvc::interpolate(*p2.thermo->rhoField());
        rhof = {&rhof1, &rhof2};

        // alpharAUf_i = max(alphaf_i, residualAlpha_i) rAUf_i.
        std::array<fv::surfaceScalarField, 2> alpharAUf = {fv::surfaceScalarField(ctx, "alpharAUf1", scalar(0)),
                                                           fv::surfaceScalarField(ctx, "alpharAUf2", scalar(0))};
        for (int i = 0; i < 2; ++i) {
            scalar* o = alpharAUf[I(i)].values().data();
            const scalar* a = af[I(i)]->values().data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar ra = phases_[I(i)].residualAlpha;
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = maxS(a[f], ra) * r[f]; });
        }

        // phigF_i = alpharAUf_i (ghSnGradRho - alphaf_o (rhof_i - rhof_o)
        // (g & Sf)) + phiFf_i.
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        std::array<fv::surfaceScalarField, 2> phigF = {fv::surfaceScalarField(ctx, "phigF1", scalar(0)),
                                                       fv::surfaceScalarField(ctx, "phigF2", scalar(0))};
        for (int i = 0; i < 2; ++i) {
            scalar* o = phigF[I(i)].values().data();
            const scalar* ar = alpharAUf[I(i)].values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* ao = af[I(1 - i)]->values().data();
            const scalar* ri = rhof[I(i)]->values().data();
            const scalar* ro = rhof[I(1 - i)]->values().data();
            const scalar* pf = phiFf[I(i)].values().data();
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    o[f] = ar[f] * (ghs - (ao[f] * (ri[f] - ro[f])) * dot(g, v.m.Sf[f])) + pf[f];
                });
        }

        // phiHbyA_i = rAUf_i (alphaRhof0_i byDt(phi_i.oldTime()) +
        // flux(UEqn_i.H())) - phigF_i; the faces where phi_i is fixed keep
        // phi_i (the copy's fixed patches ignore the assignment).
        std::array<fv::surfaceScalarField, 2> phiHbyA = {fv::surfaceScalarField(ctx, "phiHbyA1", scalar(0)),
                                                         fv::surfaceScalarField(ctx, "phiHbyA2", scalar(0))};
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[I(i)];
            fv::volVectorField Hv = calculatedV(ctx, "H");
            {
                const Array<Vec3> H = UEqn_[I(i)]->H();
                const Vec3* h = H.data();
                const VW o = wr(Hv);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = h[b ? own[ni + k] : k]; });
            }
            evaluateSymmetryPatches(Hv);
            const fv::surfaceScalarField fH = fv::fvc::flux(Hv);
            scalar* o = phiHbyA[I(i)].values().data();
            const scalar* r = rAUf[I(i)]->values().data();
            const scalar* ar = aRho0f[I(i)]->values().data();
            const scalar* p0 = mrf ? phi0Abs[I(i)].data() : ph.phi0.data();
            const scalar* fh = fH.values().data();
            const scalar* pg = phigF[I(i)].values().data();
            const scalar* pc = ph.phi->values().data();
            const scalar* fx = ph.phiFixed.data();
            const scalar* rf = lts_ ? rDeltaTf_.data() : nullptr;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    if (f >= ni && fx[f - ni] != 0) {
                        o[f] = pc[f];
                        return;
                    }
                    o[f] = r[f] * (ar[f] * byDtf(rf, f, p0[f], dt) + fh[f]) - pg[f];
                });
        }

        // phiHbyA = alphaf1 (phiHbyA1 - phiKdPhif1) + alphaf2 (phiHbyA2 -
        // phiKdPhif2), phiKdPhif_i = -rAUf_i Kdf_U phi_o; rAUf = mag(alphaf1
        // alpharAUf1 + alphaf2 alpharAUf2).
        fv::surfaceScalarField phiHbyAm(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAUfm(ctx, "rAUf", scalar(0));
        Array<scalar> phiAbs1, phiAbs2;
        {
            scalar* o = phiHbyAm.values().data();
            scalar* orf = rAUfm.values().data();
            const scalar* a1 = af1.values().data();
            const scalar* a2 = af2.values().data();
            const scalar* h1 = phiHbyA[0].values().data();
            const scalar* h2 = phiHbyA[1].values().data();
            const scalar* r1 = rAUf[0]->values().data();
            const scalar* r2 = rAUf[1]->values().data();
            const scalar* kd = KdfU.values().data();
            // The drag fluxes use the absolute phase fluxes.
            if (mrf) {
                phiAbs1 = p1.phi->values().clone();
                phiAbs2 = p2.phi->values().clone();
                mrf_->makeAbsolute(phiAbs1);
                mrf_->makeAbsolute(phiAbs2);
            }
            const scalar* f1 = mrf ? phiAbs1.data() : p1.phi->values().data();
            const scalar* f2 = mrf ? phiAbs2.data() : p2.phi->values().data();
            const scalar* ar1 = alpharAUf[0].values().data();
            const scalar* ar2 = alpharAUf[1].values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        orf[f] = 0;
                        return;
                    }
                    const scalar k1 = ((-r1[f]) * kd[f]) * f2[f];
                    const scalar k2 = ((-r2[f]) * kd[f]) * f1[f];
                    o[f] = a1[f] * (h1[f] - k1) + a2[f] * (h2[f] - k2);
                    orf[f] = absS(a1[f] * ar1[f] + a2[f] * ar2[f]);
                });
        }
        if (mrf) mrf_->makeRelative(phiHbyAm);
        // fixedFluxPressure: snGrad = (phiHbyA - (alphaf1 phi1 + alphaf2 phi2))/(|Sf| rAUf)
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
            if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
            const label s0 = mp->start();
            const scalar* ph = phiHbyAm.values().data();
            const scalar* a1 = af1.values().data();
            const scalar* a2 = af2.values().data();
            const scalar* f1 = p1.phi->values().data();
            const scalar* f2 = p2.phi->values().data();
            const scalar* ra = rAUfm.values().data();
            scalar* g = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    g[k] = (ph[f] - (a1[f] * f1[f] + a2[f] * f2[f])) / (v.m.magSf[f] * ra[f]);
                });
        }

        // The compressibility parts and the mass transfer.
        p.updateCoeffs();
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* pp = dynamic_cast<fv::PrghPressurePatchField*>(&p.patchField(i));
            if (!pp || pp->size() == 0) continue;
            const scalar* rv = pp->refValue().data();
            scalar* pb = p.boundary().data() + pp->boundaryStart();
            parallel_for(pp->size(), VELA_LAMBDA(label k) { pb[k] = rv[k]; });
        }
        Array<scalar> d1, s1, d2, s2;
        phaseCompressibility(0, d1, s1, finalIter);
        phaseCompressibility(1, d2, s2, finalIter);
        addOptionMassToPressure(0, s1);
        addOptionMassToPressure(1, s2);
        for (int i = 0; i < 2; ++i) {
            Array<scalar> md;
            if (!phaseMassTransferDmdt(i, md)) continue;
            scalar* S = (i == 0 ? s1 : s2).data();
            const scalar* m = md.data();
            const scalar* r = phases_[I(i)].thermo->rhoField()->internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (m[c] / r[c]); });
        }
        const Array<scalar> pRgh0 = p.internal().clone();
        const Array<scalar> pRgh0B = p.boundary().clone();

        const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyAm);
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            const bool finalNonOrth = nonOrth == nNonOrth;
            fv::fvScalarMatrix M = fv::fvm::laplacian(rAUfm, p, lapS, gradP);
            M.negate();
            std::unique_ptr<fv::fvScalarMatrix> Mt;
            if (transonic_) {
                M.addSource(divPhiHbyA.internal(), -1);
                Mt = transonicPressureMatrix(M, {&s1, &s2}, false);
            } else {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* dv = divPhiHbyA.internal().data();
                const scalar* a = d1.data();
                const scalar* b = d2.data();
                const scalar* sa = s1.data();
                const scalar* sb = s2.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        S[c] -= v.m.V[c] * dv[c];
                        D[c] = (a[c] + b[c]) + D[c];
                        S[c] = (sa[c] + sb[c]) + S[c];
                    });
            }
            // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
            (void)finalIter;
            const bool finalInner = finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            logSolve((Mt ? *Mt : M).solve(linearSolver(finalInner ? pName + "Final" : pName)));
            profileMark("pressure solve");
            if (!finalNonOrth) continue;

            // phi = phiHbyA + flux; mSfGradp = flux/rAUf; phi_is = phiHbyA_i
            // + alpharAUf_i mSfGradp; phir = ((phi2s + rAUf2 Kdf phi1s) -
            // (phi1s + rAUf1 Kdf phi2s))/(1 - rAUf1 rAUf2 Kdf^2);
            // phi1 = phi - alphaf2 phir, phi2 = phi + alphaf1 phir.
            const auto fl = M.flux();
            {
                const scalar* a = phiHbyAm.values().data();
                const scalar* b = fl.values().data();
                const scalar* ra = rAUfm.values().data();
                const scalar* h1 = phiHbyA[0].values().data();
                const scalar* h2 = phiHbyA[1].values().data();
                const scalar* ar1 = alpharAUf[0].values().data();
                const scalar* ar2 = alpharAUf[1].values().data();
                const scalar* r1 = rAUf[0]->values().data();
                const scalar* r2 = rAUf[1]->values().data();
                const scalar* kd = Kdf.values().data();
                const scalar* a1 = af1.values().data();
                const scalar* a2 = af2.values().data();
                const scalar* fx1 = p1.phiFixed.data();
                const scalar* fx2 = p2.phiFixed.data();
                scalar* out = phi_->values().data();
                scalar* f1 = p1.phi->values().data();
                scalar* f2 = p2.phi->values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) {
                            out[f] = 0;
                            return;
                        }
                        out[f] = a[f] + b[f];
                        const scalar m = b[f] / ra[f];
                        const scalar phi1s = h1[f] + ar1[f] * m;
                        const scalar phi2s = h2[f] + ar2[f] * m;
                        const scalar phir = ((phi2s + (r2[f] * kd[f]) * phi1s) - (phi1s + (r1[f] * kd[f]) * phi2s)) /
                                            (scalar(1.0) - (r1[f] * r2[f]) * (kd[f] * kd[f]));
                        const bool bf = f >= ni;
                        if (!bf || fx1[f - ni] == 0) f1[f] = out[f] - a2[f] * phir;
                        if (!bf || fx2[f - ni] == 0) f2[f] = out[f] + a1[f] * phir;
                    });
            }
            // U_i = reconstruct(phi_i), its conditions corrected.
            for (int i = 0; i < 2; ++i) {
                Phase& ph = phases_[I(i)];
                std::unique_ptr<fv::surfaceScalarField> phiA;
                if (mrf) {
                    phiA = std::make_unique<fv::surfaceScalarField>(ctx, ph.phi->name());
                    phiA->values() = ph.phi->values().clone();
                    mrf_->makeAbsolute(*phiA);
                }
                const fv::volVectorField rec = fv::fvc::reconstruct(mrf ? *phiA : *ph.phi, emulateV1912Aliasing());
                ph.U->internal() = rec.internal().clone();
                assignBoundary(*ph.U, rec.boundary());
                ph.U->correctBoundaryConditions();
            }
            mixtureVelocity();
            // The phase dilatation rates (dgdt) as the pU corrector sets them.
            {
                scalar* g = dgdt_.data();
                const scalar* a1 = p1.alpha->internal().data();
                const scalar* a2 = p2.alpha->internal().data();
                const Array<scalar> c1 = compressibilityApply(0, d1, s1);
                const Array<scalar> c2 = compressibilityApply(1, d2, s2);
                const scalar* m1 = c1.data();
                const scalar* m2 = c2.data();
                parallel_for(nc, VELA_LAMBDA(label c) { g[c] = a1[c] * m2[c] - a2[c] * m1[c]; });
            }
        }

        // p = max(p_rgh + rho gh, pMin); p_rgh = p - rho gh; rho_i += psi_i
        // (p_rgh - p_rgh_0).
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
        for (Phase& ph : phases_) {
            thermo::FluidThermo& th = *ph.thermo;
            Array<scalar> dc(nc), db(nb);
            scalar* oc = dc.data();
            scalar* ob = db.data();
            const scalar* psc = th.psi().internal().data();
            const scalar* psb = th.psi().boundary().data();
            const scalar* pi = p.internal().data();
            const scalar* pb = p.boundary().data();
            const scalar* qi = pRgh0.data();
            const scalar* qb = pRgh0B.data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * (pi[c] - qi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = psb[b] * (pb[b] - qb[b]); });
            th.correctRho(dc, db, -std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max());
        }
        mixtureDensity();
        pRghFromP();
        p.correctBoundaryConditions();
    }
}

}  // namespace vela::solvers
