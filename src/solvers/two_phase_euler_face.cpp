// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// twoPhaseEulerFoam with PIMPLE faceMomentum yes (OpenFOAM v1912's pUf
// corrector): phase momentum equations without time derivatives or drag,
// face coefficients rAUf with the time derivative, virtual mass and drag on
// the faces, the phase fluxes from the partial elimination of the face drag
// and the phase velocities reconstructed from them.
#include <array>
#include <limits>
#include <memory>
#include <string>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

std::size_t I(int i) { return static_cast<std::size_t>(i); }

}  // namespace

void TwoPhaseEulerSolver::stepFaceMomentumTwoPhase(bool final) {
    // pUf/UEqns.H: div(alphaRhoPhi, U) - Sp(div(alphaRhoPhi), U) +
    // MRF.DDt(alpha rho, U) + stress + Vm (UgradU_i - (UgradU_j & U_j)).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    log_ << "Constructing face momentum equations\n";
    for (Phase& ph : phases_) mrf_->correctBoundaryVelocity(*ph.U);
    for (Phase& ph : phases_) ph.U->updateCoeffs();
    Array<scalar> Vm;
    virtualMassCoefficient(Vm);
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
    solveEnergy(final);
    correctPressureFaceTwoPhase(final);
    for (int i = 0; i < 2; ++i) updateKineticEnergy(i);
    updateDpdt();
    // pUf/DDtU.H: ddtPhi_i = (phi_i - phi_i.oldTime())/deltaT.
    {
        const label nf = ctx.nFaces();
        const scalar dt = static_cast<scalar>(time_->deltaT());
        for (int i = 0; i < 2; ++i) {
            if (ddtPhi_[I(i)].size() != nf) ddtPhi_[I(i)] = Array<scalar>(nf);
            scalar* o = ddtPhi_[I(i)].data();
            const scalar* p = phases_[I(i)].phi->values().data();
            const scalar* p0 = phases_[I(i)].phi0.data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = (p[f] - p0[f]) / dt; });
        }
    }
    if (final) correctPhaseTurbulence(final);
}

void TwoPhaseEulerSolver::correctPressureFaceTwoPhase(bool finalIter) {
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
    // createDDtU.H: zero until the first DDtU.H (phi_i.oldTime() is created
    // as a copy of phi_i).
    for (int i = 0; i < 2; ++i)
        if (ddtPhi_[I(i)].size() != nf) {
            ddtPhi_[I(i)] = Array<scalar>(nf);
            scalar* o = ddtPhi_[I(i)].data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
        }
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

    // Kdf = fluid.Kdf(), Vmf = fluid.Vmf() (after the energy equation).
    fv::surfaceScalarField Kdf(ctx, "Kdf", scalar(0));
    faceDragCoefficient(Kdf);
    fv::surfaceScalarField Vmf(ctx, "Vmf", scalar(0));
    faceVirtualMassCoefficient(Vmf);

    // rAUf_i = 1/((alphaRhof0_i + Vmf)/deltaT + interpolate(A_i) + Kdf).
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
        const scalar* kd = Kdf.values().data();
        const scalar* vm = Vmf.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                o[f] = v.active(f) != 0 ? scalar(1.0) / (((ar[f] + vm[f]) / dt + aa[f]) + kd[f]) : scalar(0);
            });
    }

    // Df_i = interpolate(D + pPrime_i); pPrimeByA = rAUf1 Df1 + rAUf2 Df2
    // (implicit phase pressure); Ff = lift Ff + wall-lubrication Ff;
    // Ff1 = Df1 snGrad(alpha1)|Sf| + Ff, Ff2 = -Df2 snGrad(alpha1)|Sf| - Ff.
    std::array<fv::surfaceScalarField, 2> Ffi = {fv::surfaceScalarField(ctx, "Ff1", scalar(0)),
                                                 fv::surfaceScalarField(ctx, "Ff2", scalar(0))};
    {
        fv::volScalarField D = calculated(ctx, "D");
        turbulentDispersion(D);
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> Df;
        for (int i = 0; i < 2; ++i) {
            fv::volScalarField pp = calculated(ctx, "pPrime");
            phasePPrime(i, pp);
            fv::volScalarField x = calculated(ctx, "D+pPrime");
            const SP dd = rd(D);
            const SP q = rd(pp);
            const SW o = wr(x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = dd(k, b) + q(k, b); });
            Df[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
        }
        if (implicitPhasePressure_) {
            if (!pPrimeByA_) pPrimeByA_ = std::make_unique<fv::surfaceScalarField>(ctx, "pPrimeByA", scalar(0));
            scalar* o = pPrimeByA_->values().data();
            const scalar* r1 = rAUf[0]->values().data();
            const scalar* r2 = rAUf[1]->values().data();
            const scalar* d1 = Df[0]->values().data();
            const scalar* d2 = Df[1]->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r1[f] * d1[f] + r2[f] * d2[f] : scalar(0); });
        }
        fv::surfaceScalarField Ff(ctx, "Ff", scalar(0));
        for (const int model : {3, 4}) {
            fv::surfaceScalarField x(ctx, "Ff", scalar(0));
            if (!blendedFaceForce(model, x)) continue;
            scalar* o = Ff.values().data();
            const scalar* a = x.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + a[f]; });
        }
        const fv::volScalarField& a1 = *p1.alpha;
        const fv::surfaceScalarField sn =
            fv::fvc::snGrad(a1, schemes_.snGrad("snGrad(" + a1.name() + ")"), schemes_.grad("grad(" + a1.name() + ")"));
        scalar* o1 = Ffi[0].values().data();
        scalar* o2 = Ffi[1].values().data();
        const scalar* d1 = Df[0]->values().data();
        const scalar* d2 = Df[1]->values().data();
        const scalar* g = sn.values().data();
        const scalar* ff = Ff.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                const scalar s = g[f] * v.m.magSf[f];
                o1[f] = d1[f] * s + ff[f];
                o2[f] = (-d2[f]) * s - ff[f];
            });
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
        const fv::surfaceScalarField rhof1 = fv::fvc::interpolate(*p1.thermo->rhoField());
        const fv::surfaceScalarField rhof2 = fv::fvc::interpolate(*p2.thermo->rhoField());
        const std::array<const fv::surfaceScalarField*, 2> rhof = {&rhof1, &rhof2};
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

        // phig_i = alpharAUf_i (ghSnGradRho - alphaf_o (rhof_i - rhof_o) (g & Sf)).
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        std::array<fv::surfaceScalarField, 2> phig = {fv::surfaceScalarField(ctx, "phig1", scalar(0)),
                                                      fv::surfaceScalarField(ctx, "phig2", scalar(0))};
        for (int i = 0; i < 2; ++i) {
            scalar* o = phig[I(i)].values().data();
            const scalar* ar = alpharAUf[I(i)].values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* ao = af[I(1 - i)]->values().data();
            const scalar* ri = rhof[I(i)]->values().data();
            const scalar* ro = rhof[I(1 - i)]->values().data();
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    o[f] = ar[f] * (ghs - (ao[f] * (ri[f] - ro[f])) * dot(g, v.m.Sf[f]));
                });
        }

        // The drag fluxes use the absolute phase fluxes.
        Array<scalar> phiAbs1, phiAbs2;
        if (mrf) {
            phiAbs1 = p1.phi->values().clone();
            phiAbs2 = p2.phi->values().clone();
            mrf_->makeAbsolute(phiAbs1);
            mrf_->makeAbsolute(phiAbs2);
        }
        const std::array<const scalar*, 2> phiAbs = {mrf ? phiAbs1.data() : p1.phi->values().data(),
                                                     mrf ? phiAbs2.data() : p2.phi->values().data()};

        // phiHbyA_i = rAUf_i ((alphaRhof0_i + Vmf) MRF.absolute(phi_i.oldTime())/deltaT
        //   + flux(UEqn_i.H()) + Vmf ddtPhi_o + Kdf MRF.absolute(phi_o) - Ff_i);
        // the faces where phi_i is fixed keep phi_i (the copy's fixed
        // patches ignore the assignment).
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
            const scalar* vm = Vmf.values().data();
            const scalar* kd = Kdf.values().data();
            const scalar* p0 = mrf ? phi0Abs[I(i)].data() : ph.phi0.data();
            const scalar* fh = fH.values().data();
            const scalar* ddo = ddtPhi_[I(1 - i)].data();
            const scalar* po = phiAbs[I(1 - i)];
            const scalar* fi = Ffi[I(i)].values().data();
            const scalar* pc = ph.phi->values().data();
            const scalar* fx = ph.phiFixed.data();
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
                    o[f] = r[f] * (((((ar[f] + vm[f]) * p0[f]) / dt + fh[f]) + vm[f] * ddo[f]) + kd[f] * po[f] - fi[f]);
                });
        }

        // phiHbyA = alphaf1 (phiHbyA1 - phig1) + alphaf2 (phiHbyA2 - phig2);
        // then phiHbyA_i -= phig_i (not on fixed faces); rAUf = mag(alphaf1
        // alpharAUf1 + alphaf2 alpharAUf2).
        fv::surfaceScalarField phiHbyAm(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAUfm(ctx, "rAUf", scalar(0));
        {
            scalar* o = phiHbyAm.values().data();
            scalar* orf = rAUfm.values().data();
            const scalar* a1 = af1.values().data();
            const scalar* a2 = af2.values().data();
            scalar* h1 = phiHbyA[0].values().data();
            scalar* h2 = phiHbyA[1].values().data();
            const scalar* g1 = phig[0].values().data();
            const scalar* g2 = phig[1].values().data();
            const scalar* ar1 = alpharAUf[0].values().data();
            const scalar* ar2 = alpharAUf[1].values().data();
            const scalar* fx1 = p1.phiFixed.data();
            const scalar* fx2 = p2.phiFixed.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        orf[f] = 0;
                        return;
                    }
                    o[f] = a1[f] * (h1[f] - g1[f]) + a2[f] * (h2[f] - g2[f]);
                    orf[f] = absS(a1[f] * ar1[f] + a2[f] * ar2[f]);
                    const bool bf = f >= ni;
                    if (!bf || fx1[f - ni] == 0) h1[f] -= g1[f];
                    if (!bf || fx2[f - ni] == 0) h2[f] -= g2[f];
                });
        }
        if (mrf) mrf_->makeRelative(phiHbyAm);
        // fixedFluxPressure: snGrad = (phiHbyA - (alphaf1 phi1 + alphaf2 phi2))/(|Sf| rAUf)
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
            if (!mp || mp->type() != "fixedFluxPressure" || mp->size() == 0) continue;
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

        // The compressibility parts (the conditions updated first).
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
            const bool finalInner = finalIter && finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            logSolve((Mt ? *Mt : M).solve(linearSolver(finalInner ? pName + "Final" : pName)));
            profileMark("pressure solve");
            if (!finalNonOrth) continue;

            // phi = phiHbyA + flux; mSfGradp = flux/rAUf;
            // phi_is = phiHbyA_i + alpharAUf_i mSfGradp - rAUf_i Kdf phi_o;
            // phir = ((phi2s + rAUf2 Kdf phi1s) - (phi1s + rAUf1 Kdf phi2s))
            //   /(1 - rAUf1 rAUf2 Kdf^2); phi1 = phi - alphaf2 phir,
            // phi2 = phi + alphaf1 phir.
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
                const scalar* q1 = phiAbs[0];
                const scalar* q2 = phiAbs[1];
                scalar* out = phi_->values().data();
                // The absolute fluxes are copies when there are MRF zones;
                // otherwise phi_is reads phi_o before it is overwritten (the
                // per-face update keeps that order).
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
                        const scalar phi1s = (h1[f] + ar1[f] * m) - (r1[f] * kd[f]) * q2[f];
                        const scalar phi2s = (h2[f] + ar2[f] * m) - (r2[f] * kd[f]) * q1[f];
                        const scalar phir = ((phi2s + (r2[f] * kd[f]) * phi1s) - (phi1s + (r1[f] * kd[f]) * phi2s)) /
                                            (scalar(1.0) - (r1[f] * r2[f]) * (kd[f] * kd[f]));
                        const bool bf = f >= ni;
                        if (!bf || fx1[f - ni] == 0) f1[f] = out[f] - a2[f] * phir;
                        if (!bf || fx2[f - ni] == 0) f2[f] = out[f] + a1[f] * phir;
                    });
            }
            // U_i = reconstruct(MRF.absolute(phi_i)), its conditions corrected.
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
            // dgdt = alpha1 (pEqnComp2 & p_rgh) - alpha2 (pEqnComp1 & p_rgh).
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
