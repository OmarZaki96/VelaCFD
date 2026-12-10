// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam's multiComponentPhaseModel: the mass fraction
// equations of a phase's active species (YEqns.H, after the phase
// fractions and before the momentum equations) and the composition
// correction that precedes each thermo update (the inert specie takes the
// remainder, or every fraction is normalised when there is none).
#include <string>

#include "euler_cn.hpp"
#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

void TwoPhaseEulerSolver::solveSpecies(bool finalIter) {
    // MultiComponentPhaseModel::YiEqn for each active specie:
    //   fvm::ddt(alpha, rho, Yi) + fvm::div(alphaRhoPhi, Yi)
    //     - fvm::laplacian(interpolate(alpha) interpolate(muEff/Sct), Yi)
    //   == alpha R(Yi) + fvc::ddt(residualAlpha rho, Yi) - fvm::ddt(residualAlpha rho, Yi)
    //   == massTransfer + fvOptions(alpha, rho, Yi)
    // relaxed and solved with the "Yi" solver settings. The residual-alpha
    // terms use a temporary density, whose old level is itself.
    (void)finalIter;
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    // fluid.massTransfer(): every interfacial source from the fractions
    // before this solve.
    if (interfaceComposition_) compositionSources();
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!ph.multiComponent) continue;
        thermo::FluidThermo& th = *ph.thermo;
        const io::Dictionary* yd = case_.fvSolution().findDict("solvers");
        const io::Dictionary* yi = yd ? yd->findDict("Yi") : nullptr;
        if (!yi) throw std::runtime_error(case_.fvSolution().sourceName() + ": solvers/Yi not found");
        const scalar rA = entryValue(*yi, "residualAlpha");
        // gamma = interpolate(alpha) interpolate(muEff/Sct)
        fv::surfaceScalarField gamma(ctx, "alphaMuEffBySct", scalar(0));
        {
            fv::volScalarField m = calculated(ctx, "muEffBySct");
            fv::volScalarField mut = calculated(ctx, "mut");
            phaseMut(i, mut);
            const SP mu = rd(th.mu());
            const SP mt = rd(mut);
            const SW o = wr(m);
            const scalar Sct = ph.Sct;
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = (mt(k, b) + mu(k, b)) / Sct; });
            const auto mf = fv::fvc::interpolate(m);
            const auto af = fv::fvc::interpolate(*ph.alpha);
            scalar* g = gamma.values().data();
            const scalar* x = af.values().data();
            const scalar* y = mf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { g[f] = x[f] * y[f]; });
        }
        const std::string divName = "div(" + ph.alphaRhoPhi->name() + ",Yi)";
        for (label k = 0; k < th.nSpecies(); ++k) {
            if (k == ph.inert) continue;
            fv::volScalarField& Y = th.Y(k);
            const std::string yn = Y.name();
            const fv::GradScheme gs = schemes_.grad("grad(" + yn + ")");
            fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaRhoPhi, Y, schemes_.div(divName), gs);
            if (cn_ && ph.Y00.size() != static_cast<std::size_t>(th.nSpecies()))
                ph.Y00.resize(static_cast<std::size_t>(th.nSpecies()));
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* a = ph.alpha->internal().data();
                const scalar* a0 = ph.alpha0.data();
                const scalar* r = th.rhoField()->internal().data();
                const scalar* r0 = ph.rho0.data();
                const scalar* y0 = Y.oldTime().data();
                // Crank-Nicolson fvm::ddt(alpha, rho, Yi): diag rDtCoef alpha
                // rho V, source (rDtCoef alpha0 rho0 Y0 + oc ddt0) V.
                CnStep st;
                st.rDtCoef = rDt;
                const scalar* d0 = nullptr;
                if (cn_) {
                    const std::string key = ph.alpha->name() + ",thermo:rho." + ph.name + "," + yn;
                    CnDdt0<scalar>& z = cnScalar("ddt0(" + key + ")", 0);
                    st = cnStep("ddt(" + key + ")", z.start, z.index);
                    const scalar* y00 = ph.Y00[static_cast<std::size_t>(k)].use(Y.oldTime());
                    const scalar* a00 = ph.alpha00.use(ph.alpha0);
                    const scalar* r00 = ph.rho00.use(ph.rho0);
                    if (st.evaluate)
                        euler::cnAdvanceProduct<scalar>(z.c, nc, st.rDtCoef0, st.oc, a0, r0, y0, a00, r00, y00);
                    d0 = z.c.data();
                }
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        D[c] = st.rDtCoef * a[c] * r[c] * V + D[c];
                        if (d0)
                            S[c] = (st.rDtCoef * a0[c] * r0[c] * y0[c] + st.oc * d0[c]) * V + S[c];
                        else
                            S[c] = rDt * a0[c] * r0[c] * y0[c] * V + S[c];
                    });
            }
            M -= fv::fvm::laplacian(gamma, Y,
                                    schemes_.laplacian("laplacian(((interpolate(" + ph.alpha->name() +
                                                       ")*interpolate((muEff/Sct)))," + yn + ")"),
                                    gs);
            {
                // - (fvc::ddt(rA rho, Y) - fvm::ddt(rA rho, Y)), the right-hand
                // side assembled first (zero matrix + field - matrix).
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* r = th.rhoField()->internal().data();
                const scalar* y = Y.internal().data();
                const scalar* y0 = Y.oldTime().data();
                // Crank-Nicolson: both terms use ddt0((residualAlpha*rho), Yi)
                // and advance it in turn; the temporary density's old levels
                // are itself.
                CnStep st;
                st.rDtCoef = rDt;
                Array<scalar> z1;
                const scalar *d1 = nullptr, *d2 = nullptr;
                if (cn_) {
                    Array<scalar> arr(nc);
                    {
                        scalar* o = arr.data();
                        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rA * r[c]; });
                    }
                    const std::string key = "(residualAlpha*thermo:rho." + ph.name + ")," + yn;
                    CnDdt0<scalar>& z = cnScalar("ddt0(" + key + ")", 0);
                    st = cnStep("ddt(" + key + ")", z.start, z.index);
                    const scalar* y00 = ph.Y00[static_cast<std::size_t>(k)].use(Y.oldTime());
                    if (st.evaluate)
                        euler::cnAdvanceProduct<scalar>(z.c, nc, st.rDtCoef0, st.oc, nullptr, arr.data(), y0, nullptr,
                                                        arr.data(), y00);
                    z1 = z.c.clone();
                    if (st.evaluate)
                        euler::cnAdvanceProduct<scalar>(z.c, nc, st.rDtCoef0, st.oc, nullptr, arr.data(), y0, nullptr,
                                                        arr.data(), y00);
                    // OpenFOAM v1912 (gcc) builds the fvm term first: it
                    // sees the first advance, the fvc term the second.
                    d2 = z1.data();
                    d1 = z.c.data();
                }
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        const scalar ar = rA * r[c];
                        scalar fc = st.rDtCoef * (ar * y[c] - ar * y0[c]);
                        if (d1) fc -= st.oc * d1[c];
                        const scalar dR = -(st.rDtCoef * ar * V);
                        const scalar sR = d2 ? -(V * fc) - (st.rDtCoef * ar * y0[c] + st.oc * d2[c]) * V
                                             : -(V * fc) - rDt * ar * y0[c] * V;
                        D[c] = D[c] - dR;
                        S[c] = S[c] - sR;
                    });
            }
            if (interfaceComposition_) addCompositionTransfer(i, k, M);
            if (!fvOptions_->empty()) addPhaseSources(*fvOptions_, M, yn);
            const double relax = fv::relaxFactor(case_.fvSolution(), "equations", yn, finalIter);
            if (relax > 0) M.relax(static_cast<scalar>(relax));
            logSolve(M.solve(linearSolver("Yi")));
        }
    }
    if (interfaceComposition_) updateCompositionDmdt();
    profileMark("species");
}

void TwoPhaseEulerSolver::correctComposition(int i) {
    // MultiComponentPhaseModel::correctThermo: Yt = sum of the non-inert
    // fractions; with an inert specie Y_inert = 1 - Yt (cells, and the
    // boundary faces whose conditions accept assignment), then max(0);
    // otherwise every Y /= Yt, then max(0).
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    thermo::FluidThermo& th = *ph.thermo;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Array<scalar> tc, tb;
    zeroedArrayS(tc, nc);
    zeroedArrayS(tb, nb);
    for (label k = 0; k < th.nSpecies(); ++k) {
        if (k == ph.inert) continue;
        const scalar* yc = th.Y(k).internal().data();
        const scalar* yb = th.Y(k).boundary().data();
        scalar* sc = tc.data();
        scalar* sb = tb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { sc[c] += yc[c]; });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { sb[b] += yb[b]; });
    }
    const auto clip = [&](fv::volScalarField& Y) {
        scalar* yc = Y.internal().data();
        scalar* yb = Y.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = yc[c] > 0 ? yc[c] : scalar(0); });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { yb[b] = yb[b] > 0 ? yb[b] : scalar(0); });
        Y.updateGhosts();
    };
    if (ph.inert >= 0) {
        fv::volScalarField& Y = th.Y(ph.inert);
        Array<scalar> rest(nb);
        {
            const scalar* sc = tc.data();
            const scalar* sb = tb.data();
            scalar* yc = Y.internal().data();
            scalar* r = rest.data();
            parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = scalar(1) - sc[c]; });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { r[b] = scalar(1) - sb[b]; });
        }
        scalar* yb = Y.boundary().data();
        for (label p = 0; p < Y.nPatches(); ++p) {
            const fv::PatchField<scalar>& pf = Y.patchField(p);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            pf.assign(rest.data(), yb);
        }
        clip(Y);
        return;
    }
    for (label k = 0; k < th.nSpecies(); ++k) {
        fv::volScalarField& Y = th.Y(k);
        Array<scalar> q(nb);
        {
            const scalar* sc = tc.data();
            const scalar* sb = tb.data();
            scalar* yc = Y.internal().data();
            const scalar* yb = Y.boundary().data();
            scalar* o = q.data();
            parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = yc[c] / sc[c]; });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { o[b] = yb[b] / sb[b]; });
        }
        // GeometricField /=: the conditions that accept assignment.
        scalar* yb = Y.boundary().data();
        for (label p = 0; p < Y.nPatches(); ++p) {
            const fv::PatchField<scalar>& pf = Y.patchField(p);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            pf.assign(q.data(), yb);
        }
        clip(Y);
    }
}

}  // namespace vela::solvers
