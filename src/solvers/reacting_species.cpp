// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam's multiComponentPhaseModel: the mass fraction
// equations of a phase's active species (YEqns.H, after the phase
// fractions and before the momentum equations) and the composition
// correction that precedes each thermo update (the inert specie takes the
// remainder, or every fraction is normalised when there is none).
#include <cmath>
#include <string>

#include "euler_cn.hpp"
#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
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
    const RDt rt = rdt();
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
                const scalar* d0 = nullptr;
                if (cn_) {
                    const std::string key = ph.alpha->name() + ",thermo:rho." + ph.name + "," + yn;
                    CnDdt0<scalar>& z = cnScalar("ddt0(" + key + ")", 0);
                    st = cnStep("ddt(" + key + ")", z);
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
                        if (d0) {
                            D[c] = st.rDtCoef * a[c] * r[c] * V + D[c];
                            S[c] = (st.rDtCoef * a0[c] * r0[c] * y0[c] + st.oc * d0[c]) * V + S[c];
                        } else {
                            D[c] = rt[c] * a[c] * r[c] * V + D[c];
                            S[c] = rt[c] * a0[c] * r0[c] * y0[c] * V + S[c];
                        }
                    });
            }
            M -= fv::fvm::laplacian(gamma, Y,
                                    schemes_.laplacian("laplacian(((interpolate(" + ph.alpha->name() +
                                                       ")*interpolate((muEff/Sct)))," + yn + ")"),
                                    gs);
            {
                // - (alpha R(Yi) + fvc::ddt(rA rho, Y) - fvm::ddt(rA rho, Y)),
                // the right-hand side assembled first: R(Yi) is a matrix with
                // the source -V RR (laminar), times kappa (PaSR), times alpha.
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* r = th.rhoField()->internal().data();
                const scalar* y = Y.internal().data();
                const scalar* y0 = Y.oldTime().data();
                // Crank-Nicolson: both terms use ddt0((residualAlpha*rho), Yi)
                // and advance it in turn; the temporary density's old levels
                // are itself.
                CnStep st;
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
                    st = cnStep("ddt(" + key + ")", z);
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
                const bool react = ph.chemistry && ph.reactionDone;
                const scalar* RR = react ? ph.chemistry->RR(k) : nullptr;
                const scalar* kap = react && ph.combustionKappa ? ph.combustionKappa->internal().data() : nullptr;
                const scalar* al = ph.alpha->internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        const scalar ar = rA * r[c];
                        scalar s0 = 0;
                        if (RR) {
                            s0 = -(V * RR[c]);
                            if (kap) s0 = s0 * kap[c];
                            s0 = s0 * al[c];
                        }
                        scalar dR, sR;
                        if (d2) {
                            scalar fc = st.rDtCoef * (ar * y[c] - ar * y0[c]);
                            fc -= st.oc * d1[c];
                            dR = -(st.rDtCoef * ar * V);
                            sR = (RR ? s0 - V * fc : -(V * fc)) - (st.rDtCoef * ar * y0[c] + st.oc * d2[c]) * V;
                        } else {
                            const scalar fc = rt[c] * (ar * y[c] - ar * y0[c]);
                            dR = -(rt[c] * ar * V);
                            sR = RR ? (s0 - V * fc) - rt[c] * ar * y0[c] * V : -(V * fc) - rt[c] * ar * y0[c] * V;
                        }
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

void TwoPhaseEulerSolver::correctPhaseReaction(int i) {
    // ReactingPhaseModel::correctThermo: reaction->correct() after the
    // thermo. laminar: the chemistry over the time step; PaSR then
    // kappa = tc/(tc + tk), tk = Cmix sqrt(max(muEff/rho/(epsilon + SMALL), 0))
    // with the phase turbulence's muEff (rho nut + mu) and epsilon, kappa 1
    // where tk <= SMALL. Qdot = (kappa) chemistry Qdot.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    thermo::FluidThermo& th = *ph.thermo;
    if (ph.chem.combustionModel == "EDC") {
        correctPhaseEDC(i);
        ph.reactionDone = true;
        return;
    }
    if (lts_) {
        // laminar::correct with local time stepping: each cell integrates
        // over 1/rDeltaT (capped by maxIntegrationTime when given).
        Array<scalar> dtc(nc);
        scalar* o = dtc.data();
        const scalar* rd = rDeltaT_->internal().data();
        const double mit = ph.chem.maxIntegrationTime;
        const bool cap = mit >= 0;
        const scalar m = static_cast<scalar>(mit);
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = cap ? minS(scalar(1) / rd[c], m) : scalar(1) / rd[c]; });
        ph.chemistry->solve(dtc.data());
    } else {
        ph.chemistry->solve(static_cast<scalar>(time_->deltaT()));
    }
    scalar* q = ph.Qdot.data();
    ph.chemistry->Qdot(q);
    if (ph.combustionKappa) {
        const fv::volScalarField* epsF = ph.turbulence ? ph.turbulence->findField("epsilon") : nullptr;
        if (!epsF)
            io::refuse("combustionModel", "phase " + ph.name +
                                              ": combustionModel PaSR needs a phase turbulence model with an "
                                              "epsilon field (kEpsilon family)");
        fv::volScalarField mut = calculated(ctx, "mut");
        phaseMut(i, mut);
        const scalar* mt = mut.internal().data();
        const scalar* mu = th.mu().internal().data();
        const scalar* rho = th.rhoField()->internal().data();
        const scalar* eps = epsF->internal().data();
        Array<scalar> tc(nc);
        ph.chemistry->tc(tc.data());
        const scalar* ptc = tc.data();
        scalar* kap = ph.combustionKappa->internal().data();
        const scalar Cmix = ph.chem.Cmix;
        const scalar small = scalar(1e-15);  // OpenFOAM SMALL
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar a = (mt[c] + mu[c]) / rho[c] / (eps[c] + small);
                a = a > 0 ? a : scalar(0);
                const scalar tk = Cmix * std::sqrt(a);
                kap[c] = tk > small ? ptc[c] / (ptc[c] + tk) : scalar(1);
                q[c] = kap[c] * q[c];
            });
    }
    ph.reactionDone = true;
}

void TwoPhaseEulerSolver::correctPhaseEDC(int i) {
    // EDC::correct with the phase's turbulence, thermo mu and rho: the
    // fine-structure fraction kappa and residence time tauStar per cell
    // (v1981..v2005: Cgamma, Ctau; v2016 from the Damkoehler and turbulence
    // Reynolds numbers), then the chemistry over tauStar (also with local
    // time stepping). Qdot = kappa Qdot.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    thermo::FluidThermo& th = *ph.thermo;
    const fv::volScalarField* kF = ph.turbulence ? ph.turbulence->findField("k") : nullptr;
    const fv::volScalarField* epsF = ph.turbulence ? ph.turbulence->findField("epsilon") : nullptr;
    if (!kF || !epsF)
        io::refuse("combustionModel", "phase " + ph.name +
                                          ": combustionModel EDC needs a phase turbulence model with k and "
                                          "epsilon fields (kEpsilon family)");
    const scalar* kc = kF->internal().data();
    const scalar* eps = epsF->internal().data();
    const scalar* mu = th.mu().internal().data();
    const scalar* rhoS = th.rhoField()->internal().data();
    Array<scalar> tauStar(nc), tc;
    const bool v2016 = ph.chem.edcVersion == 3;
    if (v2016) {
        tc = Array<scalar>(nc);
        ph.chemistry->tc(tc.data());
    }
    const scalar* ptc = tc.data();
    scalar* ts = tauStar.data();
    scalar* kap = ph.combustionKappa->internal().data();
    const scalar small = scalar(1e-15);  // OpenFOAM SMALL
    const scalar C1 = ph.chem.C1, C2 = ph.chem.C2, Cg = ph.chem.Cgamma, Ct = ph.chem.Ctau, e1 = ph.chem.exp1,
                 e2 = ph.chem.exp2;
    // v2016's limits: v1912 to v2606 fixed numbers (the default Cgamma and
    // Ctau, exchanged), OpenFOAM 13/14 the coefficients Ctau and Cgamma.
    const bool of13 = io::foundationCompressibleForms();
    const scalar CtauMax = of13 ? Ct : scalar(2.1377), CgammaMin = of13 ? Cg : scalar(0.4082);
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar nu = mu[c] / (rhoS[c] + small);
            const scalar k2 = kc[c] * kc[c];
            scalar gammaL;
            if (v2016) {
                scalar Da = std::sqrt(nu / (eps[c] + small)) / ptc[c];
                Da = Da < 10 ? Da : scalar(10);
                Da = Da > scalar(1e-10) ? Da : scalar(1e-10);
                const scalar ReT = k2 / (nu * eps[c] + small);
                scalar CtauI = C1 / (Da * std::sqrt(ReT + 1));
                CtauI = CtauI < CtauMax ? CtauI : CtauMax;
                scalar CgammaI = C2 * std::sqrt(Da * (ReT + 1));
                CgammaI = CgammaI < 5 ? CgammaI : scalar(5);
                CgammaI = CgammaI > CgammaMin ? CgammaI : CgammaMin;
                gammaL = CgammaI * std::sqrt(std::sqrt(nu * eps[c] / (k2 + small)));
                ts[c] = CtauI * std::sqrt(nu / (eps[c] + small));
            } else {
                gammaL = Cg * std::sqrt(std::sqrt(nu * eps[c] / (k2 + small)));
                ts[c] = Ct * std::sqrt(nu / (eps[c] + small));
            }
            if (gammaL >= 1) {
                kap[c] = 1;
            } else {
                scalar v = std::pow(gammaL, e1) / (1 - std::pow(gammaL, e2));
                v = v < 1 ? v : scalar(1);
                kap[c] = v > 0 ? v : scalar(0);
            }
        });
    ph.chemistry->solve(tauStar.data());
    scalar* q = ph.Qdot.data();
    ph.chemistry->Qdot(q);
    parallel_for(nc, VELA_LAMBDA(label c) { q[c] = kap[c] * q[c]; });
}

}  // namespace vela::solvers
