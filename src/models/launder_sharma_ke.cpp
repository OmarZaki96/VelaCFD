// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Launder-Sharma low-Reynolds k-epsilon (Launder & Sharma 1974), matching
// OpenFOAM v1912 LaunderSharmaKE: nut = Cmu fMu k^2/epsilon, the epsilon
// equation with the f2 damping of its destruction and the extra source
// E = 2 nu nut |grad grad U|^2, and the k equation with the extra
// destruction D = 2 nu |grad sqrt(k)|^2. epsilon is the "isotropic"
// dissipation, zero (or small) on walls. All field work runs in device
// kernels.
#include <cmath>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::devTwoSymmDdot;
using detail::minS;

namespace {

// fMu = exp(-3.4/(1 + Ret/50)^2), Ret = k^2/(nu epsilon).
VELA_HD inline scalar launderSharmaFMu(scalar k, scalar nu, scalar epsilon) {
    const scalar a = scalar(1) + k * k / (nu * epsilon) / scalar(50);
    return std::exp(scalar(-3.4) / (a * a));
}

VELA_HD inline scalar cmpt(const Vec3& a, int d) { return d == 0 ? a.x : (d == 1 ? a.y : a.z); }

}  // namespace

LaunderSharmaKE::LaunderSharmaKE(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "LaunderSharmaKE") {
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    C3_ = coeff(coeffs, "C3", C3_);
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
}

void LaunderSharmaKE::validate() {
    // OpenFOAM 13 bounds k and epsilon when it constructs the model.
    if (foundation_) bound(k_, kMin_);
    correctNutLS();
}

void LaunderSharmaKE::boundEpsilonLS() {
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_, nutMax = nutMaxCoeff13_, nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    scalar* ei = epsilon_.internal().data();
    scalar* eb = epsilon_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar b = Cmu * (ki[c] * ki[c]) / (nutMax * (vc ? vc[c] : nu0));
            if (ei[c] < b) ei[c] = b;
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label f) {
            if (v.boundaryActive[f] == 0) return;
            const scalar b = Cmu * (kb[f] * kb[f]) / (nutMax * (vf ? vf[f] : nu0));
            if (eb[f] < b) eb[f] = b;
        });
}

void LaunderSharmaKE::correctNutLS() {
    if (foundation_) boundEpsilonLS();
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_, nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar fMu = launderSharmaFMu(ki[c], vc ? vc[c] : nu0, ei[c]);
            ni[c] = Cmu * fMu * (ki[c] * ki[c]) / ei[c];
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                nb[b] = 0;
                return;
            }
            const scalar fMu = launderSharmaFMu(kb[b], vf ? vf[b] : nu0, eb[b]);
            nb[b] = Cmu * fMu * (kb[b] * kb[b]) / eb[b];
        });
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void magSqrGradGrad(const fv::volVectorField& U_, const fv::FvSchemes& schemes_, Array<scalar>& out) {
    const fv::FvContext& ctx = U_.context();
    const fv::FvView v = ctx.view();
    const label nc = v.m.nCells;
    scalar* o = out.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
    const Vec3* ui = U_.internal().data();
    const Vec3* ub = U_.boundary().data();
    for (int d = 0; d < 3; ++d) {
        // U.component(d): calculated patches holding U's boundary values.
        fv::volScalarField Ud(ctx, U_.name() + ".component(" + std::to_string(d) + ")", scalar(0), "calculated");
        scalar* di = Ud.internal().data();
        scalar* db = Ud.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = cmpt(ui[c], d); });
        parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { db[b] = cmpt(ub[b], d); });
        const auto g1 = fv::fvc::grad(Ud, schemes_.grad("grad(" + Ud.name() + ")"));
        const auto g2 = fv::fvc::grad(g1, schemes_.grad("grad(" + g1.name() + ")"));
        const Tensor* gg = g2.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] += magSqr(gg[c]); });
    }
}

void LaunderSharmaKE::correct(bool finalIter) {
    const fv::FvContext& ctx = k_.context();
    const fv::FvView v = ctx.view();
    const label nc = v.m.nCells;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();

    const auto divU = this->divU();

    // E = 2 nu nut |grad grad U|^2 and D = 2 nu |grad sqrt(k)|^2.
    Array<scalar> E(nc), Dk(nc);
    magSqrGradGrad(U_, schemes_, E);
    {
        fv::volScalarField sqrtK(ctx, "sqrt(" + k_.name() + ")", scalar(0), "calculated");
        const scalar* ki = k_.internal().data();
        const scalar* kb = k_.boundary().data();
        scalar* si = sqrtK.internal().data();
        scalar* sb = sqrtK.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { si[c] = std::sqrt(ki[c]); });
        parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { sb[b] = std::sqrt(kb[b]); });
        const auto gk = fv::fvc::grad(sqrtK, schemes_.grad("grad(" + sqrtK.name() + ")"));
        const Vec3* g = gk.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* e = E.data();
        scalar* dk = Dk.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                e[c] = scalar(2) * nu * ni[c] * e[c];
                dk[c] = scalar(2) * nu * magSqr(g[c]);
            });
    }

    Array<scalar> G(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        parallel_for(nc, VELA_LAMBDA(label c) { g[c] = ni[c] * devTwoSymmDdot(gu[c]); });
    }
    epsilonWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(epsilon_);

    const scalar* dU = divU.internal().data();
    const scalar* ki = k_.internal().data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Dissipation equation.
    {
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        const scalar C1 = C1_, C2 = C2_, C3 = C3_;
        const scalar* ei = epsilon_.internal().data();
        const scalar* g = G.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar Ret = ki[c] * ki[c] / (nu * ei[c]);
                const scalar f2 = scalar(1) - scalar(0.3) * std::exp(-minS(Ret * Ret, scalar(50)));
                sup[c] = C1 * g[c] * ei[c] / ki[c];
                susv[c] = (scalar(2) / scalar(3) * C1 - C3) * dU[c];
                spp[c] = C2 * f2 * ei[c] / ki[c];
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(E);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        eqn.addSource(E, 1);
        relax(eqn, finalIter);
        // OpenFOAM 13 wall functions on stitched (non-conformal) walls set
        // only the wall fraction of each wall cell.
        if (foundation_)
            setWallValues(eqn, finalIter);
        else if (wall_.nMaskedCells > 0)
            eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        if (foundation_)
            boundEpsilonLS();
        else
            bound(epsilon_, epsilonMin_);
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar* ei = epsilon_.internal().data();
        const scalar* dk = Dk.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                susv[c] = scalar(2) / scalar(3) * dU[c];
                spp[c] = (ei[c] + dk[c]) / ki[c];
            });
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(G);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(G, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }

    correctNutLS();
}

}  // namespace vela::models
