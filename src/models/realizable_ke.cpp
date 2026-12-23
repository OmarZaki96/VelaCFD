// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Realizable k-epsilon (Shih, Liou, Shabbir, Yang & Zhu 1995), matching
// OpenFOAM v1912 realizableKE: Cmu = 1/(A0 + As U* k/epsilon) from the
// strain and rotation invariants, the epsilon equation with the C1 eta/(5+eta)
// production and the C2 epsilon^2/(k + sqrt(nu epsilon)) destruction, and the
// k-epsilon wall functions. All field work runs in device kernels. OpenFOAM
// 13 bounds epsilon from below by 0.09 k^2/(nutMaxCoeff nu) (boundEpsilon)
// where v1912 uses epsilonMin.
#include <cmath>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::devTwoSymmDdot;
using detail::maxS;
using detail::minS;

namespace {

// 2 |dev(symm(g))|^2
VELA_HD inline scalar devSymmS2(const Tensor& g) { return 2 * magSqr(detail::dev(detail::symm(g))); }

// Realizable Cmu for one cell or face.
VELA_HD inline scalar realizableCmu(scalar A0, const Tensor& g, scalar k, scalar epsilon) {
    const Tensor S = detail::dev(detail::symm(g));
    const scalar S2 = 2 * magSqr(S);
    const scalar magS = std::sqrt(S2);
    const scalar W = (2 * std::sqrt(scalar(2))) * detail::ddot(detail::dot(S, S), S) / (magS * S2 + detail::kSmall);
    const scalar phis = std::acos(minS(maxS(std::sqrt(scalar(6)) * W, scalar(-1)), scalar(1))) / scalar(3);
    const scalar As = std::sqrt(scalar(6)) * std::cos(phis);
    const scalar Us = std::sqrt(S2 / 2 + magSqr(detail::skew(g)));
    return scalar(1) / (A0 + As * Us * k / epsilon);
}

}  // namespace

RealizableKE::RealizableKE(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "realizableKE") {
    C2_ = 1.9;
    sigmaEps_ = 1.2;
    A0_ = coeff(coeffs, "A0", A0_);
    C2_ = coeff(coeffs, "C2", C2_);
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
}

void RealizableKE::validate() { correctNut(fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"))); }

void RealizableKE::correctNut(const fv::volTensorField& gradU) {
    // OpenFOAM 13: boundEpsilon (epsilon >= 0.09 k^2/(nutMaxCoeff nu)) first.
    if (foundation_) boundEpsilon13();
    const fv::FvView v = k_.context().view();
    const scalar A0 = A0_;
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) { ni[c] = realizableCmu(A0, gi[c], ki[c], ei[c]) * ki[c] * ki[c] / ei[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            nb[b] =
                v.boundaryActive[b] != 0 ? realizableCmu(A0, gb[b], kb[b], eb[b]) * kb[b] * kb[b] / eb[b] : scalar(0);
        });
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void RealizableKE::correct(bool finalIter) {
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;

    const auto divU = this->divU();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    // magS and C1 (from the epsilon before the wall function), and G.
    Array<scalar> magS(nc), C1(nc), G(nc);
    {
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* ei = epsilon_.internal().data();
        scalar* ms = magS.data();
        scalar* c1 = C1.data();
        scalar* g = G.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar m = std::sqrt(devSymmS2(gu[c]));
                const scalar eta = m * ki[c] / ei[c];
                ms[c] = m;
                c1[c] = maxS(eta / (scalar(5) + eta), scalar(0.43));
                g[c] = ni[c] * devTwoSymmDdot(gu[c]);
            });
    }
    epsilonWallFunction(G);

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
        const scalar C2 = C2_, nu0 = nu_;
        const scalar* vc = nuCells();
        const scalar* ei = epsilon_.internal().data();
        const scalar* c1 = C1.data();
        const scalar* ms = magS.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = c1[c] * ms[c] * ei[c];
                const scalar nuL = maxS(vc ? vc[c] : nu0, scalar(0));
                spp[c] = C2 * ei[c] / (ki[c] + std::sqrt(nuL * ei[c]));
            });
        rhoScale(su);
        rhoScale(sp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        if (wall_.nMaskedCells > 0) eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        // OpenFOAM 13: boundEpsilon (v1912: bound(epsilon, epsilonMin)).
        if (foundation_)
            boundEpsilon13();
        else
            bound(epsilon_, epsilonMin_);
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar* ei = epsilon_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                susv[c] = scalar(2) / scalar(3) * dU[c];
                spp[c] = ei[c] / ki[c];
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

    correctNut(gradU);
}

}  // namespace vela::models
