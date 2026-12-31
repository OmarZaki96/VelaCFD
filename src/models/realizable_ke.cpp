// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Realizable k-epsilon (Shih, Liou, Shabbir, Yang & Zhu 1995), matching
// OpenFOAM v1912 realizableKE: Cmu = 1/(A0 + As U* k/epsilon) from the
// strain and rotation invariants, the epsilon equation with the C1 eta/(5+eta)
// production and the C2 epsilon^2/(k + sqrt(nu epsilon)) destruction, and the
// k-epsilon wall functions. All field work runs in device kernels.
#include <cmath>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::devTwoSymmDdot;
using detail::maxS;
using detail::minS;

namespace {

// 2 |dev(symm(g))|^2
VELA_HD inline scalar devSymmS2(const Tensor& g) { return 2 * magSqr(detail::dev(detail::symm(g))); }

// Realizable Cmu for one cell or face. `small` is OpenFOAM's SMALL in the W
// denominator (1e-15 in v1912, DBL_EPSILON in OpenFOAM 13 and 14); where the
// strain is weak (magS*S2 ~ 1e-9) it shows in nut at 1e-7.
VELA_HD inline scalar realizableCmu(scalar A0, const Tensor& g, scalar k, scalar epsilon, scalar small) {
    const Tensor S = detail::dev(detail::symm(g));
    const scalar S2 = 2 * magSqr(S);
    const scalar magS = std::sqrt(S2);
    const scalar W = (2 * std::sqrt(scalar(2))) * detail::ddot(detail::dot(S, S), S) / (magS * S2 + small);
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
    // OpenFOAM 13 bounds epsilon before each nut update.
    if (foundation_) boundEpsilon13();
    const fv::FvView v = k_.context().view();
    const scalar A0 = A0_;
    const scalar small = foundation_ && sizeof(scalar) == 8 && io::foundationLibraryForms()
                             ? scalar(io::openfoamSmall())
                             : detail::kSmall;
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.m.nCells,
        VELA_LAMBDA(label c) { ni[c] = realizableCmu(A0, gi[c], ki[c], ei[c], small) * ki[c] * ki[c] / ei[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            nb[b] = v.boundaryActive[b] != 0 ? realizableCmu(A0, gb[b], kb[b], eb[b], small) * kb[b] * kb[b] / eb[b]
                                             : scalar(0);
        });
    const fv::Overset* ov = nut_.context().overset();
    if (io::esiSince(2212) && ov && !ov->solving()) oversetNut(*ov, gi);
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

// v2412 overset: every field operation of correctNut (S2 and magS from
// grad(U), then rCmu and rCmu*sqr(k)/epsilon) is a field result whose
// acceptor values are interpolated from the donors. An acceptor whose
// stencil holds another acceptor sees that donor's value built from
// interpolated inputs, so the passes are kept one per operation.
void RealizableKE::oversetNut(const fv::Overset& ov, const Tensor* gi) {
    const label nc = k_.context().nCells();
    const scalar A0 = A0_;
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    Array<Tensor> ta(nc), S(nc);
    Array<scalar> S2(nc), magS(nc), x(nc), y(nc), W(nc), As(nc), Us(nc), r(nc);
    Tensor* tp = ta.data();
    Tensor* sp = S.data();
    scalar* s2 = S2.data();
    scalar* ms = magS.data();
    scalar* xp = x.data();
    scalar* yp = y.data();
    scalar* wp = W.data();
    scalar* ap = As.data();
    scalar* up = Us.data();
    scalar* rp = r.data();
    // S2 = 2*magSqr(devSymm(gradU)); magS = sqrt(S2)
    parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = detail::dev(detail::symm(gi[c])); });
    ov.interpolateResult(tp);
    parallel_for(nc, VELA_LAMBDA(label c) { s2[c] = magSqr(tp[c]); });
    ov.interpolateResult(s2);
    parallel_for(nc, VELA_LAMBDA(label c) { s2[c] = 2 * s2[c]; });
    ov.interpolateResult(s2);
    parallel_for(nc, VELA_LAMBDA(label c) { ms[c] = std::sqrt(s2[c]); });
    ov.interpolateResult(ms);
    // W = 2 sqrt(2) ((S&S)&&S)/(magS*S2 + small)
    parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = detail::dev(detail::symm(gi[c])); });
    ov.interpolateResult(sp);
    parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = detail::dot(sp[c], sp[c]); });
    ov.interpolateResult(tp);
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = detail::ddot(tp[c], sp[c]); });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = (2 * std::sqrt(scalar(2))) * xp[c]; });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { yp[c] = ms[c] * s2[c]; });
    ov.interpolateResult(yp);
    parallel_for(nc, VELA_LAMBDA(label c) { yp[c] = yp[c] + detail::kSmall; });
    ov.interpolateResult(yp);
    parallel_for(nc, VELA_LAMBDA(label c) { wp[c] = xp[c] / yp[c]; });
    ov.interpolateResult(wp);
    // phis = (1/3) acos(clamp(sqrt(6) W, -1, 1)); As = sqrt(6) cos(phis)
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = std::sqrt(scalar(6)) * wp[c]; });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = minS(maxS(xp[c], scalar(-1)), scalar(1)); });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = std::acos(xp[c]); });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = (scalar(1) / scalar(3)) * xp[c]; });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { ap[c] = std::cos(xp[c]); });
    ov.interpolateResult(ap);
    parallel_for(nc, VELA_LAMBDA(label c) { ap[c] = std::sqrt(scalar(6)) * ap[c]; });
    ov.interpolateResult(ap);
    // Us = sqrt(S2/2 + magSqr(skew(gradU)))
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = s2[c] / scalar(2); });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = detail::skew(gi[c]); });
    ov.interpolateResult(tp);
    parallel_for(nc, VELA_LAMBDA(label c) { yp[c] = magSqr(tp[c]); });
    ov.interpolateResult(yp);
    parallel_for(nc, VELA_LAMBDA(label c) { up[c] = xp[c] + yp[c]; });
    ov.interpolateResult(up);
    parallel_for(nc, VELA_LAMBDA(label c) { up[c] = std::sqrt(up[c]); });
    ov.interpolateResult(up);
    // rCmu = 1/(A0 + As*Us*k/epsilon)
    parallel_for(nc, VELA_LAMBDA(label c) { rp[c] = ap[c] * up[c]; });
    ov.interpolateResult(rp);
    parallel_for(nc, VELA_LAMBDA(label c) { rp[c] = rp[c] * ki[c]; });
    ov.interpolateResult(rp);
    parallel_for(nc, VELA_LAMBDA(label c) { rp[c] = rp[c] / ei[c]; });
    ov.interpolateResult(rp);
    parallel_for(nc, VELA_LAMBDA(label c) { rp[c] = A0 + rp[c]; });
    ov.interpolateResult(rp);
    parallel_for(nc, VELA_LAMBDA(label c) { rp[c] = scalar(1) / rp[c]; });
    ov.interpolateResult(rp);
    // nut = rCmu*sqr(k)/epsilon
    scalar* ni = nut_.internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = ki[c] * ki[c]; });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { xp[c] = rp[c] * xp[c]; });
    ov.interpolateResult(xp);
    parallel_for(nc, VELA_LAMBDA(label c) { ni[c] = xp[c] / ei[c]; });
    ov.interpolateResult(ni);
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
        // OpenFOAM 13: the wall cells' fractions on stitched walls.
        setWallValues(eqn, finalIter);
        solve(eqn, finalIter);
        // OpenFOAM 13 boundEpsilon: max(epsilon, 0.09 k^2/(nutMaxCoeff nu)).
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
