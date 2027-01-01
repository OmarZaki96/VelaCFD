// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Nonlinear eddy-viscosity k-epsilon models, matching OpenFOAM v1912's
// incompressible ShihQuadraticKE and LienCubicKE. With S = symm(grad U),
// W = skew(grad U), sBar = (k/eps) sqrt(2) |S|, wBar = (k/eps) sqrt(2) |W|
// and Cmu = (2/3)/(Cmu1 + sBar + Cmu2 wBar):
//
//   ShihQuadraticKE: nut = Cmu k^2/eps,
//     tauNL = k (k/eps)^2/(Cbeta + sBar^3) Q,
//     Q = Cbeta1 dev(S.S) + Cbeta2 twoSymm(S.W) + Cbeta3 dev(symm(W.W)).
//   LienCubicKE: y* = sqrt(k) y/nu, fMu = (1 - exp(-Anu y*))
//     (1 + 2 kappa/Cmu0^0.75/(y* + SMALL)), nut = Cmu fMu k^2/eps,
//     tauNL = fMu k [(k/eps)^2/(Cbeta + sBar^3) Q - (Cmu k/eps)^3
//     ((Cgamma1 |S|^2 - Cgamma2 |W|^2) S + Cgamma4 twoSymm((S.S).W))],
//     and the epsilon equation of LienLeschziner (f2 and E) with
//     le = kappa y/(1 + 2 kappa/Cmu0^0.75/(y* + SMALL)).
//
// G = (nut twoSymm(grad U) - tauNL) && grad U, and the momentum equation
// gets fvc::div(tauNL) (scheme div(nonlinearStress)). All field work runs
// in device kernels; the products keep OpenFOAM's summation order.
#include <cmath>
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::kSmall;
using detail::sqr;

namespace {

VELA_HD inline Tensor fullT(const SymmTensor& s) {
    return Tensor{s.xx, s.xy, s.xz, s.xy, s.yy, s.yz, s.xz, s.yz, s.zz};
}

// st & t (OpenFOAM's summation order).
VELA_HD inline Tensor dotST(const SymmTensor& a, const Tensor& t) {
    return Tensor{a.xx * t.xx + a.xy * t.yx + a.xz * t.zx, a.xx * t.xy + a.xy * t.yy + a.xz * t.zy,
                  a.xx * t.xz + a.xy * t.yz + a.xz * t.zz, a.xy * t.xx + a.yy * t.yx + a.yz * t.zx,
                  a.xy * t.xy + a.yy * t.yy + a.yz * t.zy, a.xy * t.xz + a.yy * t.yz + a.yz * t.zz,
                  a.xz * t.xx + a.yz * t.yx + a.zz * t.zx, a.xz * t.xy + a.yz * t.yy + a.zz * t.zy,
                  a.xz * t.xz + a.yz * t.yz + a.zz * t.zz};
}
// t1 & t2
VELA_HD inline Tensor dotTT(const Tensor& a, const Tensor& b) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
    return r;
}
VELA_HD inline SymmTensor twoSymmT(const Tensor& t) {
    return {2 * t.xx, t.xy + t.yx, t.xz + t.zx, 2 * t.yy, t.yz + t.zy, 2 * t.zz};
}
VELA_HD inline SymmTensor innerSqrS(const SymmTensor& s) {
    return {s.xx * s.xx + s.xy * s.xy + s.xz * s.xz, s.xx * s.xy + s.xy * s.yy + s.xz * s.yz,
            s.xx * s.xz + s.xy * s.yz + s.xz * s.zz, s.xy * s.xy + s.yy * s.yy + s.yz * s.yz,
            s.xy * s.xz + s.yy * s.yz + s.yz * s.zz, s.xz * s.xz + s.yz * s.yz + s.zz * s.zz};
}
VELA_HD inline Tensor skewT(const Tensor& g) { return scalar(0.5) * (g - transpose(g)); }
// st && t
VELA_HD inline scalar ddotST(const SymmTensor& a, const Tensor& t) {
    return a.xx * t.xx + a.xy * t.xy + a.xz * t.xz + a.xy * t.yx + a.yy * t.yy + a.yz * t.yz + a.xz * t.zx +
           a.yz * t.zy + a.zz * t.zz;
}

struct NLCoeffs {
    bool cubic;
    scalar nu0, Cmu0, Cmu1, Cmu2, Cbeta, Cbeta1, Cbeta2, Cbeta3, Cgamma1, Cgamma2, Cgamma4, kappa, Anu;
    scalar small;  // SMALL (v1912) or small (DBL_EPSILON, OpenFOAM 13/14) in yStar + small
};

// LienCubicKE fMu.
VELA_HD inline scalar cubicFMu(const NLCoeffs& c, scalar k, scalar nu, scalar y) {
    const scalar yStar = std::sqrt(k) * y / nu;
    const scalar a = scalar(2) * c.kappa / std::pow(c.Cmu0, scalar(0.75));
    return (scalar(1) - std::exp(-c.Anu * yStar)) * (scalar(1) + a / (yStar + c.small));
}

// nut and the nonlinear stress at one point. eps0 gives sBar, wBar and Cmu
// (OpenFOAM 13/14 take them before boundEpsilon; v1912: eps0 = eps).
VELA_HD inline void nonlinearPoint(const NLCoeffs& c, scalar k, scalar eps0, scalar eps, scalar nu, scalar y,
                                   const Tensor& g, scalar& nut, SymmTensor& tau) {
    const SymmTensor S = symm(g);
    const Tensor W = skewT(g);
    const scalar sqrt2 = std::sqrt(scalar(2));
    const scalar sBar = (k / eps0) * sqrt2 * std::sqrt(magSqr(S));
    const scalar wBar = (k / eps0) * sqrt2 * std::sqrt(magSqr(W));
    const scalar Cmu = (scalar(2.0) / scalar(3.0)) / (c.Cmu1 + sBar + c.Cmu2 * wBar);
    const SymmTensor Q =
        c.Cbeta1 * dev(innerSqrS(S)) + c.Cbeta2 * twoSymmT(dotST(S, W)) + c.Cbeta3 * dev(symm(dotTT(W, W)));
    const scalar kEps = k / eps;
    if (!c.cubic) {
        nut = Cmu * (k * k) / eps;
        tau = ((k * sqr(kEps)) / (c.Cbeta + sBar * (sBar * sBar))) * Q;
        return;
    }
    const scalar fMu = cubicFMu(c, k, nu, y);
    nut = Cmu * fMu * (k * k) / eps;
    const SymmTensor A = (sqr(kEps) / (c.Cbeta + sBar * (sBar * sBar))) * Q;
    const scalar cke = Cmu * k / eps;
    const SymmTensor B = (cke * (cke * cke)) * ((c.Cgamma1 * magSqr(S) - c.Cgamma2 * magSqr(W)) * S +
                                                c.Cgamma4 * twoSymmT(dotST(innerSqrS(S), W)));
    tau = (fMu * k) * (A - B);
}

}  // namespace

NonlinearKEpsilon::NonlinearKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs, Kind kind)
    : KEpsilon(mc, FieldsOnly{}, kind == Kind::ShihQuadratic ? "ShihQuadraticKE" : "LienCubicKE"),
      kind_(kind),
      nonlinearStress_(mc.U.context(), "nonlinearStress", SymmTensor{}, "calculated") {
    C1_ = coeff(coeffs, "Ceps1", C1_);
    C2_ = coeff(coeffs, "Ceps2", C2_);
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
    Cmu1_ = coeff(coeffs, "Cmu1", Cmu1_);
    Cmu2_ = coeff(coeffs, "Cmu2", Cmu2_);
    Cbeta_ = coeff(coeffs, "Cbeta", Cbeta_);
    Cbeta1_ = coeff(coeffs, "Cbeta1", Cbeta1_);
    Cbeta2_ = coeff(coeffs, "Cbeta2", Cbeta2_);
    Cbeta3_ = coeff(coeffs, "Cbeta3", Cbeta3_);
    // OpenFOAM 13/14 read Cmu for ShihQuadraticKE too (boundEpsilon).
    if (foundation_) Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    if (kind == Kind::LienCubic) {
        Cgamma1_ = coeff(coeffs, "Cgamma1", Cgamma1_);
        Cgamma2_ = coeff(coeffs, "Cgamma2", Cgamma2_);
        Cgamma4_ = coeff(coeffs, "Cgamma4", Cgamma4_);
        Cmu_ = coeff(coeffs, "Cmu", Cmu_);
        kappa_ = coeff(coeffs, "kappa", kappa_);
        Anu_ = coeff(coeffs, "Anu", Anu_);
        AE_ = coeff(coeffs, "AE", AE_);
        const WallDistance wd = caseWallDistance(mc, type());
        yCells_.assign(wd.cells);
        yBoundary_.assign(wd.boundary);
    }
    // fvc::div(nonlinearStress) is Gauss linear (OpenFOAM reads it from
    // divSchemes and fails without it).
    const std::string e = schemes_.entry("divSchemes", "div(nonlinearStress)");
    if (e != "Gauss linear")
        io::refuse("divSchemes",
                   type() + ": divSchemes div(nonlinearStress) '" + e + "' is not implemented (Gauss linear)");
}

void NonlinearKEpsilon::validate() {
    if (foundation_) boundEpsilon13();  // OpenFOAM 13/14 construction
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    correctNonlinearStress(gradU);
}

void NonlinearKEpsilon::correctNonlinearStress(const fv::volTensorField& gradU) {
    const fv::FvView v = k_.context().view();
    const NLCoeffs c{kind_ == Kind::LienCubic,
                     nu_,
                     Cmu_,
                     Cmu1_,
                     Cmu2_,
                     Cbeta_,
                     Cbeta1_,
                     Cbeta2_,
                     Cbeta3_,
                     Cgamma1_,
                     Cgamma2_,
                     Cgamma4_,
                     kappa_,
                     Anu_,
                     yStarSmall()};
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    const scalar* yc = c.cubic ? yCells_.data() : nullptr;
    const scalar* yb = c.cubic ? yBoundary_.data() : nullptr;
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    SymmTensor* ti = nonlinearStress_.internal().data();
    SymmTensor* tb = nonlinearStress_.boundary().data();
    // OpenFOAM 13/14: sBar, wBar and Cmu from epsilon before boundEpsilon,
    // nut and the stress after it.
    Array<scalar> e0i, e0b;
    const scalar* ei0 = ei;
    const scalar* eb0 = eb;
    if (foundation_) {
        e0i = epsilon_.internal().clone();
        e0b = epsilon_.boundary().clone();
        ei0 = e0i.data();
        eb0 = e0b.data();
        boundEpsilon13();
    }
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label i) {
            nonlinearPoint(c, ki[i], ei0[i], ei[i], vc ? vc[i] : c.nu0, yc ? yc[i] : 0, gi[i], ni[i], ti[i]);
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                nb[b] = 0;
                tb[b] = SymmTensor{};
                return;
            }
            nonlinearPoint(c, kb[b], eb0[b], eb[b], vf ? vf[b] : c.nu0, yb ? yb[b] : 0, gb[b], nb[b], tb[b]);
        });
    nonlinearStress_.updateGhosts();
    nutWallFunctions(k_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void NonlinearKEpsilon::production(const fv::volTensorField& gradU, Array<scalar>& G) const {
    const label nc = k_.context().view().m.nCells;
    const Tensor* gi = gradU.internal().data();
    const scalar* ni = nut_.internal().data();
    const SymmTensor* ti = nonlinearStress_.internal().data();
    scalar* g = G.data();
    parallel_for(nc, VELA_LAMBDA(label c) { g[c] = ddotST(ni[c] * twoSymmT(gi[c]) - ti[c], gi[c]); });
}

void NonlinearKEpsilon::epsilonSources(const Array<scalar>& G, Array<scalar>& su, Array<scalar>& sp,
                                       Array<scalar>& e) const {
    const label nc = k_.context().view().m.nCells;
    const bool cubic = kind_ == Kind::LienCubic;
    const scalar nu0 = nu_, C1 = C1_, C2 = C2_, kappa = kappa_, AE = AE_;
    const scalar cmu34 = std::pow(Cmu_, scalar(0.75));
    const scalar a = scalar(2) * kappa_ / std::pow(Cmu_, scalar(0.75));
    const scalar small = yStarSmall();
    const scalar* vc = nuCells();
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* yc = cubic ? yCells_.data() : nullptr;
    const scalar* g = G.data();
    scalar* sup = su.data();
    scalar* spp = sp.data();
    scalar* ep = e.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar k = ki[c], eps = ei[c];
            sup[c] = C1 * g[c] * eps / k;
            if (!cubic) {
                spp[c] = C2 * eps / k;
                ep[c] = 0;
                return;
            }
            const scalar nu = vc ? vc[c] : nu0;
            const scalar Rt = k * k / (nu * eps);
            const scalar f2 = scalar(1) - scalar(0.3) * std::exp(-(Rt * Rt));
            const scalar yStar = std::sqrt(k) * yc[c] / nu;
            const scalar le = kappa * yc[c] / (scalar(1) + a / (yStar + small));
            spp[c] = C2 * f2 * eps / k;
            ep[c] = (C2 * cmu34) * (f2 * std::sqrt(k) * eps / le) * std::exp(-AE * (yStar * yStar));
        });
}

void NonlinearKEpsilon::correct(bool finalIter) {
    const label nc = k_.context().view().m.nCells;
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));

    Array<scalar> G(nc);
    production(gradU, G);
    epsilonWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(epsilon_);

    Array<scalar> sp(nc), su(nc), E(nc);

    // Dissipation equation.
    {
        epsilonSources(G, su, sp, E);
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        if (kind_ == Kind::LienCubic) eqn.addSource(E, 1);
        relax(eqn, finalIter);
        if (wall_.nMaskedCells > 0) eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        if (foundation_)
            boundEpsilon13();
        else
            bound(epsilon_, epsilonMin_);
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar* ki = k_.internal().data();
        const scalar* ei = epsilon_.internal().data();
        scalar* spp = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { spp[c] = ei[c] / ki[c]; });
        eqn.addSp(sp);
        eqn.addSource(G, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }

    correctNonlinearStress(gradU);
}

fv::fvVectorMatrix NonlinearKEpsilon::divDevReff(fv::volVectorField& U) const {
    fv::fvVectorMatrix M = KEpsilon::divDevReff(U);
    const fv::FvContext& ctx = U.context();
    // fvc::div(nonlinearStress) + (the linear stress terms): the divergence
    // goes to the left-hand side.
    fv::volTensorField t(ctx, "nonlinearStress", Tensor{}, "calculated");
    {
        const fv::FvView v = ctx.view();
        const SymmTensor* si = nonlinearStress_.internal().data();
        const SymmTensor* sb = nonlinearStress_.boundary().data();
        Tensor* ti = t.internal().data();
        Tensor* tb = t.boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ti[c] = fullT(si[c]); });
        parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { tb[b] = fullT(sb[b]); });
    }
    t.updateGhosts();
    const auto divNL = fv::fvc::div(t);
    M.addSource(divNL.internal(), -1);
    return M;
}

}  // namespace vela::models
