// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Low-Reynolds k-epsilon models with wall-distance damping, matching
// OpenFOAM v1912's incompressible LamBremhorstKE and LienLeschziner:
//
//   LamBremhorstKE: Rt = k^2/(nu eps), Ry = sqrt(k) y/nu,
//     fMu = (1 - exp(-0.0165 Ry))^2 (1 + 20.5/(Rt + SMALL)),
//     f1 = 1 + (0.05/(fMu + SMALL))^3, f2 = 1 - exp(-Rt^2),
//     eps source Ceps1 f1 G eps/k - Ceps2 f2 eps/k eps, DkEff = nut + nu.
//   LienLeschziner: y* = sqrt(k) y/nu,
//     fMu = (1 - exp(-Anu y*))/(1 + SMALL - exp(-Aeps y*)),
//     f2 = 1 - 0.3 exp(-Rt^2), le = kappa y (1 + SMALL - exp(-Aeps y*)),
//     E = Ceps2 Cmu^0.75 f2 sqrt(k) eps/le exp(-AE y*^2),
//     eps source Ceps1 G eps/k - Ceps2 f2 eps/k eps + E.
// Both: nut = Cmu fMu k^2/eps, G = nut (twoSymm(grad U) && grad U), and the
// k equation G - eps/k k. All field work runs in device kernels.
#include <cmath>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::kSmall;
using detail::sqr;

namespace {

VELA_HD inline scalar lamBremhorstFMu(scalar k, scalar nu, scalar eps, scalar y) {
    const scalar Rt = k * k / (nu * eps);
    const scalar Ry = std::sqrt(k) * y / nu;
    return sqr(scalar(1) - std::exp(scalar(-0.0165) * Ry)) * (scalar(1) + scalar(20.5) / (Rt + kSmall));
}

VELA_HD inline scalar lienLeschzinerFMu(scalar k, scalar nu, scalar y, scalar Anu, scalar Aeps) {
    const scalar yStar = std::sqrt(k) * y / nu;
    return (scalar(1) - std::exp(-Anu * yStar)) / ((scalar(1) + kSmall) - std::exp(-Aeps * yStar));
}

}  // namespace

LowReKEpsilon::LowReKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs, Kind kind)
    : KEpsilon(mc, FieldsOnly{}, kind == Kind::LamBremhorst ? "LamBremhorstKE" : "LienLeschziner"), kind_(kind) {
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "Ceps1", C1_);
    C2_ = coeff(coeffs, "Ceps2", C2_);
    if (kind == Kind::LamBremhorst) {
        // OpenFOAM reads the epsilon diffusion constant as alphaEps; k
        // diffuses with nut + nu.
        sigmaEps_ = coeff(coeffs, "alphaEps", sigmaEps_);
        sigmak_ = 1;
    } else {
        sigmak_ = coeff(coeffs, "sigmak", sigmak_);
        sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
        kappa_ = coeff(coeffs, "kappa", kappa_);
        Anu_ = coeff(coeffs, "Anu", Anu_);
        Aeps_ = coeff(coeffs, "Aeps", Aeps_);
        AE_ = coeff(coeffs, "AE", AE_);
    }
    const WallDistance wd = caseWallDistance(mc, type());
    yCells_.assign(wd.cells);
    yBoundary_.assign(wd.boundary);
}

void LowReKEpsilon::validate() {
    if (foundation_) boundEpsilon13();  // OpenFOAM 13/14 construction
    correctNutLowRe();
}

void LowReKEpsilon::correctNutLowRe(const Array<scalar>* fMuCells, const Array<scalar>* fMuFaces) {
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_, nu0 = nu_, Anu = Anu_, Aeps = Aeps_;
    const bool lb = kind_ == Kind::LamBremhorst;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    const scalar* yc = yCells_.data();
    const scalar* yb = yBoundary_.data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    // OpenFOAM 13/14: nut = fMu*boundEpsilon()/epsilon, boundEpsilon()
    // returning Cmu k^2; fMu from the start of correct() for LamBremhorstKE
    // (and from k, epsilon before the bound in correctNut()).
    const bool f13 = foundation_;
    const bool lagged = fMuCells != nullptr;
    if (f13 && !lagged) {
        Array<scalar> fc(v.m.nCells), fb(v.nBoundaryFaces);
        fMuField(fc, fb);
        boundEpsilon13();
        correctNutLowRe(&fc, &fb);
        return;
    }
    const scalar* fmc = lagged ? fMuCells->data() : nullptr;
    const scalar* fmb = lagged ? fMuFaces->data() : nullptr;
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar nu = vc ? vc[c] : nu0;
            if (fmc) {
                ni[c] = fmc[c] * (Cmu * (ki[c] * ki[c])) / ei[c];
                return;
            }
            const scalar fMu =
                lb ? lamBremhorstFMu(ki[c], nu, ei[c], yc[c]) : lienLeschzinerFMu(ki[c], nu, yc[c], Anu, Aeps);
            ni[c] = Cmu * fMu * (ki[c] * ki[c]) / ei[c];
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                nb[b] = 0;
                return;
            }
            const scalar nu = vf ? vf[b] : nu0;
            if (fmb) {
                nb[b] = fmb[b] * (Cmu * (kb[b] * kb[b])) / eb[b];
                return;
            }
            const scalar fMu =
                lb ? lamBremhorstFMu(kb[b], nu, eb[b], yb[b]) : lienLeschzinerFMu(kb[b], nu, yb[b], Anu, Aeps);
            nb[b] = Cmu * fMu * (kb[b] * kb[b]) / eb[b];
        });
    nutWallFunctions(k_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void LowReKEpsilon::fMuField(Array<scalar>& fc, Array<scalar>& fb) const {
    const fv::FvView v = k_.context().view();
    const scalar nu0 = nu_, Anu = Anu_, Aeps = Aeps_;
    const bool lb = kind_ == Kind::LamBremhorst;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    const scalar* yc = yCells_.data();
    const scalar* yb = yBoundary_.data();
    scalar* c0 = fc.data();
    scalar* b0 = fb.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar nu = vc ? vc[c] : nu0;
            c0[c] = lb ? lamBremhorstFMu(ki[c], nu, ei[c], yc[c]) : lienLeschzinerFMu(ki[c], nu, yc[c], Anu, Aeps);
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                b0[b] = 0;
                return;
            }
            const scalar nu = vf ? vf[b] : nu0;
            b0[b] = lb ? lamBremhorstFMu(kb[b], nu, eb[b], yb[b]) : lienLeschzinerFMu(kb[b], nu, yb[b], Anu, Aeps);
        });
}

void LowReKEpsilon::epsilonSources(const Array<scalar>& G, Array<scalar>& su, Array<scalar>& sp,
                                   Array<scalar>& e) const {
    const label nc = k_.context().view().m.nCells;
    const scalar nu0 = nu_, C1 = C1_, C2 = C2_, Cmu = Cmu_, kappa = kappa_, Aeps = Aeps_, AE = AE_;
    const bool lb = kind_ == Kind::LamBremhorst;
    const scalar* vc = nuCells();
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* yc = yCells_.data();
    const scalar* g = G.data();
    scalar* sup = su.data();
    scalar* spp = sp.data();
    scalar* ep = e.data();
    const scalar cmu34 = std::pow(Cmu, scalar(0.75));
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar nu = vc ? vc[c] : nu0;
            const scalar k = ki[c], eps = ei[c];
            const scalar Rt = k * k / (nu * eps);
            if (lb) {
                const scalar fMu = lamBremhorstFMu(k, nu, eps, yc[c]);
                const scalar a = scalar(0.05) / (fMu + kSmall);
                const scalar f1 = scalar(1) + a * (a * a);
                const scalar f2 = scalar(1) - std::exp(-(Rt * Rt));
                sup[c] = C1 * f1 * g[c] * eps / k;
                spp[c] = C2 * f2 * eps / k;
                ep[c] = 0;
            } else {
                const scalar f2 = scalar(1) - scalar(0.3) * std::exp(-(Rt * Rt));
                const scalar yStar = std::sqrt(k) * yc[c] / nu;
                const scalar le = kappa * yc[c] * ((scalar(1) + kSmall) - std::exp(-Aeps * yStar));
                const scalar E = (C2 * cmu34) * (f2 * std::sqrt(k) * eps / le) * std::exp(-AE * (yStar * yStar));
                sup[c] = C1 * g[c] * eps / k;
                ep[c] = E;
                spp[c] = C2 * f2 * eps / k;
            }
        });
}

void LowReKEpsilon::correct(bool finalIter) {
    const fv::FvContext& ctx = k_.context();
    const label nc = ctx.view().m.nCells;

    Array<scalar> G(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const Tensor t = gu[c] + transpose(gu[c]);
                scalar s = 0;
                for (int i = 0; i < 9; ++i) s += t[i] * gu[c][i];
                g[c] = ni[c] * s;
            });
    }
    epsilonWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(epsilon_);

    // OpenFOAM 13/14 LamBremhorstKE: nut takes the fMu of the start of the
    // step (after the epsilon wall update).
    Array<scalar> fMuC, fMuB;
    const bool lagFMu = foundation_ && kind_ == Kind::LamBremhorst;
    if (lagFMu) {
        fMuC.resize(nc);
        fMuB.resize(ctx.view().nBoundaryFaces);
        fMuField(fMuC, fMuB);
    }

    Array<scalar> sp(nc), su(nc), E(nc);

    // Dissipation equation.
    {
        epsilonSources(G, su, sp, E);
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        if (kind_ == Kind::LienLeschziner) eqn.addSource(E, 1);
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

    if (lagFMu) {
        boundEpsilon13();
        correctNutLowRe(&fMuC, &fMuB);
    } else {
        correctNutLowRe();
    }
}

}  // namespace vela::models
