// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Detached-eddy simulation, following OpenFOAM v1912 SpalartAllmarasDES,
// SpalartAllmarasDDES, kOmegaSSTDES and kOmegaSSTDDES. The DES length scale
// replaces the wall distance (SA) or the k-omega length scale (SST) where the
// LES filter width is smaller. All field work runs in device kernels.
#include "vela/models/des.hpp"

#include <cmath>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/les.hpp"

namespace vela::models {

using detail::coeff;
using detail::maxS;
using detail::minS;
using detail::sqr;

namespace {

VELA_HD inline scalar pow3(scalar a) { return a * a * a; }
VELA_HD inline scalar pow6(scalar a) { return pow3(a) * pow3(a); }

// DDES shielding function fd = 1 - tanh((Cd1 rd)^Cd2).
VELA_HD inline scalar shieldFd(scalar nuEff, scalar magGradU, scalar kappa, scalar y, scalar Cd1, scalar Cd2) {
    const scalar rd = minS(nuEff / (maxS(magGradU, detail::kSmall) * sqr(kappa * y)), scalar(10));
    return 1 - std::tanh(std::pow(Cd1 * rd, Cd2));
}

}  // namespace

// ================================================= SpalartAllmarasDES

SpalartAllmarasDES::SpalartAllmarasDES(const ModelContext& mc, const io::TurbulenceProperties& props, bool delayed)
    : SpalartAllmaras(mc, props.coeffs), delayed_(delayed) {
    const io::Dictionary& c = props.coeffs;
    d_.CDES = coeff(c, "CDES", scalar(0.65));
    d_.ck = coeff(c, "ck", scalar(0.07));
    d_.lowReCorrection = c.getOrDefault<bool>("lowReCorrection", true);
    d_.Ct3 = coeff(c, "Ct3", scalar(1.2));
    d_.Ct4 = coeff(c, "Ct4", scalar(0.5));
    d_.fwStar = coeff(c, "fwStar", scalar(0.424));
    d_.Cd1 = delayed ? coeff(c, "Cd1", scalar(8)) : scalar(8);
    d_.Cd2 = delayed ? coeff(c, "Cd2", scalar(3)) : scalar(3);
    d_.delayed = delayed;
    if (!nutkPatches_.empty())
        io::refuse("nutkWallFunction", type() +
                                           ": nutkWallFunction (with the DES k) is not implemented; use "
                                           "nutUSpaldingWallFunction or nutLowReWallFunction");
    delta_.assign(lesDelta(mc, props.dict.subDict("LES"), type()));
}

void SpalartAllmarasDES::correct(bool finalIter) {
    const label nc = nuTilda_.context().nCells();
    const Coeffs c = c_;
    const DesCoeffs d = d_;
    const scalar nu = nu_;

    Array<scalar> sp(nc), su(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const auto gradNt = fv::fvc::grad(nuTilda_, schemes_.grad("grad(" + nuTilda_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const Vec3* gn = gradNt.internal().data();
        const scalar* ti = nuTilda_.internal().data();
        const scalar* ne = nuEff_.internal().data();
        const scalar* y = y_.data();
        const scalar* dl = delta_.data();
        scalar* spp = sp.data();
        scalar* sup = su.data();
        const scalar small = detail::kSmall;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar nt = ti[i];
                const scalar chi = nt / nu;
                const scalar chi3 = pow3(chi);
                const scalar f1 = chi3 / (chi3 + pow3(c.Cv1));
                const scalar f2 = 1 - chi / (1 + chi * f1);
                const scalar ft2 = d.Ct3 * std::exp(-d.Ct4 * sqr(chi));
                const scalar Omega = std::sqrt(scalar(2)) * std::sqrt(magSqr(detail::skew(gu[i])));
                // Low-Reynolds-number correction of the LES length scale.
                scalar psi = 1;
                if (d.lowReCorrection) {
                    psi = std::sqrt(
                        minS(scalar(100), (1 - c.Cb1 / (c.Cw1 * sqr(c.kappa) * d.fwStar) * (ft2 + (1 - ft2) * f2)) /
                                              maxS(small, f1 * maxS(scalar(1e-10), 1 - ft2))));
                }
                const scalar lLES = psi * d.CDES * dl[i];
                scalar dTilda;
                if (d.delayed) {
                    const scalar fd = shieldFd(ne[i], std::sqrt(magSqr(gu[i])), c.kappa, y[i], d.Cd1, d.Cd2);
                    dTilda = maxS(y[i] - fd * maxS(y[i] - lLES, scalar(0)), small);
                } else {
                    dTilda = minS(lLES, y[i]);
                }
                const scalar kd2 = sqr(c.kappa * dTilda);
                const scalar Stilda = maxS(Omega + f2 * nt / kd2, c.Cs * Omega);
                const scalar r = minS(nt / (maxS(Stilda, small) * kd2), scalar(10));
                const scalar g = r + c.Cw2 * (pow6(r) - r);
                const scalar fw = g * std::pow((1 + pow6(c.Cw3)) / (pow6(g) + pow6(c.Cw3)), scalar(1.0) / scalar(6.0));
                sup[i] = c.Cb1 * Stilda * nt * (1 - ft2) + c.Cb2 / c.sigmaNut * magSqr(gn[i]);
                spp[i] = (c.Cw1 * fw - c.Cb1 / sqr(c.kappa) * ft2) * nt / sqr(dTilda);
            });
    }

    fv::volScalarField D(nuTilda_.context(), "DnuTildaEff", scalar(0), "calculated");
    {
        const scalar rs = scalar(1) / c.sigmaNut;
        const scalar* ti = nuTilda_.internal().data();
        const scalar* tb = nuTilda_.boundary().data();
        scalar* di = D.internal().data();
        scalar* db = D.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { di[i] = (ti[i] + nu) * rs; });
        parallel_for(D.boundary().size(), VELA_LAMBDA(label b) { db[b] = (tb[b] + nu) * rs; });
    }
    fv::fvScalarMatrix eqn = transportMatrix(nuTilda_, D);
    eqn += fv::fvm::Sp(sp, nuTilda_);
    eqn.addSource(su, 1);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
    bound(nuTilda_, scalar(0));
    nuTilda_.correctBoundaryConditions();

    correctNut();
}

// ======================================================= kOmegaSSTDES

KOmegaSSTDES::KOmegaSSTDES(const ModelContext& mc, const io::TurbulenceProperties& props, bool delayed)
    : KOmegaSST(mc, props.coeffs), delayed_(delayed) {
    const io::Dictionary& c = props.coeffs;
    kappa_ = coeff(c, "kappa", kappa_);
    CDESkom_ = coeff(c, "CDESkom", CDESkom_);
    CDESkeps_ = coeff(c, "CDESkeps", CDESkeps_);
    if (delayed) {
        Cd1_ = coeff(c, "Cd1", Cd1_);
        Cd2_ = coeff(c, "Cd2", Cd2_);
    }
    limitGbyNu_ = false;
    const io::Dictionary& les = props.dict.subDict("LES");
    kMin_ = coeff(les, "kMin", kMin_);
    omegaMin_ = coeff(les, "omegaMin", omegaMin_);
    delta_.assign(lesDelta(mc, les, type()));
}

void KOmegaSSTDES::epsilonByk(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out) const {
    const scalar bs = betaStar_, ck = CDESkom_, ce = CDESkeps_, kappa = kappa_, Cd1 = Cd1_, Cd2 = Cd2_;
    const bool delayed = delayed_;
    const scalar small = detail::kSmall;
    const scalar* ki = k_.internal().data();
    const scalar* wi = omega_.internal().data();
    const scalar* f1 = F1.internal().data();
    const scalar* dl = delta_.data();
    const scalar* y = yCells_.data();
    const scalar* ne = nuEff_.internal().data();
    const Tensor* gu = gradU.internal().data();
    scalar* o = out.data();
    parallel_for(
        out.size(), VELA_LAMBDA(label c) {
            const scalar CDES = f1[c] * (ck - ce) + ce;
            const scalar lRAS = std::sqrt(ki[c]) / (bs * wi[c]);
            const scalar lLES = CDES * dl[c];
            scalar dTilda;
            if (delayed) {
                const scalar fd = shieldFd(ne[c], std::sqrt(magSqr(gu[c])), kappa, y[c], Cd1, Cd2);
                dTilda = maxS(lRAS - fd * maxS(lRAS - lLES, scalar(0)), small);
            } else {
                dTilda = minS(lLES, lRAS);
            }
            o[c] = std::sqrt(ki[c]) / dTilda;
        });
}

}  // namespace vela::models
