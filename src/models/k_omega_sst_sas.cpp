// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// k-omega SST scale-adaptive simulation (Menter & Egorov 2010), matching
// OpenFOAM v1912 kOmegaSSTSAS: kOmegaSST with the explicit Qsas source in
// the omega equation, built from the von Karman length scale
// kappa sqrt(S2)/|laplacian(U)| limited below by Cs sqrt(kappa zeta2/
// (beta/betaStar - gamma)) delta, and capped at omega/(0.1 deltaT).
#include <cmath>
#include <type_traits>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::maxS;
using detail::minS;

namespace {
// OpenFOAM ROOTVSMALL.
constexpr scalar kRootVSmall = std::is_same<scalar, float>::value ? scalar(1e-18) : scalar(1e-150);
}  // namespace

KOmegaSSTSAS::KOmegaSSTSAS(const ModelContext& mc, const io::Dictionary& coeffs)
    : KOmegaSST(mc, coeffs, "kOmegaSSTSAS", true) {
    Cs_ = coeff(coeffs, "Cs", Cs_);
    kappa_ = coeff(coeffs, "kappa", kappa_);
    zeta2_ = coeff(coeffs, "zeta2", zeta2_);
    sigmaPhi_ = coeff(coeffs, "sigmaPhi", sigmaPhi_);
    C_ = coeff(coeffs, "C", C_);
    // The LES delta is read from the coefficient dictionary (delta and
    // <delta>Coeffs), as OpenFOAM's LESdelta::New(..., coeffDict).
    coeffs_ = coeffs;
    delta_.assign(lesDelta(mc, coeffs, "kOmegaSSTSAS"));
}

void KOmegaSSTSAS::meshMoved() {
    KOmegaSST::meshMoved();
    delta_.assign(lesDelta(mc_, coeffs_, "kOmegaSSTSAS"));
}

bool KOmegaSSTSAS::omegaExtraSource(const fv::volScalarField& S2, const fv::volScalarField& F1,
                                    Array<scalar>& out) const {
    const label nc = k_.context().nCells();
    const auto lapU = fv::fvc::laplacian(scalar(1), U_, schemes_.laplacian("laplacian(" + U_.name() + ")"),
                                         schemes_.grad("grad(" + U_.name() + ")"));
    const auto gk = fv::fvc::grad(k_, schemes_.grad("grad(" + k_.name() + ")"));
    const auto gw = fv::fvc::grad(omega_, schemes_.grad("grad(" + omega_.name() + ")"));
    const scalar bs = betaStar_, Cs = Cs_, kappa = kappa_, zeta2 = zeta2_, C = C_, sigmaPhi = sigmaPhi_;
    const scalar g1 = gamma1_, g2 = gamma2_, be1 = beta1_, be2 = beta2_;
    const scalar bs25 = std::pow(bs, scalar(0.25));
    const scalar dt01 = scalar(0.1) * static_cast<scalar>(svc_.deltaT());
    const scalar* ki = k_.internal().data();
    const scalar* wi = omega_.internal().data();
    const scalar* s2 = S2.internal().data();
    const scalar* f1 = F1.internal().data();
    const scalar* dl = delta_.data();
    const Vec3* lu = lapU.internal().data();
    const Vec3* gki = gk.internal().data();
    const Vec3* gwi = gw.internal().data();
    scalar* o = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar gamma = f1[c] * (g1 - g2) + g2;
            const scalar beta = f1[c] * (be1 - be2) + be2;
            const scalar k = ki[c], w = wi[c];
            const scalar L = std::sqrt(k) / (bs25 * w);
            const scalar Lvk = maxS(kappa * std::sqrt(s2[c]) / (mag(lu[c]) + kRootVSmall),
                                    Cs * std::sqrt(kappa * zeta2 / (beta / bs - gamma)) * dl[c]);
            const scalar r = L / Lvk;
            const scalar q = zeta2 * kappa * s2[c] * (r * r) -
                             (2 * C / sigmaPhi) * k * maxS(magSqr(gwi[c]) / (w * w), magSqr(gki[c]) / (k * k));
            o[c] = minS(maxS(q, scalar(0)), w / dt01);
        });
    return true;
}

}  // namespace vela::models
