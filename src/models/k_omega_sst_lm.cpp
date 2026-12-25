// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Langtry-Menter gamma-ReThetat transition model on top of k-omega SST,
// following OpenFOAM v1912 kOmegaSSTLM: F1 is kept at least F3 = exp(-(Ry/
// 120)^8) near walls, k production is scaled by the effective intermittency
// and k dissipation by min(max(gammaIntEff, 0.1), 1); after the SST update the
// ReThetat equation (with the empirical onset correlation ReThetat0, solved
// per cell by fixed-point iteration on the pressure-gradient parameter) and
// the intermittency equation are solved. All field work runs in device
// kernels.
#include <cmath>
#include <limits>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::maxS;
using detail::minS;
using detail::readModelField;
using detail::sqr;

namespace {

VELA_HD inline scalar pow3(scalar a) { return a * a * a; }
VELA_HD inline scalar pow4(scalar a) { return sqr(sqr(a)); }

// Critical Reynolds number ReThetac(ReThetat).
VELA_HD inline scalar reThetac(scalar r) {
    return r <= 1870 ? r - scalar(396.035e-2) + scalar(120.656e-4) * r - scalar(868.230e-6) * sqr(r) +
                           scalar(696.506e-9) * pow3(r) - scalar(174.105e-12) * pow4(r)
                     : r - scalar(593.11) - scalar(0.482) * (r - 1870);
}

// Transition length function Flength with the sublayer blend.
VELA_HD inline scalar fLength(scalar r, scalar y, scalar omega, scalar nu) {
    scalar f;
    if (r < 400) {
        f = scalar(398.189e-1) - scalar(119.270e-4) * r - scalar(132.567e-6) * sqr(r);
    } else if (r < 596) {
        f = scalar(263.404) - scalar(123.939e-2) * r + scalar(194.548e-5) * sqr(r) - scalar(101.695e-8) * pow3(r);
    } else if (r < 1200) {
        f = scalar(0.5) - scalar(3e-4) * (r - 596);
    } else {
        f = scalar(0.3188);
    }
    const scalar Fsublayer = std::exp(-sqr(sqr(y) * omega / (200 * nu)));
    return f * (1 - Fsublayer) + 40 * Fsublayer;
}

// Transition-onset momentum-thickness Reynolds number from the free-stream
// turbulence intensity and the pressure-gradient parameter lambda.
VELA_HD inline scalar reThetat0(scalar k, scalar Us, scalar dUsds, scalar nu, scalar lambdaErr) {
    const scalar Tu = maxS(100 * std::sqrt((scalar(2) / scalar(3)) * k) / Us, scalar(0.027));
    scalar lambda = 0, thetat = 0, err;
    int iter = 0;
    do {
        const scalar lambda0 = lambda;
        const scalar Fl =
            dUsds <= 0
                ? 1 - (scalar(-12.986) * lambda - scalar(123.66) * sqr(lambda) - scalar(405.689) * pow3(lambda)) *
                          std::exp(-std::pow(Tu / scalar(1.5), scalar(1.5)))
                : 1 + scalar(0.275) * (1 - std::exp(-35 * lambda)) *
                          (Tu <= scalar(1.3) ? std::exp(-Tu / scalar(0.5)) : std::exp(-2 * Tu));
        if (Tu <= scalar(1.3)) {
            thetat = (scalar(1173.51) - scalar(589.428) * Tu + scalar(0.2196) / sqr(Tu)) * Fl * nu / Us;
        } else {
            thetat = scalar(331.50) * std::pow(Tu - scalar(0.5658), scalar(-0.671)) * Fl * nu / Us;
        }
        lambda = maxS(minS(sqr(thetat) / nu * dUsds, scalar(0.1)), scalar(-0.1));
        err = std::abs(lambda - lambda0);
        // OpenFOAM iterates without a limit; this cap only guards against a
        // non-converging cell hanging the kernel.
    } while (err > lambdaErr && ++iter < 10000);
    return maxS(thetat * Us / nu, scalar(20));
}

}  // namespace

namespace {

// A free function: nvcc cannot take a device lambda inside a constructor.
void setZero(Array<scalar>& a) {
    scalar* p = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label c) { p[c] = 0; });
}

}  // namespace

KOmegaSSTLM::KOmegaSSTLM(const ModelContext& mc, const io::Dictionary& coeffs)
    : KOmegaSST(mc, coeffs),
      ReThetat_(readModelField(mc, "ReThetat", ReThetatData_)),
      gammaInt_(readModelField(mc, "gammaInt", gammaIntData_)),
      gammaIntEff_(mc.U.context().nCells()) {
    mc.U.context().registry().add(ReThetat_);
    mc.U.context().registry().add(gammaInt_);
    lm_.ca1 = coeff(coeffs, "ca1", lm_.ca1);
    lm_.ca2 = coeff(coeffs, "ca2", lm_.ca2);
    lm_.ce1 = coeff(coeffs, "ce1", lm_.ce1);
    lm_.ce2 = coeff(coeffs, "ce2", lm_.ce2);
    lm_.cThetat = coeff(coeffs, "cThetat", lm_.cThetat);
    lm_.sigmaThetat = coeff(coeffs, "sigmaThetat", lm_.sigmaThetat);
    lm_.lambdaErr = coeff(coeffs, "lambdaErr", lm_.lambdaErr);
    coeffs.readIfPresent("maxLambdaIter", lm_.maxLambdaIter);  // only for OpenFOAM's warning
    setZero(gammaIntEff_);
}

void KOmegaSSTLM::storeOldTimes() {
    KOmegaSST::storeOldTimes();
    ReThetat_.storeOldTime();
    gammaInt_.storeOldTime();
}

void KOmegaSSTLM::F1(const fv::volScalarField& CDkOmega, fv::volScalarField& F1) const {
    KOmegaSST::F1(CDkOmega, F1);
    const fv::FvView v = k_.context().view();
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* yi = yCells_.data();
    const scalar* yb = yBoundary_.data();
    scalar* fi = F1.internal().data();
    scalar* fb = F1.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar Ry = yi[c] * std::sqrt(ki[c]) / (vc ? vc[c] : nu0);
            fi[c] = maxS(fi[c], std::exp(-std::pow(Ry / scalar(120), scalar(8))));
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) return;
            const scalar Ry = yb[b] * std::sqrt(kb[b]) / (vf ? vf[b] : nu0);
            fb[b] = maxS(fb[b], std::exp(-std::pow(Ry / scalar(120), scalar(8))));
        });
}

void KOmegaSSTLM::Pk(const Array<scalar>& G, Array<scalar>& out) const {
    KOmegaSST::Pk(G, out);
    const scalar* g = gammaIntEff_.data();
    scalar* o = out.data();
    parallel_for(out.size(), VELA_LAMBDA(label c) { o[c] *= g[c]; });
}

void KOmegaSSTLM::epsilonByk(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out) const {
    KOmegaSST::epsilonByk(F1, gradU, out);
    const scalar* g = gammaIntEff_.data();
    scalar* o = out.data();
    parallel_for(out.size(), VELA_LAMBDA(label c) { o[c] *= minS(maxS(g[c], scalar(0.1)), scalar(1)); });
}

void KOmegaSSTLM::correct(bool finalIter) {
    // OpenFOAM 13 corrects ReThetat and gammaInt first (from the old k and
    // omega; the new gammaIntEff then scales this iteration's k equation);
    // v1912 after the SST update.
    if (foundation_) {
        correctReThetatGammaInt(finalIter);
        KOmegaSST::correct(finalIter);
        return;
    }
    KOmegaSST::correct(finalIter);
    correctReThetatGammaInt(finalIter);
}

void KOmegaSSTLM::correctReThetatGammaInt(bool finalIter) {
    const label nc = k_.context().nCells();
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const LMCoeffs lm = lm_;
    // deltaU: OpenFOAM 13 small (DBL_EPSILON), v1912 SMALL.
    const scalar small = foundation_ ? std::numeric_limits<scalar>::epsilon() : detail::kSmall;

    Array<scalar> Omega(nc), S(nc), Us(nc), dUsds(nc), Fthetat(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const Vec3* Ui = U_.internal().data();
        const scalar* wi = omega_.internal().data();
        const scalar* yi = yCells_.data();
        const scalar* ri = ReThetat_.internal().data();
        const scalar* gi = gammaInt_.internal().data();
        scalar* om = Omega.data();
        scalar* sv = S.data();
        scalar* us = Us.data();
        scalar* du = dUsds.data();
        scalar* ft = Fthetat.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const Tensor& g = gu[c];
                const Vec3& U = Ui[c];
                const scalar o = std::sqrt(2 * magSqr(detail::skew(g)));
                const scalar s = std::sqrt(2 * magSqr(detail::symm(g)));
                const scalar u = maxS(mag(U), small);
                // U & (U & grad(U)), with (U & g)_j = U_i g_ij.
                const Vec3 Ug{U.x * g.xx + U.y * g.yx + U.z * g.zx, U.x * g.xy + U.y * g.yy + U.z * g.zy,
                              U.x * g.xz + U.y * g.yz + U.z * g.zz};
                om[c] = o;
                sv[c] = s;
                us[c] = u;
                du[c] = dot(U, Ug) / sqr(u);
                const scalar y = yi[c];
                const scalar delta = maxS(375 * o * nu * ri[c] * y / sqr(u), small);
                const scalar ReOmega = sqr(y) * wi[c] / nu;
                const scalar Fwake = std::exp(-sqr(ReOmega / scalar(1e5)));
                const scalar a = (gi[c] - 1 / lm.ce2) / (1 - 1 / lm.ce2);
                ft[c] = minS(maxS(Fwake * std::exp(-pow4(y / delta)), 1 - sqr(a)), scalar(1));
            });
    }

    Array<scalar> sp(nc), su(nc);
    // Transition-onset Reynolds number equation.
    {
        const scalar* ki = k_.internal().data();
        const scalar* us = Us.data();
        const scalar* du = dUsds.data();
        const scalar* ft = Fthetat.data();
        scalar* spp = sp.data();
        scalar* sup = su.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar t = 500 * nu / sqr(us[c]);
                const scalar P = (lm.cThetat / t) * (1 - ft[c]);
                sup[c] = P * reThetat0(ki[c], us[c], du[c], nu, lm.lambdaErr);
                spp[c] = P;
            });
        const auto D = scaledDiffusivity("DReThetatEff", lm.sigmaThetat);
        fv::fvScalarMatrix eqn = transportMatrix(ReThetat_, D);
        rhoScale(su);
        rhoScale(sp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(ReThetat_, scalar(0));
    }

    // Intermittency equation, then the effective intermittency.
    {
        const scalar* ki = k_.internal().data();
        const scalar* wi = omega_.internal().data();
        const scalar* yi = yCells_.data();
        const scalar* ri = ReThetat_.internal().data();
        const scalar* gi = gammaInt_.internal().data();
        const scalar* om = Omega.data();
        const scalar* sv = S.data();
        scalar* spp = sp.data();
        scalar* sup = su.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar Rc = reThetac(ri[c]);
                const scalar Rev = sqr(yi[c]) * sv[c] / nu;
                const scalar RT = ki[c] / (nu * wi[c]);
                const scalar F1o = Rev / (scalar(2.193) * Rc);
                const scalar F2o = minS(maxS(F1o, pow4(F1o)), scalar(2));
                const scalar F3o = maxS(1 - pow3(RT / scalar(2.5)), scalar(0));
                const scalar Fonset = maxS(F2o - F3o, scalar(0));
                const scalar Pg = lm.ca1 * fLength(ri[c], yi[c], wi[c], nu) * sv[c] * std::sqrt(gi[c] * Fonset);
                const scalar Fturb = std::exp(-pow4(scalar(0.25) * RT));
                const scalar Eg = lm.ca2 * om[c] * Fturb * gi[c];
                sup[c] = Pg + Eg;
                spp[c] = lm.ce1 * Pg + lm.ce2 * Eg;
            });
        const auto D = scaledDiffusivity("DgammaIntEff", 1);
        fv::fvScalarMatrix eqn = transportMatrix(gammaInt_, D);
        rhoScale(su);
        rhoScale(sp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(gammaInt_, scalar(0));
    }
    {
        const scalar* ki = k_.internal().data();
        const scalar* wi = omega_.internal().data();
        const scalar* yi = yCells_.data();
        const scalar* ri = ReThetat_.internal().data();
        const scalar* gi = gammaInt_.internal().data();
        const scalar* sv = S.data();
        const scalar* ft = Fthetat.data();
        scalar* ge = gammaIntEff_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar Rev = sqr(yi[c]) * sv[c] / nu;
                const scalar RT = ki[c] / (nu * wi[c]);
                const scalar Freattach = std::exp(-pow4(RT / scalar(20)));
                const scalar gammaSep =
                    minS(2 * maxS(Rev / (scalar(3.235) * reThetac(ri[c])) - 1, scalar(0)) * Freattach, scalar(2)) *
                    ft[c];
                ge[c] = maxS(gi[c], gammaSep);
            });
    }
}

std::vector<io::FieldData> KOmegaSSTLM::writeData() const {
    std::vector<io::FieldData> d = KOmegaSST::writeData();
    d.push_back(solvers::toFieldData(ReThetat_, ReThetatData_));
    d.push_back(solvers::toFieldData(gammaInt_, gammaIntData_));
    return d;
}

}  // namespace vela::models
