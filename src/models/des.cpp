// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Detached-eddy simulation, following OpenFOAM v1912 SpalartAllmarasDES,
// SpalartAllmarasDDES, SpalartAllmarasIDDES, kOmegaSSTDES, kOmegaSSTDDES and
// kOmegaSSTIDDES. The DES length scale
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

// IDDES length scale (Shur et al. 2008): the RAS length scale lRAS, raised
// by the elevating function fe, blended with the LES length scale lLES by
// max(1 - fdt, fB). psi is the SA low-Reynolds-number correction (1 for SST).
VELA_HD inline scalar iddesLength(scalar lRAS, scalar lLES, scalar psi, scalar y, scalar hmax, scalar nut, scalar nu,
                                  scalar magGradU, scalar kappa, const IddesCoeffs& c) {
    const scalar small = detail::kSmall;
    const scalar alpha = maxS(scalar(0.25) - y / hmax, scalar(-5));
    const scalar expTerm = std::exp(sqr(alpha));
    const scalar fB = minS(2 * std::pow(expTerm, scalar(-9.0)), scalar(1));
    const scalar fe1 = 2 * (alpha >= 0 ? std::pow(expTerm, scalar(-11.09)) : std::pow(expTerm, scalar(-9.0)));
    const scalar l2 = maxS(magGradU, small) * sqr(kappa * y);
    const scalar rdt = minS(nut / l2, scalar(10));
    const scalar rdl = minS(nu / l2, scalar(10));
    const scalar ft = std::tanh(pow3(sqr(c.Ct) * rdt));
    const scalar fl = std::tanh(std::pow(sqr(c.Cl) * rdl, scalar(10)));
    const scalar fe2 = 1 - maxS(ft, fl);
    const scalar fe = maxS(fe1 - 1, scalar(0)) * psi * fe2;
    const scalar fdt = 1 - std::tanh(std::pow(c.Cdt1 * rdt, c.Cdt2));
    const scalar fdTilda = maxS(1 - fdt, fB);
    return maxS(fdTilda * (1 + fe) * lRAS + (1 - fdTilda) * lLES, small);
}

// SpalartAllmaras DES length scale dTilda (y where RAS) for one cell.
VELA_HD inline scalar saDTilda(const SpalartAllmaras::Coeffs& c, const SpalartAllmarasDES::DesCoeffs& d, scalar nu,
                               scalar f1, scalar f2, scalar ft2, scalar y, scalar delta, scalar hmax, scalar nut,
                               scalar magGradU, scalar nuEff) {
    const scalar small = detail::kSmall;
    // Low-Reynolds-number correction of the LES length scale.
    scalar psi = 1;
    if (d.lowReCorrection) {
        psi = std::sqrt(minS(scalar(100), (1 - c.Cb1 / (c.Cw1 * sqr(c.kappa) * d.fwStar) * (ft2 + (1 - ft2) * f2)) /
                                              maxS(small, f1 * maxS(scalar(1e-10), 1 - ft2))));
    }
    const scalar lLES = psi * d.CDES * delta;
    if (d.mode == DesMode::IDDES) return iddesLength(y, lLES, psi, y, hmax, nut, nu, magGradU, c.kappa, d.iddes);
    if (d.mode == DesMode::DDES) {
        const scalar fd = shieldFd(nuEff, magGradU, c.kappa, y, d.Cd1, d.Cd2);
        return maxS(y - fd * maxS(y - lLES, scalar(0)), small);
    }
    return minS(lLES, y);
}

IddesCoeffs readIddes(const io::Dictionary& c, IddesCoeffs d) {
    return {coeff(c, "Cdt1", d.Cdt1), coeff(c, "Cdt2", d.Cdt2), coeff(c, "Cl", d.Cl), coeff(c, "Ct", d.Ct)};
}

// The filter width, and hmax for IDDES (which needs the IDDESDelta).
void desDeltas(const ModelContext& mc, const io::Dictionary& les, DesMode mode, const std::string& model,
               Array<scalar>& delta, Array<scalar>& hmax) {
    if (mode != DesMode::IDDES) {
        delta.assign(lesDelta(mc, les, model));
        return;
    }
    if (les.get<std::string>("delta") != "IDDESDelta") {
        io::refuse("LESdelta", model + ": the delta function must be IDDESDelta");
    }
    const IDDESDeltaFields d = iddesDelta(mc, les, model);
    delta.assign(d.delta);
    hmax.assign(d.hmax);
}

bool isVanDriest(const io::Dictionary& les) { return les.get<std::string>("delta") == "vanDriest"; }

const char* modeSuffix(DesMode m) { return m == DesMode::DES ? "DES" : m == DesMode::DDES ? "DDES" : "IDDES"; }

}  // namespace

// ================================================= SpalartAllmarasDES

std::string SpalartAllmarasDES::type() const { return std::string("SpalartAllmaras") + modeSuffix(mode_); }

SpalartAllmarasDES::SpalartAllmarasDES(const ModelContext& mc, const io::TurbulenceProperties& props, DesMode mode)
    : SpalartAllmaras(mc, props.coeffs), mode_(mode) {
    const bool delayed = mode == DesMode::DDES;
    const io::Dictionary& c = props.coeffs;
    d_.CDES = coeff(c, "CDES", scalar(0.65));
    d_.ck = coeff(c, "ck", scalar(0.07));
    d_.lowReCorrection = c.getOrDefault<bool>("lowReCorrection", true);
    d_.Ct3 = coeff(c, "Ct3", scalar(1.2));
    d_.Ct4 = coeff(c, "Ct4", scalar(0.5));
    d_.fwStar = coeff(c, "fwStar", scalar(0.424));
    d_.Cd1 = delayed ? coeff(c, "Cd1", scalar(8)) : scalar(8);
    d_.Cd2 = delayed ? coeff(c, "Cd2", scalar(3)) : scalar(3);
    d_.mode = mode;
    if (mode == DesMode::IDDES) d_.iddes = readIddes(c, {8, 3, 3.55, 1.63});
    if (io::v2412Dialect()) {
        // v2412 (SpalartAllmarasBase): the trip term is a switch, off by
        // default; the sigma form of Stilda and the ZDES shielding are
        // v2412 options VelaCFD does not have.
        d_.ft2 = c.getOrDefault<bool>("ft2", false);
        if (c.getOrDefault<bool>("useSigma", false))
            io::refuse("LESModel", type() + ": useSigma (the sigma form of Stilda) is not implemented");
        if (mode == DesMode::IDDES && !c.getOrDefault<bool>("fe", true))
            io::refuse("LESModel", type() +
                                       ": fe false (the Gritskevich form without the elevating function) is not "
                                       "implemented");
        if (delayed) {
            const std::string shielding = c.getOrDefault<std::string>("shielding", "standard");
            if (shielding != "standard")
                io::refuse("LESModel", type() + ": shielding " + shielding + " is not implemented");
            for (const char* k : {"Cd3", "Cd4", "betaZDES"}) coeff(c, k, scalar(0));
            c.getOrDefault<bool>("usefP2", false);
        }
    }
    if (!nutkPatches_.empty())
        io::refuse("nutkWallFunction", type() +
                                           ": nutkWallFunction (with the DES k) is not implemented; use "
                                           "nutUSpaldingWallFunction or nutLowReWallFunction");
    les_ = props.dict.subDict("LES");
    desDeltas(mc, les_, mode, type(), delta_, hmax_);
    if (isVanDriest(les_)) vanDriest_ = std::make_unique<VanDriestDelta>(mc, les_, type());
}

SpalartAllmarasDES::~SpalartAllmarasDES() = default;

void SpalartAllmarasDES::meshMoved() {
    SpalartAllmaras::meshMoved();
    desDeltas(mc_, les_, mode_, type(), delta_, hmax_);
    if (vanDriest_) vanDriest_ = std::make_unique<VanDriestDelta>(mc_, les_, type());
}

void SpalartAllmarasDES::correct(bool finalIter) {
    // OpenFOAM LESModel::correct: the delta first.
    if (vanDriest_ && svc_.timeIndex() % vanDriest_->calcInterval() == 0)
        delta_.assign(vanDriest_->compute(U_, nut_, nu_, nuField()));
    const label nc = nuTilda_.context().nCells();
    const Coeffs c = c_;
    const DesCoeffs d = d_;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();

    Array<scalar> sp(nc), su(nc);
    // OpenFOAM's right-hand side (fvOptions, fvm::Sp) is built first: grad(nuTilda)
    // and DnuTildaEff see the updated boundary values.
    updateBoundaryCoeffs(nuTilda_);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const auto gradNt = fv::fvc::grad(nuTilda_, schemes_.grad("grad(" + nuTilda_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const Vec3* gn = gradNt.internal().data();
        const scalar* ti = nuTilda_.internal().data();
        const scalar* ne = nuEff_.internal().data();
        const scalar* y = y_.data();
        const scalar* dl = delta_.data();
        const scalar* hm = hmax_.size() > 0 ? hmax_.data() : nullptr;
        const scalar* nt0 = nut_.internal().data();
        scalar* spp = sp.data();
        scalar* sup = su.data();
        const scalar small = detail::kSmall;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar nt = ti[i];
                const scalar nu = vc ? vc[i] : nu0;
                const scalar chi = nt / nu;
                const scalar chi3 = pow3(chi);
                const scalar f1 = chi3 / (chi3 + pow3(c.Cv1));
                const scalar f2 = 1 - chi / (1 + chi * f1);
                const scalar ft2 = d.ft2 ? d.Ct3 * std::exp(-d.Ct4 * sqr(chi)) : scalar(0);
                const scalar Omega = std::sqrt(scalar(2)) * std::sqrt(magSqr(detail::skew(gu[i])));
                const scalar dTilda = saDTilda(c, d, nu, f1, f2, ft2, y[i], dl[i], hm ? hm[i] : scalar(0), nt0[i],
                                               std::sqrt(magSqr(gu[i])), ne[i]);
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
        parallel_for(nc, VELA_LAMBDA(label i) { di[i] = (ti[i] + (vc ? vc[i] : nu0)) * rs; });
        parallel_for(D.boundary().size(), VELA_LAMBDA(label b) { db[b] = (tb[b] + (vf ? vf[b] : nu0)) * rs; });
    }
    fv::fvScalarMatrix eqn = transportMatrix(nuTilda_, D);
    rhoScale(su);
    rhoScale(sp);
    eqn.addSp(sp);
    eqn.addSource(su, 1);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
    bound(nuTilda_, scalar(0));
    nuTilda_.correctBoundaryConditions();

    correctNut();
}

bool SpalartAllmarasDES::lesRegion(scalar* out) const {
    // 1 where the DES length scale is below the wall distance (OpenFOAM
    // LESRegion = neg(dTilda - y)).
    const label nc = nuTilda_.context().nCells();
    const Coeffs c = c_;
    const DesCoeffs d = d_;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Tensor* gu = gradU.internal().data();
    const scalar* ti = nuTilda_.internal().data();
    const scalar* ne = nuEff_.internal().data();
    const scalar* y = y_.data();
    const scalar* dl = delta_.data();
    const scalar* hm = hmax_.size() > 0 ? hmax_.data() : nullptr;
    const scalar* nt0 = nut_.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar nt = ti[i];
            const scalar nu = vc ? vc[i] : nu0;
            const scalar chi = nt / nu;
            const scalar chi3 = pow3(chi);
            const scalar f1 = chi3 / (chi3 + pow3(c.Cv1));
            const scalar f2 = 1 - chi / (1 + chi * f1);
            const scalar ft2 = d.ft2 ? d.Ct3 * std::exp(-d.Ct4 * sqr(chi)) : scalar(0);
            const scalar dTilda = saDTilda(c, d, nu, f1, f2, ft2, y[i], dl[i], hm ? hm[i] : scalar(0), nt0[i],
                                           std::sqrt(magSqr(gu[i])), ne[i]);
            out[i] = dTilda < y[i] ? scalar(1) : scalar(0);
        });
    return true;
}

bool SpalartAllmarasDES::desFd(scalar* out, scalar* boundary) const {
    // v2412 SpalartAllmarasDDES::fd(): the standard shielding function of
    // the current nuEff and |grad(U)|; r is set to 0 on every patch, so the
    // boundary value is 1 - tanh(0) = 1. DES has no fd (0 everywhere);
    // the IDDES fd is not implemented.
    if (mode_ == DesMode::IDDES)
        io::refuse("functionObjects", "turbulenceFields fd of " + type() + " is not implemented");
    const label nc = nuTilda_.context().nCells();
    if (mode_ == DesMode::DES) {
        parallel_for(nc, VELA_LAMBDA(label i) { out[i] = 0; });
        *boundary = 0;
        return true;
    }
    const scalar kappa = c_.kappa, Cd1 = d_.Cd1, Cd2 = d_.Cd2;
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Tensor* gu = gradU.internal().data();
    const scalar* ne = nuEff_.internal().data();
    const scalar* y = y_.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) { out[i] = shieldFd(ne[i], std::sqrt(magSqr(gu[i])), kappa, y[i], Cd1, Cd2); });
    *boundary = 1;
    return true;
}

// ======================================================= kOmegaSSTDES

std::string KOmegaSSTDES::type() const { return std::string("kOmegaSST") + modeSuffix(mode_); }

KOmegaSSTDES::KOmegaSSTDES(const ModelContext& mc, const io::TurbulenceProperties& props, DesMode mode)
    : KOmegaSST(mc, props.coeffs), mode_(mode) {
    const bool delayed = mode == DesMode::DDES;
    const io::Dictionary& c = props.coeffs;
    kappa_ = coeff(c, "kappa", kappa_);
    CDESkom_ = coeff(c, "CDESkom", CDESkom_);
    CDESkeps_ = coeff(c, "CDESkeps", CDESkeps_);
    if (delayed) {
        Cd1_ = coeff(c, "Cd1", Cd1_);
        Cd2_ = coeff(c, "Cd2", Cd2_);
    }
    if (mode == DesMode::IDDES) iddes_ = readIddes(c, iddes_);
    limitGbyNu_ = false;
    const io::Dictionary& les = props.dict.subDict("LES");
    kMin_ = coeff(les, "kMin", kMin_);
    omegaMin_ = coeff(les, "omegaMin", omegaMin_);
    les_ = les;
    desDeltas(mc, les, mode, type(), delta_, hmax_);
    if (isVanDriest(les_)) vanDriest_ = std::make_unique<VanDriestDelta>(mc, les_, type());
}

KOmegaSSTDES::~KOmegaSSTDES() = default;

void KOmegaSSTDES::meshMoved() {
    KOmegaSST::meshMoved();
    desDeltas(mc_, les_, mode_, type(), delta_, hmax_);
    if (vanDriest_) vanDriest_ = std::make_unique<VanDriestDelta>(mc_, les_, type());
}

void KOmegaSSTDES::correct(bool finalIter) {
    if (vanDriest_ && svc_.timeIndex() % vanDriest_->calcInterval() == 0)
        delta_.assign(vanDriest_->compute(U_, nut_, nu_, nuField()));
    KOmegaSST::correct(finalIter);
}

void KOmegaSSTDES::epsilonByk(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out) const {
    const scalar bs = betaStar_, ck = CDESkom_, ce = CDESkeps_, kappa = kappa_, Cd1 = Cd1_, Cd2 = Cd2_;
    const DesMode mode = mode_;
    const IddesCoeffs ic = iddes_;
    const scalar nu = nu_;
    const scalar* vc = nuCells();
    const scalar small = detail::kSmall;
    const scalar* hm = hmax_.data();
    const scalar* nt = nut_.internal().data();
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
            if (mode == DesMode::IDDES) {
                dTilda = iddesLength(lRAS, lLES, 1, y[c], hm[c], nt[c], vc ? vc[c] : nu, std::sqrt(magSqr(gu[c])),
                                     kappa, ic);
            } else if (mode == DesMode::DDES) {
                const scalar fd = shieldFd(ne[c], std::sqrt(magSqr(gu[c])), kappa, y[c], Cd1, Cd2);
                dTilda = maxS(lRAS - fd * maxS(lRAS - lLES, scalar(0)), small);
            } else {
                dTilda = minS(lLES, lRAS);
            }
            o[c] = std::sqrt(ki[c]) / dTilda;
        });
}

}  // namespace vela::models
