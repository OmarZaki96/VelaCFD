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
#include <limits>
#include <stdexcept>
#include <string>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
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

// v2412 SpalartAllmarasDDES::fd with shielding ZDES2020 (Deck & Renard
// 2020): fdStd = 1 - tanh((Cd1 r)^Cd2) lowered by the nuTilda-gradient and
// vorticity-gradient terms along the wall normal n:
//   GnuTilda = Cd3 max(grad(nuTilda).n, 0)/(max(|grad U|, SMALL) kappa y),
//   GOmega = -(grad|curl U|.n) sqrt(nuTilda/max(|grad U|^3, SMALL)),
//   fd = fdStd (1 - (1 - fdGnuTilda) fR(GOmega)),
// in OpenFOAM's operation order.
VELA_HD inline scalar zdesShield(const SpalartAllmarasDES::DesCoeffs& d, scalar kappa, scalar r, scalar fdStd,
                                 scalar gnN, scalar magGradU, scalar y, scalar gmN, scalar nuTilda) {
    const scalar small = detail::kSmall;
    const scalar GnuTilda = d.Cd3 * maxS(gnN, scalar(0)) / (maxS(magGradU, small) * kappa * y);
    scalar fdG = 1 - std::tanh(std::pow(d.Cd1 * GnuTilda, d.Cd2));
    const scalar GOmega = -gmN * std::sqrt(nuTilda / maxS(pow3(magGradU), small));
    const scalar alpha = (scalar(7.0 / 6.0) * d.Cd4 - GOmega) / (d.Cd4 / scalar(6.0));
    const scalar pos1 = d.Cd4 - GOmega >= 0 ? scalar(1) : scalar(0);
    const scalar pos2 = 4 * d.Cd4 / scalar(3.0) - GOmega >= 0 ? scalar(1) : scalar(0);
    const scalar pos3 = GOmega - d.Cd4 >= 0 ? scalar(1) : scalar(0);
    const scalar fR =
        pos1 + scalar(1.0) / (1 + std::exp(minS(-6 * alpha / maxS(1 - sqr(alpha), small), scalar(50)))) * pos2 * pos3;
    if (d.usefP2) fdG *= (1 - std::tanh(std::pow(d.Cd1 * d.betaZDES * r, d.Cd2))) / maxS(fdStd, small);
    return fdStd * (1 - (1 - fdG) * fR);
}

// |curl(U)| from the gradient: curl = 2 *skew(grad U) (fvc::curl).
VELA_HD inline scalar magCurlOf(const Tensor& t) {
    const scalar syz = scalar(0.5) * (t.yz - t.zy), sxz = scalar(0.5) * (t.xz - t.zx),
                 sxy = scalar(0.5) * (t.xy - t.yx);
    const Vec3 cu{scalar(2.0) * syz, scalar(2.0) * -sxz, scalar(2.0) * sxy};
    return std::sqrt(magSqr(cu));
}

// IDDES length scale (Shur et al. 2008): the RAS length scale lRAS, raised
// by the elevating function fe, blended with the LES length scale lLES by
// max(1 - fdt, fB). psi is the SA low-Reynolds-number correction (1 for SST).
VELA_HD inline scalar iddesLength(scalar lRAS, scalar lLES, scalar psi, scalar y, scalar hmax, scalar nut, scalar nu,
                                  scalar magGradU, scalar kappa, const IddesCoeffs& c, scalar nuEff = 0) {
    const scalar small = detail::kSmall;
    const scalar alpha = maxS(scalar(0.25) - y / hmax, scalar(-5));
    const scalar expTerm = std::exp(sqr(alpha));
    const scalar fB = minS(2 * std::pow(expTerm, scalar(-9.0)), scalar(1));
    if (!c.fe) {
        const scalar l2 = maxS(magGradU, small) * sqr(kappa * y);
        const scalar fdt = c.fdNuEff ? shieldFd(nuEff, magGradU, kappa, y, scalar(8), scalar(3))
                                     : 1 - std::tanh(std::pow(c.Cdt1 * minS(nut / l2, scalar(10)), c.Cdt2));
        const scalar t = maxS(1 - fdt, fB);
        return maxS((scalar(1) - t) * lLES + t * lRAS, small);
    }
    const scalar fe1 = 2 * (alpha >= 0 ? std::pow(expTerm, scalar(-11.09)) : std::pow(expTerm, scalar(-9.0)));
    const scalar l2 = maxS(magGradU, small) * sqr(kappa * y);
    const scalar rdt = minS(nut / l2, scalar(10));
    const scalar rdl = minS(nu / l2, scalar(10));
    const scalar ft = std::tanh(pow3(sqr(c.Ct) * rdt));
    const scalar fl = std::tanh(std::pow(sqr(c.Cl) * rdl, scalar(10)));
    const scalar fe2 = 1 - maxS(ft, fl);
    const scalar fe = maxS(fe1 - 1, scalar(0)) * psi * fe2;
    const scalar fdt = c.fdNuEff ? shieldFd(nuEff, magGradU, kappa, y, scalar(8), scalar(3))
                                 : 1 - std::tanh(std::pow(c.Cdt1 * rdt, c.Cdt2));
    const scalar fdTilda = maxS(1 - fdt, fB);
    return maxS(fdTilda * (1 + fe) * lRAS + (1 - fdTilda) * lLES, small);
}

// SpalartAllmarasDES low-Reynolds-number correction psi of the LES length
// scale.
VELA_HD inline scalar saPsi(const SpalartAllmaras::Coeffs& c, const SpalartAllmarasDES::DesCoeffs& d, scalar f1,
                            scalar f2, scalar ft2) {
    if (!d.lowReCorrection) return d.psiUncorrected;
    return std::sqrt(minS(scalar(100), (1 - c.Cb1 / (c.Cw1 * sqr(c.kappa) * d.fwStar) * (ft2 + (1 - ft2) * f2)) /
                                           maxS(detail::kSmall, f1 * maxS(scalar(1e-10), 1 - ft2))));
}

// OpenFOAM v2412 DESModel::Ssigma: coeff sigma3 (sigma1 - sigma2)
// (sigma2 - sigma3)/sigma1^2 with sigma_i the singular values of grad(U)
// (the square roots of the eigenvalues of G = grad(U)^T & grad(U), from its
// invariants), in OpenFOAM's operation order.
VELA_HD inline scalar sigmaStrain(const Tensor& T, scalar coeff) {
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    constexpr scalar great = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);
    const Tensor G{T.xx * T.xx + T.yx * T.yx + T.zx * T.zx, T.xx * T.xy + T.yx * T.yy + T.zx * T.zy,
                   T.xx * T.xz + T.yx * T.yz + T.zx * T.zz, T.xy * T.xx + T.yy * T.yx + T.zy * T.zx,
                   T.xy * T.xy + T.yy * T.yy + T.zy * T.zy, T.xy * T.xz + T.yy * T.yz + T.zy * T.zz,
                   T.xz * T.xx + T.yz * T.yx + T.zz * T.zx, T.xz * T.xy + T.yz * T.yy + T.zz * T.zy,
                   T.xz * T.xz + T.yz * T.yz + T.zz * T.zz};
    const scalar I1 = G.xx + G.yy + G.zz;
    const scalar trGG = (G.xx * G.xx + G.xy * G.yx + G.xz * G.zx) + (G.yx * G.xy + G.yy * G.yy + G.yz * G.zy) +
                        (G.zx * G.xz + G.zy * G.yz + G.zz * G.zz);
    const scalar I2 = scalar(0.5) * (I1 * I1 - trGG);
    const scalar I3 = G.xx * G.yy * G.zz + G.xy * G.yz * G.zx + G.xz * G.yx * G.zy - G.xx * G.yz * G.zy -
                      G.xy * G.yx * G.zz - G.xz * G.yy * G.zx;
    const scalar alpha1 = maxS(I1 * I1 / scalar(9.0) - I2 / scalar(3.0), small);
    const scalar m = minS(I1, great);
    const scalar alpha2 = m * (m * m) / scalar(27.0) - I1 * I2 / scalar(6.0) + scalar(0.5) * I3;
    const scalar alpha3 =
        (scalar(1.0) / scalar(3.0)) *
        std::acos(maxS(scalar(-1) + small, minS(scalar(1) - small, alpha2 / std::pow(alpha1, scalar(3.0) / scalar(2.0)))));
    const scalar piBy3 = scalar(3.14159265358979323846) / scalar(3.0);
    const scalar r1 = scalar(2.0) * std::sqrt(alpha1);
    const scalar s1 = std::sqrt(maxS(I1 / scalar(3.0) + r1 * std::cos(alpha3), small));
    const scalar s2 = std::sqrt(maxS(I1 / scalar(3.0) - r1 * std::cos(piBy3 + alpha3), small));
    const scalar s3 = std::sqrt(maxS(I1 / scalar(3.0) - r1 * std::cos(piBy3 - alpha3), small));
    return coeff * s3 * (s1 - s2) * (s2 - s3) / maxS(s1 * s1, small);
}

// SpalartAllmaras DES length scale dTilda (y where RAS) for one cell.
VELA_HD inline scalar saDTilda(const SpalartAllmaras::Coeffs& c, const SpalartAllmarasDES::DesCoeffs& d, scalar nu,
                               scalar f1, scalar f2, scalar ft2, scalar y, scalar delta, scalar hmax, scalar nut,
                               scalar magGradU, scalar nuEff, scalar fdz = -1) {
    const scalar small = detail::kSmall;
    // Low-Reynolds-number correction of the LES length scale.
    const scalar psi = saPsi(c, d, f1, f2, ft2);
    const scalar lLES = psi * d.CDES * delta;
    if (d.mode == DesMode::IDDES) return iddesLength(y, lLES, psi, y, hmax, nut, nu, magGradU, c.kappa, d.iddes, nuEff);
    if (d.mode == DesMode::DDES) {
        // fdz: the ZDES2020 fd of the cell (zdesFd), if >= 0.
        const scalar fd = fdz >= 0 ? fdz : shieldFd(nuEff, magGradU, c.kappa, y, d.Cd1, d.Cd2);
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
        if (VorticityDelta::handles(les.get<std::string>("delta")) && io::esiSince(2212)) {
            // Computed by the model (VorticityDelta); OpenFOAM's initial
            // delta is SMALL.
            delta.assign(std::vector<scalar>(static_cast<std::size_t>(mc.polyMesh.nCells), detail::kSmall));
            return;
        }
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
    // v2412 DDES with useSigma reads Cd1 from Cd1Sigma (default 10).
    const bool sigma2412 = io::esiSince(2212) && c.getOrDefault<bool>("useSigma", false);
    d_.Cd1 = delayed ? (sigma2412 ? coeff(c, "Cd1Sigma", scalar(10)) : coeff(c, "Cd1", scalar(8))) : scalar(8);
    d_.Cd2 = delayed ? coeff(c, "Cd2", scalar(3)) : scalar(3);
    d_.mode = mode;
    // v2412 SpalartAllmarasDES::psi starts at zero: lowReCorrection false
    // leaves psi = 0 (v1912: 1).
    if (io::esiSince(2212)) d_.psiUncorrected = 0;
    if (mode == DesMode::IDDES) d_.iddes = readIddes(c, {8, 3, 3.55, 1.63});
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 (Foundation): no ft2 trip term at all; DES and
        // DDES have no low-Reynolds-number correction (dTilda =
        // min(CDES delta, y), DDES y - fd max(y - CDES delta, 0)); the DDES
        // and IDDES fd are 1 - tanh((8 rd(nuEff))^3) with fixed constants.
        // IDDES keeps Psi (without ft2).
        d_.ft2 = false;
        if (mode != DesMode::IDDES) {
            d_.lowReCorrection = false;
            d_.psiUncorrected = 1;
        }
        d_.Cd1 = 8;
        d_.Cd2 = 3;
        d_.iddes.fdNuEff = true;
    }
    if (io::esiSince(2212)) {
        // ESI since v2212 (SpalartAllmarasBase): the trip term is a switch, off by
        // default; the sigma form of Stilda and the ZDES shielding are
        // v2412 options VelaCFD does not have.
        d_.ft2 = c.getOrDefault<bool>("ft2", false);
        d_.useSigma = c.getOrDefault<bool>("useSigma", false);
        d_.Ctrans = coeff(c, "Ctrans", scalar(67.7));
        if (mode == DesMode::IDDES) d_.iddes.fe = c.getOrDefault<bool>("fe", true);
        if (delayed && io::esiSince(2412)) {  // ZDES2020 shielding: v2412
            const std::string shielding = c.getOrDefault<std::string>("shielding", "standard");
            if (shielding != "standard" && shielding != "ZDES2020")
                throw std::runtime_error(type() + ": unknown shielding '" + shielding +
                                         "' (valid: standard, ZDES2020)");
            d_.zdes = shielding == "ZDES2020";
            d_.Cd3 = coeff(c, "Cd3", scalar(25));
            d_.Cd4 = coeff(c, "Cd4", scalar(0.03));
            d_.betaZDES = coeff(c, "betaZDES", scalar(2.5));
            d_.usefP2 = c.getOrDefault<bool>("usefP2", false);
        }
    }
    if (!nutkPatches_.empty() || !nutkRoughPatches_.empty() || !nutkAtmRoughPatches_.empty())
        io::refuse("nutkWallFunction", type() +
                                           ": the k-based wall functions (nutkWallFunction, nutkRoughWallFunction, "
                                           "nutkAtmRoughWallFunction) with the DES k are not implemented; use "
                                           "nutUSpaldingWallFunction or nutLowReWallFunction");
    les_ = props.dict.subDict("LES");
    if (d_.zdes) updateWallNormals();
    desDeltas(mc, les_, mode, type(), delta_, hmax_);
    if (isVanDriest(les_)) vanDriest_ = std::make_unique<VanDriestDelta>(mc, les_, type());
    if (mode != DesMode::IDDES && io::esiSince(2212) && VorticityDelta::handles(les_.get<std::string>("delta"))) {
        vortDelta_ = std::make_unique<VorticityDelta>(mc, les_, type());
        if (vortDelta_->computedAtConstruction()) updateVorticityDelta();
    }
}

SpalartAllmarasDES::~SpalartAllmarasDES() = default;

void SpalartAllmarasDES::updateVorticityDelta() {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const auto gradC = fv::fvc::grad(U_, schemes_.grad("curl(" + U_.name() + ")"));
    vortDelta_->compute(gradC, gradU, nut_.internal().data(), nu_, nuCells(), y_.data(), delta_);
}

void SpalartAllmarasDES::updateWallNormals() {
    // wallDist::New(mesh).n(): computed with the distance (nRequired, or on
    // first use). Cells: the nearest wall's normal; wall faces their own
    // normal (fixedValue nf), other uncoupled faces their cell's
    // (zeroGradient).
    const WallDistance wd = caseWallDistance(mc_, "SpalartAllmaras", true);
    const fv::FvContext& ctx = nuTilda_.context();
    if (wd.normals.size() != static_cast<std::size_t>(ctx.nCells()))
        throw std::runtime_error(type() + ": the wall distance method gives no wall normals");
    wallN_.assign(wd.normals);
    const auto& patches = ctx.patches();
    const label nIn = ctx.nInternalFaces();
    wallNb_.assign(std::vector<Vec3>(static_cast<std::size_t>(ctx.nBoundaryFaces()), Vec3{0, 0, 0}));
    const FvMeshView m = ctx.mesh().view();
    const Vec3* nc = wallN_.data();
    Vec3* nb = wallNb_.data();
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        const auto& p = patches[pi];
        if (ctx.coupledPatch(static_cast<label>(pi))) continue;
        const bool wall = isWallPatchType(p.type);
        const label start = p.start;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label f = start + i;
                nb[f - nIn] = wall ? m.Sf[f] / m.magSf[f] : nc[m.owner[f]];
            });
    }
}

void SpalartAllmarasDES::zdesFd(const fv::volTensorField& gradU, scalar* out, scalar* outBoundary) const {
    const fv::FvContext& ctx = nuTilda_.context();
    const label nc = ctx.nCells();
    // fvc::grad(nuTilda) & n, and grad(mag(fvc::curl(U))) & n with curl(U)
    // from the "curl(U)" gradient scheme.
    const auto gNt = fv::fvc::grad(nuTilda_, schemes_.grad("grad(" + nuTilda_.name() + ")"));
    const auto gC = fv::fvc::grad(U_, schemes_.grad("curl(" + U_.name() + ")"));
    const std::string mName = "mag(curl(" + U_.name() + "))";
    fv::volScalarField mcurl(ctx, mName, scalar(0), "calculated");
    {
        const Tensor* ti = gC.internal().data();
        const Tensor* tb = gC.boundary().data();
        scalar* mi = mcurl.internal().data();
        scalar* mb = mcurl.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { mi[i] = magCurlOf(ti[i]); });
        parallel_for(static_cast<label>(mcurl.boundary().size()), VELA_LAMBDA(label b) { mb[b] = magCurlOf(tb[b]); });
    }
    const auto gM = fv::fvc::grad(mcurl, schemes_.grad("grad(" + mName + ")"));
    const scalar kappa = c_.kappa;
    const DesCoeffs d = d_;
    const Vec3* n = wallN_.data();
    const Vec3* gn = gNt.internal().data();
    const Vec3* gm = gM.internal().data();
    const Tensor* gu = gradU.internal().data();
    const scalar* ne = nuEff_.internal().data();
    const scalar* nt = nuTilda_.internal().data();
    const scalar* y = y_.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar mgu = std::sqrt(magSqr(gu[i]));
            const scalar small = detail::kSmall;
            const scalar r = minS(ne[i] / (maxS(mgu, small) * sqr(kappa * y[i])), scalar(10));
            out[i] = zdesShield(d, kappa, r, 1 - std::tanh(std::pow(d.Cd1 * r, d.Cd2)), dot(gn[i], n[i]), mgu, y[i],
                                dot(gm[i], n[i]), nt[i]);
        });
    if (!outBoundary) return;
    // Boundary: r is 0 there (fd standard 1); the other terms from the
    // patch values.
    const Vec3* nb = wallNb_.data();
    const Vec3* gnb = gNt.boundary().data();
    const Vec3* gmb = gM.boundary().data();
    const Tensor* gub = gradU.boundary().data();
    const scalar* ntb = nuTilda_.boundary().data();
    yBoundaryDevice_.assign(yBoundary_);
    const scalar* yb = yBoundaryDevice_.data();
    parallel_for(
        static_cast<label>(wallNb_.size()), VELA_LAMBDA(label b) {
            const scalar mgu = std::sqrt(magSqr(gub[b]));
            outBoundary[b] = zdesShield(d, kappa, 0, 1, dot(gnb[b], nb[b]), mgu, yb[b], dot(gmb[b], nb[b]), ntb[b]);
        });
}

void SpalartAllmarasDES::meshMoved() {
    SpalartAllmaras::meshMoved();
    if (d_.zdes && wallDistMoveDue(mc_)) updateWallNormals();
    desDeltas(mc_, les_, mode_, type(), delta_, hmax_);
    if (vanDriest_) vanDriest_ = std::make_unique<VanDriestDelta>(mc_, les_, type());
    if (vortDelta_) {
        vortDelta_ = std::make_unique<VorticityDelta>(mc_, les_, type());
        updateVorticityDelta();
    }
}

void SpalartAllmarasDES::correct(bool finalIter) {
    // OpenFOAM's nuEff() is nut + nu() of the current thermo: the stored
    // nuEff of the last correctNut has the viscosity of that time.
    updateNuEff();
    // OpenFOAM LESModel::correct: the delta first.
    if (vanDriest_ && svc_.timeIndex() % vanDriest_->calcInterval() == 0)
        delta_.assign(vanDriest_->compute(U_, nut_, nu_, nuField()));
    if (vortDelta_) updateVorticityDelta();
    const label nc = nuTilda_.context().nCells();
    const Coeffs c = c_;
    const DesCoeffs d = d_;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();

    Array<scalar> sp(nc), su(nc);
    // ZDES2020: fd from the fields as dTilda sees them (before the matrix).
    Array<scalar> zfd;
    if (d_.zdes) {
        zfd = Array<scalar>(nc);
        const auto gU0 = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        zdesFd(gU0, zfd.data(), nullptr);
    }
    const scalar* zf = d_.zdes ? zfd.data() : nullptr;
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
                                               std::sqrt(magSqr(gu[i])), ne[i], zf ? zf[i] : scalar(-1));
                const scalar kd2 = sqr(c.kappa * dTilda);
                scalar Sdes = Omega;
                if (d.useSigma) {
                    // v2412: the sigma strain where the model is in LES mode.
                    const scalar Ss = sigmaStrain(gu[i], d.Ctrans);
                    if (d.mode == DesMode::DDES) {
                        const scalar lLES = saPsi(c, d, f1, f2, ft2) * d.CDES * dl[i];
                        const scalar fd =
                            zf ? zf[i] : shieldFd(ne[i], std::sqrt(magSqr(gu[i])), c.kappa, y[i], d.Cd1, d.Cd2);
                        Sdes = Omega - fd * (y[i] - lLES > 0 ? scalar(1) : scalar(0)) * (Omega - Ss);
                    } else {
                        const scalar p = dTilda - y[i] > 0 ? scalar(1) : scalar(0);
                        Sdes = p * Omega + (scalar(1) - p) * Ss;
                    }
                }
                const scalar Stilda = maxS(Sdes + f2 * nt / kd2, c.Cs * Sdes);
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
    Array<scalar> zfd;
    if (d_.zdes) {
        zfd = Array<scalar>(nc);
        zdesFd(gradU, zfd.data(), nullptr);
    }
    const scalar* zf = d_.zdes ? zfd.data() : nullptr;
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
                                           std::sqrt(magSqr(gu[i])), ne[i], zf ? zf[i] : scalar(-1));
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
    if (d_.zdes) {
        const auto gU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        zdesFd(gU, out, nullptr);
        *boundary = 1;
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

bool SpalartAllmarasDES::desFdBoundary(scalar* boundary) const {
    // ZDES2020: fd on the patches is not 1 (the fdStd part is, r = 0 there).
    if (!d_.zdes) return false;
    const auto gU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    Array<scalar> cells(nuTilda_.context().nCells());
    zdesFd(gU, cells.data(), boundary);
    return true;
}

// ======================================================= kOmegaSSTDES

std::string KOmegaSSTDES::type() const { return std::string("kOmegaSST") + modeSuffix(mode_); }

KOmegaSSTDES::KOmegaSSTDES(const ModelContext& mc, const io::TurbulenceProperties& props, DesMode mode)
    : KOmegaSST(mc, props.coeffs), mode_(mode) {
    const bool delayed = mode == DesMode::DDES;
    const io::Dictionary& c = props.coeffs;
    kappa_ = coeff(c, "kappa", kappa_);
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 have only kOmegaSSTDES, in the FSST form.
        if (mode != DesMode::DES)
            io::refuse("LESModel", type() + " does not exist in OpenFOAM 13/14 (only kOmegaSSTDES)");
        foundationDes_ = true;
        CDESf_ = coeff(c, "CDES", CDESf_);
        FSST_ = c.getOrDefault<int>("FSST", 2);
        if (FSST_ < 0 || FSST_ > 2)
            io::refuse("LESModel", "kOmegaSSTDES: FSST " + std::to_string(FSST_) + " (OpenFOAM accepts 0, 1 or 2)");
    } else {
        CDESkom_ = coeff(c, "CDESkom", CDESkom_);
        CDESkeps_ = coeff(c, "CDESkeps", CDESkeps_);
    }
    if (io::esiSince(2212)) {
        useSigma_ = c.getOrDefault<bool>("useSigma", false);
        Ctrans_ = coeff(c, "Ctrans", Ctrans_);
        Ce_ = coeff(props.dict.subDict("LES"), "Ce", Ce_);
        if (useSigma_ && mode == DesMode::IDDES)
            io::refuse("LESModel", "kOmegaSSTIDDES: useSigma (the sigma strain) is not implemented");
    }
    if (delayed) {
        // v2412 with useSigma: Cd1 from Cd1Sigma (default 22).
        Cd1_ = useSigma_ ? coeff(c, "Cd1Sigma", scalar(22)) : coeff(c, "Cd1", Cd1_);
        Cd2_ = coeff(c, "Cd2", Cd2_);
    }
    if (mode == DesMode::IDDES) iddes_ = readIddes(c, iddes_);
    // OpenFOAM 13/14 kOmegaSSTDES keeps the base GbyNu limiter (v1912 DES: GbyNu0).
    limitGbyNu_ = io::foundationDialect();
    const io::Dictionary& les = props.dict.subDict("LES");
    // OpenFOAM 13 LESModel: kMin (and omegaMin) default to small.
    if (io::foundationDialect() && sizeof(scalar) == 8) kMin_ = omegaMin_ = std::numeric_limits<double>::epsilon();
    kMin_ = coeff(les, "kMin", kMin_);
    omegaMin_ = coeff(les, "omegaMin", omegaMin_);
    les_ = les;
    desDeltas(mc, les, mode, type(), delta_, hmax_);
    if (isVanDriest(les_)) vanDriest_ = std::make_unique<VanDriestDelta>(mc, les_, type());
    if (mode != DesMode::IDDES && io::esiSince(2212) && VorticityDelta::handles(les_.get<std::string>("delta"))) {
        vortDelta_ = std::make_unique<VorticityDelta>(mc, les_, type());
        if (vortDelta_->computedAtConstruction()) updateVorticityDelta();
    }
}

void KOmegaSSTDES::deriveEpsilon(scalar* k, scalar* epsilon) {
    if (!io::v2412Dialect()) return KOmegaSST::deriveEpsilon(k, epsilon);
    const scalar Ce = Ce_;
    const scalar* ki = k_.internal().data();
    const scalar* d = delta_.data();
    parallel_for(
        k_.context().nCells(), VELA_LAMBDA(label c) {
            k[c] = ki[c];
            epsilon[c] = Ce * ki[c] * std::sqrt(ki[c]) / d[c];
        });
}

KOmegaSSTDES::~KOmegaSSTDES() = default;

void KOmegaSSTDES::updateVorticityDelta() {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const auto gradC = fv::fvc::grad(U_, schemes_.grad("curl(" + U_.name() + ")"));
    vortDelta_->compute(gradC, gradU, nut_.internal().data(), nu_, nuCells(), yCells_.data(), delta_);
}

void KOmegaSSTDES::meshMoved() {
    KOmegaSST::meshMoved();
    desDeltas(mc_, les_, mode_, type(), delta_, hmax_);
    if (vanDriest_) vanDriest_ = std::make_unique<VanDriestDelta>(mc_, les_, type());
    if (vortDelta_) {
        vortDelta_ = std::make_unique<VorticityDelta>(mc_, les_, type());
        updateVorticityDelta();
    }
}

void KOmegaSSTDES::correct(bool finalIter) {
    if (vanDriest_ && svc_.timeIndex() % vanDriest_->calcInterval() == 0)
        delta_.assign(vanDriest_->compute(U_, nut_, nu_, nuField()));
    if (vortDelta_) updateVorticityDelta();
    KOmegaSST::correct(finalIter);
}

void KOmegaSSTDES::currentF1(fv::volScalarField& F1f) const {
    const fv::FvContext& ctx = k_.context();
    const fv::FvView v = ctx.view();
    const label nc = v.m.nCells;
    fv::volScalarField CDkOmega(ctx, "CDkOmega", scalar(0), "calculated");
    {
        const auto gk = fv::fvc::grad(k_, schemes_.grad("grad(" + k_.name() + ")"));
        const auto gw = fv::fvc::grad(omega_, schemes_.grad("grad(" + omega_.name() + ")"));
        const scalar ao2 = 2 * alphaOmega2_;
        const Vec3* gki = gk.internal().data();
        const Vec3* gkb = gk.boundary().data();
        const Vec3* gwi = gw.internal().data();
        const Vec3* gwb = gw.boundary().data();
        const scalar* wi = omega_.internal().data();
        const scalar* wb = omega_.boundary().data();
        scalar* ci = CDkOmega.internal().data();
        scalar* cb = CDkOmega.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ci[c] = ao2 * dot(gki[c], gwi[c]) / wi[c]; });
        parallel_for(
            v.nBoundaryFaces,
            VELA_LAMBDA(label b) { cb[b] = v.boundaryActive[b] != 0 ? ao2 * dot(gkb[b], gwb[b]) / wb[b] : scalar(0); });
    }
    F1(CDkOmega, F1f);
}

bool KOmegaSSTDES::sigmaS2(const fv::volTensorField& gradU, fv::volScalarField& S2) const {
    if (!useSigma_) return false;
    // OpenFOAM v2412 kOmegaSSTDES/DDES::S2: F1 (hence CDES) from the k and
    // omega of the start of correct(); the boundary values follow the
    // volScalarField algebra (delta and the shielding r are SMALL and 0
    // there).
    const fv::FvContext& ctx = k_.context();
    const fv::FvView v = ctx.view();
    const label nc = v.m.nCells;
    fv::volScalarField F1f(ctx, "F1", scalar(0), "calculated");
    currentF1(F1f);
    const bool delayed = mode_ == DesMode::DDES;
    const scalar bs = betaStar_, ck = CDESkom_, ce = CDESkeps_, kappa = kappa_, Cd1 = Cd1_, Cd2 = Cd2_, Ct = Ctrans_;
    const scalar small = detail::kSmall;
    const Tensor* gu = gradU.internal().data();
    const Tensor* gub = gradU.boundary().data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* wi = omega_.internal().data();
    const scalar* wb = omega_.boundary().data();
    const scalar* f1 = F1f.internal().data();
    const scalar* f1b = F1f.boundary().data();
    const scalar* dl = delta_.data();
    const scalar* y = yCells_.data();
    const scalar* ne = nuEff_.internal().data();
    scalar* si = S2.internal().data();
    scalar* sb = S2.boundary().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar lRAS = std::sqrt(ki[c]) / (bs * wi[c]);
            const scalar lLES = (f1[c] * (ck - ce) + ce) * dl[c];
            const scalar Ss = sigmaStrain(gu[c], Ct);
            if (delayed) {
                const scalar magGradU = std::sqrt(magSqr(gu[c]));
                const scalar r = minS(ne[c] / (maxS(magGradU, small) * sqr(kappa * y[c])), scalar(10));
                const scalar fd = 1 - std::tanh(std::pow(Cd1 * r, Cd2));
                si[c] -= fd * (lRAS - lLES > 0 ? scalar(1) : scalar(0)) * (si[c] - Ss * Ss);
            } else {
                const scalar p = minS(lLES, lRAS) - lRAS > 0 ? scalar(1) : scalar(0);
                si[c] = p * si[c] + (scalar(1) - p) * (Ss * Ss);
            }
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) return;
            const scalar lRAS = std::sqrt(kb[b]) / (bs * wb[b]);
            const scalar lLES = (f1b[b] * (ck - ce) + ce) * small;
            const scalar Ss = sigmaStrain(gub[b], Ct);
            if (delayed) {
                sb[b] -= scalar(1) * (lRAS - lLES > 0 ? scalar(1) : scalar(0)) * (sb[b] - Ss * Ss);
            } else {
                const scalar p = minS(lLES, lRAS) - lRAS > 0 ? scalar(1) : scalar(0);
                sb[b] = p * sb[b] + (scalar(1) - p) * (Ss * Ss);
            }
        });
    return true;
}

bool KOmegaSSTDES::lesRegion(scalar* out) const {
    // OpenFOAM v2412 kOmegaSSTDES::LESRegion: neg(dTilda - lRAS), with F1
    // (CDES) of the current k and omega.
    if (!io::esiSince(2212)) return false;
    const fv::FvContext& ctx = k_.context();
    fv::volScalarField F1f(ctx, "F1", scalar(0), "calculated");
    currentF1(F1f);
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    Array<scalar> eps(static_cast<std::size_t>(ctx.nCells()));
    dTildaCells(F1f, gradU, eps, true);
    const scalar* e = eps.data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { out[c] = e[c]; });
    return true;
}

bool KOmegaSSTDES::lesRegionBoundary(scalar* boundary) const {
    if (!io::esiSince(2212)) return false;
    // The boundary values of the same algebra: delta is SMALL and the
    // shielding r 0 (fd 1) on every patch.
    if (mode_ == DesMode::IDDES)
        io::refuse("functionObjects", "the LES region boundary values of " + type() + " are not implemented");
    const fv::FvContext& ctx = k_.context();
    const fv::FvView v = ctx.view();
    fv::volScalarField F1f(ctx, "F1", scalar(0), "calculated");
    currentF1(F1f);
    const bool delayed = mode_ == DesMode::DDES;
    const scalar bs = betaStar_, ck = CDESkom_, ce = CDESkeps_;
    const scalar small = detail::kSmall;
    const scalar* kb = k_.boundary().data();
    const scalar* wb = omega_.boundary().data();
    const scalar* f1b = F1f.boundary().data();
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                boundary[b] = 0;
                return;
            }
            const scalar lRAS = std::sqrt(kb[b]) / (bs * wb[b]);
            const scalar lLES = (f1b[b] * (ck - ce) + ce) * small;
            const scalar dTilda =
                delayed ? maxS(lRAS - scalar(1) * maxS(lRAS - lLES, scalar(0)), small) : minS(lLES, lRAS);
            boundary[b] = dTilda - lRAS < 0 ? scalar(1) : scalar(0);
        });
    return true;
}

void KOmegaSSTDES::epsilonByk(const fv::volScalarField& F1, const fv::volTensorField* gradU, Array<scalar>& out) const {
    if (!foundationDes_) {
        dTildaCells(F1, *gradU, out, false);
        return;
    }
    // OpenFOAM 13/14: betaStar omega max(Lt (1 - F)/(CDES delta), 1).
    const scalar bs = betaStar_, cdes = CDESf_;
    const int fsst = FSST_;
    const scalar* ki = k_.internal().data();
    const scalar* wi = omega_.internal().data();
    const scalar* f1 = F1.internal().data();
    const scalar* f23 = epsF23_ ? epsF23_->internal().data() : nullptr;
    if (fsst == 2 && !f23) throw std::logic_error("kOmegaSSTDES: F23 not set");
    const scalar* dl = delta_.data();
    scalar* o = out.data();
    parallel_for(
        out.size(), VELA_LAMBDA(label c) {
            const scalar Lt = std::sqrt(ki[c]) / (bs * wi[c]);
            const scalar F = fsst == 0 ? scalar(0) : (fsst == 1 ? f1[c] : f23[c]);
            const scalar FDES =
                fsst == 0 ? maxS(Lt / (cdes * dl[c]), scalar(1)) : maxS(Lt * (1 - F) / (cdes * dl[c]), scalar(1));
            o[c] = bs * wi[c] * FDES;
        });
}

void KOmegaSSTDES::dTildaCells(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out,
                               bool region) const {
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
            o[c] = region ? (dTilda - lRAS < 0 ? scalar(1) : scalar(0)) : std::sqrt(ki[c]) / dTilda;
        });
}

}  // namespace vela::models
