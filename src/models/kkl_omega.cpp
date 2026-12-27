// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// k-kl-omega transitional model, matching OpenFOAM v1912's incompressible
// kkLOmega (Walters & Cokljat 2008). Per point, from kt, kl, omega, nu, the
// wall distance y and grad(U):
//   lambdaT = sqrt(kt)/(omega + omegaMin), lambdaEff = min(Clambda y, lambdaT),
//   fw = (lambdaEff/(lambdaT + ROOTVSMALL))^(2/3), Omega = sqrt(2)|skew(grad U)|,
//   S2 = 2 |dev(symm(grad U))|^2, ktS = fSS fw kt, ktL = kt - ktS,
//   nuts = fv fINT Cmu sqrt(ktS) lambdaEff, nutl = min(C11 fTaul Omega
//   lambdaEff^3 sqrt(ktL)/nu + C12 BetaTS ReOmega y^2 Omega,
//   0.5 (kl + ktL)/(sqrt(S2) + omegaMin)), alphaTEff = fv CmuStd sqrt(ktS)
//   lambdaEff, and the bypass (Rbp) and natural (Rnat) transition rates.
// The omega, kl and kt equations follow, then nut = nuts + nutl from the
// fields at the start of the step. OpenFOAM 13 differs in fTaul and the
// natural-transition part of nutl (see kkPoint). All field work runs in
// device kernels.
#include <cmath>
#include <stdexcept>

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

struct KkPoint {
    scalar nut, alphaT;                                     // all points
    scalar Pkt, Pkl, R, fw, lambdaEff, lambdaT, Omega, S2;  // cells
};

VELA_HD inline scalar fvFn(const KkLOmega::Coeffs& c, scalar Ret) { return 1.0 - std::exp(-std::sqrt(Ret) / c.Av); }

VELA_HD inline KkPoint kkPoint(const KkLOmega::Coeffs& c, bool of13, scalar kt, scalar kl, scalar omega, scalar nu,
                               scalar y, const Tensor& g) {
    KkPoint p;
    const scalar lambdaT = std::sqrt(kt) / (omega + c.omegaMin);
    const scalar lambdaEff = minS(c.Clambda * y, lambdaT);
    const scalar fw = std::pow(lambdaEff / (lambdaT + c.rootVSmall), scalar(2.0 / 3.0));
    const Tensor W = scalar(0.5) * (g - transpose(g));
    const scalar Omega = std::sqrt(scalar(2.0)) * std::sqrt(magSqr(W));
    const scalar S2 = scalar(2.0) * magSqr(dev(symm(g)));
    const scalar fSS = std::exp(-sqr(c.Css * nu * Omega / (kt + c.kMin)));
    const scalar ktS = fSS * fw * kt;
    const scalar fv = fvFn(c, sqr(fw) * kt / nu / (omega + c.omegaMin));
    const scalar fINT = minS(kt / (c.Cint * (kl + kt + c.kMin)), scalar(1.0));
    const scalar sqrtS2 = std::sqrt(S2);
    const scalar Cmu = scalar(1.0) / (c.A0 + c.As * (sqrtS2 / (omega + c.omegaMin)));
    const scalar nuts = fv * fINT * Cmu * std::sqrt(ktS) * lambdaEff;
    const scalar ktL = kt - ktS;
    const scalar ReOmega = sqr(y) * Omega / nu;
    // OpenFOAM 13: fTaul adds ROOTVSMALL to (lambdaEff Omega)^2, not inside
    // the square, and the natural-transition term of nutl uses lambdaEff/Clambda
    // in place of y: C12 BetaTS ((lambdaEff/Clambda)^2 Omega)^2/nu.
    const scalar fTaul =
        scalar(1) - std::exp(-c.CtauL * ktL /
                             (of13 ? sqr(lambdaEff * Omega) + c.rootVSmall : sqr(lambdaEff * Omega + c.rootVSmall)));
    const scalar BetaTS = scalar(1) - std::exp(-sqr(maxS(ReOmega - c.CtsCrit, scalar(0))) / c.Ats);
    const scalar natural = of13 ? sqr(sqr(lambdaEff / c.Clambda) * Omega) / nu : ReOmega * sqr(y) * Omega;
    const scalar nutl =
        minS(c.C11 * fTaul * Omega * sqr(lambdaEff) * std::sqrt(ktL) * lambdaEff / nu + c.C12 * BetaTS * natural,
             scalar(0.5) * (kl + ktL) / (sqrtS2 + c.omegaMin));
    p.nut = nuts + nutl;
    p.alphaT = fv * c.CmuStd * std::sqrt(ktS) * lambdaEff;
    p.Pkt = nuts * S2;
    p.Pkl = nutl * S2;
    const scalar phiBP = minS(maxS(kt / nu / (Omega + c.rootVSmall) - c.CbpCrit, scalar(0)), scalar(50));
    const scalar Rbp = c.CR * (scalar(1.0) - std::exp(-phiBP / c.Abp)) * omega / (fw + c.rootVSmall);
    const scalar fNatCrit = scalar(1.0) - std::exp(-c.Cnc * std::sqrt(kl) * y / nu);
    const scalar phiNAT = maxS(ReOmega - c.CnatCrit / (fNatCrit + c.rootVSmall), scalar(0));
    const scalar Rnat = c.CrNat * (scalar(1.0) - std::exp(-phiNAT / c.Anat)) * Omega;
    p.R = Rbp + Rnat;
    p.fw = fw;
    p.lambdaEff = lambdaEff;
    p.lambdaT = lambdaT;
    p.Omega = Omega;
    p.S2 = S2;
    return p;
}

bool wallFunctionType(const std::string& t) { return t.find("WallFunction") != std::string::npos; }

}  // namespace

KkLOmega::KkLOmega(const ModelContext& mc, const io::Dictionary& coeffs)
    : EddyViscosity(mc),
      kt_(readModelField(mc, "kt", ktData_)),
      kl_(readModelField(mc, "kl", klData_)),
      omega_(readModelField(mc, "omega", omegaData_)),
      kSum_(mc.U.context(), "k", scalar(0), "zeroGradient") {
    mc.U.context().registry().add(kt_);
    mc.U.context().registry().add(kl_);
    mc.U.context().registry().add(omega_);
    Coeffs& c = c_;
#define VELA_KKL(n) c.n = coeff(coeffs, #n, c.n)
    VELA_KKL(A0);
    VELA_KKL(As);
    VELA_KKL(Av);
    VELA_KKL(Abp);
    VELA_KKL(Anat);
    VELA_KKL(Ats);
    VELA_KKL(CbpCrit);
    VELA_KKL(Cnc);
    VELA_KKL(CnatCrit);
    VELA_KKL(Cint);
    VELA_KKL(CtsCrit);
    VELA_KKL(CrNat);
    VELA_KKL(C11);
    VELA_KKL(C12);
    VELA_KKL(CR);
    VELA_KKL(CalphaTheta);
    VELA_KKL(Css);
    VELA_KKL(CtauL);
    VELA_KKL(Cw1);
    VELA_KKL(Cw2);
    VELA_KKL(Cw3);
    VELA_KKL(CwR);
    VELA_KKL(Clambda);
    VELA_KKL(CmuStd);
    VELA_KKL(Prtheta);
    VELA_KKL(Sigmak);
    VELA_KKL(Sigmaw);
#undef VELA_KKL
    readNutWallFunctions("kkLOmega");
    const auto& patches = mc.U.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        for (const io::FieldData* d : {&ktData_, &klData_, &omegaData_}) {
            if (wallFunctionType(d->patches[i].type))
                throw std::runtime_error("kkLOmega: " + d->name + " boundary condition " + d->patches[i].type +
                                         " is not implemented (kkLOmega is a low-Reynolds model: kt and kl are "
                                         "zero on walls)");
        }
    }
    // Near-wall distances for nut wall functions (OpenFOAM k() = kt + kl).
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres,
                         std::vector<bool>(patches.size(), false), {}, io::foundationDialect());
    const WallDistance wd = caseWallDistance(mc, "kkLOmega");
    yCells_.assign(wd.cells);
    yBoundary_.assign(wd.boundary);
    bound(kt_, c_.kMin);
    bound(kl_, c_.kMin);
    bound(omega_, c_.omegaMin);
}

void KkLOmega::validate() {
    // OpenFOAM keeps the nut of the file (with its boundary conditions).
    updateKSum();
    nutWallFunctions(kSum_);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void KkLOmega::updateKSum() {
    const scalar* a = kt_.internal().data();
    const scalar* b = kl_.internal().data();
    scalar* k = kSum_.internal().data();
    parallel_for(kt_.context().nCells(), VELA_LAMBDA(label c) { k[c] = a[c] + b[c]; });
}

void KkLOmega::storeOldTimes() {
    kt_.storeOldTime();
    kl_.storeOldTime();
    omega_.storeOldTime();
}

void KkLOmega::modelTerms(const fv::volTensorField& gradU, fv::volScalarField& alphaT, fv::volScalarField& nutNew,
                          Array<scalar>& Pkt, Array<scalar>& Pkl, Array<scalar>& R, Array<scalar>& omegaSu,
                          Array<scalar>& omegaSp, Array<scalar>& omegaSuSp, Array<scalar>& omegaWall) const {
    const fv::FvView v = kt_.context().view();
    const Coeffs c = c_;
    const bool of13 = io::foundationDialect();
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* kti = kt_.internal().data();
    const scalar* ktb = kt_.boundary().data();
    const scalar* kli = kl_.internal().data();
    const scalar* klb = kl_.boundary().data();
    const scalar* oi = omega_.internal().data();
    const scalar* ob = omega_.boundary().data();
    const scalar* yc = yCells_.data();
    const scalar* yb = yBoundary_.data();
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    scalar* ai = alphaT.internal().data();
    scalar* ab = alphaT.boundary().data();
    scalar* ni = nutNew.internal().data();
    scalar* nb = nutNew.boundary().data();
    scalar* pkt = Pkt.data();
    scalar* pkl = Pkl.data();
    scalar* r = R.data();
    scalar* su = omegaSu.data();
    scalar* sp = omegaSp.data();
    scalar* susp = omegaSuSp.data();
    scalar* ow = omegaWall.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label i) {
            const scalar kt = kti[i], kl = kli[i], omega = oi[i], y = yc[i];
            const KkPoint p = kkPoint(c, of13, kt, kl, omega, vc ? vc[i] : nu0, y, gi[i]);
            ni[i] = p.nut;
            ai[i] = p.alphaT;
            pkt[i] = p.Pkt;
            pkl[i] = p.Pkl;
            r[i] = p.R;
            su[i] = c.Cw1 * p.Pkt * omega / (kt + c.kMin);
            susp[i] = (scalar(1.0) - c.CwR / (p.fw + c.rootVSmall)) * kl * p.R / (kt + c.kMin);
            sp[i] = c.Cw2 * sqr(p.fw) * omega;
            const scalar x = p.lambdaEff / (p.lambdaT + c.rootVSmall);
            const scalar fOmega = scalar(1) - std::exp(scalar(-0.41) * sqr(sqr(x)));
            ow[i] = c.Cw3 * fOmega * p.alphaT * sqr(p.fw) * std::sqrt(kt) / (y * (y * y));
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                nb[b] = 0;
                ab[b] = 0;
                return;
            }
            const KkPoint p = kkPoint(c, of13, ktb[b], klb[b], ob[b], vf ? vf[b] : nu0, yb[b], gb[b]);
            nb[b] = p.nut;
            ab[b] = p.alphaT;
        });
}

fv::volScalarField KkLOmega::alphaDiffusivity(const std::string& name, const fv::volScalarField& alphaT,
                                              scalar sigma) const {
    fv::volScalarField D(nut_.context(), name, fv::volScalarField::Unset{}, "calculated");
    const scalar nu = nu_, rs = scalar(1) / sigma;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ai = alphaT.internal().data();
    const scalar* ab = alphaT.boundary().data();
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    parallel_for(nut_.internal().size(), VELA_LAMBDA(label c) { di[c] = ai[c] * rs + (vc ? vc[c] : nu); });
    parallel_for(
        nut_.context().view().nActiveBoundaryFaces, VELA_LAMBDA(label b) { db[b] = ab[b] * rs + (vf ? vf[b] : nu); });
    D.updateGhosts();
    return D;
}

void KkLOmega::dissipationD(const fv::volScalarField& k, Array<scalar>& D) const {
    const fv::FvContext& ctx = k.context();
    const fv::FvView v = ctx.view();
    fv::volScalarField sk(ctx, "sqrt(" + k.name() + ")", scalar(0), "calculated");
    const scalar* ki = k.internal().data();
    const scalar* kb = k.boundary().data();
    scalar* si = sk.internal().data();
    scalar* sb = sk.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { si[c] = std::sqrt(ki[c]); });
    parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { sb[b] = std::sqrt(kb[b]); });
    sk.updateGhosts();
    const auto g = fv::fvc::grad(sk, schemes_.grad("grad(" + sk.name() + ")"));
    const Vec3* gi = g.internal().data();
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    scalar* d = D.data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { d[c] = (vc ? vc[c] : nu0) * magSqr(gi[c]); });
}

void KkLOmega::correct(bool finalIter) {
    const fv::FvContext& ctx = kt_.context();
    const label nc = ctx.view().m.nCells;
    const scalar kMin = c_.kMin;

    fv::volScalarField alphaT(ctx, "alphaTEff", scalar(0), "calculated");
    fv::volScalarField nutNew(ctx, "nut", scalar(0), "calculated");
    Array<scalar> Pkt(nc), Pkl(nc), R(nc), su(nc), sp(nc), susp(nc), ow(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        modelTerms(gradU, alphaT, nutNew, Pkt, Pkl, R, su, sp, susp, ow);
    }
    alphaT.updateGhosts();

    // Specific dissipation rate.
    {
        const auto D = alphaDiffusivity("DomegaEff", alphaT, c_.Sigmaw);
        fv::fvScalarMatrix eqn = transportMatrix(omega_, D);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        eqn.addSource(ow, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(omega_, c_.omegaMin);
    }

    // Laminar kinetic energy.
    {
        Array<scalar> Dl(nc);
        dissipationD(kl_, Dl);
        fv::volScalarField nuF(ctx, "nu", scalar(0), "calculated");
        {
            const scalar nu0 = nu_;
            const scalar* vc = nuCells();
            const scalar* vf = nuFaces();
            scalar* fi = nuF.internal().data();
            scalar* fb = nuF.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { fi[c] = vc ? vc[c] : nu0; });
            parallel_for(ctx.view().nActiveBoundaryFaces, VELA_LAMBDA(label b) { fb[b] = vf ? vf[b] : nu0; });
            nuF.updateGhosts();
        }
        const scalar* kli = kl_.internal().data();
        const scalar* r = R.data();
        const scalar* dl = Dl.data();
        scalar* spp = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { spp[c] = r[c] + dl[c] / (kli[c] + kMin); });
        fv::fvScalarMatrix eqn = transportMatrix(kl_, nuF);
        eqn.addSp(sp);
        eqn.addSource(Pkl, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(kl_, kMin);
    }

    // Turbulent kinetic energy.
    {
        Array<scalar> Dt(nc);
        dissipationD(kt_, Dt);
        const scalar* kti = kt_.internal().data();
        const scalar* kli = kl_.internal().data();
        const scalar* oi = omega_.internal().data();
        const scalar* r = R.data();
        const scalar* dt = Dt.data();
        scalar* spp = sp.data();
        scalar* pk = Pkt.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                spp[c] = oi[c] + dt[c] / (kti[c] + kMin);
                pk[c] = pk[c] + r[c] * kli[c];
            });
        const auto D = alphaDiffusivity("DkEff", alphaT, c_.Sigmak);
        fv::fvScalarMatrix eqn = transportMatrix(kt_, D);
        eqn.addSp(sp);
        eqn.addSource(Pkt, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(kt_, kMin);
    }

    // nut = nuts + nutl from the start of the step.
    {
        const fv::FvView v = ctx.view();
        const scalar* si = nutNew.internal().data();
        const scalar* sb = nutNew.boundary().data();
        scalar* ni = nut_.internal().data();
        scalar* nb = nut_.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ni[c] = si[c]; });
        parallel_for(v.nActiveBoundaryFaces, VELA_LAMBDA(label b) { nb[b] = sb[b]; });
    }
    updateKSum();
    nutWallFunctions(kSum_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

std::vector<io::FieldData> KkLOmega::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(kt_, ktData_),
            solvers::toFieldData(kl_, klData_), solvers::toFieldData(omega_, omegaData_)};
}

}  // namespace vela::models
