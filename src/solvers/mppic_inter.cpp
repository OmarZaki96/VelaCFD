// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// MPPICInterFoam: the algorithm of OpenFOAM v1912's MPPICInterFoam, step by
// step (written from the documented equations, no OpenFOAM code). The VOF
// parts are InterSolver's; the cloud coupling follows DPMSolver.
#include "vela/solvers/mppic_inter.hpp"

#include <chrono>
#include <cstdint>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/lagrangian.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// mu dev2(T(g)), dev2(A) = A - (2/3) tr(A) I.
VELA_HD inline Tensor muDev2T(scalar mu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return mu * t;
}

const char* kCloudName = "kinematicCloud";

}  // namespace

MPPICInterSolver::MPPICInterSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, DeferSetup{true, true}) {
    const fv::FvContext& ctx = *ctx_;
    checkMPPICSupport();
    readProperties();
    initFields();
    startTimeIndex_ = time_->timeIndex();

    // mu = mixture.mu() (the cloud's carrier viscosity).
    muMix_ = std::make_unique<fv::volScalarField>(ctx, "mu", scalar(0), "calculated");
    updateMixtureMu();

    // alphac (READ_IF_PRESENT, zero otherwise; zeroGradient patches), and
    // alphacRho = alphac rho from that value: its old level in the first
    // step.
    alphac_ = std::make_unique<fv::volScalarField>(ctx, "alphac", scalar(0), "zeroGradient");
    if (case_.hasField("alphac", startTimeName_)) {
        alphacRead_ = true;
        const fv::volScalarField f = makeVolField<scalar>(ctx, case_.readField("alphac", startTimeName_));
        alphac_->internal() = f.internal().clone();
        alphac_->correctBoundaryConditions();
    }
    ctx_->registry().add(*alphac_);
    alphacOld_ = alphac_->internal().clone();
    // OpenFOAM's time index continues from <start>/uniform/time (index):
    // the alpha sub-cycles' indices, and so alphac's old level, depend on it.
    {
        const std::string tf = case_.dir() + "/" + startTimeName_ + "/uniform/time";
        if (io::fileExists(tf)) {
            const io::Dictionary td = io::readDictionary(tf, case_.parseOptions());
            stepIndex_ = static_cast<long long>(td.getOrDefault<std::int64_t>("index", 0));
            alphacIndex_ = stepIndex_;
        }
    }
    computeAlphacRho();

    V_.assign(mesh_->hostGeometry().cellVolumes);
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_, false);
    log_ << "Constructing kinematicCloud \n";
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(kCloudName, case_, *trackMesh_, g_, log_, "", true);
    alphacMin_ = scalar(1) - cloud_->alphaMax();
    cloud_->readRestart(case_.dir() + "/" + startTimeName_);
    if (const std::string an = cloud_->alphacName(); !an.empty() && an != alphac_->name())
        io::refuse("alphac", std::string("constant/") + kCloudName + "Properties: drag alphac " + an +
                                 " (this solver's carrier volume fraction is alphac)");
    if (const std::string ia = cloud_->interfaceAlphaName(); !ia.empty() && ia != alpha1_->name())
        io::refuse("interface", std::string("constant/") + kCloudName + "Properties: interface force alpha " + ia +
                                    " (this solver's phase fraction is " + alpha1_->name() + ")");
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &muMix_->internal(), &U_->boundary());
    cloud_->setAlphac(&alphac_->internal());
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu") ||
        cloud_->needsPointValues("gradAlpha")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation on a mesh with wedge patches is not supported yet");
    }
    if (cloud_->implicitPacking())
        cloud_->setImplicitPackingSolver([this](lagrangian::ImplicitPackingData& d) { implicitPacking(d); });

    // alphac from the parcels, the carrier fluxes, the phase model.
    updateAlphac();
    alphacf_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphacf", scalar(0));
    alphaPhic_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhic", scalar(0));
    alphaRhoPhic_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaRhoPhic", scalar(0));
    updateCarrierFluxes();
    turbRho_ = std::make_unique<fv::volScalarField>(ctx, "(alphac*rho)", scalar(0), "calculated");
    turbPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "(rhoPhi|interpolate(rho))", scalar(0));
    prepareTurbulence();
    alphaFlux_ = alphaPhic_.get();
    mulesRho_ = &alphac_->internal();
    mulesRho0_ = &alphacOld_;
    createTurbulence();
    // correctPhi.H: CorrectPhi, then the carrier's continuity errors (with
    // alphac's old level as read).
    correctPhiInitial(false);
    continuityErrorsMPPIC();
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

MPPICInterSolver::~MPPICInterSolver() = default;

void MPPICInterSolver::computeAlphacRho() {
    // alphacRho = alphac rho (cells).
    const label nc = ctx_->nCells();
    alphacRho_ = Array<scalar>(nc);
    scalar* o = alphacRho_.data();
    const scalar* a = alphac_->internal().data();
    const scalar* r = rho_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c] * r[c]; });
}

void MPPICInterSolver::checkMPPICSupport() {
    if (ctx_->nGhosts() > 0 && !parallel::active())
        io::refuse("coupledPatches", "MPPICInterFoam cases with coupled (cyclic, AMI) patches are not supported yet");
    if (lts_) io::refuse("MPPICInterFoamLTS", "local time stepping in MPPICInterFoam cases is not supported yet");
    if (meshDynamic()) io::refuse("dynamicMesh", "MPPICInterFoam runs on a static mesh");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("MPPICInterFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                                " must be Euler in MPPICInterFoam cases (for now)");
    }
    if (!fvOptions_->empty())
        io::refuse("MPPICInterFoamFvOptions", "fvOptions in MPPICInterFoam cases are not supported yet");
    const io::TurbulenceProperties& t = *turbulenceProps_;
    const bool ok = t.simulationType == "laminar" || !t.turbulence ||
                    (t.simulationType == "RAS" && (t.model == "kEpsilon" || t.model == "kOmegaSST"));
    if (!ok)
        io::refuse("MPPICInterFoamTurbulence", t.file + ": " + t.simulationType + " model " + t.model +
                                                   " in MPPICInterFoam cases is not supported yet (laminar, "
                                                   "kEpsilon, kOmegaSST)");
}

// ============================================================== fields

void MPPICInterSolver::updateMixtureMu() {
    // incompressibleTwoPhaseMixture::mu: limited alpha1 rho1 nu1 + (1 -
    // limited alpha1) rho2 nu2.
    const scalar r1 = rho1_, r2 = rho2_, n1 = nu1_, n2 = nu2_;
    for (int part = 0; part < 2; ++part) {
        const label n = part == 0 ? ctx_->nCells() : ctx_->nBoundaryFaces();
        const scalar* a = part == 0 ? alpha1_->internal().data() : alpha1_->boundary().data();
        scalar* o = part == 0 ? muMix_->internal().data() : muMix_->boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar la = minS(maxS(a[i], scalar(0)), scalar(1));
                o[i] = la * r1 * n1 + (scalar(1) - la) * r2 * n2;
            });
    }
}

void MPPICInterSolver::updateAlphac() {
    // alphac = max(1 - theta, alphacMin), zero-gradient patches.
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells(), nb = v.nActiveBoundaryFaces;
    Array<scalar> theta;
    cloud_->theta(V_, theta);
    const scalar* t = theta.data();
    const scalar amin = alphacMin_;
    scalar* ac = alphac_->internal().data();
    scalar* ab = alphac_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = maxS(scalar(1) - t[c], amin); });
    parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = ac[v.m.owner[v.m.nInternalFaces + b]]; });
}

void MPPICInterSolver::updateCarrierFluxes() {
    // alphacf = interpolate(alphac); alphaRhoPhic = alphacf rhoPhi;
    // alphaPhic = alphacf phi.
    const fv::FvView v = ctx_->view();
    const auto af = fv::fvc::interpolate(*alphac_);
    const scalar* a = af.values().data();
    const scalar* rp = rhoPhi_->values().data();
    const scalar* ph = phi_->values().data();
    scalar* o = alphacf_->values().data();
    scalar* arp = alphaRhoPhic_->values().data();
    scalar* ap = alphaPhic_->values().data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            const bool on = v.active(f) != 0;
            o[f] = on ? a[f] : scalar(0);
            arp[f] = on ? a[f] * rp[f] : scalar(0);
            ap[f] = on ? a[f] * ph[f] : scalar(0);
        });
}

void MPPICInterSolver::touchAlphacOld(long long index) {
    // OpenFOAM's GeometricField::storeOldTimes on any access to alphac's old
    // level: once per time index the old level becomes the current value.
    // The alpha sub-cycles run at their own time indices ((N - 1) n + i),
    // so from the second sub-cycle of the first step on, and in every later
    // use of the step, ddt(alphac) is zero (as in OpenFOAM v1912).
    if (alphacIndex_ == index) return;
    // In place: the alpha equation holds alphacOld_'s data pointer.
    const label nc = ctx_->nCells();
    if (alphacOld_.size() != nc) alphacOld_ = Array<scalar>(nc);
    scalar* o = alphacOld_.data();
    const scalar* a = alphac_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c]; });
    alphacIndex_ = index;
}

void MPPICInterSolver::alphaEqnStart(const fv::surfaceScalarField&) {
    // Each alpha equation reads alphac's old level (the predictor's
    // fvc::ddt(alphac) or MULES's rho.oldTime()).
    ++subCycle_;
    const long long n = nAlphaSubCycles_;
    touchAlphacOld(n > 1 ? (stepIndex_ - 1) * n + subCycle_ : stepIndex_);
}

void MPPICInterSolver::prepareTurbulence() {
    touchAlphacOld(stepIndex_);
    // The phase model's alpha rho (alphac rho) and divU flux
    // rhoPhi/interpolate(rho), as they are now.
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    {
        const scalar* ai = alphac_->internal().data();
        const scalar* ab = alphac_->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        scalar* oi = turbRho_->internal().data();
        scalar* ob = turbRho_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ai[c] * ri[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * rb[b]; });
    }
    const auto rf = fv::fvc::interpolate(*rho_);
    const scalar* r = rf.values().data();
    const scalar* rp = rhoPhi_->values().data();
    scalar* o = turbPhi_->values().data();
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? rp[f] / r[f] : scalar(0); });
}

void MPPICInterSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    // fvm::ddt(alphac, rho, psi), Euler.
    const fv::FvView v = ctx_->view();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* a = alphac_->internal().data();
    const scalar* a0 = alphacOld_.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* f0 = psi.nOldTimes() > 0 ? psi.oldTime().data() : psi.internal().data();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            D[c] += rDt * a[c] * r[c] * v.m.V[c];
            S[c] += rDt * a0[c] * r0[c] * f0[c] * v.m.V[c];
        });
}

void MPPICInterSolver::implicitPacking(lagrangian::ImplicitPackingData& d) {
    mppicImplicitPacking(d, *rho_, kCloudName);
}

void MPPICInterSolver::updatePointValues() {
    if (!pointInterp_) {
        if (cloud_->interfaceAlphaName().empty()) return;
    }
    const fv::FvContext& ctx = *ctx_;
    if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
    if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
    if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(muMix_->internal(), muMix_->boundary(), muP_);
    if (!cloud_->interfaceAlphaName().empty()) {
        // InterfaceForce::cacheFields: gradAlpha = grad(alpha (1 - alpha)).
        const std::string an = alpha1_->name();
        const std::string xn = "(" + an + "*(1-" + an + "))";
        fv::volScalarField X(ctx, xn, scalar(0), "calculated");
        {
            const scalar* ai = alpha1_->internal().data();
            const scalar* ab = alpha1_->boundary().data();
            scalar* xi = X.internal().data();
            scalar* xb = X.boundary().data();
            parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { xi[c] = ai[c] * (scalar(1) - ai[c]); });
            parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { xb[b] = ab[b] * (scalar(1) - ab[b]); });
        }
        const auto g = fv::fvc::grad(X, schemes_.grad("grad(" + xn + ")"));
        gradAlphaC_ = g.internal().clone();
        if (cloud_->needsPointValues("gradAlpha")) pointInterp_->interpolate(g.internal(), g.boundary(), gradAlphaP_);
        cloud_->setInterfaceGradient(&gradAlphaC_, cloud_->needsPointValues("gradAlpha") ? &gradAlphaP_ : nullptr);
    }
    cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr, muP_.size() ? &muP_ : nullptr);
}

void MPPICInterSolver::cloudSources() {
    // cloud.SU(U) (semi-implicit): UTrans/Vdt - Sp(UCoeff/Vdt, U) +
    // UCoeff/Vdt U with Vdt = V deltaT; the diagonal stays in the momentum
    // equation, the source becomes cloudVolSUSu = -source/V.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    if (!cloudVolSUSu_)
        cloudVolSUSu_ = std::make_unique<fv::volVectorField>(ctx, "cloudVolSUSu", Vec3{}, "zeroGradient");
    cloudDiag_.resize(nc);
    scalar* cd = cloudDiag_.data();
    Vec3* su = cloudVolSUSu_->internal().data();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const FvMeshView m = ctx.mesh().view();
    const bool coupled = cloud_->coupled() && cloud_->UTrans().size() == nc;
    if (!coupled) {
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                cd[c] = 0;
                su[c] = Vec3{};
            });
    } else {
        const Vec3* ut = cloud_->UTrans().data();
        const scalar* uc = cloud_->UCoeff().data();
        const Vec3* U = U_->internal().data();
        if (cloud_->semiImplicitU()) {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = m.V[c];
                    const scalar Vdt = V * dt;
                    const Vec3 a = ut[c] / Vdt;
                    const scalar b = uc[c] / Vdt;
                    const Vec3 s = -(V * a) - V * (b * U[c]);
                    su[c] = (-s) / V;
                    cd[c] = -(V * b);
                });
        } else {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const Vec3 s = -(ut[c] / dt);
                    su[c] = (-s) / m.V[c];
                    cd[c] = 0;
                });
        }
    }
    cloudVolSUSu_->correctBoundaryConditions();
}

// ============================================================== momentum

std::unique_ptr<fv::fvVectorMatrix> MPPICInterSolver::assembleMomentum(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = v.nActiveBoundaryFaces;
    fv::volVectorField& U = *U_;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // fvm::ddt(alphacRho, U), Euler.
    Array<scalar> rDtRho(nc);
    {
        const scalar* r = alphacRho_.data();
        scalar* o = rDtRho.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * r[c]; });
    }
    auto M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::Sp(rDtRho, U));
    {
        Vec3* S = M->source().data();
        const scalar* r0 = alphacRhoOld_.data();
        const Vec3* u0 = U.oldTime().data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] = rDt * r0[c] * u0[c] * v.m.V[c]; });
    }
    {
        // - fvm::Sp(fvc::ddt(rho) + fvc::div(rhoPhi), U)
        const auto divRhoPhi = fv::fvc::div(*rhoPhi_);
        scalar* D = M->ldu().diag().data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* dv = divRhoPhi.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] -= v.m.V[c] * (rDt * (r[c] - r0[c]) + dv[c]); });
    }
    const fv::DivScheme ds = schemes_.div("div(rhoPhi," + U.name() + ")");
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    {
        const fv::fvc::GradReuse reuse({&U});
        *M += fv::fvm::div(*rhoPhi_, U, ds, dg);
        // divDevRhoReff of the phase model:
        // - div(((alphac rho) nuEff) dev2(T(grad(U)))) - laplacian((alphac rho) nuEff, U)
        const std::string gName = "((alphac*rho)*nuEff)";
        fv::volScalarField gamma(ctx, gName, scalar(0), "calculated");
        {
            const fv::volScalarField* nut = turbulence_->findField("nut");
            const scalar* ti = nut ? nut->internal().data() : nullptr;
            const scalar* tb = nut ? nut->boundary().data() : nullptr;
            const scalar* ai = alphac_->internal().data();
            const scalar* ab = alphac_->boundary().data();
            const scalar* ri = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const scalar* ni = nu_->internal().data();
            const scalar* nbv = nu_->boundary().data();
            scalar* gi = gamma.internal().data();
            scalar* gb = gamma.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { gi[c] = ai[c] * ri[c] * ((ti ? ti[c] : scalar(0)) + ni[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { gb[b] = ab[b] * rb[b] * ((tb ? tb[b] : scalar(0)) + nbv[b]); });
        }
        const auto gradUp = fv::fvc::gradShared(U, gs);
        const fv::volTensorField& gradU = *gradUp;
        fv::volTensorField tau(ctx, "(" + gName + "*dev2(T(grad(" + U.name() + "))))", fv::volTensorField::Unset{},
                               "calculated");
        {
            const scalar* gi = gamma.internal().data();
            const scalar* gb = gamma.boundary().data();
            const Tensor* gri = gradU.internal().data();
            const Tensor* grb = gradU.boundary().data();
            Tensor* ti = tau.internal().data();
            Tensor* tb = tau.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = muDev2T(gi[c], gri[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = muDev2T(gb[b], grb[b]); });
        }
        (void)schemes_.div("div(" + tau.name() + ")");
        const auto divTau = fv::fvc::div(tau);
        fv::fvVectorMatrix L =
            -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gName + "," + U.name() + ")"), gs);
        L.addSource(divTau.internal(), 1);
        *M += L;
    }
    // == cloudSU (its source moved to cloudVolSUSu): diag -= cloud diag.
    {
        scalar* D = M->ldu().diag().data();
        const scalar* cd = cloudDiag_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] -= cd[c]; });
    }
    const double relax = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), finalIter);
    if (relax > 0) M->relax(static_cast<scalar>(relax));

    // rAUc, rAUcf, phicForces = interpolate(rAUc cloudVolSUSu) & Sf.
    rAUc_ = std::make_unique<fv::volScalarField>(ctx, "rAUc", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = M->A();
        const scalar* pa = A.data();
        scalar* r = rAUc_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAUc_->correctBoundaryConditions();
    }
    rAUcf_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(*rAUc_));
    {
        fv::volVectorField F(ctx, "(rAUc*cloudVolSUSu)", Vec3{}, "calculated");
        const scalar* ri = rAUc_->internal().data();
        const scalar* rb = rAUc_->boundary().data();
        const Vec3* si = cloudVolSUSu_->internal().data();
        const Vec3* sb = cloudVolSUSu_->boundary().data();
        Vec3* fi = F.internal().data();
        Vec3* fb = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { fi[c] = ri[c] * si[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { fb[b] = rb[b] * sb[b]; });
        phicForces_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(F));
        scalar* pf = phicForces_->values().data();
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) pf[f] = 0;
            });
    }
    return M;
}

// ============================================================== pressure

void MPPICInterSolver::correctPressureMPPIC(fv::fvVectorMatrix& UEqn, bool finalInner, label nNonOrth) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const fv::volScalarField& rAUc = *rAUc_;
    const fv::surfaceScalarField& rAUcf = *rAUcf_;
    const fv::surfaceScalarField& alphacf = *alphacf_;
    const fv::surfaceScalarField& phicForces = *phicForces_;
    touchAlphacOld(stepIndex_);

    // HbyA = constrainHbyA(rAUc H, U, p_rgh).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAUc.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty()) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // phiHbyA = flux(HbyA) + alphacf interpolate(rho rAUc) ddtCorr(U, phi).
    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    {
        fv::volScalarField rhoRAU(ctx, "(rho*rAUc)", scalar(0), "calculated");
        {
            scalar* oi = rhoRAU.internal().data();
            scalar* ob = rhoRAU.boundary().data();
            const scalar* ri = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const scalar* ai = rAUc.internal().data();
            const scalar* ab = rAUc.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = ri[i] * ai[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * ab[i]; });
        }
        const auto rhoRAUf = fv::fvc::interpolate(rhoRAU);
        Array<scalar> fixMask(nb);
        scalar* fm = fixMask.data();
        parallel_for(nb, VELA_LAMBDA(label b) { fm[b] = 1; });
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.fixesValue()) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { fm[b0 + k] = 0; });
        }
        const Vec3* uo = U.oldTime().data();
        const Vec3* uob = UoldB_.data();
        const scalar* po = phiOld_.data();
        const scalar* af = alphacf.values().data();
        const scalar* rf = rhoRAUf.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    ph[f] = 0;
                    return;
                }
                const Vec3 Sf = v.m.Sf[f];
                Vec3 u0f;
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    u0f = w * (uo[v.m.owner[f]] - uo[v.m.neighbour[f]]) + uo[v.m.neighbour[f]];
                } else {
                    u0f = uob[f - v.m.nInternalFaces];
                }
                const scalar phiCorr = po[f] - dot(Sf, u0f);
                scalar coeff = scalar(1) - minS(absS(phiCorr) / (absS(po[f]) + kSmall), scalar(1));
                if (f >= v.m.nInternalFaces) coeff *= fm[f - v.m.nInternalFaces];
                ph[f] += (af[f] * rf[f]) * (coeff * (rDt * phiCorr));
            });
    }
    if (p.needReference()) adjustPhi(phiHbyA);

    // phig = phicForces + (interpolate(sigmaK) snGrad(alpha1) - ghf
    // snGrad(rho)) rAUcf |Sf|; phiHbyA += phig.
    fv::surfaceScalarField phig = pRghFaceForce();
    {
        scalar* pg = phig.values().data();
        scalar* ph = phiHbyA.values().data();
        const scalar* pc = phicForces.values().data();
        const scalar* ra = rAUcf.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    pg[f] = 0;
                    return;
                }
                pg[f] = pc[f] + pg[f] * ra[f] * v.m.magSf[f];
                ph[f] += pg[f];
            });
    }

    // constrainPressure(p_rgh, U, phiHbyA, rAUcf).
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || mp->type() != "fixedFluxPressure" || mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyA.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* ra = rAUcf.values().data();
        scalar* g = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                g[k] = (ph[f] - dot(v.m.Sf[f], ub[b0 + k])) / (v.m.magSf[f] * ra[f]);
            });
    }
    correctBoundaryKeepingFixedFluxValues(p);

    // laplacian(alphacf rAUcf, p_rgh) == ddt(alphac) + div(alphacf phiHbyA)
    fv::surfaceScalarField Dp(ctx, "Dp", scalar(0));
    fv::surfaceScalarField aPhiHbyA(ctx, "(alphacf*phiHbyA)", scalar(0));
    {
        const scalar* af = alphacf.values().data();
        const scalar* rf = rAUcf.values().data();
        const scalar* ph = phiHbyA.values().data();
        scalar* gf = Dp.values().data();
        scalar* ap = aPhiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                gf[f] = af[f] * rf[f];
                ap[f] = af[f] * ph[f];
            });
    }
    Array<scalar> rhs(nc);
    {
        const auto divA = fv::fvc::div(aPhiHbyA);
        const scalar* d = divA.internal().data();
        const scalar* a = alphac_->internal().data();
        const scalar* a0 = alphacOld_.data();
        scalar* o = rhs.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * (a[c] - a0[c]) + d[c]; });
    }
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(Dp," + pName + ")");
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(Dp, p, lapS, gradP) == rhs;
        if (p.needReference()) {
            const scalar ref = cellValue(p, pRefCell_);
            if (pRefCell_ >= 0) pEqn.setReference(pRefCell_, ref);
        }
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner && finalNonOrth ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;
        const auto fl = pEqn.flux();
        // phi = phiHbyA - flux/alphacf
        {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            const scalar* af = alphacf.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] - b[f] / af[f] : scalar(0); });
        }
        // U = HbyA + rAUc reconstruct((phig - flux/alphacf)/rAUcf)
        fv::surfaceScalarField q(ctx, "q", scalar(0));
        {
            const scalar* pg = phig.values().data();
            const scalar* b = fl.values().data();
            const scalar* af = alphacf.values().data();
            const scalar* rf = rAUcf.values().data();
            scalar* qo = q.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) != 0 ? (pg[f] - b[f] / af[f]) / rf[f] : scalar(0); });
        }
        const auto rec = fv::fvc::reconstruct(q);
        {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAUc.internal().data();
            const Vec3* rc = rec.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + r[c] * rc[c]; });
        }
        U.correctBoundaryConditions();
    }
    continuityErrorsMPPIC();
    updateStaticPressure(true);
}

void MPPICInterSolver::continuityErrorsMPPIC() {
    // contErr = ddt(alphac) + div(alphacf phi), volume-weighted averages.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    fv::surfaceScalarField aPhi(ctx, "(alphacf*phi)", scalar(0));
    {
        const scalar* af = alphacf_->values().data();
        const scalar* ph = phi_->values().data();
        scalar* o = aPhi.values().data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { o[f] = af[f] * ph[f]; });
    }
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const auto divA = fv::fvc::div(aPhi);
    const scalar* d = divA.internal().data();
    const scalar* a = alphac_->internal().data();
    const scalar* a0 = alphacOld_.data();
    const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
        nc, VELA_LAMBDA(label c) {
            const scalar e = rDt * (a[c] - a0[c]) + d[c];
            SumsMaxes<3> t;
            t.v[0] = v.m.V[c];
            t.v[1] = v.m.V[c] * absS(e);
            t.v[2] = v.m.V[c] * e;
            return t;
        });
    scalar sums[3] = {r.v[0], r.v[1], r.v[2]};
    parallel::sum(sums, 3);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar sl = dt * (sums[1] / sums[0]), gl = dt * (sums[2] / sums[0]);
    cumulativeContErr_ += gl;
    log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
         << ", cumulative = " << num(cumulativeContErr_) << "\n";
}

// ============================================================== time step

void MPPICInterSolver::step() {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    clearSolverRecords();
    storeOldTimes();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
    rho0_ = rho_->internal().clone();
    ++stepIndex_;
    touchAlphacOld(stepIndex_);
    alphacRhoOld_ = std::move(alphacRho_);

    log_ << "Evolving " << cloud_->name() << "\n";
    updatePointValues();
    setCloudForceFields(*U_, schemes_, case_, *cloud_, *trackMesh_);
    cloud_->evolve(time_->value(), time_->deltaT(), -1, time_->writeTime());
    profileMark("cloud");
    updateAlphac();
    {
        // weightedAverage(V), min and max of alphac (its patches copy the
        // cell values).
        const scalar* a = alphac_->internal().data();
        const scalar big = std::numeric_limits<scalar>::max();
        const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<2> e;
                e.v[0] = a[c] * v.m.V[c];
                e.v[1] = v.m.V[c];
                e.v[2] = a[c];
                e.v[3] = -a[c];
                return e;
            });
        log_ << "Continous phase-1 volume fraction = " << num(q.v[0] / q.v[1])
             << "  Min(alphac) = " << num(nc > 0 ? -q.v[3] : big) << "  Max(alphac) = " << num(q.v[2]) << "\n";
    }
    updateCarrierFluxes();
    computeAlphacRho();
    cloudSources();

    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const label nNonOrth = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const bool predictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        subCycle_ = 0;
        solveAlpha(final);
        updateMixtureMu();
        correctMixture();
        auto UEqn = assembleMomentum(final);
        if (predictor) {
            // solve(UEqn == reconstruct(phicForces/rAUcf + (faceForce -
            // snGrad(p_rgh)) |Sf|))
            const auto snP = fv::fvc::snGrad(*p_, schemes_.snGrad("snGrad(" + p_->name() + ")"),
                                             schemes_.grad("grad(" + p_->name() + ")"));
            fv::surfaceScalarField fl = pRghFaceForce();
            {
                scalar* o = fl.values().data();
                const scalar* a = phicForces_->values().data();
                const scalar* r = rAUcf_->values().data();
                const scalar* b = snP.values().data();
                parallel_for(
                    v.m.nFaces, VELA_LAMBDA(label f) {
                        o[f] = v.active(f) != 0 ? a[f] / r[f] + (o[f] - b[f]) * v.m.magSf[f] : scalar(0);
                    });
            }
            const auto rhs = fv::fvc::reconstruct(fl);
            profileMark("momentum assembly");
            logSolve(UEqn->solve(linearSolver(final ? U_->name() + "Final" : U_->name()), rhs.internal()));
            profileMark("momentum solve");
        }
        for (label corr = 1; corr <= nCorr; ++corr) {
            correctPressureMPPIC(*UEqn, final && corr == nCorr, nNonOrth);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            prepareTurbulence();
            turbulence_->correctViscosity();
            turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
}

// ============================================================== output

const fv::volScalarField* MPPICInterSolver::findExtraScalarField(const std::string& name) const {
    if (alphac_ && name == alphac_->name()) return alphac_.get();
    if (muMix_ && name == muMix_->name()) return muMix_.get();
    return InterSolver::findExtraScalarField(name);
}

void MPPICInterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    InterSolver::extraWriteData(data);
    data.push_back(toFieldData(*alphac_, dimensions(0, 0, 0)));
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
}

void MPPICInterSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

}  // namespace vela::solvers
