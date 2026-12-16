// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two miscible liquids (OpenFOAM twoLiquidMixingFoam). Written from the
// published algorithm of OpenFOAM v1912; every field operation runs in
// device kernels.

#include "vela/solvers/two_liquid_mixing.hpp"

#include <chrono>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Value of a plain or dimensioned scalar entry.
scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

}  // namespace

// ============================================================== set-up

TwoLiquidMixingSolver::TwoLiquidMixingSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, DeferSetup{false, true}) {
    if (lts_)
        io::refuse("twoLiquidMixingFoamLTS",
                   "local time stepping (localEuler) in twoLiquidMixingFoam cases is not implemented yet");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("twoLiquidMixingFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                                     " must be Euler in twoLiquidMixingFoam cases");
    }
    if (!fvOptions_->empty())
        io::refuse("twoLiquidMixingFoamFvOptions", "twoLiquidMixingFoam takes no fvOptions (OpenFOAM's has none)");
    readMixing();
    // Only the advective flux: no interface compression.
    noRelativeFlux_ = true;
    initFields();
    correctMixingViscosity();
    startTimeIndex_ = time_->timeIndex();
    createTurbulence();
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

TwoLiquidMixingSolver::~TwoLiquidMixingSolver() = default;

void TwoLiquidMixingSolver::readMixing() {
    log_ << "Reading transportProperties\n\n";
    const std::string file = case_.dir() + "/constant/transportProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(tp, file, {});
    transportDict_ = &tp;
    const auto phases = tp.get<std::vector<std::string>>("phases");
    if (phases.size() != 2) throw std::runtime_error(file + ": phases must name two phases");
    phase1_ = phases[0];
    phase2_ = phases[1];
    const auto readPhase = [&](const std::string& name, scalar& rho, scalar& nu) {
        const io::Dictionary* d = tp.findDict(name);
        if (!d) throw std::runtime_error(file + ": no dictionary for phase " + name);
        std::string model = "Newtonian";
        if (!d->readIfPresent("transportModel", model)) d->readIfPresent("viscosityModel", model);
        if (model == "constant") model = "Newtonian";
        if (model != "Newtonian")
            io::refuse("transportModel", file + ": phase " + name + " transport model " + model +
                                             " is not implemented for twoLiquidMixingFoam (Newtonian only)");
        log_ << "Selecting incompressible transport model " << model << "\n";
        nu = entryValue(*d, "nu");
        rho = entryValue(*d, "rho");
    };
    readPhase(phase1_, rho1_, nu1_);
    readPhase(phase2_, rho2_, nu2_);
    Dab_ = entryValue(tp, "Dab");
    alphatab_ = entryValue(tp, "alphatab");
    readGravity();

    // alphaControls.H: the sub-cycles; MULES reads its limiter controls and
    // the diffusion equation the linear-solver settings of the same
    // dictionary. Nothing else is read (the tutorial's nAlphaCorr is
    // ignored, as by OpenFOAM).
    const std::string alphaName = "alpha." + phase1_;
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    if (const io::Entry* e = ad.findEntry("nAlphaCorr")) e->markUsed();
    nAlphaCorr_ = 1;
    MULESCorr_ = false;
    alphaApplyPrevCorr_ = false;
    mulesControls_ = fv::mules::readControls(ad, false);
}

void TwoLiquidMixingSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
}

// ============================================================== mixture

void TwoLiquidMixingSolver::correctMixture() {
    // Nothing after the alpha equation: twoLiquidMixingFoam forms the
    // viscosity once per time step, before it (correctMixingViscosity).
}

void TwoLiquidMixingSolver::correctMixingViscosity() {
    // nu = (la rho1 nu1 + (1 - la) rho2 nu2)/(la rho1 + (1 - la) rho2),
    // la = alpha1 bounded to [0, 1].
    const scalar r1 = rho1_, r2 = rho2_, n1 = nu1_, n2 = nu2_;
    const auto nuOf = [=] VELA_HD(scalar a) -> scalar {
        const scalar la = minS(maxS(a, scalar(0)), scalar(1));
        return (la * r1 * n1 + (scalar(1) - la) * r2 * n2) / (la * r1 + (scalar(1) - la) * r2);
    };
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    scalar* ni = nu_->internal().data();
    scalar* nb = nu_->boundary().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { ni[c] = nuOf(ai[c]); });
    parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { nb[b] = nuOf(ab[b]); });
    if (ctx_->nGhosts() > 0) nu_->updateGhosts();
}

fv::surfaceScalarField TwoLiquidMixingSolver::pRghFaceForce() const { return IncompressibleSolver::pRghFaceForce(); }

// ============================================================== alpha

void TwoLiquidMixingSolver::solveMixingAlpha() {
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (nAlphaSubCycles_ > 1) {
        // rhoPhi = sum over the sub-cycles of (dt_i/dt) rhoPhi_i.
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        Array<scalar> sum(nf);
        scalar* s = sum.data();
        parallel_for(nf, VELA_LAMBDA(label f) { s[f] = 0; });
        for (label i = 0; i < nAlphaSubCycles_; ++i) {
            if (i > 0) alphaOld_ = alpha1_->internal().clone();
            alphaEqn(dts, true);
            const scalar w = dts / dt;
            const scalar* r = rhoPhi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { s[f] += w * r[f]; });
        }
        rhoPhi_->values() = std::move(sum);
        alphaOld_ = alphaStepOld_.clone();
    } else {
        alphaEqn(dt, true);
    }
    profileMark("alpha equation");
    diffuseAlpha();
    updateRho();
}

void TwoLiquidMixingSolver::diffuseAlpha() {
    // ddt(alpha1) - fvc::ddt(alpha1) - laplacian(Dab + alphatab nut, alpha1)
    // = 0 with the alpha1 solver settings; rhoPhi += flux (rho1 - rho2).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::volScalarField& alpha1 = *alpha1_;
    const std::string aName = alpha1.name();
    fv::volScalarField D(ctx, "Dab", Dab_, "calculated");
    if (const fv::volScalarField* nut = turbulence_->findField("nut")) {
        const scalar d0 = Dab_, at = alphatab_;
        scalar* di = D.internal().data();
        scalar* db = D.boundary().data();
        const scalar* ti = nut->internal().data();
        const scalar* tb = nut->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = d0 + at * ti[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { db[b] = d0 + at * tb[b]; });
        if (ctx.nGhosts() > 0) D.updateGhosts();
    }
    const fv::GradScheme gs = schemes_.grad("grad(" + aName + ")");
    fv::fvScalarMatrix eqn = fv::fvm::laplacian(D, alpha1, schemes_.laplacian("laplacian(Dab," + aName + ")"), gs);
    eqn.negate();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    scalar* Dg = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    const scalar* a0 = (nAlphaSubCycles_ > 1 ? alphaStepOld_ : alphaOld_).data();
    const scalar* a = alpha1.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            Dg[c] += rDt * V;
            S[c] += rDt * a0[c] * V;
            S[c] += V * (rDt * (a[c] - a0[c]));
        });
    logSolve(eqn.solve(linearSolver(aName)));
    {
        const auto fl = eqn.flux();
        scalar* r = rhoPhi_->values().data();
        const scalar* fv = fl.values().data();
        const scalar dr = rho1_ - rho2_;
        parallel_for(nf, VELA_LAMBDA(label f) { r[f] += v.active(f) != 0 ? fv[f] * dr : scalar(0); });
    }
    scalar* oi = alpha2_->internal().data();
    scalar* ob = alpha2_->boundary().data();
    const scalar* ai = alpha1.internal().data();
    const scalar* ab = alpha1.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = scalar(1) - ai[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = scalar(1) - ab[b]; });
    if (ctx.nGhosts() > 0) alpha2_->updateGhosts();
    profileMark("alpha diffusion");
}

// ============================================================== time step

void TwoLiquidMixingSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
    rho0_ = rho_->internal().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // Once per time step, before the PIMPLE loop: the viscosity from the
    // start-of-step fraction, then the fraction's transport and diffusion.
    correctMixingViscosity();
    solveMixingAlpha();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
}

}  // namespace vela::solvers
