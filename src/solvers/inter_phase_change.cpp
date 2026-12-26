// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cavitating two-phase flow (vela/solvers/inter_phase_change.hpp), OpenFOAM
// interPhaseChangeFoam on a static mesh. The term order follows OpenFOAM's
// expressions so that the round-off of the two codes stays comparable.
#include "vela/solvers/inter_phase_change.hpp"

#include <chrono>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "phase_change_rates.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

using namespace phase_change;

// ============================================================== set-up

namespace {
// The case runs interPhaseChangeDyMFoam (system/controlDict application).
bool dyMApplication(const std::string& caseDir) {
    const std::string f = caseDir + "/system/controlDict";
    if (!io::fileExists(f)) return false;
    const io::Dictionary cd = io::readDictionary(f);
    return cd.getOrDefault<std::string>("application", "") == "interPhaseChangeDyMFoam";
}
}  // namespace

InterPhaseChangeSolver::InterPhaseChangeSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, [&] {
          DeferSetup d;
          // interPhaseChangeDyMFoam: interPhaseChangeFoam on a dynamicFvMesh
          // (interPhaseChangeFoam itself reads no dynamicMeshDict).
          d.movingMesh = dyMApplication(caseDir);
          return d;
      }()) {
    if (lts_)
        io::refuse("interPhaseChangeFoamLTS",
                   "local time stepping (localEuler) is not available in interPhaseChangeFoam cases");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("interPhaseChangeFoamDdt",
                       case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                           " must be Euler in interPhaseChangeFoam cases (CrankNicolson is not implemented yet)");
    }
    if (!fvOptions_->empty())
        io::refuse("interPhaseChangeFoamFvOptions",
                   "fvOptions in interPhaseChangeFoam cases are not implemented yet (interPhaseChangeFoam applies "
                   "only their velocity corrections)");
    readProperties();
    readPhaseChange();
    // interPhaseChangeFoam's alpha equation: no previous-corrector
    // compression flux and no shear compression.
    alphaApplyPrevCorr_ = false;
    scAlpha_ = 0;
    alphaSourceForm_ = AlphaSourceForm::phaseChange;
    zeroBoundaryPhic_ = false;
    alphaCourantControl_ = false;
    initFields();
    mixtureEnabled_ = false;
    momentumSp_ = &contErr_;
    startTimeIndex_ = time_->timeIndex();
    createTurbulence();
    // interPhaseChangeDyMFoam: no initCorrectPhi.H; rAU (1 until the first
    // pressure corrector) and Uf.
    if (meshDynamic()) setupCorrectPhiAndMotion(false);
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

InterPhaseChangeSolver::~InterPhaseChangeSolver() = default;

void InterPhaseChangeSolver::readPhaseChange() {
    const Params pc = readParams(*transportDict_, case_.dir() + "/constant/transportProperties", rho1_, rho2_, log_);
    model_ = static_cast<Model>(pc.model);
    pSat_ = pc.pSat;
    Cc_ = pc.Cc;
    Cv_ = pc.Cv;
    mcCoeff_ = pc.mc;
    mvCoeff_ = pc.mv;
    n_ = pc.n;
    dNuc_ = pc.dNuc;
}

void InterPhaseChangeSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
}

// ============================================================== mixture

void InterPhaseChangeSolver::correctMixture() {
    if (mixtureEnabled_) InterSolver::correctMixture();
}

// ============================================================== phase change

void InterPhaseChangeSolver::vDotAlphal(Array<scalar>& c, Array<scalar>& v) const {
    const label nc = ctx_->nCells();
    const Rates r = makeRates(static_cast<int>(model_), rho1_, rho2_, pSat_, Cc_, Cv_, mcCoeff_, mvCoeff_, n_, dNuc_);
    c = Array<scalar>(nc);
    v = Array<scalar>(nc);
    scalar* co = c.data();
    scalar* vo = v.data();
    const scalar* a = alpha1_->internal().data();
    const scalar* p = pStatic_->internal().data();
    const scalar r1 = scalar(1) / rho1_, d12 = scalar(1) / rho1_ - scalar(1) / rho2_;
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            scalar mc, mv;
            r.mDotAlphal(a[i], p[i], mc, mv);
            // alphalCoeff = 1/rho1 - alpha1 (1/rho1 - 1/rho2)
            const scalar k = r1 - a[i] * d12;
            co[i] = k * mc;
            vo[i] = k * mv;
        });
}

void InterPhaseChangeSolver::vDotP(Array<scalar>& c, Array<scalar>& v) const {
    const label nc = ctx_->nCells();
    const Rates r = makeRates(static_cast<int>(model_), rho1_, rho2_, pSat_, Cc_, Cv_, mcCoeff_, mvCoeff_, n_, dNuc_);
    c = Array<scalar>(nc);
    v = Array<scalar>(nc);
    scalar* co = c.data();
    scalar* vo = v.data();
    const scalar* a = alpha1_->internal().data();
    const scalar* p = pStatic_->internal().data();
    const scalar k = scalar(1) / rho1_ - scalar(1) / rho2_;
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            scalar mc, mv;
            r.mDotP(a[i], p[i], mc, mv);
            co[i] = k * mc;
            vo[i] = k * mv;
        });
}

void InterPhaseChangeSolver::alphaEqnStart(const fv::surfaceScalarField& /*phiCN*/) {
    // alphaEqnSubCycle.H: divU = div(phi); alphaEqn.H: the rates from
    // alpha1 and p as they stand, for the predictor and all correctors.
    const auto d = fv::fvc::div(*phi_);
    divU_ = d.internal().clone();
    Array<scalar> c, v;
    vDotAlphal(c, v);
    const label nc = ctx_->nCells();
    SpAlpha_ = Array<scalar>(nc);
    scalar* sp = SpAlpha_.data();
    const scalar* cc = c.data();
    const scalar* vv = v.data();
    parallel_for(nc, VELA_LAMBDA(label i) { sp[i] = vv[i] - cc[i]; });
    SuAlpha_ = std::move(c);
}

bool InterPhaseChangeSolver::alphaSources(const fv::surfaceScalarField& /*phiCN*/, Array<scalar>& Sp, Array<scalar>& Su,
                                          Array<scalar>& divU) {
    Sp = SpAlpha_.clone();
    Su = SuAlpha_.clone();
    divU = divU_.clone();
    return true;
}

void InterPhaseChangeSolver::addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) {
    // - (vDotvP - vDotcP)(pSat - rho gh) + fvm::Sp(vDotvP - vDotcP, p_rgh)
    // on OpenFOAM's div(phiHbyA) - laplacian(rAUf, p_rgh); this matrix is
    // its negative.
    const label nc = ctx_->nCells();
    if (firstNonOrth) {
        Array<scalar> c, v;
        vDotP(c, v);
        pDiag_ = Array<scalar>(nc);
        pSrc_ = Array<scalar>(nc);
        scalar* dg = pDiag_.data();
        scalar* sr = pSrc_.data();
        const scalar* cc = c.data();
        const scalar* vv = v.data();
        const scalar* r = rho_->internal().data();
        const scalar* g = gh_->internal().data();
        const scalar ps = pSat_;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                dg[i] = vv[i] - cc[i];
                sr[i] = dg[i] * (ps - r[i] * g[i]);
            });
    }
    const fv::FvView v = ctx_->view();
    scalar* D = pEqn.ldu().diag().data();
    scalar* S = pEqn.source().data();
    const scalar* dg = pDiag_.data();
    const scalar* sr = pSrc_.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar V = v.m.V[i];
            S[i] -= V * sr[i];
            D[i] -= V * dg[i];
        });
}

void InterPhaseChangeSolver::continuityError() {
    // fvc::ddt(rho) + fvc::div(rhoPhi), rho's old level from the start of
    // the time step.
    const label nc = ctx_->nCells();
    const auto dv = fv::fvc::div(*rhoPhi_);
    contErr_ = Array<scalar>(nc);
    scalar* o = contErr_.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* d = dv.internal().data();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    parallel_for(nc, VELA_LAMBDA(label i) { o[i] = rDt * (r[i] - r0[i]) + d[i]; });
}

// ============================================================== time step

void InterPhaseChangeSolver::step() {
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
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    const bool correctPhi = meshMoving() && d->getOrDefault<bool>("correctPhi", true);
    const bool moveMeshOuter = meshMoving() && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (meshMoving()) {
        d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
        // divU = div(absolute phi) on the mesh at the start of the step,
        // for CorrectPhi after the motion.
        if (correctPhi) {
            fv::surfaceScalarField absPhi(*ctx_, "phiAbs");
            absPhi.values() = phi_->values().clone();
            makeRelative(absPhi, -1);
            correctPhiDivUOwned_ = fv::fvc::div(absPhi).internal().clone();
            correctPhiDivU_ = &correctPhiDivUOwned_;
        }
    }
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            // mesh.update(); gh and ghf on the moved mesh; with correctPhi
            // the corrected flux of Uf made relative (no mixture update).
            moveMesh(correctPhi, final);
            makeGh(false);
            profileMark("mesh motion");
        }
        storePrevIter();
        // mixture->correct() is a no-op: the v1912 cavitation models
        // override it with an empty body, so the mixture viscosity keeps
        // its start-up value (incompressibleTwoPhaseMixture's calcNu runs
        // only in the constructor).
        solveAlpha(final);
        correctInterface();
        continuityError();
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
