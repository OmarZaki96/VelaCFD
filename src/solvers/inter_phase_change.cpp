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

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar limit01(scalar a) { return minS(maxS(a, scalar(0)), scalar(1)); }

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or
// "x x [dims] 1;".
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

// The cavitation model's constants, by value for device lambdas.
struct Rates {
    int model;
    scalar rho1, rho2, pSat, Cc, Cv, mc, mv, n, alphaNuc;

    // SchnerrSauer: pCoeff(p) for the limited alpha1.
    VELA_HD scalar pCoeff(scalar la, scalar p) const {
        const scalar pi = scalar(3.14159265358979323846);
        const scalar rho = la * rho1 + (scalar(1) - la) * rho2;
        const scalar rRb =
            std::pow(((scalar(4) * pi * n) / scalar(3)) * la / ((scalar(1) + alphaNuc) - la), scalar(1) / scalar(3));
        const scalar c = (scalar(3) * rho1 * rho2) * std::sqrt(scalar(2) / (scalar(3) * rho1));
        return c * rRb / (rho * std::sqrt(absS(p - pSat) + scalar(0.01) * pSat));
    }
    // mDotAlphal: condensation and vaporisation coefficients.
    VELA_HD void mDotAlphal(scalar a, scalar p, scalar& c, scalar& v) const {
        const scalar la = limit01(a);
        const scalar dp = p - pSat;
        if (model == 0) {  // Kunz
            c = mc * (la * la) * maxS(dp, scalar(0)) / maxS(dp, scalar(0.01) * pSat);
            v = mv * minS(dp, scalar(0));
        } else if (model == 1) {  // Merkle
            c = mc * maxS(dp, scalar(0));
            v = mv * minS(dp, scalar(0));
        } else {  // SchnerrSauer
            const scalar pc = pCoeff(la, p);
            c = Cc * la * pc * maxS(dp, scalar(0));
            v = Cv * ((scalar(1) + alphaNuc) - la) * pc * minS(dp, scalar(0));
        }
    }
    // mDotP.
    VELA_HD void mDotP(scalar a, scalar p, scalar& c, scalar& v) const {
        const scalar la = limit01(a);
        const scalar dp = p - pSat;
        const scalar pos0 = dp >= 0 ? scalar(1) : scalar(0);
        const scalar neg = dp < 0 ? scalar(1) : scalar(0);
        if (model == 0) {
            c = mc * (la * la) * (scalar(1) - la) * pos0 / maxS(dp, scalar(0.01) * pSat);
            v = (-mv) * la * neg;
        } else if (model == 1) {
            c = mc * (scalar(1) - la) * pos0;
            v = (-mv) * la * neg;
        } else {
            const scalar ap = la * pCoeff(la, p);
            c = Cc * (scalar(1) - la) * pos0 * ap;
            v = (-Cv) * ((scalar(1) + alphaNuc) - la) * neg * ap;
        }
    }
};

}  // namespace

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
    const io::Dictionary& d = *transportDict_;
    const std::string file = case_.dir() + "/constant/transportProperties";
    const std::string type = d.get<std::string>("phaseChangeTwoPhaseMixture");
    if (type == "Kunz") {
        model_ = Model::Kunz;
    } else if (type == "Merkle") {
        model_ = Model::Merkle;
    } else if (type == "SchnerrSauer") {
        model_ = Model::SchnerrSauer;
    } else {
        io::refuse("phaseChangeTwoPhaseMixture",
                   file + ": phase change model " + type + " is not implemented (Kunz, Merkle, SchnerrSauer)");
    }
    log_ << "Selecting phaseChange model " << type << "\n";
    pSat_ = entryValue(d, "pSat");
    // optionalSubDict(type + "Coeffs"). The other models' coefficient
    // dictionaries are ignored, as OpenFOAM does.
    for (const char* m : {"Kunz", "Merkle", "SchnerrSauer"}) {
        if (const io::Dictionary* o = d.findDict(std::string(m) + "Coeffs"))
            for (const io::Entry* e : o->entries()) e->markUsed();
    }
    const io::Dictionary* cd = d.findDict(type + "Coeffs");
    const io::Dictionary& c = cd ? *cd : d;
    Cc_ = entryValue(c, "Cc");
    Cv_ = entryValue(c, "Cv");
    if (model_ == Model::SchnerrSauer) {
        n_ = entryValue(c, "n");
        dNuc_ = entryValue(c, "dNuc");
    } else {
        const scalar UInf = entryValue(c, "UInf"), tInf = entryValue(c, "tInf");
        if (model_ == Model::Kunz) {
            mcCoeff_ = Cc_ * rho2_ / tInf;
            mvCoeff_ = Cv_ * rho2_ / (scalar(0.5) * rho1_ * (UInf * UInf) * tInf);
        } else {
            mcCoeff_ = Cc_ / (scalar(0.5) * (UInf * UInf) * tInf);
            mvCoeff_ = Cv_ * rho1_ / (scalar(0.5) * (UInf * UInf) * tInf * rho2_);
        }
    }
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

namespace {
Rates makeRates(int model, scalar rho1, scalar rho2, scalar pSat, scalar Cc, scalar Cv, scalar mc, scalar mv, scalar n,
                scalar dNuc) {
    const scalar pi = scalar(3.14159265358979323846);
    const scalar Vnuc = n * pi * (dNuc * dNuc * dNuc) / scalar(6);
    return Rates{model, rho1, rho2, pSat, Cc, Cv, mc, mv, n, Vnuc / (scalar(1) + Vnuc)};
}
}  // namespace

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
