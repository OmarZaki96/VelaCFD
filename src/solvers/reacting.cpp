// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/solvers/reacting.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

ReactingSolver::ReactingSolver(const std::string& caseDir, std::ostream& log, bool rhoThermo, bool fire,
                               bool buoyant)
    : CompressibleSolver(caseDir, log, "PIMPLE", fire || buoyant, "", fire) {
    const char* app = fire      ? "fireFoam"
                      : buoyant ? "reactingParcelFoam"
                      : rhoThermo ? "rhoReactingFoam"
                                  : "reactingFoam";
    if (!thermo_->multiComponent())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " needs a multi-component mixture (multiComponentMixture or reactingMixture)");
    if (!rhoThermo && !thermo_->psiThermo())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " uses hePsiThermo" + (fire ? std::string() : " (heRhoThermo: rhoReactingFoam)"));
    if (rhoThermo && thermo_->psiThermo())
        io::refuse("thermophysicalProperties", std::string(app) + " uses heRhoThermo" +
                                                   (buoyant ? std::string() : " (hePsiThermo: reactingFoam)"));
    setupSpecies(rhoThermo, fire);
    if (fire) {
        // fireFoam: the combustion model, transport and pressure corrector
        // are FireSolver's.
        alphaEffDiffusion_ = true;
        return;
    }
    // OpenFOAM Foundation multicomponentFluid: the default (and only
    // multi-component) unityLewisFourier / unityLewisEddyDiffusivity
    // diffuses the species with kappa/Cp (+ alphat); v1912 with muEff.
    if (io::foundationDialect()) alphaEffDiffusion_ = true;
    const io::Dictionary& d = algorithmDict();
    if (transonic_) io::refuse("PIMPLE", std::string(app) + ": transonic is not supported yet");
    if (d.getOrDefault<bool>("consistent", false))
        io::refuse("PIMPLE", std::string(app) + ": consistent is not supported yet");
    if (lts_) io::refuse("ddtSchemes", std::string(app) + ": local time stepping (localEuler) is not supported yet");
    // reactingFoam's own pEqn.H; rhoReactingFoam uses rhoPimpleFoam's
    // (reactingParcelFoam: correctPressurePRgh).
    legacyPressure_ = !rhoThermo && !buoyant;
    if (!buoyant) setupRadiationOption();
}

// fvOptions type radiation (reactingFoam's way to radiation, e.g. the
// SandiaD tutorials): the model of constant/radiationProperties, corrected
// when the energy equation takes its sources (every outer corrector, the
// solverFreq rule of radiationModel::correct) and adding Sh to it.
void ReactingSolver::setupRadiationOption() {
    std::vector<fv::RadiationOption*> opts;
    for (const auto& o : fvOptions_->options())
        if (auto* r = dynamic_cast<fv::RadiationOption*>(o.get())) opts.push_back(r);
    if (opts.empty()) return;
    if (opts.size() > 1) io::refuse("fvOptions", "more than one radiation option");
    opts[0]->handled = true;
    radiation_ = Radiation::New(*ctx_, case_, schemes_, startTimeName_, *thermo_, log_);
    if (!radiation_) return;
    radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });
    radiation_->setHeatRelease(&Qdot());
    radiationBeforeEnergy_ = true;
}

void ReactingSolver::addEnergySource(fv::fvScalarMatrix& E) {
    addQdot(E);  // == Qdot
}

void ReactingSolver::addWriteData(std::vector<io::FieldData>& data) const { addSpeciesWriteData(data); }

void ReactingSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // rhoEqn.H before the PIMPLE loop.
    solveContinuity();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveSpecies();
        solveEnergy(final);
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

int ReactingSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFieldsRho(); })) break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
