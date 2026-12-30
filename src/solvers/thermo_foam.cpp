// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// thermoFoam-compatible solver: energy transport and thermodynamics on a
// frozen flow field. Behaviour as OpenFOAM v1912 (decoded from its
// documented algorithm and by experiment):
//  - U, phi (read, else interpolate(rho U) & Sf), rho (thermo.rho() at the
//    start) and K = 0.5|U|^2 never change; dpdt is zero.
//  - The turbulence model is created but never corrected, so alphat keeps
//    the values read from 0/alphat (wall functions included). Without a
//    turbulenceProperties file there is no diffusion term at all.
//  - The energy equation is the transient one (fvc::ddt(rho, K) and
//    div(phi, K), or div(phiv, p) for e); with SIMPLE its time derivatives
//    vanish. It is solved once per non-orthogonal corrector, with the field's
//    own solver and relaxation names (never the Final ones), then
//    thermo.correct() and radiation->correct().
//  - PIMPLE: fixed time step (no Courant control).
#include <cstdint>
#include <memory>
#include <string>

#include "vela/core/memory.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible.hpp"
#include "vela/solvers/radiation.hpp"

namespace vela::solvers {

namespace {
std::string thermoFoamAlgorithm(const std::string& caseDir) {
    // As thermoFoam: SIMPLE if fvSolution has a SIMPLE dictionary.
    const io::Case c(caseDir);
    return c.fvSolution().findDict("SIMPLE") ? "SIMPLE" : "PIMPLE";
}
}  // namespace

ThermoSolver::ThermoSolver(const std::string& caseDir, std::ostream& log)
    : CompressibleSolver(caseDir, log, thermoFoamAlgorithm(caseDir), false, "", false) {
    frozenFlow_ = true;
    if (thermo_->solidThermo()) io::refuse("thermophysicalProperties", "thermoFoam needs a fluid thermo (h or e)");
    if (lts_) io::refuse("ddtSchemes", "thermoFoam has no local time stepping (localEuler)");
    if (meshMoving()) io::refuse("dynamicMesh", "thermoFoam on a moving mesh");
    // thermoFoam looks for constant/turbulenceProperties only.
    energyDiffusion_ = !turbulenceProps_->file.empty();
    // alphat as read: the model is never corrected.
    if (alphat_) {
        const auto a = makeVolField<scalar>(*ctx_, alphatData_);
        alphat_->setInternal(a.internalToHost());
        alphat_->boundary().assign(a.boundaryToHost());
    }
    // There is no pressure equation: a pressure reference is read by
    // nothing (OpenFOAM ignores it too).
    for (const char* k : {"pRefCell", "pRefValue", "pRefPoint"})
        if (const io::Entry* e = algorithmDict().findEntry(k)) e->markUsed();
    radiation_ = Radiation::New(*ctx_, case_, schemes_, startTimeName_, *thermo_, log_);
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 fluid with `flow off`: the radiation fvModel is
        // corrected at the start of each iteration (fvModels().correct()),
        // before the energy equation; momentumPredictor is read and unused.
        radiationBeforeEnergy_ = true;
        for (const char* k : {"flow", "momentumPredictor"})
            if (const io::Entry* e = algorithmDict().findEntry(k)) e->markUsed();
    }
    reportNotices(false);
}

int ThermoSolver::run() {
    log_ << "\nEvolving thermodynamics\n\n" << std::flush;
    startFunctionObjects();
    const int nNonOrth = static_cast<int>(algorithmDict().getOrDefault<std::int64_t>("nNonOrthogonalCorrectors", 0));
    while (time_->running()) {
        storeOldTimesRho();
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        clearSolverRecords();
        for (int i = 0; i <= nNonOrth; ++i) solveEnergy(false);
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        const bool done = !transient_ && simpleConverged();
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFieldsRho();
        }
        executeFunctionObjects();
        if (stopAfterFunctionObjects(done, [this] { writeFieldsRho(); })) break;
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
