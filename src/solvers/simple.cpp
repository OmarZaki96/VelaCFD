// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Steady SIMPLE / SIMPLEC loop (OpenFOAM simpleFoam).
#include <ostream>

#include "vela/io/notices.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

SimpleSolver::SimpleSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "SIMPLE") {}

SimpleSolver::SimpleSolver(const std::string& caseDir, std::ostream& log, const Setup& setup)
    : IncompressibleSolver(caseDir, log, "SIMPLE", setup) {}

const io::Dictionary& SimpleSolver::dict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict("SIMPLE");
    return d ? *d : empty;
}

void SimpleSolver::iterate() {
    clearSolverRecords();
    const io::Dictionary& d = dict();
    beginIteration();
    auto UEqn = assembleMomentum(false, false);
    if (porous_ || d.getOrDefault<bool>("momentumPredictor", true)) solveMomentum(*UEqn, false);
    PressureCorrectorOptions o;
    o.consistent = !porous_ && d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    correctPressure(*UEqn, o);
    profileMark("pressure correction");
    updateDerivedVelocity();
    turbulence_->correctViscosity();
    turbulence_->correct(false);
    profileMark("turbulence");
}

bool SimpleSolver::converged() const {
    const io::Dictionary* rc = dict().findDict("residualControl");
    if (!rc || residuals_.empty()) return false;
    bool checked = false, achieved = true;
    for (const auto& [field, res] : residuals_) {
        const io::Entry* e = rc->findEntry(field);
        if (!e || !e->isStream()) continue;
        checked = true;
        achieved = achieved && res < rc->get<scalar>(field);
    }
    return checked && achieved;
}

int SimpleSolver::run() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        storePrevIter();
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        iterate();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        // As OpenFOAM's simpleControl: the convergence check (and its final
        // write) comes before the function objects of this iteration run.
        const bool done = converged();
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFields();
        }
        executeFunctionObjects();
        if (stopAfterFunctionObjects(done, [this] { writeFields(); })) break;
        // Every keyword (residualControl, function objects) has been read
        // after the first iteration.
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);  // runs shorter than the usual scan point
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
