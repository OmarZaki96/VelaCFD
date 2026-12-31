// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Steady SIMPLE / SIMPLEC loop (OpenFOAM simpleFoam).
#include <ostream>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/steady_residual_notice.hpp"

namespace vela::solvers {

SimpleSolver::SimpleSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "SIMPLE") {
    fv::setFoundationSteadyRelaxation(io::foundationCompressibleForms());
}

SimpleSolver::SimpleSolver(const std::string& caseDir, std::ostream& log, const Setup& setup)
    : IncompressibleSolver(caseDir, log, "SIMPLE", setup) {
    fv::setFoundationSteadyRelaxation(io::foundationCompressibleForms());
}

const io::Dictionary& SimpleSolver::dict() const {
    if (solutionControls_) return *solutionControls_;
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict("SIMPLE");
    return d ? *d : empty;
}

void SimpleSolver::iterate() {
    clearSolverRecords();
    const io::Dictionary& d = dict();
    beginIteration();
    auto UEqn = assembleMomentum(false, false);
    PressureCorrectorOptions o;
    o.porous = porous_;
    if (nUCorr_ > 0) {
        correctVelocityImplicit(*UEqn);
        o.trTU = trTU_.get();
    } else if (porous_ || d.getOrDefault<bool>("momentumPredictor", true)) {
        solveMomentum(*UEqn, false);
    }
    o.consistent = !porous_ && d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // The momentum matrix is freed before the pressure solve (its last use
    // is the corrector's A, H and H1).
    o.releaseUEqn = [&UEqn] { UEqn.reset(); };
    correctPressure(*UEqn, o);
    // As simpleFoam's scope ends it: the momentum matrix is not needed by
    // the turbulence update, which then runs without it in memory.
    UEqn.reset();
    profileMark("pressure correction");
    updateDerivedVelocity();
    turbulence_->correctViscosity();
    if (!turbulence_->frozen()) turbulence_->correct(false);
    profileMark("turbulence");
}

namespace {
// u = trTU & (H - gradp) (a free function: CUDA device lambdas cannot sit in
// a protected member function).
void trTUDotKernel(label nc, const SymmTensor* t, const Vec3* h, const Vec3* g, bool alias, Vec3* u) {
    parallel_for(nc, VELA_LAMBDA(label c) { u[c] = tensorDotV1912(t[c], h[c] - g[c], alias && c % 2 == 1); });
}
}  // namespace

// porousSimpleFoam's pressure-implicit porosity: no momentum solve, but
// U = trTU & (H - grad(p)) nUCorrectors times (H with the updated U).
void SimpleSolver::correctVelocityImplicit(fv::fvVectorMatrix& UEqn) {
    fv::volVectorField& U = *U_;
    const label nc = ctx_->nCells();
    const auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
    const Vec3* g = gradp.internal().data();
    const SymmTensor* t = trTU_->internal().data();
    const bool alias = emulateV1912Aliasing();
    for (label k = 0; k < nUCorr_; ++k) {
        const Array<Vec3> H = UEqn.H();
        trTUDotKernel(nc, t, H.data(), g, alias, U.internal().data());
    }
    // The assigned boundary values (OpenFOAM's operator=) are re-evaluated
    // on every non-coupled patch, and the meshes have no coupled ones.
    U.correctBoundaryConditions();
    fvOptions_->correct(U);
    profileMark("momentum solve");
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
    SteadyResidualHistory residualHistory;
    bool met = false, stopped = false;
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
        residualHistory.record(dict().findDict("residualControl"), residuals_);
        met = done;
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFields();
        }
        executeFunctionObjects();
        if (stopAfterFunctionObjects(done, [this] { writeFields(); })) {
            stopped = !done;
            break;
        }
        // Every keyword (residualControl, function objects) has been read
        // after the first iteration.
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);  // runs shorter than the usual scan point
    if (!met && !stopped) residualHistory.report(log_, "system/fvSolution SIMPLE");
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
