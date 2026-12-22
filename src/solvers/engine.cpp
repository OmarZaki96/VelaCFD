// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/solvers/engine.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/engine_motion.hpp"

namespace vela::solvers {

namespace {

// sum_c V_c f_c and sum_c V_c (Field::weightedAverage(V)).
scalar volumeSum(const fv::FvContext& ctx, const scalar* f) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return m.V[c] * f[c]; }));
}
scalar volumeSqrtSum(const fv::FvContext& ctx, const scalar* k) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(
        ctx.nCells(), VELA_LAMBDA(label c) { return m.V[c] * sqrt((scalar(2.0) / scalar(3.0)) * k[c]); }));
}
scalar totalVolume(const fv::FvContext& ctx) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return m.V[c]; }));
}

}  // namespace

ColdEngineSolver::ColdEngineSolver(const std::string& caseDir, std::ostream& log)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", true, false, false, false, true) {
    if (transonic_) io::refuse("PIMPLE", "coldEngineFoam: transonic is not supported yet");
    if (lts_) io::refuse("ddtSchemes", "coldEngineFoam: local time stepping (localEuler) is not supported");
    if (!thermo_->psiThermo()) io::refuse("thermophysicalProperties", "coldEngineFoam uses a psiThermo (hePsiThermo)");
    if (!mrf_->empty()) io::refuse("MRFProperties", "coldEngineFoam: MRF is not supported on the engine mesh");
    // XiEngineFoam's pEqn.H: reactingFoam's form without p.relax, pressure
    // limits or rho = thermo.rho() after the continuity equation.
    legacyPressure_ = true;
    xiPressure_ = true;
    momentumRelax_ = false;
    openEngineSummary(false);
}

void CompressibleSolver::openEngineSummary(bool withB) {
    // startSummary.H.
    log_ << "Total cylinder mass: " << num(parallel::sum(volumeSum(*ctx_, rho_->internal().data()))) << "\n";
    // Every processor writes its own copy (OFstream in runTime.path()).
    {
        engineSummary_ = std::make_unique<std::ofstream>(case_.dataDir() + "/logSummary." + startTimeName_ + ".dat");
        *engineSummary_ << "# CA" << "      p" << "        T" << "       u'";
        if (withB) *engineSummary_ << "        c";
        *engineSummary_ << "\n";
    }
}

void CompressibleSolver::writeEngineSummary(const fv::volScalarField* b) {
    const fv::FvContext& ctx = *ctx_;
    const scalar V = totalVolume(ctx);
    const scalar meanp = volumeSum(ctx, pt_->internal().data()) / V;
    const scalar meanT = volumeSum(ctx, thermo_->T().internal().data()) / V;
    scalar meanup = 0;
    if (turbulence_) {
        if (const fv::volScalarField* k = turbulence_->findField("k"))
            meanup = volumeSqrtSum(ctx, k->internal().data()) / V;
    }
    log_ << "Mean pressure:" << num(meanp) << "\nMean temperature:" << num(meanT) << "\nMean u':" << num(meanup)
         << "\n";
    const scalar meanB = b ? volumeSum(ctx, b->internal().data()) / V : 0;
    if (engineSummary_) {
        *engineSummary_ << num(engineTheta()) << "\t" << num(meanp) << "\t" << num(meanT) << "\t" << num(meanup);
        if (b) *engineSummary_ << "\t" << num(1 - meanB);
        *engineSummary_ << "\n" << std::flush;
    }
}

void CompressibleSolver::moveEngineMesh() {
    // layeredEngineMesh::move() looks phi up in the engine time's registry,
    // where it is never registered, so v1912 moves the points without making
    // the flux absolute and relative: the flux stays as the last step left it.
    moveMesh(false, false);
    if (const auto* em = dynamic_cast<const EngineMotion*>(laplacianMotion_.get())) {
        log_ << "deltaZ = " << num(em->deltaZ()) << "\n";
        if (em->layered())
            log_ << "clearance: " << num(em->clearance()) << "\nPiston speed = " << num(em->pistonSpeed()) << " m/s\n";
    }
    profileMark("mesh motion");
}

void ColdEngineSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);

    moveEngineMesh();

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
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            solveEnergy(final);
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
}

int ColdEngineSolver::run() {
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
        log_ << "Engine time = " << num(engineTheta()) << (time_->userTimeScale() != 1 ? " CAD" : " s") << "\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        writeEngineSummary(nullptr);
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
