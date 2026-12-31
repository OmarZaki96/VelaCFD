// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Transient PISO / PIMPLE loop (OpenFOAM pimpleFoam; with
// nOuterCorrectors 1 it is the PISO algorithm of pisoFoam/icoFoam).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <ostream>
#include <typeinfo>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace {
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
}  // namespace

PimpleSolver::PimpleSolver(const std::string& caseDir, std::ostream& log) : PimpleSolver(caseDir, log, true) {}

PimpleSolver::PimpleSolver(const std::string& caseDir, std::ostream& log, bool movingMesh)
    : PimpleSolver(caseDir, log, [movingMesh] {
          Setup s;
          s.movingMesh = movingMesh;
          s.refiningMesh = movingMesh;
          s.interfaceTracking = movingMesh;
          s.layerChanges = movingMesh;
          s.stitchMovingCouples = movingMesh;
          s.meshToMesh = movingMesh;
          return s;
      }()) {}

PimpleSolver::PimpleSolver(const std::string& caseDir, std::ostream& log, const Setup& setup)
    : IncompressibleSolver(caseDir, log, case_dict_name(caseDir), setup) {
    setupMeshMotion();
    if (io::esiVersion() >= 2412 && !io::foundationDialect()) {
        residualFlagTracked_ = true;
        ctx_->registry().setFirstIterationTracked(true);
    }
    if (schemes_.ddt("default").kind == fv::DdtScheme::Kind::localEuler) {
        if (!io::foundationDialect() || typeid(*this) != typeid(PimpleSolver))
            io::refuse("localEuler",
                       "local time stepping (localEuler) in this solver is only implemented for "
                       "OpenFOAM 13 incompressibleFluid cases");
        if (meshDynamic()) io::refuse("localEuler", "local time stepping on a moving mesh is not supported");
        if (parallel::nRanks() > 1) ltsProcs_ = parallel::processorPatches(*polyMesh_, case_.meshExtras());
        lts_ = true;
        ltsStartIndex_ = time_->timeIndex();
        // READ_IF_PRESENT, otherwise 1; boundary = the owner cell's value
        // (extrapolatedCalculated).
        const std::string t = startTimeName_;
        rDeltaT_ = std::make_unique<fv::volScalarField>(*ctx_, "rDeltaT", scalar(1), "zeroGradient");
        if (case_.hasField("rDeltaT", t)) {
            std::vector<scalar> c, b;
            readCellFieldValues<scalar>(*ctx_, case_.readField("rDeltaT", t), c, b);
            rDeltaT_->setInternal(c);
        }
        rDeltaT_->correctBoundaryConditions();
        ctx_->registry().add(*rDeltaT_);
        log_ << "Using LTS\n";
    }
}

void PimpleSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    IncompressibleSolver::extraWriteData(data);
    if (rDeltaT_) data.push_back(toFieldData(*rDeltaT_, dimensions(0, 0, -1), "extrapolatedCalculated"));
}

// OpenFOAM 13 incompressibleFluid::setRDeltaT.
void PimpleSolver::setRDeltaT() {
    const io::Dictionary& d = dict();
    const scalar maxCo = d.getOrDefault<scalar>("maxCo", scalar(0.8));
    const scalar smoothingCoeff = d.getOrDefault<scalar>("rDeltaTSmoothingCoeff", scalar(0.02));
    const scalar dampingCoeff = d.getOrDefault<scalar>("rDeltaTDampingCoeff", scalar(1));
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const Array<scalar> rDeltaT0 = rDeltaT_->internal().clone();
    scalar* rd = rDeltaT_->internal().data();
    const scalar* ph = phi_->values().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label j = v.m.cellFaceOffsets[c]; j < v.m.cellFaceOffsets[c + 1]; ++j) {
                const label f = v.m.cellFaces[j];
                if (v.active(f) != 0) s += absS(ph[f]);
            }
            rd[c] = s / ((2 * maxCo) * v.m.V[c]);
        });
    const scalar big = std::numeric_limits<scalar>::max();
    scalar minR = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -rd[c]; }, -big));
    minR = -minR;
    scalar maxR = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return rd[c]; }, -big));
    const scalar rootVSmall = scalar(1e-150), rootVGreat = scalar(1e150);
    if (d.found("maxDeltaT") || minR < rootVSmall) {
        const scalar clip = scalar(1) / d.get<scalar>("maxDeltaT");
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = maxS(rd[c], clip); });
        minR = maxS(minR, clip);
        maxR = maxS(maxR, clip);
    }
    if (d.found("minDeltaT") || maxR > rootVGreat) {
        const scalar clip = scalar(1) / d.get<scalar>("minDeltaT");
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = minS(rd[c], clip); });
        minR = minS(minR, clip);
        maxR = minS(maxR, clip);
    }
    log_ << "Flow time scale min/max = " << num(1 / maxR) << ", " << num(1 / minR) << "\n";
    const auto logScale = [&](const char* what) {
        const scalar* r = rDeltaT_->internal().data();
        const scalar mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / r[c]); }, -big));
        const scalar mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return 1 / r[c]; }, -big));
        log_ << what << " = " << num(mn) << ", " << num(mx) << "\n";
    };
    if (smoothingCoeff < 1) {
        std::vector<scalar> h = rDeltaT_->internal().toHost();
        h.resize(static_cast<std::size_t>(nc));
        if (parallel::nRanks() > 1 || ctx_->nGhosts() > 0)
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff, ltsProcs_, &ctx_->mesh().couplings());
        else
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff);
        rDeltaT_->setInternal(h);
        rd = rDeltaT_->internal().data();
    }
    logScale("Smoothed flow time scale min/max");
    if (dampingCoeff < 1 && time_->timeIndex() > ltsStartIndex_ + 1) {
        const scalar* r0 = rDeltaT0.data();
        const scalar k = 1 - dampingCoeff;
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = r0[c] * maxS(rd[c] / r0[c], k); });
        logScale("Damped flow time scale min/max");
    }
    rDeltaT_->correctBoundaryConditions();
}

std::string PimpleSolver::case_dict_name(const std::string& caseDir) {
    // pisoFoam-style cases keep their controls in a PISO dictionary.
    io::Case c(caseDir);
    return c.fvSolution().findDict("PIMPLE") || !c.fvSolution().findDict("PISO") ? "PIMPLE" : "PISO";
}

const io::Dictionary& PimpleSolver::dict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    return d ? *d : empty;
}

void PimpleSolver::setDeltaT(bool initial, scalar co) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    if (!adjust) return;
    const double dt = time_->deltaT();
    if (io::foundationDialect()) {
        // OpenFOAM 13 foamRun (setDeltaT, adjustDeltaT): the limit is
        // maxDeltaT (none by default) and maxCo (none by default) once the
        // Courant number is above small; without a limit the step stays as
        // it is (not even fitted to the write times). The first step is only
        // lowered, later ones grow by at most deltaTFactor (1.2).
        const double vGreat = std::numeric_limits<double>::max() / 10;
        const double maxCo = c.dict.getOrDefault<double>("maxCo", vGreat);
        double lim = c.dict.getOrDefault<double>("maxDeltaT", vGreat);
        if (maxCo < vGreat && co > std::numeric_limits<double>::epsilon()) lim = std::min(lim, maxCo / co * dt);
        if (initial && time_->timeIndex() != 0) return;
        if (!(lim < std::sqrt(vGreat))) return;
        time_->setDeltaT(std::min(initial ? dt : c.dict.getOrDefault<double>("deltaTFactor", 1.2) * dt, lim));
        if (!initial) log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        return;
    }
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    if (initial) {
        if (co > 1e-15) time_->setDeltaT(std::min(maxCo * dt / co, std::min(dt, maxDeltaT)));
        return;
    }
    const double maxFact = maxCo / (co + 1e-15);
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

void PimpleSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    if (functionsModule_) {
        // OpenFOAM 13 functions module: the mesh moves, nothing is solved.
        if (meshMoving()) {
            moveMesh(false, true);
            profileMark("mesh motion");
        }
        return;
    }
    const io::Dictionary& d = dict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = setup_.plainPiso || d.getOrDefault<bool>("momentumPredictor", true);
    // OpenFOAM 13 also names it transportCorrectionFinal (io::Case copies
    // that to turbOnFinalIterOnly too, so both are read).
    bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    if (io::foundationDialect() && d.found("transportCorrectionFinal"))
        turbFinalOnly = d.get<bool>("transportCorrectionFinal");
    // OpenFOAM 13 transportPredictionFirst (default on): the transport
    // models' predict() runs in the first outer corrector only. Their
    // predictions here (generalisedNewtonian nu) equal the last correction
    // of the step before, so only "off" with outer correctors differs.
    if (io::foundationDialect() && !d.getOrDefault<bool>("transportPredictionFirst", true) && nOuter > 1)
        io::refuse("PIMPLE",
                   "PIMPLE/transportPredictionFirst off (transport prediction in every outer corrector) "
                   "is not implemented");
    // ESI since v2006 pimpleControl: with finalOnLastPimpleIterOnly the pressure takes
    // its Final settings in the last outer iteration only.
    const bool finalOnLastOnly = io::esiSince(2006) && d.getOrDefault<bool>("finalOnLastPimpleIterOnly", false);
    PressureCorrectorOptions o;
    o.transient = true;
    o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = setup_.plainPiso ? 0 : d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    // OpenFOAM 13/14's motionCorrector: correctPhi || mesh.topoChanged().
    const bool correctPhi =
        d.getOrDefault<bool>("correctPhi", meshDynamic()) || (io::foundationDialect() && topoChanged_);
    const bool moveMeshOuter = d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
    // OpenFOAM 13 repeats the flux correction after a refinement in every outer corrector.
    const bool topoOuter =
        io::foundationDialect() && topoChanged_ && d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
    d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    const io::Dictionary* outerControl =
        io::foundationDialect() && algorithm_ == "PIMPLE" ? d.findDict("outerCorrectorResidualControl") : nullptr;
    std::map<std::string, std::size_t> solveIndex;
    bool converged = false;
    if (viscosityAtStepStart_) turbulence_->correctViscosity();
    for (label outer = 1; outer <= nOuter; ++outer) {
        if (outer > 1 && outerCorrectorConverged(outerControl, solveIndex)) converged = true;
        if (algorithm_ == "PIMPLE" && outer > 1) log_ << "PIMPLE: iteration " << outer << "\n";
        bool correctedPhi = false;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            // The motion solver's equations take their Final settings when
            // the move falls in the final outer corrector.
            moveMesh(correctPhi, outer == nOuter || converged);
            correctedPhi = correctPhi;
            profileMark("mesh motion");
        } else if (topoChanged_ && correctPhi && (outer == 1 || topoOuter)) {
            // OpenFOAM 13 (motionCorrector) repeats this in every outer
            // corrector that moves the mesh (moveMeshOuterCorrectors), from
            // the Uf of the previous corrector; v1912/v2412 only once.
            // The mesh was refined: phi from the mapped Uf, CorrectPhi.
            correctPhiTopoChange();
            correctedPhi = true;
            profileMark("mesh motion");
        }
        const bool final = outer == nOuter || converged;
        // PISO cases (pisoFoam/icoFoam) never select "Final" settings for U.
        // OpenFOAM 13/14: CorrectPhi leaves the solution control non-final,
        // so the momentum predictor after a flux correction takes U's
        // non-Final settings (foundationPredictorsFinal).
        const bool finalU = final && algorithm_ == "PIMPLE" && foundationPredictorsFinal(correctedPhi);
        storePrevIter();
        // v2412 pimpleControl firstIteration flag (solverInfo residual
        // fields): set in the first outer iteration, and in its first PISO
        // corrector's first non-orthogonal pressure solve.
        fv::FieldRegistry& reg = ctx_->registry();
        const bool trackFirst = residualFlagTracked_;
        if (trackFirst) reg.setFirstIteration(outer == 1);
        auto UEqn = assembleMomentum(true, finalU);
        if (momentumPredictor || alwaysSolveMomentum_) solveMomentum(*UEqn, finalU);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr && !setup_.plainPiso && (!finalOnLastOnly || final);
            o.firstIterFlag = outer == 1 && corr == 1;
            correctPressure(*UEqn, o);
            profileMark("pressure correction");
        }
        if (trackFirst) reg.setFirstIteration(outer == 1 || (turbFinalOnly && final));
        updateDerivedVelocity();
        if (!turbFinalOnly || final) {
            if (!viscosityAtStepStart_) turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(finalU);
        }
        profileMark("turbulence");
        if (converged) {
            log_ << "PIMPLE: Converged in " << outer << " iterations\n";
            break;
        }
    }
    topoChanged_ = false;
}

int PimpleSolver::run() {
    scalar mean = 0, co = 0;
    if (!resuming_) {
        if (!lts_) {
            courantNumber(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            setDeltaT(true, co);
        }
        log_ << "\nStarting time loop\n\n" << std::flush;
        startFunctionObjects();
    }
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // A solver rebuilt on a refined mesh continues this time step.
            resuming_ = false;
        } else {
            if (!functionsModule_ && !lts_) {  // OpenFOAM 13 functions: once, at the start
                courantNumber(mean, co);
                log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            }
            setDeltaT(false, co);
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            if (algorithm_ == "PIMPLE" && !functionsModule_) log_ << "PIMPLE: iteration 1\n";
            if (refineMesh() || changeLayerTopology() || changeMeshToMesh() || changeAmiTopology())
                return 0;  // rebuilt on the new mesh
        }
        if (lts_) setRDeltaT();
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
        // Every keyword, function objects' included, has been read now.
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);  // runs shorter than the usual scan point
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
