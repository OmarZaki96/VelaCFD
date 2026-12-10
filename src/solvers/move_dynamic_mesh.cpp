// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// moveDynamicMesh: the mesh motion alone (OpenFOAM's moveDynamicMesh).
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/basic.hpp"

namespace vela::solvers {

MoveDynamicMeshSolver::MoveDynamicMeshSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          s.movingMesh = true;
          return s;
      }()) {
    if (!motion_ && !refinement_) throw std::runtime_error("moveDynamicMesh: constant/dynamicMeshDict moves no mesh");
    if (refinement_) io::refuse("dynamicMesh", "moveDynamicMesh with dynamicRefineFvMesh is not supported yet");
    if (motion_ && (motion_->interfaceTracking() || motion_->bodyMotion() || motion_->list()))
        io::refuse("dynamicMesh", "moveDynamicMesh: " + motion_->solver() + " needs a flow solver");
    // As v1912's moveDynamicMesh: no face velocity is kept or written.
    writeFaceVelocity_ = false;
    setupMeshMotion();
    reportNotices(false);
}

int MoveDynamicMeshSolver::run() {
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        clearSolverRecords();
        // mesh.update() outside the PIMPLE loop: the motion solver's
        // equations take their non-Final settings.
        moveMesh(false, false);
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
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
