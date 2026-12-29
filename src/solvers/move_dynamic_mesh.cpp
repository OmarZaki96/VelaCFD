// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// moveDynamicMesh, moveMesh and moveEngineMesh: the mesh motion alone
// (OpenFOAM's moveDynamicMesh; moveMesh, which reads only the motionSolver;
// moveEngineMesh, the engine mesh of constant/engineGeometry).
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/basic.hpp"
#include "vela/solvers/engine_motion.hpp"

namespace vela::solvers {

MoveDynamicMeshSolver::MoveDynamicMeshSolver(const std::string& caseDir, std::ostream& log, Utility u)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [u] {
          fv::MeshMotion::motionSolverOnly() = u == Utility::moveMesh;
          Setup s;
          s.passive = true;
          s.readU = false;
          s.movingMesh = true;
          // OpenFOAM 13/14's movingMesh solver module applies the mover's
          // meshToMesh topology changer too (the mesh swaps at its mesh times).
          s.meshToMesh = true;
          s.engineMesh = u == Utility::moveEngineMesh;
          return s;
      }()) {
    fv::MeshMotion::motionSolverOnly() = false;
    // The engine mesh solves no equation (v1912's moveEngineMesh does not
    // read fvSolution).
    if (u == Utility::moveEngineMesh) (void)case_.fvSolution().findDict("solvers");
    const std::string app =
        u == Utility::moveMesh ? "moveMesh" : u == Utility::moveEngineMesh ? "moveEngineMesh" : "moveDynamicMesh";
    if (!motion_ && !refinement_) throw std::runtime_error(app + ": constant/dynamicMeshDict moves no mesh");
    if (refinement_) io::refuse("dynamicMesh", "moveDynamicMesh with dynamicRefineFvMesh is not supported yet");
    if (motion_ && (motion_->interfaceTracking() || motion_->bodyMotion() || motion_->list()))
        io::refuse("dynamicMesh", app + ": " + motion_->solver() + " needs a flow solver");
    // As v1912's moveDynamicMesh: no face velocity is kept or written.
    writeFaceVelocity_ = false;
    setupMeshMotion();
    reportNotices(false);
}

int MoveDynamicMeshSolver::run() {
    if (!resuming_) startFunctionObjects();
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // Rebuilt on the meshToMesh changer's new mesh: this time step goes on.
            resuming_ = false;
        } else {
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            if (changeMeshToMesh()) return 0;  // rebuilt on the new mesh
        }
        mem::orderFreeBlocks();
        clearSolverRecords();
        // mesh.update() outside the PIMPLE loop: the motion solver's
        // equations take their non-Final settings.
        moveMesh(false, false);
        if (const auto* em = dynamic_cast<const EngineMotion*>(laplacianMotion_.get())) {
            log_ << "deltaZ = " << em->deltaZ() << "\n";
            if (em->layered())
                log_ << "clearance: " << em->clearance() << "\nPiston speed = " << em->pistonSpeed() << " m/s\n";
        }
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
