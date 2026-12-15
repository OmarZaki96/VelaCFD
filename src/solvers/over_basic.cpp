// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The basic solvers on overset meshes (dynamicOversetFvMesh).
//
// overLaplacianDyMFoam: laplacianFoam's T equation on a moving overset mesh,
// as OpenFOAM v1912:
//   - each step first moves the mesh (outside any final iteration), builds
//     the new stencil and interpolates the registered fields (T, and T_0
//     where the hash-table visiting order lets it keep the interpolation);
//   - then solves ddt(T) - laplacian(DT, T) == fvOptions(T) with the
//     interpolated cells' rows replaced by the stencil (overset matrix);
//   - writes T, the components of grad(T) (write.H), cellTypes and zoneID.
#include <cstdint>
#include <ostream>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/basic.hpp"
#include "vela/solvers/case_fields.hpp"
#include "euler_io.hpp"
#include "overset_common.hpp"

namespace vela::solvers {

namespace {

// dynamicOversetFvMesh::interpolateFields visits the registered fields in
// hash-table order; the first change of T in a step stores T_0, so T_0 keeps
// its interpolation only when it is visited after T (see over_buoyant.cpp).
bool oldLevelInterpolated(const std::string& name, std::uint32_t buckets) {
    const std::uint32_t m = buckets - 1;
    return (euler::lookup3Hash(name) & m) <= (euler::lookup3Hash(name + "_0") & m);
}

}  // namespace

OverLaplacianSolver::OverLaplacianSolver(const std::string& caseDir, std::ostream& log)
    : LaplacianSolver(caseDir, log, [] {
          allowOversetPatches(true);
          Setup s;
          s.passive = true;
          s.readU = false;
          s.movingMesh = true;
          s.overset = true;
          return s;
      }()) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overLaplacianDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    if (DTfromFile_) io::refuse("overset", "overLaplacianDyMFoam reads DT from constant/transportProperties only");
    overset_ = detail::createCaseOverset(case_, *ctx_, startTimeName_);
    ctx_->setOverset(overset_);
    setupMeshMotion();
    reportNotices(false);
}

OverLaplacianSolver::~OverLaplacianSolver() { ctx_->setOverset(nullptr); }

void OverLaplacianSolver::step() {
    clearSolverRecords();
    fv::volScalarField& T = *T_;
    const bool hadOld = T.nOldTimes() > 0;
    T.storeOldTime();
    // mesh.update(): outside any final iteration (non-Final motion settings).
    overset_->setSolving(true);
    moveMesh(false, false);
    overset_->setSolving(false);
    overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
    const overset::CellCellStencil& st = overset_->stencil();
    log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
    log_ << "Overset analysis : nCells : " << ctx_->nCells() << "\n"
         << "    calculated   : " << st.count(overset::calculated) << "\n"
         << "    interpolated : " << st.count(overset::interpolated) << "\n"
         << "    hole         : " << st.count(overset::hole) << "\n\n";
    // interpolateFields: T; its old level exists from the second step on
    // (at the first, ddt creates T_0 from the interpolated T).
    overset_->interpolate(T.internal().data());
    if (!hadOld || oldLevelInterpolated(T.name(), 64)) {
        if (!hadOld)
            T.oldTimeRef() = T.internal().clone();
        else
            overset_->interpolate(T.oldTimeRef().data());
    }
    solveT();
    profileMark("overLaplacian");
}

void OverLaplacianSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*T_, Tdata_));
    detail::writeOversetFields(*ctx_, *overset_, data);
    if (!writeDerived_) return;
    writeGradT(data, false);
}

int OverLaplacianSolver::run() {
    log_ << "\nCalculating temperature distribution\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) {
            writeDerived_ = true;
            writeFields();
            writeDerived_ = false;
        }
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

// ========================================================= overPotentialFoam

OverPotentialSolver::OverPotentialSolver(const std::string& caseDir, std::ostream& log)
    : PotentialSolver(caseDir, log, [] {
          allowOversetPatches(true);
          Setup s;
          s.passive = true;
          s.movingMesh = true;
          s.overset = true;
          return s;
      }()) {
    application_ = "overPotentialFoam";
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overPotentialFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    overset_ = detail::createCaseOverset(case_, *ctx_, startTimeName_);
    ctx_->setOverset(overset_);
    setupMeshMotion();
    reportNotices(false);
}

}  // namespace vela::solvers
