// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// dsmcFoam and dsmcInitialise (see dsmc.hpp).
#include "vela/solvers/dsmc.hpp"

#include <ostream>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

DsmcSolver::DsmcSolver(const std::string& caseDir, std::ostream& log, bool initialise)
    : IncompressibleSolver(caseDir, log, "dsmc", [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          return s;
      }()) {
    if (parallel::active()) io::refuse("parallel", "DSMC clouds in decomposed (-parallel) runs are not supported yet");
    // Nothing is solved on the mesh: fvSolution's solvers are not used.
    (void)case_.fvSolution().findDict("solvers");
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    log_ << "\nConstructing dsmcCloud\n";
    cloud_ = std::make_unique<lagrangian::DsmcCloud>("dsmc", case_, *trackMesh_, startTimeName_, log_, initialise);
    reportNotices(false);
}

DsmcSolver::~DsmcSolver() = default;

void DsmcSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    for (auto& f : cloud_->fieldData()) data.push_back(std::move(f));
}

void DsmcSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

int DsmcSolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        clearSolverRecords();
        cloud_->evolve(time_->deltaT());
        cloud_->info();
        profileMark("cloud");
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        log_ << "\n";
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

DsmcInitialiseSolver::DsmcInitialiseSolver(const std::string& caseDir, std::ostream& log)
    : DsmcSolver(caseDir, log, true) {}

int DsmcInitialiseSolver::run() {
    const std::string file = case_.dir() + "/system/dsmcInitialiseDict";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = case_.dir();
    static io::Dictionary dict;
    dict = io::readDictionary(file, po);
    io::notices().watch(dict, file, {});
    log_ << "Initialising dsmc for Time = " << startTimeName_ << "\n\n";
    cloud_->initialise(dict);
    log_ << "\nTotal number of molecules added: " << cloud_->size() << "\n\n";
    // mesh.write() with IOstream::defaultPrecision(15): the cloud and
    // dsmcSigmaTcRMax in the start time.
    const std::string dir = case_.dir() + "/" + startTimeName_;
    io::WriteOptions opts;
    opts.precision = 15;
    for (const io::FieldData& f : cloud_->fieldData()) io::writeField(dir + "/" + f.name, f, startTimeName_, opts);
    cloud_->write(dir, 15);
    reportNotices(true);
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
