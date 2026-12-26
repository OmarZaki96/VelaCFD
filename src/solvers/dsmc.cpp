// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// dsmcFoam and dsmcInitialise (see dsmc.hpp).
#include "vela/solvers/dsmc.hpp"

#include <functional>
#include <ostream>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

DsmcSolver::DsmcSolver(const std::string& caseDir, std::ostream& log, bool initialise)
    : IncompressibleSolver(caseDir, log, "dsmc", [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          return s;
      }()) {
    // Nothing is solved on the mesh: fvSolution's solvers are not used.
    (void)case_.fvSolution().findDict("solvers");
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_, nullptr, &case_.meshExtras());
    log_ << "\nConstructing dsmcCloud\n";
    cloud_ = std::make_unique<lagrangian::DsmcCloud>("dsmc", case_, *trackMesh_, startTimeName_, log_, initialise);
    if (!initialise) publishFields();
    reportNotices(false);
}

DsmcSolver::~DsmcSolver() {
    fv::FieldRegistry& reg = ctx_->registry();
    for (const auto& f : scalarFields_) reg.remove(f->name());
    for (const auto& f : vectorFields_) reg.remove(f->name());
}

void DsmcSolver::publishFields() {
    fv::FieldRegistry& reg = ctx_->registry();
    const bool first = scalarFields_.empty() && vectorFields_.empty();
    std::size_t is = 0, iv = 0;
    for (const io::FieldData& d : cloud_->fieldData()) {
        if (d.nComponents == 1) {
            if (first) {
                scalarFields_.push_back(std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, d)));
                reg.add(*scalarFields_.back());
                continue;
            }
            fv::volScalarField& f = *scalarFields_[is++];
            fv::volScalarField g = makeVolField<scalar>(*ctx_, d);
            f.setInternal(g.internalToHost());
            f.boundary().assign(g.boundaryToHost());
        } else {
            if (first) {
                vectorFields_.push_back(std::make_unique<fv::volVectorField>(makeVolField<Vec3>(*ctx_, d)));
                reg.add(*vectorFields_.back());
                continue;
            }
            fv::volVectorField& f = *vectorFields_[iv++];
            fv::volVectorField g = makeVolField<Vec3>(*ctx_, d);
            f.setInternal(g.internalToHost());
            f.boundary().assign(g.boundaryToHost());
        }
    }
}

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
        publishFields();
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
    // v1912's dsmcInitialise never executes the controlDict function
    // objects: they are read (for -strict) and left alone.
    if (const io::Entry* fo = case_.control().dict.findEntry("functions")) {
        std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& dd) {
            for (const std::string& k : dd.keys()) {
                const io::Entry* e = dd.findEntry(k);
                if (e && e->isDict()) markAll(e->dict());
            }
        };
        if (fo->isDict()) markAll(fo->dict());
    }
    const std::string file = case_.dir() + "/system/dsmcInitialiseDict";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = case_.dir();
    static thread_local io::Dictionary dict;
    dict = io::readDictionary(file, po);
    io::notices().watch(dict, file, {});
    log_ << "Initialising dsmc for Time = " << startTimeName_ << "\n\n";
    cloud_->initialise(dict);
    const long long total = static_cast<long long>(cloud_->size());
    log_ << "\nTotal number of molecules added: " << (parallel::active() ? parallel::sum(total) : total) << "\n\n";
    // mesh.write() with IOstream::defaultPrecision(15): the cloud and
    // dsmcSigmaTcRMax in the start time.
    const std::string dir = case_.dataDir() + "/" + startTimeName_;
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
