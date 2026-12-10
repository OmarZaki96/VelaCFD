// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lagrangian particle solvers (icoUncoupledKinematicParcelFoam).
#include "vela/solvers/lagrangian.hpp"

#include <ostream>
#include <stdexcept>

#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

std::string& IcoUncoupledKinematicParcelSolver::cloudName() {
    static thread_local std::string name = "kinematicCloud";
    return name;
}

IcoUncoupledKinematicParcelSolver::IcoUncoupledKinematicParcelSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [] {
          Setup s;
          s.passive = true;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    if (parallel::active())
        io::refuse("parallel", "Lagrangian clouds in decomposed (-parallel) runs are not supported yet");
    readGravity();
    // Nothing is solved on the mesh: fvSolution's solvers (usually empty)
    // are not used, as in OpenFOAM.
    (void)case_.fvSolution().findDict("solvers");
    log_ << "Reading transportProperties\n\n";
    const std::string file = case_.constantDir() + "/transportProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary tp;
    tp = io::readDictionary(file, po);
    io::notices().watch(tp, file, {});
    const std::string model = tp.getOrDefault<std::string>("transportModel", "Newtonian");
    if (model != "Newtonian")
        io::refuse("transportModel", file + ": transportModel " + model + " is not supported yet (Newtonian)");
    const scalar nu = fv::options_detail::readDimensionedScalar(tp, "nu");
    const scalar rhoInf = fv::options_detail::readDimensionedScalar(tp, "rhoInf");
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", rhoInf, "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "mu", nu * rhoInf, "calculated");
    // The turbulence model of the carrier is constructed but not used by
    // the cloud (mu is the laminar viscosity).
    const std::string turb = case_.constantDir() + "/turbulenceProperties";
    if (io::fileExists(turb)) {
        static thread_local io::Dictionary td;
        td = io::readDictionary(turb, po);
        io::notices().watch(td, turb, {});
        (void)td.getOrDefault<std::string>("simulationType", "laminar");
    }

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    log_ << "Constructing kinematicCloud " << cloudName() << "\n";
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName(), case_, *trackMesh_, g_, log_);
    cloud_->readRestart(case_.dir() + "/" + startTimeName_);
    if (const std::string un = cloud_->collisionUName(); !un.empty() && un != "U")
        io::refuse("pairCollisionCoeffs", "constant/" + cloudName() + "Properties: pairCollisionCoeffs U " + un +
                                              " (this solver's carrier velocity is U)");
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &mu_->internal(), &U_->boundary());
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_);
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
        if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
        if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(mu_->internal(), mu_->boundary(), muP_);
        cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr,
                               muP_.size() ? &muP_ : nullptr);
    }
    reportNotices(false);
}

IcoUncoupledKinematicParcelSolver::~IcoUncoupledKinematicParcelSolver() = default;

const fv::volScalarField* IcoUncoupledKinematicParcelSolver::findExtraScalarField(const std::string& name) const {
    if (name == "rho") return rho_.get();
    if (name == "mu") return mu_.get();
    return nullptr;
}

void IcoUncoupledKinematicParcelSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
    data.push_back(toFieldData(*mu_, dimensions(1, -1, -1)));
}

void IcoUncoupledKinematicParcelSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

int IcoUncoupledKinematicParcelSolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        clearSolverRecords();
        log_ << "Evolving " << cloud_->name() << "\n";
        cloud_->evolve(time_->value(), time_->deltaT());
        profileMark("cloud");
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
