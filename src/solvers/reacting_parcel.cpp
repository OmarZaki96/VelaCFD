// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// reactingParcelFoam (vela/solvers/reacting_parcel.hpp).
#include "vela/solvers/reacting_parcel.hpp"

#include <algorithm>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

std::string& ReactingParcelSolver::cloudName() {
    static std::string name = "reactingCloud1";
    return name;
}

ReactingParcelSolver::ReactingParcelSolver(const std::string& caseDir, std::ostream& log)
    : ReactingSolver(caseDir, log, true, false, true) {
    const fv::FvContext& ctx = *ctx_;
    if (parallel::active())
        io::refuse("parallel", "Lagrangian clouds in decomposed (-parallel) runs are not supported yet");
    if (thermo_->he().name() != "h" && thermo_->he().name() != "e")
        throw std::runtime_error("reactingParcelFoam: the energy must be h or e");
    const io::Dictionary& d = algorithmDict();
    if (d.getOrDefault<bool>("SIMPLErho", false))
        io::refuse("PIMPLE", "reactingParcelFoam: SIMPLErho is not supported yet");
    if (!d.getOrDefault<bool>("solvePrimaryRegion", true))
        io::refuse("PIMPLE", "reactingParcelFoam: solvePrimaryRegion false is not supported yet");
    readGravity();
    makeGh();
    // Force p_rgh to be consistent with p.
    pRghFromP();
    // createDpdt.H: the old level of p.
    pt0_.ensure0(pt_->internal(), pt_->boundary());
    // createRadiationModel.H.
    radiation_ = Radiation::New(ctx, case_, schemes_, startTimeName_, *thermo_, log_);
    if (radiation_)
        radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });
    {
        const std::string f = case_.constantDir() + "/surfaceFilmProperties";
        if (io::fileExists(f)) {
            static io::Dictionary sf;
            sf = io::readDictionary(f, case_.parseOptions());
            const std::string m = sf.getOrDefault<std::string>("surfaceFilmModel", "none");
            if (m != "none" && sf.getOrDefault<bool>("active", true))
                io::refuse("surfaceFilmProperties",
                           "reactingParcelFoam: surface film model " + m + " is not supported yet");
        }
    }

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    log_ << "\nConstructing reacting cloud\n";
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName(), case_, *trackMesh_, g_, log_, "", false,
                                                          lagrangian::CloudKind::reactingMultiphase);
    cloud_->readRestart(case_.dir() + "/" + startTimeName_);
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &thermo_->mu().internal(), &U_->boundary());
    Cpc_ = Array<scalar>(ctx.nCells());
    kappac_ = Array<scalar>(ctx.nCells());
    {
        std::vector<const Array<scalar>*> Y;
        for (label i = 0; i < thermo_->nSpecies(); ++i) Y.push_back(&thermo_->Y(i).internal());
        cloud_->setThermoCarrier(&thermo_->T().internal(), &Cpc_, &kappac_, &pt_->internal(),
                                 thermo_->settings().species, thermo_->settings().speciesProps, Y);
    }
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_);
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
    }
    updateCloudCarrier();
    reportNotices(false);
    mem::synchronize();
}

ReactingParcelSolver::~ReactingParcelSolver() = default;

void ReactingParcelSolver::updateCloudCarrier() {
    // thermo.Cp() and thermo.kappa() of the mixture at the cell state.
    const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
    const scalar* pc = pt_->internal().data();
    const scalar* Tc = thermo_->T().internal().data();
    scalar* cp = Cpc_.data();
    scalar* ka = kappac_.data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const thermo::ThermoProperties m = mv.cell(c);
            cp[c] = m.Cp(pc[c], Tc[c]);
            ka[c] = m.kappa(pc[c], Tc[c]);
        });
    if (!pointInterp_) return;
    if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
    if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
    if (cloud_->needsPointValues("mu"))
        pointInterp_->interpolate(thermo_->mu().internal(), thermo_->mu().boundary(), muP_);
    cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr, muP_.size() ? &muP_ : nullptr);
}

void ReactingParcelSolver::evolveCloud() {
    updateCloudCarrier();
    log_ << "Evolving " << cloud_->name() << "\n";
    cloud_->evolve(time_->value(), time_->deltaT());
    profileMark("cloud");
}

void ReactingParcelSolver::addEnergySource(fv::fvScalarMatrix& E) {
    // == rho*(U & g) + parcels.Sh(he) (zero: one-way) + Qdot
    addBuoyancyEnergySource(E);
    ReactingSolver::addEnergySource(E);
}

void ReactingParcelSolver::addWriteData(std::vector<io::FieldData>& data) const {
    ReactingSolver::addWriteData(data);
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));  // rho is AUTO_WRITE
}

void ReactingParcelSolver::step() {
    clearSolverRecords();
    evolveCloud();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.parcelPRgh = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    if (nOuter <= 1) solveContinuity();  // rhoEqn.H
    for (label outer = 1; outer <= nOuter; ++outer) {
        if (nOuter > 1) log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentumPRgh(*UEqn, final);
            updateK();
        }
        solveSpecies();
        solveEnergy(final);
        {
            const std::vector<scalar> T = thermo_->T().internal().toHost();
            scalar mn = 1e30f, mx = -1e30f;
            for (scalar t : T) mn = std::min(mn, t), mx = std::max(mx, t);
            log_ << "T gas min/max   = " << num(parallel::min(mn)) << ", " << num(parallel::max(mx)) << "\n";
        }
        heConvectionWeights_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressurePRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

int ReactingParcelSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    const auto write = [this] {
        writeFieldsRho();
        cloud_->write(case_.dir() + "/" + io::timeName(time_->value(), case_.control()),
                      case_.control().writePrecision);
    };
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) write();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, write)) break;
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
