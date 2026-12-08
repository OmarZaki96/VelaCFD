// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Electromagnetics solvers of OpenFOAM v1912 (see electromagnetics.hpp).
#include "vela/solvers/electromagnetics.hpp"

#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

const io::Dictionary& readPhysicalProperties(const io::Case& c, const std::string& caseDir) {
    const std::string file = c.constantDir() + "/physicalProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static io::Dictionary d;
    d = io::readDictionary(file, po);
    io::notices().watch(d, file, {});
    return d;
}

// rhoFlux = -k |Sf| snGrad(phi) on every face.
void chargeFlux(const fv::FvView v, label nFaces, scalar k, const scalar* sn, scalar* out) {
    parallel_for(nFaces, VELA_LAMBDA(label f) { out[f] = -k * v.m.magSf[f] * sn[f]; });
}

}  // namespace

// ======================================================== electrostaticFoam

ElectrostaticSolver::ElectrostaticSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "electrostatic", [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    log_ << "Reading physicalProperties\n\n";
    const io::Dictionary& pp = readPhysicalProperties(case_, caseDir);
    epsilon0_ = fv::options_detail::readDimensionedScalar(pp, "epsilon0");
    k_ = fv::options_detail::readDimensionedScalar(pp, "k");

    log_ << "Reading field phi\n\n";
    phiData_ = case_.readField("phi", startTimeName_);
    phi_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, phiData_));
    log_ << "Reading field rho\n\n";
    rhoData_ = case_.readField("rho", startTimeName_);
    rho_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, rhoData_));
    log_ << "Calculating field rhoFlux\n\n";
    ctx_->registry().add(*phi_);
    ctx_->registry().add(*rho_);
    reportNotices(false);
}

const fv::volScalarField* ElectrostaticSolver::findExtraScalarField(const std::string& name) const {
    if (name == phi_->name()) return phi_.get();
    if (name == rho_->name()) return rho_.get();
    return nullptr;
}

void ElectrostaticSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*phi_, phiData_));
    data.push_back(toFieldData(*rho_, rhoData_));
}

void ElectrostaticSolver::reloadExtraFields(const std::string& t) {
    for (fv::volScalarField* f : {phi_.get(), rho_.get()}) {
        const auto g = makeVolField<scalar>(*ctx_, case_.readField(f->name(), t));
        f->internal().assign(g.internalToHost());
        f->boundary().assign(g.boundaryToHost());
    }
}

void ElectrostaticSolver::iterate() {
    clearSolverRecords();
    fv::volScalarField& phi = *phi_;
    fv::volScalarField& rho = *rho_;
    const std::string pn = phi.name(), rn = rho.name();
    const fv::GradScheme gs = schemes_.grad("grad(" + pn + ")");

    // solve(fvm::laplacian(phi) + rho/epsilon0)
    fv::fvScalarMatrix P = fv::fvm::laplacian(scalar(1), phi, schemes_.laplacian("laplacian(" + pn + ")"), gs);
    P.addSource(rho.internal(), -scalar(1) / epsilon0_);
    logSolve(P.solve(linearSolver(pn)));

    // rhoFlux = -k*mesh.magSf()*fvc::snGrad(phi)
    const fv::surfaceScalarField sn = fv::fvc::snGrad(phi, schemes_.snGrad("snGrad(" + pn + ")"), gs);
    fv::surfaceScalarField rhoFlux(*ctx_, "rhoFlux");
    chargeFlux(ctx_->view(), ctx_->nFaces(), k_, sn.values().data(), rhoFlux.values().data());

    // solve(fvm::ddt(rho) + fvm::div(rhoFlux, rho))
    rho.storeOldTime();
    const std::string dn = "div(" + rhoFlux.name() + "," + rn + ")";
    const fv::DivScheme ds = schemes_.div(dn);
    const fv::GradScheme dg =
        ds.interp.gradName.empty() ? schemes_.grad("grad(" + rn + ")") : schemes_.grad(ds.interp.gradName);
    fv::fvScalarMatrix R = fv::fvm::ddt(rho, time_->deltaT(), schemes_.ddt("ddt(" + rn + ")"), time_->deltaT0());
    R += fv::fvm::div(rhoFlux, rho, ds, dg);
    logSolve(R.solve(linearSolver(rn)));
    profileMark("electrostatic");
}

int ElectrostaticSolver::run() {
    log_ << "\nStarting iteration loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Iteration = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        iterate();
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
