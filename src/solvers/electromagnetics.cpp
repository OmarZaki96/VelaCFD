// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Electromagnetics solvers of OpenFOAM v1912 (see electromagnetics.hpp).
#include "vela/solvers/electromagnetics.hpp"

#include <cmath>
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

// s = a |B|^2 (cells and boundary faces).
void scaledMagSqr(label n, scalar a, const Vec3* B, scalar* s) {
    parallel_for(n, VELA_LAMBDA(label i) { s[i] = a * magSqr(B[i]); });
}
// X = a B.
void scaledVector(label n, scalar a, const Vec3* B, Vec3* X) {
    parallel_for(n, VELA_LAMBDA(label i) { X[i] = a * B[i]; });
}
// out = 1/A (cells).
void reciprocal(label n, const scalar* A, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = scalar(1) / A[i]; });
}
// phiB -= flux
void subtractFlux(label n, const scalar* f, scalar* phiB) {
    parallel_for(n, VELA_LAMBDA(label i) { phiB[i] -= f[i]; });
}

// sumV = sum V, sumErr = sum |d| V over the cells of all processes.
void volumeWeightedAbsSum(const fv::FvView v, label nCells, const scalar* d, scalar& sumV, scalar& sumErr) {
    sumV = parallel_sum_global<scalar>(nCells, VELA_LAMBDA(label c) { return v.m.V[c]; });
    sumErr = parallel_sum_global<scalar>(nCells, VELA_LAMBDA(label c) { return v.m.V[c] * (d[c] < 0 ? -d[c] : d[c]); });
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

// ================================================================== mhdFoam

MhdSolver::MhdSolver(const std::string& caseDir, std::ostream& log) : IcoSolver(caseDir, log) {
    const fv::FvContext& ctx = *ctx_;
    const io::Dictionary& tp = transportProps_->dict;
    const scalar rho = fv::options_detail::readDimensionedScalar(tp, "rho");
    const scalar mu = fv::options_detail::readDimensionedScalar(tp, "mu");
    const scalar sigma = fv::options_detail::readDimensionedScalar(tp, "sigma");
    DB_ = scalar(1) / (mu * sigma);
    DBU_ = scalar(1) / (scalar(2) * mu * rho);

    log_ << "Reading field pB\n\n";
    pBdata_ = case_.readField("pB", startTimeName_);
    pB_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pBdata_));
    log_ << "Reading field B\n\n";
    Bdata_ = case_.readField("B", startTimeName_);
    B_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, Bdata_));
    if (case_.hasField("phiB", startTimeName_)) {
        log_ << "Reading face flux phiB\n\n";
        phiB_ =
            std::make_unique<fv::surfaceScalarField>(makeSurfaceField(ctx, case_.readField("phiB", startTimeName_)));
    } else {
        log_ << "Calculating face flux phiB\n\n";
        phiB_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*B_));
    }
    ctx_->registry().add(*pB_);
    ctx_->registry().add(*B_);
    reportNotices(false);
}

const fv::volScalarField* MhdSolver::findExtraScalarField(const std::string& name) const {
    if (name == pB_->name()) return pB_.get();
    return nullptr;
}

void MhdSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*pB_, pBdata_));
    data.push_back(toFieldData(*B_, Bdata_));
    io::DimensionSet d = Bdata_.dimensions;
    d.exponents[1] += 2;  // B*area
    io::FieldData f = toFieldData(*phiB_, d);
    f.name = "phiB";
    data.push_back(std::move(f));
}

void MhdSolver::addMomentumResistance(fv::fvVectorMatrix& UEqn) {
    // - fvc::div(phiB, 2.0*DBU*B) + fvc::grad(DBU*magSqr(B))
    const fv::FvContext& ctx = *ctx_;
    const fv::volVectorField& B = *B_;
    fv::volVectorField X(ctx, "((2*DBU)*B)", Vec3{}, "calculated");
    scaledVector(ctx.nCells(), 2 * DBU_, B.internal().data(), X.internal().data());
    scaledVector(ctx.nBoundaryFaces(), 2 * DBU_, B.boundary().data(), X.boundary().data());
    X.updateGhosts();
    fv::volScalarField s(ctx, "(DBU*magSqr(B))", scalar(0), "calculated");
    scaledMagSqr(ctx.nCells(), DBU_, B.internal().data(), s.internal().data());
    scaledMagSqr(ctx.nBoundaryFaces(), DBU_, B.boundary().data(), s.boundary().data());
    s.updateGhosts();
    const fv::DivScheme ds = schemes_.div("div(phiB," + X.name() + ")");
    const auto divX = fv::fvc::div(*phiB_, X, ds, schemes_.grad("grad(" + X.name() + ")"));
    const auto gradS = fv::fvc::grad(s, schemes_.grad("grad(" + s.name() + ")"));
    UEqn.addSource(divX.internal(), scalar(1));
    UEqn.addSource(gradS.internal(), scalar(-1));
}

void MhdSolver::step() {
    IcoSolver::step();
    solveInduction();
}

void MhdSolver::solveInduction() {
    const fv::FvContext& ctx = *ctx_;
    fv::volVectorField& B = *B_;
    fv::volScalarField& pB = *pB_;
    fv::surfaceScalarField& phiB = *phiB_;
    static const io::Dictionary empty;
    const io::Dictionary* bd = case_.fvSolution().findDict("BPISO");
    const io::Dictionary& d = bd ? *bd : empty;
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const label nNonOrth = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const std::string bn = B.name(), pn = pB.name();
    B.storeOldTime();
    for (label corr = 1; corr <= nCorr; ++corr) {
        // fvm::ddt(B) + fvm::div(phi, B) - fvc::div(phiB, U) - fvm::laplacian(DB, B)
        const fv::DivScheme dsB = schemes_.div("div(phi," + bn + ")");
        const fv::DivScheme dsU = schemes_.div("div(phiB," + U_->name() + ")");
        const fv::GradScheme gB = schemes_.grad("grad(" + bn + ")");
        fv::fvVectorMatrix BEqn = fv::fvm::ddt(B, time_->deltaT(), schemes_.ddt("ddt(" + bn + ")"), time_->deltaT0());
        BEqn += fv::fvm::div(*phi_, B, dsB, dsB.interp.gradName.empty() ? gB : schemes_.grad(dsB.interp.gradName));
        const auto divU = fv::fvc::div(phiB, *U_, dsU, schemes_.grad("grad(" + U_->name() + ")"));
        BEqn.addSource(divU.internal(), scalar(1));
        BEqn -= fv::fvm::laplacian(DB_, B, schemes_.laplacian("laplacian(DB," + bn + ")"), gB);
        logSolve(BEqn.solve(linearSolver(bn)));

        // rABf = interpolate(1/BEqn.A()) (A extrapolated to the boundary)
        fv::volScalarField rAB(ctx, "rAB", scalar(0), "zeroGradient");
        {
            const Array<scalar> A = BEqn.A();
            reciprocal(ctx.nCells(), A.data(), rAB.internal().data());
            rAB.correctBoundaryConditions();
        }
        const fv::surfaceScalarField rABf = fv::fvc::interpolate(rAB);
        phiB = fv::fvc::flux(B);
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            // fvm::laplacian(rABf, pB) == fvc::div(phiB)
            fv::fvScalarMatrix pBEqn = fv::fvm::laplacian(rABf, pB, schemes_.laplacian("laplacian(rABf," + pn + ")"),
                                                          schemes_.grad("grad(" + pn + ")"));
            const auto divPhiB = fv::fvc::div(phiB);
            pBEqn.addSource(divPhiB.internal(), scalar(1));
            const bool finalInner = corr == nCorr && nonOrth == nNonOrth;
            logSolve(pBEqn.solve(linearSolver(finalInner ? pn + "Final" : pn)));
            if (nonOrth == nNonOrth) {
                const fv::surfaceScalarField f = pBEqn.flux();
                subtractFlux(ctx.nFaces(), f.values().data(), phiB.values().data());
            }
        }
        // magneticFieldErr.H
        const auto divPhiB = fv::fvc::div(phiB);
        scalar sumV = 0, sumErr = 0;
        volumeWeightedAbsSum(ctx.view(), ctx.nCells(), divPhiB.internal().data(), sumV, sumErr);
        log_ << "magnetic flux divergence error = " << num(time_->deltaT() * sumErr / sumV) << "\n";
    }
    profileMark("induction");
}

}  // namespace vela::solvers
