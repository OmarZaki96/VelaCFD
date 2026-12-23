// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// acousticFoam (OpenFOAM v2412): the acoustic pressure wave equation
//   d2dt2(pa) - sqr(c0)*fvc::laplacian(pa) = 0
// with the Euler d2dt2 scheme (time levels pa, pa_0 and pa_0_0; at the
// first step the older levels are the initial field and deltaT0 = deltaT).
#include <algorithm>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/basic.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// Euler d2dt2 on a static mesh (OpenFOAM EulerD2dt2Scheme::fvmD2dt2):
// diag = coefft rDeltaT2 V, source = rDeltaT2 V (coefft0 pa0 - coefft00 pa00).
void d2dt2Kernel(label n, const scalar* V, scalar diagCoeff, scalar r, scalar c0, scalar c00, const scalar* f0,
                 const scalar* f00, scalar* diag, scalar* src) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            diag[c] += diagCoeff * V[c];
            src[c] += (r * V[c]) * (c0 * f0[c] - c00 * f00[c]);
        });
}

// The matrix is diagonal (the Laplacian is explicit): OpenFOAM's
// diagonalSolver, psi = source/diag.
void diagonalSolveKernel(label n, const scalar* diag, const scalar* src, scalar* psi) {
    parallel_for(n, VELA_LAMBDA(label c) { psi[c] = src[c] / diag[c]; });
}

// sqr(c0)*lap: the explicit wave term per unit volume.
void scaleKernel(label n, scalar a, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label c) { x[c] = a * x[c]; });
}

// max(deltaCoeffs)*c0*deltaT over all faces (OpenFOAM's max of a surface
// field includes the boundary values; empty patches have none).
scalar maxDeltaCoeff(const FvMeshView m, label f0, label n) {
    return parallel_max<scalar>(
        n, VELA_LAMBDA(label k) { return m.deltaCoeffs[f0 + k]; }, scalar(0));
}

void markAllUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAllUsed(e->dict());
    }
}

}  // namespace

AcousticSolver::AcousticSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    const io::Dictionary* pimple = case_.fvSolution().findDict("PIMPLE");
    if (!pimple) throw std::runtime_error(case_.dir() + "/system/fvSolution: acousticFoam needs a PIMPLE dictionary");
    solvePrimary_ = pimple->getOrDefault<bool>("solvePrimaryRegion", true);
    nCorr_ = std::max<label>(pimple->getOrDefault<label>("nCorrectors", 1), 1);
    // pimpleControl reads the outer and non-orthogonal corrector counts
    // too (acousticFoam's loop runs only the correctors).
    (void)pimple->getOrDefault<label>("nOuterCorrectors", 1);
    (void)pimple->getOrDefault<label>("nNonOrthogonalCorrectors", 0);

    log_ << "\nReading transportProperties\n";
    const std::string file = case_.constantDir() + "/transportProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary tp;
    tp = io::readDictionary(file, po);
    io::notices().watch(tp, file, {});
    c0_ = fv::options_detail::readDimensionedScalar(tp, "c0");
    (void)fv::options_detail::readDimensionedScalar(tp, "rho");  // read, as OpenFOAM, but unused

    log_ << "\nReading pa\n";
    paData_ = case_.readField("pa", startTimeName_);
    if (case_.hasField("pa_0", startTimeName_))
        io::refuse("restart", "acousticFoam restart from " + startTimeName_ +
                                  "/pa_0 (the older time levels of pa) is not supported yet");
    pa_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, paData_));
    if (fv::relaxFactor(case_.fvSolution(), "equations", "pa", false) > 0 ||
        fv::relaxFactor(case_.fvSolution(), "equations", "pa", true) > 0)
        io::notices().ignored(case_.fvSolution(), "relaxationFactors",
                              "the pa equation of acousticFoam is not relaxed (OpenFOAM v2412 stops: its matrix has "
                              "no off-diagonal coefficients)");
    // The pa solver controls are read (and unused: the matrix is diagonal).
    if (const io::Dictionary* sv = case_.fvSolution().findDict("solvers")) markAllUsed(*sv);
    ctx_->registry().add(*pa_);

    // createRegionControls.H: the largest acoustic Courant number.
    const FvMeshView m = ctx.mesh().view();
    scalar dc = maxDeltaCoeff(m, 0, m.nInternalFaces);
    for (label i = 0; i < pa_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = pa_->patchField(i);
        if (pf.size() == 0 || pf.isEmpty()) continue;
        dc = std::max(dc, maxDeltaCoeff(m, pf.start(), pf.size()));
    }
    const double maxCo = parallel::max(dc) * c0_ * time_->deltaT();
    log_ << "Max acoustic Courant Number = " << num(maxCo) << "\n";
    reportNotices(false);
}

const fv::volScalarField* AcousticSolver::findExtraScalarField(const std::string& name) const {
    return name == pa_->name() ? pa_.get() : nullptr;
}

void AcousticSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*pa_, paData_));
}

void AcousticSolver::iterate() {
    clearSolverRecords();
    fv::volScalarField& pa = *pa_;
    pa.storeOldTime();
    const std::string n = pa.name();
    const auto d2 = schemes_.entry("d2dt2Schemes", "d2dt2(" + n + ")");
    if (d2 != "Euler") io::refuse("d2dt2Schemes", "d2dt2(" + n + ") " + d2 + " (Euler is supported)");
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    const fv::LaplacianScheme ls = schemes_.laplacian("laplacian(" + n + ")");
    const label nc = ctx_->nCells();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar dt0 = static_cast<scalar>(time_->deltaT0());
    const scalar coefft = (dt + dt0) / (scalar(2) * dt);
    const scalar coefft00 = (dt + dt0) / (scalar(2) * dt0);
    const scalar coefft0 = coefft + coefft00;
    const scalar rDeltaT2 = scalar(4) / ((dt + dt0) * (dt + dt0));
    // At the first step the old-old level is the initial field.
    const scalar* f0 = pa.oldTime().data();
    const scalar* f00 = pa.nOldTimes() >= 2 ? pa.oldOldTime().data() : f0;
    const scalar c0sq = c0_ * c0_;
    for (label corr = 0; corr < nCorr_; ++corr) {
        if (!solvePrimary_) {
            pa.correctBoundaryConditions();
            continue;
        }
        // GCC evaluates OpenFOAM's `fvm::d2dt2(pa) - sqr(c0)*fvc::laplacian(pa)`
        // right to left: the Laplacian sees the boundary coefficients before
        // the matrix constructor updates them.
        fv::volScalarField lap = fv::fvc::laplacian(scalar(1), pa, ls, gs);
        scaleKernel(nc, c0sq, lap.internal().data());
        fv::fvScalarMatrix M(pa);
        d2dt2Kernel(nc, ctx_->view().m.V, coefft * rDeltaT2, rDeltaT2, coefft0, coefft00, f0, f00,
                    M.ldu().diag().data(), M.source().data());
        M.addSource(lap.internal(), 1);  // - sqr(c0)*fvc::laplacian(pa)
        // No relaxation: OpenFOAM v2412 stops relaxing a matrix without
        // off-diagonal coefficients (reported at construction).
        diagonalSolveKernel(nc, M.ldu().diag().data(), M.source().data(), pa.internal().data());
        pa.correctBoundaryConditions();
        log_ << "diagonal:  Solving for " << n << ", Initial residual = 0, Final residual = 0, No Iterations 0\n";
    }
    profileMark("acoustic");
}

int AcousticSolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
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
