// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM "basic" solvers on a given velocity field (scalarTransportFoam).
#include "vela/solvers/basic.hpp"

#include <cmath>
#include <cstdlib>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

// ======================================================= scalarTransportFoam

ScalarTransportSolver::ScalarTransportSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "SIMPLE", [] {
          Setup s;
          s.passive = true;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Tdata_));
    ctx_->registry().add(*T_);

    // OpenFOAM 13's legacy applications read DT from physicalProperties.
    std::string file = case_.constantDir() + "/transportProperties";
    if (!io::fileExists(file) && io::fileExists(case_.constantDir() + "/physicalProperties"))
        file = case_.constantDir() + "/physicalProperties";
    log_ << "Reading " << file.substr(file.find_last_of('/') + 1) << "\n\n";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary tp;
    tp = io::readDictionary(file, po);
    io::notices().watch(tp, file, {});
    log_ << "Reading diffusivity DT\n\n";
    const scalar DT = fv::options_detail::readDimensionedScalar(tp, "DT");
    DT_ = std::make_unique<fv::volScalarField>(ctx, "DT", DT, "calculated");
    reportNotices(false);
}

const io::Dictionary& ScalarTransportSolver::dict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict("SIMPLE");
    return d ? *d : empty;
}

const fv::volScalarField* ScalarTransportSolver::findExtraScalarField(const std::string& name) const {
    return name == T_->name() ? T_.get() : nullptr;
}

void ScalarTransportSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*T_, Tdata_));
}

void ScalarTransportSolver::reloadExtraFields(const std::string& t) {
    const auto f = makeVolField<scalar>(*ctx_, case_.readField(T_->name(), t));
    T_->setInternal(f.internalToHost());
    T_->boundary().assign(f.boundaryToHost());
}

void ScalarTransportSolver::iterate() {
    clearSolverRecords();
    fv::volScalarField& T = *T_;
    T.storeOldTime();
    const label nNonOrth = dict().getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const std::string n = T.name();
    const fv::DivScheme ds = schemes_.div("div(" + phi_->name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    for (label corr = 0; corr <= nNonOrth; ++corr) {
        // fvm::ddt(T) + fvm::div(phi, T) - fvm::laplacian(DT, T) == fvOptions(T)
        fv::fvScalarMatrix M = fv::fvm::ddt(T, time_->deltaT(), schemes_.ddt("ddt(" + n + ")"), time_->deltaT0());
        M += fv::fvm::div(*phi_, T, ds, dg);
        M -= fv::fvm::laplacian(*DT_, T, schemes_.laplacian("laplacian(DT," + n + ")"), gs);
        fvOptions_->addSup(M);
        const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", n, false);
        if (alpha > 0) M.relax(static_cast<scalar>(alpha));
        fvOptions_->constrain(M);
        logSolve(M.solve(linearSolver(n)));
        fvOptions_->correct(T);
    }
    profileMark("scalar transport");
}

bool ScalarTransportSolver::converged() const {
    const io::Dictionary* rc = dict().findDict("residualControl");
    if (!rc || residuals_.empty()) return false;
    bool checked = false, achieved = true;
    for (const auto& [field, res] : residuals_) {
        const io::Entry* e = rc->findEntry(field);
        if (!e || !e->isStream()) continue;
        checked = true;
        achieved = achieved && res < rc->get<scalar>(field);
    }
    return checked && achieved;
}

int ScalarTransportSolver::run() {
    log_ << "\nCalculating scalar transport\n\n";
    scalar mean = 0, co = 0;
    courantNumber(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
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
        const bool done = converged();
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFields();
        }
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime() && !done) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers

// ============================================================ potentialFoam

namespace vela::solvers {

namespace {

// (sqr(u)/(magSqr(u) + s)) & d, OpenFOAM's component order.
VELA_HD inline Vec3 filteredDot(const Vec3& u, scalar s, const Vec3& d) {
    const scalar den = magSqr(u) + s;
    const scalar xx = (u.x * u.x) / den, xy = (u.x * u.y) / den, xz = (u.x * u.z) / den;
    const scalar yy = (u.y * u.y) / den, yz = (u.y * u.z) / den, zz = (u.z * u.z) / den;
    return Vec3{xx * d.x + xy * d.y + xz * d.z, xy * d.x + yy * d.y + yz * d.z, xz * d.x + yz * d.y + zz * d.z};
}

// filteredDot as the Debian v1912 build computes it (validation only): y
// uses the new x in odd entries, z the new x, and the new y in even ones.
inline Vec3 filteredDotAliased(const Vec3& u, scalar s, const Vec3& d, bool odd) {
    const scalar den = magSqr(u) + s;
    const scalar xx = (u.x * u.x) / den, xy = (u.x * u.y) / den, xz = (u.x * u.z) / den;
    const scalar yy = (u.y * u.y) / den, yz = (u.y * u.z) / den, zz = (u.z * u.z) / den;
    const scalar x = xx * d.x + xy * d.y + xz * d.z;
    const scalar y = xy * (odd ? x : d.x) + yy * d.y + yz * d.z;
    return Vec3{x, y, xz * x + yz * (odd ? d.y : y) + zz * d.z};
}

// U = dimensionedVector(Zero): 0 in the cells, and on each patch what
// OpenFOAM's operator= leaves (fixed-value conditions ignore it,
// inletOutlet keeps its inlet value where it is an inlet, the others take
// 0). A free function: CUDA device lambdas cannot live in a constructor.
void zeroVelocity(const fv::FvContext& ctx, fv::volVectorField& U) {
    Vec3* ui = U.internal().data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { ui[c] = Vec3{}; });
    const Array<Vec3> zeros(std::vector<Vec3>(static_cast<std::size_t>(ctx.nBoundaryFaces()), Vec3{}));
    for (label i = 0; i < U.nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        // (OpenFOAM's U = Zero leaves directionMixed conditions as they are:
        // their assignment from a value does nothing)
        const std::string t = pf.type();
        if (t == "pressureInletOutletVelocity" || t == "rotatingPressureInletOutletVelocity" || t == "directionMixed")
            continue;
        pf.assign(zeros.data(), U.boundary().data());
    }
    if (ctx.nGhosts() > 0) U.updateGhosts();
}

}  // namespace

PotentialSolver::Options& PotentialSolver::options() {
    static thread_local Options o;
    return o;
}

PotentialSolver::PotentialSolver(const std::string& caseDir, std::ostream& log)
    : PotentialSolver(caseDir, log, [] {
          Setup s;
          s.passive = true;
          return s;
      }()) {}

PotentialSolver::~PotentialSolver() {
    if (overset_) ctx_->setOverset(nullptr);
}

PotentialSolver::PotentialSolver(const std::string& caseDir, std::ostream& log, Setup setup)
    : IncompressibleSolver(caseDir, log, "potentialFlow", std::move(setup)) {
    const fv::FvContext& ctx = *ctx_;
    const Options& opt = options();
    if (!mrf_->empty()) io::refuse("MRFProperties", "potentialFoam with MRF zones is not implemented");
    fv::volVectorField& U = *U_;
    zeroVelocity(ctx, U);
    if (opt.initialiseUBCs) U.correctBoundaryConditions();
    phi_->values() = fv::fvc::flux(U).values().clone();

    // p: zeroGradient where U is fixed, fixedValue 0 elsewhere.
    std::vector<std::string> pTypes, PhiTypes;
    for (label i = 0; i < U.nPatches(); ++i)
        pTypes.push_back(U.patchField(i).fixesValue() ? "zeroGradient" : "fixedValue");
    log_ << "Constructing pressure field " << opt.pName << "\n\n";
    pPot_ = scalarField(opt.pName, pTypes, pPotData_);
    for (label i = 0; i < pPot_->nPatches(); ++i)
        PhiTypes.push_back(pPot_->patchField(i).fixesValue() ? "fixedValue" : "zeroGradient");
    log_ << "Constructing velocity potential field Phi\n\n";
    Phi_ = scalarField("Phi", PhiTypes, PhiData_);
    reportNotices(false);
}

const io::Dictionary& PotentialSolver::dict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict("potentialFlow");
    return d ? *d : empty;
}

std::unique_ptr<fv::volScalarField> PotentialSolver::scalarField(const std::string& name,
                                                                 const std::vector<std::string>& types,
                                                                 io::FieldData& data) {
    if (case_.hasField(name, startTimeName_)) {
        data = case_.readField(name, startTimeName_);
    } else {
        data = io::FieldData{};
        data.name = name;
        data.className = "volScalarField";
        data.nComponents = 1;
        data.internal = {0.0};
        const auto& patches = ctx_->patches();
        for (std::size_t i = 0; i < patches.size(); ++i) {
            io::PatchFieldData pd;
            pd.name = patches[i].name;
            // A field created on an overset patch takes the overset
            // condition whatever type is asked for (OpenFOAM's patch-type
            // constructor table).
            pd.type = fv::isConstraintPatchType(patches[i].type) || patches[i].type == "overset" ? patches[i].type
                                                                                                : types[i];
            const bool fixed = pd.type == "fixedValue";
            pd.dict = io::parseDictionary("type " + pd.type + ";" + (fixed ? " value uniform 0;" : ""),
                                          name + " (" + pd.name + ")");
            pd.hasValue = fixed;
            if (fixed) pd.value = {0.0};
            data.patches.push_back(std::move(pd));
        }
    }
    return std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, data));
}

label PotentialSolver::refCell(const fv::volScalarField& f, const std::string& prefix, scalar& refValue) const {
    // OpenFOAM setRefCell: <name>RefCell or <name>RefPoint, and <name>RefValue,
    // only when the field needs a reference level.
    refValue = 0;
    if (!f.needReference()) return -1;
    const io::Dictionary& d = dict();
    label cell = -1;
    if (d.found(prefix + "RefCell")) {
        // Decomposed runs: the index is processor 0's cell, as in
        // OpenFOAM; the other processors hold no reference.
        cell = parallel::master() ? d.get<label>(prefix + "RefCell") : -1;
    } else if (d.found(prefix + "RefPoint")) {
        const Vec3 pt = d.get<Vec3>(prefix + "RefPoint");
        const auto& C = mesh_->hostGeometry().cellCentres;
        scalar best = 1e300;
        for (std::size_t c = 0; c < C.size(); ++c) {
            const scalar dd = magSqr(C[c] - pt);
            if (dd < best) {
                best = dd;
                cell = static_cast<label>(c);
            }
        }
        // Decomposed runs: only the processor with the nearest centre keeps
        // it (the lowest rank on a tie), so the level is fixed once.
        if (parallel::active()) {
            const scalar globalBest = parallel::min(best);
            const long long mine = best == globalBest ? parallel::myRank() : parallel::nRanks();
            long long owner = parallel::nRanks();
            for (long long r : parallel::allGather(mine)) owner = std::min(owner, r);
            if (owner != parallel::myRank()) cell = -1;
        }
    } else {
        throw std::runtime_error("fvSolution/potentialFlow: " + f.name() + " needs a reference level; set " + prefix +
                                 "RefCell or " + prefix + "RefPoint, and " + prefix + "RefValue");
    }
    refValue = d.getOrDefault<scalar>(prefix + "RefValue", 0);
    return cell;
}

int PotentialSolver::run() {
    const fv::FvContext& ctx = *ctx_;
    const Options& opt = options();
    const label nc = ctx.nCells();
    const label nNonOrth = dict().getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    fv::volVectorField& U = *U_;
    fv::surfaceScalarField& phi = *phi_;
    fv::volScalarField& Phi = *Phi_;
    scalar PhiRefValue = 0;
    const label PhiRefCell = refCell(Phi, "Phi", PhiRefValue);

    log_ << "\nCalculating potential flow\n";
    if (opt.withFunctionObjects) startFunctionObjects();
    label nCorr = 1;
    if (overset_) {
        // mesh.update(): the motion and the stencil of the moved mesh.
        overset_->setSolving(true);
        moveMesh(false, false);
        overset_->setSolving(false);
        overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
        const overset::CellCellStencil& st = overset_->stencil();
        log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
        overset_->printAnalysis(log_);
        nCorr = dict().getOrDefault<label>("nCorrectors", 1);
    }
    if (pPot_->needReference()) adjustPhi(phi);

    for (label pisoCorr = 1; pisoCorr <= nCorr; ++pisoCorr) {
        // overPotentialFoam: each corrector starts from the flux of U.
        if (overset_) phi.values() = fv::fvc::flux(U).values().clone();
        // Non-orthogonal velocity potential corrector loop.
        for (label corr = 0; corr <= nNonOrth; ++corr) {
            // fvm::laplacian(1, Phi) == fvc::div(phi)
            fv::fvScalarMatrix M =
                fv::fvm::laplacian(scalar(1), Phi, schemes_.laplacian("laplacian(1,Phi)"), schemes_.grad("grad(Phi)"));
            const auto divPhi = fv::fvc::div(phi);
            M.addSource(divPhi.internal(), 1);
            if (PhiRefCell >= 0) M.setReference(PhiRefCell, PhiRefValue);
            logSolve(M.solve(linearSolver("Phi")));
            if (corr == nNonOrth) {
                const auto fl = M.flux();
                scalar* ph = phi.values().data();
                const scalar* f = fl.values().data();
                parallel_for(ctx.nFaces(), VELA_LAMBDA(label i) { ph[i] -= f[i]; });
            }
        }

    // Continuity error = weighted average of |div(phi)|.
    {
        auto divPhi = fv::fvc::div(phi);
        // Overset: the created field interpolates its interpolated cells.
        if (overset_) overset_->interpolate(divPhi.internal().data());
        const scalar* d = divPhi.internal().data();
        const FvMeshView m = ctx.mesh().view();
        scalar sums[2] = {parallel_sum<scalar>(
                              nc, VELA_LAMBDA(label c) { return std::abs(d[c]) * m.V[c]; }),
                          parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; })};
        parallel::sum(sums, 2);
        log_ << "Continuity error = " << num(sums[0] / sums[1]) << "\n";
    }

    // U = reconstruct(phi), then its boundary conditions.
    {
        const auto Ur = fv::fvc::reconstruct(phi);
        U.internal() = Ur.internal().clone();
        U.correctBoundaryConditions();
    }
    {
        const auto fU = fv::fvc::flux(U);
        const scalar* a = fU.values().data();
        const scalar* b = phi.values().data();
        const FvMeshView m = ctx.mesh().view();
        const label nInt = m.nInternalFaces;
        scalar sums[2] = {parallel_sum<scalar>(
                              nInt, VELA_LAMBDA(label f) { return (a[f] - b[f]) * (a[f] - b[f]); }),
                          parallel_sum<scalar>(nInt, VELA_LAMBDA(label f) { return m.magSf[f]; })};
        parallel::sum(sums, 2);
        log_ << "Interpolated velocity error = " << num(std::sqrt(sums[0]) / sums[1]) << "\n";
    }
    }

    std::vector<io::FieldData> data;
    data.push_back(toFieldData(U, Udata_));
    // OpenFOAM 13 always writes phi (v1912 only with -writephi).
    if (opt.writephi || overset_ || io::foundationDialect()) data.push_back(toFieldData(phi, dimensions(0, 3, -1)));
    if (opt.writePhi) data.push_back(toFieldData(Phi, PhiData_));

    // Approximate pressure from the Euler equation.
    if (opt.writep) {
        log_ << "\nCalculating approximate pressure field\n";
        fv::volScalarField& p = *pPot_;
        scalar pRefValue = 0;
        const label pRefCell = refCell(p, "p", pRefValue);
        // F = sqr(U)/(magSqr(U) + SMALL*average(magSqr(U))) (flow-direction filter)
        const label nb = ctx.nBoundaryFaces();
        const Vec3* ui = U.internal().data();
        const Vec3* ub = U.boundary().data();
        scalar avg = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return magSqr(ui[c]); });
        avg = parallel::sum(avg) / static_cast<scalar>(parallel::sum(static_cast<scalar>(nc)));
        const scalar small = scalar(1e-15) * avg;
        fv::DivScheme dsU = schemes_.div("div(phi,U)");
        // Overset: fvc::div's and surfaceIntegrate's results interpolate their
        // interpolated cells; "bounded" subtracts surfaceIntegrate(phi) U
        // after both are interpolated.
        const bool boundedOverset = overset_ && dsU.bounded;
        if (boundedOverset) dsU.bounded = false;
        auto divPhiU = fv::fvc::div(phi, U, dsU, schemes_.grad("grad(U)"));
        if (overset_) overset_->interpolate(divPhiU.internal().data());
        if (boundedOverset) {
            auto sI = fv::fvc::div(phi);
            overset_->interpolate(sI.internal().data());
            const scalar* si = sI.internal().data();
            const scalar* sb = sI.boundary().data();
            Vec3* di = divPhiU.internal().data();
            Vec3* db = divPhiU.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { di[c] -= si[c] * ui[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { db[b] -= sb[b] * ub[b]; });
        }
        // F & div(phi, U) on cells and boundary faces.
        fv::volVectorField FdivU(ctx, "(F&div(phi,U))", Vec3{}, "calculated");
        {
            const Vec3* di = divPhiU.internal().data();
            const Vec3* db = divPhiU.boundary().data();
            Vec3* oi = FdivU.internal().data();
            Vec3* ob = FdivU.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = filteredDot(ui[c], small, di[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = filteredDot(ub[b], small, db[b]); });
            if (const char* e = std::getenv("VELA_EMULATE_V1912_ALIASING"); e && std::string(e) == "3d") {
                // Validation only: the Debian v1912 build's symmTensor &
                // vector writes into the vector while reading it (the "3d"
                // pattern of fvc::reconstruct), in the cells and patch by
                // patch.
                const auto uih = U.internal().toHost();
                const auto dih = divPhiU.internal().toHost();
                const auto ubh = U.boundary().toHost();
                const auto dbh = divPhiU.boundary().toHost();
                std::vector<Vec3> oih = FdivU.internal().toHost();
                std::vector<Vec3> obh = FdivU.boundary().toHost();
                for (label c = 0; c < nc; ++c) oih[c] = filteredDotAliased(uih[c], small, dih[c], c % 2 == 1);
                for (label i = 0; i < U.nPatches(); ++i) {
                    const label b0 = U.patchField(i).boundaryStart();
                    for (label k = 0; k < U.patchField(i).size(); ++k)
                        obh[b0 + k] = filteredDotAliased(ubh[b0 + k], small, dbh[b0 + k], k % 2 == 1);
                }
                FdivU.internal().assign(oih);
                FdivU.boundary().assign(obh);
            }
            if (ctx.nGhosts() > 0) FdivU.updateGhosts();
        }
        // div(div(phi,U)): Gauss linear divergence of the filtered field.
        auto divDivUU = fv::fvc::div(fv::fvc::interpolate(FdivU));
        if (overset_) overset_->interpolate(divDivUU.internal().data());
        for (label corr = 0; corr <= nNonOrth; ++corr) {
            // fvm::laplacian(p) + divDivUU
            fv::fvScalarMatrix M = fv::fvm::laplacian(scalar(1), p, schemes_.laplacian("laplacian(" + p.name() + ")"),
                                                      schemes_.grad("grad(" + p.name() + ")"));
            M.addSource(divDivUU.internal(), -1);
            if (pRefCell >= 0) M.setReference(pRefCell, pRefValue);
            logSolve(M.solve(linearSolver(p.name())));
        }
        data.push_back(toFieldData(p, pPotData_));
    }
    std::vector<const io::FieldData*> ptrs;
    for (const auto& d : data) ptrs.push_back(&d);
    case_.setTimePrecision(time_->control().timePrecision);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT(), time_->writtenDeltaT0());

    if (opt.withFunctionObjects) endFunctionObjects();
    reportNotices(true);
    logExecutionTime();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers

namespace vela::solvers {

bool emulateV1912Aliasing() {
    const char* e = std::getenv("VELA_EMULATE_V1912_ALIASING");
    return e && *e && std::string(e) != "0";
}

NonNewtonianIcoSolver::NonNewtonianIcoSolver(const std::string& caseDir, std::ostream& log)
    : NonNewtonianIcoSolver(caseDir, log, Setup{}) {}

NonNewtonianIcoSolver::NonNewtonianIcoSolver(const std::string& caseDir, std::ostream& log, const Setup& setup)
    : PimpleSolver(caseDir, log, setup) {
    viscosityAtStepStart_ = true;
    // OpenFOAM's nonNewtonianIcoFoam reads no turbulence model.
    if (turbulenceProps_->simulationType != "laminar")
        io::refuse(turbulenceProps_->file, "nonNewtonianIcoFoam is laminar: simulationType " +
                                               turbulenceProps_->simulationType + " is not used by it");
}

IcoSolver::IcoSolver(const std::string& caseDir, std::ostream& log) : IcoSolver(caseDir, log, Setup{}) {}

IcoSolver::IcoSolver(const std::string& caseDir, std::ostream& log, const Setup& setup)
    : NonNewtonianIcoSolver(caseDir, log, setup) {
    if (turbulence_->nuField())
        io::refuse("transportProperties",
                   "icoFoam reads a constant nu: use nonNewtonianIcoFoam for transportModel " + transportProps_->model);
}

fv::fvVectorMatrix NonNewtonianIcoSolver::momentumStress(fv::volVectorField& U) {
    const fv::FvContext& ctx = U.context();
    const fv::GradScheme gU = schemes_.grad("grad(" + U.name() + ")");
    const fv::volScalarField* nuF = turbulence_->nuField();
    if (!nuF) {
        // Newtonian: grad(nu) = 0.
        return -fv::fvm::laplacian(turbulence_->nu(), U, schemes_.laplacian("laplacian(nu," + U.name() + ")"), gU);
    }
    fv::volScalarField& nu = const_cast<fv::volScalarField&>(*nuF);
    fv::fvVectorMatrix M = -fv::fvm::laplacian(nu, U, schemes_.laplacian("laplacian(nu," + U.name() + ")"), gU);
    // - (grad(U) & grad(nu)): (grad U)_ij (grad nu)_j, explicit.
    const auto gradU = fv::fvc::grad(U, gU);
    const auto gradNu = fv::fvc::grad(*nuF, schemes_.grad("grad(nu)"));
    Array<Vec3> s(ctx.nCells());
    {
        const Tensor* g = gradU.internal().data();
        const Vec3* n = gradNu.internal().data();
        Vec3* o = s.data();
        const bool alias = emulateV1912Aliasing();
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                const Tensor& t = g[c];
                const Vec3& v = n[c];
                if (alias && c % 2 == 1) {
                    // The Debian v1912 build's vectorised loop, whose result
                    // reuses grad(nu)'s storage: y and z use the new x (and y).
                    const scalar x = t.xx * v.x + t.xy * v.y + t.xz * v.z;
                    const scalar y = t.yx * x + t.yy * v.y + t.yz * v.z;
                    const scalar z = t.zx * x + t.zy * y + t.zz * v.z;
                    o[c] = Vec3{x, y, z};
                } else {
                    o[c] = Vec3{t.xx * v.x + t.xy * v.y + t.xz * v.z, t.yx * v.x + t.yy * v.y + t.yz * v.z,
                                t.zx * v.x + t.zy * v.y + t.zz * v.z};
                }
            });
    }
    M.addSource(s, 1);
    return M;
}

}  // namespace vela::solvers

namespace vela::solvers {

PorousSimpleSolver::PorousSimpleSolver(const std::string& caseDir, std::ostream& log) : SimpleSolver(caseDir, log) {
    porous_ = true;
    const std::string file = case_.constantDir() + "/porosityProperties";
    if (!io::fileExists(file)) return;  // OpenFOAM: no zones
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const io::Dictionary pd = io::readDictionary(file, po);
    for (const io::Entry* e : pd.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& zd = e->dict();
        // Each zone is an explicitPorositySource on its cellZone (the same
        // DarcyForchheimer, fixedCoeff and powerLaw models and coordinate
        // systems), applied after the momentum relaxation.
        io::Dictionary coeffs(zd);
        coeffs.setText("selectionMode", "cellZone");
        auto d = std::make_unique<io::Dictionary>();
        d->setText("active", zd.getOrDefault<bool>("active", true) ? "true" : "false");
        d->set("explicitPorositySourceCoeffs", std::move(coeffs));
        log_ << "Porosity region " << e->keyword() << ":\n";
        zones_.push_back(fv::makeSourceOption(e->keyword(), "explicitPorositySource", *d, *optionsHost_));
        zoneDicts_.push_back(std::move(d));
    }
    const io::Dictionary* simple = case_.fvSolution().findDict("SIMPLE");
    bool active = false;
    for (const auto& z : zones_) active = active || z->isActive();
    if (active) {
        nUCorr_ = simple ? simple->getOrDefault<label>("nUCorrectors", 0) : 0;
        if (nUCorr_ > 0) {
            // The boundary values of trTU are those of the face cells
            // without the resistance; across coupled patches (cyclic,
            // processor: ghost cells) OpenFOAM interpolates trTU itself.
            log_ << "Using pressure implicit porosity\n";
        } else {
            nUCorr_ = 0;
            log_ << "Using pressure explicit porosity\n";
        }
    }
}

PorousSimpleSolver::~PorousSimpleSolver() = default;

namespace {
// inv(t) of a symmetric tensor, with the operation order of OpenFOAM's
// tensor inv (adjugate over the determinant), so results agree to the
// last bit.
VELA_HD inline SymmTensor invV1912(const SymmTensor& s) {
    const scalar xx = s.xx, xy = s.xy, xz = s.xz, yx = s.xy, yy = s.yy, yz = s.yz, zx = s.xz, zy = s.yz, zz = s.zz;
    const scalar d = xx * yy * zz + xy * yz * zx + xz * yx * zy - xx * yz * zy - xy * yx * zz - xz * yy * zx;
    return SymmTensor{(yy * zz - zy * yz) / d, (xz * zy - xy * zz) / d, (xy * yz - xz * yy) / d,
                      (xx * zz - xz * zx) / d, (yx * xz - xx * yz) / d, (xx * yy - yx * xy) / d};
}
}  // namespace

void PorousSimpleSolver::addMomentumResistance(fv::fvVectorMatrix& UEqn) {
    if (nUCorr_ == 0) {
        for (const auto& z : zones_)
            if (z->isActive()) z->addSup(UEqn, 0);
        return;
    }
    // TU = tensor(I)*A plus the zones' resistance; trTU = inv(TU). The
    // matrix itself is left as it is (before fvOptions.constrain, as
    // OpenFOAM). The boundary values are inv(I*A) of the face cells:
    // tensor(I)*A has calculated patches holding I*A of the extrapolated A,
    // to which the resistance is not added.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const Array<scalar> A = UEqn.A();
    Array<SymmTensor> TU(nc);
    {
        const scalar* pa = A.data();
        SymmTensor* t = TU.data();
        parallel_for(nc, VELA_LAMBDA(label c) { t[c] = SymmTensor{pa[c], 0, 0, pa[c], 0, pa[c]}; });
    }
    for (const auto& z : zones_)
        if (z->isActive()) z->addResistance(*U_, TU);
    if (!trTU_) trTU_ = std::make_unique<fv::VolField<SymmTensor>>(ctx, "rAU", SymmTensor{}, "calculated");
    const fv::FvView v = ctx.view();
    const scalar* pa = A.data();
    const SymmTensor* t = TU.data();
    SymmTensor* ri = trTU_->internal().data();
    SymmTensor* rb = trTU_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ri[c] = invV1912(t[c]); });
    trTU_->updateGhosts();  // the neighbour cells' inv(TU), resistance included
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            const scalar a = pa[v.m.owner[v.m.nInternalFaces + b]];
            rb[b] = invV1912(SymmTensor{a, 0, 0, a, 0, a});
        });
}

}  // namespace vela::solvers
