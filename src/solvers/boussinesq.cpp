// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Boussinesq buoyant solvers (vela/solvers/boussinesq.hpp), OpenFOAM
// buoyantBoussinesqSimpleFoam / buoyantBoussinesqPimpleFoam.
#include "vela/solvers/boussinesq.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/steady_residual_notice.hpp"

namespace vela::solvers {

namespace {

fv::volScalarField calcField(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// Thermal sublayer of the Jayatilleke wall function: P(Pr/Prt) and the
// thermal y+ where the linear and logarithmic profiles meet (Newton
// iterations from 11, at most 10, to within 0.01, as OpenFOAM).
VELA_HD inline scalar jayatillekeP(scalar Prat) {
    return scalar(9.24) * (std::pow(Prat, scalar(0.75)) - scalar(1)) *
           (scalar(1) + scalar(0.28) * std::exp(scalar(-0.007) * Prat));
}
VELA_HD inline scalar jayatillekeYPlusTherm(scalar P, scalar Prat, scalar kappa, scalar E) {
    constexpr scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
    scalar ypt = 11;
    for (int i = 0; i < 10; ++i) {
        const scalar f = ypt - (std::log(E * ypt) / kappa + P) / Prat;
        const scalar df = scalar(1) - scalar(1) / (ypt * kappa * Prat);
        const scalar yptNew = ypt - f / df;
        if (yptNew < vSmall) return 0;
        if (std::abs(yptNew - ypt) < scalar(0.01)) return yptNew;
        ypt = yptNew;
    }
    return ypt;
}

// f += shift on cells and boundary faces. A free function because nvcc does
// not allow device lambdas in constructors.
void shiftField(fv::volScalarField& f, label nc, label nb, scalar shift) {
    scalar* fi = f.internal().data();
    scalar* fb = f.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { fi[i] += shift; });
    parallel_for(nb, VELA_LAMBDA(label i) { fb[i] += shift; });
}

}  // namespace

BoussinesqSolver::BoussinesqSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm)
    : IncompressibleSolver(caseDir, log, algorithm, [] {
          Setup s;
          s.pressureName = "p_rgh";
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;

    // Thermophysical constants (readTransportProperties.H).
    const io::Dictionary& tp = transportProps_->dict;
    beta_ = fv::options_detail::readDimensionedScalar(tp, "beta");
    TRef_ = fv::options_detail::readDimensionedScalar(tp, "TRef");
    Pr_ = fv::options_detail::readDimensionedScalar(tp, "Pr");
    Prt_ = fv::options_detail::readDimensionedScalar(tp, "Prt");
    if (nuIsField_)
        io::refuse("transportModel", transportProps_->file + ": transport model " + transportProps_->model +
                                         " is not implemented for the Boussinesq solvers (Newtonian only)");

    refuseRadiation();

    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Tdata_));
    ctx_->registry().add(*T_);

    // rhok = 1 - beta (T - TRef).
    rhok_ = std::make_unique<fv::volScalarField>(calcField(ctx, "rhok"));
    updateRhok();
    ctx_->registry().add(*rhok_);

    log_ << "Reading field alphat\n\n";
    alphatData_ = case_.readField("alphat", startTimeName_);
    alphat_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alphatData_));
    for (label i = 0; i < alphat_->nPatches(); ++i) {
        const io::PatchFieldData& pd = alphatData_.patches[static_cast<std::size_t>(i)];
        if (pd.type == "alphatJayatillekeWallFunction") {
            if (!isWallPatchType(ctx.patches()[i].type))
                throw std::runtime_error("alphat patch " + ctx.patches()[i].name +
                                         ": alphatJayatillekeWallFunction needs a patch of type wall, not " +
                                         ctx.patches()[i].type);
            JayatillekePatch jp{i, static_cast<scalar>(pd.dict.get<double>("Prt")),
                                static_cast<scalar>(pd.dict.getOrDefault<double>("kappa", 0.41)),
                                static_cast<scalar>(pd.dict.getOrDefault<double>("E", 9.8))};
            jayatilleke_.push_back(jp);
        } else if (pd.type == "atmAlphatkWallFunction" && io::v2412Dialect()) {
            if (!isWallPatchType(ctx.patches()[i].type))
                throw std::runtime_error("alphat patch " + ctx.patches()[i].name +
                                         ": atmAlphatkWallFunction needs a patch of type wall, not " +
                                         ctx.patches()[i].type);
            const std::string t = "alphat patch " + ctx.patches()[i].name + ": atmAlphatkWallFunction";
            AtmAlphatkPatch ap;
            ap.patchi = i;
            ap.Cmu = static_cast<scalar>(pd.dict.getOrDefault<double>("Cmu", 0.09));
            ap.kappa = static_cast<scalar>(pd.dict.getOrDefault<double>("kappa", 0.41));
            if (!(ap.Cmu >= scalar(1e-15)) || !(ap.kappa >= scalar(1e-15)))
                throw std::runtime_error(t + ": Cmu and kappa must be positive");
            ap.Pr = fv::Function1<scalar>::New("Pr", pd.dict)->value(time_ ? time_->value() : 0.0);
            const label n = ctx.patches()[i].size;
            const std::vector<double> prt =
                io::readPatchFunction1Constant(pd.dict, "Prt", 1, static_cast<std::size_t>(n));
            const std::vector<double> z0 =
                io::readPatchFunction1Constant(pd.dict, "z0", 1, static_cast<std::size_t>(n));
            ap.Prt.assign(std::vector<scalar>(prt.begin(), prt.end()));
            ap.z0.assign(std::vector<scalar>(z0.begin(), z0.end()));
            atmAlphatk_.push_back(std::move(ap));
        } else if (pd.type.find("alphat") != std::string::npos) {
            io::refuse("bc", "alphat patch " + ctx.patches()[i].name + ": " + pd.type +
                                 " is not implemented (alphatJayatillekeWallFunction is)");
        }
    }
    if (!jayatilleke_.empty() || !atmAlphatk_.empty()) {
        wallY_.assign(models::nearWallDistance(*polyMesh_, ctx.mesh().hostGeometry().cellCentres));
        yPlusB_.resize(ctx.nBoundaryFaces());
    }
    ctx_->registry().add(*alphat_);

    readGravity();
    log_ << "Calculating field g.h\n\n";
    makeGh();

    // p = p_rgh + rhok gh, shifted to pRefValue at pRefCell when p_rgh has
    // no fixed level (p_rgh itself is left as read).
    pStatic_ = std::make_unique<fv::volScalarField>(calcField(ctx, "p"));
    updateStaticPressure(false);
    if (p_->needReference()) {
        const scalar shift = pRefValue_ - cellValue(*pStatic_, pRefCell_);
        shiftField(*pStatic_, ctx.nCells(), ctx.nBoundaryFaces(), shift);
        if (ctx.nGhosts() > 0) pStatic_->updateGhosts();
    }
    ctx_->registry().add(*pStatic_);
    reportNotices(false);
    mem::synchronize();
}

BoussinesqSolver::~BoussinesqSolver() = default;

const io::Dictionary& BoussinesqSolver::algorithmDict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    return d ? *d : empty;
}

const fv::volScalarField* BoussinesqSolver::findExtraScalarField(const std::string& name) const {
    if (T_ && name == "T") return T_.get();
    if (rhok_ && name == "rhok") return rhok_.get();
    if (alphat_ && name == "alphat") return alphat_.get();
    if (pStatic_ && name == "p") return pStatic_.get();
    return nullptr;
}

void BoussinesqSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*T_, Tdata_));
    data.push_back(toFieldData(*alphat_, alphatData_));
    data.push_back(toFieldData(*pStatic_, dimensions(0, 2, -2), "calculated"));
}

void BoussinesqSolver::reloadExtraFields(const std::string& t) {
    auto load = [&](fv::volScalarField& field) {
        if (!case_.hasField(field.name(), t)) return;
        const auto f = makeVolField<scalar>(*ctx_, case_.readField(field.name(), t));
        field.setInternal(f.internalToHost());
        field.boundary().assign(f.boundaryToHost());
    };
    load(*T_);
    load(*alphat_);
    if (pStatic_) load(*pStatic_);
    updateRhok();
}

void BoussinesqSolver::updateRhok() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar b = beta_, t0 = TRef_;
    const scalar* ti = T_->internal().data();
    const scalar* tb = T_->boundary().data();
    scalar* ri = rhok_->internal().data();
    scalar* rb = rhok_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = scalar(1) - b * (ti[i] - t0); });
    parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = scalar(1) - b * (tb[i] - t0); });
    if (ctx_->nGhosts() > 0) rhok_->updateGhosts();
}

void BoussinesqSolver::updateAlphat() {
    // alphat = nut/Prt on cells and calculated patches; the wall-function
    // patches are fixedValue patches that ignore the assignment and are
    // evaluated by correctBoundaryConditions.
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const fv::volScalarField* nut = turbulence_->findField("nut");
    const scalar rPrt = scalar(1) / Prt_;
    scalar* ac = alphat_->internal().data();
    scalar* ab = alphat_->boundary().data();
    Array<scalar> keep;
    if (nut) {
        const scalar* tc = nut->internal().data();
        const scalar* tb = nut->boundary().data();
        keep = alphat_->boundary().clone();
        parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = tc[c] * rPrt; });
        parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = tb[b] * rPrt; });
    } else {
        keep = alphat_->boundary().clone();
        parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = 0; });
        parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = 0; });
    }
    // Fixed-value patches keep their values; calculated patches take the
    // assignment (OpenFOAM's alphat = nut/Prt sets them).
    const scalar* kb = keep.data();
    for (label i = 0; i < alphat_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = alphat_->patchField(i);
        if (!pf.fixesValue() || alphatData_.patches[static_cast<std::size_t>(i)].type == "calculated") continue;
        const label b0 = pf.boundaryStart();
        parallel_for(pf.size(), VELA_LAMBDA(label k) { ab[b0 + k] = kb[b0 + k]; });
    }
    for (const JayatillekePatch& jp : jayatilleke_) alphatJayatillekeWallFunction(jp.patchi, jp.Prt, jp.kappa, jp.E);
    for (const AtmAlphatkPatch& ap : atmAlphatk_) atmAlphatkWallFunction(ap);
    for (label i = 0; i < alphat_->nPatches(); ++i) models::EddyViscosity::fixAlphatPatchValues(*alphat_, i);
    alphat_->correctBoundaryConditions();
}

void BoussinesqSolver::alphatJayatillekeWallFunction(label patchi, scalar Prt, scalar kappa, scalar E) {
    const FvMeshView m = ctx_->mesh().view();
    const Patch& p = ctx_->patches()[patchi];
    if (p.size == 0) return;
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const fv::volScalarField* nutp = turbulence_->findField("nut");
    const scalar nu = turbulence_->nu();
    const Vec3* Ui = U_->internal().data();
    const Vec3* Ub = U_->boundary().data();
    const scalar* y = wallY_.data();
    scalar* yp = yPlusB_.data();
    // y+ of the nut wall function on this patch, else from the wall shear.
    const auto* ev = dynamic_cast<const models::EddyViscosity*>(turbulence_.get());
    if (!ev || !ev->wallFunctionYPlus(patchi, yp)) {
        const scalar* nutb = nutp ? nutp->boundary().data() : nullptr;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label f = start + i, b = bstart + i;
                const scalar nuEff = nu + (nutb ? nutb[b] : scalar(0));
                const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[m.owner[f]]));
                yp[b] = y[b] * std::sqrt(nuEff * magGradU) / nu;
            });
    }
    const scalar Pr = Pr_;
    const scalar Prat = Pr / Prt;
    const scalar P = jayatillekeP(Prat);
    const scalar yPlusTherm = jayatillekeYPlusTherm(P, Prat, kappa, E);
    scalar* ab = alphat_->boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label b = bstart + i;
            const scalar yPlus = yp[b];
            scalar a = 0;
            if (yPlus > yPlusTherm) {
                const scalar kt = nu * (yPlus / (Prt * (std::log(E * yPlus) / kappa + P)) - scalar(1) / Pr);
                a = kt > 0 ? kt : scalar(0);
            }
            ab[b] = a;
        });
}

// v2412 atmAlphatkWallFunction: alphat = u* kappa y/(Prt ln(max(E', 1 +
// 1e-4))) + nu/Pr with u* = Cmu^0.25 sqrt(k), E' = (y + z0)/(z0 + 1e-4),
// then at least 0.01 (Pr a Function1 read at the start time).
void BoussinesqSolver::atmAlphatkWallFunction(const AtmAlphatkPatch& ap) {
    const FvMeshView m = ctx_->mesh().view();
    const Patch& p = ctx_->patches()[ap.patchi];
    if (p.size == 0) return;
    const fv::volScalarField* kf = turbulence_->findField("k");
    if (!kf) io::refuse("bc", "alphat patch " + p.name + ": atmAlphatkWallFunction needs a turbulence model with k");
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu = turbulence_->nu(), Pr = ap.Pr, kappa = ap.kappa;
    const scalar Cmu25 = std::sqrt(std::sqrt(ap.Cmu));
    const scalar* ki = kf->internal().data();
    const scalar* y = wallY_.data();
    const scalar* prt = ap.Prt.data();
    const scalar* z0 = ap.z0.data();
    scalar* ab = alphat_->boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label b = bstart + i;
            const scalar uStar = Cmu25 * std::sqrt(ki[m.owner[start + i]]);
            const scalar Edash = (y[b] + z0[i]) / (z0[i] + scalar(1e-4));
            const scalar a =
                ((uStar * kappa) * y[b]) / (prt[i] * std::log(Edash > scalar(1 + 1e-4) ? Edash : scalar(1 + 1e-4))) +
                nu / Pr;
            ab[b] = a > scalar(0.01) ? a : scalar(0.01);
        });
}

void BoussinesqSolver::solveTemperature(bool transient, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& T = *T_;
    updateAlphat();
    // alphaEff = nu/Pr + alphat.
    fv::volScalarField alphaEff(ctx, "alphaEff", scalar(0), "calculated");
    {
        const scalar rPr = scalar(1) / Pr_, nu = turbulence_->nu();
        const scalar* ai = alphat_->internal().data();
        const scalar* ab = alphat_->boundary().data();
        scalar* oi = alphaEff.internal().data();
        scalar* ob = alphaEff.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = nu * rPr + ai[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = nu * rPr + ab[i]; });
        if (ctx.nGhosts() > 0) alphaEff.updateGhosts();
    }
    // OpenFOAM's alphaEff is a registered field for the T conditions that
    // read it (atmTurbulentHeatFluxTemperature).
    ctx_->registry().add(alphaEff);
    struct Unregister {
        fv::FieldRegistry& r;
        ~Unregister() { r.remove("alphaEff"); }
    } unregister{ctx_->registry()};
    const fv::DivScheme ds = schemes_.div("div(phi,T)");
    const fv::GradScheme gs = schemes_.grad("grad(T)");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    std::unique_ptr<fv::fvScalarMatrix> M;
    if (transient) {
        M = std::make_unique<fv::fvScalarMatrix>(
            fv::fvm::ddt(T, time_->deltaT(), schemes_.ddt("ddt(T)"), time_->deltaT0()));
        *M += fv::fvm::div(*phi_, T, ds, dg);
    } else {
        M = std::make_unique<fv::fvScalarMatrix>(fv::fvm::div(*phi_, T, ds, dg));
    }
    *M -= fv::fvm::laplacian(alphaEff, T, schemes_.laplacian("laplacian(alphaEff,T)"), gs);
    fvOptions_->addSup(*M);
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", "T", transient && finalIter);
    if (alpha > 0) M->relax(static_cast<scalar>(alpha));
    fvOptions_->constrain(*M);
    logSolve(M->solve(linearSolver(transient && finalIter ? "TFinal" : "T")));
    fvOptions_->correct(T);
    updateRhok();
    profileMark("temperature");
}

// ------------------------------------------------------------- SIMPLE

BoussinesqSimpleSolver::BoussinesqSimpleSolver(const std::string& caseDir, std::ostream& log)
    : BoussinesqSolver(caseDir, log, "SIMPLE") {
    fv::setFoundationSteadyRelaxation(io::foundationCompressibleForms());
}

void BoussinesqSimpleSolver::iterate() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    auto UEqn = assembleMomentum(false, false);
    if (d.getOrDefault<bool>("momentumPredictor", true)) solveMomentumPRgh(*UEqn, false);
    solveTemperature(false, false);
    PressureCorrectorOptions o;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    storePrevIter();
    correctPRgh(*UEqn, o);
    profileMark("pressure correction");
    turbulence_->correctViscosity();
    if (!turbulence_->frozen()) turbulence_->correct(false);
    profileMark("turbulence");
}

bool BoussinesqSimpleSolver::converged() const {
    const io::Dictionary* rc = algorithmDict().findDict("residualControl");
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

int BoussinesqSimpleSolver::run() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    SteadyResidualHistory residualHistory;
    bool met = false, stopped = false;
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        iterate();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        const bool done = converged();
        residualHistory.record(algorithmDict().findDict("residualControl"), residuals_);
        met = done;
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFields();
        }
        executeFunctionObjects();
        if (stopAfterFunctionObjects(done, [this] { writeFields(); })) {
            stopped = !done;
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);
    if (!met && !stopped) residualHistory.report(log_, "system/fvSolution SIMPLE");
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ------------------------------------------------------------- PIMPLE

BoussinesqPimpleSolver::BoussinesqPimpleSolver(const std::string& caseDir, std::ostream& log)
    : BoussinesqSolver(caseDir, log, "PIMPLE") {}

void BoussinesqPimpleSolver::setDeltaT(bool initial, scalar co) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    if (!adjust) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    const double dt = time_->deltaT();
    if (initial) {
        if (co > 1e-15) time_->setDeltaT(std::min(maxCo * dt / co, std::min(dt, maxDeltaT)));
        return;
    }
    const double maxFact = maxCo / (co + 1e-15);
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

void BoussinesqPimpleSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    T_->storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.adjustPhi = false;  // buoyantBoussinesqPimpleFoam does not adjustPhi
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        auto UEqn = assembleMomentum(true, final);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, final);
        solveTemperature(true, final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
        }
        profileMark("turbulence");
    }
}

int BoussinesqPimpleSolver::run() {
    scalar mean = 0, co = 0;
    courantNumber(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    setDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumber(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        setDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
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
