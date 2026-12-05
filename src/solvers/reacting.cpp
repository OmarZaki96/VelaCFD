// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/solvers/reacting.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

ReactingSolver::ReactingSolver(const std::string& caseDir, std::ostream& log, bool rhoThermo)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", false) {
    const char* app = rhoThermo ? "rhoReactingFoam" : "reactingFoam";
    if (!thermo_->multiComponent())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " needs a multi-component mixture (multiComponentMixture or reactingMixture)");
    if (!rhoThermo && !thermo_->psiThermo())
        io::refuse("thermophysicalProperties", "reactingFoam uses hePsiThermo (heRhoThermo: rhoReactingFoam)");
    if (rhoThermo && thermo_->psiThermo())
        io::refuse("thermophysicalProperties", "rhoReactingFoam uses heRhoThermo (hePsiThermo: reactingFoam)");
    inert_ = thermo_->inertIndex();
    if (inert_ < 0)
        throw std::runtime_error("reactingFoam: inertSpecie '" + thermo_->settings().inertSpecie +
                                 "' not found in the species");
    const thermo::ChemistrySettings chem = thermo::readChemistrySettings(case_);
    if (chem.on) chemistry_ = std::make_unique<thermo::Chemistry>(*ctx_, *thermo_, chem);
    const io::Dictionary& d = algorithmDict();
    if (transonic_) io::refuse("PIMPLE", std::string(app) + ": transonic is not supported yet");
    if (d.getOrDefault<bool>("consistent", false))
        io::refuse("PIMPLE", std::string(app) + ": consistent is not supported yet");
    if (lts_) io::refuse("ddtSchemes", std::string(app) + ": local time stepping (localEuler) is not supported yet");
    // reactingFoam's own pEqn.H; rhoReactingFoam uses rhoPimpleFoam's.
    legacyPressure_ = !rhoThermo;
    const fv::FvContext& ctx = *ctx_;
    const std::string t0 = time_->timeName();
    QdotFromFile_ = case_.hasField("Qdot", t0);
    if (QdotFromFile_) {
        QdotData_ = case_.readField("Qdot", t0);
        Qdot_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, QdotData_));
    } else {
        Qdot_ = std::make_unique<fv::volScalarField>(ctx, "Qdot", scalar(0), "calculated");
    }
}

fv::volScalarField ReactingSolver::muEff() const {
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField m(ctx, "muEff", scalar(0), "calculated");
    const fv::volScalarField* nut = turbulence_ ? turbulence_->findField("nut") : nullptr;
    const scalar* tc = nut ? nut->internal().data() : nullptr;
    const scalar* tb = nut ? nut->boundary().data() : nullptr;
    const scalar* rc = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* mc = thermo_->mu().internal().data();
    const scalar* mb = thermo_->mu().boundary().data();
    scalar* oc = m.internal().data();
    scalar* ob = m.boundary().data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = tc ? mc[c] + rc[c] * tc[c] : mc[c]; });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = tb ? mb[b] + rb[b] * tb[b] : mb[b]; });
    m.updateGhosts();
    return m;
}

void ReactingSolver::updateInert(const Array<scalar>& sumYc, const Array<scalar>& sumYb) {
    fv::volScalarField& Yi = thermo_->Y(inert_);
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    // Y[inert] = 1 - Yt: cells, and the boundary values of the patches that
    // accept assignment (OpenFOAM's GeometricField operator=).
    Array<scalar> rest(nb);
    {
        const scalar* sc = sumYc.data();
        const scalar* sb = sumYb.data();
        scalar* yc = Yi.internal().data();
        scalar* r = rest.data();
        parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = scalar(1) - sc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { r[b] = scalar(1) - sb[b]; });
    }
    scalar* yb = Yi.boundary().data();
    for (label i = 0; i < Yi.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = Yi.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(rest.data(), yb);
    }
    // Y[inert].max(0): cells and all boundary values.
    scalar* yc = Yi.internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = yc[c] > 0 ? yc[c] : scalar(0); });
    parallel_for(nb, VELA_LAMBDA(label b) { yb[b] = yb[b] > 0 ? yb[b] : scalar(0); });
    Yi.updateGhosts();
}

void ReactingSolver::solveSpecies() {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const label n = thermo_->nSpecies();
    // The multivariate convection scheme of all species and the energy,
    // built once from the fields as they are now.
    {
        const fv::DivScheme ds = schemes_.div("div(phi,Yi_h)");
        std::vector<const fv::volScalarField*> fields;
        std::vector<fv::GradScheme> grads;
        for (label i = 0; i < n; ++i) fields.push_back(&thermo_->Y(i));
        fields.push_back(&thermo_->he());
        for (const fv::volScalarField* f : fields) {
            grads.push_back(schemes_.grad(ds.interp.gradName.empty() ? "grad(" + f->name() + ")" : ds.interp.gradName));
        }
        mvWeights_ = fv::fvm::multivariateWeights(*phi_, fields, ds.interp, grads);
        heConvectionWeights_ = &mvWeights_;
    }
    // reaction->correct(); Qdot = reaction->Qdot().
    if (chemistry_) {
        chemistry_->solve(static_cast<scalar>(time_->deltaT()));
        chemistry_->Qdot(Qdot_->internal().data());
        profileMark("chemistry");
    }
    const fv::volScalarField mu = muEff();
    Array<scalar> sumC(nc), sumB(nb);
    {
        scalar* sc = sumC.data();
        scalar* sb = sumB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { sc[c] = 0; });
        parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = 0; });
    }
    for (label i = 0; i < n; ++i) {
        if (i == inert_) continue;
        fv::volScalarField& Yi = thermo_->Y(i);
        const std::string yn = Yi.name();
        // ddt(rho, Yi) + div(phi, Yi) - laplacian(muEff, Yi) == R(Yi) + fvOptions(rho, Yi)
        fv::fvScalarMatrix eqn(Yi);
        addRhoDdt(eqn, Yi);
        eqn += fv::fvm::div(*phi_, Yi, mvWeights_);
        eqn -= fv::fvm::laplacian(mu, Yi, schemes_.laplacian("laplacian(muEff," + yn + ")"),
                                  schemes_.grad("grad(" + yn + ")"));
        if (chemistry_) addRate(eqn, chemistry_->RR(i));  // == R(Yi)
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", yn, false);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver("Yi")));
        fvOptions_->correct(Yi);
        // Yi.max(0); Yt += Yi
        scalar* yc = Yi.internal().data();
        scalar* yb = Yi.boundary().data();
        scalar* sc = sumC.data();
        scalar* sb = sumB.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                yc[c] = yc[c] > 0 ? yc[c] : scalar(0);
                sc[c] += yc[c];
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                yb[b] = yb[b] > 0 ? yb[b] : scalar(0);
                sb[b] += yb[b];
            });
        Yi.updateGhosts();
    }
    updateInert(sumC, sumB);
    profileMark("species");
}

void ReactingSolver::addEnergySource(fv::fvScalarMatrix& E) {
    // == Qdot
    if (chemistry_) addRate(E, Qdot_->internal().data());
}

void ReactingSolver::addRate(fv::fvScalarMatrix& eqn, const scalar* rate) const {
    // == rate: source += V*rate (OpenFOAM's fvMatrix == DimensionedField).
    const FvMeshView m = ctx_->mesh().view();
    scalar* S = eqn.source().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * rate[c]; });
}

void ReactingSolver::addWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(QdotFromFile_ ? toFieldData(*Qdot_, QdotData_) : toFieldData(*Qdot_, dimensions(1, -1, -3)));
}

void ReactingSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // rhoEqn.H before the PIMPLE loop.
    solveContinuity();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveSpecies();
        solveEnergy(final);
        heConvectionWeights_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

int ReactingSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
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
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFieldsRho(); })) break;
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
