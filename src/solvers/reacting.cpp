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

ReactingSolver::ReactingSolver(const std::string& caseDir, std::ostream& log, bool rhoThermo, bool fire)
    : CompressibleSolver(caseDir, log, "PIMPLE", fire, "", fire) {
    const char* app = fire ? "fireFoam" : rhoThermo ? "rhoReactingFoam" : "reactingFoam";
    if (!thermo_->multiComponent())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " needs a multi-component mixture (multiComponentMixture or reactingMixture)");
    if (!rhoThermo && !thermo_->psiThermo())
        io::refuse("thermophysicalProperties", std::string(app) + " uses hePsiThermo" +
                                                   (fire ? std::string() : " (heRhoThermo: rhoReactingFoam)"));
    if (rhoThermo && thermo_->psiThermo())
        io::refuse("thermophysicalProperties", "rhoReactingFoam uses heRhoThermo (hePsiThermo: reactingFoam)");
    inert_ = thermo_->inertIndex();
    if (inert_ < 0)
        throw std::runtime_error(std::string(app) + ": inertSpecie '" + thermo_->settings().inertSpecie +
                                 "' not found in the species");
    const fv::FvContext& ctx = *ctx_;
    const std::string t0 = time_->timeName();
    QdotFromFile_ = case_.hasField("Qdot", t0);
    if (QdotFromFile_) {
        QdotData_ = case_.readField("Qdot", t0);
        Qdot_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, QdotData_));
    } else {
        Qdot_ = std::make_unique<fv::volScalarField>(ctx, "Qdot", scalar(0), "calculated");
    }
    if (fire) {
        // fireFoam: the combustion model, transport and pressure corrector
        // are FireSolver's.
        alphaEffDiffusion_ = true;
        return;
    }
    chem_ = thermo::readChemistrySettings(case_);
    const thermo::ChemistrySettings& chem = chem_;
    if (chem.on) chemistry_ = std::make_unique<thermo::Chemistry>(*ctx_, *thermo_, chem);
    if (chem.combustionModel == "PaSR" || chem.combustionModel == "EDC") {
        if (!turbulence_ || !turbulence_->findField("k") || !turbulence_->findField("epsilon"))
            io::refuse("combustionModel",
                       "combustionModel " + chem.combustionModel +
                           " needs a turbulence model with k and epsilon fields yet (kEpsilon family)");
        if (!chemistry_)
            io::refuse("combustionModel", "combustionModel " + chem.combustionModel + " with the chemistry off");
        // OpenFOAM names it by the model's template type name.
        const std::string tn = chem.combustionModel + (rhoThermo ? "<rhoReactionThermo>" : "<psiReactionThermo>");
        kappa_ = std::make_unique<fv::volScalarField>(*ctx_, tn + ":kappa", scalar(0), "calculated");
    }
    const io::Dictionary& d = algorithmDict();
    if (transonic_) io::refuse("PIMPLE", std::string(app) + ": transonic is not supported yet");
    if (d.getOrDefault<bool>("consistent", false))
        io::refuse("PIMPLE", std::string(app) + ": consistent is not supported yet");
    if (lts_) io::refuse("ddtSchemes", std::string(app) + ": local time stepping (localEuler) is not supported yet");
    // reactingFoam's own pEqn.H; rhoReactingFoam uses rhoPimpleFoam's.
    legacyPressure_ = !rhoThermo;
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
    correctCombustion();
    // reactingFoam: muEff; fireFoam: turbulence->alphaEff().
    const fv::volScalarField mu =
        alphaEffDiffusion_ ? (alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe()) : muEff();
    const std::string dn = alphaEffDiffusion_ ? "alphaEff" : "muEff";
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
        eqn -= fv::fvm::laplacian(mu, Yi, schemes_.laplacian("laplacian(" + dn + "," + yn + ")"),
                                  schemes_.grad("grad(" + yn + ")"));
        if (chemistry_) addRate(eqn, chemistry_->RR(i), kappa_ ? kappa_->internal().data() : nullptr);  // == R(Yi)
        addSpecieReactionRate(eqn, i);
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

void ReactingSolver::correctReaction() {
    const label nc = ctx_->nCells();
    const scalar small = scalar(1e-15);  // OpenFOAM SMALL
    const std::string& model = chem_.combustionModel;
    // combustionModel::rho() is the turbulence model's, i.e. the solver's rho.
    const scalar* rhoS = rho_->internal().data();
    const scalar* eps = kappa_ ? turbulence_->findField("epsilon")->internal().data() : nullptr;
    scalar* kap = kappa_ ? kappa_->internal().data() : nullptr;
    if (model == "EDC") {
        // EDC::correct: kappa and the fine-structure residence time tauStar,
        // then the chemistry over tauStar.
        const scalar* kc = turbulence_->findField("k")->internal().data();
        const scalar* mu = thermo_->mu().internal().data();
        Array<scalar> tauStar(nc), tc;
        const bool v2016 = chem_.edcVersion == 3;
        if (v2016) {
            tc = Array<scalar>(nc);
            chemistry_->tc(tc.data());
        }
        const scalar* ptc = tc.data();
        scalar* ts = tauStar.data();
        const scalar C1 = chem_.C1, C2 = chem_.C2, Cg = chem_.Cgamma, Ct = chem_.Ctau, e1 = chem_.exp1, e2 = chem_.exp2;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar rho = rhoS[i];
                const scalar nu = mu[i] / (rho + small);
                const scalar k2 = kc[i] * kc[i];
                scalar gammaL;
                if (v2016) {
                    scalar Da = std::sqrt(nu / (eps[i] + small)) / ptc[i];
                    Da = Da < 10 ? Da : scalar(10);
                    Da = Da > scalar(1e-10) ? Da : scalar(1e-10);
                    const scalar ReT = k2 / (nu * eps[i] + small);
                    scalar CtauI = C1 / (Da * std::sqrt(ReT + 1));
                    CtauI = CtauI < scalar(2.1377) ? CtauI : scalar(2.1377);
                    scalar CgammaI = C2 * std::sqrt(Da * (ReT + 1));
                    CgammaI = CgammaI < 5 ? CgammaI : scalar(5);
                    CgammaI = CgammaI > scalar(0.4082) ? CgammaI : scalar(0.4082);
                    gammaL = CgammaI * std::sqrt(std::sqrt(nu * eps[i] / (k2 + small)));
                    ts[i] = CtauI * std::sqrt(nu / (eps[i] + small));
                } else {
                    gammaL = Cg * std::sqrt(std::sqrt(nu * eps[i] / (k2 + small)));
                    ts[i] = Ct * std::sqrt(nu / (eps[i] + small));
                }
                if (gammaL >= 1) {
                    kap[i] = 1;
                } else {
                    scalar v = std::pow(gammaL, e1) / (1 - std::pow(gammaL, e2));
                    v = v < 1 ? v : scalar(1);
                    kap[i] = v > 0 ? v : scalar(0);
                }
            });
        chemistry_->solve(tauStar.data());
    } else {
        chemistry_->solve(static_cast<scalar>(time_->deltaT()));
        if (model == "PaSR") {
            // PaSR::correct: kappa = tc/(tc + tk), tk = Cmix sqrt(muEff/rho/epsilon).
            const fv::volScalarField me = muEff();
            const scalar* pm = me.internal().data();
            Array<scalar> tc(nc);
            chemistry_->tc(tc.data());
            const scalar* ptc = tc.data();
            const scalar Cmix = chem_.Cmix;
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    const scalar rho = rhoS[i];
                    scalar a = pm[i] / rho / (eps[i] + small);
                    a = a > 0 ? a : scalar(0);
                    const scalar tk = Cmix * std::sqrt(a);
                    kap[i] = tk > small ? ptc[i] / (ptc[i] + tk) : scalar(1);
                });
        }
    }
    // Qdot = reaction->Qdot() (kappa Qdot for PaSR and EDC).
    scalar* q = Qdot_->internal().data();
    chemistry_->Qdot(q);
    if (kap) parallel_for(nc, VELA_LAMBDA(label i) { q[i] = kap[i] * q[i]; });
    profileMark("chemistry");
}

void ReactingSolver::addEnergySource(fv::fvScalarMatrix& E) {
    // == Qdot
    if (chemistry_) addRate(E, Qdot_->internal().data());
}

void ReactingSolver::addRate(fv::fvScalarMatrix& eqn, const scalar* rate, const scalar* kappa) const {
    // == rate: source += V*rate (OpenFOAM's fvMatrix == DimensionedField).
    const FvMeshView m = ctx_->mesh().view();
    scalar* S = eqn.source().data();
    if (kappa) {
        // kappa*R(Y): the source V*RR scaled by kappa (fvMatrix *= field).
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * rate[c] * kappa[c]; });
    } else {
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * rate[c]; });
    }
}

void ReactingSolver::addWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(QdotFromFile_ ? toFieldData(*Qdot_, QdotData_) : toFieldData(*Qdot_, dimensions(1, -1, -3)));
    if (kappa_) data.push_back(toFieldData(*kappa_, dimensions(0, 0, 0)));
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
