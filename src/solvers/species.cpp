// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Species transport and combustion of a multi-component mixture (YEqn.H of
// OpenFOAM v1912's reactingFoam, fireFoam and chtMultiRegionFoam fluid
// regions): one equation per specie but the inert one, the chemistry and
// the laminar / PaSR / EDC / diffusionMulticomponent combustion models.

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/schemes.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

void CompressibleSolver::setupSpecies(bool rhoThermo, bool fire) {
    inert_ = thermo_->inertIndex();
    if (inert_ < 0)
        throw std::runtime_error("inertSpecie '" + thermo_->settings().inertSpecie + "' not found in the species");
    setupQdot();
    if (fire || setupSingleStep()) return;
    chem_ = thermo::readChemistrySettings(case_, true, "", true);
    const thermo::ChemistrySettings& chem = chem_;
    if (chem.on) chemistry_ = std::make_unique<thermo::Chemistry>(*ctx_, *thermo_, chem);
    // v1912 TDAC tabulation: the time step is a composition variable with
    // adjustTimeStep or local time stepping.
    if (chemistry_ && chemistry_->tdac()) {
        for (label i = 0; i < thermo_->nSpecies(); ++i)
            if (case_.hasField(thermo_->Y(i).name(), startTimeName_)) chemistry_->setActive(i);
        chemistry_->syncActive();
    }
    if (chem.combustionModel == "diffusionMulticomponent") {
        // v1912 sets the rates with the chemistry off too, but its Qdot is
        // then 0.
        if (!chemistry_)
            io::refuse("combustionModel", "diffusionMulticomponent with the chemistry off is not supported");
        const auto& sp = thermo_->settings().species;
        const label nr = chemistry_->nReactions();
        const auto idx = [&](const std::string& n) {
            const auto it = std::find(sp.begin(), sp.end(), n);
            if (it == sp.end()) throw std::runtime_error("diffusionMulticomponent: specie " + n + " not found");
            return static_cast<label>(it - sp.begin());
        };
        const auto sized = [&](const std::vector<scalar>& v, const char* k, bool req) {
            if ((req || !v.empty()) && static_cast<label>(v.size()) != nr)
                throw std::runtime_error(std::string("diffusionMulticomponent: ") + k +
                                         " needs one value per reaction");
        };
        if (static_cast<label>(chem.dmcFuels.size()) != nr || static_cast<label>(chem.dmcOxidants.size()) != nr)
            throw std::runtime_error("diffusionMulticomponent: fuels and oxidants need one entry per reaction");
        sized(chem.dmcOxidantRes, "oxidantRes", true);
        sized(chem.dmcCi, "Ci", false);
        sized(chem.dmcYoxStream, "YoxStream", false);
        sized(chem.dmcYfStream, "YfStream", false);
        sized(chem.dmcSigma, "sigma", false);
        sized(chem.dmcFtCorr, "ftCorr", false);
        for (label k = 0; k < nr; ++k) {
            dmcFuel_.push_back(idx(chem.dmcFuels[static_cast<std::size_t>(k)]));
            dmcOx_.push_back(idx(chem.dmcOxidants[static_cast<std::size_t>(k)]));
        }
    }
    if (chem.combustionModel == "PaSR" || chem.combustionModel == "EDC") {
        if (!turbulence_ ||
            (!(turbulence_->findField("k") && turbulence_->findField("epsilon")) && !turbulence_->derivesEpsilon()))
            io::refuse("combustionModel", "combustionModel " + chem.combustionModel +
                                              " needs a turbulence model with k and epsilon (kEpsilon, kOmega and "
                                              "Reynolds-stress families, Smagorinsky, WALE, kEqn, dynamicKEqn)");
        // With the chemistry off v1912 still computes EDC's kappa (written
        // with the fields); the reaction rates and Qdot are 0. PaSR and EDC
        // v2016 also need the chemical time scale.
        if (!chemistry_ && (chem.combustionModel == "PaSR" || chem.edcVersion == 3))
            io::refuse("combustionModel", "combustionModel " + chem.combustionModel +
                                              (chem.combustionModel == "EDC" ? " v2016" : "") +
                                              " with the chemistry off");
        // OpenFOAM names it by the model's template type name (OpenFOAM 13:
        // the model's name).
        const std::string tn = chem.of13
                                   ? chem.combustionModel
                                   : chem.combustionModel + (rhoThermo ? "<rhoReactionThermo>" : "<psiReactionThermo>");
        kappa_ = std::make_unique<fv::volScalarField>(*ctx_, tn + ":kappa", scalar(0), "calculated");
    } else if (!chem.inactiveCombustionModel.empty()) {
        // Inactive model: v1912 still writes its kappa (zero everywhere).
        const std::string tn =
            chem.inactiveCombustionModel + (rhoThermo ? "<rhoReactionThermo>" : "<psiReactionThermo>");
        kappa_ = std::make_unique<fv::volScalarField>(*ctx_, tn + ":kappa", scalar(0), "calculated");
    }
}

bool CompressibleSolver::setupSingleStep() {
    const std::string file = io::combustionPropertiesFile(case_.constantDir());
    if (file.empty()) return false;
    const io::Dictionary d = io::readDictionary(file, case_.parseOptions());
    const std::string model = io::combustionModelName(d, "none");
    if (!SingleStepCombustion::supports(model)) return false;
    const thermo::ThermoSettings& ts = thermo_->settings();
    if (ts.mixture != "singleStepReactingMixture")
        throw std::runtime_error(file + ": combustionModel " + model +
                                 (io::foundationDialect()
                                      ? " needs its `reaction` in this file"
                                      : " needs the mixture singleStepReactingMixture, not " + ts.mixture));
    singleStep_ = std::make_unique<SingleStepCombustion>(*ctx_, *thermo_);
    singleStep_->read(d, model, turbulence_.get());
    const SingleStepReaction& r = singleStep_->reaction;
    log_ << "Fuel heat of combustion :" << num(r.qFuel) << "\n";
    log_ << "stoichiometric air-fuel ratio :" << num(r.stoicRatio) << "\n";
    log_ << "stoichiometric oxygen-fuel ratio :" << num(r.s) << "\n";
    log_ << "Combustion mode: " << (singleStep_->semiImplicit ? "semi-implicit" : "explicit") << "\n";
    return true;
}

void CompressibleSolver::correctSingleStep() {
    if (singleStep_->model == SingleStepCombustion::Model::EDM) refreshDerivedEpsilon();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (io::foundationDialect()) {
        // diffusion: thermo.rho() nuEff, where v1912 to v2606 take muEff of
        // the solver's density.
        fv::volScalarField rhoThermo(*ctx_, "thermo:rho", scalar(0), "calculated");
        thermo_->rho(rhoThermo);
        singleStep_->correct(*rho_, rhoThermo, turbulence_.get(), schemes_, dt);
    } else {
        singleStep_->correct(*rho_, *rho_, turbulence_.get(), schemes_, dt);
    }
    singleStep_->Qdot(*Qdot_);
}

void CompressibleSolver::setupQdot() {
    const fv::FvContext& ctx = *ctx_;
    const std::string t0 = time_->timeName();
    QdotFromFile_ = case_.hasField("Qdot", t0);
    if (QdotFromFile_) QdotData_ = case_.readField("Qdot", t0);
    // v1912 to v2606 read Qdot (reactingFoam's field). OpenFOAM 13 and 14
    // compute it from the reaction rates, none until the first reaction
    // solve, so a restart's first local time step has no heat-release scale.
    if (QdotFromFile_ && !io::foundationDialect()) {
        Qdot_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, QdotData_));
    } else {
        Qdot_ = std::make_unique<fv::volScalarField>(ctx, "Qdot", scalar(0), "calculated");
    }
}

void CompressibleSolver::addSpeciesWriteData(std::vector<io::FieldData>& data) const {
    if (!Qdot_) return;
    // OpenFOAM 13 keeps Qdot a temporary (written only when read).
    if (QdotFromFile_)
        data.push_back(toFieldData(*Qdot_, QdotData_));
    else if (!chem_.of13)
        data.push_back(toFieldData(*Qdot_, dimensions(1, -1, -3)));
    if (kappa_) data.push_back(toFieldData(*kappa_, dimensions(0, 0, 0)));
}

fv::volScalarField CompressibleSolver::muEff() const {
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

fv::volScalarField CompressibleSolver::speciesDiffusivity() const {
    // v1912/v2412 fireFoam: turbulence->alphaEff().
    if (!io::foundationDialect() && !(Sct_ > 0 && alphat_))
        return alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
    // OpenFOAM 13 DEff = kappa/Cp + alphat (unityLewis models), kappa/Cp +
    // (Prt/Sct) alphat (nonUnityLewis): over Cp whatever the energy solved
    // for, unlike the heat flux' kappa/Cpv.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField d(ctx, "DEff", scalar(0), "calculated");
    const scalar r = Sct_ > 0 ? Prt_ / Sct_ : scalar(1);
    const scalar* ac = thermo_->alpha().internal().data();
    const scalar* ab = thermo_->alpha().boundary().data();
    const scalar* tc = alphat_ ? alphat_->internal().data() : nullptr;
    const scalar* tb = alphat_ ? alphat_->boundary().data() : nullptr;
    scalar* oc = d.internal().data();
    scalar* ob = d.boundary().data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = tc ? ac[c] + r * tc[c] : ac[c]; });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = tb ? ab[b] + r * tb[b] : ab[b]; });
    d.updateGhosts();
    return d;
}

Array<scalar> CompressibleSolver::nonUnityLewisLaplacianT() const {
    // fvc::laplacian(kappaEff, T), kappaEff = kappa + Cp alphat =
    // Cp (alpha + alphat).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const fv::volScalarField& T = thermo_->T();
    fv::volScalarField kEff(ctx, "kappaEff", scalar(0), "calculated");
    const scalar* cc = thermoCpCells_.data();
    const scalar* cb = thermoCpBoundary_.data();
    const scalar* ac = thermo_->alpha().internal().data();
    const scalar* ab = thermo_->alpha().boundary().data();
    // Laminar (Fourier): kappa = Cp alpha.
    const scalar* tc = alphat_ ? alphat_->internal().data() : nullptr;
    const scalar* tb = alphat_ ? alphat_->boundary().data() : nullptr;
    scalar* oc = kEff.internal().data();
    scalar* ob = kEff.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = cc[c] * (ac[c] + (tc ? tc[c] : scalar(0))); });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = cb[b] * (ab[b] + (tb ? tb[b] : scalar(0))); });
    kEff.updateGhosts();
    const fv::volScalarField lapT =
        fv::fvc::laplacian(kEff, T,
                           schemes_.laplacian(!io::foundationDialect() ? "laplacian(kappaEff,T)"
                                              : alphat_                ? "laplacian((kappa+(Cp*alphat)),T)"
                                                                       : "laplacian(kappa,T)"),
                           schemes_.grad("grad(T)"));
    return lapT.internal().clone();
}

// sum_i interpolate(hs_i) snGrad(Y_i) on every face (nonUnityLewisEddyDiffusivity).
Array<scalar> CompressibleSolver::hsGradY() const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    const fv::volScalarField& T = thermo_->T();
    const label n = thermo_->nSpecies();
    Array<scalar> hGradY(nf);
    {
        scalar* g = hGradY.data();
        parallel_for(nf, VELA_LAMBDA(label f) { g[f] = 0; });
    }
    const thermo::FluidThermo::MixtureView mix = thermo_->mixtureView();
    const thermo::ThermoProperties* sp = mix.species;
    const scalar* pc = thermo_->p().internal().data();
    const scalar* pb = thermo_->p().boundary().data();
    const scalar* Tc = T.internal().data();
    const scalar* Tb = T.boundary().data();
    for (label i = 0; i < n; ++i) {
        const fv::volScalarField& Yi = thermo_->Y(i);
        fv::volScalarField hs(ctx, "hs", scalar(0), "calculated");
        {
            scalar* hc = hs.internal().data();
            scalar* hb = hs.boundary().data();
            const label k = i;
            parallel_for(nc, VELA_LAMBDA(label c) { hc[c] = sp[k].Hs(pc[c], Tc[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { hb[b] = sp[k].Hs(pb[b], Tb[b]); });
            hs.updateGhosts();
        }
        const fv::surfaceScalarField hf = fv::fvc::interpolate(hs);
        const fv::surfaceScalarField sg =
            fv::fvc::snGrad(Yi, schemes_.snGrad("snGrad(" + Yi.name() + ")"), schemes_.grad("grad(" + Yi.name() + ")"));
        const scalar* a = hf.values().data();
        const scalar* b = sg.values().data();
        scalar* g = hGradY.data();
        parallel_for(nf, VELA_LAMBDA(label f) { g[f] += a[f] * b[f]; });
    }
    return hGradY;
}

// OpenFOAM 13/14 heatFlux: q magSf of the thermophysical transport model, in
// the forms the energy equation uses. nonUnityLewisEddyDiffusivity and the
// temperature-gradient models: q = -interpolate(kappaEff) snGrad(T)
// - interpolate(kappa/Cp + (Prt/Sct) alphat) hGradY; the unity-Lewis models:
// q = -interpolate(alphaEff) snGrad(he).
std::unique_ptr<fv::surfaceScalarField> CompressibleSolver::heatFluxField() const {
    if (!thermo_ || !energyDiffusion_) return nullptr;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    const FvMeshView mv = ctx.mesh().view();
    auto q = std::make_unique<fv::surfaceScalarField>(ctx, "heatFlux", scalar(0));
    scalar* o = q->values().data();
    const bool nonUnityLewis = (alphat_ && Sct_ > 0) || temperatureHeatFlux_;
    if (nonUnityLewis) {
        const fv::volScalarField& T = thermo_->T();
        fv::volScalarField kEff(ctx, "kappaEff", scalar(0), "calculated");
        const scalar* cc = thermoCpCells_.data();
        const scalar* cb = thermoCpBoundary_.data();
        const scalar* ac = thermo_->alpha().internal().data();
        const scalar* ab = thermo_->alpha().boundary().data();
        const scalar* tc = alphat_ ? alphat_->internal().data() : nullptr;
        const scalar* tb = alphat_ ? alphat_->boundary().data() : nullptr;
        scalar* kc = kEff.internal().data();
        scalar* kb = kEff.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { kc[c] = cc[c] * (ac[c] + (tc ? tc[c] : scalar(0))); });
        parallel_for(nb, VELA_LAMBDA(label b) { kb[b] = cb[b] * (ab[b] + (tb ? tb[b] : scalar(0))); });
        kEff.updateGhosts();
        const fv::surfaceScalarField kf = fv::fvc::interpolate(kEff);
        const fv::surfaceScalarField sg = fv::fvc::snGrad(T, schemes_.snGrad("snGrad(T)"), schemes_.grad("grad(T)"));
        const scalar* k = kf.values().data();
        const scalar* g = sg.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = -k[f] * g[f]; });
        if (thermo_->nSpecies() > 0 && Sct_ > 0 && alphat_) {
            const Array<scalar> hg = hsGradY();
            const fv::surfaceScalarField Df = fv::fvc::interpolate(speciesDiffusivity());
            const scalar* d = Df.values().data();
            const scalar* h = hg.data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= d[f] * h[f]; });
        }
    } else {
        const fv::volScalarField& he = thermo_->he();
        const fv::volScalarField alphaEff = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
        const fv::surfaceScalarField af = fv::fvc::interpolate(alphaEff);
        const fv::surfaceScalarField sg =
            fv::fvc::snGrad(he, schemes_.snGrad("snGrad(" + he.name() + ")"), schemes_.grad("grad(" + he.name() + ")"));
        const scalar* a = af.values().data();
        const scalar* g = sg.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = -a[f] * g[f]; });
    }
    const scalar* a = mv.magSf;
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] *= a[f]; });
    return q;
}

void CompressibleSolver::addNonUnityLewisHeatFlux(fv::fvScalarMatrix& E, const Array<scalar>& lapKappaEffT) {
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    const fv::FvView v = ctx.view();
    fv::volScalarField& he = thermo_->he();
    // Su(-fvc::laplacian(kappaEff, T)).
    E.addSource(lapKappaEffT, 1);
    // - fvm::laplacianCorrection(alphaEff, he): the uncorrected Gauss
    // laplacian, implicit, less itself applied to the current he.
    {
        const fv::volScalarField alphaEff = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
        fv::LaplacianScheme unc;
        unc.snGrad.kind = fv::SnGradScheme::Kind::uncorrected;
        const fv::fvScalarMatrix L = fv::fvm::laplacian(alphaEff, he, unc);
        const Array<scalar> applied = L.applyToPsi();
        E -= L;
        E.addSource(applied, -1);
    }
    // - fvc::div(interpolate(DEff) hGradY magSf).
    const label n = thermo_->nSpecies();
    if (n == 0 || !(Sct_ > 0) || !alphat_) return;
    const FvMeshView& mv = v.m;
    const Array<scalar> hGradY = hsGradY();
    const fv::volScalarField DEff = speciesDiffusivity();
    const fv::surfaceScalarField Df = fv::fvc::interpolate(DEff);
    fv::surfaceScalarField flux(ctx, "hGradYFlux", scalar(0));
    {
        const scalar* d = Df.values().data();
        const scalar* g = hGradY.data();
        scalar* o = flux.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? (d[f] * g[f]) * mv.magSf[f] : scalar(0); });
    }
    const fv::volScalarField divF = fv::fvc::div(flux);
    E.addSource(divF.internal(), 1);
}

Array<scalar> CompressibleSolver::muEffBoundary() const {
    const fv::volScalarField m = muEff();
    Array<scalar> b(m.boundary().size());
    const scalar* src = m.boundary().data();
    scalar* dst = b.data();
    parallel_for(b.size(), VELA_LAMBDA(label i) { dst[i] = src[i]; });
    return b;
}

void CompressibleSolver::updateInert(const Array<scalar>& sumYc, const Array<scalar>& sumYb) {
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

void CompressibleSolver::solveSpecies(bool heMultivariate, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const label n = thermo_->nSpecies();
    // The multivariate convection scheme of all species and the energy,
    // built once from the fields as they are now.
    {
        std::vector<const fv::volScalarField*> fields;
        std::vector<fv::GradScheme> grads;
        for (label i = 0; i < n; ++i) fields.push_back(&thermo_->Y(i));
        fields.push_back(&thermo_->he());
        const io::TokenList t = io::schemeFor(schemes_.dict(), "divSchemes", "div(phi,Yi_h)");
        mvIndependent_.clear();
        heConvectionScheme_ = nullptr;
        if (t.size() >= 3 && t[0].isWord("Gauss") && t[1].isWord("multivariateIndependent") && t[2].isPunct('{')) {
            // OpenFOAM's multivariateIndependent: each field convected with
            // its own scheme (keys may be regular expressions).
            std::string body;
            std::size_t i = 3;
            for (int depth = 1; i < t.size(); ++i) {
                if (t[i].isPunct('{')) ++depth;
                if (t[i].isPunct('}') && --depth == 0) break;
                body += t[i].toString() + (t[i].isPunct(';') ? "\n" : " ");
            }
            const io::Dictionary per = io::parseDictionary(body, "fvSchemes div(phi,Yi_h)");
            for (const fv::volScalarField* f : fields) {
                const io::Entry* e = per.findEntry(f->name());
                if (!e || !e->isStream())
                    throw std::runtime_error("fvSchemes div(phi,Yi_h): multivariateIndependent has no scheme for " +
                                             f->name());
                mvIndependent_.push_back(fv::parseDivScheme("Gauss " + io::toString(e->stream())));
            }
            if (heMultivariate) heConvectionScheme_ = &mvIndependent_.back();
        } else if (t.size() >= 2 && t[1].isWord("multivariateSelection")) {
            // One limited scheme per field (OpenFOAM v2412 fireFoam tutorials).
            std::vector<std::string> names;
            for (const fv::volScalarField* f : fields) names.push_back(f->name());
            const std::vector<fv::InterpScheme> per = multivariateSchemes(schemes_.dict(), "div(phi,Yi_h)", names);
            for (const fv::volScalarField* f : fields) grads.push_back(schemes_.grad("grad(" + f->name() + ")"));
            mvWeights_ = fv::fvm::multivariateWeights(*phi_, fields, per.front(), grads, per);
        } else {
            const fv::DivScheme ds = schemes_.div("div(phi,Yi_h)");
            for (const fv::volScalarField* f : fields) {
                grads.push_back(
                    schemes_.grad(ds.interp.gradName.empty() ? "grad(" + f->name() + ")" : ds.interp.gradName));
            }
            mvWeights_ = fv::fvm::multivariateWeights(*phi_, fields, ds.interp, grads);
        }
        if (heMultivariate && mvIndependent_.empty()) heConvectionWeights_ = &mvWeights_;
    }
    correctCombustion();
    // reactingFoam: muEff; fireFoam: turbulence->alphaEff().
    const fv::volScalarField mu = alphaEffDiffusion_ ? speciesDiffusivity() : muEff();
    const std::string dn = io::foundationDialect() ? "DEff" : alphaEffDiffusion_ ? "alphaEff" : "muEff";
    Array<scalar> sumC(nc), sumB(nb);
    {
        scalar* sc = sumC.data();
        scalar* sb = sumB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { sc[c] = 0; });
        parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = 0; });
    }
    for (label i = 0; i < n; ++i) {
        // (v1912: composition.active(i), false for TDAC's inactive species)
        if (i == inert_ || (chemistry_ && !chemistry_->reducedActive(i))) {
            // OpenFOAM 13 evaluates the conditions of the species it does
            // not solve (Yi.correctBoundaryConditions(), in specie order).
            if (io::foundationDialect()) thermo_->Y(i).correctBoundaryConditions();
            continue;
        }
        fv::volScalarField& Yi = thermo_->Y(i);
        const std::string yn = Yi.name();
        // ddt(rho, Yi) + div(phi, Yi) - laplacian(muEff, Yi) == R(Yi) + fvOptions(rho, Yi)
        fv::fvScalarMatrix eqn(Yi);
        if (transient_) addRhoDdt(eqn, Yi);  // steady solvers (simpleReactingParcelFoam) have none
        if (mvIndependent_.empty()) {
            eqn += fv::fvm::div(*phi_, Yi, mvWeights_);
        } else {
            const fv::DivScheme& ds = mvIndependent_[static_cast<std::size_t>(i)];
            eqn += fv::fvm::div(*phi_, Yi, ds,
                                schemes_.grad(ds.interp.gradName.empty() ? "grad(" + yn + ")" : ds.interp.gradName));
        }
        eqn -= fv::fvm::laplacian(mu, Yi, schemes_.laplacian("laplacian(" + dn + "," + yn + ")"),
                                  schemes_.grad("grad(" + yn + ")"));
        if (chemistry_) addRate(eqn, chemistry_->RR(i), kappa_ ? kappa_->internal().data() : nullptr);  // == R(Yi)
        if (singleStep_) singleStep_->addRate(eqn, i);
        addSpecieReactionRate(eqn, i);
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", yn, finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        // OpenFOAM 13: YiEqn.solve("Yi") takes YiFinal in the final outer
        // corrector; v1912 always "Yi".
        logSolve(eqn.solve(linearSolver(finalIter && io::foundationCompressibleForms() ? "YiFinal" : "Yi")));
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

namespace {
// Exchanges the values in place (the kernels hold pointers to the fields).
void swapValues(Array<scalar>& a, Array<scalar>& b) {
    scalar* pa = a.data();
    scalar* pb = b.data();
    parallel_for(
        static_cast<label>(a.size()), VELA_LAMBDA(label i) {
            const scalar t = pa[i];
            pa[i] = pb[i];
            pb[i] = t;
        });
}
}  // namespace

void CompressibleSolver::refreshDerivedEpsilon() {
    // OpenFOAM's epsilon() of a model without an epsilon equation is
    // evaluated now: dynamicKEqn's Ce has nuEff, with the current density
    // (OpenFOAM 13/14: the thermo's).
    if (!turbulence_->derivesEpsilon()) return;
    if (foundationStress_) {
        fv::volScalarField rhoThermo(*ctx_, "thermo:rho", scalar(0), "calculated");
        thermo_->rho(rhoThermo);
        turbulence_->correctViscosity(&rhoThermo);
    } else {
        turbulence_->correctViscosity(rho_.get());
    }
}

void CompressibleSolver::correctReaction() {
    const label nc = ctx_->nCells();
    const scalar small = scalar(1e-15);  // OpenFOAM SMALL
    const std::string& model = chem_.combustionModel;
    // combustionModel::rho() is the turbulence model's, i.e. the solver's rho.
    const scalar* rhoS = rho_->internal().data();
    const bool kappaModel = kappa_ && (model == "EDC" || model == "PaSR");
    if (kappaModel) refreshDerivedEpsilon();
    const models::KAndEpsilon ke = kappaModel ? models::KAndEpsilon(*turbulence_) : models::KAndEpsilon();
    const scalar* eps = ke.epsilon;
    scalar* kap = kappaModel ? kappa_->internal().data() : nullptr;
    if (model == "diffusionMulticomponent") {
        correctDiffusionMulticomponent();
    } else if (model == "EDC") {
        // OpenFOAM 13/14 outerCorrect no: once per time step.
        const bool newStep = chemistryTimeIndex_ != time_->timeIndex();
        if (chem_.of13 && !chem_.outerCorrect && !newStep) return;
        // EDC::correct: kappa and the fine-structure residence time tauStar,
        // then the chemistry over tauStar.
        const scalar* kc = ke.k;
        const scalar* mu = thermo_->mu().internal().data();
        // OpenFOAM 13: turbulence nu() = mu/rho of the thermo (psi p for
        // hePsiThermo), not the solver's continuity rho.
        const fv::volScalarField* nuThermo = laminarViscosityField();
        const scalar* nuT = nuThermo ? nuThermo->internal().data() : nullptr;
        Array<scalar> tauStar(nc), tc;
        const bool v2016 = chem_.edcVersion == 3;
        if (v2016) {
            tc = Array<scalar>(nc);
            chemistry_->tc(tc.data());
        }
        const scalar* ptc = tc.data();
        scalar* ts = tauStar.data();
        const scalar C1 = chem_.C1, C2 = chem_.C2, Cg = chem_.Cgamma, Ct = chem_.Ctau, e1 = chem_.exp1, e2 = chem_.exp2;
        // v2016's limits: v1912 to v2606 fixed numbers (the default Cgamma and
        // Ctau, exchanged), OpenFOAM 13/14 the coefficients Ctau and Cgamma.
        const bool of13 = io::foundationCompressibleForms();
        const scalar CtauMax = of13 ? Ct : scalar(2.1377), CgammaMin = of13 ? Cg : scalar(0.4082);
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar rho = rhoS[i];
                const scalar nu = nuT ? nuT[i] : mu[i] / (rho + small);
                const scalar k2 = kc[i] * kc[i];
                scalar gammaL;
                if (v2016) {
                    scalar Da = std::sqrt(nu / (eps[i] + small)) / ptc[i];
                    Da = Da < 10 ? Da : scalar(10);
                    Da = Da > scalar(1e-10) ? Da : scalar(1e-10);
                    const scalar ReT = k2 / (nu * eps[i] + small);
                    scalar CtauI = C1 / (Da * std::sqrt(ReT + 1));
                    CtauI = CtauI < CtauMax ? CtauI : CtauMax;
                    scalar CgammaI = C2 * std::sqrt(Da * (ReT + 1));
                    CgammaI = CgammaI < 5 ? CgammaI : scalar(5);
                    CgammaI = CgammaI > CgammaMin ? CgammaI : CgammaMin;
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
        if (chemistry_ && chem_.of13) {
            // OpenFOAM 13: chemistryModel::solve(tauStar) from the old-time
            // state (rho, p, T, Y old levels), as in laminar::correct.
            rho0_.ensure0(rho_->internal(), rho_->boundary());
            const fv::volScalarField& pf = buoyant_ ? *pt_ : *p_;
            TimeLevels<scalar>& pl = ptLevels();
            pl.ensure0(pf.internal(), pf.boundary());
            // T and Y are at their old levels in the first outer iteration;
            // the later ones start from those again.
            fv::volScalarField& T = thermo_->T();
            const auto swapOld = [&]() {
                swapValues(T.internal(), edcT0_);
                for (label i = 0; i < thermo_->nSpecies(); ++i)
                    swapValues(thermo_->Y(i).internal(), edcY0_[static_cast<std::size_t>(i)]);
            };
            chemistryTimeIndex_ = time_->timeIndex();
            if (newStep) {
                edcT0_ = T.internal().clone();
                edcY0_.clear();
                for (label i = 0; i < thermo_->nSpecies(); ++i) edcY0_.push_back(thermo_->Y(i).internal().clone());
            } else {
                swapOld();
            }
            chemistry_->solveFoundation(0, tauStar.data(), rho0_.c0.data(), pl.c0.data());
            if (!newStep) swapOld();
        } else if (chemistry_) {
            chemistry_->solve(tauStar.data());
        }
    } else if (chem_.of13) {
        correctReaction13();
        profileMark("chemistry");
        return;
    } else {
        if (lts_) {
            // laminar::correct with localEuler: the cell's 1/rDeltaT, capped
            // by maxIntegrationTime when the model's coeffs give one.
            Array<scalar> dtc(nc);
            scalar* o = dtc.data();
            const scalar* rd = rDeltaT_.data();
            const scalar mt = static_cast<scalar>(chem_.maxIntegrationTime);
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    const scalar t = scalar(1) / rd[i];
                    o[i] = mt >= 0 && mt < t ? mt : t;
                });
            chemistry_->solve(dtc.data());
        } else {
            chemistry_->solve(static_cast<scalar>(time_->deltaT()));
        }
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
    if (!chemistry_) {
        parallel_for(nc, VELA_LAMBDA(label i) { q[i] = 0; });
        profileMark("chemistry");
        return;
    }
    chemistry_->Qdot(q);
    if (kap) parallel_for(nc, VELA_LAMBDA(label i) { q[i] = kap[i] * q[i]; });
    profileMark("chemistry");
}

void CompressibleSolver::correctReaction13() {
    // OpenFOAM 13's laminar::correct integrates the chemistry once per time
    // step (the first call), from the old-time state, over
    // min(deltaT, maxIntegrationTime); PaSR::correct then sets kappa from
    // tc and nuEff = nut + mu/rho (the thermo's density).
    const label nc = ctx_->nCells();
    const scalar small = std::numeric_limits<scalar>::epsilon();  // OpenFOAM 13 small
    const bool solveNow = chemistryTimeIndex_ != time_->timeIndex();
    if (chemistry_ && solveNow) {
        chemistryTimeIndex_ = time_->timeIndex();
        rho0_.ensure0(rho_->internal(), rho_->boundary());
        const fv::volScalarField& pf = buoyant_ ? *pt_ : *p_;
        TimeLevels<scalar>& pl = ptLevels();
        pl.ensure0(pf.internal(), pf.boundary());
        const scalar mt = chem_.maxIntegrationTime >= 0 ? static_cast<scalar>(chem_.maxIntegrationTime)
                                                        : std::numeric_limits<scalar>::max() / 10;
        if (lts_) {
            Array<scalar> dtc(nc);
            scalar* o = dtc.data();
            const scalar* rd = rDeltaT_.data();
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    const scalar t = scalar(1) / rd[i];
                    o[i] = t < mt ? t : mt;
                });
            chemistry_->solveFoundation(0, dtc.data(), rho0_.c0.data(), pl.c0.data());
        } else {
            const scalar dt = static_cast<scalar>(time_->deltaT());
            chemistry_->solveFoundation(dt < mt ? dt : mt, nullptr, rho0_.c0.data(), pl.c0.data());
        }
    }
    scalar* kap = kappa_ ? kappa_->internal().data() : nullptr;
    if (kap && chem_.combustionModel == "PaSR") {
        refreshDerivedEpsilon();
        const models::KAndEpsilon ke(*turbulence_);
        const scalar* eps = ke.epsilon;
        const fv::volScalarField* nut = turbulence_->findField("nut");
        const scalar* tn = nut ? nut->internal().data() : nullptr;
        const fv::volScalarField* nuLam = laminarViscosityField();
        fv::volScalarField nuRho(*ctx_, "nu", scalar(0), "calculated");
        if (!nuLam) {
            const scalar* mu = thermo_->mu().internal().data();
            const scalar* rhoS = rho_->internal().data();
            scalar* o = nuRho.internal().data();
            parallel_for(nc, VELA_LAMBDA(label i) { o[i] = mu[i] / rhoS[i]; });
            nuLam = &nuRho;
        }
        const scalar* nl = nuLam->internal().data();
        Array<scalar> tc(nc);
        chemistry_->tc(tc.data());
        const scalar* ptc = tc.data();
        const scalar Cmix = chem_.Cmix;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar nuEff = tn ? tn[i] + nl[i] : nl[i];
                scalar a = nuEff / (eps[i] + small);
                a = a > 0 ? a : scalar(0);
                const scalar tk = Cmix * std::sqrt(a);
                kap[i] = tk > small ? ptc[i] / (ptc[i] + tk) : scalar(1);
            });
    }
    scalar* q = Qdot_->internal().data();
    chemistry_->Qdot(q);
    if (kap) parallel_for(nc, VELA_LAMBDA(label i) { q[i] = kap[i] * q[i]; });
}

void CompressibleSolver::correctDiffusionMulticomponent() {
    // diffusionMulticomponent::correct (laminarIgn off): per reaction k the
    // mixture fraction ft, a Gaussian filter around the stoichiometric ft
    // and the fuel rate Ci muEff prob |grad(YF) & grad(YOx)| where both
    // are positive, relaxed against its (zero) stored iteration.
    const label nc = ctx_->nCells();
    const thermo::ChemistrySettings& ch = chem_;
    const auto& rs = chemistry_->hostReactions();
    const label nr = static_cast<label>(rs.size());
    const fv::volScalarField me = muEff();
    std::vector<Array<scalar>> Rijk;
    std::vector<const scalar*> ptrs;
    const auto pick = [](const std::vector<scalar>& v, label k, scalar def) {
        return v.empty() ? def : v[static_cast<std::size_t>(k)];
    };
    for (label k = 0; k < nr; ++k) {
        const thermo::ReactionData& r = rs[static_cast<std::size_t>(k)];
        const label fi = dmcFuel_[static_cast<std::size_t>(k)], oi = dmcOx_[static_cast<std::size_t>(k)];
        // init(): specieStoichCoeffs (lhs negative, then rhs), s and the
        // stoichiometric air-fuel ratio.
        scalar cF = 0, cO = 0;
        for (int side = 0; side < 2; ++side)
            for (int l = 0; l < (side == 0 ? r.nl : r.nr); ++l) {
                const thermo::ReactionTerm& t = side == 0 ? r.lhs[l] : r.rhs[l];
                const scalar v = side == 0 ? -t.stoich : t.stoich;
                if (t.index == fi) cF = v;
                if (t.index == oi) cO = v;
            }
        const scalar YoxS = pick(ch.dmcYoxStream, k, scalar(0.23)), YfS = pick(ch.dmcYfStream, k, scalar(1));
        const scalar s = (chemistry_->W(oi) * std::abs(cO)) / (chemistry_->W(fi) * std::abs(cF));
        const scalar stoicRatio = s * YfS / YoxS;
        const scalar fStoich = scalar(1.0) / (scalar(1.0) + stoicRatio) + pick(ch.dmcFtCorr, k, scalar(0));
        const scalar sigma = pick(ch.dmcSigma, k, scalar(0.02));
        const scalar oxRes = ch.dmcOxidantRes[static_cast<std::size_t>(k)];
        const scalar oxResM = oxRes > scalar(1e-3) ? oxRes : scalar(1e-3);
        const scalar Ci = pick(ch.dmcCi, k, scalar(1)), alpha = ch.dmcAlpha;
        const scalar fNorm = scalar(1.0) / (sigma * std::sqrt(scalar(2.0) * scalar(3.14159265358979323846)));
        const scalar twoS2 = 2 * (sigma * sigma);
        const fv::volScalarField& Yf = thermo_->Y(fi);
        const fv::volScalarField& Yo = thermo_->Y(oi);
        const auto gF = fv::fvc::grad(Yf, schemes_.grad("grad(" + Yf.name() + ")"));
        const auto gO = fv::fvc::grad(Yo, schemes_.grad("grad(" + Yo.name() + ")"));
        Rijk.emplace_back(nc);
        scalar* R = Rijk.back().data();
        const scalar* yf = Yf.internal().data();
        const scalar* yo = Yo.internal().data();
        const Vec3* pf = gF.internal().data();
        const Vec3* po = gO.internal().data();
        const scalar* mu = me.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar ft = (s * yf[c] - (yo[c] - YoxS)) / (s * YfS + YoxS);
                const scalar oav = yo[c] / oxResM;
                const scalar preExp = scalar(1.0) + oav * oav;
                const scalar d = ft - fStoich;
                const scalar filter = fNorm * std::exp(-(d * d) / twoS2);
                const scalar prob = preExp * filter;
                const scalar g = dot(pf[c], po[c]);
                const scalar v = Ci * mu[c] * prob * (g < 0 ? -g : g) * (yo[c] > 0 ? scalar(1) : scalar(0)) *
                                 (yf[c] > 0 ? scalar(1) : scalar(0));
                R[c] = scalar(0) + alpha * (v - scalar(0));  // Rijk.relax(alpha), prevIter 0
            });
    }
    for (const Array<scalar>& a : Rijk) ptrs.push_back(a.data());
    chemistry_->setReactionRatesFromFuel(ptrs, dmcFuel_);
}

void CompressibleSolver::addRate(fv::fvScalarMatrix& eqn, const scalar* rate, const scalar* kappa) const {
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

}  // namespace vela::solvers
