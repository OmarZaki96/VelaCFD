// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// N immiscible phases with VOF interfaces (vela/solvers/multiphase_inter.hpp),
// OpenFOAM multiphaseInterFoam on a static mesh. The term order follows
// OpenFOAM's expressions so that the round-off of the two codes stays
// comparable.
#include "vela/solvers/multiphase_inter.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar absS(scalar a) { return a < 0 ? -a : a; }

fv::volScalarField calculated(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or
// "x x [dims] 1;".
scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

std::pair<std::string, std::string> pairKey(const std::string& a, const std::string& b) {
    return a < b ? std::make_pair(a, b) : std::make_pair(b, a);
}

// 1 on boundary faces whose value an arithmetic update changes (OpenFOAM's
// fixedValue conditions ignore +=), 0 elsewhere.
Array<scalar> updatableFaces(const fv::volScalarField& f) {
    std::vector<scalar> m(static_cast<std::size_t>(f.context().nBoundaryFaces()), scalar(1));
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (!pf.fixesValue() || pf.assignable()) continue;
        for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
    }
    return Array<scalar>(m);
}

}  // namespace

// ============================================================== set-up

MultiphaseInterSolver::MultiphaseInterSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, [] {
          DeferSetup d;
          // An incompressible mixture: a closed domain needs pRefCell
          // (v1912). OpenFOAM 13's incompressibleMultiphaseVoF builds its
          // pressureReference with pRefRequired false: p_rgh has no level
          // set and p is not shifted.
          d.pressureReference = !io::foundationDialect();
          d.noPressureReference = io::foundationDialect();
          d.mrf = MRFUse::full;
          // v1912 multiphaseInterFoam runs on a dynamicFvMesh (its
          // tutorial mixerVesselAMI2D names the multiphaseInterDyMFoam of
          // older versions); refinement is not ported.
          d.movingMesh = true;
          return d;
      }()) {
    if (lts_)
        io::refuse("multiphaseInterFoamLTS",
                   "local time stepping (localEuler) in multiphaseInterFoam cases is not implemented yet");
    // The phase fractions are always advanced explicitly (v1912's
    // multiphaseMixture never reads ddt(alpha)); the momentum equation and
    // ddtCorr take Euler or CrankNicolson.
    for (const char* term : {"ddt(rho,U)", "ddt(U)"}) {
        const fv::DdtScheme::Kind k = schemes_.ddt(term).kind;
        if (k != fv::DdtScheme::Kind::Euler && k != fv::DdtScheme::Kind::CrankNicolson)
            io::refuse("multiphaseInterFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                                     " must be Euler or CrankNicolson in multiphaseInterFoam cases");
    }
    if (!fvOptions_->empty())
        io::refuse("multiphaseInterFoamFvOptions", "fvOptions in multiphaseInterFoam cases are not implemented yet");
    readMultiphase();
    initMultiphaseFields();
    startTimeIndex_ = time_->timeIndex();
    // OpenFOAM 13's incompressibleMultiphaseVoF never validates its
    // momentum transport model: the first step uses nut as read.
    createTurbulence(nullptr, !io::foundationDialect());
    setupCorrectPhiAndMotion();
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

MultiphaseInterSolver::MultiphaseInterSolver(const std::string& caseDir, std::ostream& log, DeferSetup d)
    : InterSolver(caseDir, log, d) {}

MultiphaseInterSolver::~MultiphaseInterSolver() = default;

void MultiphaseInterSolver::readMultiphase() {
    log_ << "Reading transportProperties\n\n";
    std::string file;
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readPhaseTransportProperties(case_.dir(), case_.parseOptions(), file, true);
    io::notices().watch(tp, file, {});
    transportDict_ = &tp;

    // phases ( name { transportModel Newtonian; nu ...; rho ...; } ... )
    const io::Entry* pe = tp.findEntry("phases");
    if (!pe || !pe->isStream()) throw std::runtime_error(file + ": phases ( <name> { ... } ... ) expected");
    const std::string text = io::toString(pe->stream());
    const auto a = text.find('('), b = text.rfind(')');
    if (a == std::string::npos || b == std::string::npos || b < a)
        throw std::runtime_error(file + ": phases ( <name> { ... } ... ) expected");
    static thread_local io::Dictionary pd;
    pd = io::parseDictionary(text.substr(a + 1, b - a - 1), file + "/phases");
    for (const io::Entry* e : pd.entries()) {
        if (!e->isDict()) throw std::runtime_error(file + ": phases: " + e->keyword() + " is not a dictionary");
        const io::Dictionary& d = e->dict();
        Phase ph;
        ph.name = e->keyword();
        std::string model = "Newtonian";
        if (!d.readIfPresent("transportModel", model)) d.readIfPresent("viscosityModel", model);
        if (model == "constant") model = "Newtonian";
        if (model != "Newtonian")
            io::refuse("transportModel", file + ": phase " + ph.name + " transport model " + model +
                                             " is not implemented for multiphaseInterFoam (Newtonian only)");
        log_ << "Selecting incompressible transport model " << model << "\n";
        ph.nu = entryValue(d, "nu");
        ph.rho = entryValue(d, "rho");
        phases_.push_back(std::move(ph));
    }
    if (phases_.size() < 2) throw std::runtime_error(file + ": phases must name at least two phases");

    readSigmas(tp, file);
    readGravity();
    readMultiphaseControls();
}

void MultiphaseInterSolver::readSigmas(const io::Dictionary& tp, const std::string& file) {
    // sigmas ( (a b) value ... )
    const io::Entry* se = tp.findEntry("sigmas");
    if (!se || !se->isStream()) throw std::runtime_error(file + ": sigmas ( (<phase> <phase>) <value> ... ) expected");
    io::TokenStream ts(se->stream(), file + ": sigmas");
    ts.expectPunct('(');
    while (!ts.peek().isPunct(')')) {
        ts.expectPunct('(');
        std::string p1, p2;
        io::readValue(ts, p1);
        io::readValue(ts, p2);
        ts.expectPunct(')');
        double s = 0;
        io::readValue(ts, s);
        sigmas_[pairKey(p1, p2)] = static_cast<scalar>(s);
    }
    ts.expectPunct(')');
    for (std::size_t i = 0; i < phases_.size(); ++i)
        for (std::size_t j = i + 1; j < phases_.size(); ++j)
            if (!sigmas_.count(pairKey(phases_[i].name, phases_[j].name)))
                throw std::runtime_error(file + ": sigmas: no value for the interface (" + phases_[i].name + " " +
                                         phases_[j].name + ")");
}

void MultiphaseInterSolver::readMultiphaseControls() {
    // alphaControls: solverDict("alpha"); MULES reads each phase's own.
    const std::string alphaKey = "alpha";
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaKey);
    const bool foundation = io::foundationDialect();
    if (const io::Entry* e = ad.findEntry("nAlphaSubCycles");
        foundation && e && e->isStream() && !(e->stream().size() == 1 && e->stream()[0].isNumber())) {
        // OpenFOAM 13: a Function1 of the interface Courant number.
        nAlphaSubCyclesFn_ = fv::Function1<scalar>::New("nAlphaSubCycles", ad);
        nAlphaSubCycles_ = 1;
    } else {
        nAlphaSubCycles_ = foundation ? ad.getOrDefault<label>("nAlphaSubCycles", 1) : ad.get<label>("nAlphaSubCycles");
    }
    cAlpha_ = foundation ? ad.getOrDefault<scalar>("cAlpha", 0) : ad.get<scalar>("cAlpha");
    // OpenFOAM Foundation's alpha nCorrectors (io::Case gives it as
    // nAlphaCorr) has no v1912 multiphaseInterFoam counterpart.
    if (const io::Entry* e = ad.findEntry("nAlphaCorr"); e && foundation) {
        e->markUsed();
        if (ad.get<label>("nAlphaCorr") != 1)
            io::notices().approximated(ad.sourceName(), "nCorrectors",
                                       "multiphaseInterFoam (v1912) solves the phase fractions once per step");
    }
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    for (Phase& ph : phases_) {
        const std::string key = "alpha." + ph.name;
        const io::Dictionary& d = io::solverDict(case_.fvSolution(), key);
        // OpenFOAM 13's incompressibleMultiphaseVoF limits every phase with
        // the MULES controls of solverDict(alpha) and its own limiter.
        ph.mules = foundation ? fv::mules::readFoundationControls(ad) : fv::mules::readControls(d, false);
        // Explicit MULES solves no linear system.
        for (const io::Entry* e : d.entries())
            for (const char* k :
                 {"solver", "smoother", "preconditioner", "tolerance", "relTol", "maxIter", "minIter", "nSweeps"})
                if (e->keyword() == k) e->markUsed();
    }
    const io::Dictionary* pimple = case_.fvSolution().findDict(algorithm_);
    if ((nAlphaSubCycles_ > 1 || nAlphaSubCyclesFn_) && pimple &&
        pimple->getOrDefault<label>("nOuterCorrectors", 1) > 1)
        io::refuse("multiphaseInterFoamSubCycles",
                   "alpha sub-cycles (nAlphaSubCycles > 1) together with nOuterCorrectors > 1 in "
                   "multiphaseInterFoam cases are not implemented yet");
    phase1_ = phases_[0].name;
    phase2_ = phases_[1].name;
}

void MultiphaseInterSolver::readPhaseFractions() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();

    for (Phase& ph : phases_) {
        const std::string name = "alpha." + ph.name;
        log_ << "Reading field " << name << "\n\n";
        ph.data = case_.readField(name, startTimeName_);
        ph.alpha = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ph.data));
        ctx_->registry().add(*ph.alpha);
        ph.old = ph.alpha->internal().clone();
        // alphaContactAngle: the angles of each pair (thetaProperties
        // ( (a b) theta0 uTheta thetaA thetaR ... )).
        ph.theta.resize(static_cast<std::size_t>(ph.alpha->nPatches()));
        for (label i = 0; i < ph.alpha->nPatches(); ++i) {
            if (ph.alpha->patchField(i).type() != "alphaContactAngle") continue;
            const io::PatchFieldData& pd = ph.data.patches.at(static_cast<std::size_t>(i));
            const io::Entry* te = pd.dict.findEntry("thetaProperties");
            // OpenFOAM Foundation: contactAngleProperties { <other phase> { theta0 ...; } ... }.
            if (const io::Dictionary* cp = pd.dict.findDict("contactAngleProperties"); cp && !te) {
                for (const io::Entry* e : cp->entries()) {
                    if (!e->isDict()) continue;
                    e->markUsed();
                    const io::Dictionary& d = e->dict();
                    ThetaProps tp;
                    tp.first = ph.name;
                    tp.theta0 = entryValue(d, "theta0");
                    tp.uTheta = d.found("uTheta") ? entryValue(d, "uTheta") : scalar(0);
                    tp.thetaA = d.found("thetaA") ? entryValue(d, "thetaA") : scalar(0);
                    tp.thetaR = d.found("thetaR") ? entryValue(d, "thetaR") : scalar(0);
                    ph.theta[static_cast<std::size_t>(i)][pairKey(ph.name, e->keyword())] = tp;
                }
                continue;
            }
            if (!te || !te->isStream())
                throw std::runtime_error(name + ": patch " + pd.name + ": alphaContactAngle needs thetaProperties");
            io::TokenStream ts(te->stream(), name + ": patch " + pd.name + ": thetaProperties");
            if (!ts.eof() && ts.peek().isNumber()) ts.next();  // written form: N ( ... )
            ts.expectPunct('(');
            while (!ts.peek().isPunct(')')) {
                ts.expectPunct('(');
                ThetaProps tp;
                std::string p2;
                io::readValue(ts, tp.first);
                io::readValue(ts, p2);
                ts.expectPunct(')');
                double v[4];
                for (double& x : v) io::readValue(ts, x);
                tp.theta0 = static_cast<scalar>(v[0]);
                tp.uTheta = static_cast<scalar>(v[1]);
                tp.thetaA = static_cast<scalar>(v[2]);
                tp.thetaR = static_cast<scalar>(v[3]);
                ph.theta[static_cast<std::size_t>(i)][pairKey(tp.first, p2)] = tp;
            }
            ts.expectPunct(')');
        }
    }
    // InterSolver's alpha1 is the first phase (Courant number, logs).
    alpha1_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, phases_[0].data));
    alpha1_->internal() = phases_[0].alpha->internal().clone();
    alphas_ = std::make_unique<fv::volScalarField>(calculated(ctx, "alphas"));
    calcAlphas();

    {
        scalar s[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; }), static_cast<scalar>(nc)};
        parallel::sum(s, 2);
        deltaN_ = startValue("deltaN", scalar(1e-8) / std::cbrt(s[0] / s[1]));
    }
}

void MultiphaseInterSolver::initMultiphaseFields() {
    const fv::FvContext& ctx = *ctx_;
    readPhaseFractions();

    rho_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rho"));
    nu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "nu"));
    rhoNu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "(rho*nuEff)"));
    mu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "(rho*nu)"));
    updateRho();
    correctMixture();
    readWrittenRho();
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();
    rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));

    makeGh();

    // p = p_rgh + rho gh, with the reference level when p_rgh has none.
    pStatic_ = std::make_unique<fv::volScalarField>(calculated(ctx, "p"));
    updateStaticPressure(true);
    ctx_->registry().add(*pStatic_);
    readRhoUDdt0();
}

const fv::volScalarField* MultiphaseInterSolver::findExtraScalarField(const std::string& name) const {
    for (const Phase& ph : phases_)
        if (name == ph.alpha->name()) return ph.alpha.get();
    if (alphas_ && name == "alphas") return alphas_.get();
    if (pStatic_ && name == pStatic_->name()) return pStatic_.get();
    if (rho_ && name == "rho") return rho_.get();
    return nullptr;
}

void MultiphaseInterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    for (const Phase& ph : phases_) data.push_back(toFieldData(*ph.alpha, ph.data));
    data.push_back(toFieldData(*alphas_, dimensions(0, 0, 0), "calculated"));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
}

scalar MultiphaseInterSolver::sigma(label i, label j) const {
    return sigmas_.at(pairKey(phases_[static_cast<std::size_t>(i)].name, phases_[static_cast<std::size_t>(j)].name));
}

// ============================================================== mixture

void MultiphaseInterSolver::calcAlphas() {
    // alphas = sum_i i alpha_i
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* oi = alphas_->internal().data();
    scalar* ob = alphas_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = 0; });
    parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = 0; });
    scalar level = 0;
    for (const Phase& ph : phases_) {
        const scalar* ai = ph.alpha->internal().data();
        const scalar* ab = ph.alpha->boundary().data();
        const scalar l = level;
        parallel_for(nc, VELA_LAMBDA(label i) { oi[i] += l * ai[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] += l * ab[i]; });
        level += 1;
    }
}

void MultiphaseInterSolver::updateRho() {
    // rho = sum_i alpha_i rho_i
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* ri = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        const scalar r = phases_[k].rho;
        const scalar* ai = phases_[k].alpha->internal().data();
        const scalar* ab = phases_[k].alpha->boundary().data();
        if (k == 0) {
            parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = ai[i] * r; });
            parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = ab[i] * r; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { ri[i] += ai[i] * r; });
            parallel_for(nb, VELA_LAMBDA(label i) { rb[i] += ab[i] * r; });
        }
    }
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void MultiphaseInterSolver::correctMixture() {
    // nu = mu/rho, mu = sum_i alpha_i rho_i nu_i, rho = sum_i alpha_i rho_i
    // (a temporary, so not the momentum equation's rho).
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    Array<scalar> mi(nc), mb(nb), ri(nc), rb(nb);
    scalar* m = mi.data();
    scalar* mB = mb.data();
    scalar* r = ri.data();
    scalar* rB = rb.data();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        const scalar rk = phases_[k].rho, mk = phases_[k].rho * phases_[k].nu;
        const scalar* ai = phases_[k].alpha->internal().data();
        const scalar* ab = phases_[k].alpha->boundary().data();
        const bool first = k == 0;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                m[i] = first ? ai[i] * mk : m[i] + ai[i] * mk;
                r[i] = first ? ai[i] * rk : r[i] + ai[i] * rk;
            });
        parallel_for(
            nb, VELA_LAMBDA(label i) {
                mB[i] = first ? ab[i] * mk : mB[i] + ab[i] * mk;
                rB[i] = first ? ab[i] * rk : rB[i] + ab[i] * rk;
            });
    }
    scalar* ni = nu_->internal().data();
    scalar* nbv = nu_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ni[i] = m[i] / r[i]; });
    parallel_for(nb, VELA_LAMBDA(label i) { nbv[i] = rB[i] != 0 ? mB[i] / rB[i] : scalar(0); });
    if (ctx_->nGhosts() > 0) nu_->updateGhosts();
}

fv::volScalarField MultiphaseInterSolver::normalAlpha(label k) const {
    const fv::volScalarField& a = *phases_[static_cast<std::size_t>(k)].alpha;
    fv::volScalarField f =
        calculated(*ctx_, io::esiSince(2306) ? "clamp01(" + a.name() + ")" : "min(max(" + a.name() + ",0),1)");
    f.internal() = a.internal().clone();
    f.boundary() = a.boundary().clone();
    scalar* c = f.internal().data();
    scalar* b = f.boundary().data();
    parallel_for(
        ctx_->nCellsWithGhosts(),
        VELA_LAMBDA(label i) { c[i] = c[i] < 0 ? scalar(0) : (c[i] > 1 ? scalar(1) : c[i]); });
    parallel_for(
        ctx_->nBoundaryFaces(), VELA_LAMBDA(label i) { b[i] = b[i] < 0 ? scalar(0) : (b[i] > 1 ? scalar(1) : b[i]); });
    return f;
}

MultiphaseInterSolver::AlphaFaces MultiphaseInterSolver::alphaFaces() const {
    AlphaFaces faces;
    faces.gradf.reserve(phases_.size());
    faces.af.reserve(phases_.size());
    for (label k = 0; k < nPhases(); ++k) {
        std::optional<fv::volScalarField> limited;
        if (limitedNormals_) limited.emplace(normalAlpha(k));
        const fv::volScalarField& a = limited ? *limited : *phases_[static_cast<std::size_t>(k)].alpha;
        faces.gradf.push_back(fv::fvc::interpolate(fv::fvc::grad(a, schemes_.grad("grad(" + a.name() + ")"))));
        faces.af.push_back(fv::fvc::interpolate(a));
    }
    return faces;
}

fv::surfaceScalarField MultiphaseInterSolver::nHatf(label i, label j, bool contactAngle,
                                                    const AlphaFaces* faces) const {
    // gradAlphaf = interpolate(alpha_j) interpolate(grad(alpha_i))
    //            - interpolate(alpha_i) interpolate(grad(alpha_j)),
    // nHatfv = gradAlphaf/(|gradAlphaf| + deltaN), nHatf = nHatfv . Sf.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
    std::optional<fv::surfaceVectorField> giLocal, gjLocal;
    std::optional<fv::surfaceScalarField> aiLocal, ajLocal;
    if (!faces && limitedNormals_) {
        const fv::volScalarField li = normalAlpha(i), lj = normalAlpha(j);
        giLocal.emplace(fv::fvc::interpolate(fv::fvc::grad(li, schemes_.grad("grad(" + li.name() + ")"))));
        gjLocal.emplace(fv::fvc::interpolate(fv::fvc::grad(lj, schemes_.grad("grad(" + lj.name() + ")"))));
        aiLocal.emplace(fv::fvc::interpolate(li));
        ajLocal.emplace(fv::fvc::interpolate(lj));
    } else if (!faces) {
        giLocal.emplace(fv::fvc::interpolate(fv::fvc::grad(ai, schemes_.grad("grad(" + ai.name() + ")"))));
        gjLocal.emplace(fv::fvc::interpolate(fv::fvc::grad(aj, schemes_.grad("grad(" + aj.name() + ")"))));
        aiLocal.emplace(fv::fvc::interpolate(ai));
        ajLocal.emplace(fv::fvc::interpolate(aj));
    }
    const auto ui = static_cast<std::size_t>(i), uj = static_cast<std::size_t>(j);
    const fv::surfaceVectorField& gi = faces ? faces->gradf[ui] : *giLocal;
    const fv::surfaceVectorField& gj = faces ? faces->gradf[uj] : *gjLocal;
    const fv::surfaceScalarField& aif = faces ? faces->af[ui] : *aiLocal;
    const fv::surfaceScalarField& ajf = faces ? faces->af[uj] : *ajLocal;
    fv::surfaceScalarField out(ctx, "nHatf", scalar(0));
    scalar* o = out.values().data();
    const Vec3* gip = gi.values().data();
    const Vec3* gjp = gj.values().data();
    const scalar* aip = aif.values().data();
    const scalar* ajp = ajf.values().data();
    const scalar dN = deltaN_;
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                o[f] = 0;
                return;
            }
            const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
            const Vec3 n = g / (std::sqrt(dot(g, g)) + dN);
            o[f] = dot(n, v.m.Sf[f]);
        });
    if (!contactAngle) return out;
    // correctContactAngle: on walls where alpha_i is an alphaContactAngle
    // condition, the normal is turned to make the pair's angle with the
    // wall (dynamic with uTheta > 0).
    const Phase& pi = phases_[static_cast<std::size_t>(i)];
    const std::string& nj = phases_[static_cast<std::size_t>(j)].name;
    for (std::size_t p = 0; p < pi.theta.size(); ++p) {
        if (pi.theta[p].empty()) continue;
        const auto it = pi.theta[p].find(pairKey(pi.name, nj));
        if (it == pi.theta[p].end())
            throw std::runtime_error(ai.name() + ": patch " + ctx.patches()[p].name +
                                     ": thetaProperties has no entry for the interface (" + pi.name + " " + nj + ")");
        const ThetaProps& tp = it->second;
        const bool matched = tp.first == pi.name;
        const scalar deg = scalar(M_PI / 180.0);
        const scalar theta0 = (matched ? tp.theta0 : 180 - tp.theta0) * deg;
        const scalar thetaA = (matched ? tp.thetaA : 180 - tp.thetaA) * deg;
        const scalar thetaR = (matched ? tp.thetaR : 180 - tp.thetaR) * deg;
        const scalar uTheta = tp.uTheta;
        const bool dynamic = uTheta > kSmall;
        const fv::PatchField<scalar>& pf = ai.patchField(static_cast<label>(p));
        const label start = ctx.patches()[p].start, nInt = v.m.nInternalFaces;
        const Vec3* Ui = U_->internal().data();
        const Vec3* Ub = U_->boundary().data();
        parallel_for(
            pf.size(), VELA_LAMBDA(label k) {
                const label f = start + k;
                const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
                Vec3 nP = g / (std::sqrt(dot(g, g)) + dN);
                const Vec3 Af = v.m.Sf[f] / v.m.magSf[f];
                scalar theta = theta0;
                if (dynamic) {
                    Vec3 uw = Ui[v.m.owner[f]] - Ub[f - nInt];
                    uw = uw - dot(Af, uw) * Af;
                    Vec3 nw = nP - dot(Af, nP) * Af;
                    nw = nw / (std::sqrt(dot(nw, nw)) + kSmall);
                    theta += (thetaA - thetaR) * std::tanh(dot(nw, uw) / uTheta);
                }
                const scalar a12 = dot(nP, Af);
                const scalar b1 = std::cos(theta);
                const scalar b2 = std::cos(std::acos(a12) - theta);
                const scalar det = scalar(1) - a12 * a12;
                const scalar a = (b1 - a12 * b2) / det;
                const scalar b = (b2 - a12 * b1) / det;
                nP = a * Af + b * nP;
                nP = nP / (std::sqrt(dot(nP, nP)) + dN);
                o[f] = dot(nP, v.m.Sf[f]);
            });
    }
    return out;
}

fv::volScalarField MultiphaseInterSolver::curvature(label i, label j, const AlphaFaces* faces) const {
    const auto divN = fv::fvc::div(nHatf(i, j, true, faces));
    fv::volScalarField K = calculated(*ctx_, "K");
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* ki = K.internal().data();
    scalar* kb = K.boundary().data();
    const scalar* di = divN.internal().data();
    const scalar* db = divN.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ki[c] = -di[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { kb[b] = -db[b]; });
    if (ctx_->nGhosts() > 0) K.updateGhosts();
    return K;
}

fv::surfaceScalarField MultiphaseInterSolver::pRghFaceForce() const {
    // surfaceTensionForce - ghf snGrad(rho), with
    // surfaceTensionForce = sum over pairs sigma_ij interpolate(K_ij)
    //   (interpolate(alpha_j) snGrad(alpha_i) - interpolate(alpha_i) snGrad(alpha_j)).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    fv::surfaceScalarField out(ctx, "faceForce", scalar(0));
    scalar* o = out.values().data();
    const label n = nPhases();
    // Every phase's face values, gradients and snGrad once for all pairs.
    const AlphaFaces faces = alphaFaces();
    // The force itself takes the phase fractions as they are.
    std::vector<fv::surfaceScalarField> rawFaces;
    if (limitedNormals_)
        for (const Phase& ph : phases_) rawFaces.push_back(fv::fvc::interpolate(*ph.alpha));
    const std::vector<fv::surfaceScalarField>& alphaf = limitedNormals_ ? rawFaces : faces.af;
    std::vector<fv::surfaceScalarField> snGrads;
    snGrads.reserve(phases_.size());
    for (const Phase& ph : phases_) {
        const fv::volScalarField& a = *ph.alpha;
        snGrads.push_back(
            fv::fvc::snGrad(a, schemes_.snGrad("snGrad(" + a.name() + ")"), schemes_.grad("grad(" + a.name() + ")")));
    }
    for (label i = 0; i < n; ++i) {
        for (label j = i + 1; j < n; ++j) {
            const scalar s = sigma(i, j);
            const auto Kf = fv::fvc::interpolate(curvature(i, j, &faces));
            const fv::surfaceScalarField& aif = alphaf[static_cast<std::size_t>(i)];
            const fv::surfaceScalarField& ajf = alphaf[static_cast<std::size_t>(j)];
            const fv::surfaceScalarField& sni = snGrads[static_cast<std::size_t>(i)];
            const fv::surfaceScalarField& snj = snGrads[static_cast<std::size_t>(j)];
            const scalar* k = Kf.values().data();
            const scalar* ip = aif.values().data();
            const scalar* jp = ajf.values().data();
            const scalar* si = sni.values().data();
            const scalar* sj = snj.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += s * k[f] * (jp[f] * si[f] - ip[f] * sj[f]);
                });
        }
    }
    const auto snR = fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
    const scalar* sr = snR.values().data();
    const scalar* gf = ghf_->values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? o[f] - gf[f] * sr[f] : scalar(0); });
    return out;
}

// ============================================================== alpha

void MultiphaseInterSolver::solveMixture() {
    // multiphaseMixture::solve. The phases' Newtonian viscosity models need
    // no correction.
    updateAlphaSubCycles();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const label nf = ctx_->nFaces();
    if (nAlphaSubCycles_ > 1) {
        fv::surfaceScalarField sum(*ctx_, "rhoPhiSum", scalar(0));
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        for (label k = 0; k < nAlphaSubCycles_; ++k) {
            // Each sub-cycle starts from the previous one.
            if (k > 0)
                for (Phase& ph : phases_) ph.old = ph.alpha->internal().clone();
            {
                // fvMesh::Vsc()/Vsc0() while sub-cycling a deforming mesh.
                static const bool fullVsc = std::getenv("VELA_MULTIPHASE_SUBCYCLE_FULL_VOLUMES") != nullptr;
                const scalar n = static_cast<scalar>(nAlphaSubCycles_);
                const fv::mules::SubCycleVolumes vsc(*ctx_, fullVsc ? 1.0 : double((k + 1) / n),
                                                     fullVsc ? 0.0 : double(k / n));
                solveAlphas(dts);
            }
            const scalar w = dts / dt;
            scalar* s = sum.values().data();
            const scalar* r = rhoPhi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { s[f] += w * r[f]; });
        }
        rhoPhi_->values() = std::move(sum.values());
    } else {
        solveAlphas(dt);
    }
    flushPhaseFractions();
    correctMixture();
    alpha1_->internal() = phases_[0].alpha->internal().clone();
    alpha1_->boundary() = phases_[0].alpha->boundary().clone();
    profileMark("alpha equation");
}

std::vector<fv::surfaceScalarField> MultiphaseInterSolver::limitedCorrections(scalar dt) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    const fv::surfaceScalarField& phi = *phi_;
    const label n = nPhases();
    const scalar rDt = scalar(1) / dt;

    // phic = min(cAlpha |phi/|Sf||, max(|phi/|Sf||)) on all faces.
    fv::surfaceScalarField phic(ctx, "phic", scalar(0));
    {
        scalar* pc = phic.values().data();
        const scalar* ph = phi.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = v.active(f) != 0 ? absS(ph[f] / v.m.magSf[f]) : scalar(0); });
        const scalar cA = cAlpha_;
        if (parallel::active()) {
            const scalar mx =
                parallel::max(parallel_max<scalar>(nf, VELA_LAMBDA(label f) { return pc[f]; }, scalar(0)));
            parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = minS(cA * pc[f], mx); });
        } else {
            // The maximum stays on the device (no host wait). Every pc is
            // >= 0, so the -max initial value gives parallel_max's result.
            using Max = SumsMaxes<0>;
            if (phicMax_.size() == 0) phicMax_ = Array<scalar>(sizeof(Max) / sizeof(scalar));
            Max* m = reinterpret_cast<Max*>(phicMax_.data());
            parallel_sum_to<Max>(
                nf,
                VELA_LAMBDA(label f) {
                    Max e;
                    e.v[0] = pc[f];
                    return e;
                },
                m);
            parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = minS(cA * pc[f], m->v[0]); });
        }
    }

    const fv::DivScheme alphaScheme = schemes_.div("div(phi,alpha)");
    const fv::DivScheme alpharScheme = schemes_.div("div(phirb,alpha)");
    std::vector<fv::surfaceScalarField> corrs;
    corrs.reserve(static_cast<std::size_t>(n));
    // The alphas do not change until the explicit update: one set of face
    // values and gradients serves every pair's nHatf.
    const AlphaFaces faces = alphaFaces();
    for (label i = 0; i < n; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        const fv::GradScheme gradI = schemes_.grad("grad(" + ai.name() + ")");
        // flux(phi, alpha_i, alphaScheme)
        const auto aif = fv::fvc::interpolate(phi, ai, alphaScheme.interp, gradI);
        corrs.emplace_back(ctx, "phi" + pi.name + "Corr");
        fv::surfaceScalarField& c = corrs.back();
        {
            scalar* o = c.values().data();
            const scalar* ph = phi.values().data();
            const scalar* af = aif.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * af[f] : scalar(0); });
        }
        for (label j = 0; j < n; ++j) {
            if (j == i) continue;
            const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
            const fv::GradScheme gradJ = schemes_.grad("grad(" + aj.name() + ")");
            // + flux(-flux(-phir, alpha_j, alpharScheme), alpha_i, alpharScheme),
            // phir = phic nHatf(alpha_i, alpha_j).
            const auto nh = nHatf(i, j, false, &faces);
            fv::surfaceScalarField mphir(ctx, "-phir");
            {
                scalar* m = mphir.values().data();
                const scalar* pc = phic.values().data();
                const scalar* h = nh.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = -(pc[f] * h[f]); });
            }
            const auto ajf = fv::fvc::interpolate(mphir, aj, alpharScheme.interp, gradJ);
            fv::surfaceScalarField mflux(ctx, "-flux(-phir,alpha)");
            {
                scalar* m = mflux.values().data();
                const scalar* p = mphir.values().data();
                const scalar* a = ajf.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
            }
            const auto air = fv::fvc::interpolate(mflux, ai, alpharScheme.interp, gradI);
            scalar* o = c.values().data();
            const scalar* m = mflux.values().data();
            const scalar* a = air.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += m[f] * a[f];
                });
        }
        fv::mules::limitCorr(ai, pi.old, rDt, phi, c, scalar(1), scalar(0), pi.mules);
    }
    {
        std::vector<fv::surfaceScalarField*> ptrs;
        for (auto& c : corrs) ptrs.push_back(&c);
        fv::mules::limitSum(ptrs);
    }
    return corrs;
}

void MultiphaseInterSolver::addUpwindFlux(label i, fv::surfaceScalarField& corr) const {
    // upwind<scalar>(mesh, phi).flux(alpha): boundary faces take the
    // boundary value.
    const fv::FvView v = ctx_->view();
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    scalar* o = corr.values().data();
    const scalar* ph = phi_->values().data();
    const scalar* a = ai.internal().data();
    const scalar* ab = ai.boundary().data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                o[f] = 0;
                return;
            }
            scalar w;
            if (f < v.m.nInternalFaces) {
                w = ph[f] >= 0 ? a[v.m.owner[f]] : a[v.m.neighbour[f]];
            } else {
                w = ab[f - v.m.nInternalFaces];
            }
            o[f] += ph[f] * w;
        });
}

void MultiphaseInterSolver::solveAlphas(scalar dt) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    const label n = nPhases();
    const scalar rDt = scalar(1) / dt;
    std::vector<fv::surfaceScalarField> corrs = limitedCorrections(dt);

    // alphaPhi = corr + upwind flux; explicit update; rhoPhi; sumAlpha.
    Array<scalar> sumI(nc), sumB(nb);
    scalar* si = sumI.data();
    scalar* sb = sumB.data();
    parallel_for(nc, VELA_LAMBDA(label c) { si[c] = 0; });
    parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = 0; });
    scalar* rp = rhoPhi_->values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { rp[f] = 0; });
    for (label i = 0; i < n; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        fv::surfaceScalarField& ap = corrs[static_cast<std::size_t>(i)];
        addUpwindFlux(i, ap);
        fv::mules::explicitUpdate(ai, pi.old, rDt, ap);
        {
            const scalar r = pi.rho;
            const scalar* a = ap.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { rp[f] += a[f] * r; });
            const scalar* x = ai.internal().data();
            const scalar* xb = ai.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { si[c] += x[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { sb[b] += xb[b]; });
        }
    }
    logPhaseFractions(sumI);

    // alpha += alpha (1 - sumAlpha) against drift (fixed-value boundary
    // faces keep their values, as OpenFOAM's fixedValue ignores +=).
    for (Phase& pi : phases_) {
        fv::volScalarField& ai = *pi.alpha;
        if (pi.updatable.size() != nb) pi.updatable = updatableFaces(ai);
        const Array<scalar>& upd = pi.updatable;
        scalar* x = ai.internal().data();
        scalar* xb = ai.boundary().data();
        const scalar* u = upd.data();
        parallel_for(nc, VELA_LAMBDA(label c) { x[c] += x[c] * (scalar(1) - si[c]); });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (u[b] != 0) xb[b] += xb[b] * (scalar(1) - sb[b]);
            });
        if (ctx.nGhosts() > 0) ai.updateGhosts();
    }
    calcAlphas();
}

// The volume fraction statistics of each phase and of their sum are
// reduced on the device without the host waiting (one SumsMaxes<2> each,
// the values of separate reductions) and printed by flushPhaseFractions
// once the alpha equation is done: one host wait per time step instead of
// four per phase and sub-cycle.
void MultiphaseInterSolver::logPhaseFractions(const Array<scalar>& sumAlpha) {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    using Stats = SumsMaxes<2>;
    constexpr label per = sizeof(Stats) / sizeof(scalar);
    const label nStats = nPhases() + 1;
    const label slots = std::max<label>(nAlphaSubCycles_, 1);
    if (pendingFractions_ == slots) flushPhaseFractions();
    if (fractionStats_.size() != slots * nStats * per) fractionStats_ = Array<scalar>(slots * nStats * per);
    Stats* out = reinterpret_cast<Stats*>(fractionStats_.data()) + pendingFractions_ * nStats;
    for (label i = 0; i < nStats; ++i) {
        const scalar* a =
            i < nPhases() ? phases_[static_cast<std::size_t>(i)].alpha->internal().data() : sumAlpha.data();
        parallel_sum_to<Stats>(
            nc,
            VELA_LAMBDA(label c) {
                Stats e;
                e.v[0] = a[c] * v.m.V[c];
                e.v[1] = v.m.V[c];
                e.v[2] = a[c];
                e.v[3] = -a[c];
                return e;
            },
            out + i);
    }
    ++pendingFractions_;
}

void MultiphaseInterSolver::flushPhaseFractions() {
    if (pendingFractions_ == 0) return;
    const label nStats = nPhases() + 1;
    constexpr label per = sizeof(SumsMaxes<2>) / sizeof(scalar);
    std::vector<scalar> h(static_cast<std::size_t>(pendingFractions_ * nStats * per));
    mem::copyBackendToHost(h.data(), fractionStats_.data(), h.size() * sizeof(scalar));
    for (label k = 0; k < pendingFractions_; ++k) {
        for (label i = 0; i < nStats; ++i) {
            const scalar* q = h.data() + (k * nStats + i) * per;
            scalar s[2] = {q[0], q[1]};
            parallel::sum(s, 2);
            const scalar mean = s[0] / s[1];
            const scalar mx = parallel::max(q[2]);
            const scalar mn = -parallel::max(q[3]);
            log_ << (i < nPhases() ? phases_[static_cast<std::size_t>(i)].name + " volume fraction"
                                   : std::string("Phase-sum volume fraction"))
                 << ", min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
        }
    }
    pendingFractions_ = 0;
}

void MultiphaseInterSolver::alphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    // nearInterface = max over the phases of pos0(alpha - 0.01) pos0(0.99 - alpha).
    const fv::FvView v = ctx_->view();
    const label nc = v.m.nCells;
    Array<scalar> nearA(nc);
    scalar* near = nearA.data();
    parallel_for(nc, VELA_LAMBDA(label c) { near[c] = 0; });
    for (const Phase& ph : phases_) {
        const scalar* a = ph.alpha->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar x = (a[c] - scalar(0.01) >= 0 ? scalar(1) : scalar(0)) *
                                 (scalar(0.99) - a[c] >= 0 ? scalar(1) : scalar(0));
                near[c] = maxS(near[c], x);
            });
    }
    const scalar* phi = phi_->values().data();
    const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
        nc, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phi[f]);
            }
            const scalar ns = near[c] * s;
            SumsMaxes<2> e;
            e.v[0] = ns;
            e.v[1] = v.m.V[c];
            e.v[2] = ns / v.m.V[c];
            return e;
        });
    const scalar mx = parallel::max(q.v[2] > 0 ? q.v[2] : scalar(0));
    scalar sums[2] = {q.v[0], q.v[1]};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sums[0] / sums[1]) * dt;
}

// ============================================================== time loop

void MultiphaseInterSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    rho00_ = std::move(rho0_);
    rho0_ = rho_->internal().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // Every outer iteration advances the phase fractions from the start of
    // the step (their old-time values); the limiter sees the current ones.
    std::vector<Array<scalar>> stepOld;
    for (const Phase& ph : phases_) stepOld.push_back(ph.alpha->internal().clone());
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    const bool correctPhi = meshMoving() && d->getOrDefault<bool>("correctPhi", true);
    const bool moveMeshOuter = meshMoving() && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (meshMoving()) d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            // mesh.update(); gh and ghf on the moved mesh; with correctPhi
            // the corrected flux of Uf made relative (multiphaseMixture's
            // correct() then changes nothing for Newtonian phases).
            moveMesh(correctPhi, final);
            makeGh(false);
            profileMark("mesh motion");
        }
        storePrevIter();
        for (std::size_t k = 0; k < phases_.size(); ++k) phases_[k].old = stepOld[k].clone();
        solveMixture();
        updateRho();
        // OpenFOAM 13/14 (incompressibleMultiphaseVoFMixture) request the
        // mixture density's old time first in ddt(rho,U), after the first
        // phase-fraction solve of a run has already reassigned rho, so the
        // first step of every run (a restart's too) takes that rho as its
        // old-time value. v1912/v2412 keep the start-of-step density.
        if (io::foundationDialect() && time_->timeIndex() == startTimeIndex_ + 1 && outer == 1)
            rho0_ = rho_->internal().clone();
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
}

}  // namespace vela::solvers
