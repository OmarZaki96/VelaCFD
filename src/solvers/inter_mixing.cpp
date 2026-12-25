// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Three fluids, two of them miscible (OpenFOAM interMixingFoam). Written from
// the published algorithm of OpenFOAM v1912; every field operation runs in
// device kernels.

#include "vela/solvers/inter_mixing.hpp"

#include <chrono>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar pos0(scalar x) { return x >= 0 ? scalar(1) : scalar(0); }

// Value of a plain or dimensioned scalar entry.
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

fv::volScalarField calcField(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// fvc::flux(phi, vf, scheme) = phi interpolate(phi, vf) (zero on inactive
// faces).
fv::surfaceScalarField schemeFlux(const fv::surfaceScalarField& phi, const fv::volScalarField& vf,
                                  const fv::InterpScheme& s, const fv::GradScheme& gs, const std::string& name) {
    const fv::FvView v = phi.context().view();
    const auto f = fv::fvc::interpolate(phi, vf, s, gs);
    fv::surfaceScalarField out(phi.context(), name, scalar(0));
    scalar* o = out.values().data();
    const scalar* p = phi.values().data();
    const scalar* a = f.values().data();
    parallel_for(v.m.nFaces, VELA_LAMBDA(label i) { o[i] = v.active(i) != 0 ? p[i] * a[i] : scalar(0); });
    return out;
}

// out = -in
fv::surfaceScalarField negated(const fv::surfaceScalarField& in, const std::string& name) {
    fv::surfaceScalarField out(in.context(), name, scalar(0));
    scalar* o = out.values().data();
    const scalar* p = in.values().data();
    parallel_for(in.context().nFaces(), VELA_LAMBDA(label i) { o[i] = -p[i]; });
    return out;
}

// upwind<scalar>(phi).flux(psi) on all faces (boundary: phi psi_b), and
// phiCorr -= it.
fv::surfaceScalarField upwindFlux(const fv::surfaceScalarField& phi, const fv::volScalarField& psi,
                                  fv::surfaceScalarField& phiCorr) {
    const fv::FvView v = phi.context().view();
    fv::surfaceScalarField bd(phi.context(), "phiBD", scalar(0));
    scalar* b = bd.values().data();
    scalar* c = phiCorr.values().data();
    const scalar* p = phi.values().data();
    const scalar* pi = psi.internal().data();
    const scalar* pb = psi.boundary().data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                b[f] = 0;
                c[f] = 0;
                return;
            }
            scalar val;
            if (f < v.m.nInternalFaces)
                val = p[f] >= 0 ? pi[v.m.owner[f]] : pi[v.m.neighbour[f]];
            else
                val = pb[f - v.m.nInternalFaces];
            b[f] = p[f] * val;
            c[f] -= b[f];
        });
    return bd;
}

// phiCorr = phiBD + lambda phiCorr
void applyLimiter(fv::surfaceScalarField& phiCorr, const fv::surfaceScalarField& phiBD, const Array<scalar>& lambda) {
    scalar* c = phiCorr.values().data();
    const scalar* b = phiBD.values().data();
    const scalar* l = lambda.data();
    parallel_for(phiCorr.context().nFaces(), VELA_LAMBDA(label f) { c[f] = b[f] + l[f] * c[f]; });
}

// Volume-weighted average, minimum and maximum (cells and active boundary
// faces, as OpenFOAM's min/max of a volField).
void fractionStats(const fv::volScalarField& a, scalar& avg, scalar& mn, scalar& mx) {
    const fv::FvContext& ctx = a.context();
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar* ai = a.internal().data();
    const scalar* ab = a.boundary().data();
    const scalar* act = v.boundaryActive;
    const scalar big = std::numeric_limits<scalar>::max();
    const SumsMaxes<2> cr = parallel_sum<SumsMaxes<2>>(
        nc, VELA_LAMBDA(label c) {
            SumsMaxes<2> e;
            e.v[0] = ai[c] * v.m.V[c];
            e.v[1] = v.m.V[c];
            e.v[2] = ai[c];
            e.v[3] = -ai[c];
            return e;
        });
    scalar s[2] = {cr.v[0], cr.v[1]};
    parallel::sum(s, 2);
    mx = nc > 0 ? cr.v[2] : -big;
    mn = nc > 0 ? -cr.v[3] : big;
    if (nb > 0) {
        const SumsMaxes<0> br = parallel_sum<SumsMaxes<0>>(
            nb, VELA_LAMBDA(label b) {
                SumsMaxes<0> e;
                e.v[0] = act[b] != 0 ? ab[b] : -big;
                e.v[1] = act[b] != 0 ? -ab[b] : -big;
                return e;
            });
        mx = maxS(mx, br.v[0]);
        mn = minS(mn, -br.v[1]);
    }
    mx = parallel::max(mx);
    mn = -parallel::max(-mn);
    avg = s[0] / s[1];
}

// Explicit diagonal update psi = (rDt psi0 V - V div)/(rDt V).
void diagonalUpdate(fv::volScalarField& psi, const Array<scalar>& psi0, scalar rDt, const fv::volScalarField& div) {
    const fv::FvView v = psi.context().view();
    scalar* p = psi.internal().data();
    const scalar* p0 = psi0.data();
    const scalar* d = div.internal().data();
    parallel_for(
        psi.context().nCells(), VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            scalar src = rDt * p0[c] * V;
            src -= V * d[c];
            p[c] = src / (rDt * V);
        });
}

}  // namespace

// ============================================================== set-up

InterMixingSolver::InterMixingSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, DeferSetup{false, true, "p_rgh", false, false, MRFUse::full}) {
    if (lts_)
        io::refuse("interMixingFoamLTS", "local time stepping (localEuler) in interMixingFoam cases is not implemented yet");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("interMixingFoamDdt",
                       case_.fvSchemes().sourceName() + ": ddtSchemes " + term + " must be Euler in interMixingFoam cases");
    }
    if (!fvOptions_->empty())
        io::refuse("interMixingFoamFvOptions", "fvOptions in interMixingFoam cases are not implemented yet");
    readMixing();
    initMixingFields();
    startTimeIndex_ = time_->timeIndex();
    createTurbulence();
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

InterMixingSolver::~InterMixingSolver() = default;

void InterMixingSolver::readMixing() {
    log_ << "Reading transportProperties\n\n";
    const std::string file = case_.dir() + "/constant/transportProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(tp, file, {});
    transportDict_ = &tp;
    const auto phases = tp.get<std::vector<std::string>>("phases");
    if (phases.size() != 3) throw std::runtime_error(file + ": phases must name three phases");
    phase1_ = phases[0];
    phase2_ = phases[1];
    phase3_ = phases[2];
    const auto readPhase = [&](const std::string& name, scalar& rho, scalar& nu) {
        const io::Dictionary* d = tp.findDict(name);
        if (!d) throw std::runtime_error(file + ": no dictionary for phase " + name);
        std::string model = "Newtonian";
        if (!d->readIfPresent("transportModel", model)) d->readIfPresent("viscosityModel", model);
        if (model == "constant") model = "Newtonian";
        if (model != "Newtonian")
            io::refuse("transportModel", file + ": phase " + name + " transport model " + model +
                                             " is not implemented for interMixingFoam (Newtonian only)");
        log_ << "Selecting incompressible transport model " << model << "\n";
        nu = entryValue(*d, "nu");
        rho = entryValue(*d, "rho");
    };
    readPhase(phase1_, rho1_, nu1_);
    readPhase(phase2_, rho2_, nu2_);
    readPhase(phase3_, rho3_, nu3_);
    sigma12_ = entryValue(tp, "sigma12");
    sigma13_ = entryValue(tp, "sigma13");
    D23_ = entryValue(tp, "D23");
    readGravity();

    // alphaControls.H and threePhaseInterfaceProperties' cAlpha; the
    // limiter controls of each fraction from its own solver dictionary.
    const std::string a1 = "alpha." + phase1_;
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), a1);
    nAlphaCorr_ = ad.get<label>("nAlphaCorr");
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    cAlpha_ = ad.get<scalar>("cAlpha");
    MULESCorr_ = false;
    alphaApplyPrevCorr_ = false;
    mulesControls_ = fv::mules::readControls(ad, false);
}

void InterMixingSolver::initMixingFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();

    // incompressibleThreePhaseMixture: the three fractions (all read), then
    // alpha3 == 1 - alpha1 - alpha2 and the viscosity.
    const auto readAlpha = [&](const std::string& phase, io::FieldData& data) {
        const std::string name = "alpha." + phase;
        log_ << "Reading field " << name << "\n\n";
        data = case_.readField(name, startTimeName_);
        auto f = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, data));
        ctx_->registry().add(*f);
        return f;
    };
    alpha1_ = readAlpha(phase1_, alpha1data_);
    alpha2_ = readAlpha(phase2_, alpha2data_);
    alpha3_ = readAlpha(phase3_, alpha3data_);
    updateAlpha3(true);
    alphaOld_ = alpha1_->internal().clone();
    alpha2Old_ = alpha2_->internal().clone();

    // deltaN = 1e-8 / cbrt(average cell volume).
    {
        scalar s[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; }), static_cast<scalar>(nc)};
        parallel::sum(s, 2);
        deltaN_ = startValue("deltaN", scalar(1e-8) / std::cbrt(s[0] / s[1]));
    }

    nu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "nu"));
    rhoNu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "(rho*nuEff)"));
    mu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "(rho*nu)"));
    K_ = std::make_unique<fv::volScalarField>(calcField(ctx, "interfaceProperties:K"));
    nHatf_ = std::make_unique<fv::surfaceScalarField>(ctx, "nHatf", scalar(0));
    nHatGradName_ = "grad(" + alpha1_->name() + ")";
    for (label i = 0; i < alpha1_->nPatches(); ++i)
        if (dynamic_cast<fv::AlphaContactAnglePatchField*>(&alpha1_->patchField(i)))
            io::refuse("interMixingFoamContactAngle", "contact-angle conditions on " + alpha1_->name() +
                                                          " in interMixingFoam cases are not implemented yet");
    // calcNu, then threePhaseInterfaceProperties::calculateK.
    correctMixture();

    // rho: read if present, else the mixture density.
    if (case_.hasField("rho", startTimeName_)) {
        rho_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, case_.readField("rho", startTimeName_)));
    } else {
        rho_ = std::make_unique<fv::volScalarField>(calcField(ctx, "rho"));
        updateRho();
    }
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();

    // rhoPhi = rho1 phi (replaced by the first alpha equation).
    {
        rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
        scalar* o = rhoPhi_->values().data();
        const scalar* ph = phi_->values().data();
        const scalar r1 = rho1_;
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r1 * ph[f] : scalar(0); });
    }

    makeGh();
    if (pdata_.dimensions == dimensions(1, -1, -2)) {
        for (label i = 0; i < p_->nPatches(); ++i)
            if (auto* tp = dynamic_cast<fv::TotalPressurePatchField*>(&p_->patchField(i))) tp->useDensity();
    }
    pStatic_ = std::make_unique<fv::volScalarField>(calcField(ctx, "p"));
    updateStaticPressure(true);
    ctx_->registry().add(*pStatic_);
}

const fv::volScalarField* InterMixingSolver::findExtraScalarField(const std::string& name) const {
    if (alpha3_ && name == alpha3_->name()) return alpha3_.get();
    return InterSolver::findExtraScalarField(name);
}

void InterMixingSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    data.push_back(toFieldData(*alpha2_, alpha2data_));
    data.push_back(toFieldData(*alpha3_, alpha3data_));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
}

void InterMixingSolver::snapshotExtraData(std::vector<io::FieldData>&) const {}

// ============================================================== mixture

void InterMixingSolver::updateAlpha3(bool forced) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* oi = alpha3_->internal().data();
    const scalar* ai = alpha1_->internal().data();
    const scalar* bi = alpha2_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = scalar(1) - ai[c] - bi[c]; });
    Array<scalar> nbv(nb);
    {
        scalar* o = nbv.data();
        const scalar* ab = alpha1_->boundary().data();
        const scalar* bb = alpha2_->boundary().data();
        parallel_for(nb, VELA_LAMBDA(label b) { o[b] = scalar(1) - ab[b] - bb[b]; });
    }
    if (forced) {
        // ==: every patch takes the value.
        scalar* ob = alpha3_->boundary().data();
        const scalar* n = nbv.data();
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = n[b]; });
    } else {
        // =: fixedValue patches keep theirs, inletOutlet blends.
        euler::assignBoundary(*alpha3_, nbv);
    }
    if (ctx_->nGhosts() > 0) alpha3_->updateGhosts();
}

void InterMixingSolver::updateRho() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar r1 = rho1_, r2 = rho2_, r3 = rho3_;
    const auto mix = [=] VELA_HD(scalar a1, scalar a2, scalar a3) { return a1 * r1 + a2 * r2 + a3 * r3; };
    scalar* ri = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a3 = alpha3_->internal().data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2b = alpha2_->boundary().data();
    const scalar* a3b = alpha3_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = mix(a1[i], a2[i], a3[i]); });
    parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = mix(a1b[i], a2b[i], a3b[i]); });
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void InterMixingSolver::correctMixture() {
    // calcNu: nu = mu/(alpha1 rho1 + alpha2 rho2 + alpha3 rho3), the
    // fractions unbounded.
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar r1 = rho1_, r2 = rho2_, r3 = rho3_, n1 = nu1_, n2 = nu2_, n3 = nu3_;
    const auto nuOf = [=] VELA_HD(scalar a1, scalar a2, scalar a3) {
        const scalar mu = a1 * r1 * n1 + a2 * r2 * n2 + a3 * r3 * n3;
        return mu / (a1 * r1 + a2 * r2 + a3 * r3);
    };
    scalar* ni = nu_->internal().data();
    scalar* nbv = nu_->boundary().data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a3 = alpha3_->internal().data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2b = alpha2_->boundary().data();
    const scalar* a3b = alpha3_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ni[i] = nuOf(a1[i], a2[i], a3[i]); });
    parallel_for(nb, VELA_LAMBDA(label i) { nbv[i] = nuOf(a1b[i], a2b[i], a3b[i]); });
    if (ctx_->nGhosts() > 0) nu_->updateGhosts();
    correctInterface();
}

fv::surfaceScalarField InterMixingSolver::pRghFaceForce() const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    // sigma K, sigma = (max(alpha2, 0) sigma12 + max(alpha3, 0) sigma13)
    //                  /(max(alpha2, 0) + max(alpha3, 0) + SMALL)
    fv::volScalarField sigmaK = calcField(ctx, "sigmaK");
    {
        const scalar s12 = sigma12_, s13 = sigma13_;
        const auto sk = [=] VELA_HD(scalar a2, scalar a3, scalar k) {
            const scalar l2 = maxS(a2, scalar(0)), l3 = maxS(a3, scalar(0));
            return (l2 * s12 + l3 * s13) / (l2 + l3 + kSmall) * k;
        };
        scalar* oi = sigmaK.internal().data();
        scalar* ob = sigmaK.boundary().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar* a3 = alpha3_->internal().data();
        const scalar* a2b = alpha2_->boundary().data();
        const scalar* a3b = alpha3_->boundary().data();
        const scalar* ki = K_->internal().data();
        const scalar* kb = K_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = sk(a2[i], a3[i], ki[i]); });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = sk(a2b[i], a3b[i], kb[i]); });
        if (ctx.nGhosts() > 0) sigmaK.updateGhosts();
    }
    const auto sigmaKf = fv::fvc::interpolate(sigmaK);
    const std::string aName = alpha1_->name();
    const auto snA =
        fv::fvc::snGrad(*alpha1_, schemes_.snGrad("snGrad(" + aName + ")"), schemes_.grad("grad(" + aName + ")"));
    const auto snR = fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
    fv::surfaceScalarField out(ctx, "faceForce");
    scalar* o = out.values().data();
    const scalar* skf = sigmaKf.values().data();
    const scalar* sa = snA.values().data();
    const scalar* sr = snR.values().data();
    const scalar* gf = ghf_->values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? skf[f] * sa[f] - gf[f] * sr[f] : scalar(0); });
    return out;
}

void InterMixingSolver::alphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const scalar* a = alpha1_->internal().data();
    const scalar* b = alpha2_->internal().data();
    const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phi[f]);
            }
            const scalar n1 = pos0(a[c] - scalar(0.01)) * pos0(scalar(0.99) - a[c]);
            const scalar n2 = pos0(b[c] - scalar(0.01)) * pos0(scalar(0.99) - b[c]);
            const scalar ns = maxS(n1, n2) * s;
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

void InterMixingSolver::logMixingFractions() {
    scalar avg = 0, mn = 0, mx = 0;
    fractionStats(*alpha1_, avg, mn, mx);
    log_ << "Air phase volume fraction = " << num(avg) << "  Min(" << alpha1_->name() << ") = " << num(mn) << "  Max("
         << alpha1_->name() << ") = " << num(mx) << "\n";
    fractionStats(*alpha2_, avg, mn, mx);
    log_ << "Liquid phase volume fraction = " << num(avg) << "  Min(" << alpha2_->name() << ") = " << num(mn)
         << "  Max(" << alpha2_->name() << ") = " << num(mx) << "\n";
}

// ============================================================== alpha

void InterMixingSolver::solveMixingAlphas(bool finalIter) {
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (nAlphaSubCycles_ > 1) {
        const label nf = ctx_->nFaces();
        Array<scalar> sum(nf);
        scalar* s = sum.data();
        parallel_for(nf, VELA_LAMBDA(label f) { s[f] = 0; });
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        for (label i = 0; i < nAlphaSubCycles_; ++i) {
            // alpha1 (the sub-cycled field) starts the first sub-cycle from
            // the step's old value and each further one from the previous
            // sub-cycle; alpha2 takes a new old value at every sub-cycle
            // (each has its own time index), also in later outer correctors.
            if (i > 0) alphaOld_ = alpha1_->internal().clone();
            alpha2Old_ = alpha2_->internal().clone();
            mixingAlphaEqn(dts, finalIter);
            const scalar w = dts / dt;
            const scalar* r = rhoPhi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { s[f] += w * r[f]; });
        }
        rhoPhi_->values() = std::move(sum);
        alphaOld_ = alphaStepOld_.clone();
    } else {
        mixingAlphaEqn(dt, finalIter);
    }
    updateRho();
    profileMark("alpha equation");
}

void InterMixingSolver::mixingAlphaEqn(scalar dt, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    const scalar rDt = scalar(1) / dt;
    fv::volScalarField& alpha1 = *alpha1_;
    fv::volScalarField& alpha2 = *alpha2_;
    fv::volScalarField& alpha3 = *alpha3_;
    const fv::surfaceScalarField& phi = *phi_;
    const std::string a1Name = alpha1.name(), a2Name = alpha2.name(), a3Name = alpha3.name();
    const fv::InterpScheme alphaScheme = schemes_.div("div(phi,alpha)").interp;
    const fv::InterpScheme alpharScheme = schemes_.div("div(phirb,alpha)").interp;
    if (alphaScheme.skewCorrected || alpharScheme.skewCorrected)
        io::refuse("divSchemes", "skewCorrected alpha convection schemes");
    const fv::GradScheme g1 = schemes_.grad("grad(" + a1Name + ")");
    const fv::GradScheme g2 = schemes_.grad("grad(" + a2Name + ")");
    const fv::GradScheme g3 = schemes_.grad("grad(" + a3Name + ")");
    const fv::mules::Controls mules2 =
        fv::mules::readControls(io::solverDict(case_.fvSolution(), a2Name), false);

    // phir = cAlpha |phi/|Sf|| nHatf, boundary faces included.
    fv::surfaceScalarField phir(ctx, "phir", scalar(0));
    {
        scalar* o = phir.values().data();
        const scalar* ph = phi.values().data();
        const scalar* nh = nHatf_->values().data();
        const scalar cA = cAlpha_;
        parallel_for(
            nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? cA * absS(ph[f] / v.m.magSf[f]) * nh[f] : scalar(0); });
    }
    const fv::surfaceScalarField mphir = negated(phir, "-phir");

    for (label aCorr = 0; aCorr < nAlphaCorr_; ++aCorr) {
        // alphaPhi1 = flux(phi, alpha1) + flux(-flux(-phir, alpha2), alpha1)
        //           + flux(-flux(-phir, alpha3), alpha1)
        fv::surfaceScalarField alphaPhi1 = schemeFlux(phi, alpha1, alphaScheme, g1, "alphaPhi1");
        {
            const auto f2 = negated(schemeFlux(mphir, alpha2, alpharScheme, g2, "f2"), "f2");
            const auto t2 = schemeFlux(f2, alpha1, alpharScheme, g1, "t2");
            const auto f3 = negated(schemeFlux(mphir, alpha3, alpharScheme, g3, "f3"), "f3");
            const auto t3 = schemeFlux(f3, alpha1, alpharScheme, g1, "t3");
            scalar* o = alphaPhi1.values().data();
            const scalar* a = t2.values().data();
            const scalar* b = t3.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + a[f] + b[f]; });
        }
        const fv::surfaceScalarField phi1BD = upwindFlux(phi, alpha1, alphaPhi1);
        {
            const Array<scalar> lambda =
                fv::mules::explicitLimiter(alpha1, alphaOld_, rDt, phi1BD, alphaPhi1, 1, 0, mulesControls_);
            applyLimiter(alphaPhi1, phi1BD, lambda);
        }

        // alphaPhi2 = flux(phi, alpha2) + flux(-flux(phir, alpha1), alpha2),
        // with alpha1 before this correction's solve.
        fv::surfaceScalarField alphaPhi2 = schemeFlux(phi, alpha2, alphaScheme, g2, "alphaPhi2");
        {
            const auto f1 = negated(schemeFlux(phir, alpha1, alpharScheme, g1, "f1"), "f1");
            const auto t1 = schemeFlux(f1, alpha2, alpharScheme, g2, "t1");
            scalar* o = alphaPhi2.values().data();
            const scalar* a = t1.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + a[f]; });
        }
        const fv::surfaceScalarField phi2BD = upwindFlux(phi, alpha2, alphaPhi2);
        {
            const Array<scalar> lambda =
                fv::mules::explicitLimiter(alpha2, alpha2Old_, rDt, phi2BD, alphaPhi2, 1, 0, mules2);
            applyLimiter(alphaPhi2, phi2BD, lambda);
        }

        // solve(ddt(alpha1) + div(alphaPhi1)): diagonal.
        {
            const auto d = fv::fvc::div(alphaPhi1);
            diagonalUpdate(alpha1, alphaOld_, rDt, d);
            alpha1.correctBoundaryConditions();
            if (ctx.nGhosts() > 0) alpha1.updateGhosts();
            log_ << "diagonal:  Solving for " << a1Name << ", Initial residual = 0, Final residual = 0, No Iterations 0\n";
        }

        // Dc23 = D23 max(alpha3, 0) pos0(alpha2), Dc32 = D23 max(alpha2, 0)
        // pos0(alpha3).
        fv::volScalarField Dc32 = calcField(ctx, "Dc32");
        fv::volScalarField Dsum = calcField(ctx, "(Dc23+Dc32)");
        {
            const scalar D = D23_;
            const auto dc23 = [=] VELA_HD(scalar a2, scalar a3) { return D * maxS(a3, scalar(0)) * pos0(a2); };
            const auto dc32 = [=] VELA_HD(scalar a2, scalar a3) { return D * maxS(a2, scalar(0)) * pos0(a3); };
            scalar* ci = Dc32.internal().data();
            scalar* cb = Dc32.boundary().data();
            scalar* si = Dsum.internal().data();
            scalar* sb = Dsum.boundary().data();
            const scalar* a2 = alpha2.internal().data();
            const scalar* a3 = alpha3.internal().data();
            const scalar* a2b = alpha2.boundary().data();
            const scalar* a3b = alpha3.boundary().data();
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    ci[i] = dc32(a2[i], a3[i]);
                    si[i] = dc23(a2[i], a3[i]) + ci[i];
                });
            parallel_for(
                nb, VELA_LAMBDA(label i) {
                    cb[i] = dc32(a2b[i], a3b[i]);
                    sb[i] = dc23(a2b[i], a3b[i]) + cb[i];
                });
            if (ctx.nGhosts() > 0) {
                Dc32.updateGhosts();
                Dsum.updateGhosts();
            }
        }
        // alphaPhi2 -= interpolate(Dc32) |Sf| snGrad(alpha1)
        {
            const auto dcf = fv::fvc::interpolate(Dc32);
            const auto sn = fv::fvc::snGrad(alpha1, schemes_.snGrad("snGrad(" + a1Name + ")"), g1);
            scalar* o = alphaPhi2.values().data();
            const scalar* d = dcf.values().data();
            const scalar* s = sn.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] -= d[f] * v.m.magSf[f] * s[f];
                });
        }

        // ddt(alpha2) + div(alphaPhi2) - laplacian(Dc23 + Dc32, alpha2)
        fv::fvScalarMatrix eqn =
            fv::fvm::laplacian(Dsum, alpha2, schemes_.laplacian("laplacian((Dc23+Dc32)," + a2Name + ")"), g2);
        eqn.negate();
        {
            const auto d = fv::fvc::div(alphaPhi2);
            scalar* Dg = eqn.ldu().diag().data();
            scalar* S = eqn.source().data();
            const scalar* a0 = alpha2Old_.data();
            const scalar* di = d.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    Dg[c] += rDt * V;
                    scalar src = rDt * a0[c] * V;
                    src -= V * di[c];
                    S[c] = src + S[c];
                });
        }
        logSolve(eqn.solve(linearSolver(finalIter ? a2Name + "Final" : a2Name)));
        if (ctx.nGhosts() > 0) alpha2.updateGhosts();

        // rhoPhi = alphaPhi1 (rho1 - rho3) + (alphaPhi2 + flux) (rho2 - rho3)
        //        + phi rho3
        {
            const auto fl = eqn.flux();
            scalar* r = rhoPhi_->values().data();
            const scalar* p1 = alphaPhi1.values().data();
            const scalar* p2 = alphaPhi2.values().data();
            const scalar* fe = fl.values().data();
            const scalar* ph = phi.values().data();
            const scalar d13 = rho1_ - rho3_, d23 = rho2_ - rho3_, r3 = rho3_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    r[f] = v.active(f) != 0 ? p1[f] * d13 + (p2[f] + fe[f]) * d23 + ph[f] * r3 : scalar(0);
                });
        }
        updateAlpha3(false);
    }
    logMixingFractions();
}

// ============================================================== time step

void InterMixingSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alpha2Old_ = alpha2_->internal().clone();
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
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        solveMixingAlphas(final);
        correctMixture();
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
