// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Drift-flux two-phase mixture solver (OpenFOAM driftFluxFoam). Written
// from the published algorithm of OpenFOAM v1912; every field operation runs
// in device kernels.

#include "vela/solvers/drift_flux.hpp"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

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

scalar entryValueOr(const io::Dictionary& d, const std::string& key, scalar def) {
    return d.findEntry(key) ? entryValue(d, key) : def;
}

// Value of a plain or dimensioned vector entry: the last ( x y z ).
Vec3 vectorValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    std::size_t open = t.size();
    for (std::size_t i = 0; i < t.size(); ++i)
        if (t[i].isPunct('(')) open = i;
    if (open + 4 >= t.size() + 1 || open + 3 >= t.size() || !t[open + 1].isNumber() || !t[open + 2].isNumber() ||
        !t[open + 3].isNumber())
        throw std::runtime_error(d.sourceName() + ": cannot read a vector for " + key);
    return Vec3{static_cast<scalar>(t[open + 1].number()), static_cast<scalar>(t[open + 2].number()),
                static_cast<scalar>(t[open + 3].number())};
}

// U patch types that OpenFOAM's relativeVelocityModel gives a fixed (zero)
// Udm: fixedValue and its derived conditions, slip and partialSlip.
bool fixesUdm(const std::string& t) {
    static const char* const types[] = {"fixedValue",
                                        "noSlip",
                                        "movingWallVelocity",
                                        "uniformFixedValue",
                                        "flowRateInletVelocity",
                                        "surfaceNormalFixedValue",
                                        "rotatingWallVelocity",
                                        "translatingWallVelocity",
                                        "cylindricalInletVelocity",
                                        "swirlFlowRateInletVelocity",
                                        "variableHeightFlowRateInletVelocity",
                                        "timeVaryingMappedFixedValue",
                                        "fixedMean",
                                        "turbulentInlet",
                                        "codedFixedValue",
                                        "slip",
                                        "partialSlip",
                                        "MRFnoSlip"};
    for (const char* x : types)
        if (t == x) return true;
    return false;
}

// Gauss linear divergence of a symmetric tensor held in a full tensor.
VELA_HD inline Tensor outer(const Vec3& a) {
    return Tensor(a.x * a.x, a.x * a.y, a.x * a.z, a.y * a.x, a.y * a.y, a.y * a.z, a.z * a.x, a.z * a.y, a.z * a.z);
}

}  // namespace

// ============================================================== set-up

DriftFluxSolver::DriftFluxSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, DeferSetup{true, true, "p_rgh", false, false, MRFUse::full}) {
    if (lts_)
        io::refuse("driftFluxFoamLTS",
                   "local time stepping (localEuler) in driftFluxFoam cases is not implemented yet");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("driftFluxFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                               " must be Euler in driftFluxFoam cases");
    }
    if (!fvOptions_->empty())
        io::refuse("driftFluxFoamFvOptions", "fvOptions in driftFluxFoam cases are not implemented yet");
    {
        const io::TurbulenceProperties& t = *turbulenceProps_;
        const bool ok = t.simulationType == "laminar" || !t.turbulence ||
                        (t.simulationType == "RAS" && (t.model == "kEpsilon" || t.model == "buoyantKEpsilon")) ||
                        (t.simulationType == "LES" && (t.model == "Smagorinsky" || t.model == "kEqn"));
        if (!ok)
            io::refuse("driftFluxFoamTurbulence",
                       t.file + ": " + t.simulationType + " model " + t.model +
                           " is not available in driftFluxFoam (OpenFOAM builds kEpsilon, buoyantKEpsilon, "
                           "Smagorinsky and kEqn for it)");
    }
    readDrift();
    initDriftFields();
    // OpenFOAM 13 makes the initial flux divergence-free (fv::correctPhi
    // with rAU 1) before the run.
    if (of13_) correctPhiInitial(false);
    // driftFluxFoam sets no initial time step from maxCo and limits it by
    // the flow Courant number alone.
    initialDeltaT_ = false;
    alphaCourantControl_ = false;
    alphaApplyPrevCorr_ = alphaApplyPrevCorr_ && MULESCorr_;
    startTimeIndex_ = time_->timeIndex();
    // OpenFOAM 13's incompressibleDriftFlux never validates the model: the
    // first step's momentum equation sees nut as read.
    createTurbulence(nullptr, !of13_);
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

DriftFluxSolver::~DriftFluxSolver() = default;

void DriftFluxSolver::readDrift() {
    log_ << "Reading incompressibleTwoPhaseInteractingMixture\n\n";
    std::string file;
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readPhaseTransportProperties(case_.dir(), case_.parseOptions(), file);
    io::notices().watch(tp, file, {});
    transportDict_ = &tp;
    const auto phases = tp.get<std::vector<std::string>>("phases");
    if (phases.size() != 2) throw std::runtime_error(file + ": phases must name two phases");
    phase1_ = phases[0];
    phase2_ = phases[1];
    const io::Dictionary* dd = tp.findDict(phase1_);
    const io::Dictionary* cd = tp.findDict(phase2_);
    if (!dd || !cd) throw std::runtime_error(file + ": a dictionary for each phase is expected");

    // Dispersed phase: the mixture viscosity model.
    const std::string model = dd->get<std::string>("transportModel");
    log_ << "Selecting mixture viscosity model " << model << "\n";
    if (model == "plastic" || model == "BinghamPlastic") {
        viscosity_ = model == "plastic" ? Viscosity::plastic : Viscosity::BinghamPlastic;
        const io::Dictionary* c = dd->findDict(model + "Coeffs");
        const io::Dictionary& cc = c ? *c : *dd;
        plasticCoeff_ = entryValue(cc, "coeff");
        plasticExponent_ = entryValue(cc, "exponent");
        muMax_ = entryValue(cc, "muMax");
        if (viscosity_ == Viscosity::BinghamPlastic) {
            binghamCoeff_ = entryValue(cc, "BinghamCoeff");
            binghamExponent_ = entryValue(cc, "BinghamExponent");
            binghamOffset_ = entryValue(cc, "BinghamOffset");
        } else {
            // A shared "(plastic|BinghamPlastic)Coeffs" dictionary.
            for (const char* k : {"BinghamCoeff", "BinghamExponent", "BinghamOffset"})
                if (const io::Entry* e = cc.findEntry(k)) e->markUsed();
        }
    } else if (model == "slurry") {
        viscosity_ = Viscosity::slurry;
        // Coefficients of the other models (the tutorials' shared
        // "(plastic|BinghamPlastic)Coeffs") are not read, as OpenFOAM's.
        for (const char* k : {"plasticCoeffs", "BinghamPlasticCoeffs"}) {
            if (const io::Entry* e = dd->findEntry(k)) e->markUsed();
            if (const io::Dictionary* c = dd->findDict(k))
                for (const io::Entry* e : c->entries()) e->markUsed();
        }
    } else {
        io::refuse("mixtureViscosityModel", file + ": phase " + phase1_ + " mixture viscosity model " + model +
                                                " is not implemented (plastic, BinghamPlastic and slurry are)");
    }
    if (const std::string a = dd->getOrDefault<std::string>("alpha", "alpha"); a != "alpha")
        io::refuse("mixtureViscosityModel", file + ": phase " + phase1_ + " alpha " + a +
                                                " (the model's phase fraction must be alpha." + phase1_ + ")");
    rho1_ = entryValue(*dd, "rho");
    (void)entryValueOr(*dd, "d", 0);
    alphaMax_ = entryValueOr(*dd, "alphaMax", 1);

    // Continuous phase: Newtonian.
    std::string cmodel = "Newtonian";
    if (!cd->readIfPresent("transportModel", cmodel)) cd->readIfPresent("viscosityModel", cmodel);
    if (cmodel != "Newtonian")
        io::refuse("transportModel", file + ": phase " + phase2_ + " transport model " + cmodel +
                                         " is not implemented for driftFluxFoam (Newtonian only)");
    log_ << "Selecting incompressible transport model " << cmodel << "\n";
    nuc_ = entryValue(*cd, "nu");
    rho2_ = entryValue(*cd, "rho");

    // Relative velocity model.
    const std::string rv = tp.get<std::string>("relativeVelocityModel");
    log_ << "Selecting relative velocity model " << rv << "\n";
    if (rv != "simple" && rv != "general")
        io::refuse("relativeVelocityModel",
                   file + ": relative velocity model " + rv + " is not implemented (simple and general are)");
    generalUdm_ = rv == "general";
    const io::Dictionary* rc = tp.findDict(rv + "Coeffs");
    const io::Dictionary& rcd = rc ? *rc : tp;
    of13_ = io::foundationDialect();
    if (of13_) {
        // The settling time scale Vc times the mixture acceleration.
        Vc_ = entryValue(rcd, "Vc");
        if (const io::Entry* e = rcd.findEntry("V0")) e->markUsed();
        if (const std::string pd = tp.getOrDefault<std::string>("packingDispersionModel", "none"); pd != "none")
            io::refuse("packingDispersionModel",
                       file + ": packing dispersion model " + pd + " is not implemented (none only)");
    } else {
        if (!rcd.found("V0") && rcd.found("Vc"))
            io::refuse("relativeVelocityModel",
                       file + ": Vc (OpenFOAM Foundation's settling velocity) has no v1912 equivalent; give V0");
        V0_ = vectorValue(rcd, "V0");
    }
    a_ = entryValue(rcd, "a");
    if (!of13_ || generalUdm_) {
        residualAlpha_ = entryValue(rcd, "residualAlpha");
    } else if (const io::Entry* e = rcd.findEntry("residualAlpha")) {
        e->markUsed();  // read by the general model only
    }
    if (generalUdm_) {
        a1_ = entryValue(rcd, "a1");
    } else if (const io::Entry* e = rcd.findEntry("a1")) {
        e->markUsed();  // a shared "(simple|general)Coeffs" dictionary
    }

    readGravity();
    // alphaControls.H (no interface compression).
    const std::string alphaName = "alpha." + phase1_;
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
    if (of13_) {
        // OpenFOAM 13's twoPhaseSolver controls and MULES, bounded to [0, 1]
        // (the mixture's alphaMax is read but MULES does not use it).
        foundationVoF_ = true;
        readFoundationAlphaControls(ad);
        alphaMax_ = 1;
        return;
    }
    nAlphaCorr_ = ad.get<label>("nAlphaCorr");
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    MULESCorr_ = ad.getOrDefault<bool>("MULESCorr", false);
    alphaApplyPrevCorr_ = ad.getOrDefault<bool>("alphaApplyPrevCorr", false);
    mulesControls_ = fv::mules::readControls(ad, MULESCorr_);
    if (!MULESCorr_) {
        for (const io::Entry* e : ad.entries())
            for (const char* k :
                 {"solver", "smoother", "preconditioner", "tolerance", "relTol", "maxIter", "minIter", "nSweeps"})
                if (e->keyword() == k) e->markUsed();
    }
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
}

void DriftFluxSolver::initDriftFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const std::string a1 = "alpha." + phase1_;
    log_ << "Reading field " << a1 << "\n\n";
    alpha1data_ = case_.readField(a1, startTimeName_);
    alpha1_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alpha1data_));
    alpha2_ = std::make_unique<fv::volScalarField>(ctx, "alpha." + phase2_, scalar(0), "calculated");
    {
        scalar* oi = alpha2_->internal().data();
        scalar* ob = alpha2_->boundary().data();
        const scalar* ai = alpha1_->internal().data();
        const scalar* ab = alpha1_->boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oi[c] = scalar(1) - ai[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = scalar(1) - ab[b]; });
        if (ctx.nGhosts() > 0) alpha2_->updateGhosts();
    }
    alphaOld_ = alpha1_->internal().clone();
    ctx_->registry().add(*alpha1_);

    // createPhi.H: without a stored phi, phi = flux(U) with U's boundary
    // values as read. Inflow-outflow conditions (inletOutlet,
    // pressureInletOutletVelocity) keep their stored value until they are
    // first evaluated, which here is after phi is formed.
    if (!case_.hasField("phi", startTimeName_)) {
        std::vector<Vec3> b = U_->boundaryToHost();
        bool changed = false;
        const auto& patches = ctx.patches();
        for (label i = 0; i < U_->nPatches(); ++i) {
            const io::PatchFieldData& pd = Udata_.patches[static_cast<std::size_t>(i)];
            if (!pd.hasValue || (pd.type != "inletOutlet" && pd.type != "pressureInletOutletVelocity")) continue;
            const std::size_t n = static_cast<std::size_t>(patches[static_cast<std::size_t>(i)].size);
            const std::vector<double> vals = Udata_.patchValues(static_cast<std::size_t>(i), n);
            const std::size_t b0 = static_cast<std::size_t>(U_->patchField(i).boundaryStart());
            for (std::size_t k = 0; k < n; ++k)
                b[b0 + k] = Vec3{static_cast<scalar>(vals[3 * k]), static_cast<scalar>(vals[3 * k + 1]),
                                 static_cast<scalar>(vals[3 * k + 2])};
            changed = true;
        }
        if (changed) {
            // U keeps these values until its first evaluation (the pressure
            // corrector), as OpenFOAM's: the old-time U and the momentum
            // equation's gradient see them too.
            U_->boundary().assign(b);
            if (ctx.nGhosts() > 0) U_->updateGhosts();
            auto f = fv::fvc::flux(*U_);
            phi_->values() = std::move(f.values());
        }
    }

    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", scalar(0), "calculated");
    updateRho();
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();
    nu_ = std::make_unique<fv::volScalarField>(ctx, "nu", scalar(0), "calculated");
    rhoNu_ = std::make_unique<fv::volScalarField>(ctx, "(rho*nuEff)", scalar(0), "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "mu", scalar(0), "calculated");
    K_ = std::make_unique<fv::volScalarField>(ctx, "interfaceProperties:K", scalar(0), "calculated");
    nHatf_ = std::make_unique<fv::surfaceScalarField>(ctx, "nHatf", scalar(0));

    // rhoPhi = interpolate(rho) phi.
    {
        auto rf = fv::fvc::interpolate(*rho_);
        rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
        scalar* o = rhoPhi_->values().data();
        const scalar* r = rf.values().data();
        const scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * ph[f] : scalar(0); });
    }

    // Udm: fixed (zero) where U is fixed or slips, calculated elsewhere.
    Udm_ = std::make_unique<fv::volVectorField>(ctx, "Udm", Vec3{}, "calculated");
    {
        std::vector<scalar> m(static_cast<std::size_t>(nb), scalar(0));
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U_->patchField(i);
            if (pf.isEmpty() || pf.coupled() || fixesUdm(pf.type())) continue;
            for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
        }
        UdmCalculated_ = Array<scalar>(m);
    }
    phir_ = std::make_unique<fv::surfaceScalarField>(ctx, "phir", scalar(0));
    if (of13_)
        foundationPhir_ = phir_.get();
    else
        driftPhir_ = phir_.get();
    if (of13_ && case_.hasField("Udm", startTimeName_)) {
        // OpenFOAM 13 reads a stored Udm (READ_IF_PRESENT) and its first
        // alpha solve uses it: Udm is corrected only after the alpha
        // equation. A start without one uses zero.
        const io::FieldData ud = case_.readField("Udm", startTimeName_);
        const label nc = ctx.nCells();
        const std::vector<double> iv = ud.internalValues(static_cast<std::size_t>(nc));
        std::vector<Vec3> in(static_cast<std::size_t>(nc));
        for (std::size_t c = 0; c < in.size(); ++c)
            in[c] = Vec3{static_cast<scalar>(iv[3 * c]), static_cast<scalar>(iv[3 * c + 1]),
                         static_cast<scalar>(iv[3 * c + 2])};
        Udm_->internal().assign(in);
        std::vector<Vec3> b = Udm_->boundaryToHost();
        const auto& patches = ctx.patches();
        for (label i = 0; i < Udm_->nPatches() && static_cast<std::size_t>(i) < ud.patches.size(); ++i) {
            const fv::PatchField<Vec3>& pf = Udm_->patchField(i);
            if (pf.isEmpty() || pf.coupled() || !ud.patches[static_cast<std::size_t>(i)].hasValue) continue;
            const std::size_t n = static_cast<std::size_t>(patches[static_cast<std::size_t>(i)].size);
            const std::vector<double> vals = ud.patchValues(static_cast<std::size_t>(i), n);
            const std::size_t b0 = static_cast<std::size_t>(pf.boundaryStart());
            for (std::size_t k = 0; k < n && 3 * k + 2 < vals.size(); ++k)
                b[b0 + k] = Vec3{static_cast<scalar>(vals[3 * k]), static_cast<scalar>(vals[3 * k + 1]),
                                 static_cast<scalar>(vals[3 * k + 2])};
        }
        Udm_->boundary().assign(b);
        if (ctx.nGhosts() > 0) Udm_->updateGhosts();
    } else if (case_.hasField("Udm", startTimeName_))
        io::notices().approximated(case_.dataDir() + "/" + startTimeName_ + "/Udm", "Udm",
                                   "the stored relative velocity is not read; it is formed from the model "
                                   "at the first time step, as it is before it is used");

    makeGh();
    pStatic_ = std::make_unique<fv::volScalarField>(ctx, "p", scalar(0), "calculated");
    updateStaticPressure(true);
    ctx_->registry().add(*pStatic_);

    alphaPhi10_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi", scalar(0));
    alphaPhiCorr0_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhiCorr0", scalar(0));

    correctDriftMixture();
}

void DriftFluxSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2)));
    data.push_back(toFieldData(*Udm_, dimensions(0, 1, -1)));
}

// ============================================================== mixture

void DriftFluxSolver::updateRho() {
    // incompressibleTwoPhaseInteractingMixture::rho(): alpha1 rhod + alpha2 rhoc.
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar r1 = rho1_, r2 = rho2_;
    scalar* ri = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a2b = alpha2_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = a1[i] * r1 + a2[i] * r2; });
    parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = a1b[i] * r1 + a2b[i] * r2; });
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void DriftFluxSolver::correctMixture() {
    // Nothing between the alpha correctors: driftFluxFoam forms the mixture
    // viscosity once, after the alpha equation (correctDriftMixture).
}

void DriftFluxSolver::correctDriftMixture() {
    // mu = muModel(rhoc nuc) on cells and boundary faces, then nu = mu/rho
    // (the kinematic viscosity of the stress, CompressibleTurbulenceModel's
    // nu()).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar muc = rho2_ * nuc_;
    const scalar k = plasticCoeff_, n = plasticExponent_, muMax = muMax_;
    const scalar bc = binghamCoeff_, be = binghamExponent_, bo = binghamOffset_;
    const int model = viscosity_ == Viscosity::plastic ? 0 : viscosity_ == Viscosity::BinghamPlastic ? 1 : 2;
    const bool of13 = of13_;
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    scalar* mi = mu_->internal().data();
    scalar* mb = mu_->boundary().data();
    // Bingham: tauy/(sqrt(2) |symm(grad(U))| + 1e-4 (tauy + SMALL)/mup) + mup.
    std::unique_ptr<fv::volTensorField> gradU;
    if (model == 1) gradU = std::make_unique<fv::volTensorField>(fv::fvc::grad(*U_, schemes_.grad("grad(U)")));
    const Tensor* gi = gradU ? gradU->internal().data() : nullptr;
    const Tensor* gb = gradU ? gradU->boundary().data() : nullptr;
    // OpenFOAM's SMALL: 1e-15 in v1912, DBL_EPSILON in OpenFOAM 13 (whose
    // vGreat is DBL_MAX/10, so the exponent cap is log10 of that).
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(of13 ? 2.2204460492503131e-16 : 1e-15);
    const scalar exCap = scalar(307.25471555991675);
    const auto muOf = [=] VELA_HD(scalar a, const Tensor* g) -> scalar {
        if (model == 2)
            return muc * (scalar(1) + scalar(2.5) * a + scalar(10.05) * (a * a) +
                          scalar(0.00273) * std::exp(scalar(16.6) * a));
        const scalar mup = minS(muc + k * (std::pow(scalar(10), n * a) - scalar(1)), muMax);
        if (model == 0) return mup;
        const scalar ex = be * (maxS(a, scalar(0)) + bo);
        const scalar tauy = bc * (std::pow(scalar(10), of13 ? minS(ex, exCap) : ex) - std::pow(scalar(10), be * bo));
        const Tensor& t = *g;
        const scalar sxy = scalar(0.5) * (t.xy + t.yx), sxz = scalar(0.5) * (t.xz + t.zx),
                     syz = scalar(0.5) * (t.yz + t.zy);
        const scalar magSqr = t.xx * t.xx + scalar(2) * (sxy * sxy) + scalar(2) * (sxz * sxz) + t.yy * t.yy +
                              scalar(2) * (syz * syz) + t.zz * t.zz;
        const scalar magS = std::sqrt(magSqr);
        return minS(tauy / (std::sqrt(scalar(2)) * magS + scalar(1.0e-4) * (tauy + small) / mup) + mup, muMax);
    };
    parallel_for(nc, VELA_LAMBDA(label c) { mi[c] = muOf(ai[c], gi ? gi + c : nullptr); });
    parallel_for(nb, VELA_LAMBDA(label b) { mb[b] = muOf(ab[b], gb ? gb + b : nullptr); });
    if (ctx.nGhosts() > 0) mu_->updateGhosts();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    scalar* ni = nu_->internal().data();
    scalar* nbv = nu_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ni[c] = mi[c] / ri[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { nbv[b] = rb[b] > 0 ? mb[b] / rb[b] : scalar(0); });
    if (ctx.nGhosts() > 0) nu_->updateGhosts();
}

void DriftFluxSolver::correctUdm() {
    // Udm = (rhoc/rho) V0 f(alphad), rho = alphac rhoc + alphad rhod; the
    // fixed patches keep zero.
    if (of13_) {
        correctUdm13();
        return;
    }
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar rc = rho2_, rd = rho1_, a = a_, a1 = a1_, ra = residualAlpha_;
    const Vec3 V0 = V0_;
    const bool general = generalUdm_;
    const auto udm = [=] VELA_HD(scalar ad, scalar ac) -> Vec3 {
        const scalar r = rc / (ac * rc + ad * rd);
        const Vec3 rv = r * V0;
        if (general) {
            const scalar m = maxS(ad - ra, scalar(0));
            return (std::exp(-a * m) - std::exp(-a1 * m)) * rv;
        }
        return std::pow(scalar(10), -a * maxS(ad, scalar(0))) * rv;
    };
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    const scalar* ci = alpha2_->internal().data();
    const scalar* cb = alpha2_->boundary().data();
    const scalar* calc = UdmCalculated_.data();
    Vec3* ui = Udm_->internal().data();
    Vec3* ub = Udm_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = udm(ai[c], ci[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ub[b] = calc[b] > 0 ? udm(ab[b], cb[b]) : Vec3{}; });
    if (ctx.nGhosts() > 0) Udm_->updateGhosts();
}

void DriftFluxSolver::correctUdm13() {
    // OpenFOAM 13: Udm = UdmCoeff (g - (U & grad(U))), UdmCoeff =
    // (rhoc/rho) Vc f(alphad) with the mixture rho; the fixed patches keep
    // zero (their assignment is ignored).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")"));
    const scalar rc = rho2_, a = a_, a1 = a1_, ra = residualAlpha_, Vc = Vc_;
    const Vec3 g = g_;
    const bool general = generalUdm_;
    const auto udm = [=] VELA_HD(scalar ad, scalar rho, const Vec3& u, const Tensor& t) -> Vec3 {
        scalar c = (rc / rho) * Vc;
        if (general) {
            const scalar m = maxS(ad - ra, scalar(0));
            c = c * (std::exp(-a * m) - std::exp(-a1 * m));
        } else {
            c = c * std::pow(scalar(10), -a * maxS(ad, scalar(0)));
        }
        const Vec3 ug{u.x * t.xx + u.y * t.yx + u.z * t.zx, u.x * t.xy + u.y * t.yy + u.z * t.zy,
                      u.x * t.xz + u.y * t.yz + u.z * t.zz};
        return c * Vec3{g.x - ug.x, g.y - ug.y, g.z - ug.z};
    };
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const Vec3* uci = U_->internal().data();
    const Vec3* ucb = U_->boundary().data();
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    const scalar* calc = UdmCalculated_.data();
    Vec3* ui = Udm_->internal().data();
    Vec3* ub = Udm_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = udm(ai[c], ri[c], uci[c], gi[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ub[b] = calc[b] > 0 ? udm(ab[b], rb[b], ucb[b], gb[b]) : Vec3{}; });
    if (ctx.nGhosts() > 0) Udm_->updateGhosts();
}

void DriftFluxSolver::addMomentumTerms(fv::fvVectorMatrix& UEqn) {
    // + fvc::div(tauDm), tauDm = betad Udm Udm + betac Ucm Ucm with
    // betad = alphad rhod, betac = alphac rhoc and Ucm = betad Udm/betac.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volTensorField tau(ctx, "tauDm", Tensor{}, "calculated");
    const scalar rc = rho2_, rd = rho1_;
    const bool of13 = of13_;
    const auto tauOf = [=] VELA_HD(scalar ad, scalar ac, const Vec3& u) -> Tensor {
        const scalar betac = ac * rc, betad = ad * rd;
        const Vec3 bu = betad * u;
        const Vec3 ucm = of13 ? Vec3{bu.x / betac, bu.y / betac, bu.z / betac} : (scalar(1) / betac) * bu;
        const Tensor t1 = outer(u), t2 = outer(ucm);
        return Tensor(betad * t1.xx + betac * t2.xx, betad * t1.xy + betac * t2.xy, betad * t1.xz + betac * t2.xz,
                      betad * t1.yx + betac * t2.yx, betad * t1.yy + betac * t2.yy, betad * t1.yz + betac * t2.yz,
                      betad * t1.zx + betac * t2.zx, betad * t1.zy + betac * t2.zy, betad * t1.zz + betac * t2.zz);
    };
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    const scalar* ci = alpha2_->internal().data();
    const scalar* cb = alpha2_->boundary().data();
    const Vec3* ui = Udm_->internal().data();
    const Vec3* ub = Udm_->boundary().data();
    Tensor* ti = tau.internal().data();
    Tensor* tb = tau.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = tauOf(ai[c], ci[c], ui[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = tauOf(ab[b], cb[b], ub[b]); });
    if (ctx.nGhosts() > 0) tau.updateGhosts();
    (void)schemes_.div("div(tauDm)");
    const auto d = fv::fvc::div(tau);
    UEqn.addSource(d.internal(), -1);
}

void DriftFluxSolver::rhoPhiFromAlphaFlux(const fv::surfaceScalarField&) {
    // Formed once after the alpha diffusion (solveDriftAlpha).
}

fv::surfaceScalarField DriftFluxSolver::pRghFaceForce() const { return IncompressibleSolver::pRghFaceForce(); }

void DriftFluxSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    const fv::FvView v = ctx_->view();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* f0 = psi.nOldTimes() > 0 ? psi.oldTime().data() : psi.internal().data();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            D[c] += rDt * r[c] * V;
            S[c] += rDt * r0[c] * f0[c] * V;
        });
}

// ============================================================== alpha

void DriftFluxSolver::solveDriftAlpha(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    // phir = flux(Udm).
    {
        auto f = fv::fvc::flux(*Udm_);
        phir_->values() = std::move(f.values());
    }
    fv::surfaceScalarField alphaPhi(ctx, "alphaPhi", scalar(0));
    if (nAlphaSubCycles_ > 1) {
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        scalar* s = alphaPhi.values().data();
        for (label i = 0; i < nAlphaSubCycles_; ++i) {
            if (i > 0) alphaOld_ = alpha1_->internal().clone();
            alphaEqn(dts, finalIter);
            const scalar w = dts / dt;
            const scalar* a = alphaPhi10_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { s[f] += w * a[f]; });
        }
        alphaOld_ = alphaStepOld_.clone();
    } else {
        alphaEqn(dt, finalIter);
        alphaPhi.values() = alphaPhi10_->values().clone();
    }
    diffusionFinal_ = finalIter;
    diffuseAlpha(alphaPhi);
    // rhoPhi = alphaPhi (rho1 - rho2) + phi rho2; rho = mixture rho.
    {
        scalar* o = rhoPhi_->values().data();
        const scalar* ap = alphaPhi.values().data();
        const scalar* ph = phi_->values().data();
        const scalar dr = rho1_ - rho2_, r2 = rho2_;
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ap[f] * dr + ph[f] * r2 : scalar(0); });
    }
    alphaPhi10_->values() = std::move(alphaPhi.values());
    updateRho();
    profileMark("alpha equation");
}

void DriftFluxSolver::diffuseAlpha(fv::surfaceScalarField& alphaPhi) {
    // ddt(alpha1) - fvc::ddt(alpha1) - laplacian(nut, alpha1) = 0, solved
    // with the alpha1Diffusion settings; its flux joins alphaPhi.
    const fv::volScalarField* nut = turbulence_->findField("nut");
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::volScalarField& alpha1 = *alpha1_;
    if (nut) {
        const std::string aName = alpha1.name();
        const fv::GradScheme gs = schemes_.grad("grad(" + aName + ")");
        fv::fvScalarMatrix eqn =
            fv::fvm::laplacian(*nut, alpha1, schemes_.laplacian("laplacian(nut," + aName + ")"), gs);
        eqn.negate();
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        scalar* D = eqn.ldu().diag().data();
        scalar* S = eqn.source().data();
        const scalar* a0 = (nAlphaSubCycles_ > 1 ? alphaStepOld_ : alphaOld_).data();
        const scalar* a = alpha1.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                D[c] += rDt * V;
                S[c] += rDt * a0[c] * V;
                S[c] += V * (rDt * (a[c] - a0[c]));
            });
        // OpenFOAM 13: <alpha>Diffusion, <alpha>DiffusionFinal on the final
        // outer iteration.
        const std::string dName =
            !of13_ ? std::string("alpha1Diffusion") : aName + "Diffusion" + (diffusionFinal_ ? "Final" : "");
        logSolve(eqn.solve(linearSolver(dName)));
        const auto fl = eqn.flux();
        scalar* ap = alphaPhi.values().data();
        const scalar* fv = fl.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ap[f] += v.active(f) != 0 ? fv[f] : scalar(0); });
    }
    scalar* oi = alpha2_->internal().data();
    scalar* ob = alpha2_->boundary().data();
    const scalar* ai = alpha1.internal().data();
    const scalar* ab = alpha1.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = scalar(1) - ai[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = scalar(1) - ab[b]; });
    if (ctx.nGhosts() > 0) alpha2_->updateGhosts();
    logPhaseFraction();
}

// ============================================================== time step

void DriftFluxSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    ++stepCount_;
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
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
        // OpenFOAM 13 forms Udm at the end of prePredictor (zero before the
        // first step), v1912 before the alpha equation.
        if (!of13_) correctUdm();
        // OpenFOAM 13 (VoFSolver::preSolve) evaluates U's conditions before
        // the first step when the case has MRF zones (MRFnoSlip walls then
        // carry Omega x r into the mixture's strain rate).
        if (of13_ && stepCount_ == 1 && outer == 1 && !mrf_->empty()) mrf_->correctBoundaryVelocity(*U_);
        solveDriftAlpha(final);
        // OpenFOAM first stores rho's old time when the momentum equation
        // asks for it: in the first time step, after the alpha equation.
        if (stepCount_ == 1 && outer == 1) rho0_ = rho_->internal().clone();
        correctDriftMixture();
        if (of13_) correctUdm();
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
