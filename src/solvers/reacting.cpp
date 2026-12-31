// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/solvers/reacting.hpp"

#include <limits>
#include <stdexcept>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

namespace {
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }  // OpenFOAM max
}  // namespace

ReactingSolver::ReactingSolver(const std::string& caseDir, std::ostream& log, bool rhoThermo, bool fire, bool buoyant,
                               bool simple, bool transonicOk, bool movingMesh, bool engineMesh, bool parcels)
    : CompressibleSolver(caseDir, log, simple ? "SIMPLE" : "PIMPLE", fire || buoyant, "", fire, movingMesh, false,
                         false, engineMesh, fire, buoyant || (fire && io::foundationDialect())) {
    const char* app = fire        ? "fireFoam"
                      : simple    ? "simpleReactingParcelFoam"
                      : buoyant   ? "reactingParcelFoam"
                      : rhoThermo ? "rhoReactingFoam"
                                  : "reactingFoam";
    if (!thermo_->multiComponent())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " needs a multi-component mixture (multiComponentMixture or reactingMixture)");
    if (!rhoThermo && !thermo_->psiThermo())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " uses hePsiThermo" + (fire ? std::string() : " (heRhoThermo: rhoReactingFoam)"));
    if (rhoThermo && thermo_->psiThermo())
        io::refuse("thermophysicalProperties",
                   std::string(app) + " uses heRhoThermo" + (buoyant ? std::string() : " (hePsiThermo: reactingFoam)"));
    setupSpecies(rhoThermo, fire);
    // OpenFOAM 13 fluid: the thermophysical transport's predict() sets
    // alphat at the start of the first PIMPLE iteration (from the nut of
    // the previous turbulence correction).
    alphatAtPredict_ = foundationStress_;
    if (fire) {
        // fireFoam: the combustion model, transport and pressure corrector
        // are FireSolver's.
        alphaEffDiffusion_ = true;
        return;
    }
    // OpenFOAM Foundation multicomponentFluid: the default (and only
    // multi-component) unityLewisFourier / unityLewisEddyDiffusivity
    // diffuses the species with kappa/Cp (+ alphat); v1912 with muEff.
    if (io::foundationDialect()) alphaEffDiffusion_ = true;
    const io::Dictionary& d = algorithmDict();
    const char* alg = simple ? "SIMPLE" : "PIMPLE";
    if (transonic_ && parcels && !transonicOk) io::refuse(alg, std::string(app) + ": transonic is not supported yet");
    if (d.getOrDefault<bool>("consistent", false) && parcels)
        io::refuse(alg, std::string(app) + ": consistent is not supported yet");
    // reactingFoam's own pEqn.H; rhoReactingFoam uses rhoPimpleFoam's
    // (reactingParcelFoam: correctPressurePRgh).
    // OpenFOAM Foundation's multicomponentFluid takes the fluid module's
    // corrector (rhoPimpleFoam's form) whatever the thermo.
    legacyPressure_ = !rhoThermo && !buoyant && !io::foundationDialect();
    if (!buoyant) setupRadiationOption();
}

// fvOptions type radiation (reactingFoam's way to radiation, e.g. the
// SandiaD tutorials): the model of constant/radiationProperties, corrected
// when the energy equation takes its sources (every outer corrector, the
// solverFreq rule of radiationModel::correct) and adding Sh to it.
void CompressibleSolver::setupRadiationOption() {
    std::vector<fv::RadiationOption*> opts;
    for (const auto& o : fvOptions_->options())
        if (auto* r = dynamic_cast<fv::RadiationOption*>(o.get())) opts.push_back(r);
    // OpenFOAM 13 multicomponentFluid: the radiation fvModel (translated as
    // a flag, not an option; Radiation::New checks it again).
    const bool foundationModel =
        opts.empty() && io::foundationDialect() && io::foundationFvOptions(case_.dir(), case_.region()).radiation;
    if (opts.empty() && !foundationModel) return;
    if (opts.size() > 1) io::refuse("fvOptions", "more than one radiation option");
    if (!opts.empty()) opts[0]->handled = true;
    radiation_ = Radiation::New(*ctx_, case_, schemes_, startTimeName_, *thermo_, log_);
    if (!radiation_) return;
    radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });
    radiation_->setHeatRelease(Qdot_.get());
    // qr for the wall conditions that read it (externalWallHeatFluxTemperature).
    if (!ctx_->registry().scalarField("qr")) ctx_->registry().add("qr", radiation_->qr());
    // The source is built with the energy equation, after its ddt term has
    // updated the wall temperatures (OpenFOAM 13's fvModel and the fvOption of
    // v1912 to v2606 alike).
    radiationInEnergy_ = true;
}

void CompressibleSolver::setRDeltaTReacting(bool parcel, const scalar* hsTrans, const SingleStepCombustion* fire) {
    const SingleStepCombustion* single = fire ? fire : singleStep_.get();
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const io::Dictionary& d = algorithmDict();
    const scalar maxCo = static_cast<scalar>(d.get<double>("maxCo"));
    const double maxDeltaT = d.getOrDefault<double>("maxDeltaT", 1e300);
    const scalar smoothingCoeff = static_cast<scalar>(d.getOrDefault<double>("rDeltaTSmoothingCoeff", 0.1));
    const scalar dampingCoeff = static_cast<scalar>(d.getOrDefault<double>("rDeltaTDampingCoeff", parcel ? 0.2 : 1.0));
    const scalar alphaTemp = static_cast<scalar>(d.getOrDefault<double>("alphaTemp", 0.05));
    const scalar alphaY = parcel ? scalar(1) : static_cast<scalar>(d.getOrDefault<double>("alphaY", 1.0));
    // (Logged only: OpenFOAM 13/14's vSmall is the smallest normal double.)
    const scalar vSmall = io::foundationDialect() ? std::numeric_limits<scalar>::min() : scalar(1e-300);
    log_ << "Time scales min/max:\n";
    const Array<scalar> rDeltaT0 = rDeltaT_.clone();
    const scalar big = std::numeric_limits<scalar>::max();
    const auto gMinMax = [&](const scalar* x, scalar& mn, scalar& mx) {
        mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return x[c]; }, -big));
        mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -x[c]; }, -big));
    };
    // reactingParcelFoam logs gMin/gMax of 1/x, reactingFoam 1/gMax, 1/gMin.
    const auto logScales = [&](const char* what, const Array<scalar>& x, scalar add) {
        scalar mn, mx;
        if (parcel) {
            Array<scalar> inv(nc);
            scalar* o = inv.data();
            const scalar* xs = x.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 1 / (xs[c] + add); });
            gMinMax(inv.data(), mn, mx);
        } else {
            scalar a, b;
            gMinMax(x.data(), a, b);
            mn = 1 / (b + add);
            mx = 1 / (a + add);
        }
        log_ << "    " << what << " = " << num(mn) << ", " << num(mx) << "\n";
    };
    // Flow: surfaceSum(|phi|)/((2 maxCo) V rho), at least 1/maxDeltaT.
    const scalar* r = rho_->internal().data();
    {
        scalar* rd = rDeltaT_.data();
        const scalar* ph = phi_->values().data();
        const scalar rMaxDeltaT = static_cast<scalar>(1.0 / maxDeltaT);
        // (OpenFOAM 13 and 14 only)
        const scalar rMinDeltaT = io::foundationDialect() && d.found("minDeltaT")
                                      ? static_cast<scalar>(1.0 / d.get<double>("minDeltaT"))
                                      : std::numeric_limits<scalar>::max();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar sPhi = 0;
                for (label j = v.m.cellFaceOffsets[c]; j < v.m.cellFaceOffsets[c + 1]; ++j) {
                    const label f = v.m.cellFaces[j];
                    if (v.active(f) == 0) continue;
                    sPhi += absS(ph[f]);
                }
                const scalar x = sPhi / ((2 * maxCo) * v.m.V[c] * r[c]);
                const scalar y = maxS(x, rMaxDeltaT);
                rd[c] = y < rMinDeltaT ? y : rMinDeltaT;
            });
        logScales("Flow       ", rDeltaT_, 0);
    }
    // Heat release (and the cloud's enthalpy source):
    // |hsTrans/(V deltaT) + Qdot|/(alphaTemp rho Cp T).
    if (parcel || alphaTemp < 1) {
        Array<scalar> rT(nc);
        scalar* o = rT.data();
        const scalar* q = Qdot_->internal().data();
        const scalar* hs = hsTrans;
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
        const scalar* pc = pt_->internal().data();
        const scalar* Tc = thermo_->T().internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar src = hs ? hs[c] / (v.m.V[c] * dt) + q[c] : q[c];
                const scalar cp = mv.cell(c).Cp(pc[c], Tc[c]);
                o[c] = absS(src) / (alphaTemp * r[c] * cp * Tc[c]);
            });
        logScales("Temperature", rT, vSmall);
        scalar* rd = rDeltaT_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = maxS(rd[c], o[c]); });
    }
    // Species: max over the Yref species of |R(Yi)|/(Yref alphaY rho).
    if (alphaY < 1) {
        const io::Dictionary& yref = d.subDict("Yref");
        Array<scalar> rY(nc);
        fillArray(rY, nc, scalar(0));
        bool foundY = false;
        for (label i = 0; i < thermo_->nSpecies(); ++i) {
            const std::string& name = thermo_->Y(i).name();
            if (i == inert_ || !yref.found(name) || (!chemistry_ && !single)) continue;
            foundY = true;
            const scalar a = static_cast<scalar>(yref.get<double>(name)) * alphaY;
            scalar* o = rY.data();
            if (single) {
                // |R(Yi).source()|
                fv::fvScalarMatrix R(thermo_->Y(i));
                single->addRate(R, i);
                const scalar* src = R.source().data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = maxS(absS(src[c] / (a * (r[c] * v.m.V[c]))), o[c]); });
                continue;
            }
            const scalar* rr = chemistry_->RR(i);
            const scalar* kap = kappa_ ? kappa_->internal().data() : nullptr;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    scalar src = V * rr[c];
                    if (kap) src *= kap[c];
                    o[c] = maxS(absS(src / (a * (r[c] * V))), o[c]);
                });
        }
        if (foundY) {
            logScales("Composition", rY, vSmall);
            scalar* rd = rDeltaT_.data();
            const scalar* y = rY.data();
            parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = maxS(rd[c], y[c]); });
        } else {
            log_ << "--> FOAM Warning : Cannot find any active species in Yref\n";
        }
    }
    if (smoothingCoeff < 1) {
        std::vector<scalar> h = rDeltaT_.toHost();
        // (Decomposed: the wave crosses the processor patches, as in
        // OpenFOAM's FaceCellWave.)
        if (parallel::nRanks() > 1 || ctx.nGhosts() > 0)
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff, ltsProcs_, &ctx.mesh().couplings());
        else
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff);
        rDeltaT_.assign(h);
    }
    // Limit the rate of change: the time scale grows by at most a fraction
    // of the old one (from the third step on).
    if (dampingCoeff < 1 && time_->timeIndex() > startTimeIndex_ + 1) {
        scalar* rd = rDeltaT_.data();
        const scalar* r0 = rDeltaT0.data();
        const scalar k = 1 - dampingCoeff;
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = maxS(rd[c], k * r0[c]); });
    }
    logScales("Overall    ", rDeltaT_, 0);
    publishRDeltaT();
}

void ReactingSolver::addEnergySource(fv::fvScalarMatrix& E) {
    addQdot(E);  // == Qdot
}

void ReactingSolver::addWriteData(std::vector<io::FieldData>& data) const { addSpeciesWriteData(data); }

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
    o.consistent = d.getOrDefault<bool>("consistent", false);
    // rhoReactingFoam's corrector is rhoPimpleFoam's, which reads it.
    o.simpleRho = !legacyPressure_ && d.getOrDefault<bool>("SIMPLErho", false);
    // OpenFOAM 13 stores the previous iterate at the top of the PIMPLE loop,
    // before prePredictor solves rhoEqn in the first iteration.
    const bool foundationPrev = io::foundationCompressibleForms();
    if (foundationPrev) storePrevIterRho();
    // rhoEqn.H before the PIMPLE loop (OpenFOAM 13: not with SIMPLErho).
    if (!foundationSimpleRho()) solveContinuity();
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const label outer = loop.outer;
        const bool final = loop.final;
        if (alphatAtPredict_ && alphat_ && (outer == 1 || !d.getOrDefault<bool>("transportPredictionFirst", true)))
            updateAlphat();
        if (!foundationPrev || outer > 1) storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveSpecies(true, final);
        solveEnergy(final);
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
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
    if (!lts_) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(true, co);
    }
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        if (lts_) {
            setRDeltaTReacting(false, nullptr);
        } else {
            courantNumberRho(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            adjustDeltaT(false, co);
        }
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
