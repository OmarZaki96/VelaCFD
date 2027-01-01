// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two-phase VOF solver (vela/solvers/inter.hpp), OpenFOAM interFoam on a
// static mesh. Every field operation is a device kernel; face loops write
// faces, cell results are gathers over the cell's faces.
#include "vela/solvers/inter.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "../functionObjects/point_interpolation.hpp"
#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible_inter.hpp"
#include "vela/solvers/inter_iso.hpp"
#include "vela/solvers/mppic_inter.hpp"
#include "vela/solvers/multiphase_inter.hpp"

namespace vela::solvers {

namespace {
// Per thread (ensemble runs): the run's first solver has made no old rho
// yet, so a solver rebuilt before it does inherits the lazy rule.
bool& lazyRho0Pending() {
    thread_local bool pending = false;
    return pending;
}
// Control: VELA_REFINER_RHO0=mapped gives a solver rebuilt on the first
// step the mapped rho as its old level instead.
bool rebuiltRho0Mapped() {
    const char* v = std::getenv("VELA_REFINER_RHO0");
    return v && std::string(v) == "mapped";
}

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// Resizes `a` to n zero entries (a named template: CUDA does not allow device
// lambdas inside generic lambdas).
template <class T>
void zeroedArray(Array<T>& a, label n) {
    a = Array<T>(n);
    T* d = a.data();
    parallel_for(n, VELA_LAMBDA(label i) { d[i] = T{}; });
}

// Value of a dimensioned entry: "x 1;", "x [dims] 1;" or "x x [dims] 1;".
scalar dimensionedValue(const io::Dictionary& d, const std::string& key) {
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

// Zeroes the faces that take no part in the discretisation (empty patches,
// boundary copies of coupled faces), which operators leave unset.
void zeroInactive(fv::surfaceScalarField& s) {
    const fv::FvView v = s.context().view();
    scalar* p = s.values().data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) p[f] = 0;
        });
}

// alpha2 = 1 - alpha1 on cells and boundary faces.
void oneMinus(fv::volScalarField& out, const fv::volScalarField& a) {
    const label nc = out.context().nCells(), nb = out.context().nBoundaryFaces();
    scalar* oi = out.internal().data();
    scalar* ob = out.boundary().data();
    const scalar* ai = a.internal().data();
    const scalar* ab = a.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = scalar(1) - ai[i]; });
    parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = scalar(1) - ab[i]; });
    if (out.context().nGhosts() > 0) out.updateGhosts();
}

// incompressibleTwoPhaseMixture::calcNu on n values: dynamic viscosities
// weighted by the bounded phase fraction over the bounded mixture density.
void mixtureNu(label n, const scalar* a, scalar r1, scalar r2, scalar n1, scalar n2, scalar* nu) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar la = minS(maxS(a[i], scalar(0)), scalar(1));
            const scalar mu = la * r1 * n1 + (scalar(1) - la) * r2 * n2;
            nu[i] = mu / (la * r1 + (scalar(1) - la) * r2);
        });
}

// dev2(T(g)) scaled: mu (g^T - (2/3) tr(g) I).
VELA_HD inline Tensor muDev2T(scalar mu, const Tensor& g) {
    const scalar tr = (g.xx + g.yy + g.zz) * (scalar(2) / scalar(3));
    return Tensor(mu * (g.xx - tr), mu * g.yx, mu * g.zx, mu * g.xy, mu * (g.yy - tr), mu * g.zy, mu * g.xz, mu * g.yz,
                  mu * (g.zz - tr));
}

}  // namespace

// ============================================================== set-up

InterSolver::InterSolver(const std::string& caseDir, std::ostream& log) : InterSolver(caseDir, log, false) {}

InterSolver::InterSolver(const std::string& caseDir, std::ostream& log, bool overset)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [overset] {
          allowOversetPatches(overset);
          Setup s{"p_rgh", true};
          s.movingMesh = true;
          s.refiningMesh = !overset;
          s.movingRefinement = !overset;  // InterSolver itself (not its derived solvers)
          s.overset = overset;
          s.acmiScale = !overset;
          // OpenFOAM 13 non-conformal couples are stitched again at each
          // move (fvMeshStitcher), as in incompressibleFluid.
          s.stitchMovingCouples = !overset;
          return s;
      }()) {
    // OpenFOAM 13 incompressibleVoF: twoPhaseSolver's alpha predictor and
    // interface compression (interfaceCompressionNew), as compressibleVoF
    // (not with VELA_V1912_FORMS, nor in the other VoF modules).
    foundationVoF_ = io::foundationCompressibleForms() &&
                     case_.control().dict.getOrDefault<std::string>("solver", "") == "incompressibleVoF";
    checkSupport();
    setupAcmiScaling();
    readProperties();
    // A solver rebuilt after a topology change on the run's first step
    // (OpenFOAM 13's refiner changes the mesh before that step's equations)
    // still has no old rho: OpenFOAM maps none, so it is made lazily too.
    if (foundationVoF_ && !io::caseOverlay()) {
        lazyRho0_ = true;
        lazyRho0Pending() = !rebuiltRho0Mapped();
    } else if (foundationVoF_ && lazyRho0Pending()) {
        lazyRho0_ = lazyRho0AtFirstUEqn_ = true;
    }
    if (foundationVoF_) {
        // OpenFOAM 13 VoFCavitation: a divergent flow (alpha, p_rgh and
        // momentum sources).
        readVoFCavitation(io::foundationFvOptions(case_.dir(), case_.region()).vofCavitation, vofCavitation_);
        if (vofCavitation_.model >= 0) {
            if (overset) io::refuse("VoFCavitation", "VoFCavitation on an overset mesh is not implemented yet");
            if (lts_) io::refuse("VoFCavitation", "VoFCavitation with local time stepping is not implemented yet");
            for (const char* term : {"ddt(alpha)", "ddt(rho,U)"})
                if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
                    io::refuse("VoFCavitation",
                               case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                   " must be Euler with VoFCavitation (others are not implemented yet)");
            momentumSp_ = &vofCavContErr_;
        }
    } else if (io::foundationDialect() && !io::foundationFvOptions(case_.dir(), case_.region()).vofCavitation.empty()) {
        io::refuse("VoFCavitation", "VoFCavitation needs OpenFOAM 13's incompressibleVoF forms (not VELA_V1912_FORMS)");
    }
    initFields();
    if (overset) setupOverset();
    startTimeIndex_ = time_->timeIndex();
    if (lts_) {
        fillArray(rDeltaT_, ctx_->nCells(), scalar(1));
        rDeltaTField_ = std::make_unique<fv::volScalarField>(calcField(*ctx_, "rDeltaT"));
        fillArray(rDeltaTField_->internal(), ctx_->nCells(), scalar(1));
        ctx_->registry().add(*rDeltaTField_);
        log_ << "Using LTS\n";
    }
    readTurbulenceDensity();
    if (overset_) {
        // v2412 overInterDyMFoam builds incompressible::turbulenceModel on
        // phi and never reads turbulenceProperties' `density` (interFoam's
        // incompressibleInterPhaseTransportModel does): its tutorials carry
        // `density variable` with no effect.
        if (io::esiSince(2212)) (void)turbulenceProps_->dict.getOrDefault<std::string>("density", "uniform");
        createTurbulence(nullptr, false);
        // realizableKE is validated in v2412 (rigidBodyHull).
        if (!(io::esiSince(2212) && turbulence_->type() == "realizableKE"))
            detail::refuseOversetTurbulence("overInterDyMFoam", turbulence_->type());
        if (turbulence_->type() != "Stokes") {
            // The stencil exists before turbulence->validate() (which
            // interpolates nut in the interpolated cells).
            overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
            detail::validateOnUnbuiltStencil(*ctx_, overset_, [&] { turbulence_->validate(); });
        }
    } else if (foundationVoF_ && turbulenceProps_->simulationType == "twoPhaseTransport") {
        // A model per phase; the mixture model is a placeholder (laminar).
        turbulenceProps_->simulationType = "laminar";
        turbulenceProps_->model.clear();
        createTurbulence();
        readPhaseTransport13();
    } else {
        // density variable: v2412 never validates the phase model, so the
        // first step's momentum sees nut as read.
        createTurbulence(nullptr, !rhoVariable_);
    }
    // overInterDyMFoam's initial flux correction: always up to v2012; from
    // v2106 only with PIMPLE correctPhi (default yes); none from v2212.
    bool initialCorrectPhi = !(overset_ && io::esiSince(2212));
    if (overset_ && initialCorrectPhi && io::esiSince(2106)) {
        const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
        initialCorrectPhi = !pd || pd->getOrDefault<bool>("correctPhi", true);
    }
    setupCorrectPhiAndMotion(initialCorrectPhi);
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

// The MULESCorr predictor's linear solver. In the multicolour sweep order
// (GPU builds, and CPU builds above naturalDICCells() cells) a predictor
// stopped at the case's tolerance can settle elsewhere than OpenFOAM's
// natural-order sweeps do: on the OpenFOAM 14 DTCHull tutorial (105k cells,
// alpha.water tolerance 1e-8, about two sweeps per solve) the drag ended
// 0.6% from OpenFOAM's, and 100x below the tolerance it was within 0.01%,
// for 1-2% more run time (docs/numerics.md). So the tolerance is divided
// by 100 there, with a notice; VELA_ALPHA_COLOUR_TOL=0 keeps the case's.
linalg::LinearSolver& InterSolver::alphaPredictorSolver(const std::string& name, label nCells) {
    linalg::LinearSolver& ls = linearSolver(name);
    if (!alphaTolChecked_.insert(name).second) return ls;
    const char* e = std::getenv("VELA_ALPHA_COLOUR_TOL");
    if ((e && std::string(e) == "0") || linalg::naturalDICRequested(nCells)) return ls;
    const scalar tol = ls.controls().tolerance;
    if (!(tol > 0)) return ls;
    ls.setTolerances(tol / 100, ls.controls().relTol);
    io::notices().approximated(io::solverDict(case_.fvSolution(), name), "tolerance",
                               "the " + name + " predictor (MULESCorr) is solved to " + num(tol / 100) +
                                   ", 100x below the case's tolerance, because this run sweeps in multicolour "
                                   "order, where a loosely solved predictor can settle away from OpenFOAM's "
                                   "result (docs/numerics.md); VELA_ALPHA_COLOUR_TOL=0 keeps the case's");
    return ls;
}

void InterSolver::setupAcmiScaling() {
    auto s = std::make_unique<fv::AcmiScaling>(const_cast<FvMesh&>(ctx_->mesh()), *polyMesh_);
    if (!s->active()) return;
    if (meshDynamic()) io::refuse("cyclicACMI", "a cyclicACMI `scale` on a moving or refining mesh");
    if (lts_) io::refuse("cyclicACMI", "a cyclicACMI `scale` with local time stepping");
    // At the start time, before the fields are evaluated (OpenFOAM rescales
    // at the first interpolation across the patch).
    s->update(time_->value(), time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
    acmiScaling_ = std::move(s);
}

InterSolver::InterSolver(const std::string& caseDir, std::ostream& log, DeferSetup d)
    : IncompressibleSolver(caseDir, log, "PIMPLE",
                           [&] {
                               allowOversetPatches(d.overset);
                               Setup s{d.pressureName, true, d.compressible};
                               s.pressureReference = d.pressureReference;
                               s.noPressureReference = d.noPressureReference;
                               s.movingMesh = d.movingMesh || d.overset;
                               s.refiningMesh = d.refiningMesh && !d.overset;
                               s.layerChanges = d.layerChanges;
                               s.overset = d.overset;
                               s.stitchMovingCouples = d.stitchMovingCouples;
                               s.region = d.region;
                               return s;
                           }()),
      mrfUse_(d.mrf) {
    checkSupport();
}

void InterSolver::setupCorrectPhiAndMotion(bool initialCorrectPhi) {
    // The two-phase mixture for options (VoFTurbulenceDamping).
    if (fvOptions_)
        fvOptions_->setVoFMixture([this] {
            fv::OptionsHost::VoFMixture m{alpha1_.get(), alpha2_.get(), nu1_, nu2_};
            m.continuity = [this] { return waveContinuity(); };
            return m;
        });
    // initCorrectPhi.H, at the start of the run only (not in a solver
    // rebuilt on a refined mesh).
    if (initialCorrectPhi && !io::caseOverlay()) {
        // Overset: no stencil exists yet (OpenFOAM builds it at the first
        // mesh update), so pcorr is solved as on a plain mesh.
        if (overset_) {
            // A restart's flux makes the initial correction matter; v1912
            // solves it differently (not reproduced yet).
            if (std::filesystem::exists(std::filesystem::path(case_.dataDir()) / startTimeName_ / "phi")) {
                const std::vector<scalar> ph = phi_->values().toHost();
                if (std::any_of(ph.begin(), ph.end(), [](scalar f) { return f != 0; }))
                    io::refuse("overset",
                               "overInterDyMFoam: starting from a time with a written nonzero flux phi "
                               "(a restart) is not supported yet; its initial flux correction does not "
                               "match OpenFOAM v1912");
            }
            ctx_->setOverset(nullptr);
        }
        restartFixedValueFluxes();
        correctPhiInitial();
        if (overset_) ctx_->setOverset(overset_);
    }
    if (meshDynamic()) {
        // createUfIfPresent.H after initCorrectPhi.H; with correctPhi the
        // stored rAU (1 until the first pressure corrector).
        setupMeshMotion();
        // The walls are evaluated only by a start-up CorrectPhi
        // (interFoam's initCorrectPhi.H). v2412 overInterDyMFoam,
        // interPhaseChangeDyMFoam and overInterPhaseChangeDyMFoam have none:
        // a restart keeps the wall velocities read, which the first step's
        // body forces see (control: VELA_RESTART_WALLS_ALWAYS=1). v1912
        // keeps the start-up evaluation.
        if (initialCorrectPhi || !io::v2412Dialect() || std::getenv("VELA_RESTART_WALLS_ALWAYS")) restartMovingWalls();
        if (lts_) io::refuse("dynamicMesh", "local time stepping on a moving mesh is not supported yet");
        for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
            const fv::DdtScheme::Kind k = schemes_.ddt(term).kind;
            if (k != fv::DdtScheme::Kind::Euler &&
                (k != fv::DdtScheme::Kind::CrankNicolson || !meshMoving() || !crankNicolsonOnMovingMesh())) {
                io::refuse(
                    "dynamicMesh",
                    std::string("ddtSchemes ") + term +
                        ": only Euler (or CrankNicolson in interFoam, interIsoFoam and multiphaseInterFoam without "
                        "refinement) is supported on a moving mesh so far");
            }
        }
        const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
        // OpenFOAM 13/14 keep rAU with a topology changer whatever correctPhi
        // says (correctPhi || mesh.topoChanging()).
        if (!initialCorrectPhi || !pd || pd->getOrDefault<bool>("correctPhi", true) || foundationTopoChanging()) {
            if (case_.hasField("rAU", startTimeName_)) {
                // A restart, or a solver rebuilt on a refined mesh.
                motionRAU_ = std::make_unique<fv::volScalarField>(
                    makeVolField<scalar>(*ctx_, case_.readField("rAU", startTimeName_)));
            } else {
                motionRAU_ = std::make_unique<fv::volScalarField>(*ctx_, "rAU", scalar(1), "calculated");
            }
        } else if (nHatf_ && !meshMoving() && io::caseOverlay() && case_.hasField("nHatf", startTimeName_)) {
            // Without correctPhi the first alpha solve after a refinement
            // uses the interface normal flux nHatf as mapped (new internal
            // faces interpolated like phi), not one of the new mesh.
            nHatf_->values() = makeSurfaceField(*ctx_, case_.readField("nHatf", startTimeName_)).values().clone();
        }
    }
}

InterSolver::~InterSolver() {
    if (overset_) ctx_->setOverset(nullptr);
}

void InterSolver::checkSupport() {
    // Of the interFoam family, OpenFOAM v1912 applies MRF zones in interFoam,
    // interIsoFoam, interMixingFoam, multiphaseInterFoam, driftFluxFoam and
    // compressibleInterFoam; the others never read MRFProperties.
    if (!mrf_->empty() && mrfUse_ == MRFUse::none)
        io::refuse("interFoamMRF", "MRF: OpenFOAM v1912 " + case_.control().application + " does not apply it");
    const io::Dictionary& fs = case_.fvSchemes();
    // The face interpolations of these solvers (rho, rAU, sigmaK, ...) are
    // linear: another interpolationSchemes default (skewCorrected linear
    // changes damBreak by order one on a skewed mesh in OpenFOAM) is refused.
    if (const io::Dictionary* is = fs.findDict("interpolationSchemes")) {
        if (const io::Entry* e = is->findEntry("default", false, false);
            e && e->isStream() && io::toString(e->stream()) != "linear" && io::toString(e->stream()) != "none")
            io::refuse("interpolationSchemes", fs.sourceName() + ": interpolationSchemes default " +
                                                   io::toString(e->stream()) + " in " +
                                                   case_.control().application +
                                                   " (its face interpolation is linear)");
    }
    // Local time stepping: ddtSchemes default localEuler (as OpenFOAM's
    // fv::localEulerDdt::enabled).
    lts_ = schemes_.ddt("default").kind == fv::DdtScheme::Kind::localEuler;
    const fv::DdtScheme::Kind want = lts_ ? fv::DdtScheme::Kind::localEuler : fv::DdtScheme::Kind::Euler;
    // ddt(U) is the scheme of the pressure equation's flux correction
    // (fvc::ddtCorr(U, phi)).
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        const fv::DdtScheme s = schemes_.ddt(term);
        if (!lts_ && s.kind == fv::DdtScheme::Kind::CrankNicolson) continue;
        if (s.kind != want)
            io::refuse("interFoamDdt", fs.sourceName() + ": ddtSchemes " + term +
                                           " must be Euler or CrankNicolson (or localEuler with a localEuler "
                                           "default) in interFoam cases (backward is not implemented)");
    }
    if (lts_ && parallel::nRanks() > 1) ltsProcs_ = parallel::processorPatches(*polyMesh_, case_.meshExtras());
    // Function objects that assume a single fluid (kinematic pressure,
    // one viscosity) would give wrong numbers.
    if (const io::Dictionary* fos = case_.control().dict.findDict("functions")) {
        for (const io::Entry* e : fos->entries()) {
            if (!e->isDict()) continue;
            std::string type;
            if (!e->dict().readIfPresent("type", type)) continue;
            // scalarTransport: interFoam itself (its mixture viscosity and
            // the alphaPhiUn flux of the phase form).
            if (type == "scalarTransport" && typeid(*this) == typeid(InterSolver)) continue;
            // forces/forceCoeffs: interFoam itself (mixture density and
            // viscosity, see functionObjects::Forces).
            if ((type == "forces" || type == "forceCoeffs") && typeid(*this) == typeid(InterSolver)) continue;
            for (const char* bad : {"forces", "forceCoeffs", "wallShearStress", "yPlus", "scalarTransport", "pressure"})
                if (type == bad)
                    io::refuse("functionObjects", "function object " + e->keyword() + " (" + type +
                                                      ") in an interFoam case is not implemented yet (it needs the "
                                                      "mixture density and viscosity)");
        }
    }
}

void InterSolver::readProperties() {
    log_ << "Reading transportProperties\n\n";
    io::ParseOptions po;
    po.caseDir = case_.dir();
    std::string tpFile;
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readPhaseTransportProperties(case_.dir(), po, tpFile);
    // The phases keep the coefficients of viscosity models they do not
    // select (damBreak's CrossPowerLawCoeffs); OpenFOAM never reads them.
    io::notices().watch(tp, tpFile, {{"*/*Coeffs", io::UnreadLevel::quiet}, {"*/*Coeffs/**", io::UnreadLevel::quiet}});
    transportDict_ = &tp;
    const auto phases = tp.get<std::vector<std::string>>("phases");
    if (phases.size() != 2) throw std::runtime_error(tpFile + ": phases must name two phases");
    phase1_ = phases[0];
    phase2_ = phases[1];
    const auto readPhase = [&](const std::string& name, scalar& rho, scalar& nu) {
        const io::Dictionary* d = tp.findDict(name);
        if (!d) throw std::runtime_error(tpFile + ": no dictionary for phase " + name);
        std::string model = "Newtonian";
        if (!d->readIfPresent("transportModel", model)) d->readIfPresent("viscosityModel", model);
        if (model == "constant") model = "Newtonian";
        if (model != "Newtonian")
            io::refuse("transportModel", tpFile + ": phase " + name + " transport model " + model +
                                             " is not implemented for interFoam (Newtonian only)");
        log_ << "Selecting incompressible transport model " << model << "\n";
        nu = dimensionedValue(*d, "nu");
        rho = dimensionedValue(*d, "rho");
    };
    readPhase(phase1_, rho1_, nu1_);
    readPhase(phase2_, rho2_, nu2_);
    readSigma(tp, tpFile);
    readGravity();
    // OpenFOAM 13's incompressibleVoF shares twoPhaseSolver's alpha
    // controls, interfaceCompression scheme and MULES with compressibleVoF.
    if (io::foundationCompressibleForms() && typeid(*this) == typeid(InterSolver) &&
        case_.control().dict.getOrDefault<std::string>("solver", "") == "incompressibleVoF")
        foundationVoF_ = true;
    readAlphaControls();
}

void InterSolver::readSigma(const io::Dictionary& tp, const std::string& file, bool allowLiquid) {
    // Surface tension: a value, or the constant surfaceTensionModel.
    if (const io::Dictionary* sd = tp.findDict("sigma")) {
        const std::string type = sd->get<std::string>("type");
        if (type == "liquidProperties" && allowLiquid) {
            sigmaLiquidPhase_ = sd->get<std::string>("phase");
            return;
        }
        if (type != "constant")
            io::refuse("surfaceTension",
                       file + ": surface tension model " + type + " is not implemented (constant only)");
        sigma_ = dimensionedValue(*sd, "sigma");
    } else {
        sigma_ = dimensionedValue(tp, "sigma");
    }
}

void InterSolver::sigmaValues(Array<scalar>&, Array<scalar>&) const {
    throw std::logic_error("InterSolver: sigma from a liquid thermo needs a compressible solver");
}

void InterSolver::readAlphaControls() {
    // alphaControls.H and interfaceProperties.
    const std::string alphaName = "alpha." + phase1_;
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
    // OpenFOAM 13 incompressibleVoF: the twoPhaseSolver alpha controls,
    // MULES and interfaceCompression scheme, as compressibleVoF's (io::Case
    // leaves its settings untranslated).
    if (io::foundationCompressibleForms() &&
        case_.control().dict.getOrDefault<std::string>("solver", "") == "incompressibleVoF")
        foundationVoF_ = true;
    if (foundationVoF_) {
        readFoundationAlphaControls(ad);
        return;
    }
    // OpenFOAM Foundation: both default to 1, and no compression without
    // an interfaceCompression scheme (io::Case translates the settings).
    const bool foundation = io::foundationDialect();
    nAlphaCorr_ = foundation ? ad.getOrDefault<label>("nAlphaCorr", 1) : ad.get<label>("nAlphaCorr");
    if (const io::Entry* e = ad.findEntry("nAlphaSubCycles");
        foundation && e && e->isStream() && !(e->stream().size() == 1 && e->stream()[0].isNumber())) {
        nAlphaSubCyclesFn_ = fv::Function1<scalar>::New("nAlphaSubCycles", ad);
        nAlphaSubCycles_ = 1;
    } else {
        nAlphaSubCycles_ = foundation ? ad.getOrDefault<label>("nAlphaSubCycles", 1) : ad.get<label>("nAlphaSubCycles");
    }
    // (A Function1 is checked when it is evaluated, at each step.)
    if (nAlphaSubCycles_ > 1 && schemes_.ddt("ddt(alpha)").kind == fv::DdtScheme::Kind::CrankNicolson)
        throw std::runtime_error(case_.fvSolution().sourceName() + ": " + alphaName +
                                 ": sub-cycling (nAlphaSubCycles > 1) is not supported with the "
                                 "CrankNicolson ddt scheme");
    MULESCorr_ = ad.getOrDefault<bool>("MULESCorr", false);
    alphaApplyPrevCorr_ = ad.getOrDefault<bool>("alphaApplyPrevCorr", false);
    icAlpha_ = ad.getOrDefault<scalar>("icAlpha", 0);
    scAlpha_ = ad.getOrDefault<scalar>("scAlpha", 0);
    cAlpha_ = foundation ? ad.getOrDefault<scalar>("cAlpha", 0) : ad.get<scalar>("cAlpha");
    mulesControls_ = fv::mules::readControls(ad, MULESCorr_);
    if (!MULESCorr_) {
        // The explicit form solves no linear system; OpenFOAM accepts and
        // never reads the linear-solver settings either.
        for (const io::Entry* e : ad.entries())
            for (const char* k :
                 {"solver", "smoother", "preconditioner", "tolerance", "relTol", "maxIter", "minIter", "nSweeps"})
                if (e->keyword() == k) e->markUsed();
    }
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
}

void InterSolver::readFoundationAlphaControls(const io::Dictionary& ad) {
    // OpenFOAM Foundation's twoPhaseSolver::read and twoPhaseVoFSolver.
    const std::string src = case_.fvSolution().sourceName() + ": solvers/alpha." + phase1_;
    if (ad.found("cAlpha"))
        throw std::runtime_error(src +
                                 ": cAlpha is not used by OpenFOAM Foundation (13) solvers; give the "
                                 "compression in divSchemes div(phi,alpha) Gauss interfaceCompression "
                                 "<scheme> <cAlpha>");
    nAlphaCorr_ = ad.found("nCorrectors") || !ad.found("nAlphaCorr") ? ad.getOrDefault<label>("nCorrectors", 1)
                                                                     : ad.get<label>("nAlphaCorr");
    const char* subKey = ad.found("nAlphaSubCycles") ? "nAlphaSubCycles" : "nSubCycles";
    if (const io::Entry* e = ad.findEntry(subKey);
        e && e->isStream() && !(e->stream().size() == 1 && e->stream()[0].isNumber())) {
        nAlphaSubCyclesFn_ = fv::Function1<scalar>::New(subKey, ad);
        nAlphaSubCycles_ = 1;
    } else {
        nAlphaSubCycles_ = static_cast<label>(std::ceil(ad.getOrDefault<scalar>(subKey, 1)));
    }
    // A Function1 (nSubCycles polynomial ...) is checked when it is
    // evaluated, at each step, as OpenFOAM 13/14's alphaSolve does: the
    // capillaryRise tutorial's polynomial (0 4) gives no sub-cycles.
    if (nAlphaSubCycles_ > 1 && schemes_.ddt("ddt(alpha)").kind == fv::DdtScheme::Kind::CrankNicolson)
        throw std::runtime_error(src + ": sub-cycling is not supported with the CrankNicolson ddt scheme");
    MULESCorr_ = ad.getOrDefault<bool>("MULESCorr", false);
    alphaApplyPrevCorr_ = ad.getOrDefault<bool>("alphaApplyPrevCorr", false);
    mulesControls_ = fv::mules::readFoundationControls(ad);
    if (!MULESCorr_) {
        for (const io::Entry* e : ad.entries())
            for (const char* k :
                 {"solver", "smoother", "preconditioner", "tolerance", "relTol", "maxIter", "minIter", "nSweeps"})
                if (e->keyword() == k) e->markUsed();
    }
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(src + ": the number of sub-cycles must be at least 1");
    // div(phi,alpha): [Gauss] interfaceCompression <scheme> <cAlpha> |
    // noInterfaceCompression <scheme> | <scheme>.
    const std::string text = schemes_.entry("divSchemes", "div(phi,alpha)");
    std::vector<std::string> t;
    {
        std::istringstream is(text);
        for (std::string w; is >> w;) t.push_back(w);
    }
    if (t.size() < 2 || t[0] != "Gauss")
        throw std::runtime_error(case_.fvSchemes().sourceName() +
                                 ": divSchemes div(phi,alpha) must be Gauss <scheme> (" + text + ")");
    std::string scheme = "Gauss";
    cAlpha_ = 0;
    if (t[1] == "interfaceCompression") {
        if (t.size() < 4)
            throw std::runtime_error(case_.fvSchemes().sourceName() +
                                     ": div(phi,alpha) Gauss interfaceCompression needs <scheme> <cAlpha> (" + text +
                                     ")");
        cAlpha_ = std::stod(t.back());
        for (std::size_t i = 2; i + 1 < t.size(); ++i) scheme += " " + t[i];
    } else if (t[1] == "noInterfaceCompression") {
        for (std::size_t i = 2; i < t.size(); ++i) scheme += " " + t[i];
    } else if (t[1] == "MPLIC" && t.size() == 2) {
        // OpenFOAM 13 MPLIC: upwind face values corrected in the cut cells.
        foundationPlic_ = 1;
        scheme += " upwind";
    } else if (t[1] == "PLIC" && t.size() > 2) {
        // OpenFOAM 13 PLIC <scheme>: <scheme>'s face values (itself possibly
        // interfaceCompression <scheme> <cAlpha>) corrected in the cut cells.
        foundationPlic_ = 2;
        if (t[2] == "interfaceCompression") {
            if (t.size() < 5)
                throw std::runtime_error(case_.fvSchemes().sourceName() +
                                         ": div(phi,alpha) Gauss PLIC interfaceCompression needs <scheme> <cAlpha> (" +
                                         text + ")");
            cAlpha_ = std::stod(t.back());
            for (std::size_t i = 3; i + 1 < t.size(); ++i) scheme += " " + t[i];
        } else {
            for (std::size_t i = 2; i < t.size(); ++i) scheme += " " + t[i];
        }
    } else if (t[1] == "PLIC" || t[1] == "PLICU" || t[1] == "MPLIC" || t[1] == "MPLICU") {
        io::refuse("divSchemes", case_.fvSchemes().sourceName() + ": div(phi,alpha) " + text +
                                     " is not implemented (MPLIC and PLIC <scheme> are; the velocity-weighted "
                                     "MPLICU and PLICU are not)");
    } else {
        for (std::size_t i = 1; i < t.size(); ++i) scheme += " " + t[i];
    }
    foundationCompression_ = true;
    foundationClamp_ = t[1] == "interfaceCompression";
    foundationAlphaScheme_ = fv::parseDivScheme(scheme);
}

void InterSolver::plicCorrect(const fv::volScalarField& alpha, const fv::surfaceScalarField& phi,
                              fv::surfaceScalarField& faceAlpha) {
    const fv::FvContext& ctx = *ctx_;
    if (ctx.nGhosts() > 0 || parallel::nRanks() > 1)
        io::refuse("divSchemes", "div(phi,alpha) MPLIC/PLIC runs serially only so far");
    const PolyMesh& pm = polyMeshRef();
    for (const auto& patch : pm.patches)
        if (patch.type == "cyclic" || patch.type == "cyclicAMI" || patch.type == "cyclicACMI" ||
            patch.type == "cyclicSlip" || patch.type == "nonConformalCyclic")
            io::refuse("divSchemes", "div(phi,alpha) MPLIC/PLIC with the " + patch.type + " patch " + patch.name +
                                         " is not supported yet");
    // Built for the mesh at hand (a refined mesh rebuilds the solver), and
    // again after the points moved: OpenFOAM 13 cuts the cells of the
    // current geometry, with the point interpolation weights of it.
    const auto same = [](const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
    const bool moved =
        meshMoving() && plicCutter_ && plicMesh_ == &pm &&
        !std::equal(plicMeshPoints_.begin(), plicMeshPoints_.end(), pm.points.begin(), pm.points.end(), same);
    if (!plicCutter_ || plicMesh_ != &pm || moved) {
        plicMesh_ = &pm;
        if (meshMoving()) plicMeshPoints_ = pm.points;
        plicPoints_ = std::make_unique<functionObjects::CellPointInterpolation>(pm);
        plicCutter_ = std::make_unique<fv::Mplic>(pm, plicPoints_->geometry());
    }
    const std::vector<label>& pf = ctx.mesh().polyFaces();
    const label nf = ctx.nFaces(), nIntFv = ctx.nInternalFaces();
    std::vector<scalar> x = faceAlpha.values().toHost();
    const std::vector<scalar> phiFv = phi.values().toHost();
    std::vector<scalar> xp(static_cast<std::size_t>(pm.nFaces()), scalar(0)), pp(xp.size(), scalar(0));
    for (label i = 0; i < nf; ++i) {
        xp[static_cast<std::size_t>(pf[static_cast<std::size_t>(i)])] = x[static_cast<std::size_t>(i)];
        pp[static_cast<std::size_t>(pf[static_cast<std::size_t>(i)])] = phiFv[static_cast<std::size_t>(i)];
    }
    std::vector<scalar> cells = alpha.internalToHost();
    cells.resize(static_cast<std::size_t>(pm.nCells));
    const std::vector<scalar> points = plicPoints_->pointValues(alpha);
    plicCutter_->correct(cells, points, pp, foundationPlic_ == 1, xp);
    for (label i = 0; i < nf; ++i)
        x[static_cast<std::size_t>(i)] = xp[static_cast<std::size_t>(pf[static_cast<std::size_t>(i)])];
    // Patches that fix the value keep it.
    const std::vector<scalar> ab = alpha.boundaryToHost();
    for (label i = 0; i < alpha.nPatches(); ++i) {
        const fv::PatchField<scalar>& p = alpha.patchField(i);
        if (!p.fixesValue()) continue;
        for (label k = 0; k < p.size(); ++k)
            x[static_cast<std::size_t>(nIntFv + p.boundaryStart() + k)] =
                ab[static_cast<std::size_t>(p.boundaryStart() + k)];
    }
    faceAlpha.values().assign(x);
}

bool InterSolver::readsWrittenRho() const { return !io::foundationLibraries(); }

void InterSolver::readWrittenRho() {
    if (!rho_ || !readsWrittenRho() || !case_.hasField("rho", startTimeName_)) return;
    const auto r = makeVolField<scalar>(*ctx_, case_.readField("rho", startTimeName_));
    rho_->setInternal(r.internalToHost());
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void InterSolver::initFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();

    const std::string a1 = "alpha." + phase1_;
    log_ << "Reading field " << a1 << "\n\n";
    alpha1data_ = case_.readField(a1, startTimeName_);
    alpha1_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alpha1data_));
    alpha2_ = std::make_unique<fv::volScalarField>(calcField(ctx, "alpha." + phase2_));
    oneMinus(*alpha2_, *alpha1_);
    alphaOld_ = alpha1_->internal().clone();
    ctx_->registry().add(*alpha1_);

    // deltaN = 1e-8 / cbrt(average cell volume).
    {
        scalar s[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; }), static_cast<scalar>(nc)};
        parallel::sum(s, 2);
        deltaN_ = startValue("deltaN", scalar(1e-8) / std::cbrt(s[0] / s[1]));
    }

    rho_ = std::make_unique<fv::volScalarField>(calcField(ctx, "rho"));
    updateRho();
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();
    nu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "nu"));
    rhoNu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "(rho*nuEff)"));
    // fvOptions(rho, U): density-weighted sources; porosity takes the
    // mixture's dynamic viscosity rho*nu.
    mu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "(rho*nu)"));
    fvOptions_->setDensity(rho_.get(), mu_.get());
    K_ = std::make_unique<fv::volScalarField>(calcField(ctx, "interfaceProperties:K"));
    nHatf_ = std::make_unique<fv::surfaceScalarField>(ctx, "nHatf", scalar(0));
    correctMixture();
    // As interFoam, rho is formed after the interface properties, so on
    // contact-angle walls it sees the corrected alpha1 (and alpha2 from
    // before the correction).
    updateRho();
    readWrittenRho();
    rho0_ = rho_->internal().clone();

    // rhoPhi = interpolate(rho) phi.
    {
        auto rf = fv::fvc::interpolate(*rho_);
        rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
        scalar* o = rhoPhi_->values().data();
        const scalar* r = rf.values().data();
        const scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * ph[f] : scalar(0); });
    }
    // Conditions may name the mass flux (totalPressure with "phi rhoPhi").
    ctx_->registry().add(*rhoPhi_);
    ctx_->registry().setMassFlux(rhoPhi_->name());

    makeGh();

    // totalPressure on p_rgh (in Pa) uses the mixture density.
    if (pdata_.dimensions == dimensions(1, -1, -2)) {
        for (label i = 0; i < p_->nPatches(); ++i)
            if (auto* tp = dynamic_cast<fv::TotalPressurePatchField*>(&p_->patchField(i))) tp->useDensity();
    }

    // p = p_rgh + rho gh, with the reference level when p_rgh has none.
    // OpenFOAM 13's VoF solvers set no level at construction (p = p_rgh +
    // rho gh as read); the first pressure corrector sets it.
    pStatic_ = std::make_unique<fv::volScalarField>(calcField(ctx, "p"));
    updateStaticPressure(!io::foundationDialect());
    ctx_->registry().add(*pStatic_);

    // alphaPhi0.<phase1> (OpenFOAM 13/14 incompressibleVoF: alphaPhi.<phase1>,
    // the same flux): read on a restart, else phi interpolate(alpha1).
    // (Read under the v1912 name: restartFileName gives OpenFOAM 13/14's
    // alphaPhi.<phase1> and falls back to the alphaPhi0.<phase1> that earlier
    // Vela versions wrote in Foundation cases.)
    const std::string apName = alphaPhiName();
    const std::string apReadName = "alphaPhi0." + phase1_;
    if (case_.hasField(apReadName, startTimeName_)) {
        log_ << "Restarting alpha\n";
        restartAlphaPhi_ = true;
        alphaPhi10_ = std::make_unique<fv::surfaceScalarField>(
            makeSurfaceField(ctx, case_.readField(apReadName, startTimeName_)));
    } else {
        auto af = fv::fvc::interpolate(*alpha1_);
        alphaPhi10_ = std::make_unique<fv::surfaceScalarField>(ctx, apName, scalar(0));
        scalar* o = alphaPhi10_->values().data();
        const scalar* a = af.values().data();
        const scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * a[f] : scalar(0); });
    }
    // OpenFOAM registers the limited flux (alphaPhi0.<phase1>; OpenFOAM 13/14
    // alphaPhi.<phase1>), so function objects such as surfaceFieldValue can
    // sample it.
    alphaPhi10_->setName(apName);
    ctx_->registry().add(*alphaPhi10_);
    alphaPhiCorr0_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi1Corr0", scalar(0));

    readRhoUDdt0();
}

void InterSolver::readRhoUDdt0() {
    // Crank-Nicolson ddt0(rho,U) read on a restart: off-centred from the
    // first step, advanced in it.
    const fv::DdtScheme ddtRhoU = schemes_.ddt("ddt(rho,U)");
    if (ddtRhoU.kind == fv::DdtScheme::Kind::CrankNicolson && case_.hasField("ddt0(rho,U)", startTimeName_)) {
        std::vector<Vec3> c, b;
        readCellFieldValues<Vec3>(*ctx_, case_.readField("ddt0(rho,U)", startTimeName_), c, b);
        ddt0RhoU_.assign(c);
        rhoUCnSteps_ = 1;
        rhoUCnStart_ = -2;
        rhoUCnIndex_ = time_->startTimeIndex();
    }
}

std::string InterSolver::alphaPhiName() const { return (foundationVoF_ ? "alphaPhi." : "alphaPhi0.") + phase1_; }

const fv::volScalarField* InterSolver::findExtraScalarField(const std::string& name) const {
    if (pStatic_ && name == pStatic_->name()) return pStatic_.get();
    if (rho_ && name == "rho") return rho_.get();
    if (alpha1_ && name == alpha1_->name()) return alpha1_.get();
    if (alpha2_ && name == alpha2_->name()) return alpha2_.get();
    return nullptr;
}

void InterSolver::snapshotExtraData(std::vector<io::FieldData>& data) const {
    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    if (pd && !pd->getOrDefault<bool>("correctPhi", true) && !foundationTopoChanging())
        data.push_back(toFieldData(*nHatf_, dimensions(0, 2, 0)));
}

void InterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    phaseTransport13WriteData(data);
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
    io::FieldData ap = toFieldData(*alphaPhi10_, dimensions(0, 3, -1));
    ap.name = alphaPhiName();
    data.push_back(std::move(ap));
    // OpenFOAM 13/14 incompressibleVoF writes the mixture density
    // (incompressibleTwoPhaseVoFMixture's rho is AUTO_WRITE).
    if (foundationVoF_ && rho_) data.push_back(toFieldData(*rho_, dimensions(1, -3, 0), "calculated"));
    // initCorrectPhi.H: rAU is written (and read on a restart, or after a
    // refinement, mapped).
    if (motionRAU_) data.push_back(toFieldData(*motionRAU_, dimensions(-1, 3, 1), "calculated"));
    // Local time stepping: the reciprocal time step (createRDeltaT.H registers it AUTO_WRITE).
    if (lts_) data.push_back(toFieldData(*rDeltaTField_, dimensions(0, 0, -1)));
}

// ============================================================== mixture

void InterSolver::updateRho() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar r1 = rho1_, r2 = rho2_;
    scalar* ri = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a2b = alpha2_->boundary().data();
    if (acceptorPasses()) {
        // v2412 overset: alpha1*rho1, alpha2*rho2 and their sum are field
        // results, each interpolated at the acceptors (it shows where an
        // acceptor's donor is an acceptor at the free surface: rigidBodyHull).
        Array<scalar> t(nc);
        scalar* tp = t.data();
        parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = a1[i] * r1; });
        acceptorPass(ri);
        parallel_for(nc, VELA_LAMBDA(label i) { tp[i] = a2[i] * r2; });
        acceptorPass(tp);
        parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = ri[i] + tp[i]; });
        acceptorPass(ri);
    } else {
        parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = a1[i] * r1 + a2[i] * r2; });
    }
    parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = a1b[i] * r1 + a2b[i] * r2; });
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void InterSolver::correctMixture() {
    mixtureNu(ctx_->nCells(), alpha1_->internal().data(), rho1_, rho2_, nu1_, nu2_, nu_->internal().data());
    mixtureNu(ctx_->nBoundaryFaces(), alpha1_->boundary().data(), rho1_, rho2_, nu1_, nu2_, nu_->boundary().data());
    refreshLaminarNu();
    correctInterface();
}

void InterSolver::refreshLaminarNu() {
    // OpenFOAM's momentum transport reads the mixture's nu live; the
    // transport model's copy (its nuEff, read by the patch forces of a
    // moving body between outer correctors) follows every mixture update.
    if (turbulence_) turbulence_->correctViscosity();
}

void InterSolver::correctInterface() {
    // interfaceProperties::calculateK: face unit normal from the
    // interpolated cell gradient, nHatf = nHat . Sf, K = -div(nHatf).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    // Overset: OpenFOAM's "nHat" gradient field is never interpolated at the
    // acceptor cells (Vela names it grad(alpha), which the TVD limiter's
    // gradient shares and which is interpolated).
    const std::string gName = "grad(" + alpha1_->name() + ")";
    const bool holdGrad = overset_ && !overset_->suppressed(gName);
    if (holdGrad) overset_->suppress(gName);
    const auto gradAlpha = fv::fvc::grad(*alpha1_, schemes_.grad(nHatGradName_));
    if (holdGrad) overset_->unsuppress(gName);
    const auto gradAlphaf = fv::fvc::interpolate(gradAlpha);
    {
        const Vec3* gf = gradAlphaf.values().data();
        scalar* nh = nHatf_->values().data();
        const scalar dN = deltaN_;
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    nh[f] = 0;
                    return;
                }
                const Vec3 g = gf[f];
                const Vec3 n = g / (std::sqrt(dot(g, g)) + dN);
                nh[f] = dot(n, v.m.Sf[f]);
            });
        // correctContactAngle: on contact-angle walls the boundary normal is
        // turned so that it makes the angle theta0 with the wall normal
        // (Brackbill et al.'s wall adhesion), and the phase-fraction
        // gradient there follows from it.
        for (label pi = 0; pi < static_cast<label>(ctx.patches().size()); ++pi) {
            auto* ca = dynamic_cast<fv::AlphaContactAnglePatchField*>(&alpha1_->patchField(pi));
            if (!ca || ca->size() == 0) continue;
            const label start = ca->start();
            const scalar theta0 = ca->theta0(interfaceTime_ ? *interfaceTime_ : time_->value());
            // Dynamic angle: theta0 + (thetaA - thetaR) tanh(u/uTheta).
            const bool dynamic =
                ca->model() == fv::AlphaContactAnglePatchField::Model::dynamic && ca->uTheta() >= kSmall;
            const scalar uTheta = ca->uTheta(), dTheta = ca->thetaA() - ca->thetaR();
            const Vec3* Ui = U_->internal().data();
            const Vec3* Ub = U_->boundary().data();
            const label nInt = v.m.nInternalFaces;
            scalar* rg = ca->refGrad().data();
            parallel_for(
                ca->size(), VELA_LAMBDA(label i) {
                    const label f = start + i;
                    const Vec3 g = gf[f];
                    const scalar magG = std::sqrt(dot(g, g));
                    const Vec3 np = g / (magG + dN);
                    const Vec3 nf = v.m.Sf[f] / v.m.magSf[f];
                    scalar thetaDeg = theta0;
                    if (dynamic) {
                        // Velocity of the cell relative to the wall, along
                        // the wall, resolved along the wall-projected
                        // interface normal.
                        Vec3 uw = Ui[v.m.owner[f]] - Ub[f - nInt];
                        uw = uw - nf * dot(nf, uw);
                        Vec3 nw = np - nf * dot(nf, np);
                        nw = nw / (std::sqrt(dot(nw, nw)) + kSmall);
                        thetaDeg = theta0 + dTheta * std::tanh(dot(nw, uw) / uTheta);
                    }
                    const scalar theta = thetaDeg * scalar(M_PI / 180.0);
                    const scalar a12 = dot(np, nf);
                    const scalar b1 = std::cos(theta);
                    const scalar b2 = std::cos(std::acos(a12) - theta);
                    const scalar det = scalar(1) - a12 * a12;
                    const scalar a = (b1 - a12 * b2) / det;
                    const scalar b = (b2 - a12 * b1) / det;
                    Vec3 n = nf * a + np * b;
                    n = n / (std::sqrt(dot(n, n)) + dN);
                    nh[f] = dot(n, v.m.Sf[f]);
                    rg[i] = dot(nf, n) * magG;
                });
            ca->evaluate(alpha1_->internal().data(), alpha1_->boundary().data());
            if (io::foundationDialect() && alpha2_) {
                // OpenFOAM Foundation also sets alpha2 = 1 - alpha1 on the
                // wall (v1912 keeps alpha2's value from the alpha solve).
                scalar* a2b = alpha2_->boundary().data();
                const scalar* a1b = alpha1_->boundary().data();
                const label bs = ca->boundaryStart();
                parallel_for(ca->size(), VELA_LAMBDA(label i) { a2b[bs + i] = scalar(1) - a1b[bs + i]; });
            }
        }
    }
    const auto divN = fv::fvc::div(*nHatf_);
    {
        const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
        scalar* ki = K_->internal().data();
        scalar* kb = K_->boundary().data();
        const scalar* di = divN.internal().data();
        const scalar* db = divN.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { ki[i] = -di[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { kb[i] = -db[i]; });
        if (ctx.nGhosts() > 0) K_->updateGhosts();
    }
}

scalar InterSolver::phaseVolume() const {
    const fv::FvView v = ctx_->view();
    const scalar* a = alpha1_->internal().data();
    return parallel::sum(parallel_sum<scalar>(v.m.nCells, VELA_LAMBDA(label c) { return a[c] * v.m.V[c]; }));
}

void InterSolver::logPhaseFraction(bool maxMinusOne) {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* a = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    const scalar* act = v.boundaryActive;
    // Sums, max and -min over cells in one reduction, then max and -min
    // over (non-empty) boundary faces, as OpenFOAM's min(volField); the
    // same values as separate reductions.
    const scalar big = std::numeric_limits<scalar>::max();
    // alpha1.weightedAverage(mesh.Vsc()): sub-cycle volumes on a moving mesh.
    // With v2412 porosity: weighted by Vsc*porosity.
    const scalar* Vw = fv::mules::Vsc(*ctx_);
    const scalar* por = poreFraction_.size() > 0 ? poreFraction_.data() : nullptr;
    const SumsMaxes<2> cr = parallel_sum<SumsMaxes<2>>(
        nc, VELA_LAMBDA(label c) {
            SumsMaxes<2> e;
            const scalar w = por ? Vw[c] * por[c] : Vw[c];
            e.v[0] = a[c] * w;
            e.v[1] = w;
            e.v[2] = a[c];
            e.v[3] = -a[c];
            return e;
        });
    scalar s[2] = {cr.v[0], cr.v[1]};
    parallel::sum(s, 2);
    scalar mx = nc > 0 ? cr.v[2] : -big;
    scalar mn = nc > 0 ? -cr.v[3] : big;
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
    log_ << "Phase-1 volume fraction = " << num(s[0] / s[1]) << "  Min(" << alpha1_->name() << ") = " << num(mn)
         << "  Max(" << alpha1_->name() << (maxMinusOne ? ") - 1 = " : ") = ") << num(maxMinusOne ? mx - 1 : mx)
         << "\n";
}

// ============================================================== alpha

void InterSolver::updateAlphaSubCycles() {
    // OpenFOAM Foundation's twoPhaseSolver::alphaPredictor: ceil(f(alphaCoNum))
    // with the interface Courant number of the step's start (preSolve: the
    // fluxes and the time step of the previous step).
    if (!nAlphaSubCyclesFn_ || nAlphaSubCyclesIndex_ == time_->timeIndex()) return;
    nAlphaSubCyclesIndex_ = time_->timeIndex();
    double co0 = stepAlphaCo_;
    if (stepAlphaCoIndex_ != time_->timeIndex()) {
        scalar mean = 0, co = 0;
        alphaCourantNumber(mean, co);
        co0 = double(co) * time_->deltaT0() / time_->deltaT();
    }
    nAlphaSubCycles_ = std::max<label>(1, static_cast<label>(std::ceil(nAlphaSubCyclesFn_->value(co0))));
    if (nAlphaSubCycles_ > 1 && schemes_.ddt("ddt(alpha)").kind == fv::DdtScheme::Kind::CrankNicolson)
        throw std::runtime_error(case_.fvSolution().sourceName() + ": solvers/alpha." + phase1_ + ": " +
                                 std::to_string(nAlphaSubCycles_) +
                                 " sub-cycles this step: sub-cycling is not supported with the CrankNicolson "
                                 "ddt scheme");
}

void InterSolver::solveAlpha(bool finalIter) {
    updateAlphaSubCycles();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (nAlphaSubCycles_ > 1) {
        const fv::FvContext& ctx = *ctx_;
        const label nf = ctx.nFaces();
        fv::surfaceScalarField sum(ctx, "rhoPhiSum", scalar(0));
        // OpenFOAM 13/14 (twoPhaseSolver::alphaPredictor) keep the sub-cycles'
        // time-weighted mean as the step's alpha flux, which is what they
        // write and what the next step's Crank-Nicolson old flux is; the
        // OpenFOAM.com solvers keep the last sub-cycle's.
        const bool meanFlux = io::foundationDialect();
        const bool trackMean = trackAlphaPhiMean_ || meanFlux;
        if (trackMean) zeroedArray(alphaPhiMean_, nf);
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        // The interface corrections inside a sub-cycle see the sub-cycle's
        // time (time-varying contact angles), as OpenFOAM's subCycleTime:
        // the step's start plus the sub-steps so far.
        const double dtsd = time_->deltaT() / static_cast<double>(nAlphaSubCycles_);
        double ts = time_->value() - time_->deltaT();
        // Boundary conditions see the sub-cycle's time and time index too
        // (OpenFOAM's Time::subCycle: indices (index - 1) n + 1 .. n, then the
        // step's own index again), so time-dependent conditions (wave
        // models) update once per sub-cycle.
        fv::FieldRegistry& reg = ctx.registry();
        const long long n = nAlphaSubCycles_;
        for (label i = 0; i < nAlphaSubCycles_; ++i) {
            // Each sub-cycle starts from the previous one (subCycleField).
            if (i > 0) alphaOld_ = alpha1_->internal().clone();
            ts += dtsd;
            interfaceTime_ = ts;
            reg.setTime(ts);
            reg.setTimeStep(dtsd, time_->deltaT0() / static_cast<double>(n), (time_->timeIndex() - 1) * n + i + 1,
                            time_->timeName());
            {
                // fvMesh::Vsc()/Vsc0(): on a moving mesh the sub-cycle's
                // volumes lie between V0 and V.
                const double t0 = time_->value() - time_->deltaT();
                const fv::mules::SubCycleVolumes vsc(ctx, (ts - t0) / time_->deltaT(),
                                                     ((ts - dtsd) - t0) / time_->deltaT());
                alphaEqn(dts, finalIter);
            }
            const scalar w = dts / dt;
            if (trackMean) {
                scalar* m = alphaPhiMean_.data();
                const scalar* a = alphaPhi10_->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] += w * a[f]; });
            }
            scalar* s = sum.values().data();
            const scalar* r = rhoPhi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { s[f] += w * r[f]; });
        }
        interfaceTime_.reset();
        reg.setTime(time_->value());
        reg.setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        rhoPhi_->values() = std::move(sum.values());
        if (meanFlux) alphaPhi10_->values() = alphaPhiMean_.clone();
        // The step's old time is the value at its start again.
        alphaOld_ = alphaStepOld_.clone();
    } else {
        alphaEqn(dt, finalIter);
        if (trackAlphaPhiMean_) alphaPhiMean_ = alphaPhi10_->values().clone();
    }
    if (alphaPhi20_)
        updateAlphaPhi2(nAlphaSubCycles_ > 1 && trackAlphaPhiMean_ ? alphaPhiMean_.data()
                                                                   : alphaPhi10_->values().data());
    updateRho();
    profileMark("alpha equation");
}

void InterSolver::correctAlpha2() { oneMinus(*alpha2_, *alpha1_); }

void InterSolver::blendAlphaCorrection(scalar* ai, const scalar* a10) {
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label i) { ai[i] = scalar(0.5) * ai[i] + scalar(0.5) * a10[i]; });
}

void InterSolver::alphaEqn(scalar dt, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    const scalar rDt = scalar(1) / dt;
    fv::volScalarField& alpha1 = *alpha1_;
    // MPPICInterFoam transports alpha1 with the carrier flux alphaPhic.
    const fv::surfaceScalarField& phi = alphaFlux_ ? *alphaFlux_ : *phi_;
    const std::string aName = alpha1.name();
    // MPPICInterFoam: alphac is the density of MULES.
    const scalar* mRho = mulesRho_ ? mulesRho_->data() : nullptr;
    const scalar* mRho0 = mulesRho0_ ? mulesRho0_->data() : nullptr;

    // Interface compression coefficient phic = cAlpha |phi/|Sf|| (+ the
    // optional isotropic and shear parts), zero on boundary faces.
    fv::surfaceScalarField phic(ctx, "phic", scalar(0));
    if (!driftPhir_ && !noRelativeFlux_ && !foundationCompression_) {
        scalar* pc = phic.values().data();
        const scalar* ph = phi.values().data();
        const scalar cA = cAlpha_;
        parallel_for(
            nf, VELA_LAMBDA(label f) { pc[f] = f < v.m.nInternalFaces ? cA * absS(ph[f] / v.m.magSf[f]) : scalar(0); });
        if (!zeroBoundaryPhic_) {
            // Boundary faces keep cAlpha |phi/|Sf|| (inactive faces stay 0).
            parallel_for(
                nf - v.m.nInternalFaces, VELA_LAMBDA(label b) {
                    const label f = v.m.nInternalFaces + b;
                    if (v.active(f) != 0) pc[f] = cA * absS(ph[f] / v.m.magSf[f]);
                });
        }
        if (icAlpha_ > 0) {
            fv::volScalarField magU = calcField(ctx, "mag(U)");
            const Vec3* ui = U_->internal().data();
            const Vec3* ub = U_->boundary().data();
            scalar* mi = magU.internal().data();
            scalar* mb = magU.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { mi[c] = std::sqrt(dot(ui[c], ui[c])); });
            parallel_for(nb, VELA_LAMBDA(label b) { mb[b] = std::sqrt(dot(ub[b], ub[b])); });
            const auto mf = fv::fvc::interpolate(magU);
            const scalar* m = mf.values().data();
            const scalar ic = icAlpha_, cAic = cAlpha_ * icAlpha_;
            const label nIc = zeroBoundaryPhic_ ? v.m.nInternalFaces : nf;
            parallel_for(
                nIc, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) pc[f] = pc[f] * (scalar(1) - ic) + cAic * m[f];
                });
        }
        if (scAlpha_ > 0) {
            const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")"));
            gradU.updateGhosts();
            const Tensor* g = gradU.internal().data();
            const scalar sc = scAlpha_;
            parallel_for(
                v.m.nInternalFaces, VELA_LAMBDA(label f) {
                    const scalar w = v.m.weights[f];
                    const Tensor t = w * (g[v.m.owner[f]] - g[v.m.neighbour[f]]) + g[v.m.neighbour[f]];
                    // symm(t) & delta
                    const Vec3 d = v.delta(f);
                    const scalar sxy = scalar(0.5) * (t.xy + t.yx), sxz = scalar(0.5) * (t.xz + t.zx),
                                 syz = scalar(0.5) * (t.yz + t.zy);
                    const Vec3 r{d.x * t.xx + d.y * sxy + d.z * sxz, d.x * sxy + d.y * t.yy + d.z * syz,
                                 d.x * sxz + d.y * syz + d.z * t.zz};
                    pc[f] += sc * std::sqrt(dot(r, r));
                });
        }
    }

    // Crank-Nicolson: the transport uses the off-centred flux
    // phiCN = cnCoeff phi + (1 - cnCoeff) phi.oldTime() and the high-order
    // flux the off-centred alpha; the time derivative stays Euler.
    const scalar oc = alphaOcCoeff_, cnCoeff = scalar(1) / (scalar(1) + oc);
    std::unique_ptr<fv::surfaceScalarField> phiCNp;
    if (oc > 0 && meshDynamic() && !phiOldRequested_) phiOld_ = phi.values().clone();
    if (oc > 0) phiOldRequested_ = true;
    if (oc > 0) {
        phiCNp = std::make_unique<fv::surfaceScalarField>(ctx, "phiCN", scalar(0));
        scalar* o = phiCNp->values().data();
        const scalar* ph = phi.values().data();
        const scalar* p0 = phiOld_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = cnCoeff * ph[f] + (scalar(1) - cnCoeff) * p0[f]; });
    }
    const fv::surfaceScalarField& phiCN = phiCNp ? *phiCNp : phi;

    const std::string solveName = finalIter ? aName + "Final" : aName;
    alphaEqnStart(phiCN);
    // Phase-fraction sources (alphaSuSp.H), evaluated where OpenFOAM
    // includes them: before the predictor and in each corrector.
    Array<scalar> Sp, Su, divU;
    const bool phaseChangeForm = alphaSourceForm_ == AlphaSourceForm::phaseChange;
    // OpenFOAM 13 evaluates them once, before the predictor and correctors.
    bool srcOnce = false;
    if (foundationVoF_) srcOnce = alphaSources(phiCN, Sp, Su, divU);
    if (MULESCorr_) {
        const bool src = foundationVoF_ ? srcOnce : alphaSources(phiCN, Sp, Su, divU);
        // Implicit upwind predictor: ddt(alpha1) + div(phiCN, alpha1) =
        // Su + Sp(Sp + divU) alpha1.
        fv::DivScheme upwind;
        upwind.interp.kind = fv::Interp::upwind;
        fv::fvScalarMatrix eqn = fv::fvm::div(phiCN, alpha1, upwind);
        // MPPICInterFoam: - fvm::Sp(fvc::ddt(alphac) + fvc::div(phiCN), alpha1).
        Array<scalar> carrierSp;
        if (mRho) {
            const auto divPhi = fv::fvc::div(phiCN);
            carrierSp = Array<scalar>(nc);
            scalar* o = carrierSp.data();
            const scalar* dp = divPhi.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * (mRho[c] - mRho0[c]) + dp[c]; });
        }
        {
            const scalar* csp = mRho ? carrierSp.data() : nullptr;
            scalar* D = eqn.ldu().diag().data();
            scalar* S = eqn.source().data();
            const scalar* a0 = alphaOld_.data();
            const scalar* rdc = alphaRDeltaT();
            const scalar* sp = src ? Sp.data() : nullptr;
            const scalar* su = src ? Su.data() : nullptr;
            const scalar* du = src ? divU.data() : nullptr;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar r = rdc ? rdc[c] : rDt;
                    const scalar V = v.m.V[c];
                    D[c] += r * V;
                    S[c] += r * a0[c] * v.m.V0[c];  // V0 is V on a static mesh
                    if (csp) D[c] -= V * csp[c];
                    if (sp) {
                        D[c] -= (sp[c] + du[c]) * V;
                        S[c] += V * su[c];
                    }
                });
        }
        logSolve(eqn.solve(alphaPredictorSolver(solveName, nc)));
        logPhaseFraction();
        auto ud = eqn.flux();
        alphaPhi10_->values() = ud.values().clone();
        zeroInactive(*alphaPhi10_);
        if (alphaApplyPrevCorr_ && hasAlphaPhiCorr0_) {
            log_ << "Applying the previous iteration compression flux\n";
            log_ << "MULES: Correcting " << aName << "\n";
            fv::mules::correct(alpha1, rDt, *alphaPhi10_, *alphaPhiCorr0_, alphaMax_, 0, mulesControls_, alphaRDeltaT(),
                               nullptr, nullptr, mRho);
            scalar* ap = alphaPhi10_->values().data();
            const scalar* c0 = alphaPhiCorr0_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { ap[f] += c0[f]; });
        }
        // Cache the upwind flux (alphaApplyPrevCorr).
        if (alphaApplyPrevCorr_) {
            alphaPhiCorr0_->values() = std::move(ud.values());
            zeroInactive(*alphaPhiCorr0_);
        }
        // interPhaseChangeFoam leaves alpha2 at its start-of-equation value
        // until the first corrector (the compression flux uses it).
        if (!phaseChangeForm) correctAlpha2();
        correctMixture();
    }

    const fv::DivScheme alphaScheme = foundationCompression_ ? foundationAlphaScheme_ : schemes_.div("div(phi,alpha)");
    const fv::DivScheme alpharScheme =
        noRelativeFlux_ || foundationCompression_ ? fv::DivScheme{} : schemes_.div("div(phirb,alpha)");
    const fv::GradScheme gradA1 = schemes_.grad("grad(" + aName + ")");
    const fv::GradScheme gradA2 = schemes_.grad("grad(" + alpha2_->name() + ")");
    // interPhaseChangeFoam's alpha10 / alpha100 (alpha1 before this and
    // before the previous correction).
    Array<scalar> alpha10Prev;
    if (phaseChangeForm && MULESCorr_) alpha10Prev = alpha1.internal().clone();
    for (label aCorr = 0; aCorr < nAlphaCorr_; ++aCorr) {
        const bool src = foundationVoF_ ? srcOnce : alphaSources(phiCN, Sp, Su, divU);
        // phir = phic nHatf; alphaPhiUn = flux(phi, alpha1) +
        // flux(-flux(-phir, alpha2), alpha1). driftFluxFoam:
        // flux(phi, alpha1) + flux(phir, alpha1) with phir = flux(Udm).
        const bool relFlux = !noRelativeFlux_ && !foundationCompression_;
        fv::surfaceScalarField mphir(ctx, "-phir");
        if (!driftPhir_ && relFlux) {
            scalar* m = mphir.values().data();
            const scalar* pc = phic.values().data();
            const scalar* nh = nHatf_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = -(pc[f] * nh[f]); });
        }
        fv::surfaceScalarField mflux2(ctx, "-flux(-phir,alpha2)", scalar(0));
        if (driftPhir_) {
            mflux2.values() = driftPhir_->values().clone();
        } else if (relFlux) {
            const auto a2f = fv::fvc::interpolate(mphir, *alpha2_, alpharScheme.interp, gradA2);
            scalar* m = mflux2.values().data();
            const scalar* p = mphir.values().data();
            const scalar* a = a2f.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
        }
        std::optional<fv::surfaceScalarField> a1r;
        if (relFlux) a1r.emplace(fv::fvc::interpolate(mflux2, alpha1, alpharScheme.interp, gradA1));
        std::unique_ptr<fv::volScalarField> alphaCN;
        // OpenFOAM v1912's VoF alphaEqn (interFoam, overInterDyMFoam,
        // compressibleInterFoam, MPPICInterFoam) always convects the blend
        // cnCoeff*alpha1 + (1 - cnCoeff)*alpha1.oldTime(), also under Euler:
        // a temporary with calculated patches, whose limiter gradient takes
        // the scheme named after the expression (so the default, not
        // grad(alpha1)).
        // From v2112 the flux takes phi and alpha1 (VoF/alphaEqn.H).
        const bool v1912Blend = !io::esiSince(2112) && !io::foundationDialect() && !foundationCompression_ &&
                                (typeid(*this) == typeid(InterSolver) || typeid(*this) == typeid(OverInterSolver) ||
                                 dynamic_cast<const CompressibleInterSolver*>(this) != nullptr ||
                                 dynamic_cast<const MPPICInterSolver*>(this) != nullptr);
        if (oc > 0 || v1912Blend) {
            // cnCoeff alpha1 + (1 - cnCoeff) alpha1.oldTime()
            alphaCN = std::make_unique<fv::volScalarField>(calcField(ctx, "alphaCN"));
            const scalar w = cnCoeff;
            scalar* oi = alphaCN->internal().data();
            scalar* ob = alphaCN->boundary().data();
            const scalar* ai = alpha1.internal().data();
            const scalar* ab = alpha1.boundary().data();
            const scalar* a0 = alphaOld_.data();
            const scalar* a0b = alphaOldB_.data();
            if (oc > 0) {
                parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = w * ai[c] + (scalar(1) - w) * a0[c]; });
                parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = w * ab[b] + (scalar(1) - w) * a0b[b]; });
            } else {
                // 1*alpha1 + 0*alpha1.oldTime() is alpha1 itself.
                parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ai[c]; });
                parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b]; });
            }
            if (ctx.nGhosts() > 0) alphaCN->updateGhosts();
        }
        const fv::volScalarField& alphaI = alphaCN ? *alphaCN : alpha1;
        fv::surfaceScalarField alphaPhiUn(ctx, "alphaPhiUn");
        if (foundationCompression_) {
            // interfaceCompressionNew::interpolate: the scheme's face value
            // plus cAlpha sign(phi) a (1 - a) nHatf/|Sf| (a linear; zero on
            // non-coupled boundary faces), bounded to [0, 1], times phi.
            // incompressibleDriftFlux: the flux phiCN + phir.
            std::unique_ptr<fv::surfaceScalarField> phiT;
            if (foundationPhir_) {
                phiT = std::make_unique<fv::surfaceScalarField>(ctx, "phiT");
                scalar* o = phiT->values().data();
                const scalar* a = phiCN.values().data();
                const scalar* b = foundationPhir_->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = a[f] + b[f]; });
            }
            const fv::surfaceScalarField& phiA = phiT ? *phiT : phiCN;
            const auto sf = fv::fvc::interpolate(phiA, alphaI, foundationAlphaScheme_.interp, gradA1);
            const auto lf = fv::fvc::interpolate(alphaI);
            scalar* o = alphaPhiUn.values().data();
            const scalar* ph = phiA.values().data();
            const bool clamp = foundationClamp_;
            const scalar* af = sf.values().data();
            const scalar* al = lf.values().data();
            const scalar* nh = nHatf_->values().data();
            const scalar cA = cAlpha_;
            const int plic = foundationPlic_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    scalar x = af[f];
                    if (f < v.m.nInternalFaces) {
                        const scalar a = al[f];
                        const scalar sgn = ph[f] >= 0 ? scalar(1) : scalar(-1);
                        x += cA * sgn * a * (scalar(1) - a) * nh[f] / v.m.magSf[f];
                    }
                    // MPLIC's upwind base values are not bounded.
                    if ((clamp || plic != 0) && plic != 1) x = x < 0 ? scalar(0) : (x > 1 ? scalar(1) : x);
                    o[f] = plic != 0 ? x : ph[f] * x;
                });
            if (foundationPlic_ != 0) {
                plicCorrect(alphaI, phiCN, alphaPhiUn);
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * o[f] : scalar(0); });
            }
        } else {
            // OpenFOAM v2412's VoF alphaEqn (interFoam, compressibleInterFoam,
            // ...) takes this flux with phi and alpha1 also under
            // CrankNicolson (v1912: phiCN and the blended alpha); only
            // MPPICInterFoam keeps the blend.
            // (from v2112's VoF/alphaEqn.H)
            const bool cnBlend = !(io::esiSince(2112) && dynamic_cast<const MPPICInterSolver*>(this) == nullptr);
            const fv::surfaceScalarField& phiU = cnBlend ? phiCN : phi;
            fv::GradScheme gradBlend = gradA1;
            if (v1912Blend) {
                // Foam::name(scalar): six significant digits.
                const auto nm = [](scalar x) {
                    std::ostringstream os;
                    os << x;
                    return os.str();
                };
                const std::string a = alpha1.name();
                gradBlend = schemes_.grad("grad(((" + nm(cnCoeff) + "*" + a + ")+(" + nm(scalar(1) - cnCoeff) + "*" +
                                          a + "_0)))");
            }
            const auto a1f = fv::fvc::interpolate(phiU, cnBlend ? alphaI : alpha1, alphaScheme.interp,
                                                  v1912Blend ? gradBlend : gradA1);
            scalar* o = alphaPhiUn.values().data();
            const scalar* ph = phiU.values().data();
            const scalar* af = a1f.values().data();
            const scalar* m2 = mflux2.values().data();
            const scalar* ar = a1r ? a1r->values().data() : nullptr;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    o[f] = v.active(f) != 0 ? ph[f] * af[f] + (ar ? m2[f] * ar[f] : scalar(0)) : scalar(0);
                });
        }
        // OpenFOAM keeps this flux in interFoam's alphaPhiUn from v2112 (the
        // phase form of scalarTransport convects with it; up to v2106 the
        // registered alphaPhiUn stays zero).
        if (typeid(*this) == typeid(InterSolver) && io::esiSince(2112)) {
            if (!alphaPhiUnV2412_) alphaPhiUnV2412_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhiUn");
            alphaPhiUnV2412_->values() = alphaPhiUn.values().clone();
        }

        if (MULESCorr_) {
            fv::surfaceScalarField corr(ctx, "alphaPhiCorr");
            {
                scalar* c = corr.values().data();
                const scalar* un = alphaPhiUn.values().data();
                const scalar* a0 = alphaPhi10_->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { c[f] = un[f] - a0[f]; });
            }
            Array<scalar> alpha10 = alpha1.internal().clone();
            Array<scalar> alpha10B = alpha1.boundary().clone();
            log_ << "MULES: Correcting " << aName << "\n";
            if (src && foundationCompression_) {
                // OpenFOAM Foundation: MULES::correct with Sp + divU, no Su.
                Array<scalar> SpC(nc);
                scalar* o = SpC.data();
                const scalar* sp = Sp.data();
                const scalar* du = divU.data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = sp[c] + du[c]; });
                fv::mules::correct(alpha1, rDt, alphaPhiUn, corr, alphaMax_, 0, mulesControls_, alphaRDeltaT(),
                                   SpC.data(), nullptr);
            } else if (src) {
                // Su = -Sp alpha1 (alpha1 before the correction); with phase
                // change divU (alpha10 - alpha100) - Sp alpha10.
                Array<scalar> SuC(nc);
                scalar* o = SuC.data();
                const scalar* sp = Sp.data();
                const scalar* ai = alpha1.internal().data();
                if (phaseChangeForm && acceptorPasses()) {
                    // v2412 overset: alpha10 - alpha100, divU*(...),
                    // vDotvmcAlphal*alpha10 and the difference are field
                    // results (one acceptor pass each).
                    const scalar* du = divU.data();
                    const scalar* a100 = alpha10Prev.data();
                    Array<scalar> w(nc);
                    scalar* wp = w.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = ai[c] - a100[c]; });
                    acceptorPass(o);
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = du[c] * o[c]; });
                    acceptorPass(o);
                    parallel_for(nc, VELA_LAMBDA(label c) { wp[c] = sp[c] * ai[c]; });
                    acceptorPass(wp);
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] - wp[c]; });
                    acceptorPass(o);
                    alpha10Prev = alpha1.internal().clone();
                } else if (phaseChangeForm) {
                    const scalar* du = divU.data();
                    const scalar* a100 = alpha10Prev.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = du[c] * (ai[c] - a100[c]) - sp[c] * ai[c]; });
                    alpha10Prev = alpha1.internal().clone();
                } else {
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -sp[c] * ai[c]; });
                }
                // interPhaseChangeFoam passes the accumulated alpha flux as
                // the limiter's phi (outflow test on boundary faces); the VoF
                // solvers pass the unlimited high-order flux.
                fv::mules::correct(alpha1, rDt, phaseChangeForm ? *alphaPhi10_ : alphaPhiUn, corr, alphaMax_, 0,
                                   mulesControls_, alphaRDeltaT(), Sp.data(), SuC.data(), mRho);
            } else {
                fv::mules::correct(alpha1, rDt, alphaPhiUn, corr, alphaMax_, 0, mulesControls_, alphaRDeltaT(), nullptr,
                                   nullptr, mRho);
            }
            scalar* ap = alphaPhi10_->values().data();
            const scalar* c = corr.values().data();
            if (aCorr == 0) {
                parallel_for(nf, VELA_LAMBDA(label f) { ap[f] += c[f]; });
            } else {
                // Under-relax the correction for all but the first corrector.
                scalar* ab = alpha1.boundary().data();
                const scalar* a10b = alpha10B.data();
                blendAlphaCorrection(alpha1.internal().data(), alpha10.data());
                // GeometricField assignment: v1912's mixedFvPatchField (and
                // the conditions derived from it, e.g. variableHeightFlowRate)
                // ignores it and keeps its last evaluated values;
                // inletOutlet and the other patch types take the blend.
                for (label pi = 0; pi < alpha1.nPatches(); ++pi) {
                    const fv::PatchField<scalar>& pf = alpha1.patchField(pi);
                    const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf);
                    if (pf.size() == 0 || (mp && mp->kind() == fv::MixedPatchField<scalar>::Kind::mixed)) continue;
                    const label b0 = pf.boundaryStart();
                    parallel_for(
                        pf.size(),
                        VELA_LAMBDA(label k) { ab[b0 + k] = scalar(0.5) * ab[b0 + k] + scalar(0.5) * a10b[b0 + k]; });
                }
                if (ctx.nGhosts() > 0) alpha1.updateGhosts();
                parallel_for(nf, VELA_LAMBDA(label f) { ap[f] += scalar(0.5) * c[f]; });
            }
        } else {
            alphaPhi10_->values() = std::move(alphaPhiUn.values());
            log_ << "MULES: Solving for " << aName << "\n";
            if (src) {
                // Su + divU min(alpha1, 1).
                Array<scalar> SuE(nc);
                scalar* o = SuE.data();
                const scalar* su = Su.data();
                const scalar* du = divU.data();
                const scalar* ai = alpha1.internal().data();
                if (phaseChangeForm) {
                    // divU alpha1 + Su.
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = du[c] * ai[c] + su[c]; });
                } else {
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = su[c] + du[c] * minS(ai[c], scalar(1)); });
                }
                fv::mules::explicitSolve(alpha1, alphaOld_, rDt, phiCN, *alphaPhi10_, alphaMax_, 0, mulesControls_,
                                         alphaRDeltaT(), Sp.data(), SuE.data(), mRho, mRho0);
            } else {
                fv::mules::explicitSolve(alpha1, alphaOld_, rDt, phiCN, *alphaPhi10_, alphaMax_, 0, mulesControls_,
                                         alphaRDeltaT(), nullptr, nullptr, mRho, mRho0);
            }
        }
        correctAlpha2();
        correctMixture();
    }

    if (alphaApplyPrevCorr_ && MULESCorr_) {
        scalar* c0 = alphaPhiCorr0_->values().data();
        const scalar* ap = alphaPhi10_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { c0[f] = ap[f] - c0[f]; });
        hasAlphaPhiCorr0_ = true;
    } else {
        hasAlphaPhiCorr0_ = false;
    }

    // Euler momentum: rhoPhi = alphaPhi10 (rho1 - rho2) + phiCN rho2.
    // Otherwise the alpha flux is turned into its end-of-step value,
    // alphaPhi10 = (alphaPhi10 - (1 - cnCoeff) alphaPhi10.old)/cnCoeff,
    // and rhoPhi uses phi. The old level is first created as a copy of the
    // current flux (OpenFOAM's oldTime()), so that first conversion leaves it
    // unchanged.
    const bool eulerMomentum = schemes_.ddt("ddt(rho,U)").kind == fv::DdtScheme::Kind::Euler;
    if (!eulerMomentum && oc > 0) {
        if (!hasAlphaPhi10Old_) {
            alphaPhi10Old_ = alphaPhi10_->values().clone();
            hasAlphaPhi10Old_ = true;
        }
        scalar* ap = alphaPhi10_->values().data();
        const scalar* a0 = alphaPhi10Old_.data();
        const scalar w = scalar(1) - cnCoeff, rc = scalar(1) / cnCoeff;
        parallel_for(nf, VELA_LAMBDA(label f) { ap[f] = (ap[f] - w * a0[f]) * rc; });
    }
    // OpenFOAM 13 incompressibleVoF: rhoPhi = alphaPhi1 rho1 + alphaPhi2 rho2
    // with alphaPhi2 = phi - alphaPhi1, the end-of-step flux phi whatever
    // ddt(rho,U) is.
    if (foundationVoF_) {
        const fv::FvView v = ctx.view();
        scalar* o = rhoPhi_->values().data();
        const scalar* ap = alphaPhi10_->values().data();
        const scalar* ph = phi.values().data();
        const scalar r1 = rho1_, r2 = rho2_;
        parallel_for(
            nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ap[f] * r1 + (ph[f] - ap[f]) * r2 : scalar(0); });
    } else {
        rhoPhiFromAlphaFlux(eulerMomentum ? phiCN : phi);
    }
    logPhaseFraction();
}

const fv::surfaceScalarField* InterSolver::findExtraSurfaceField(const std::string& name) const {
    if (name == "rhoPhi") return rhoPhi_.get();
    if (name == "alphaPhiUn") return alphaPhiUnV2412_.get();
    if (io::foundationDialect() && alphaPhi10_ && name == "alphaPhi." + phase1_) return alphaPhi10_.get();
    if (io::foundationDialect() && alphaPhi10_ && name == "alphaPhi." + phase2_) {
        if (!alphaPhi20_) {
            alphaPhi20_ = std::make_unique<fv::surfaceScalarField>(*ctx_, name, scalar(0));
            updateAlphaPhi2(alphaPhi10_->values().data());
        }
        return alphaPhi20_.get();
    }
    return nullptr;
}

void InterSolver::updateAlphaPhi2(const scalar* a) const {
    scalar* o = alphaPhi20_->values().data();
    const scalar* ph = phi_->values().data();
    parallel_for(alphaPhi20_->values().size(), VELA_LAMBDA(label f) { o[f] = ph[f] - a[f]; });
}

bool InterSolver::alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                               Array<scalar>& divU) {
    if (vofCavitation_.model >= 0) {
        // OpenFOAM 13 incompressibleVoF::alphaSuSp (the cavitation model).
        vofCavitationAlphaSuSp(Su, Sp);
    } else {
        // OpenFOAM 13 incompressibleVoF::alphaSuSp: the sources of alpha1
        // and alpha2's equations, divergent() when any fvModel adds one.
        if (!foundationVoF_ || !fvOptions_) return false;
        const label nc = ctx_->nCells();
        bool any = false;
        for (const auto& o : fvOptions_->options()) {
            auto* ps = dynamic_cast<fv::VoFPhaseSource*>(o.get());
            if (!ps) continue;
            const bool one = ps->phaseFraction() == alpha1_->name();
            if (!one && ps->phaseFraction() != alpha2_->name()) continue;
            if (!any) {
                fillArray(Sp, nc, scalar(0));
                fillArray(Su, nc, scalar(0));
                any = true;
            }
            Array<scalar> su, sp;
            ps->phaseSuSp(su, sp);
            scalar* oSu = Su.data();
            scalar* oSp = Sp.data();
            const scalar* a1 = alpha1_->internal().data();
            const scalar* a2 = alpha2_->internal().data();
            const scalar* isu = su.data();
            const scalar* isp = sp.data();
            if (one) {
                // Su += alpha2 Su1, Sp += alpha2 Sp1
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        oSu[c] += a2[c] * isu[c];
                        oSp[c] += a2[c] * isp[c];
                    });
            } else {
                // Su -= alpha1 (Su2 + Sp2), Sp += alpha1 Sp2
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        oSu[c] -= a1[c] * (isu[c] + isp[c]);
                        oSp[c] += a1[c] * isp[c];
                    });
            }
        }
        if (!any) return false;
    }
    if (meshMoving()) {
        // divU = fvc::div(phiCN + mesh.phi()), the mesh flux itself (not
        // fvc::meshPhi's Crank-Nicolson average).
        fv::surfaceScalarField absPhi(*ctx_, "phiCN+meshPhi");
        absPhi.values() = phiCN.values().clone();
        {
            scalar* a = absPhi.values().data();
            const scalar* m = meshPhi_.data();
            parallel_for(absPhi.values().size(), VELA_LAMBDA(label f) { a[f] += m[f]; });
        }
        divU = fv::fvc::div(absPhi).internal().clone();
    } else {
        divU = fv::fvc::div(phiCN).internal().clone();
    }
    return true;
}

void InterSolver::correctVoFSources() {
    if (!foundationVoF_ || !fvOptions_) return;
    for (const auto& o : fvOptions_->options())
        if (auto* ps = dynamic_cast<fv::VoFPhaseSource*>(o.get())) ps->correctVoF();
}

Array<scalar> InterSolver::waveContinuity() {
    // fvc::ddt(rho) (Euler or Crank-Nicolson, scheme ddt(rho)) +
    // fvc::div(rhoPhi).
    const label nc = ctx_->nCells();
    Array<scalar> out = fv::fvc::div(*rhoPhi_).internal().clone();
    scalar* o = out.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const fv::DdtScheme ds = schemes_.ddt("ddt(rho)");
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    if (ds.kind == fv::DdtScheme::Kind::CrankNicolson) {
        const long long ti = time_->timeIndex();
        const scalar psi = ds.psi;
        if (rhoCnStart_ < 0) {
            fillArray(ddt0Rho_, nc, scalar(0));
            rhoCnStart_ = rhoCnIndex_ = ti;
        }
        const bool moving = meshMoving();
        if (moving) mesh_->requestV00();
        const fv::FvView v = ctx_->view();
        const scalar* V = v.m.V;
        const scalar* V0 = v.m.V0;
        const scalar* V00 = moving ? mesh_->view().V00cn : nullptr;
        const scalar dt0 = static_cast<scalar>(time_->deltaT0());
        if (ti != rhoCnIndex_ && dt0 > 0) {
            rhoCnIndex_ = ti;
            const scalar c0 = (ti > rhoCnStart_ + 1 ? 1 + psi : scalar(1)) / dt0;
            scalar* d = ddt0Rho_.data();
            const scalar* r00 = rho00_.size() >= nc ? rho00_.data() : r0;  // (+ ghost cells when coupled)
            if (moving) {
                // (c0 (V0 rho0 - V00 rho00) - V00 psi ddt0)/V0
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        d[c] = (c0 * (V0[c] * r0[c] - V00[c] * r00[c]) - V00[c] * (psi * d[c])) / V0[c];
                    });
            } else {
                parallel_for(nc, VELA_LAMBDA(label c) { d[c] = c0 * (r0[c] - r00[c]) - psi * d[c]; });
            }
        }
        const scalar c = (ti > rhoCnStart_ ? 1 + psi : scalar(1)) * rDt;
        const scalar* d = ddt0Rho_.data();
        if (moving) {
            // (c (V rho - V0 rho0) - V0 psi ddt0)/V
            parallel_for(
                nc,
                VELA_LAMBDA(label i) { o[i] += (c * (V[i] * r[i] - V0[i] * r0[i]) - V0[i] * (psi * d[i])) / V[i]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { o[i] += c * (r[i] - r0[i]) - psi * d[i]; });
        }
    } else if (ds.kind == fv::DdtScheme::Kind::Euler) {
        const scalar* rdc = lts_ ? rDeltaT_.data() : nullptr;
        if (meshMoving()) {
            // (V rho - V0 rho0)/(V dt)
            const fv::FvView v = ctx_->view();
            const scalar* V = v.m.V;
            const scalar* V0 = v.m.V0;
            parallel_for(nc, VELA_LAMBDA(label i) { o[i] += rDt * (r[i] - r0[i] * V0[i] / V[i]); });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { o[i] += (rdc ? rdc[i] : rDt) * (r[i] - r0[i]); });
        }
    } else {
        io::refuse("ddtSchemes", "ddt(rho) for waveForcing: only Euler and CrankNicolson are supported");
    }
    return out;
}

void InterSolver::rhoPhiFromAlphaFlux(const fv::surfaceScalarField& phiRho) {
    const fv::FvView v = ctx_->view();
    scalar* o = rhoPhi_->values().data();
    const scalar* ap = alphaPhi10_->values().data();
    const scalar* ph = phiRho.values().data();
    const scalar dr = rho1_ - rho2_, r2 = rho2_;
    parallel_for(
        ctx_->nFaces(), VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ap[f] * dr + ph[f] * r2 : scalar(0); });
}

// ============================================================== momentum

fv::surfaceScalarField InterSolver::pRghFaceForce() const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    // interpolate(sigma K) snGrad(alpha1)
    fv::volScalarField sigmaK = calcField(ctx, "sigmaK");
    {
        const scalar s = sigma_;
        scalar* oi = sigmaK.internal().data();
        scalar* ob = sigmaK.boundary().data();
        const scalar* ki = K_->internal().data();
        const scalar* kb = K_->boundary().data();
        if (sigmaLiquidPhase_.empty()) {
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = s * ki[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = s * kb[i]; });
        } else {
            Array<scalar> sc, sb;
            sigmaValues(sc, sb);
            const scalar* si = sc.data();
            const scalar* sbv = sb.data();
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = si[i] * ki[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = sbv[i] * kb[i]; });
        }
    }
    // v2412 overset: sigma*K is a field result, interpolated at the acceptors.
    if (overset_ && io::esiSince(2212) && !overset_->solving()) overset_->interpolateResult(sigmaK.internal().data());
    const auto sigmaKf = fv::fvc::interpolate(sigmaK);
    const std::string aName = alpha1_->name();
    const auto snA =
        fv::fvc::snGrad(*alpha1_, schemes_.snGrad("snGrad(" + aName + ")"), schemes_.grad("grad(" + aName + ")"));
    const std::unique_ptr<fv::volScalarField> dens = faceForceDensity();
    const fv::volScalarField& rhoF = dens ? *dens : *rho_;
    const auto snR = fv::fvc::snGrad(rhoF, schemes_.snGrad("snGrad(" + rhoF.name() + ")"),
                                     schemes_.grad("grad(" + rhoF.name() + ")"));
    fv::surfaceScalarField out(ctx, "faceForce");
    scalar* o = out.values().data();
    const scalar* sk = sigmaKf.values().data();
    const scalar* sa = snA.values().data();
    const scalar* sr = snR.values().data();
    const scalar* gf = ghf_->values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? sk[f] * sa[f] - gf[f] * sr[f] : scalar(0); });
    return out;
}

bool InterSolver::crankNicolsonOnMovingMesh() const {
    return typeid(*this) == typeid(InterSolver) || typeid(*this) == typeid(InterIsoSolver) ||
           typeid(*this) == typeid(MultiphaseInterSolver);
}

std::unique_ptr<fv::fvVectorMatrix> InterSolver::assembleUEqn(bool finalIter) {
    fv::volVectorField& U = *U_;
    // OpenFOAM 13 incompressibleVoF keeps no old level of rho until the
    // momentum equation asks for one: on the run's first time step the old
    // rho is the rho of the first momentum equation (ddt(rho) = 0 there),
    // kept by the later outer correctors of that step. Its own old level,
    // made the same way, is the same field (ddt0(rho,U) on a restart).
    if (lazyRho0_ && (lazyRho0AtFirstUEqn_ || time_->timeIndex() == startTimeIndex_ + 1)) {
        rho0_ = rho_->internal().clone();
        rho00_ = rho0_.clone();
        lazyRho0_ = lazyRho0AtFirstUEqn_ = false;
    }
    lazyRho0Pending() = lazyRho0_ && time_->timeIndex() <= startTimeIndex_ + 1;
    // VoFCavitation's momentum source fvm::Sp(fvc::ddt(rho) + fvc::div(rhoPhi), U).
    if (vofCavitation_.model >= 0) vofCavitationContinuity();
    refreshMovingWallsCN(false);  // the fvMatrix constructor updates U's coefficients
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    // rho*nuEff with nuEff = nut + the mixture's current nu (laminar:
    // no nut).
    {
        scalar* oi = rhoNu_->internal().data();
        scalar* ob = rhoNu_->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ni = nu_->internal().data();
        const scalar* nbv = nu_->boundary().data();
        const fv::volScalarField* nut = turbulence_->findField("nut");
        const scalar* ti = nut ? nut->internal().data() : nullptr;
        const scalar* tb = nut ? nut->boundary().data() : nullptr;
        // v2412 laminar generalizedNewtonian: nuEff is the model's nu
        // (viscosityModel of the mixture nu and the strain rate).
        if (const fv::volScalarField* gn = turbulence_->findField("generalizedNewtonian:nu")) {
            const scalar* gi = gn->internal().data();
            const scalar* gb = gn->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = ri[i] * gi[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * gb[i]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = ri[i] * (ni[i] + (ti ? ti[i] : scalar(0))); });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * (nbv[i] + (tb ? tb[i] : scalar(0))); });
        }
        if (ctx.nGhosts() > 0) rhoNu_->updateGhosts();
        if (!fvOptions_->empty()) {
            scalar* mi = mu_->internal().data();
            scalar* mb = mu_->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label i) { mi[i] = ri[i] * ni[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = rb[i] * nbv[i]; });
            if (ctx.nGhosts() > 0) mu_->updateGhosts();
        }
    }
    if (!mrf_->empty() && mrfUse_ == MRFUse::full) mrf_->correctBoundaryVelocity(U);
    const fv::DivScheme ds = schemes_.div("div(rhoPhi," + U.name() + ")");
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    std::unique_ptr<fv::fvVectorMatrix> M;
    {
        const fv::fvc::GradReuse reuse({&U});
        M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*rhoPhi_, U, ds, dg));
        // fvm::ddt(rho, U), Euler, localEuler or Crank-Nicolson:
        //   D = coef (rho U - rho0 U0)/dt - offCentre ddt0(rho,U),
        // with ddt0(rho,U) = coef0 (rho0 U0 - rho00 U00)/dt0 - offCentre ddt0.
        const fv::DdtScheme ddtRhoU = schemes_.ddt("ddt(rho,U)");
        if (ddtRhoU.kind == fv::DdtScheme::Kind::CrankNicolson) {
            // V00 exists from the first call on a moving mesh (a copy of V0).
            if (mesh_->moving()) mesh_->requestV00();
            // DDt0Field: created zero in its first step, then advanced at
            // every assembly (every outer corrector) of a later step:
            //   ddt0 = coef0 (rho0 U0 - rho00 U00)/dt0 - offCentre ddt0.
            const long long ti = time_->timeIndex();
            const scalar psi = ddtRhoU.psi;
            if (rhoUCnSteps_ == 0) {
                zeroedArray(ddt0RhoU_, nc);
                rhoUCnStart_ = rhoUCnIndex_ = ti;
                rhoUCnSteps_ = 1;
            }
            const scalar dt0 = static_cast<scalar>(time_->deltaT0());
            if (ti != rhoUCnIndex_ && dt0 > 0) {
                // OpenFOAM 13 and v2412: once per step (the assignment, or
                // v2412's evaluate(), updates ddt0's time index); v1912: at
                // every assembly.
                if (io::foundationDialect() || io::esiSince(2012)) rhoUCnIndex_ = ti;
                const scalar c = (ti > rhoUCnStart_ + 1 ? 1 + psi : scalar(1)) / dt0, k = psi;
                Vec3* d = ddt0RhoU_.data();
                const scalar* r0 = rho0_.data();
                // OpenFOAM 13/14 VoF: the mixture density has no stored old
                // level on a restart (rho_0 is not read): its old and old-old
                // levels are made in the first step, both the density the
                // alpha solve left.
                const bool lazyRho = io::foundationDialect() && ti == time_->startTimeIndex() + 1 && ti >= 2;
                const scalar* r00 =
                    !lazyRho && rho00_.size() >= nc ? rho00_.data() : r0;  // (+ ghost cells when coupled)
                const Vec3* u0 = U.oldTime().data();
                const Vec3* u00 = U.nOldTimes() >= 2 ? U.oldOldTime().data() : u0;
                if (meshMoving()) {
                    // (V0 rho0 U0 - V00 rho00 U00) and the old ddt0 in V00.
                    const scalar* V0 = v.m.V0;
                    const scalar* V00 = mesh_->view().V00cn;
                    parallel_for(
                        nc, VELA_LAMBDA(label c_) {
                            d[c_] =
                                (c * (V0[c_] * r0[c_] * u0[c_] - V00[c_] * r00[c_] * u00[c_]) - V00[c_] * (k * d[c_])) /
                                V0[c_];
                        });
                } else {
                    parallel_for(
                        nc, VELA_LAMBDA(label c_) { d[c_] = c * (r0[c_] * u0[c_] - r00[c_] * u00[c_]) - k * d[c_]; });
                }
            }
            rhoUCoef_ = ti > rhoUCnStart_ ? 1 + psi : scalar(1);
            rhoUOffCentre_ = psi;
            const scalar c = rhoUCoef_ / static_cast<scalar>(time_->deltaT()), k = rhoUOffCentre_;
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.data();
            const Vec3* u0 = U.oldTime().data();
            const Vec3* d0 = ddt0RhoU_.data();
            scalar* D = M->ldu().diag().data();
            Vec3* S = M->source().data();
            parallel_for(
                nc, VELA_LAMBDA(label c_) {
                    const scalar V = v.m.V[c_];
                    D[c_] += c * r[c_] * V;
                    S[c_] += (c * r0[c_] * u0[c_] + k * d0[c_]) * v.m.V0[c_];  // V0 is V on a static mesh
                });
        } else {
            const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
            const scalar* rdc = lts_ ? rDeltaT_.data() : nullptr;
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.data();
            const Vec3* u0 = U.oldTime().data();
            const scalar* msp = momentumSp_ ? momentumSp_->data() : nullptr;
            scalar* D = M->ldu().diag().data();
            Vec3* S = M->source().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar rd = rdc ? rdc[c] : rDt;
                    D[c] += rd * r[c] * V;
                    S[c] += rd * r0[c] * u0[c] * v.m.V0[c];  // V0 is V on a static mesh
                    // - fvm::Sp(contErr, U)
                    if (msp) D[c] -= msp[c] * V;
                });
        }
        // + MRF.DDt(rho, U)
        if (!mrf_->empty()) mrf_->addCoriolis(*rho_, *M);
        addMomentumTerms(*M);
        // divDevRhoReff: - div((rho nuEff) dev2(T(grad(U)))) - laplacian(rho nuEff, U).
        const auto gradUp = fv::fvc::gradShared(U, gs);
        const fv::volTensorField& gradU = *gradUp;
        if (!addPhaseStresses(*M, gradU)) {
            // OpenFOAM 13 (linearViscousStress) interpolates rho*nuEff and
            // dev2(T(grad(U))) separately; v1912 interpolates their product.
            // Checked against OpenFOAM 13 for compressibleVoF and
            // incompressibleVoF.
            const bool split = foundationVoF_ || io::foundationCompressibleForms();
            fv::volTensorField tau(ctx, "((rho*nuEff)*dev2(T(grad(U))))", Tensor{}, "calculated");
            {
                const scalar* mi = rhoNu_->internal().data();
                const scalar* mb = rhoNu_->boundary().data();
                const Tensor* gi = gradU.internal().data();
                const Tensor* gb = gradU.boundary().data();
                Tensor* ti = tau.internal().data();
                Tensor* tb = tau.boundary().data();
                parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = muDev2T(split ? scalar(1) : mi[c], gi[c]); });
                parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = muDev2T(split ? scalar(1) : mb[b], gb[b]); });
                if (ctx.nGhosts() > 0) tau.updateGhosts();
            }
            auto divTau = split ? fv::fvc::div(*rhoNu_, tau) : fv::fvc::div(tau);
            fv::fvVectorMatrix L =
                -fv::fvm::laplacian(*rhoNu_, U, schemes_.viscousLaplacian("(rho*nuEff)", U.name()), gs);
            L.addSource(divTau.internal(), 1);
            *M += L;
        }
    }
    fvOptions_->addSup(*M);  // == fvOptions(rho, U)
    finishMomentumEquation(*M);
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), finalIter);
    if (alpha > 0) M->relax(static_cast<scalar>(alpha));
    fvOptions_->constrain(*M);
    return M;
}

// ============================================================== pressure

void InterSolver::correctPhiInitial(bool logContinuity) {
    // CorrectPhi(U, phi, p_rgh, rAUf, divU = 0): pcorr is fixed (zero)
    // where p_rgh fixes the value and zero-gradient elsewhere.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField pcorr(ctx, "pcorr", scalar(0), "zeroGradient");
    for (label i = 0; i < p_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = p_->patchField(i);
        if (pf.isEmpty() || pf.coupled() || !pf.fixesValue()) continue;
        fv::PatchFieldSpec<scalar> spec;
        spec.type = "fixedValue";
        spec.fieldName = "pcorr";
        spec.value.assign(static_cast<std::size_t>(pf.size()), scalar(0));
        pcorr.setPatchField(i, fv::makePatchField<scalar>(ctx, i, spec));
    }
    pcorr.correctBoundaryConditions();
    if (pcorr.needReference()) adjustPhi(*phi_);
    const label nNonOrth =
        case_.fvSolution().findDict(algorithm_)
            ? case_.fvSolution().findDict(algorithm_)->getOrDefault<label>("nNonOrthogonalCorrectors", 0)
            : 0;
    const fv::LaplacianScheme lapS =
        schemes_.laplacian(io::foundationDialect() ? "laplacian(rAU,pcorr)" : "laplacian(rAUf,pcorr)");
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    // OpenFOAM v2412 (initCorrectPhi.H) and 13/14 (incompressibleVoF's
    // constructor): with correctPhi (or a topology changer, 13/14) the
    // correction uses rAU read if present (a restart writes it), else 1.
    std::optional<fv::surfaceScalarField> rAUf;
    {
        const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
        const bool cp = pd ? pd->getOrDefault<bool>("correctPhi", meshDynamic()) : meshDynamic();
        const char* off = std::getenv("VELA_RESTART_RAU_INITIAL");
        if ((io::foundationDialect() || io::v2412Dialect()) && (cp || foundationTopoChanging()) &&
            case_.hasField("rAU", startTimeName_) && !(off && std::string(off) == "0")) {
            const fv::volScalarField rAU = makeVolField<scalar>(ctx, case_.readField("rAU", startTimeName_));
            rAUf.emplace(fv::fvc::interpolate(rAU));
        }
    }
    for (label n = 0; n <= nNonOrth; ++n) {
        const bool final = n == nNonOrth;
        const auto divPhi = fv::fvc::div(*phi_);
        fv::fvScalarMatrix eqn = (rAUf ? fv::fvm::laplacian(*rAUf, pcorr, lapS, gradS)
                                       : fv::fvm::laplacian(scalar(1), pcorr, lapS, gradS)) == divPhi.internal();
        if (pcorr.needReference()) eqn.setReference(0, 0);
        // OpenFOAM 13 and 14 solve the initial correction with the pcorr
        // settings alone, even when pcorrFinal exists: CorrectPhi steps its
        // non-orthogonal loop with finalIter false, so the solution control
        // never marks the solve final. pcorrFinal is used only when a case
        // gives no pcorr entry.
        const bool finalName =
            final && (!io::foundationDialect() || !case_.fvSolution().subDict("solvers").findEntry("pcorr"));
        logSolve(eqn.solve(linearSolver(finalName ? "pcorrFinal" : "pcorr")), false);
        if (final) {
            const auto fl = eqn.flux();
            scalar* ph = phi_->values().data();
            const scalar* b = fl.values().data();
            parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { ph[f] -= b[f]; });
        }
    }
    if (logContinuity) continuityErrors();
}

// ============================================================== time loop

void InterSolver::alphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const scalar* a = alpha1_->internal().data();
    const scalar* por = poreFraction_.size() > 0 ? poreFraction_.data() : nullptr;
    // One reduction for the two sums and the maximum (same values).
    const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phi[f]);
            }
            const scalar near =
                (a[c] - scalar(0.01) >= 0 ? scalar(1) : scalar(0)) * (scalar(0.99) - a[c] >= 0 ? scalar(1) : scalar(0));
            const scalar ns = near * s;
            SumsMaxes<2> e;
            e.v[0] = ns;
            // v2412 porousAlphaCourantNo: the pore volume.
            e.v[1] = por ? v.m.V[c] * por[c] : v.m.V[c];
            e.v[2] = por ? ns / v.m.V[c] / por[c] : ns / v.m.V[c];
            return e;
        });
    const scalar mx = parallel::max(q.v[2] > 0 ? q.v[2] : scalar(0));
    scalar sums[2] = {q.v[0], q.v[1]};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sums[0] / sums[1]) * dt;
}

void InterSolver::setDeltaT(bool initial, scalar co, scalar aCo) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    if (!adjust) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    const double dt = time_->deltaT();
    if (initial) {
        if (time_->timeIndex() == 0 && co > kSmall)
            time_->setDeltaT(std::min(maxCo * dt / co, std::min(dt, maxDeltaT)));
        return;
    }
    if (io::foundationDialect()) {
        // OpenFOAM 13 foamRun: the initial step is only capped by maxDeltaT
        // (the Courant numbers are not known yet), later steps grow by at
        // most deltaTFactor (1.2) up to the Courant limits.
        if (initial) {
            if (time_->timeIndex() == 0) time_->setDeltaT(std::min(dt, maxDeltaT));
            return;
        }
        double lim = maxDeltaT;
        if (co > 1e-15) lim = std::min(lim, maxCo / co * dt);
        if (alphaCourantControl_ && aCo > 1e-15) lim = std::min(lim, c.dict.get<double>("maxAlphaCo") / aCo * dt);
        time_->setDeltaT(std::min(c.dict.getOrDefault<double>("deltaTFactor", 1.2) * dt, lim));
        log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        return;
    }
    double maxFact = maxCo / (co + 1e-15);
    if (alphaCourantControl_) maxFact = std::min(maxFact, c.dict.get<double>("maxAlphaCo") / (aCo + 1e-15));
    maxFact = std::min(maxFact, extraMaxDeltaTFactor());
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

const scalar* InterSolver::alphaRDeltaT() const {
    if (!lts_) return nullptr;
    return nAlphaSubCycles_ > 1 ? rSubDeltaT_.data() : rDeltaT_.data();
}

void InterSolver::setRDeltaT() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    const io::Dictionary& d = pd ? *pd : empty;
    const scalar maxCo = d.getOrDefault<scalar>("maxCo", scalar(0.9));
    const scalar maxAlphaCo = d.getOrDefault<scalar>("maxAlphaCo", scalar(0.2));
    const scalar smoothingCoeff = d.getOrDefault<scalar>("rDeltaTSmoothingCoeff", scalar(0.1));
    const label nAlphaSpreadIter = d.getOrDefault<label>("nAlphaSpreadIter", 1);
    const scalar alphaSpreadDiff = d.getOrDefault<scalar>("alphaSpreadDiff", scalar(0.2));
    const scalar alphaSpreadMax = d.getOrDefault<scalar>("alphaSpreadMax", scalar(0.99));
    const scalar alphaSpreadMin = d.getOrDefault<scalar>("alphaSpreadMin", scalar(0.01));
    const label nAlphaSweepIter = d.getOrDefault<label>("nAlphaSweepIter", 5);
    const scalar dampingCoeff = d.getOrDefault<scalar>("rDeltaTDampingCoeff", scalar(1));
    const double maxDeltaT = d.getOrDefault<double>("maxDeltaT", 1e15);

    const Array<scalar> rDeltaT0 = rDeltaT_.clone();
    // From the local Courant number: surfaceSum(|rhoPhi|) / (2 maxCo V rho),
    // and near the interface surfaceSum(|phi|) / (2 maxAlphaCo V), where
    // the face average of alpha lies within [alphaSpreadMin, alphaSpreadMax].
    {
        scalar* rd = rDeltaT_.data();
        const scalar* rp = rhoPhi_->values().data();
        const scalar* ph = phi_->values().data();
        const scalar* r = rho_->internal().data();
        const scalar* a = alpha1_->internal().data();
        const scalar* ab = alpha1_->boundary().data();
        const scalar rMaxDeltaT = static_cast<scalar>(1.0 / maxDeltaT);
        const bool alphaLimit = maxAlphaCo < maxCo;
        // OpenFOAM 13 VoFSolver::setRDeltaT: the flow limit is
        // surfaceSum(|phi|)/(2 maxCo V) (v1912 interFoam: rhoPhi/rho), and
        // minDeltaT, when given, caps the reciprocal time step.
        const bool volumetric = foundationVoF_;
        const scalar rMinDeltaT =
            foundationVoF_ && d.found("minDeltaT") ? static_cast<scalar>(1.0 / d.get<double>("minDeltaT")) : scalar(-1);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar sRhoPhi = 0, sPhi = 0, sA = 0, sS = 0;
                for (label j = v.m.cellFaceOffsets[c]; j < v.m.cellFaceOffsets[c + 1]; ++j) {
                    const label f = v.m.cellFaces[j];
                    if (v.active(f) == 0) continue;
                    sRhoPhi += absS(rp[f]);
                    sPhi += absS(ph[f]);
                    scalar af;
                    if (f < v.m.nInternalFaces) {
                        const scalar w = v.m.weights[f];
                        af = w * (a[v.m.owner[f]] - a[v.m.neighbour[f]]) + a[v.m.neighbour[f]];
                    } else {
                        af = ab[f - v.m.nInternalFaces];
                    }
                    sA += v.m.magSf[f] * af;
                    sS += v.m.magSf[f];
                }
                const scalar V = v.m.V[c];
                scalar x = volumetric ? maxS(sPhi / ((2 * maxCo) * V), rMaxDeltaT)
                                      : maxS(rMaxDeltaT, sRhoPhi / ((2 * maxCo) * V * r[c]));
                if (rMinDeltaT > 0) x = minS(x, rMinDeltaT);
                if (alphaLimit) {
                    const scalar aBar = sA / sS;
                    const scalar near = (aBar - alphaSpreadMin >= 0 ? scalar(1) : scalar(0)) *
                                        (alphaSpreadMax - aBar >= 0 ? scalar(1) : scalar(0));
                    x = maxS(x, near * sPhi / ((2 * maxAlphaCo) * V));
                }
                rd[c] = x;
            });
    }
    const auto logScale = [&](const char* what) {
        const scalar* rd = rDeltaT_.data();
        const scalar big = std::numeric_limits<scalar>::max();
        const scalar mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return 1 / rd[c]; }, -big));
        const scalar mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / rd[c]); }, -big));
        log_ << what << " = " << num(mn) << ", " << num(mx) << "\n";
    };
    logScale("Flow time scale min/max");
    if (smoothingCoeff < 1 || nAlphaSpreadIter > 0 || nAlphaSweepIter > 0) {
        std::vector<scalar> h = rDeltaT_.toHost();
        const std::vector<scalar> a0 = alpha1_->internal().toHost();
        const PolyMesh& pm = *polyMesh_;
        h.resize(static_cast<std::size_t>(nc));
        const std::vector<scalar> a(a0.begin(), a0.begin() + nc);
        // PolyMesh face numbering (the FvMesh's puts coupled faces after the
        // internal ones).
        if (!ltsGeometry_) ltsGeometry_ = std::make_unique<MeshGeometry>(computeGeometry(pm));
        const MeshGeometry& g = *ltsGeometry_;
        if (parallel::nRanks() > 1 || ctx.nGhosts() > 0) {
            // Coupled patches: the waves cross cyclic and processor faces.
            if (smoothingCoeff < 1) fv::fvc::smooth(pm, h, smoothingCoeff, ltsProcs_, &ctx.mesh().couplings());
            if (nAlphaSpreadIter > 0)
                fv::fvc::spread(pm, h, a, nAlphaSpreadIter, alphaSpreadDiff, ltsProcs_, &ctx.mesh().couplings());
            if (nAlphaSweepIter > 0)
                fv::fvc::sweep(pm, g, h, a, nAlphaSweepIter, alphaSpreadDiff, ltsProcs_, &ctx.mesh().couplings());
        } else {
            if (smoothingCoeff < 1) fv::fvc::smooth(pm, h, smoothingCoeff);
            if (nAlphaSpreadIter > 0) fv::fvc::spread(pm, h, a, nAlphaSpreadIter, alphaSpreadDiff);
            if (nAlphaSweepIter > 0) fv::fvc::sweep(pm, g, h, a, nAlphaSweepIter, alphaSpreadDiff);
        }
        rDeltaT_.assign(h);
    }
    logScale("Smoothed flow time scale min/max");
    // Limit the rate of change: the time scale grows by at most a fraction
    // of the old one (from the third step on).
    if (dampingCoeff < 1 && time_->timeIndex() > startTimeIndex_ + 1) {
        scalar* rd = rDeltaT_.data();
        const scalar* r0 = rDeltaT0.data();
        const scalar k = 1 - dampingCoeff;
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = maxS(rd[c], k * r0[c]); });
        logScale("Damped flow time scale min/max");
    }
    if (nAlphaSubCycles_ > 1) {
        rSubDeltaT_ = rDeltaT_.clone();
        scalar* rs = rSubDeltaT_.data();
        const scalar n = static_cast<scalar>(nAlphaSubCycles_);
        parallel_for(nc, VELA_LAMBDA(label c) { rs[c] *= n; });
    }
    // The registered copy that fvm::ddt's localEuler reads (turbulence):
    // boundary = owner value, coupled faces interpolated.
    {
        rDeltaTField_->setInternal(rDeltaT_);
        rDeltaTField_->updateGhosts();
        scalar* ob = rDeltaTField_->boundary().data();
        const scalar* r = rDeltaT_.data();
        const label nInt = v.m.nInternalFaces;
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = r[v.m.owner[nInt + b]]; });
        rDeltaTField_->evaluateCoupled();
    }
}

void InterSolver::appendOldTimeData(std::vector<io::FieldData>& data) const {
    IncompressibleSolver::appendOldTimeData(data);
    // Crank-Nicolson ddt(rho,U): its DDt0Field (boundary values untracked:
    // written as zero, not read back). Here rather than in extraWriteData,
    // which the VOF solvers built on this one replace.
    if (rhoUCnSteps_ > 0)
        data.push_back(cellFieldData<Vec3>(*ctx_, "ddt0(rho,U)", dimensions(1, -2, -2), ddt0RhoU_.toHost(), {}));
    if (!writeAlpha0_) return;
    for (std::size_t i = 0; i < data.size(); ++i)
        if (data[i].name == alpha1_->name()) {
            data.push_back(
                toOldTimeFieldData(*alpha1_, data[i], nAlphaSubCycles_ > 1 ? alphaStepOld_ : alphaOld_, alphaOldB_));
            break;
        }
}

void InterSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    // The step's sub-cycle count first: the step-start copies below depend
    // on it.
    updateAlphaSubCycles();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    // From v2012 (subCycleField keeps the old-old level): checked with v2006/v2012.
    if (nAlphaSubCycles_ > 1 && io::esiSince(2012)) writeAlpha0_ = true;
    {
        // Crank-Nicolson ddt(alpha) off-centres from the second step (or
        // from the first one on a restart with the alpha flux).
        const fv::DdtScheme s = schemes_.ddt("ddt(alpha)");
        alphaOcCoeff_ = s.kind == fv::DdtScheme::Kind::CrankNicolson &&
                                (restartAlphaPhi_ || time_->timeIndex() > startTimeIndex_ + 1)
                            ? s.psi
                            : scalar(0);
    }
    rho00_ = std::move(rho0_);
    rho0_ = rho_->internal().clone();
    if (!phaseTransport13_.empty()) phaseTransport13StepStart();
    // The end-of-step alpha flux becomes the old level once it has been
    // asked for (OpenFOAM keeps old levels only of fields that have one).
    if (hasAlphaPhi10Old_) alphaPhi10Old_ = alphaPhi10_->values().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool frozenFlow = d->getOrDefault<bool>("frozenFlow", false);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    // OpenFOAM 13's VoFSolver reads it on static meshes too, and
    // pimpleNoLoopControl reads moveMeshOuterCorrectors.
    if (io::foundationDialect()) {
        d->findEntry("correctPhi");
        d->findEntry("moveMeshOuterCorrectors");
    }
    // OpenFOAM 13/14's motionCorrector: correctPhi || mesh.topoChanged().
    const bool correctPhi =
        meshDynamic() && (d->getOrDefault<bool>("correctPhi", true) || (io::foundationDialect() && topoChanged_));
    const bool moveMeshOuter = meshMoving() && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    // OpenFOAM 13 repeats the flux correction after a refinement in every outer corrector.
    const bool topoOuter =
        io::foundationDialect() && topoChanged_ && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (meshDynamic()) d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label outer = 1; outer <= nOuter; ++outer) {
        // With refinement the first line comes before the mesh update (run).
        if (outer > 1 || !refinement_) log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        bool correctedPhi = false;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            correctedPhi = correctPhi;
            // mesh.update(); gh and ghf on the moved mesh; with correctPhi
            // the corrected flux of Uf made relative, then the mixture.
            // OpenFOAM 13 VoFSolver::moveMesh: a divergent flow (VoFCavitation)
            // keeps div(absolute phi) of the mesh before the motion for
            // CorrectPhi.
            const bool keepDivU = correctPhi && vofCavitation_.model >= 0 && io::foundationDialect();
            if (keepDivU) {
                fv::surfaceScalarField absPhi(*ctx_, "phiAbs");
                absPhi.values() = phi_->values().clone();
                makeRelative(absPhi, -1);
                correctPhiDivUOwned_ = fv::fvc::div(absPhi).internal().clone();
                correctPhiDivU_ = &correctPhiDivUOwned_;
            }
            moveMesh(correctPhi, final);
            if (keepDivU) correctPhiDivU_ = nullptr;
            makeGh(false);
            if (correctPhi) {
                correctMixture();
            } else if (io::foundationCompressibleForms() && typeid(*this) == typeid(InterSolver)) {
                // OpenFOAM 13's VoFSolver::motionCorrector corrects the
                // interface on the moved mesh with or without correctPhi.
                correctInterface();
            }
            profileMark("mesh motion");
        } else if (topoChanged_ && (outer == 1 || topoOuter)) {
            // OpenFOAM 13 (motionCorrector) repeats this in every outer
            // corrector that moves the mesh (moveMeshOuterCorrectors), from
            // the Uf of the previous corrector; v1912/v2412 only once.
            // The mesh was refined: gh and ghf of the new mesh; with
            // correctPhi the flux of the mapped Uf, CorrectPhi, the mixture.
            makeGh(false);
            if (correctPhi) {
                correctPhiTopoChange();
                correctMixture();
                correctedPhi = true;
            }
            profileMark("mesh motion");
        }
        // OpenFOAM 13/14: the predictors after a flux correction take their
        // non-Final settings (foundationPredictorsFinal).
        const bool finalPredict = final && foundationPredictorsFinal(correctedPhi);
        storePrevIter();
        correctVoFSources();
        solveAlpha(finalPredict);
        if (!phaseTransport13_.empty()) phaseTransport13Fluxes();
        if (io::foundationDialect() && typeid(*this) == typeid(InterSolver)) {
            // OpenFOAM Foundation's twoPhaseSolver::prePredictor: the
            // mixture's rho and nu after the alpha solve, which corrected
            // the interface (contact angles) once.
            mixtureNu(ctx_->nCells(), alpha1_->internal().data(), rho1_, rho2_, nu1_, nu2_, nu_->internal().data());
            mixtureNu(ctx_->nBoundaryFaces(), alpha1_->boundary().data(), rho1_, rho2_, nu1_, nu2_,
                      nu_->boundary().data());
            refreshLaminarNu();
            updateRho();
        } else {
            // interFoam corrects the mixture once more after the alpha
            // sub-cycles: a no-op for the interface except on contact-angle
            // walls, whose gradient converges over these corrections.
            correctMixture();
        }
        if (frozenFlow) continue;
        auto UEqn = assembleUEqn(finalPredict);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, finalPredict);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            if (!phaseTransport13_.empty()) correctPhaseTransport13(final);
            profileMark("turbulence");
        }
    }
    topoChanged_ = false;
}

int InterSolver::run() {
    scalar mean = 0, co = 0;
    if (!lts_ && !resuming_) {
        courantNumber(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        if (initialDeltaT_) setDeltaT(true, co, 0);
    }
    if (!resuming_) {
        log_ << "\nStarting time loop\n\n" << std::flush;
        startFunctionObjects();
    }
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // A solver rebuilt on a refined mesh continues this time step.
            resuming_ = false;
            mem::orderFreeBlocks();
            profileMark("other (logging, time control)");
            step();
            ++nIterations_;
            if (time_->writeTime()) writeFields();
            logExecutionTime();
            executeFunctionObjects();
            if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
            if (nIterations_ == 1) reportNotices(true);
            continue;
        }
        if (lts_) {
            setRDeltaT();
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
            profileMark("other (logging, time control)");
            step();
            ++nIterations_;
            if (time_->writeTime()) writeFields();
            logExecutionTime();
            executeFunctionObjects();
            if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
            if (nIterations_ == 1) reportNotices(true);
            continue;
        }
        courantNumber(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        scalar am = 0, ac = 0;
        if (alphaCourantControl_) {
            // alphaCourantNo.H reads maxAlphaCo every step, adjustable or not.
            // OpenFOAM 13 reads it only to adjust the time step (and never warns
            // about an unread keyword), so a fixed-step Foundation case may omit it.
            if (!io::foundationDialect() || case_.control().dict.getOrDefault<bool>("adjustTimeStep", false))
                (void)case_.control().dict.get<double>("maxAlphaCo");
            else
                (void)case_.control().dict.findEntry("maxAlphaCo");
            alphaCourantNumber(am, ac);
            log_ << "Interface Courant Number mean: " << num(am) << " max: " << num(ac) << "\n";
            logAlphaCourantExtras();
            // OpenFOAM runs on at any interface Courant number; say once when
            // a fixed time step makes it far larger than the explicit
            // interface advection is meant for (results do not change).
            static bool warned = false;
            if (!warned && ac > 5 && !case_.control().dict.getOrDefault<bool>("adjustTimeStep", false) &&
                parallel::master()) {
                warned = true;
                std::cerr << "--> VelaCFD warning: the interface Courant number is " << num(ac)
                          << " with a fixed time step (system/controlDict: adjustTimeStep no); the interface "
                             "advection is explicit and meant for about 1 or less, so the interface may smear or "
                             "the volume fraction go unbounded. Use adjustTimeStep yes with maxAlphaCo 1, or a "
                             "smaller deltaT\n";
            }
        }
        setDeltaT(false, co, ac);
        time_->increment();
        if (alphaCourantControl_) {
            // OpenFOAM 13's alphaCoNum of preSolve: before the mesh moves.
            stepAlphaCo_ = ac;
            stepAlphaCoIndex_ = time_->timeIndex();
        }
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        // cyclicACMI scale: the faces at the new time, before the first
        // interpolation across the patch (OpenFOAM's updateAreas).
        if (acmiScaling_ && (nAlphaSubCycles_ > 1 || nAlphaSubCyclesFn_))
            io::refuse("cyclicACMI",
                       "a cyclicACMI `scale` with alpha sub-cycles (OpenFOAM rescales at every "
                       "sub-cycle)");
        if (acmiScaling_)
            acmiScaling_->update(time_->value(), time_->deltaT(), time_->deltaT0(), time_->timeIndex(),
                                 time_->timeName());
        if (refinement_) {
            log_ << "PIMPLE: iteration 1\n";
            beforeMeshRefinement();
            if (refineMesh()) return 0;  // rebuilt on the new mesh
        }
        if (changeLayerTopology()) return 0;  // rebuilt on the new mesh
        mem::orderFreeBlocks();               // same block addresses every step (automatic graphs)
        profileMark("other (logging, time control)");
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

void InterSolver::readTurbulenceDensity() {
    const std::string& app = case_.control().application;
    // overInterDyMFoam builds incompressible::turbulenceModel (never reads
    // density); interFoam and interIsoFoam the interPhase transport model
    // (from v2012).
    if (!io::esiSince(2012) || (app != "interFoam" && app != "interIsoFoam") ||
        (typeid(*this) != typeid(InterSolver) && typeid(*this) != typeid(InterIsoSolver)))
        return;
    const std::string d = turbulenceProps_->dict.getOrDefault<std::string>("density", "uniform");
    if (d != "variable" && d != "uniform")
        io::refuse("turbulenceProperties", "density " + d + " is not one of variable, uniform");
    rhoVariable_ = d == "variable";
    if (!rhoVariable_ || turbulenceProps_->simulationType == "laminar") return;
    for (const char* f : {"k", "epsilon", "omega", "nuTilda", "R"}) {
        const fv::DdtScheme ddt = schemes_.ddt(std::string("ddt(rho,") + f + ")");
        if (ddt.kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", std::string("density variable turbulence with ddt(rho,") + f +
                                         ") other than Euler is not supported yet");
    }
}

void InterSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    // fvm::ddt(rho, psi), Euler: rho and psi at the start of the step.
    const fv::FvView v = ctx_->view();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* f0 = psi.nOldTimes() > 0 ? psi.oldTime().data() : psi.internal().data();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            D[c] += rDt * r[c] * v.m.V[c];
            S[c] += rDt * r0[c] * f0[c] * v.m.V0[c];
        });
}

}  // namespace vela::solvers
