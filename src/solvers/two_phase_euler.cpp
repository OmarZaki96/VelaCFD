// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two-phase Euler-Euler solver (OpenFOAM twoPhaseEulerFoam), written from
// the published algorithm of OpenFOAM v1912. The term order follows
// OpenFOAM's expressions so that the round-off of the two codes stays
// comparable; every field operation runs in device kernels.

#include "vela/solvers/two_phase_euler.hpp"

#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <type_traits>

#include "euler_cn.hpp"
#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

using namespace euler;  // NOLINT(google-build-using-namespace)

// Value of a plain or dimensioned scalar entry.
struct NamedDict {
    std::string name;
    io::Dictionary dict;
};

std::vector<NamedDict> namedDictList(const io::Dictionary& d, const std::string& key) {
    std::vector<NamedDict> out;
    const io::Entry* e = d.findEntry(key);
    if (!e) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const auto bad = [&] { throw std::runtime_error(d.sourceName() + ": cannot read the list " + key); };
    if (!e->isStream()) bad();
    const io::TokenList& t = e->stream();
    std::size_t i = 0;
    if (i >= t.size() || !t[i].isPunct('(')) bad();
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) {
        NamedDict n;
        // A named dictionary, or (OpenFOAM 13 sizeGroups) an unnamed one.
        if (!t[i].isPunct('{')) {
            if (i + 1 >= t.size() || !t[i].isWord() || !t[i + 1].isPunct('{')) bad();
            n.name = t[i].text;
            ++i;
        }
        std::size_t depth = 0, j = i;
        std::string text;
        for (; j < t.size(); ++j) {
            if (t[j].isPunct('{')) ++depth;
            if (t[j].isPunct('}') && --depth == 0) break;
            if (j > i) text += t[j].toString() + (t[j].isPunct(';') ? "\n" : " ");
        }
        if (j >= t.size()) bad();
        n.dict = io::parseDictionary(text, d.sourceName() + ": " + key + " " + n.name);
        i = j + 1;
        out.push_back(std::move(n));
    }
    if (i >= t.size()) bad();
    e->markUsed();
    return out;
}

}  // namespace

// ============================================================== set-up

TwoPhaseEulerSolver::TwoPhaseEulerSolver(const std::string& caseDir, std::ostream& log, const std::string& region)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [&] {
          Setup s{"p_rgh", false, true, region};
          s.pressureReference = true;
          s.readU = false;
          // OpenFOAM 13 multiphaseEuler moves meshes (refused below
          // otherwise), its non-conformal couples stitched again.
          s.movingMesh = region.empty();
          s.stitchMovingCouples = region.empty();
          // (the phases write their own Uf.<phase>)
          s.writeUf = false;
          return s;
      }()) {
    // Cyclic, cyclicAMI (also rotational cyclicPeriodicAMI) patches and
    // decomposed runs (processor, processorCyclic) are supported; other
    // coupled patches (cyclicACMI, ...) are not validated.
    for (const Patch& pt : ctx_->patches())
        if (ctx_->coupledPatch(ctx_->patchIndex(pt.name)) && pt.type != "cyclic" && pt.type != "processor" &&
            pt.type != "processorCyclic" && pt.type != "cyclicAMI" && pt.type != "cyclicPeriodicAMI" &&
            !(io::foundationDialect() && pt.type == "nonConformalCyclic"))
            io::refuse("twoPhaseEulerFoamCoupled", "patch " + pt.name + ": " + pt.type +
                                                       " patches in twoPhaseEulerFoam cases are not implemented yet");
    for (const char* term : {"default"}) {
        const fv::DdtScheme::Kind k = schemes_.ddt(term).kind;
        cn_ = k == fv::DdtScheme::Kind::CrankNicolson;
        lts_ = k == fv::DdtScheme::Kind::localEuler;
        bw_ = k == fv::DdtScheme::Kind::backward && io::foundationDialect();
        if (k != fv::DdtScheme::Kind::Euler && !cn_ && !lts_ && !bw_ && io::foundationDialect())
            io::refuse("twoPhaseEulerFoamDdt", case_.fvSchemes().sourceName() +
                                                   ": OpenFOAM 13/14 multiphaseEuler with this ddt scheme is not "
                                                   "implemented yet (Euler, backward and localEuler are)");
        if (k != fv::DdtScheme::Kind::Euler && !cn_ && !lts_ && !bw_)
            io::refuse("twoPhaseEulerFoamDdt", case_.fvSchemes().sourceName() +
                                                   ": twoPhaseEulerFoam cases need the Euler or CrankNicolson ddt "
                                                   "scheme (others are not implemented yet)");
    }
    // fvOptions: the semi-implicit sources (other option types weight their
    // sources by the phase fraction and density in ways not implemented),
    // and OpenFOAM 13's phase massSource.
    for (const auto& o : fvOptions_->options())
        if (o->type() != "scalarSemiImplicitSource" && o->type() != "vectorSemiImplicitSource" &&
            o->type() != "limitTemperature" &&
            !((o->type() == "foundationMassSource" || o->type() == "foundationPhaseChange" ||
               o->type() == "foundationPopulationBalanceSource") &&
              io::foundationDialect()))
            io::refuse("twoPhaseEulerFoamFvOptions", "fvOptions " + o->name() + ": type " + o->type() +
                                                         " in twoPhaseEulerFoam cases is not implemented yet "
                                                         "(scalarSemiImplicitSource, vectorSemiImplicitSource, "
                                                         "limitTemperature with phase, OpenFOAM 13 massSource)");
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
        faceMomentum_ = d->getOrDefault<bool>("faceMomentum", false);
        transonic_ = d->getOrDefault<bool>("transonic", false);
        (void)d->getOrDefault<label>("nCorrectors", 1);
    }
    readGravity();
    makeGh();
    log_ << "Creating twoPhaseSystem\n\n";
    // OpenFOAM 13's multiphaseExternalTemperature and
    // alphatBoilingWallFunction (refused below unless the OF13 forms run).
    fv::setMultiphaseExternalTemperatureActive(io::foundationDialect());
    readPhaseProperties();
    // limitTemperature's phase: that phase's thermophysical model.
    fvOptions_->setPhaseThermo([this](const std::string& n) -> const thermo::FluidThermo* {
        for (const Phase& ph : phases_)
            if (ph.name == n) return ph.thermo.get();
        return nullptr;
    });
    if (faceMomentum_) refuseFaceMomentum();
    if (lts_) {
        // createRDeltaT.H: rDeltaT (1, extrapolatedCalculated) registered for
        // the localEuler time derivatives.
        rDeltaT_ = std::make_unique<fv::volScalarField>(*ctx_, "rDeltaT", scalar(1), "calculated");
        ctx_->registry().add(*rDeltaT_);
        if (parallel::nRanks() > 1) ltsProcs_ = parallel::processorPatches(*polyMesh_, case_.meshExtras());
        if (faceMomentum_) fillArray(rDeltaTf_, ctx_->nFaces(), scalar(1));
    }
    initFields();
    if (lts_) refuseLocalTimeStepping();
    // createMRF.H: the rotating walls of the zones move with them.
    for (Phase& ph : phases_) mrf_->correctBoundaryVelocity(*ph.U);
    // The momentum transport placeholder of the solver base, then the
    // phases' own models.
    createTurbulence();
    createPhaseTurbulence();
    fv::setMultiphaseExternalTemperatureActive(false);
    // OpenFOAM 13 multiphaseEuler: its own algorithm where the models are
    // covered, else v1912 reactingMultiphaseEulerFoam's (approximated).
    // (VELA_V1912_FORMS keeps v1912's steps for Foundation cases.)
    std::string of13Why;
    if (io::foundationCompressibleForms() && reacting_) {
        std::string& why = of13Why;
        of13ReadTurbulenceStabilisation();
        if (of13Supported(why)) {
            of13_ = true;
            // OpenFOAM 13's heThermo keeps Cp and kappa from correct().
            for (Phase& ph : phases_) ph.thermo->setStoreCpKappa(true);
            for (Phase& ph : phases_) {
                if (ph.stationary) continue;
                ph.contErrField = std::make_unique<fv::volScalarField>(calculated(*ctx_, "continuityError." + ph.name));
                ctx_->registry().add(*ph.contErrField);
            }
            ctx_->registry().setPhaseWallHeatFlux(
                [this](const std::string& n, Array<scalar>& coef, const fv::volScalarField*& field) {
                    return of13PhaseWallHeatFlux(n, coef, field);
                });
            of13ReadControls();
            of13ReadExternalWalls();
            markIsothermalEnergySolversUsed();
        } else {
            if (alphaSubCyclesFunction_)
                io::refuse("nSubCycles",
                           "alpha nSubCycles as a function of the Courant number is read on OpenFOAM 13's "
                           "multiphaseEuler steps only, which this case cannot use: " +
                               of13Why);
            if (mixture_.on)
                io::refuse("mixtureKEpsilon",
                           "OpenFOAM 13's mixtureKEpsilon runs on OpenFOAM 13's multiphaseEuler steps only, which "
                           "this case cannot use (" +
                               why + ")");
            foundationMultiphaseEulerNotices(why);
        }
    }
    if (bw_ && !of13_)
        io::refuse("twoPhaseEulerFoamDdt", case_.fvSchemes().sourceName() +
                                               ": the backward ddt scheme runs on OpenFOAM 13's multiphaseEuler steps "
                                               "only, which this case cannot use");
    if (!of13_)
        for (const Phase& ph : phases_) {
            for (label p = 0; p < ph.thermo->T().nPatches(); ++p)
                if (ph.thermo->T().patchField(p).type() == "multiphaseExternalTemperature")
                    io::refuse("multiphaseExternalTemperature",
                               ph.thermo->T().name() + " patch " + ctx_->patches()[static_cast<std::size_t>(p)].name +
                                   ": runs only in OpenFOAM 13's multiphaseEuler forms");
            if (ph.alphat)
                for (const io::PatchFieldData& pd : ph.alphatData.patches)
                    if (fv::isWallBoilingAlphatType(pd.type))
                        io::refuse(pd.type, ph.alphat->name() + " patch " + pd.name +
                                                ": runs only in OpenFOAM 13's multiphaseEuler forms");
        }
    if (!of13_)
        for (const auto& o : fvOptions_->options())
            if (o->type() == "foundationPhaseChange")
                io::refuse("fvModels",
                           "fvModels/" + o->name() + ": phase change runs only in OpenFOAM 13's multiphaseEuler forms");
    // (The IATE diameter model of a multiphase system: OpenFOAM 13's steps only.)
    if (pb13_.on && !of13_)
        io::refuse("populationBalance",
                   "the OpenFOAM 13 population balance runs on OpenFOAM 13's multiphaseEuler "
                   "steps only" +
                       (of13Why.empty() ? std::string() : ", which this case cannot use (" + of13Why + ")"));
    if (multiphaseSystem_ && !of13_)
        for (const Phase& ph : phases_)
            if (ph.iate)
                io::refuse("diameterModel", ph.name + ": the IATE diameter model in a multiphase system runs on "
                                                      "OpenFOAM 13's multiphaseEuler steps only (two phases)");
    if (meshMoving()) {
        std::string why;
        if (!of13_)
            io::refuse("dynamicMesh",
                       "constant/dynamicMeshDict: a moving mesh runs on OpenFOAM 13's multiphaseEuler "
                       "steps only" +
                           (of13Why.empty() ? std::string() : ", which this case cannot use (" + of13Why + ")"));
        if (!of13MovingSupported(why))
            io::refuse("dynamicMesh", "OpenFOAM 13 multiphaseEuler: " + why + " is not supported yet");
        setupMeshMotion();
        of13InitUf();
    } else if (of13_ && !mrf_->empty()) {
        of13InitMrfUf();
    }
    if (cn_) {
        // Crank-Nicolson: laminar phases (fvm and fvc ddt terms in the
        // momentum, energy, species, continuity and pressure equations and
        // in DDtU); the kinetic-theory, phase-pressure and IATE models' own
        // ddt terms are not ported.
        std::string what;
        if (multiphaseSystem_ && !mrf_->empty()) what = "MRF zones";
        if (multiphaseSystem_ && thermalPhaseChange_) what = "phase change in reactingMultiphaseEulerFoam";
        if (faceMomentum_) what = "faceMomentum";
        if (transonic_) what = "PIMPLE transonic";
        if (partialElimination_) what = "partialElimination";
        if (popBal_.on) what = "a population balance";
        if (!deposition_.empty()) what = "phaseTransfer models";
        if (ctx_->nGhosts() > 0) what = "coupled patches or decomposed runs";
        for (const Phase& ph : phases_) {
            if (ph.stationary) what = "stationary phases";
            if (ph.chemistry) what = "reacting phases";
            // v1912 leaves an incompressible phase out of the pressure
            // equation's compressibility (and its ddt terms).
            if (reacting_) {
                const int eos = ph.thermo->properties().eos;
                if (eos == thermo::ThermoProperties::rhoConst ||
                    eos == thermo::ThermoProperties::incompressiblePerfectGas ||
                    eos == thermo::ThermoProperties::icoPolynomial)
                    what = "incompressible phases";
            }
            if (ph.turbProps && ph.turbProps->simulationType != "laminar") what = "phase turbulence models";
            if (ph.iate) what = "the IATE diameter model";
        }
        if (!what.empty())
            io::refuse("twoPhaseEulerFoamDdt", case_.fvSchemes().sourceName() +
                                                   ": CrankNicolson in twoPhaseEulerFoam cases with " + what +
                                                   " is not implemented yet");
        // reactingEulerFoam evaluates dpdt = fvc::ddt(p) once at the set-up
        // (ddt0(p) then exists before the first step, which advances it).
        if (reacting_) {
            bool need = false;
            for (const Phase& ph : phases_) need = need || ph.thermo->dpdt();
            if (need) (void)cnScalar("ddt0(" + pStatic_->name() + ")", 0);
        }
    }
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

TwoPhaseEulerSolver::~TwoPhaseEulerSolver() {
    for (const Phase& ph : phases_) {
        if (ph.alpha) ctx_->registry().remove(ph.alpha->name());
        if (ph.QdotField) ctx_->registry().remove(ph.QdotField->name());
        if (ph.U) ctx_->registry().remove(ph.U->name());
        if (ph.phi) ctx_->registry().remove(ph.phi->name());
        if (reacting_) ctx_->registry().remove("thermo:rho." + ph.name);
        if (reacting_ && io::foundationDialect()) ctx_->registry().remove("rho." + ph.name);
    }
    if (rho_) ctx_->registry().remove("rho");
    if (mixture_.phim) ctx_->registry().remove("phim");
    if (pStatic_) ctx_->registry().remove("p");
}

void TwoPhaseEulerSolver::foundationMultiphaseEulerNotices(const std::string& why) {
    // OpenFOAM Foundation's multiphaseEuler module solves the phase momenta
    // with its own implicit coupling (dragCorrection, VmDdtCorrection);
    // where stepOf13 does not cover the case (why), v1912
    // reactingMultiphaseEulerFoam's algorithm would give other results (and
    // needs scheme entries OpenFOAM 13 cases do not have): refused.
    if (cn_)
        io::refuse("of13MultiphaseEuler",
                   "OpenFOAM 13 multiphaseEuler with Crank-Nicolson: OpenFOAM 13 and 14 stop on it too (their "
                   "CrankNicolson ddtCorr is not implemented), so VelaCFD refuses it (Euler and localEuler run)");
    io::refuse("of13MultiphaseEuler", "OpenFOAM 13 multiphaseEuler with " + why +
                                          " is not implemented yet (VelaCFD runs OpenFOAM 13's algorithm only where "
                                          "it covers the case)");
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_))
        for (const char* k : {"dragCorrection", "VmDdtCorrection"})
            if (const io::Entry* e = d->findEntry(k)) e->markUsed();
    // Unread in OpenFOAM 13 too: maxAlphaCo (multiphaseEuler adjusts the time
    // step on the Courant number only) and the energy solvers of isothermal
    // phases.
    (void)case_.control().dict.findEntry("maxAlphaCo");
    markIsothermalEnergySolversUsed();
}

void TwoPhaseEulerSolver::markIsothermalEnergySolversUsed() {
    // OpenFOAM reads no energy solver when every phase is isothermal
    // (mixerVessel2D keeps a "(h|e).*" entry).
    bool allIsothermal = true;
    for (const Phase& ph : phases_) allIsothermal = allIsothermal && ph.isothermalPhase;
    if (const io::Dictionary* sv = case_.fvSolution().findDict("solvers"); sv && allIsothermal)
        for (const Phase& ph : phases_)
            for (const char* pre : {"e.", "h."})
                if (const io::Entry* e = sv->findEntry(pre + ph.name); e && e->isDict())
                    for (const io::Entry* x : e->dict().entries()) x->markUsed();
}

void TwoPhaseEulerSolver::readPhaseProperties() {
    const std::string file = case_.constantDir() + "/phaseProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary pp;  // kept alive for the unread-keyword scan
    pp = io::readFoundationPhaseProperties(case_.constantDir(), case_.parseOptions());
    io::notices().watch(pp, file, {});
    // OpenFOAM 13 referencePhase: read (and marked used) by the OpenFOAM 13 path.
    referencePhaseEntry_ = pp.findEntry("referencePhase");
    // reactingTwoPhaseEulerFoam's phaseProperties name the phase system.
    if (pp.findEntry("type")) {
        const std::string t = pp.get<std::string>("type");
        if (t != "basicTwoPhaseSystem" && t != "basicMultiphaseSystem" && t != "thermalPhaseChangeTwoPhaseSystem" &&
            t != "interfaceCompositionPhaseChangeTwoPhaseSystem" && t != "thermalPhaseChangeMultiphaseSystem" &&
            t != "populationBalanceTwoPhaseSystem" && t != "populationBalanceMultiphaseSystem" &&
            t != "interfaceCompositionPhaseChangeMultiphaseSystem" &&
            t != "thermalPhaseChangePopulationBalanceTwoPhaseSystem" &&
            t != "thermalPhaseChangePopulationBalanceMultiphaseSystem")
            io::refuse("reactingTwoPhaseSystem", file + ": phase system " + t +
                                                     " is not implemented yet (basicTwoPhaseSystem, "
                                                     "basicMultiphaseSystem, thermalPhaseChangeTwoPhaseSystem, "
                                                     "interfaceCompositionPhaseChangeTwoPhaseSystem, "
                                                     "thermalPhaseChangeMultiphaseSystem, "
                                                     "populationBalanceTwoPhaseSystem, "
                                                     "populationBalanceMultiphaseSystem, "
                                                     "interfaceCompositionPhaseChangeMultiphaseSystem, "
                                                     "thermalPhaseChangePopulationBalanceTwoPhaseSystem, "
                                                     "thermalPhaseChangePopulationBalanceMultiphaseSystem)");
        reacting_ = true;
        // populationBalanceTwoPhaseSystem: the one-resistance heat transfer,
        // phase transfer (refused below unless none) and the population
        // balances (velocityGroup diameters).
        // thermalPhaseChangePopulationBalance*System: both (ThermalPhaseChange
        // on top of PopulationBalance).
        const bool tpcPb = t == "thermalPhaseChangePopulationBalanceTwoPhaseSystem" ||
                           t == "thermalPhaseChangePopulationBalanceMultiphaseSystem";
        popBal_.on = t == "populationBalanceTwoPhaseSystem" || t == "populationBalanceMultiphaseSystem" || tpcPb;
        // Both phase-change systems have the two-resistance heat transfer
        // and the interface temperature (thermalPhaseChange_); the interface
        // composition one takes its mass transfer from the species.
        interfaceComposition_ = t == "interfaceCompositionPhaseChangeTwoPhaseSystem" ||
                                t == "interfaceCompositionPhaseChangeMultiphaseSystem";
        thermalPhaseChange_ = t == "thermalPhaseChangeTwoPhaseSystem" || interfaceComposition_ ||
                              t == "thermalPhaseChangeMultiphaseSystem" || tpcPb;
        multiphaseSystem_ = t == "basicMultiphaseSystem" || t == "thermalPhaseChangeMultiphaseSystem" ||
                            t == "populationBalanceMultiphaseSystem" ||
                            t == "interfaceCompositionPhaseChangeMultiphaseSystem" ||
                            t == "thermalPhaseChangePopulationBalanceMultiphaseSystem";
        if (multiphaseSystem_) {
            if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_))
                partialElimination_ = d->getOrDefault<bool>("partialElimination", false);
        }
    }
    // OpenFOAM 13 population balances (velocityGroup diameters).
    pb13_.on = io::foundationDialect() && pp.found("populationBalances");
    const auto names = pp.get<std::vector<std::string>>("phases");
    if (multiphaseSystem_) {
        if (names.size() < 2) throw std::runtime_error(file + ": phases must name at least two phases");
        phases_ = std::vector<Phase>(names.size());
        UEqn_ = std::vector<std::unique_ptr<fv::fvVectorMatrix>>(names.size());
    } else if (names.size() != 2) {
        throw std::runtime_error(file + ": phases must name two phases");
    }
    if (io::foundationDialect() && !pp.found("pMin")) {
        // OpenFOAM Foundation: a limitPressure fvConstraint (its `min`, in
        // the PIMPLE controls after translation), else no lower limit.
        pMin_ = -std::numeric_limits<scalar>::max();
        if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
            if (d->found("pMinFactor") || d->found("pMaxFactor"))
                io::refuse("foundationDialect", d->sourceName() +
                                                    ": limitPressure in a multiphaseEuler case is supported with "
                                                    "`min` and `max` only");
            if (d->found("pMin")) pMin_ = static_cast<scalar>(d->get<double>("pMin"));
            if (d->found("pMax")) {
                // OpenFOAM 13 multiphaseEuler only (the v1912 steps have no upper limit).
                if (!io::foundationCompressibleForms())
                    io::refuse("foundationDialect", d->sourceName() + ": limitPressure max needs OpenFOAM 13's steps");
                pMax_ = static_cast<scalar>(d->get<double>("pMax"));
            }
        }
    } else {
        pMin_ = entryValue(pp, "pMin");
    }
    for (std::size_t i = 0; i < names.size(); ++i) {
        phases_[i].name = names[i];
        const io::Dictionary* d = pp.findDict(names[i]);
        if (!d) throw std::runtime_error(file + ": no dictionary for phase " + names[i]);
        readPhase(phases_[i], *d);
    }
    if (multiphaseSystem_)
        readMultiphaseModels(pp);
    else
        readInterfacialModels(pp);
    if (reacting_) readPhaseTransfer(pp, file);
    if (popBal_.on) readPopulationBalance(pp);
    if (pb13_.on) readPopBal13(pp);
}

void TwoPhaseEulerSolver::readPopulationBalance(const io::Dictionary& pp) {
    PopulationBalance& pb = popBal_;
    const std::string src = pp.sourceName();
    const auto names = pp.get<std::vector<std::string>>("populationBalances");
    if (names.size() != 1)
        io::refuse("populationBalance", src +
                                            ": exactly one population balance is implemented (populationBalances "
                                            "names " +
                                            std::to_string(names.size()) + ")");
    if (pb.phase < 0)
        throw std::runtime_error(src + ": population balance " + names[0] + " has no velocityGroup phase");
    if (pb.name != names[0])
        throw std::runtime_error(src + ": velocityGroup of phase " + phases_[static_cast<std::size_t>(pb.phase)].name +
                                 " names population balance " + pb.name + ", not " + names[0]);
    const io::Dictionary& d = pp.subDict("populationBalanceCoeffs").subDict(pb.name);
    const std::string cp = d.get<std::string>("continuousPhase");
    for (std::size_t i = 0; i < phases_.size(); ++i)
        if (phases_[i].name == cp) pb.cont = static_cast<int>(i);
    if (pb.cont < 0) throw std::runtime_error(src + ": continuousPhase " + cp + " is not a phase");
    for (const PopulationBalance::VelocityGroup& vg : pb.vgs)
        if (pb.cont == vg.phase)
            throw std::runtime_error(src + ": the continuous phase of " + pb.name + " is a velocity group's phase");
    // pDmdt of every unordered phase pair, in v1912's stored orientation;
    // pairs of two velocity groups that no table names follow in velocity
    // group order.
    {
        std::vector<std::string> names;
        for (const Phase& ph : phases_) names.push_back(ph.name);
        const euler::PairOrientation po = euler::reactingPairOrientation(pp, names);
        const auto add = [&](int a, int b) {
            for (const PopulationBalance::MassPair& m : pb.pDmdt)
                if ((m.a == a && m.b == b) || (m.a == b && m.b == a)) return;
            const std::string& na = phases_[static_cast<std::size_t>(a)].name;
            const auto st = po.stored.find(euler::PairOrientation::key(na, phases_[static_cast<std::size_t>(b)].name));
            PopulationBalance::MassPair m;
            const bool swap = st != po.stored.end() && st->second != na;
            m.a = swap ? b : a;
            m.b = swap ? a : b;
            std::string n2 = phases_[static_cast<std::size_t>(m.b)].name;
            if (!n2.empty()) n2[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(n2[0])));
            m.name = phases_[static_cast<std::size_t>(m.a)].name + "And" + n2;
            pb.pDmdt.push_back(std::move(m));
        };
        if (multiphaseSystem_) {
            for (const MPair& mp : mpairs_) add(mp.a, mp.b);
        } else {
            add(0, 1);
        }
        for (std::size_t i = 0; i < pb.vgs.size(); ++i)
            for (std::size_t j = 0; j < pb.vgs.size(); ++j)
                if (i != j) add(pb.vgs[i].phase, pb.vgs[j].phase);
    }
    const auto opt = [](const io::Dictionary& m, const char* k, scalar def) {
        return m.findEntry(k) ? entryValue(m, k) : def;
    };
    using Model = PopulationBalance::Model;
    for (const NamedDict& m : namedDictList(d, "coalescenceModels")) {
        Model md;
        if (m.name == "CoulaloglouTavlarides") {
            md.type = 0;
            md.c = {opt(m.dict, "C1", scalar(2.8)), opt(m.dict, "C2", scalar(1.83e9)), 0};
        } else if (m.name == "constant") {
            md.type = 1;
            md.c = {entryValue(m.dict, "rate"), 0, 0};
        } else if (m.name == "hydrodynamic") {
            md.type = 2;
        } else if (m.name == "Luo") {
            md.type = 3;
            md.c = {opt(m.dict, "beta", scalar(2.05)), opt(m.dict, "C1", scalar(1.0)), 0};
            for (const PopulationBalance::VelocityGroup& v : pb.vgs)
                if (!popBalHasVm(v.phase))
                    throw std::runtime_error(src + ": A virtual mass model for " +
                                             phases_[static_cast<std::size_t>(v.phase)].name + " in " + cp +
                                             " is not specified. This is required by the Luo coalescence model.");
        } else if (m.name == "PrinceBlanch") {
            md.type = 4;
            md.c = {opt(m.dict, "C1", scalar(0.356)), opt(m.dict, "h0", scalar(1e-4)), opt(m.dict, "hf", scalar(1e-8))};
            md.flag1 = m.dict.get<bool>("turbulence");
            md.flag2 = m.dict.get<bool>("buoyancy");
            if (m.dict.get<bool>("laminarShear"))
                throw std::runtime_error(src +
                                         ": Laminar shear collision contribution not implemented for "
                                         "PrinceBlanch coalescence model.");
        } else if (m.name == "LehrMilliesMewes") {
            md.type = 5;
            md.c = {opt(m.dict, "uCrit", scalar(0.08)), opt(m.dict, "alphaMax", scalar(0.6)), 0};
        } else {
            io::refuse("coalescenceModel", src + ": coalescence model " + m.name +
                                               " is not implemented (CoulaloglouTavlarides, constant, hydrodynamic, "
                                               "Luo, PrinceBlanch, LehrMilliesMewes)");
        }
        pb.coalescence.push_back(std::move(md));
    }
    for (const NamedDict& m : namedDictList(d, "breakupModels")) {
        Model md;
        if (m.name == "exponential") {
            md.type = 0;
            md.c = {entryValue(m.dict, "C"), entryValue(m.dict, "exponent"), 0};
        } else if (m.name == "powerLaw") {
            md.type = 1;
            md.c = {entryValue(m.dict, "power"), 0, 0};
        } else if (m.name == "LaakkonenAlopaeusAittamaa") {
            md.type = 2;
            md.c = {opt(m.dict, "C1", scalar(6.0)), opt(m.dict, "C2", scalar(0.04)), opt(m.dict, "C3", scalar(0.01))};
        } else {
            io::refuse("breakupModel", src + ": breakup model " + m.name +
                                           " is not implemented (exponential, powerLaw, LaakkonenAlopaeusAittamaa)");
        }
        const std::string dsd = m.dict.get<std::string>("daughterSizeDistributionModel");
        if (dsd == "uniformBinary")
            md.dsd = 0;
        else if (dsd == "LaakkonenAlopaeusAittamaa")
            md.dsd = 1;
        else
            io::refuse("daughterSizeDistributionModel",
                       src + ": daughter size distribution " + dsd +
                           " is not implemented (uniformBinary, LaakkonenAlopaeusAittamaa)");
        pb.breakup.push_back(std::move(md));
    }
    for (const NamedDict& m : namedDictList(d, "binaryBreakupModels")) {
        Model md;
        if (m.name == "LuoSvendsen") {
            md.type = 0;
            md.c = {opt(m.dict, "C4", scalar(0.923)), opt(m.dict, "beta", scalar(2.05)),
                    opt(m.dict, "minEddyRatio", scalar(11.4))};
        } else if (m.name == "LehrMilliesMewes") {
            md.type = 1;
        } else if (m.name == "powerLawUniformBinary") {
            md.type = 2;
            md.c = {entryValue(m.dict, "power"), 0, 0};
        } else {
            io::refuse("binaryBreakupModel", src + ": binary breakup model " + m.name +
                                                 " is not implemented (LuoSvendsen, LehrMilliesMewes, "
                                                 "powerLawUniformBinary)");
        }
        pb.binaryBreakup.push_back(std::move(md));
    }
    for (const NamedDict& m : namedDictList(d, "driftModels")) {
        Model md;
        if (m.name == "densityChange") {
            md.type = 0;
        } else if (m.name == "constant") {
            md.type = 1;
        } else if (m.name == "phaseChange") {
            // The thermal phase change's interfacial mass transfer of the
            // listed pairs, spread over the size groups.
            md.type = 2;
            if (!thermalPhaseChange_)
                throw std::runtime_error(src +
                                         ": the phaseChange drift model needs a thermal phase change system "
                                         "(its pairs' iDmdt)");
            // phasePairKeys: (phase1 and phase2) (an ordered (a in b) pair
            // has no iDmdt field).
            for (const auto& pr : m.dict.get<std::vector<std::vector<std::string>>>("pairs")) {
                if (pr.size() != 3 || (pr[1] != "and" && pr[1] != "in"))
                    throw std::runtime_error(src + ": phaseChange pairs must read (phase1 and phase2)");
                if (pr[1] == "in")
                    throw std::runtime_error(src + ": phaseChange pair (" + pr[0] + " in " + pr[2] +
                                             ") is ordered: the interfacial mass transfer belongs to (" + pr[0] +
                                             " and " + pr[2] + ")");
                md.pairs.emplace_back(pr[0], pr[2]);
            }
            md.flag1 = m.dict.getOrDefault<bool>("numberWeighted", false);
        } else {
            io::refuse("driftModel",
                       src + ": drift model " + m.name + " is not implemented (densityChange, constant, phaseChange)");
        }
        pb.drift.push_back(std::move(md));
    }
    for (const NamedDict& m : namedDictList(d, "nucleationModels")) {
        Model md;
        if (m.name == "constant") {
            md.c = {entryValue(m.dict, "departureDiameter"), 0, 0};
        } else if (m.name == "wallBoiling") {
            // The departure diameters and evaporation rates of the
            // continuous phase's alphatWallBoilingWallFunction walls.
            md.type = 1;
            if (!thermalPhaseChange_)
                throw std::runtime_error(src +
                                         ": the wallBoiling nucleation model needs a thermal phase change "
                                         "system with wall boiling");
        } else {
            io::refuse("nucleationModel",
                       src + ": nucleation model " + m.name + " is not implemented (constant, wallBoiling)");
        }
        const std::string vg = m.dict.get<std::string>("velocityGroup");
        bool isVg = false;
        for (const PopulationBalance::VelocityGroup& v : pb.vgs)
            isVg = isVg || phases_[static_cast<std::size_t>(v.phase)].name == vg;
        if (!isVg) throw std::runtime_error(src + ": nucleation velocityGroup " + vg + " is not a velocityGroup phase");
        pb.nucleation.push_back(std::move(md));
    }
    if (pb.groups.size() < 3)
        throw std::runtime_error(src + ": the populationBalance " + pb.name +
                                 " requires a minimum number of three sizeGroups to be specified.");
}

void TwoPhaseEulerSolver::readPhase(Phase& ph, const io::Dictionary& phaseDict) {
    // OpenFOAM 14 selects the diameter model by `type` inside its own
    // dictionary ("diameterModel { type constant; d 3e-3; }"); OpenFOAM 13
    // as "diameterModel constant; constantCoeffs { d 3e-3; }".
    std::optional<io::Dictionary> selected;
    if (const io::Dictionary* m = phaseDict.findDict("diameterModel"); m && io::foundationDialect()) {
        const std::string type = m->get<std::string>("type");
        io::Dictionary coeffs(*m);
        coeffs.remove("type");
        selected.emplace(phaseDict);
        selected->setText("diameterModel", type);
        selected->set(type + "Coeffs", std::move(coeffs));
    }
    const io::Dictionary& d = selected ? *selected : phaseDict;
    if (reacting_) {
        const std::string t = d.get<std::string>("type");
        // (OpenFOAM 13: multicomponentPhaseModel, multicomponentIsothermalPhaseModel)
        const bool mc =
            t == "multiComponentPhaseModel" || t == "reactingPhaseModel" || t == "multiComponentIsothermalPhaseModel" ||
            (io::foundationDialect() && (t == "multicomponentPhaseModel" || t == "multicomponentIsothermalPhaseModel"));
        // (OpenFOAM 13's pureStationaryPhaseModel: a solid phase with an
        // energy equation, SolidThermalPhaseModel.)
        const bool of13Stationary = io::foundationDialect() && t == "pureStationaryPhaseModel";
        ph.stationary = t == "pureStationaryIsothermalPhaseModel" || of13Stationary;
        ph.solidThermal = of13Stationary;
        if (t == "pureStationaryPhaseModel" && !of13Stationary)
            io::refuse("reactingPhaseModel",
                       d.sourceName() + ": " + ph.name +
                           ": phase model pureStationaryPhaseModel is not implemented (v1912's energy equation "
                           "reads a stationary phase's velocity through a reference to a destroyed temporary and "
                           "crashes, so there is no reference behaviour); pureStationaryIsothermalPhaseModel is");
        if (t != "purePhaseModel" && t != "pureIsothermalPhaseModel" && !mc && !ph.stationary)
            io::refuse("reactingPhaseModel", d.sourceName() + ": " + ph.name + ": phase model " + t +
                                                 " is not implemented yet (purePhaseModel, "
                                                 "pureIsothermalPhaseModel, multiComponentPhaseModel, "
                                                 "multiComponentIsothermalPhaseModel, reactingPhaseModel, "
                                                 "pureStationaryIsothermalPhaseModel)");
        if (ph.stationary && !multiphaseSystem_)
            io::refuse("reactingPhaseModel", d.sourceName() + ": " + ph.name + ": phase model " + t +
                                                 " needs a reactingMultiphaseEulerFoam case (v1912's two-phase "
                                                 "solver builds a momentum equation for every phase)");
        ph.isothermalPhase = t == "pureIsothermalPhaseModel" || t == "multiComponentIsothermalPhaseModel" ||
                             t == "multicomponentIsothermalPhaseModel" || t == "pureStationaryIsothermalPhaseModel";
        ph.multiComponent = mc;
        ph.reactingPhase = t == "reactingPhaseModel";
        // Sct: the turbulent Schmidt number of multi-component phases; pure
        // phases have no species to diffuse and do not read it.
        // (OpenFOAM 13's phases diffuse species through their
        // thermophysical transport model instead.)
        if (ph.multiComponent && !io::foundationDialect())
            ph.Sct = entryValue(d, "Sct");
        else
            (void)d.findEntry("Sct");
    }
    ph.residualAlpha = entryValue(d, "residualAlpha");
    ph.alphaMax = d.findEntry("alphaMax") ? entryValue(d, "alphaMax") : scalar(1);
    const std::string dm = d.get<std::string>("diameterModel");
    if (dm == "none" && io::foundationDialect()) {
        ph.noDiameter = true;
        ph.d = 1;
    } else if (dm == "constant") {
        // OpenFOAM 13 diameterModel: optionalSubDict("constantCoeffs").
        const io::Dictionary* c = d.findDict("constantCoeffs");
        if (!c && io::foundationDialect()) c = &d;
        if (!c) throw std::runtime_error(d.sourceName() + ": " + ph.name + ": constantCoeffs not found");
        ph.d = entryValue(*c, "d");
    } else if (dm == "residualDiameter" && io::foundationDialect()) {
        // OpenFOAM 13 residualDiameter: d where alpha >= residualAlpha,
        // dResidual elsewhere (cells and boundary faces).
        const io::Dictionary* c = d.findDict("residualDiameterCoeffs");
        if (!c) c = &d;
        ph.residualDiameter = true;
        ph.d = entryValue(*c, "d");
        ph.dResidual = entryValue(*c, "dResidual");
    } else if (dm == "isothermal") {
        // OpenFOAM 13 diameterModel: optionalSubDict("isothermalCoeffs").
        const io::Dictionary* c = d.findDict("isothermalCoeffs");
        if (!c && io::foundationDialect()) c = &d;
        if (!c) throw std::runtime_error(d.sourceName() + ": " + ph.name + ": isothermalCoeffs not found");
        ph.isothermal = true;
        ph.d0 = entryValue(*c, "d0");
        ph.p0 = entryValue(*c, "p0");
    } else if (dm == "linearTsub" && reacting_) {
        // diameterModel::New: the linearTsubCoeffs sub-dictionary, if any.
        const io::Dictionary* c = d.findDict("linearTsubCoeffs");
        const io::Dictionary& cd = c ? *c : d;
        ph.linearTsub = true;
        ph.tsubLiquid = cd.get<std::string>("liquidPhase");
        const auto opt = [&](const char* k, scalar def) { return cd.findEntry(k) ? entryValue(cd, k) : def; };
        ph.tsubD2 = opt("d2", scalar(0.0015));
        ph.tsubT2 = opt("Tsub2", scalar(0));
        ph.tsubD1 = opt("d1", scalar(0.00015));
        ph.tsubT1 = opt("Tsub1", scalar(13.5));
        if (interfaceComposition_)
            io::refuse("diameterModel", d.sourceName() + ": " + ph.name +
                                            ": diameterModel linearTsub with interface composition phase change is "
                                            "not implemented (v1912 takes Tsat from whichever species saturation "
                                            "model registered first)");
    } else if (dm == "IATE" && (!multiphaseSystem_ || io::foundationDialect())) {
        const io::Dictionary* c = d.findDict("IATECoeffs");
        if (!c) throw std::runtime_error(d.sourceName() + ": " + ph.name + ": IATECoeffs not found");
        ph.iate = true;
        ph.dMax = entryValue(*c, "dMax");
        ph.dMin = entryValue(*c, "dMin");
        ph.iateResidualAlpha = entryValue(*c, "residualAlpha");
        for (const NamedDict& src : namedDictList(*c, "sources")) {
            if (reacting_) {
                // reactingTwoPhaseEulerFoam's IATE: every source acts, in
                // list order (correctIATEReacting).
                std::array<scalar, 4> e{};
                if (src.name == "wakeEntrainmentCoalescence") {
                    e = {1, entryValue(src.dict, "Cwe"), 0, 0};
                } else if (src.name == "randomCoalescence") {
                    e = {2, entryValue(src.dict, "Crc"), entryValue(src.dict, "C"), entryValue(src.dict, "alphaMax")};
                } else if (src.name == "turbulentBreakUp") {
                    e = {3, entryValue(src.dict, "Cti"), entryValue(src.dict, "WeCr"), 0};
                } else if (src.name == "phaseChange") {
                    e = {4, 0, 0, 0};
                    ph.iatePairName = src.dict.get<std::string>("pairName");
                } else if (src.name == "wallBoiling") {
                    e = {5, 0, 0, 0};
                } else if (src.name == "dummy") {
                    continue;
                } else {
                    io::refuse("IATEsource", d.sourceName() + ": " + ph.name + ": IATE source " + src.name +
                                                 " is not implemented (wakeEntrainmentCoalescence, "
                                                 "randomCoalescence, turbulentBreakUp, phaseChange, wallBoiling, "
                                                 "dummy)");
                }
                ph.iateSrc.push_back(e);
                continue;
            }
            if (src.name == "wakeEntrainmentCoalescence") {
                ph.iateWake = true;
                ph.Cwe = entryValue(src.dict, "Cwe");
            } else if (src.name == "randomCoalescence") {
                // v1912 fills a copy of its result field and returns the
                // zeros: no effect.
                for (const char* k : {"Crc", "C", "alphaMax"}) (void)entryValue(src.dict, k);
            } else if (src.name == "turbulentBreakUp") {
                // As randomCoalescence: no effect in v1912.
                for (const char* k : {"Cti", "WeCr"}) (void)entryValue(src.dict, k);
            } else if (src.name != "dummy") {
                io::refuse("IATEsource", d.sourceName() + ": " + ph.name + ": IATE source " + src.name +
                                             " is not implemented (wakeEntrainmentCoalescence, randomCoalescence, "
                                             "turbulentBreakUp, dummy)");
            }
        }
    } else if (dm == "velocityGroup" && pb13_.on) {
        // OpenFOAM 13: sizeGroups ({ dSph d; } ...), spherical shape.
        const io::Dictionary* c = d.findDict("velocityGroupCoeffs");
        if (!c) throw std::runtime_error(d.sourceName() + ": " + ph.name + ": velocityGroupCoeffs not found");
        ph.velocityGroup = true;
        const int me = static_cast<int>(&ph - phases_.data());
        const std::string bal = c->get<std::string>("populationBalance");
        if (pb13_.phase < 0) {
            pb13_.phase = me;
            pb13_.name = bal;
        } else if (bal != pb13_.name) {
            io::refuse("populationBalance", d.sourceName() + ": " + ph.name + ": population balance " + bal +
                                                ": exactly one population balance is implemented (OpenFOAM 13)");
        }
        pb13_.vgs.push_back(me);
        pb13_.vgBegin.push_back(pb13_.x.size());
        const std::string shape = c->getOrDefault<std::string>("shapeModel", "spherical");
        if (shape != "spherical" && shape != "fractal")
            io::refuse("shapeModel", d.sourceName() + ": " + ph.name + ": shapeModel " + shape +
                                         " is not implemented (spherical, fractal)");
        const bool fractal = shape == "fractal";
        if (pb13_.vgs.size() > 1 && fractal != pb13_.fractal)
            throw std::runtime_error(d.sourceName() + ": " + ph.name + ": the " + shape +
                                     " shapeModel requires all phases of the population balance to have it");
        pb13_.fractal = fractal;
        for (const NamedDict& g : namedDictList(*c, "sizeGroups")) {
            const scalar ds = entryValue(g.dict, "dSph");
            if (fractal) {
                if (g.dict.found("kappa"))
                    throw std::runtime_error(d.sourceName() + ": " + ph.name +
                                             ": a 'kappa' entry should not be specified for a size group; "
                                             "initialise it within the kappa field instead");
                pb13_.Df.push_back(entryValue(g.dict, "Df"));
                pb13_.alphaC.push_back(entryValue(g.dict, "alphaC"));
            }
            if (g.dict.found("value"))
                throw std::runtime_error(d.sourceName() + ": " + ph.name +
                                         ": a 'value' entry should not be specified for a size group");
            const scalar xs = static_cast<scalar>(3.14159265358979323846 / 6) * (ds * ds * ds);
            if (!pb13_.x.empty() && pb13_.x.back() >= xs)
                throw std::runtime_error(d.sourceName() + ": " + ph.name +
                                         ": Size groups must be specified in order of their representative size");
            pb13_.dSph.push_back(ds);
            pb13_.x.push_back(xs);
            pb13_.gph.push_back(me);
        }
    } else if (dm == "velocityGroup" && popBal_.on) {
        // The phase's size groups x = formFactor d^3, in increasing size
        // across all the velocity groups (phase order).
        const io::Dictionary* c = d.findDict("velocityGroupCoeffs");
        if (!c) throw std::runtime_error(d.sourceName() + ": " + ph.name + ": velocityGroupCoeffs not found");
        ph.velocityGroup = true;
        const std::string bal = c->get<std::string>("populationBalance");
        if (popBal_.phase < 0) {
            popBal_.phase = static_cast<int>(&ph - phases_.data());
            popBal_.name = bal;
        } else if (bal != popBal_.name) {
            io::refuse("populationBalance", d.sourceName() + ": " + ph.name + ": velocity groups of more than one " +
                                                "population balance are not implemented (" + popBal_.name + ", " + bal +
                                                ")");
        }
        const scalar ff = entryValue(*c, "formFactor");
        if (!popBal_.vgs.empty() && ff != popBal_.formFactor)
            io::refuse("populationBalance",
                       d.sourceName() + ": " + ph.name + ": velocity groups with different formFactors");
        popBal_.formFactor = ff;
        PopulationBalance::VelocityGroup vgr;
        vgr.phase = static_cast<int>(&ph - phases_.data());
        popBal_.vgs.push_back(std::move(vgr));
        for (const NamedDict& g : namedDictList(*c, "sizeGroups")) {
            PopulationBalance::Group gr;
            gr.name = g.name;
            gr.d = entryValue(g.dict, "d");
            gr.value = entryValue(g.dict, "value");
            gr.vg = static_cast<int>(popBal_.vgs.size()) - 1;
            gr.x = popBal_.formFactor * (gr.d * (gr.d * gr.d));
            if (!popBal_.groups.empty() && !(gr.x > popBal_.groups.back().x))
                throw std::runtime_error(d.sourceName() + ": " + ph.name +
                                         ": Size groups must be entered according to their representative size");
            popBal_.groups.push_back(std::move(gr));
        }
    } else {
        io::refuse("diameterModel",
                   d.sourceName() + ": " + ph.name + ": diameterModel " + dm +
                       (reacting_ ? " in reactingTwoPhaseEulerFoam cases is not implemented yet "
                                    "(constant, isothermal, linearTsub, IATE, residualDiameter; velocityGroup in "
                                    "populationBalanceTwoPhaseSystem)"
                                  : " is not implemented (constant, isothermal, IATE)"));
    }
    // The phase's momentum transport: laminar Stokes, or a RAS model of the
    // ones implemented for phases (the model is built once the fields are).
    // Stationary phases have none (and read no file).
    if (ph.stationary) {
        ph.turbProps = std::make_unique<io::TurbulenceProperties>();
        ph.turbProps->turbulence = false;
    } else {
        std::string f;
        for (const char* base : {"momentumTransport.", "turbulenceProperties."}) {
            const std::string c = case_.constantDir() + "/" + base + ph.name;
            if (io::fileExists(c)) {
                f = c;
                break;
            }
        }
        ph.turbProps = std::make_unique<io::TurbulenceProperties>(io::readTurbulencePropertiesFile(f, case_.dir()));
        const io::TurbulenceProperties& t = *ph.turbProps;
        const bool laminar = t.simulationType == "laminar" || !t.turbulence;
        if (laminar && !t.model.empty() && t.model != "Stokes")
            io::refuse("twoPhaseEulerFoamTurbulence",
                       f + ": laminar model " + t.model + " in twoPhaseEulerFoam cases is not implemented yet");
        const bool ras = t.simulationType == "RAS" &&
                         (t.model == "kEpsilon" || t.model == "kOmegaSST" || t.model == "kOmegaSSTSato" ||
                          t.model == "mixtureKEpsilon" || t.model == "phasePressure" || t.model == "kineticTheory" ||
                          t.model == "LaheyKEpsilon" || t.model == "continuousGasKEpsilon" ||
                          (t.model == "RNGkEpsilon" && io::foundationDialect()));
        const bool les = t.simulationType == "LES" &&
                         (t.model == "continuousGasKEqn" || t.model == "NicenoKEqn" || t.model == "Smagorinsky" ||
                          t.model == "SmagorinskyZhang" || t.model == "kEqn");
        if (!laminar && !ras && !les)
            io::refuse("twoPhaseEulerFoamTurbulence",
                       f + ": " + t.simulationType + " model " + t.model +
                           " in twoPhaseEulerFoam cases is not implemented yet "
                           "(laminar Stokes, the RAS kEpsilon, kOmegaSST, kOmegaSSTSato, "
                           "mixtureKEpsilon, LaheyKEpsilon, continuousGasKEpsilon, phasePressure and "
                           "kineticTheory, and the LES "
                           "Smagorinsky, "
                           "SmagorinskyZhang, continuousGasKEqn and NicenoKEqn "
                           "are)");
    }
}

void TwoPhaseEulerSolver::readInterfacialModels(const io::Dictionary& pp) {
    const std::string& n1 = phases_[0].name;
    const std::string& n2 = phases_[1].name;
    const std::string src = pp.sourceName();
    // Ordered pair index of "(a in b)": 0 for phase 1 in phase 2.
    const auto orderedIndex = [&](const PairEntry& p) {
        if (p.kind != "in") return -1;
        if (p.first == n1 && p.second == n2) return 0;
        if (p.first == n2 && p.second == n1) return 1;
        throw std::runtime_error(src + ": unknown phase pair (" + p.first + " in " + p.second + ")");
    };
    const auto isUnordered = [&](const PairEntry& p) {
        if (p.kind != "and") return false;
        if ((p.first == n1 && p.second == n2) || (p.first == n2 && p.second == n1)) return true;
        throw std::runtime_error(src + ": unknown phase pair (" + p.first + " and " + p.second + ")");
    };

    // Blending: default and per-model dictionaries.
    const io::Dictionary* bd = pp.findDict("blending");
    if (!bd) throw std::runtime_error(src + ": blending not found");
    const auto readBlending = [&](const io::Dictionary& d) {
        const std::string type = d.get<std::string>("type");
        if (type != "linear" && type != "none" && type != "hyperbolic")
            io::refuse("blendingMethod",
                       src + ": blending type " + type + " is not implemented (linear, hyperbolic, none)");
        Blending b;
        if (type == "hyperbolic") {
            b.hyperbolic = true;
            b.scale = entryValue(d, "transitionAlphaScale");
            for (int i = 0; i < 2; ++i)
                b.maxFull[i] = entryValue(d, std::string(reacting_ ? "minContinuousAlpha." : "maxDispersedAlpha.") +
                                                 phases_[static_cast<std::size_t>(i)].name);
            return b;
        }
        if (type == "none") {
            const std::string c = d.get<std::string>("continuousPhase");
            if (c != n1 && c != n2) throw std::runtime_error(src + ": blending: unknown continuousPhase " + c);
            b.none = true;
            // reacting: f1 weights "1 in 2" (phase 2 continuous), f2 "2 in 1".
            b.f1 = (reacting_ ? n2 == c : n2 != c) ? scalar(1) : scalar(0);
            b.f2 = n1 == c ? scalar(1) : scalar(0);
            return b;
        }
        if (reacting_) {
            // minFullyContinuousAlpha / minPartlyContinuousAlpha per phase
            // (kept in maxFull / maxPart).
            for (int i = 0; i < 2; ++i) {
                const std::string& n = phases_[static_cast<std::size_t>(i)].name;
                b.maxFull[i] = entryValue(d, "minFullyContinuousAlpha." + n);
                b.maxPart[i] = entryValue(d, "minPartlyContinuousAlpha." + n);
                if (b.maxFull[i] < b.maxPart[i])
                    throw std::runtime_error(src + ": blending: the fully continuous volume fraction of " + n +
                                             " is less than the partly continuous one");
            }
            return b;
        }
        for (int i = 0; i < 2; ++i) {
            const std::string& n = phases_[static_cast<std::size_t>(i)].name;
            b.maxFull[i] = entryValue(d, "maxFullyDispersedAlpha." + n);
            b.maxPart[i] = entryValue(d, "maxPartlyDispersedAlpha." + n);
            if (b.maxFull[i] > b.maxPart[i])
                throw std::runtime_error(src + ": blending: the fully dispersed volume fraction of " + n +
                                         " is greater than the partly dispersed one");
        }
        return b;
    };
    const io::Dictionary* def = bd->findDict("default");
    const char* modelNames[3] = {"drag", "virtualMass", "heatTransfer"};
    for (int m = 0; m < 3; ++m) {
        const io::Dictionary* d = bd->findDict(modelNames[m]);
        if (!d) d = def;
        if (!d) throw std::runtime_error(src + ": blending: no " + modelNames[m] + " or default method");
        blending_[static_cast<std::size_t>(m)] = readBlending(*d);
    }
    if (interfaceComposition_) {
        const io::Dictionary* d = bd->findDict("massTransfer");
        if (!d) d = def;
        if (!d) throw std::runtime_error(src + ": blending: no massTransfer or default method");
        blending_[6] = readBlending(*d);
    }
    // Lift, wall lubrication and turbulent dispersion: their own method or
    // the default (needed only when the model table has entries).
    const char* forceNames[3] = {"lift", "wallLubrication", "turbulentDispersion"};
    std::array<bool, 3> forceBlending{false, false, false};
    for (int m = 0; m < 3; ++m) {
        const io::Dictionary* d = bd->findDict(forceNames[m]);
        if (!d) d = def;
        if (!d) continue;
        blending_[static_cast<std::size_t>(3 + m)] = readBlending(*d);
        forceBlending[static_cast<std::size_t>(m)] = true;
    }
    // Phase transfer (blending_[7]): its own method or the default, when the
    // table has models.
    if (reacting_ && pp.findEntry("phaseTransfer")) {
        bool any = false;
        for (const PairEntry& p : pairTable(pp, "phaseTransfer", false))
            any = any || p.dict.get<std::string>("type") != "none";
        const io::Dictionary* d = bd->findDict("phaseTransfer");
        if (!d) d = def;
        if (any && !d) throw std::runtime_error(src + ": blending: no phaseTransfer or default method");
        if (any) blending_[7] = readBlending(*d);
    }

    // Surface tension (IATE, Eotvos numbers) and the aspect ratio (Tomiyama
    // lift).
    if (reacting_) {
        // surfaceTension ((a and b) { type constant; sigma ...; })
        if (pp.findEntry("surfaceTension"))
            for (const PairEntry& p : pairTable(pp, "surfaceTension", false)) {
                const std::string type = p.dict.get<std::string>("type");
                if (type != "constant")
                    io::refuse("surfaceTensionModel",
                               src + ": surface tension model " + type + " is not implemented (constant)");
                sigma_ = entryValue(p.dict, "sigma");
            }
    } else {
        for (const PairEntry& p : pairTable(pp, "sigma", true)) sigma_ = static_cast<scalar>(p.value);
    }
    for (const PairEntry& p : pairTable(pp, "aspectRatio", false)) {
        const int k = orderedIndex(p);
        aspect_[static_cast<std::size_t>(k)] = readAspectModel(src, p.dict, "(" + p.first + " in " + p.second + ")");
    }

    const auto noSwarm = [&](const io::Dictionary& d) {
        if (const io::Dictionary* s = d.findDict("swarmCorrection")) {
            const std::string t = s->get<std::string>("type");
            if (t != "none")
                io::refuse("swarmCorrection", src + ": swarm correction " + t + " is not implemented (none)");
        }
    };
    for (const PairEntry& p : pairTable(pp, "drag", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (isUnordered(p)) {
            if (type != "segregated")
                io::refuse("dragModel", src + ": drag model " + type + " for (" + p.first + " and " + p.second +
                                            ") is not implemented (segregated)");
            segregated_ = true;
            // residualAlpha: the laminar tutorial gives one, the RAS one does
            // not; OpenFOAM's segregated model uses the phases' instead.
            if (p.dict.findEntry("residualAlpha")) (void)entryValue(p.dict, "residualAlpha");
            segM_ = entryValue(p.dict, "m");
            segN_ = entryValue(p.dict, "n");
            noSwarm(p.dict);
            continue;
        }
        const int k = orderedIndex(p);
        drag_[static_cast<std::size_t>(k)] = readDragModel(src, p.dict, "(" + p.first + " in " + p.second + ")", k);
    }
    for (int k = 0; k < 2; ++k)
        if (drag_[static_cast<std::size_t>(k)].present && drag_[static_cast<std::size_t>(k)].type == 9 &&
            aspect_[static_cast<std::size_t>(k)].type < 0)
            throw std::runtime_error(src + ": TomiyamaAnalytic drag: no aspect ratio model for (" +
                                     phases_[static_cast<std::size_t>(k)].name + " in " +
                                     phases_[static_cast<std::size_t>(1 - k)].name + ")");
    for (const PairEntry& p : pairTable(pp, "virtualMass", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (isUnordered(p) || (type != "constantCoefficient" && type != "Lamb"))
            io::refuse("virtualMassModel", src + ": virtual mass model " + type + " for (" + p.first + " " + p.kind +
                                               " " + p.second +
                                               ") is not implemented (constantCoefficient, Lamb for "
                                               "an ordered pair)");
        const int k = orderedIndex(p);
        vmPresent_[static_cast<std::size_t>(k)] = true;
        vmLamb_[static_cast<std::size_t>(k)] = type == "Lamb";
        if (type == "Lamb") {
            if (aspect_[static_cast<std::size_t>(k)].type < 0)
                throw std::runtime_error(src + ": Lamb virtual mass: no aspect ratio model for (" + p.first + " in " +
                                         p.second + ")");
        } else {
            Cvm_[static_cast<std::size_t>(k)] = entryValue(p.dict, "Cvm");
        }
    }
    // Two-resistance heat transfer (thermal phase change): heatTransfer.<phase>
    // tables, the saturation model and the interfacial mass transfer.
    if (thermalPhaseChange_) {
        readThermalPhaseChange(pp, src);
        // interfaceComposition (InterfaceCompositionPhaseChange systems) is
        // not read by thermal phase change systems.
        if (interfaceComposition_)
            readInterfaceComposition(pp, src);
        else
            (void)pp.findEntry("interfaceComposition");
    }
    for (const PairEntry& p : thermalPhaseChange_ ? std::vector<PairEntry>{} : pairTable(pp, "heatTransfer", false)) {
        const std::string type = p.dict.get<std::string>("type");
        const int ht = type == "RanzMarshall"              ? 0
                       : type == "spherical"               ? 1
                       : type == "constantNu" && reacting_ ? 2
                                                           : -1;
        if (isUnordered(p) || ht < 0)
            io::refuse("heatTransferModel", src + ": heat transfer model " + type + " for (" + p.first + " " + p.kind +
                                                " " + p.second + ") is not implemented (RanzMarshall, spherical" +
                                                (reacting_ ? ", constantNu" : "") + " for an ordered pair)");
        const int k = orderedIndex(p);
        htPresent_[static_cast<std::size_t>(k)] = true;
        htType_[static_cast<std::size_t>(k)] = ht;
        if (ht == 2) htNu_[static_cast<std::size_t>(k)] = entryValue(p.dict, "Nu");
        htResidualAlpha_[static_cast<std::size_t>(k)] = p.dict.findEntry("residualAlpha")
                                                            ? entryValue(p.dict, "residualAlpha")
                                                            : phases_[static_cast<std::size_t>(k)].residualAlpha;
    }
    // v1912's twoPhaseEulerFoam never reads phaseTransfer (the RAS
    // fluidisedBed tutorial has an empty one); an entry there changes
    // nothing, so it is accepted as OpenFOAM does.
    (void)pp.findEntry("phaseTransfer");
    // Lift: constantCoefficient (Cl), Tomiyama; reacting cases also
    // LegendreMagnaudet (residualRe), Moraga and wallDamped (lift { },
    // wallDamping { type none|linear|cosine|sine; Cd }).
    // Wall lubrication: Antal (Cw1, Cw2), Frank (Cwd, Cwc, p),
    // Tomiyama (v1912 reads its D from "Cwd").
    // Turbulent dispersion: constantCoefficient (Ctd), LopezDeBertodano (Ctd),
    // Burns (sigma, residualAlpha), Gosman (sigma).
    const auto forceTable = [&](int which, const char* key, std::array<ForceModel, 2>& out,
                                const std::vector<std::string>& types) {
        for (const PairEntry& p : pairTable(pp, key, false)) {
            const std::string type = p.dict.get<std::string>("type");
            if (type == "none") continue;
            int t = -1;
            for (std::size_t j = 0; j < types.size(); ++j)
                if (types[j] == type) t = static_cast<int>(j);
            std::string list;
            for (const auto& n : types) list += (list.empty() ? "" : ", ") + n;
            if (isUnordered(p) || t < 0)
                io::refuse(std::string(key) + "Model", src + ": " + key + " model " + type + " for (" + p.first + " " +
                                                           p.kind + " " + p.second + ") is not implemented (" + list +
                                                           " for an ordered pair)");
            if (!forceBlending[static_cast<std::size_t>(which)])
                throw std::runtime_error(src + ": blending: no " + key + " or default method");
            const int k = orderedIndex(p);
            ForceModel& m = out[static_cast<std::size_t>(k)];
            m.present = true;
            m.type = t;
            const std::string& disp = phases_[static_cast<std::size_t>(k)].name;
            if (which == 0) {
                readLiftModel(src, p.dict, m, t, aspect_[static_cast<std::size_t>(k)].type >= 0,
                              "(" + disp + " in " + p.second + ")");
            } else if (which == 1) {
                if (t == 0) {
                    m.c1 = entryValue(p.dict, "Cw1");
                    m.c2 = entryValue(p.dict, "Cw2");
                } else if (t == 1) {
                    m.c1 = entryValue(p.dict, "Cwd");
                    m.c2 = entryValue(p.dict, "Cwc");
                    m.c3 = entryValue(p.dict, "p");
                } else {
                    m.c1 = entryValue(p.dict, "Cwd");
                }
            } else {
                if (t <= 1) {
                    m.c1 = entryValue(p.dict, "Ctd");
                } else {
                    m.c1 = entryValue(p.dict, "sigma");
                    if (t == 2)
                        m.c2 = p.dict.findEntry("residualAlpha") ? entryValue(p.dict, "residualAlpha")
                                                                 : phases_[static_cast<std::size_t>(k)].residualAlpha;
                    if (!drag_[static_cast<std::size_t>(k)].present)
                        throw std::runtime_error(src + ": " + type + " turbulent dispersion needs a drag model for (" +
                                                 disp + " in " + p.second + ")");
                }
            }
        }
    };
    if (reacting_) {
        const euler::PairOrientation po =
            thermalPhaseChange_
                ? euler::reactingPairOrientation(pp, {phases_[0].name, phases_[1].name}, interfaceComposition_)
                : euler::reactingPairOrientation(pp);
        const std::string k = euler::PairOrientation::key(phases_[0].name, phases_[1].name);
        const auto st = po.stored.find(k);
        if (thermalPhaseChange_) {
            // phasePair::name(): phase1 + "And" + Phase2 of the stored pair.
            pcp().a = st != po.stored.end() && st->second != phases_[0].name ? 1 : 0;
            pcp().b = 1 - pcp().a;
            // The side models were read with phase 0 first.
            if (pcp().a == 1) {
                auto& sd = pcp().side;
                std::swap(sd[0], sd[1]);
                std::swap(sd[0][0], sd[0][1]);
                std::swap(sd[1][0], sd[1][1]);
                auto& sm = pcp().sideMT;
                std::swap(sm[0], sm[1]);
                std::swap(sm[0][0], sm[0][1]);
                std::swap(sm[1][0], sm[1][1]);
            }
            std::string n2 = phases_[static_cast<std::size_t>(pcp().b)].name;
            if (!n2.empty()) n2[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(n2[0])));
            pcp().name = phases_[static_cast<std::size_t>(pcp().a)].name + "And" + n2;
        }
        for (int w = 0; w < 3; ++w) {
            const auto tb = po.blended.find(w == 0 ? "lift" : w == 1 ? "wallLubrication" : "turbulentDispersion");
            if (tb == po.blended.end() || st == po.stored.end()) continue;
            const auto bl = tb->second.find(k);
            if (bl == tb->second.end()) continue;
            forceFixedPhase_[static_cast<std::size_t>(w)] = bl->second == phases_[0].name ? 0 : 1;
            forceSign_[static_cast<std::size_t>(w)] = bl->second == st->second ? scalar(1) : scalar(-1);
        }
        // The dispersion fluxes use the stored pair's first phase fraction.
        if (st != po.stored.end()) tdStoredSecond_ = st->second != phases_[0].name;
    }
    if (reacting_)
        forceTable(0, "lift", lift_, {"constantCoefficient", "Tomiyama", "LegendreMagnaudet", "Moraga", "wallDamped"});
    else
        forceTable(0, "lift", lift_, {"constantCoefficient", "Tomiyama"});
    forceTable(1, "wallLubrication", wallLub_, {"Antal", "Frank", "Tomiyama"});
    forceTable(2, "turbulentDispersion", turbDisp_, {"constantCoefficient", "LopezDeBertodano", "Burns", "Gosman"});
}

void TwoPhaseEulerSolver::readLiftModel(const std::string& src, const io::Dictionary& d, ForceModel& m, int t,
                                        bool hasAspectRatio, const std::string& pair) {
    if (t == 0) m.c1 = entryValue(d, "Cl");
    if (t == 1 && !hasAspectRatio) throw std::runtime_error(src + ": Tomiyama lift: no aspect ratio model for " + pair);
    if (t == 2 || t == 5) m.c2 = entryValue(d, "residualRe");
    if (t != 4) return;
    const io::Dictionary* inner = d.findDict("lift");
    const io::Dictionary* damp = d.findDict("wallDamping");
    if (!inner || !damp) throw std::runtime_error(src + ": wallDamped lift " + pair + " needs lift and wallDamping");
    const std::string it = inner->get<std::string>("type");
    const std::vector<std::string> types = {"constantCoefficient", "Tomiyama", "LegendreMagnaudet", "Moraga"};
    m.inner = -1;
    for (std::size_t j = 0; j < types.size(); ++j)
        if (types[j] == it) m.inner = static_cast<int>(j);
    if (m.inner < 0)
        io::refuse("liftModel", src + ": wallDamped lift " + pair + ": lift model " + it +
                                    " is not implemented (constantCoefficient, Tomiyama, LegendreMagnaudet, Moraga)");
    ForceModel innerModel;
    readLiftModel(src, *inner, innerModel, m.inner, hasAspectRatio, pair);
    m.c1 = innerModel.c1;
    m.c2 = innerModel.c2;
    const std::string dt = damp->get<std::string>("type");
    const std::vector<std::string> dts = {"none", "linear", "cosine", "sine"};
    m.damping = -1;
    for (std::size_t j = 0; j < dts.size(); ++j)
        if (dts[j] == dt) m.damping = static_cast<int>(j);
    if (m.damping < 0)
        io::refuse("wallDampingModel",
                   src + ": wall damping model " + dt + " is not implemented (none, linear, cosine, sine)");
    if (m.damping > 0) {
        m.c4 = entryValue(*damp, "Cd");
        if (io::foundationDialect()) {
            m.zeroWallDist = static_cast<scalar>(damp->getOrDefault<double>("zeroWallDist", 0));
            m.zeroNearWall = damp->getOrDefault<bool>("zeroInNearWallCells", false);
        }
    }
}

void TwoPhaseEulerSolver::initFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();

    // OpenFOAM Foundation: p = p_rgh + rho gh + pRef, pRef from constant/pRef.
    if (io::foundationDialect()) {
        const std::string f = case_.constantDir() + "/pRef";
        if (io::fileExists(f)) {
            const io::Dictionary d = io::readDictionary(f, case_.parseOptions());
            io::notices().watch(d, f, {{"dimensions", io::UnreadLevel::silent}});
            foundationPRef_ = static_cast<scalar>(d.get<double>("value"));
        }
    }
    log_ << "Reading field p\n\n";
    pData_ = case_.readField("p", startTimeName_);
    pStatic_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pData_));
    ctx_->registry().add(*pStatic_);

    for (std::size_t i = 0; i < phases_.size(); ++i) {
        Phase& ph = phases_[i];
        const std::string an = "alpha." + ph.name;
        if (case_.hasField(an, startTimeName_)) {
            ph.alphaData = case_.readField(an, startTimeName_);
            ph.alphaFromFile = true;
            ph.alpha = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ph.alphaData));
        } else {
            ph.alpha = std::make_unique<fv::volScalarField>(calculated(ctx, an));
        }
        ctx_->registry().add(*ph.alpha);
        if (ph.iate) {
            const std::string kn = "kappai." + ph.name;
            ph.kappaiData = case_.readField(kn, startTimeName_);
            ph.kappai = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ph.kappaiData));
            ctx_->registry().add(*ph.kappai);
            ph.dIate = std::make_unique<fv::volScalarField>(calculated(ctx, "d." + ph.name));
            iateDsm(static_cast<int>(i), *ph.dIate);
        }
        if (ph.velocityGroup && pb13_.on && static_cast<int>(i) == pb13_.vgs.back()) initPopBal13();
        if (ph.velocityGroup && !pb13_.on)
            for (std::size_t g = 0; g < popBal_.vgs.size(); ++g)
                if (popBal_.vgs[g].phase == static_cast<int>(i)) initPopulationBalance(static_cast<int>(g));
        if (ph.stationary) {
            // StationaryPhaseModel: U, phi, alphaPhi and alphaRhoPhi are zero
            // fields (not read, not written).
            ph.U = std::make_unique<fv::volVectorField>(calculatedV(ctx, "U." + ph.name));
        } else {
            log_ << "Reading field U." << ph.name << "\n\n";
            ph.UData = case_.readField("U." + ph.name, startTimeName_);
            ph.U = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, ph.UData));
            ctx_->registry().add(*ph.U);
        }
        // phi.<phase>: read, or flux(U) with fixed values where U is fixed,
        // slip or partialSlip (and types derived from it, as OpenFOAM tests isA).
        {
            std::vector<scalar> fixed(static_cast<std::size_t>(nb), scalar(0));
            for (label p = 0; p < ph.U->nPatches(); ++p) {
                const fv::PatchField<Vec3>& pf = ph.U->patchField(p);
                const std::string t = pf.type();
                const bool fv = t == "slip" || dynamic_cast<const fv::PartialSlipPatchField*>(&pf) != nullptr ||
                                (pf.fixesValue() && !pf.assignable() && t != "calculated");
                if (!fv) continue;
                for (label k = 0; k < pf.size(); ++k) fixed[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
            }
            ph.phiFixed = Array<scalar>(fixed);
        }
        const std::string phiName = "phi." + ph.name;
        ph.phi = std::make_unique<fv::surfaceScalarField>(ctx, phiName, scalar(0));
        if (ph.stationary) {
            // zero
        } else if (case_.hasField(phiName, startTimeName_)) {
            log_ << "Reading face flux field " << phiName << "\n\n";
            ph.phi->values() = makeSurfaceField(ctx, case_.readField(phiName, startTimeName_)).values().clone();
        } else {
            log_ << "Calculating face flux field " << phiName << "\n\n";
            ph.phi->values() = fv::fvc::flux(*ph.U).values().clone();
        }
        ctx_->registry().add(*ph.phi);
        ph.alphaPhi = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi." + ph.name, scalar(0));
        ph.alphaRhoPhi = std::make_unique<fv::surfaceScalarField>(ctx, "alphaRhoPhi." + ph.name, scalar(0));
        // (function objects read them: surfaceFieldValue weightField)
        ctx_->registry().add(*ph.alphaPhi);
        ctx_->registry().add(*ph.alphaRhoPhi);

        thermo::ThermoSettings s = thermo::readThermophysicalProperties(case_, ph.name);
        if (s.type != "heRhoThermo" && !(ph.solidThermal && s.type == "heSolidThermo"))
            io::refuse("thermophysicalProperties", s.file + ": type " + s.type +
                                                       " is not implemented for twoPhaseEulerFoam phases "
                                                       "(heRhoThermo)");
        if (reacting_) ph.pressureWorkAlphaLimit = s.dict.getOrDefault<scalar>("pressureWorkAlphaLimit", scalar(0));
        io::FieldData td = case_.readField("T." + ph.name, startTimeName_);
        // A pureMixture ignores a species list, its inert specie and the
        // species' dictionaries (bubbleColumnEvaporating's liquid has them).
        if (s.species.empty()) {
            (void)s.dict.findEntry("inertSpecie");
            (void)s.dict.findEntry("defaultSpecie");
            if (s.dict.findEntry("species"))
                for (const std::string& n : s.dict.get<std::vector<std::string>>("species"))
                    if (const io::Entry* e = s.dict.findEntry(n)) {
                        // the whole specie dictionary, as nothing reads it
                        std::vector<const io::Entry*> stack{e};
                        while (!stack.empty()) {
                            const io::Entry* x = stack.back();
                            stack.pop_back();
                            x->markUsed();
                            if (x->isDict())
                                for (const io::Entry* y : x->dict().entries()) stack.push_back(y);
                        }
                    }
        }
        // multiComponentMixture: <specie>.<phase> files, else Ydefault.<phase>
        // (time directory, constant, 0).
        std::vector<io::FieldData> Yd;
        if (s.species.empty() == ph.multiComponent)
            io::refuse("reactingPhaseModel",
                       s.file + ": " +
                           (ph.multiComponent ? "multiComponentPhaseModel needs a multi-component mixture"
                                              : "a multi-component mixture needs multiComponentPhaseModel"));
        for (const std::string& sp : s.species) {
            const std::string n = sp + "." + ph.name;
            io::FieldData f;
            if (case_.hasField(n, startTimeName_)) {
                f = case_.readField(n, startTimeName_);
            } else {
                const std::string yd = "Ydefault." + ph.name;
                if (case_.hasField(yd, startTimeName_))
                    f = case_.readField(yd, startTimeName_);
                else if (case_.hasField(yd, "constant"))
                    f = case_.readField(yd, "constant");
                else
                    f = case_.readField(yd, "0");
            }
            f.name = n;
            Yd.push_back(std::move(f));
        }
        const std::string inertName = s.inertSpecie;
        ph.thermo = std::make_unique<thermo::FluidThermo>(ctx, std::move(s), std::move(td), *pStatic_, std::move(Yd));
        if (ph.multiComponent) {
            ph.inert = ph.thermo->inertIndex();
            if (!inertName.empty() && ph.inert < 0)
                throw std::runtime_error("inertSpecie " + inertName + " is not a specie of phase " + ph.name);
        }
        if (ph.reactingPhase) {
            // reactingPhaseModel: combustionModel::New(thermo, turbulence)
            // from combustionProperties.<phase> and chemistryProperties.<phase>.
            ph.chem = thermo::readChemistrySettings(case_, true, ph.name);
            if (ph.chem.on) ph.chemistry = std::make_unique<thermo::Chemistry>(ctx, *ph.thermo, ph.chem);
            const std::string& cm = ph.chem.combustionModel;
            if (cm == "PaSR" || cm == "EDC") {
                if (!ph.chemistry)
                    io::refuse("combustionModel",
                               "phase " + ph.name + ": combustionModel " + cm + " with the chemistry off");
                // (OpenFOAM 13: PaSR:kappa.<phase>)
                ph.combustionKappa = std::make_unique<fv::volScalarField>(
                    ctx,
                    cm + (io::foundationDialect() ? std::string(":kappa.") : "<rhoReactionThermo>:kappa.") + ph.name,
                    scalar(0), "calculated");
            }
            zeroedArrayS(ph.Qdot, nc);
            if (io::foundationDialect()) {
                // the combustion model's Qdot, for the Qdot function object
                ph.QdotField = std::make_unique<fv::volScalarField>(ctx, "Qdot." + ph.name, scalar(0), "calculated");
                ctx_->registry().add(*ph.QdotField);
            }
        }
        ph.K = std::make_unique<fv::volScalarField>(calculated(ctx, "K." + ph.name));
        zeroedArrayS(ph.contErr, nc);
        ph.DDtU = Array<Vec3>(nc);
    }
    // populationBalanceModel's constructor ends with correct(): the
    // mixture fields of several velocity groups from the start values.
    if (pb13_.on) popBal13Mixture();
    (void)nf;
    (void)ni;
    (void)v;

    // fluid.phi from the phases' fluxes, before alpha2 = 1 - alpha1 (as
    // OpenFOAM's twoPhaseSystem constructor).
    mixtureFlux();

    if (!reacting_ && case_.hasField("dgdt", startTimeName_)) {
        dgdtData_ = case_.readField("dgdt", startTimeName_);
        const fv::volScalarField g = makeVolField<scalar>(ctx, dgdtData_);
        dgdt_ = g.internal().clone();
    } else {
        zeroedArrayS(dgdt_, nc);
    }

    // alpha2 = 1 - alpha1 (reactingMultiphaseEulerFoam reads both).
    if (!multiphaseSystem_) {
        const SP a1 = rd(*phases_[0].alpha);
        Array<scalar> tb(nb);
        const SW a2 = {phases_[1].alpha->internal().data(), tb.data()};
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { a2(k, b) = scalar(1) - a1(k, b); });
        assignBoundary(*phases_[1].alpha, tb);
    }
    for (std::size_t i = 0; i < (multiphaseSystem_ ? phases_.size() : 1u); ++i) {
        Phase& ph = phases_[i];
        if (multiphaseSystem_ && !ph.alphaFromFile)
            throw std::runtime_error("reactingMultiphaseEulerFoam: no alpha." + ph.name + " in " + startTimeName_);
        ph.alpha0 = ph.alpha->internal().clone();
        ph.alpha0B = ph.alpha->boundary().clone();
        ph.hasAlpha0 = true;
        // OpenFOAM 13 creates alpha's old level when the first phase-fraction
        // solution asks for it, after that solution has evaluated the patches
        // (an inletOutlet outlet then holds the cells' values, not the
        // file's); faceMomentum's A and phiH take its patch values.
        ph.alpha0Lazy = io::foundationCompressibleForms() && reacting_ && ph.alphaFromFile;
    }
    // The phase densities, as conditions look them up (thermo:rho.<phase>),
    // and temperatures (copiedFixedValue); fixedMultiPhaseHeatFlux walls
    // take the phase sums from the solver.
    if (reacting_) {
        for (Phase& ph : phases_) {
            ctx_->registry().add("thermo:rho." + ph.name, *ph.thermo->rhoField());
            // OpenFOAM Foundation names the phase density rho.<phase>.
            if (io::foundationDialect()) ctx_->registry().add("rho." + ph.name, *ph.thermo->rhoField());
            ctx_->registry().add("T." + ph.name, ph.thermo->T());
            // OpenFOAM 13's energy field h.<phase> / e.<phase> (function
            // objects read it).
            if (io::foundationDialect())
                ctx_->registry().add(thermo::energyName(ph.thermo->properties()) + "." + ph.name, ph.thermo->he());
            // OpenFOAM 13's stored thermo fields mu.<phase>, psi.<phase> and
            // kappa.<phase> (writeObjects writes them).
            if (io::foundationDialect()) {
                ctx_->registry().add("mu." + ph.name, ph.thermo->mu());
                ctx_->registry().add("psi." + ph.name, ph.thermo->psi());
                thermo::FluidThermo* th = ph.thermo.get();
                const std::string kn = "kappa." + ph.name;
                ctx_->registry().addComputed(kn, [this, th, kn]() -> const fv::volScalarField* {
                    auto& k = of13PhaseKappa_[kn];
                    if (!k) k = std::make_unique<fv::volScalarField>(*ctx_, kn, scalar(0), "calculated");
                    th->kappaInto(*k);
                    return k.get();
                });
            }
            // OpenFOAM 13: the phase species (<specie>.<phase>), which
            // function objects (sets, probes) read.
            if (io::foundationDialect())
                for (label k = 0; k < ph.thermo->nSpecies(); ++k) ctx_->registry().add(ph.thermo->Y(k));
        }
        for (int i = 0; i < nPhases(); ++i) {
            fv::volScalarField& T = phases_[static_cast<std::size_t>(i)].thermo->T();
            for (label p = 0; p < T.nPatches(); ++p)
                if (auto* hf = dynamic_cast<fv::FixedMultiPhaseHeatFluxPatchField*>(&T.patchField(p)))
                    hf->update = [this, i](fv::FixedMultiPhaseHeatFluxPatchField& pf) { multiPhaseHeatFlux(i, pf); };
        }
    }

    rho_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rho"));
    mixtureDensity();
    ctx_->registry().add(*rho_);
    mixtureVelocity();
    for (int i = 0; i < nPhases(); ++i) updateKineticEnergy(i);
    // createDDtU.H (the time derivative is zero at the start; no MRF
    // acceleration there, unlike DDtU.H).
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        ph.U->storeOldTime();
        // reactingEulerFoam has no createDDtU: its DUDt is first evaluated
        // with the virtual mass (with Crank-Nicolson, ddt0(U) must not
        // exist before the first step).
        // (OpenFOAM 13 cases without virtual mass have no div(phi.<phase>,U)
        // scheme: DDtU is only for the virtual mass.)
        bool vm = !io::foundationDialect();
        for (const MPair& pr : mpairs_)
            if ((pr.a == i || pr.b == i) && (pr.vm[0] || pr.vm[1])) vm = true;
        if (!(reacting_ && cn_) && vm) substantiveDerivative(i, false);
    }
    readAlphaSettings();
    // TwoResistanceHeatTransferPhaseSystem: the initial interface
    // temperature, as if there were no mass transfer.
    if (thermalPhaseChange_) {
        ctorDiameters_ = true;
        initInterfaceThermo();
        ctorDiameters_ = false;
    }
}

void TwoPhaseEulerSolver::readAlphaSettings() {
    const std::string an = phases_[0].alpha->name();
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), an);
    // OpenFOAM Foundation: both optional (1).
    const bool foundation = io::foundationDialect();
    if (foundation) {
        // OpenFOAM 13 may give the sub-cycles as a function of the Courant
        // number (nSubCycles polynomial (...)): only its own steps read it
        // (of13ReadControls); the v1912 steps refuse it.
        try {
            nAlphaSubCycles_ = ad.getOrDefault<label>("nAlphaSubCycles", 1);
        } catch (const std::exception&) {
            nAlphaSubCycles_ = 1;
            alphaSubCyclesFunction_ = true;
        }
    } else {
        nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    }
    nAlphaCorr_ = foundation ? ad.getOrDefault<label>("nAlphaCorr", 1) : ad.get<label>("nAlphaCorr");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    implicitPhasePressure_ = ad.getOrDefault<bool>("implicitPhasePressure", false);
    // reactingEulerFoam reads the switch from each phase's fraction solver
    // dictionary and applies it only when both phases have it.
    if (reacting_)
        implicitPhasePressure_ = implicitPhasePressure_ && io::solverDict(case_.fvSolution(), phases_[1].alpha->name())
                                                               .getOrDefault<bool>("implicitPhasePressure", false);
    mulesControls_ = fv::mules::readControls(ad, false);
}

// ============================================================== properties

void TwoPhaseEulerSolver::phaseDiameter(int i, fv::volScalarField& d) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const SW o = wr(d);
    if (ph.iate || ph.velocityGroup) {
        const SP x = rd(*ph.dIate);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = x(k, b); });
        return;
    }
    if (ph.linearTsub && ph.dStored) {
        const SP x = rd(*ph.dStored);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = x(k, b); });
        return;
    }
    if (ph.linearTsub) {
        // d_ starts at d1.
        const scalar dc = ph.tsubD1;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = dc; });
        return;
    }
    if (ph.residualDiameter) {
        // pos0(alpha - residualAlpha) d + neg(alpha - residualAlpha) dResidual
        const SP a = rd(*ph.alpha);
        const scalar dc = ph.d, dr = ph.dResidual, ra = ph.residualAlpha;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) - ra >= 0 ? dc : dr; });
        return;
    }
    if (!ph.isothermal) {
        const scalar dc = ph.d;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = dc; });
        return;
    }
    if (ph.dStored) {
        const SP x = rd(*ph.dStored);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = x(k, b); });
        return;
    }
    if ((ctorDiameters_ && reacting_) || (of13_ && !diametersCorrected_)) {
        // (OpenFOAM 13's isothermal d is d0 until the first fluid.correct()
        // too: the first outer corrector's fvModels.correct() comes before
        // it)
        // The reacting isothermal model stores d (NO_READ, initialised to
        // d0) and sets d0 (p0/p)^(1/3) only at the first fluid.correct(): the
        // constructor's interface temperature sees d0, also on a restart
        // where p is not p0.
        const scalar dc = ph.d0;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = dc; });
        return;
    }
    // d0 cbrt(p0/p)
    const SP p = rd(*pStatic_);
    const scalar d0 = ph.d0, p0 = ph.p0;
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = d0 * cbrtS(p0 / p(k, b)); });
}

// ================================================================== IATE

void TwoPhaseEulerSolver::iateDsm(int i, fv::volScalarField& d) const {
    // max(6/max(kappai, 6/dMax), dMin), cells and boundary faces.
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const SP k = rd(*ph.kappai);
    const SW o = wr(d);
    const scalar sixByDMax = scalar(6) / ph.dMax, dMin = ph.dMin;
    cellsAndFaces(*ctx_, VELA_LAMBDA(label c, bool b) { o(c, b) = maxS(scalar(6) / maxS(k(c, b), sixByDMax), dMin); });
}

void TwoPhaseEulerSolver::iateSource(int i, Array<scalar>& R) const {
    // R = (1/3)/max(average(alpha + alpha0), residualAlpha) (ddt(alpha) +
    // div(alphaPhi)) - the sources' R; of the sources only the wake
    // entrainment coalescence acts in v1912:
    //   -12/(36 pi) Cwe cbrt(CD) alpha kappai Ur,
    //   Ur = sqrt(2) (sigma |g| (rho_c - rho)/rho_c^2)^(1/4) max(1 - alpha, 0)^1.75,
    //   CD = max(min(16/Re (1 + 0.15 Re^0.687), 48/Re), 8 Eo/(3 (Eo + 4))),
    //   Re = max(Ur d/nu_c, 1e-3), Eo = |g| d^2 (rho_c - rho)/sigma.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    const auto divAP = fv::fvc::div(*ph.alphaPhi);
    const scalar* dap = divAP.internal().data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* ab = ph.alpha->boundary().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* a0b = ph.alpha0B.data();
    const scalar rdt = static_cast<scalar>(1.0 / time_->deltaT());
    const scalar resA = ph.iateResidualAlpha;
    R = Array<scalar>(nc);
    scalar* r = R.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            // fvc::average of the linear face values of alpha + alpha0
            scalar s = 0, m = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                scalar val;
                if (f < v.m.nInternalFaces) {
                    const label o = v.m.owner[f], n = v.m.neighbour[f];
                    const scalar w = v.m.weights[f];
                    val = w * ((a[o] + a0[o]) - (a[n] + a0[n])) + (a[n] + a0[n]);
                } else {
                    const label b = f - v.m.nInternalFaces;
                    if (v.boundaryActive[b] == 0) continue;
                    val = ab[b] + a0b[b];
                }
                s += v.m.magSf[f] * val;
                m += v.m.magSf[f];
            }
            const scalar ddt = rdt * (a[c] - a0[c]);
            r[c] = (scalar(1.0 / 3.0) / maxS(s / m, resA)) * (ddt + dap[c]);
        });
    if (!ph.iateWake) return;
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseNu(1 - i, nuc);
    const scalar* nu = nuc.internal().data();
    const scalar* rho = ph.thermo->rhoField()->internal().data();
    const scalar* rhoc = po.thermo->rhoField()->internal().data();
    const scalar* d = ph.dIate->internal().data();
    const scalar* kap = ph.kappai->internal().data();
    const scalar magG = magV(g_), sigma = sigma_;
    const scalar c0 = static_cast<scalar>((-12) * (1.0 / (36 * 3.14159265358979323846))) * ph.Cwe;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar x = sigma * magG * (rhoc[c] - rho[c]) / (rhoc[c] * rhoc[c]);
            const scalar Ur = std::sqrt(scalar(2.0)) * std::sqrt(std::sqrt(x)) *
                              powS(maxS(scalar(1) - a[c], scalar(0)), scalar(1.75));
            const scalar Re = maxS(Ur * d[c] / nu[c], scalar(1.0e-3));
            const scalar Eo = magG * (d[c] * d[c]) * (rhoc[c] - rho[c]) / sigma;
            const scalar CD =
                maxS(minS((scalar(16) / Re) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))), scalar(48) / Re),
                     scalar(8) * Eo / (scalar(3) * (Eo + scalar(4))));
            const scalar wake = c0 * std::cbrt(CD) * (a[c] * kap[c]) * Ur;
            r[c] = r[c] - wake;
        });
}

void TwoPhaseEulerSolver::correctIATE(int i, bool finalIter) {
    // ddt(kappai) + div(phi, kappai) - Sp(div(phi), kappai) == -SuSp(R, kappai),
    // then d = dsm().
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    fv::volScalarField& k = *ph.kappai;
    Array<scalar> R;
    iateSource(i, R);
    const std::string n = k.name();
    fv::fvScalarMatrix M = fv::fvm::ddt(k, static_cast<scalar>(time_->deltaT()), schemes_.ddt("ddt(" + n + ")"),
                                        static_cast<scalar>(time_->deltaT0()));
    const fv::DivScheme kds = schemes_.div("div(" + ph.phi->name() + "," + n + ")");
    M += fv::fvm::div(*ph.phi, k, kds, schemes_.divGrad(kds, n));
    {
        const auto dp = fv::fvc::div(*ph.phi);
        Array<scalar> sp = dp.internal().clone();
        scalar* s = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { s[c] = -s[c]; });
        M.addSp(sp);
    }
    M.addSuSp(R);
    const double relax = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
    if (relax > 0) M.relax(static_cast<scalar>(relax));
    logSolve(M.solve(linearSolver(finalIter ? n + "Final" : n)));
    iateDsm(i, *ph.dIate);
}

void TwoPhaseEulerSolver::phaseNu(int i, fv::volScalarField& nu) const {
    const thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(i)].thermo;
    const SP mu = rd(th.mu());
    const SP rho = rd(*th.rhoField());
    const SW o = wr(nu);
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = mu(k, b) / rho(k, b); });
}

void TwoPhaseEulerSolver::phaseCp(int i, fv::volScalarField& cp, bool cpv) const {
    const thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(i)].thermo;
    if (!cpv && of13_ && !th.storedCpCells().empty()) {
        // OpenFOAM 13: the Cp of the last thermo correct().
        cp.internal() = th.storedCpCells().clone();
        cp.boundary() = th.storedCpBoundary().clone();
        return;
    }
    // The mixture at the local composition (multi-component phases).
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const SP p = rd(*pStatic_);
    const SP T = rd(th.T());
    const SW o = wr(cp);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            const thermo::ThermoProperties tp = b ? mv.face(k) : mv.cell(k);
            o(k, b) = cpv ? tp.Cpv(p(k, b), T(k, b)) : tp.Cp(p(k, b), T(k, b));
        });
}

void TwoPhaseEulerSolver::phaseKappa(int i, fv::volScalarField& kappa) const {
    // heThermo::kappa(): Cp alpha (OpenFOAM 13: the stored kappa).
    const thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(i)].thermo;
    if (of13_ && !th.storedKappaCells().empty()) {
        kappa.internal() = th.storedKappaCells().clone();
        kappa.boundary() = th.storedKappaBoundary().clone();
        return;
    }
    phaseCp(i, kappa, false);
    const SP al = rd(th.alpha());
    const SW o = wr(kappa);
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) * al(k, b); });
}

// ============================================================== turbulence

// What a phase's momentum transport model uses from the solver (OpenFOAM's
// PhaseCompressibleTurbulenceModel: alpha rho as its density, alphaRhoPhi
// as its flux, the phase flux for div(U), the phase's nu).
class TwoPhaseEulerSolver::PhaseServices final : public models::TransportServices {
public:
    PhaseServices(TwoPhaseEulerSolver& s, int i) : s_(s), i_(i) {}
    linalg::LinearSolver& linearSolver(const std::string& name) override { return s_.linearSolver(name); }
    void logSolve(const std::vector<linalg::SolverPerformance>& perf) override { s_.logSolve(perf); }
    std::ostream& log() override { return s_.log_; }
    std::string num(double x) const override { return s_.num(x); }
    const io::Dictionary& fvSolution() const override { return s_.case_.fvSolution(); }
    bool transient() const override { return true; }
    double deltaT() const override { return s_.time_->deltaT(); }
    double deltaT0() const override { return s_.time_->deltaT0(); }
    long long timeIndex() const override { return s_.time_->timeIndex(); }
    // fvOptions(alpha, rho, k): the semi-implicit sources are plain.
    // OpenFOAM 13: also phaseTurbulenceStabilisation.
    void addSources(fv::fvScalarMatrix& eqn) override {
        s_.fvOptions_->addSup(eqn);
        if (s_.of13_) {
            s_.of13TurbulenceStabilisation(i_, eqn);
            s_.of13PhaseChangeTurbulence(i_, eqn);
        }
    }
    void constrain(fv::fvScalarMatrix& eqn) override { s_.fvOptions_->constrain(eqn); }
    void correctField(fv::volScalarField& psi) override { s_.fvOptions_->correct(psi); }
    const fv::volScalarField* rho() const override { return ph().alphaRho.get(); }
    const fv::volScalarField* mu() const override { return &ph().thermo->mu(); }
    const fv::volScalarField* laminarNu() const override { return ph().nu.get(); }
    const fv::surfaceScalarField* volumetricFlux() const override { return ph().phi.get(); }
    // fvm::ddt(alpha, rho, psi), Euler.
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override {
        const Phase& p = ph();
        const fv::FvView v = s_.ctx_->view();
        const RDt rDt = s_.rdt();
        scalar* D = eqn.ldu().diag().data();
        scalar* S = eqn.source().data();
        const scalar* a = p.alpha->internal().data();
        const scalar* a0 = p.alpha0.data();
        const scalar* r = p.thermo->rhoField()->internal().data();
        const scalar* r0 = p.rho0.data();
        const scalar* x0 = psi.oldTime().data();
        parallel_for(
            s_.ctx_->nCells(), VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                D[c] = rDt[c] * a[c] * r[c] * V + D[c];
                S[c] = rDt[c] * a0[c] * r0[c] * x0[c] * V + S[c];
            });
    }

private:
    const Phase& ph() const { return s_.phases_[static_cast<std::size_t>(i_)]; }
    TwoPhaseEulerSolver& s_;
    int i_;
};

void TwoPhaseEulerSolver::ensureWallDistance() {
    if (yWall_) return;
    const fv::FvContext& ctx = *ctx_;
    PhaseServices svc(*this, 0);
    models::ModelContext mc{*phases_[0].U, *phases_[0].alphaRhoPhi, scalar(0), schemes_, svc,
                            case_,         startTimeName_,          *polyMesh_};
    const models::WallDistance w = models::caseWallDistance(mc, "wallLubrication", true);
    yWall_ = std::make_unique<fv::volScalarField>(calculated(ctx, "yWall"));
    nWall_ = std::make_unique<fv::volVectorField>(calculatedV(ctx, "nWall"));
    yWall_->setInternal(w.cells);
    yWall_->boundary() = Array<scalar>(w.boundary);
    nWall_->setInternal(w.normals);
    nWall_->boundary() = Array<Vec3>(w.boundaryNormals);
}

void TwoPhaseEulerSolver::createPhaseTurbulence() {
    // reactingMultiphaseEulerFoam's turbulence library has only the generic
    // models (v1912: Stokes, kEpsilon, kOmegaSST, Smagorinsky, kEqn); the
    // two-phase ones (mixtureKEpsilon, continuousGasKEqn, NicenoKEqn,
    // SmagorinskyZhang, phasePressure, kineticTheory) do not exist there.
    if (multiphaseSystem_)
        for (const Phase& ph : phases_) {
            const io::TurbulenceProperties& t = *ph.turbProps;
            if (t.simulationType == "laminar" || !t.turbulence) continue;
            // OpenFOAM 13 multiphaseEuler also has the two-phase kOmegaSSTSato.
            const bool of13Sato =
                io::foundationDialect() && t.simulationType == "RAS" &&
                ((t.model == "kOmegaSSTSato" && (nPhases() == 2 || io::foundationCompressibleForms())) ||
                 (t.model == "mixtureKEpsilon" && nPhases() == 2));
            const bool of13PP =
                io::foundationDialect() && t.simulationType == "RAS" &&
                (t.model == "phasePressure" || (t.model == "kineticTheory" && nPhases() == 2) ||
                 t.model == "RNGkEpsilon" ||
                 ((t.model == "LaheyKEpsilon" || t.model == "continuousGasKEpsilon") && nPhases() == 2));
            const bool of13Les = io::foundationDialect() && t.simulationType == "LES" &&
                                 (t.model == "continuousGasKEqn" || t.model == "NicenoKEqn") && nPhases() == 2;
            const bool ok = (t.simulationType == "RAS" && (t.model == "kEpsilon" || t.model == "kOmegaSST")) ||
                            (t.simulationType == "LES" && (t.model == "Smagorinsky" || t.model == "kEqn")) ||
                            of13Sato || of13Les || of13PP;
            if (!ok)
                io::refuse("reactingMultiphaseEulerFoamTurbulence",
                           ph.name + ": " + t.simulationType + " model " + t.model +
                               " in reactingMultiphaseEulerFoam cases (v1912 offers RAS kEpsilon and kOmegaSST, "
                               "LES Smagorinsky and kEqn there)");
        }
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        const io::TurbulenceProperties& t = *ph.turbProps;
        if (t.simulationType == "laminar" || !t.turbulence) continue;
        ph.alphaRho = std::make_unique<fv::volScalarField>(calculated(*ctx_, "(alpha." + ph.name + "*rho)"));
        ph.nu = std::make_unique<fv::volScalarField>(calculated(*ctx_, "nu." + ph.name));
        ph.turbServices = std::make_unique<PhaseServices>(*this, i);
        updateTurbulenceInputs(i);
        log_ << "Selecting turbulence model type " << t.simulationType << "\n";
        models::ModelContext mc{*ph.U, *ph.alphaRhoPhi, scalar(0), schemes_, *ph.turbServices,
                                case_, startTimeName_,  *polyMesh_};
        mc.group = ph.name;
        ph.turbulence = models::makeMomentumTransport(t, mc);
        log_ << "Selecting " << t.simulationType << " model " << ph.turbulence->type() << "\n\n";
        // No validate(): v1912's phase models never call it, so nut keeps
        // the values read until the first correct().
        ph.turbulence->correctViscosity();
        // OpenFOAM 13's constructors do bound their fields (omega >=
        // k/(nutMaxCoeff nu)), with nut left as read.
        if (io::foundationDialect()) ph.turbulence->constructionBounds();
        // (OpenFOAM 13's isothermal phases have no thermophysical transport:
        // alphat is neither read nor written.)
        const bool skipAlphat =
            io::foundationDialect() && ph.isothermalPhase && !case_.hasField("alphat." + ph.name, startTimeName_);
        if (reacting_ && !skipAlphat) {
            createPhaseAlphat(i);
        } else if (skipAlphat) {
        } else if (case_.hasField("alphat." + ph.name, startTimeName_)) {
            createPhaseAlphat(i);
            ph.alphatWriteOnly = ph.alphat != nullptr;
        }
        // OpenFOAM 13's phasePressure uses the phase's alphaMax.
        if (auto* pp = dynamic_cast<models::PhasePressure*>(ph.turbulence.get()))
            if (io::foundationDialect()) pp->setAlphaMax(ph.alphaMax);
        // The Johnson-Jackson wall conditions read the kinetic theory's
        // alphaMax.
        if (auto* kt = dynamic_cast<models::KineticTheory*>(ph.turbulence.get())) {
            // (OpenFOAM 13: the phase's alphaMax.)
            if (io::foundationDialect()) kt->alphaMax = ph.alphaMax;
            for (label p = 0; p < ph.U->nPatches(); ++p)
                if (auto* jj = dynamic_cast<fv::JohnsonJacksonParticleSlipPatchField*>(&ph.U->patchField(p)))
                    jj->setAlphaMax(kt->alphaMax);
            fv::volScalarField& th = kt->Theta();
            for (label p = 0; p < th.nPatches(); ++p)
                if (auto* jj = dynamic_cast<fv::JohnsonJacksonParticleThetaPatchField*>(&th.patchField(p)))
                    jj->setAlphaMax(kt->alphaMax);
        }
    }
    initWallPhaseChange();
    // continuousGasKEqn and NicenoKEqn: coupled to the other phase's k
    // (and, Niceno, its velocity, fraction, diameter and drag).
    for (int i = 0; i < 2; ++i) {
        auto* m = dynamic_cast<models::PhaseKEqn*>(phases_[static_cast<std::size_t>(i)].turbulence.get());
        if (!m) continue;
        const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
        if (!po.turbulence || !po.turbulence->findField("k"))
            io::refuse(m->type(), m->type() + " of " + phases_[static_cast<std::size_t>(i)].name +
                                      " needs a model with k in the other phase (" + po.name + ")");
        // (OpenFOAM 13's phase systems check theirs in of13Supported.)
        if (m->niceno() && !multiphaseSystem_ && !drag_[static_cast<std::size_t>(1 - i)].present)
            io::refuse(m->type(), "NicenoKEqn of " + phases_[static_cast<std::size_t>(i)].name + " needs the (" +
                                      po.name + " in " + phases_[static_cast<std::size_t>(i)].name + ") drag model");
        m->kSource = [this, i](Array<scalar>& su, Array<scalar>& sp) { phaseKEqnSource(i, su, sp); };
        m->nutExtra = [this, i](fv::volScalarField& extra) { nicenoNutExtra(i, extra); };
    }
    for (int i = 0; i < 2; ++i) {
        auto* m = dynamic_cast<models::SmagorinskyZhang*>(phases_[static_cast<std::size_t>(i)].turbulence.get());
        if (m) m->nutExtra = [this, i](fv::volScalarField& extra) { nicenoNutExtra(i, extra); };
    }
    // kOmegaSSTSato (the liquid): Sato's bubble-induced viscosity from the
    // other phase's diameter, fraction and velocity.
    for (int i = 0; i < nPhases(); ++i) {
        auto* m = dynamic_cast<models::KOmegaSSTSato*>(phases_[static_cast<std::size_t>(i)].turbulence.get());
        if (!m) continue;
        m->nutExtra = [this, i](fv::volScalarField& extra) { nicenoNutExtra(i, extra); };
    }
    // LaheyKEpsilon (the liquid) and continuousGasKEpsilon (the gas):
    // coupled to the other phase's k, epsilon and nut, the (gas in liquid)
    // drag (Lahey) and virtual mass (continuousGas) models.
    for (int i = 0; i < 2; ++i) {
        auto* m = dynamic_cast<models::PhaseKEpsilon*>(phases_[static_cast<std::size_t>(i)].turbulence.get());
        if (!m) continue;
        const std::string& n = phases_[static_cast<std::size_t>(i)].name;
        const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
        if (!po.turbulence || !po.turbulence->findField("k") || !po.turbulence->findField("epsilon"))
            io::refuse(m->type(),
                       m->type() + " of " + n + " needs a k-epsilon model in the other phase (" + po.name + ")");
        // (OpenFOAM 13's phase systems check theirs in of13Supported.)
        if (m->lahey() && !multiphaseSystem_ && !drag_[static_cast<std::size_t>(1 - i)].present)
            io::refuse(m->type(), "LaheyKEpsilon of " + n + " needs the (" + po.name + " in " + n + ") drag model");
        if (!m->lahey() && !multiphaseSystem_ && !vmPresent_[static_cast<std::size_t>(i)])
            io::refuse(m->type(), "continuousGasKEpsilon of " + n + " needs the (" + n + " in " + po.name +
                                      ") virtual mass model");
        m->kSource = [this, i](Array<scalar>& su, Array<scalar>& sp) { phaseKEpsilonSource(i, false, su, sp); };
        m->epsilonSource = [this, i](Array<scalar>& su, Array<scalar>& sp) { phaseKEpsilonSource(i, true, su, sp); };
        if (m->lahey())
            m->nutExtra = [this, i](fv::volScalarField& extra) { nicenoNutExtra(i, extra); };
        else
            m->nutEffUpdate = [this, i] { continuousGasNutEff(i); };
    }
    // mixtureKEpsilon: both phases, the gas first (OpenFOAM looks the
    // liquid's model up from the gas's), with the (gas in liquid) drag and
    // virtual mass models. The mixture fields are built below.
    const auto isMixture = [](const Phase& ph) {
        return ph.turbulence && dynamic_cast<const models::MixtureKEpsilon*>(ph.turbulence.get()) != nullptr;
    };
    if (isMixture(phases_[0]) || isMixture(phases_[1])) {
        if (!isMixture(phases_[0]) || !isMixture(phases_[1]))
            io::refuse("mixtureKEpsilon", "mixtureKEpsilon must be the model of both phases");
        // (OpenFOAM 13's phase systems check theirs in of13Supported.)
        if (!multiphaseSystem_ && (!drag_[0].present || !vmPresent_[0]))
            io::refuse("mixtureKEpsilon", "mixtureKEpsilon needs the (" + phases_[0].name + " in " + phases_[1].name +
                                              ") drag and virtual mass models");
        MixtureTurbulence& mx = mixture_;
        mx.on = true;
        const fv::FvContext& ctx = *ctx_;
        if (io::foundationDialect()) {
            // OpenFOAM 13 reads km and epsilonm (MUST_READ) with their own
            // conditions; epsilonmWallFunction is a fixed value that sets
            // the wall cells' values in the matrix.
            mx.phim = std::make_unique<fv::surfaceScalarField>(ctx, "phim", scalar(0));
            ctx_->registry().add(*mx.phim);
            for (int f = 0; f < 2; ++f) {
                const std::string n = f == 0 ? "km" : "epsilonm";
                if (!case_.hasField(n, startTimeName_))
                    io::refuse("mixtureKEpsilon", "OpenFOAM 13's mixtureKEpsilon reads " + n + " (missing)");
                io::FieldData& data = f == 0 ? mx.kmData : mx.epsmData;
                data = case_.readField(n, startTimeName_);
                for (auto& pt : data.patches) {
                    if (f == 1 && pt.type == "epsilonmWallFunction") {
                        pt.type = "fixedValue";
                        pt.dict.setText("type", pt.type);
                        mx.wallPatches.push_back(pt.name);
                    }
                    if (pt.type != "fixedValue" && pt.type != "zeroGradient" && pt.type != "inletOutlet" &&
                        pt.type != "calculated" && pt.type != "empty" && pt.type != "symmetry" &&
                        pt.type != "symmetryPlane" && pt.type != "wedge" && pt.type != "processor")
                        io::refuse("mixtureKEpsilon", "patch " + pt.name + ": boundary condition " + pt.type +
                                                          " of " + n + " is not implemented");
                }
                (f == 0 ? mx.km : mx.epsm) = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, data));
            }
            return;
        }
        // v1912 builds km and epsilonm from the liquid's k and epsilon (a
        // start-time km or epsilonm file is not read): the liquid's patch
        // types, a fixed value where epsilon's patch is fixed-value based
        // (epsilonWallFunction), and inletOutlet on the mixture flux phi.
        const auto& ml = dynamic_cast<const models::MixtureKEpsilon&>(*phases_[1].turbulence);
        for (int f = 0; f < 2; ++f) {
            const std::string n = f == 0 ? "km" : "epsilonm";
            io::FieldData& data = f == 0 ? mx.kmData : mx.epsmData;
            data = f == 0 ? ml.kData() : ml.epsilonData();
            data.name = n;
            for (auto& pt : data.patches) {
                if (f == 1 && pt.type == "epsilonWallFunction") pt.type = "fixedValue";
                if (pt.type == "inletOutlet") pt.dict.remove("phi");
                pt.dict.setText("type", pt.type);
                if (pt.type != "fixedValue" && pt.type != "zeroGradient" && pt.type != "inletOutlet" &&
                    pt.type != "calculated" && pt.type != "empty" && pt.type != "kqRWallFunction" &&
                    pt.type != "cyclic" && pt.type != "processor" && pt.type != "symmetry" &&
                    pt.type != "symmetryPlane")
                    io::refuse("mixtureKEpsilon", "patch " + pt.name + ": boundary condition " + pt.type + " of " +
                                                      ml.kData().name + "/" + ml.epsilonData().name +
                                                      " is not implemented for the mixture fields (fixedValue, "
                                                      "zeroGradient, kqRWallFunction, epsilonWallFunction, "
                                                      "inletOutlet, calculated, cyclic, symmetry)");
            }
            (f == 0 ? mx.km : mx.epsm) = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, data));
        }
        mx.phim = std::make_unique<fv::surfaceScalarField>(ctx, "phim", scalar(0));
        ctx_->registry().add(*mx.phim);
    }
}

void TwoPhaseEulerSolver::phaseKEqnSource(int i, Array<scalar>& su, Array<scalar>& sp) const {
    // rate = max(alphaInversion - alpha, 0) rho min(Ce sqrt(k_o)/delta, 1/deltaT);
    // su = rate k_o (+ Niceno's alpha rho Cp |Ur|^2 K/rho), sp = rate.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    const auto& m = dynamic_cast<const models::PhaseKEqn&>(*ph.turbulence);
    const scalar* ko = po.turbulence->findField("k")->internal().data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* r = ph.thermo->rhoField()->internal().data();
    const scalar* d = m.delta().data();
    const scalar aInv = m.alphaInversion(), Ce = m.Ce();
    const scalar rdt = static_cast<scalar>(1.0 / time_->deltaT());
    scalar* s = su.data();
    scalar* p = sp.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar rate = maxS(aInv - a[c], scalar(0)) * r[c] * minS(Ce * std::sqrt(ko[c]) / d[c], rdt);
            s[c] = rate * ko[c];
            p[c] = rate;
        });
    if (!m.niceno()) return;
    fv::volScalarField K = calculated(ctx, "K");
    dispersedDrag(1 - i, K);
    const scalar* kd = K.internal().data();
    const Vec3* U = ph.U->internal().data();
    const Vec3* Uo = po.U->internal().data();
    const scalar Cp = m.Cp();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar magUr = magV(U[c] - Uo[c]);
            const scalar bubbleG = Cp * (magUr * magUr) * kd[c] / r[c];
            s[c] = a[c] * r[c] * bubbleG + s[c];
        });
}

void TwoPhaseEulerSolver::nicenoNutExtra(int i, fv::volScalarField& extra) const {
    // Cmub d_o alpha_o |U - U_o|, cells and boundary faces.
    const fv::FvContext& ctx = *ctx_;
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    const auto* niceno = dynamic_cast<const models::PhaseKEqn*>(ph.turbulence.get());
    const auto* lahey = dynamic_cast<const models::PhaseKEpsilon*>(ph.turbulence.get());
    // kOmegaSSTSato applies Cmub and the wall damping itself.
    const bool sato = dynamic_cast<const models::KOmegaSSTSato*>(ph.turbulence.get()) != nullptr;
    const scalar Cmub = sato     ? scalar(1)
                        : niceno ? niceno->Cmub()
                        : lahey  ? lahey->Cmub()
                                 : dynamic_cast<const models::SmagorinskyZhang&>(*ph.turbulence).Cmub();
    if (sato && nPhases() > 2) {
        // OpenFOAM 13 kOmegaSSTSato: the sum over every other moving phase
        // (in phase order).
        {
            const SW o = wr(extra);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
        }
        for (int j = 0; j < nPhases(); ++j) {
            const Phase& pj = phases_[static_cast<std::size_t>(j)];
            if (j == i || pj.stationary) continue;
            fv::volScalarField d = calculated(ctx, "d");
            phaseDiameter(j, d);
            const SP dd = rd(d);
            const SP ao = rd(*pj.alpha);
            const VP U = rd(*ph.U);
            const VP Uo = rd(*pj.U);
            const SW o = wr(extra);
            cellsAndFaces(
                ctx,
                VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + dd(k, b) * ao(k, b) * magV(U(k, b) - Uo(k, b)); });
        }
        return;
    }
    fv::volScalarField d = calculated(ctx, "d");
    phaseDiameter(1 - i, d);
    const SP dd = rd(d);
    const SP ao = rd(*po.alpha);
    const VP U = rd(*ph.U);
    const VP Uo = rd(*po.U);
    const SW o = wr(extra);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = Cmub * dd(k, b) * ao(k, b) * magV(U(k, b) - Uo(k, b)); });
}

void TwoPhaseEulerSolver::phaseKEpsilonSource(int i, bool epsEqn, Array<scalar>& su, Array<scalar>& sp) const {
    // v1912 LaheyKEpsilon and continuousGasKEpsilon:
    //   ptc = max(alphaInversion - alpha, 0) rho min(eps_o/k_o, 1/deltaT),
    //   k:   (Lahey alpha rho bubbleG +) ptc k_o - Sp(ptc, k),
    //   eps: (Lahey alpha rho C3 eps bubbleG/k +) ptc eps_o - Sp(ptc, eps),
    //   bubbleG = Cp (|Ur|^3 + (CdRe nu_l/d_g)^(4/3) |Ur|^(5/3)) alpha_g/d_g.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    const auto& m = dynamic_cast<const models::PhaseKEpsilon&>(*ph.turbulence);
    const scalar* ko = po.turbulence->findField("k")->internal().data();
    const scalar* eo = po.turbulence->findField("epsilon")->internal().data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* r = ph.thermo->rhoField()->internal().data();
    const scalar aInv = m.alphaInversion();
    const scalar rdt = static_cast<scalar>(1.0 / time_->deltaT());
    scalar* s = su.data();
    scalar* p = sp.data();
    if (!m.lahey()) {
        const scalar* xo = epsEqn ? eo : ko;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar ptc = maxS(aInv - a[c], scalar(0)) * r[c] * minS(eo[c] / ko[c], rdt);
                s[c] = ptc * xo[c];
                p[c] = ptc;
            });
        return;
    }
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nul = calculated(ctx, "nu");
    fv::volScalarField cdRe = calculated(ctx, "CdRe");
    phaseDiameter(1 - i, d);
    phaseNu(i, nul);
    dispersedCdRe(1 - i, cdRe);
    const scalar* dd = d.internal().data();
    const scalar* nu = nul.internal().data();
    const scalar* cd = cdRe.internal().data();
    const scalar* ao = po.alpha->internal().data();
    const Vec3* U = ph.U->internal().data();
    const Vec3* Uo = po.U->internal().data();
    const scalar* ki = m.k().internal().data();
    const scalar* ei = m.epsilon().internal().data();
    const scalar Cp = m.Cp(), C3 = m.Cbubble();
    if (epsEqn) {
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar magUr = magV(U[c] - Uo[c]);
                const scalar t = magUr * magUr * magUr + powS(cd[c] * nu[c] / dd[c], scalar(4.0) / scalar(3.0)) *
                                                             powS(magUr, scalar(5.0) / scalar(3.0));
                const scalar bubbleG = Cp * t * ao[c] / dd[c];
                const scalar ptc = maxS(aInv - a[c], scalar(0)) * r[c] * minS(eo[c] / ko[c], rdt);
                s[c] = a[c] * r[c] * C3 * ei[c] * bubbleG / ki[c] + ptc * eo[c];
                p[c] = ptc;
            });
    } else {
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar magUr = magV(U[c] - Uo[c]);
                const scalar t = magUr * magUr * magUr + powS(cd[c] * nu[c] / dd[c], scalar(4.0) / scalar(3.0)) *
                                                             powS(magUr, scalar(5.0) / scalar(3.0));
                const scalar bubbleG = Cp * t * ao[c] / dd[c];
                const scalar ptc = maxS(aInv - a[c], scalar(0)) * r[c] * minS(eo[c] / ko[c], rdt);
                s[c] = a[c] * r[c] * bubbleG + ptc * ko[c];
                p[c] = ptc;
            });
    }
}

void TwoPhaseEulerSolver::continuousGasNutEff(int i) {
    // v1912 continuousGasKEpsilon::correctNut, after nut:
    //   thetal = k_l/eps_l, rhodv = rho_g + Cvm rho_l,
    //   thetag = rhodv/(18 rho_l nu_l) d_g^2,
    //   expThetar = min(exp(min(thetal/thetag, 50)), 1),
    //   nutEff = (1 - expThetar)/(1 + expThetar) nut_l
    // (expThetar is 1 wherever thetal/thetag >= 0, so nutEff is 0 there).
    // nutEff = ... assigns: fixed-value patches (the nut wall functions)
    // keep their values.
    const fv::FvContext& ctx = *ctx_;
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    auto& m = dynamic_cast<models::PhaseKEpsilon&>(*ph.turbulence);
    fv::volScalarField& nutEff = *m.nutEff();
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nul = calculated(ctx, "nu");
    fv::volScalarField o = calculated(ctx, "nutEff");
    phaseDiameter(i, d);
    phaseNu(1 - i, nul);
    const SP dd = rd(d);
    const SP nu = rd(nul);
    const SP kl = rd(*po.turbulence->findField("k"));
    const SP el = rd(*po.turbulence->findField("epsilon"));
    const SP nl = rd(*po.turbulence->findField("nut"));
    const SP rg = rd(*ph.thermo->rhoField());
    const SP rl = rd(*po.thermo->rhoField());
    scalar Cvm = 0;
    if (of13_) {
        // OpenFOAM 13/14: the (gas in liquid) dispersed virtual mass.
        int k = 0;
        const MPair* pr = of13MixturePair(k);
        if (i == 1) k = 1 - k;
        Cvm = pr->Cvm[k];
    } else {
        if (vmLamb_[static_cast<std::size_t>(i)])
            throw std::runtime_error("continuousGasKEpsilon with Lamb virtual mass is not implemented");
        Cvm = Cvm_[static_cast<std::size_t>(i)];
    }
    const SW w = wr(o);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar thetal = kl(k, b) / el(k, b);
            const scalar rhodv = rg(k, b) + Cvm * rl(k, b);
            const scalar thetag = rhodv / (scalar(18) * rl(k, b) * nu(k, b)) * sqrS(dd(k, b));
            const scalar expThetar = minS(std::exp(minS(thetal / thetag, scalar(50))), scalar(1));
            const scalar omega = (scalar(1) - expThetar) / (scalar(1) + expThetar);
            w(k, b) = omega * nl(k, b);
        });
    {
        const scalar* src = o.internal().data();
        scalar* dst = nutEff.internal().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { dst[c] = src[c]; });
    }
    assignBoundary(nutEff, o.boundary());
}

void TwoPhaseEulerSolver::multiPhaseHeatFlux(int i, fv::FixedMultiPhaseHeatFluxPatchField& pf) const {
    // v1912 fixedMultiPhaseHeatFlux::updateCoeffs, over the phases in order:
    //   A += T_P alpha kappaEff deltaCoeffs, B += alpha kappaEff deltaCoeffs,
    //   kappaEff = Cp(p_w, T_w) (alpha_thermo + alphat) on the patch;
    //   T = (1 - relax) T + relax max(Tmin, (q + A)/B).
    const fv::FvView v = ctx_->view();
    const label n = pf.size(), b0 = pf.boundaryStart(), s0 = pf.start();
    Array<scalar> A(n), B(n);
    scalar* a = A.data();
    scalar* bb = B.data();
    parallel_for(
        n, VELA_LAMBDA(label k) {
            a[k] = 0;
            bb[k] = 0;
        });
    const scalar* pw = pStatic_->boundary().data();
    for (const Phase& ph : phases_) {
        const thermo::FluidThermo& th = *ph.thermo;
        const thermo::FluidThermo::MixtureView mv = th.mixtureView();
        const scalar* al = ph.alpha->boundary().data();
        const scalar* Tw = th.T().boundary().data();
        const scalar* Tc = th.T().internal().data();
        const scalar* at = th.alpha().boundary().data();
        const scalar* atur = ph.alphat && !ph.alphatWriteOnly ? ph.alphat->boundary().data() : nullptr;
        if (atur) {
            parallel_for(
                n, VELA_LAMBDA(label k) {
                    const label b = b0 + k, f = s0 + k;
                    const scalar kEff = mv.face(b).Cp(pw[b], Tw[b]) * (at[b] + atur[b]);
                    a[k] += Tc[v.m.owner[f]] * al[b] * kEff * v.m.deltaCoeffs[f];
                    bb[k] += al[b] * kEff * v.m.deltaCoeffs[f];
                });
        } else {
            parallel_for(
                n, VELA_LAMBDA(label k) {
                    const label b = b0 + k, f = s0 + k;
                    const scalar kEff = mv.face(b).Cp(pw[b], Tw[b]) * at[b];
                    a[k] += Tc[v.m.owner[f]] * al[b] * kEff * v.m.deltaCoeffs[f];
                    bb[k] += al[b] * kEff * v.m.deltaCoeffs[f];
                });
        }
    }
    const scalar* Tp = phases_[static_cast<std::size_t>(i)].thermo->T().boundary().data() + b0;
    const scalar* q = pf.q().data();
    const scalar relax = pf.relax(), Tmin = pf.Tmin();
    scalar* o = pf.refValue().data();
    parallel_for(
        n, VELA_LAMBDA(label k) { o[k] = (scalar(1) - relax) * Tp[k] + relax * maxS(Tmin, (q[k] + a[k]) / bb[k]); });
}

bool TwoPhaseEulerSolver::hasPhasePressure() const {
    for (const Phase& ph : phases_)
        if (dynamic_cast<const models::PhasePressure*>(ph.turbulence.get()) ||
            dynamic_cast<const models::KineticTheory*>(ph.turbulence.get()))
            return true;
    return false;
}

void TwoPhaseEulerSolver::segregatedDrag(fv::volScalarField& K) const { segregatedDrag(0, 1, segM_, segN_, K); }

void TwoPhaseEulerSolver::segregatedDrag(int ia, int ib, scalar m, scalar n, fv::volScalarField& K) const {
    // segregated (Marschall): from the interface indicator I = alpha1/(alpha1
    // + alpha2) and the interface viscosities.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), ni = ctx.nInternalFaces();
    const Phase& p1 = phases_[static_cast<std::size_t>(ia)];
    const Phase& p2 = phases_[static_cast<std::size_t>(ib)];
    const scalar ra = p1.residualAlpha + p2.residualAlpha;
    fv::volScalarField I = calculated(ctx, "I");
    {
        const SP a1 = rd(*p1.alpha);
        const SP a2 = rd(*p2.alpha);
        const SW o = wr(I);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a1(k, b) / maxS(a1(k, b) + a2(k, b), ra); });
    }
    const fv::volVectorField gradI = fv::fvc::grad(I, schemes_.grad("grad(I)"));
    fv::volScalarField nu1 = calculated(ctx, "nu1");
    fv::volScalarField nu2 = calculated(ctx, "nu2");
    phaseNu(ia, nu1);
    phaseNu(ib, nu2);
    const SP n1 = rd(nu1);
    const SP n2 = rd(nu2);
    const SP r1 = rd(*p1.thermo->rhoField());
    const SP r2 = rd(*p2.thermo->rhoField());
    const SP a1 = rd(*p1.alpha);
    const SP a2 = rd(*p2.alpha);
    const VP U1 = rd(*p1.U);
    const VP U2 = rd(*p2.U);
    const VP gI = rd(gradI);
    // reactingEulerFoam limits the fractions by the residual ones in the
    // interface viscosity and Reynolds number.
    const bool re = reacting_;
    const scalar ra1 = p1.residualAlpha, ra2 = p2.residualAlpha;
    const SW o = wr(K);
    const label* own = v.m.owner;
    const scalar* V = v.m.V;
    (void)nc;
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            // L = cbrt(V), zero gradient on the boundary.
            const scalar L = cbrtS(V[b ? own[ni + k] : k]);
            const scalar magGradI = maxS(magV(gI(k, b)), ra / L);
            const scalar rn1 = r1(k, b) * n1(k, b), rn2 = r2(k, b) * n2(k, b);
            const scalar muI = rn1 * r2(k, b) * n2(k, b) / (rn1 + rn2);
            const scalar l1 = re ? maxS(a1(k, b), ra1) : a1(k, b);
            const scalar l2 = re ? maxS(a2(k, b), ra2) : a2(k, b);
            const scalar arn1 = l1 * r1(k, b) * n1(k, b), arn2 = l2 * r2(k, b) * n2(k, b);
            const scalar muAlphaI = a1(k, b) * r1(k, b) * n1(k, b) * a2(k, b) * r2(k, b) * n2(k, b) / (arn1 + arn2);
            const scalar rhoP = a1(k, b) * r1(k, b) + a2(k, b) * r2(k, b);
            const scalar ReI = re ? rhoP * magV(U1(k, b) - U2(k, b)) / (magGradI * l1 * l2 * muI)
                                  : rhoP * magV(U1(k, b) - U2(k, b)) / (magGradI * muI);
            const scalar lambda = m * ReI + n * muAlphaI / muI;
            o(k, b) = lambda * sqrS(magGradI) * muI;
        });
}

void TwoPhaseEulerSolver::dragCoefficient(fv::volScalarField& Kd) const {
    // Blended: K_seg (f1 - f2) + K_1in2 (1 - f1) + K_2in1 f2.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(0, f1, f2);
    fv::volScalarField Ks = calculated(ctx, "Ks");
    fv::volScalarField K12 = calculated(ctx, "K12");
    fv::volScalarField K21 = calculated(ctx, "K21");
    const bool s = segregated_, d12 = drag_[0].present, d21 = drag_[1].present;
    if (s) segregatedDrag(Ks);
    if (d12) dispersedDrag(0, K12);
    if (d21) dispersedDrag(1, K21);
    const SP F1 = rd(f1);
    const SP F2 = rd(f2);
    const SP ks = rd(Ks);
    const SP k12 = rd(K12);
    const SP k21 = rd(K21);
    const SW o = wr(Kd);
    if (reacting_) {
        // K_seg (1 - f1 - f2) + K_1in2 f1 + K_2in1 f2, zero on the boundary
        // faces where phase 1's flux is fixed (correctFixedFluxBCs).
        const scalar* fx = phases_[0].phiFixed.data();
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                scalar x = 0;
                if (s) x += ks(k, b) * ((scalar(1) - F1(k, b)) - F2(k, b));
                if (d12) x += k12(k, b) * F1(k, b);
                if (d21) x += k21(k, b) * F2(k, b);
                o(k, b) = b && fx[k] != 0 ? scalar(0) : x;
            });
        return;
    }
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            scalar x = 0;
            if (s) x += ks(k, b) * (F1(k, b) - F2(k, b));
            if (d12) x += k12(k, b) * (scalar(1) - F1(k, b));
            if (d21) x += k21(k, b) * F2(k, b);
            o(k, b) = x;
        });
}

void TwoPhaseEulerSolver::virtualMassCoefficient(Array<scalar>& Vm) const {
    // alpha_d Cvm rho_c, blended (1 - f1) and f2; cells only.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(1, f1, f2);
    Vm = Array<scalar>(nc);
    scalar* o = Vm.data();
    const scalar* F1 = f1.internal().data();
    const scalar* F2 = f2.internal().data();
    const scalar* a1 = phases_[0].alpha->internal().data();
    const scalar* a2 = phases_[1].alpha->internal().data();
    const scalar* r1 = phases_[0].thermo->rhoField()->internal().data();
    const scalar* r2 = phases_[1].thermo->rhoField()->internal().data();
    const bool v12 = vmPresent_[0], v21 = vmPresent_[1];
    fv::volScalarField C12 = calculated(*ctx_, "Cvm12");
    fv::volScalarField C21 = calculated(*ctx_, "Cvm21");
    if (v12) virtualMassCvm(vmLamb_[0], Cvm_[0], 0, 1, aspect_[0], sigma_, C12);
    if (v21) virtualMassCvm(vmLamb_[1], Cvm_[1], 1, 0, aspect_[1], sigma_, C21);
    const scalar* c12 = C12.internal().data();
    const scalar* c21 = C21.internal().data();
    const bool re = reacting_;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (v12) x += a1[c] * (c12[c] * r2[c]) * (re ? F1[c] : scalar(1) - F1[c]);
            if (v21) x += a2[c] * (c21[c] * r1[c]) * F2[c];
            o[c] = x;
        });
}

void TwoPhaseEulerSolver::heatTransferCoefficient(Array<scalar>& Kh) const {
    // RanzMarshall: 6 max(alpha_d, residualAlpha) kappa_c Nu/d^2 with
    // Nu = 2 + 0.6 sqrt(Re) cbrt(Pr), Pr = nu_c Cp_c rho_c/kappa_c; blended
    // (1 - f1) and f2; cells only.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(2, f1, f2);
    std::array<Array<scalar>, 2> K;
    for (int disp = 0; disp < 2; ++disp) {
        if (!htPresent_[static_cast<std::size_t>(disp)]) continue;
        Array<scalar>& out = K[static_cast<std::size_t>(disp)];
        out = Array<scalar>(nc);
        // Pr: Cp (twoPhaseEulerFoam), Cpv (reactingEulerFoam).
        heatTransferK(htType_[static_cast<std::size_t>(disp)], htNu_[static_cast<std::size_t>(disp)], disp, 1 - disp,
                      htResidualAlpha_[static_cast<std::size_t>(disp)], reacting_, out.data());
    }
    Kh = Array<scalar>(nc);
    scalar* o = Kh.data();
    const scalar* F1 = f1.internal().data();
    const scalar* F2 = f2.internal().data();
    const scalar* k12 = htPresent_[0] ? K[0].data() : nullptr;
    const scalar* k21 = htPresent_[1] ? K[1].data() : nullptr;
    const bool re = reacting_;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (k12) x += k12[c] * (re ? F1[c] : scalar(1) - F1[c]);
            if (k21) x += k21[c] * F2[c];
            o[c] = x;
        });
}

// ============================================================== mixture

void TwoPhaseEulerSolver::mixtureFlux() {
    // phi = sum interpolate(alpha_i) phi_i
    const fv::FvView v = ctx_->view();
    const label nf = ctx_->nFaces();
    scalar* o = phi_->values().data();
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        const auto af = fv::fvc::interpolate(*phases_[i].alpha);
        const scalar* a = af.values().data();
        const scalar* p = phases_[i].phi->values().data();
        const bool first = i == 0;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar x = v.active(f) != 0 ? a[f] * p[f] : scalar(0);
                o[f] = first ? x : o[f] + x;
            });
    }
}

void TwoPhaseEulerSolver::movingAlphaSum(Array<scalar>& cells, Array<scalar>& faces) const {
    // phaseSystem::rho()/U() with stationary phases: alpha = copy of the
    // first moving phase's fraction, += the others' (v1912's arithmetic
    // leaves the copy's fixed-value faces at the first phase's values).
    const fv::FvContext& ctx = *ctx_;
    cells = Array<scalar>(ctx.nCells());
    faces = Array<scalar>(ctx.nBoundaryFaces());
    const SW o = {cells.data(), faces.data()};
    const scalar* upd = nullptr;
    bool first = true;
    for (const Phase& ph : phases_) {
        if (ph.stationary) continue;
        const SP a = rd(*ph.alpha);
        if (first) {
            // (OpenFOAM 13's sumAlphaMoving() copies it with calculated
            // patches: every face takes the sum.)
            upd = of13_ ? nullptr : reactingArithmeticFaces(*ph.alpha).data();
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b); });
            first = false;
            continue;
        }
        const scalar* u = upd;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                if (b && u && u[k] == 0) return;
                o(k, b) = o(k, b) + a(k, b);
            });
    }
}

void TwoPhaseEulerSolver::mixtureVelocity() {
    // phaseSystem::U(): the moving phases (divided by their fraction sum
    // when there are stationary ones).
    const VW o = wr(*U_);
    bool first = true, anyStationary = false;
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        if (phases_[i].stationary) {
            anyStationary = true;
            continue;
        }
        const SP a = rd(*phases_[i].alpha);
        const VP u = rd(*phases_[i].U);
        const bool f0 = first;
        first = false;
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = f0 ? a(k, b) * u(k, b) : o(k, b) + a(k, b) * u(k, b); });
    }
    if (!anyStationary) return;
    Array<scalar> sc, sb;
    movingAlphaSum(sc, sb);
    const SP s = {sc.data(), sb.data()};
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) / s(k, b); });
}

void TwoPhaseEulerSolver::mixtureDensity() {
    // phaseSystem::rho(): as mixtureVelocity.
    const SW o = wr(*rho_);
    bool first = true, anyStationary = false;
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        if (phases_[i].stationary) {
            anyStationary = true;
            continue;
        }
        const SP a = rd(*phases_[i].alpha);
        const SP r = rd(*phases_[i].thermo->rhoField());
        const bool f0 = first;
        first = false;
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = f0 ? a(k, b) * r(k, b) : o(k, b) + a(k, b) * r(k, b); });
    }
    if (!anyStationary) return;
    Array<scalar> sc, sb;
    movingAlphaSum(sc, sb);
    const SP s = {sc.data(), sb.data()};
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) / s(k, b); });
}

void TwoPhaseEulerSolver::updateKineticEnergy(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const VP U = rd(*ph.U);
    const SW o = wr(*ph.K);
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(0.5) * dot(U(k, b), U(k, b)); });
}

bool TwoPhaseEulerSolver::k2412() const {
    return (reacting_ && !io::foundationDialect() && io::v2412Dialect()) || of13_;
}

void TwoPhaseEulerSolver::createK2412(int i) {
    // The first use of K in a v2412 run: built from the current U, boundary
    // included; its old level (fvc::ddt) is this K until the next step.
    if (k2412Created_.size() < static_cast<std::size_t>(nPhases()))
        k2412Created_.resize(static_cast<std::size_t>(nPhases()), false);
    if (k2412Created_[static_cast<std::size_t>(i)]) return;
    updateKineticEnergy(i);
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    ph.K0 = ph.K->internal().clone();
    k2412Created_[static_cast<std::size_t>(i)] = true;
}

void TwoPhaseEulerSolver::substantiveDerivative(int i, bool mrf, const Array<Vec3>* u0Override) {
    // DDtU = (ddt(U) + div(phi, U)) - div(phi) U (zero for stationary phases)
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const label nc = ctx_->nCells();
    if (ph.stationary) {
        Vec3* o = ph.DDtU.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = Vec3{}; });
        return;
    }
    const std::string un = ph.U->name();
    const fv::DivScheme ds = schemes_.div("div(" + ph.phi->name() + "," + un + ")");
    const auto divPhiU = fv::fvc::div(*ph.phi, *ph.U, ds, schemes_.divGrad(ds, un));
    const auto divPhi = fv::fvc::div(*ph.phi);
    const RDt rDt = rdt();
    Vec3* o = ph.DDtU.data();
    const Vec3* u = ph.U->internal().data();
    const Vec3* u0 = u0Override ? u0Override->data() : ph.U->oldTime().data();
    const Vec3* dpu = divPhiU.internal().data();
    const scalar* dp = divPhi.internal().data();
    if (cn_) {
        // fvc::ddt(U) = rDtCoef (U - U0) - oc ddt0(U) (createDDtU.H creates
        // ddt0 at the set-up, so it is advanced from the first step on).
        CnDdt0<Vec3>& z = cnVector("ddt0(" + un + ")", 0);
        const CnStep st = cnStep("ddt(" + un + ")", z);
        if (st.evaluate)
            euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, nullptr, nullptr, u0, nullptr, nullptr,
                                          ph.U00.use(ph.U->oldTime()));
        const Vec3* d0 = z.c.data();
        parallel_for(
            nc,
            VELA_LAMBDA(label c) { o[c] = ((st.rDtCoef * (u[c] - u0[c]) - st.oc * d0[c]) + dpu[c]) - dp[c] * u[c]; });
    } else {
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (rDt[c] * (u[c] - u0[c]) + dpu[c]) - dp[c] * u[c]; });
    }
    if (mrf) mrf_->addAcceleration(*ph.U, ph.DDtU);
}

void TwoPhaseEulerSolver::lazyFirstKinematics() {
    // reactingEulerFoam's MovingPhaseModel evaluates DUDt and K lazily: the
    // first ones of a run are computed when the virtual mass or the energy
    // equation first asks for them, after the momentum matrices'
    // constructors updated the velocity conditions (interstitialInletVelocity
    // then holds the solved alpha), and fluid.correctKinematics() refreshes
    // them after every pressure solve.
    if (!firstKinematics_) return;
    firstKinematics_ = false;
    // Crank-Nicolson (two phases): the virtual mass of the first phase asks
    // for the second phase's DUDt, after its own fvm::ddt(U); the first
    // phase's DUDt comes with the second phase's equation, after
    // fvm::ddt(U1) advanced ddt0(U1) (which matters after a restart, where
    // ddt0 is read and advanced at every use).
    deferFirstDUDt_ = cn_ && !multiphaseSystem_ && !faceMomentum_ && nPhases() == 2;
    if (cn_ && multiphaseSystem_ && !faceMomentum_) {
        // reactingMultiphaseEulerFoam: momentumTransfer walks the virtual
        // mass pairs, each side adding fvm::ddt(U_side) and then asking for
        // the other side's DUDt; a phase's first DUDt thus follows p of its
        // own fvm::ddt(U), every one advancing ddt0(U) (after a restart).
        // Their ddt0 values are kept for the momentum matrices.
        const int np = nPhases();
        std::vector<int> own(static_cast<std::size_t>(np), 0), pos(static_cast<std::size_t>(np), -1);
        for (const MPair& pr : mpairs_) {
            if (!(pr.vm[0] || pr.vm[1])) continue;
            for (int side = 0; side < 2; ++side) {
                const std::size_t a = static_cast<std::size_t>(side == 0 ? pr.a : pr.b);
                const std::size_t b = static_cast<std::size_t>(side == 0 ? pr.b : pr.a);
                ++own[a];
                if (pos[b] < 0) pos[b] = own[b];
            }
        }
        const fv::FvContext& ctx = *ctx_;
        const label nc = ctx.nCells();
        cnZSnap_.clear();
        cnZSnap_.resize(static_cast<std::size_t>(np));
        for (int i = 0; i < np; ++i) {
            const std::size_t ui = static_cast<std::size_t>(i);
            Phase& ph = phases_[ui];
            for (int k = 0; k < pos[ui]; ++k) {
                const std::string un = ph.U->name();
                CnDdt0<Vec3>& z = cnVector("ddt0(" + un + ")", 0);
                const CnStep st = cnStep("ddt(" + un + ")", z);
                if (st.evaluate)
                    euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, nullptr, nullptr, ph.U->oldTime().data(),
                                                  nullptr, nullptr, ph.U00.use(ph.U->oldTime()));
                cnZSnap_[ui].push_back(z.c.clone());
            }
        }
    }
    for (int i = 0; i < nPhases(); ++i) {
        if (!(deferFirstDUDt_ && i == 0)) substantiveDerivative(i, false);
        updateKineticEnergy(i);
    }
}

void TwoPhaseEulerSolver::pRghFromP() {
    // p_rgh = p - rho gh (- pRef, OpenFOAM Foundation) (boundary faces that
    // take assignments).
    fv::volScalarField& p = *p_;
    const SP ps = rd(*pStatic_);
    const SP r = rd(*rho_);
    const SP gh = rd(*gh_);
    const scalar pRef = foundationPRef_;
    Array<scalar> tb(ctx_->nBoundaryFaces());
    const SW o = {p.internal().data(), tb.data()};
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = ps(k, b) - r(k, b) * gh(k, b) - pRef; });
    assignBoundary(p, tb);
}

// ============================================================== alpha

void TwoPhaseEulerSolver::solveAlpha(bool finalIter_) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    Phase& p1 = phases_[0];
    Phase& p2 = phases_[1];
    fv::volScalarField& alpha1 = *p1.alpha;
    fv::volScalarField& alpha2 = *p2.alpha;
    const scalar dt = static_cast<scalar>(time_->deltaT());

    alpha1.correctBoundaryConditions();
    if (!alpha1OldEvaluated_) {
        // OpenFOAM creates alpha1's old level the first time it is asked
        // for, after this evaluation: its boundary values are the evaluated
        // ones, not the file's.
        p1.alpha0B = alpha1.boundary().clone();
        alpha1OldEvaluated_ = true;
    }
    const std::string an = alpha1.name();
    const fv::DivScheme alphaScheme = schemes_.div("div(phi," + an + ")");
    const fv::DivScheme alpharScheme = schemes_.div("div(phir," + an + ")");
    const fv::GradScheme gs = schemes_.grad("grad(" + an + ")");

    // phic = phi, phir = phi1 - phi2.
    fv::surfaceScalarField phir(ctx, "phir", scalar(0));
    fv::surfaceScalarField mphir(ctx, "-phir", scalar(0));
    {
        const scalar* a = p1.phi->values().data();
        const scalar* b = p2.phi->values().data();
        scalar* o = phir.values().data();
        scalar* om = mphir.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                o[f] = v.active(f) != 0 ? a[f] - b[f] : scalar(0);
                om[f] = -o[f];
            });
    }
    // implicitPhasePressure (once a pressure corrector has made pPrimeByA):
    // alpha1alpha2f = interpolate(max(alpha1, 0)) interpolate(max(alpha2, 0))
    // and phir += pPrimeByA snGrad(alpha1, "bounded") |Sf|.
    const bool implicitPP = implicitPhasePressure_ && pPrimeByA_;
    fv::surfaceScalarField a1a2f(ctx, "alpha1alpha2f", scalar(0));
    if (implicitPP) {
        fv::volScalarField m1 = calculated(ctx, "max(alpha1,0)");
        fv::volScalarField m2 = calculated(ctx, "max(alpha2,0)");
        {
            const SP x1 = rd(alpha1);
            const SP x2 = rd(alpha2);
            const SW o1 = wr(m1);
            const SW o2 = wr(m2);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    o1(k, b) = maxS(x1(k, b), scalar(0));
                    o2(k, b) = maxS(x2(k, b), scalar(0));
                });
        }
        const auto i1 = fv::fvc::interpolate(m1);
        const auto i2 = fv::fvc::interpolate(m2);
        const auto sn = fv::fvc::snGrad(alpha1, schemes_.snGrad("bounded"), gs);
        const scalar* w1 = i1.values().data();
        const scalar* w2 = i2.values().data();
        const scalar* g = sn.values().data();
        const scalar* pp = pPrimeByA_->values().data();
        scalar* o = a1a2f.values().data();
        scalar* pr = phir.values().data();
        scalar* mpr = mphir.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                o[f] = w1[f] * w2[f];
                pr[f] += pp[f] * g[f] * v.m.magSf[f];
                mpr[f] = -pr[f];
            });
    }
    const fv::volScalarField divPhi = fv::fvc::div(*phi_);

    for (label acorr = 0; acorr < nAlphaCorr_; ++acorr) {
        // Sp, Su from the dilatation.
        Array<scalar> Sp(nc), Su(nc);
        {
            scalar* sp = Sp.data();
            scalar* su = Su.data();
            const scalar* g = dgdt_.data();
            const scalar* a = alpha1.internal().data();
            const scalar* dp = divPhi.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar s = 0;
                    scalar u = dp[c] * minS(a[c], scalar(1));
                    if (g[c] > 0) {
                        s -= g[c] / maxS(scalar(1) - a[c], scalar(1e-4));
                        u += g[c] / maxS(scalar(1) - a[c], scalar(1e-4));
                    } else if (g[c] < 0) {
                        s += g[c] / maxS(a[c], scalar(1e-4));
                    }
                    sp[c] = s;
                    su[c] = u;
                });
        }
        // alphaPhic1 = flux(phic, alpha1) + flux(-flux(-phir, 1 - alpha1), alpha1)
        fv::surfaceScalarField alphaPhic1(ctx, "alphaPhic1", scalar(0));
        {
            fv::volScalarField oneMinus = calculated(ctx, "(1-" + an + ")");
            {
                const SP a = rd(alpha1);
                const SW o = wr(oneMinus);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(1) - a(k, b); });
            }
            const auto i1 = fv::fvc::interpolate(*phi_, alpha1, alphaScheme.interp, schemes_.divGrad(alphaScheme, an));
            const auto i2 = fv::fvc::interpolate(mphir, oneMinus, alpharScheme.interp,
                                                 schemes_.divGrad(alpharScheme, oneMinus.name()));
            fv::surfaceScalarField inner(ctx, "phirAlpha2", scalar(0));
            {
                scalar* o = inner.values().data();
                const scalar* mp = mphir.values().data();
                const scalar* w = i2.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? -(mp[f] * w[f]) : scalar(0); });
            }
            const auto i3 =
                fv::fvc::interpolate(inner, alpha1, alpharScheme.interp, schemes_.divGrad(alpharScheme, an));
            scalar* o = alphaPhic1.values().data();
            const scalar* ph = phi_->values().data();
            const scalar* w1 = i1.values().data();
            const scalar* in = inner.values().data();
            const scalar* w3 = i3.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * w1[f] + in[f] * w3[f] : scalar(0); });
        }
        // correctInflowOutflow: boundary faces take phi1 alpha1.
        {
            scalar* o = alphaPhic1.values().data();
            const scalar* ph = p1.phi->values().data();
            const scalar* ab = alpha1.boundary().data();
            const label nb = ctx.nBoundaryFaces();
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (v.boundaryActive[b] != 0) o[ni + b] = ph[ni + b] * ab[b];
                });
        }

        const scalar psiMax = p1.alphaMax;
        if (nAlphaSubCycles_ > 1) {
            const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
            const scalar rDts = scalar(1) / dts;
            // LTS: localRSubDeltaT = nAlphaSubCycles rDeltaT.
            Array<scalar> rSub;
            if (lts_) {
                rSub = Array<scalar>(nc);
                scalar* o = rSub.data();
                const scalar* r = rDeltaT_->internal().data();
                const scalar n = static_cast<scalar>(nAlphaSubCycles_);
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = n * r[c]; });
            }
            Array<scalar> psi0 = p1.alpha0.clone();
            // OpenFOAM's sub-cycle stores alpha1's old levels again from the
            // second sub-step on (the old-old one takes the old one), and
            // restores only the old level afterwards: with Crank-Nicolson,
            // alpha1's old-old level is then the old level (two sub-steps)
            // or the result of sub-step n - 2.
            // v2412's subCycleField creates the old-old level when it is
            // constructed and restores it (with the old one) afterwards: the
            // old-old level is then that of an ordinary field.
            const bool esi2412 = !io::foundationLibraries() && io::v2412Dialect();
            if (cn_ && esi2412) (void)p1.alpha00.use(p1.alpha0);
            const bool shiftOldOld = cn_ && p1.alpha00.has && !esi2412;
            if (shiftOldOld && nAlphaSubCycles_ == 2) p1.alpha00.v = p1.alpha0.clone();
            for (label idx = 1; idx <= nAlphaSubCycles_; ++idx) {
                if (shiftOldOld && nAlphaSubCycles_ > 2 && idx == nAlphaSubCycles_ - 1)
                    p1.alpha00.v = alpha1.internal().clone();
                if (idx > 1) psi0 = alpha1.internal().clone();
                fv::surfaceScalarField alphaPhic10(ctx, "alphaPhic10", scalar(0));
                alphaPhic10.values() = alphaPhic1.values().clone();
                Array<scalar> spk(nc), suk(nc);
                {
                    scalar* a = spk.data();
                    scalar* b = suk.data();
                    const scalar* sp = Sp.data();
                    const scalar* su = Su.data();
                    const scalar* al = alpha1.internal().data();
                    const scalar fi = static_cast<scalar>(idx), fm = static_cast<scalar>(idx - 1);
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            a[c] = fi * sp[c];
                            b[c] = su[c] - fm * sp[c] * al[c];
                        });
                }
                fv::mules::explicitSolve(alpha1, psi0, rDts, *phi_, alphaPhic10, psiMax, scalar(0), mulesControls_,
                                         lts_ ? rSub.data() : nullptr, spk.data(), suk.data());
                scalar* o = p1.alphaPhi->values().data();
                const scalar* x = alphaPhic10.values().data();
                if (idx == 1) {
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = x[f]; });
                } else {
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] += x[f]; });
                }
            }
            scalar* o = p1.alphaPhi->values().data();
            const scalar n = static_cast<scalar>(nAlphaSubCycles_);
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] /= n; });
        } else {
            fv::mules::explicitSolve(alpha1, p1.alpha0, scalar(1) / dt, *phi_, alphaPhic1, psiMax, scalar(0),
                                     mulesControls_, lts_ ? rDeltaT_->internal().data() : nullptr, Sp.data(),
                                     Su.data());
            p1.alphaPhi->values() = alphaPhic1.values().clone();
        }
        // fvm::ddt(alpha1) - fvc::ddt(alpha1)
        //   - fvm::laplacian(alpha1alpha2f pPrimeByA, alpha1, "bounded");
        // alphaPhi1 += its flux.
        if (implicitPP) {
            fv::surfaceScalarField gam(ctx, "alpha1alpha2fpPrimeByA", scalar(0));
            {
                const scalar* a = a1a2f.values().data();
                const scalar* pp = pPrimeByA_->values().data();
                scalar* o = gam.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = a[f] * pp[f]; });
            }
            const RDt rdtv = rdt();
            fv::fvScalarMatrix M(alpha1);
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* a = alpha1.internal().data();
                const scalar* a0 = p1.alpha0.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        D[c] = rdtv[c] * v.m.V[c];
                        S[c] = rdtv[c] * a0[c] * v.m.V[c];
                        S[c] += v.m.V[c] * (rdtv[c] * (a[c] - a0[c]));
                    });
            }
            M -= fv::fvm::laplacian(gam, alpha1, schemes_.laplacian("bounded"), gs);
            const double relax = fv::relaxFactor(case_.fvSolution(), "equations", an, finalIter_);
            if (relax > 0) M.relax(static_cast<scalar>(relax));
            logSolve(M.solve(linearSolver(finalIter_ ? an + "Final" : an)));
            const auto fl = M.flux();
            const scalar* x = fl.values().data();
            scalar* o = p1.alphaPhi->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] += x[f]; });
        }

        // alphaRhoPhi1 = rho1f alphaPhi1; alphaPhi2 = phi - alphaPhi1 (boundary:
        // phi2 alpha2); alphaRhoPhi2 = rho2f alphaPhi2.
        {
            const auto r1f = fv::fvc::interpolate(*p1.thermo->rhoField());
            const auto r2f = fv::fvc::interpolate(*p2.thermo->rhoField());
            const scalar* r1 = r1f.values().data();
            const scalar* r2 = r2f.values().data();
            const scalar* ap1 = p1.alphaPhi->values().data();
            const scalar* ph = phi_->values().data();
            const scalar* ph2 = p2.phi->values().data();
            const scalar* a2b = alpha2.boundary().data();
            scalar* arp1 = p1.alphaRhoPhi->values().data();
            scalar* ap2 = p2.alphaPhi->values().data();
            scalar* arp2 = p2.alphaRhoPhi->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        arp1[f] = 0;
                        ap2[f] = 0;
                        arp2[f] = 0;
                        return;
                    }
                    arp1[f] = r1[f] * ap1[f];
                    const scalar a = f < ni ? ph[f] - ap1[f] : ph2[f] * a2b[f - ni];
                    ap2[f] = a;
                    arp2[f] = r2[f] * a;
                });
        }
        {
            // Phase-fraction report.
            const scalar* a = alpha1.internal().data();
            const scalar* ab = alpha1.boundary().data();
            // Sums, max and -min over cells in one reduction, then over the
            // (non-empty) boundary faces in a second: two host waits instead
            // of six, with the same values as separate reductions.
            const scalar big = std::numeric_limits<scalar>::max();
            const SumsMaxes<2> cr = parallel_sum<SumsMaxes<2>>(
                nc, VELA_LAMBDA(label c) {
                    SumsMaxes<2> e;
                    e.v[0] = a[c] * v.m.V[c];
                    e.v[1] = v.m.V[c];
                    e.v[2] = a[c];
                    e.v[3] = -a[c];
                    return e;
                });
            scalar s[2] = {cr.v[0], cr.v[1]};
            parallel::sum(s, 2);
            scalar mx = nc > 0 ? cr.v[2] : -big;
            scalar mn = nc > 0 ? -cr.v[3] : big;
            const label nb = ctx.nBoundaryFaces();
            if (nb > 0) {
                const SumsMaxes<0> br = parallel_sum<SumsMaxes<0>>(
                    nb, VELA_LAMBDA(label b) {
                        SumsMaxes<0> e;
                        e.v[0] = v.boundaryActive[b] != 0 ? ab[b] : -big;
                        e.v[1] = v.boundaryActive[b] != 0 ? -ab[b] : -big;
                        return e;
                    });
                mx = std::max(mx, br.v[0]);
                mn = std::min(mn, -br.v[1]);
            }
            log_ << an << " volume fraction = " << num(s[0] / s[1]) << "  Min(" << an << ") = " << num(mn) << "  Max("
                 << an << ") = " << num(mx) << "\n";
        }
        // alpha1 within [0, 1] (v2412 reactingTwoPhaseEulerFoam: [SMALL,
        // 1 - SMALL]), alpha2 = 1 - alpha1.
        {
            const SW a = wr(alpha1);
            const SP a1 = rd(alpha1);
            Array<scalar> tb(ctx.nBoundaryFaces());
            const SW o = {alpha2.internal().data(), tb.data()};
            const scalar lo = reacting_ && io::v2412Dialect() ? kSmallValue : scalar(0);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    a(k, b) = minS(maxS(a(k, b), lo), scalar(1) - lo);
                    o(k, b) = scalar(1) - a1(k, b);
                });
            assignBoundary(alpha2, tb);
        }
    }
    profileMark("alpha equation");
}

// ============================================================== momentum

void TwoPhaseEulerSolver::continuityErrors(int i) {
    // contErr = ddt(alpha, rho) + div(alphaRhoPhi)
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const label nc = ctx_->nCells();
    if (!ph.hasAlpha0) {
        // OpenFOAM stores the old level of alpha2 the first time it is
        // asked for: here, after the first phase-fraction solution.
        ph.alpha0 = ph.alpha->internal().clone();
        ph.alpha0B = ph.alpha->boundary().clone();
        ph.hasAlpha0 = true;
    }
    if (ph.stationary) {
        // StationaryPhaseModel: no continuity error; the pressure equation's
        // compressibility part still takes ddt(alpha, rho) (contErrFlow).
        const RDt rDt = rdt();
        ph.contErrSrc = Array<scalar>();
        ph.contErrFlow = Array<scalar>(nc);
        scalar* o = ph.contErr.data();
        scalar* fl = ph.contErrFlow.data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alpha0.data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar* r0 = ph.rho0.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                o[c] = 0;
                fl[c] = rDt[c] * (a[c] * r[c] - a0[c] * r0[c]);
            });
        return;
    }
    const auto div = fv::fvc::div(*ph.alphaRhoPhi);
    const RDt rDt = rdt();
    scalar* o = ph.contErr.data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* r = ph.thermo->rhoField()->internal().data();
    const scalar* r0 = ph.rho0.data();
    const scalar* d = div.internal().data();
    if (cn_) {
        // fvc::ddt(alpha, rho) = rDtCoef (alpha rho - alpha0 rho0) - oc ddt0
        CnDdt0<scalar>& z = cnScalar("ddt0(" + ph.alpha->name() + ",thermo:rho." + ph.name + ")", 0);
        const CnStep st = cnStep("ddt(" + ph.alpha->name() + ",thermo:rho." + ph.name + ")", z);
        if (st.evaluate)
            euler::cnAdvanceProduct<scalar>(z.c, nc, st.rDtCoef0, st.oc, nullptr, a0, r0, nullptr,
                                            ph.alpha00.use(ph.alpha0), ph.rho00.use(ph.rho0));
        const scalar* d0 = z.c.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) { o[c] = (st.rDtCoef * (a[c] * r[c] - a0[c] * r0[c]) - st.oc * d0[c]) + d[c]; });
    } else if (bw_) {
        // backward fvc::ddt(alpha, rho): rDeltaT (c alpha rho - c0 alpha0
        // rho0 + c00 alpha00 rho00), weighted by rho's old levels.
        const BwCoef w = bwCoef(ph.rho00.has);
        const scalar* a00 = ph.alpha00.use(ph.alpha0);
        const scalar* r00 = ph.rho00.use(ph.rho0);
        const scalar rd = rDt.s;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                o[c] = rd * (w.c * a[c] * r[c] - w.c0 * a0[c] * r0[c] + w.c00 * a00[c] * r00[c]) + d[c];
            });
    } else {
        // (a moving mesh: the old part in the old volume, alpha0 rho0 V0/V)
        const fv::FvView v = ctx_->view();
        if (v.m.V0 != v.m.V)
            parallel_for(
                nc,
                VELA_LAMBDA(label c) { o[c] = rDt[c] * (a[c] * r[c] - a0[c] * r0[c] * v.m.V0[c] / v.m.V[c]) + d[c]; });
        else
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt[c] * (a[c] * r[c] - a0[c] * r0[c]) + d[c]; });
    }
    // - (fvOptions(alpha, rho) & rho): the mass sources of the phase.
    ph.contErrSrc = Array<scalar>();
    ph.contErrFlow = Array<scalar>();
    Array<scalar> m;
    if (phaseOptionMass(i, m)) {
        ph.contErrFlow = ph.contErr.clone();
        const scalar* mm = m.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + (-mm[c]); });
        ph.contErrSrc = Array<scalar>(nc);
        scalar* cs = ph.contErrSrc.data();
        parallel_for(nc, VELA_LAMBDA(label c) { cs[c] = -mm[c]; });
    }
}

bool TwoPhaseEulerSolver::phaseOptionMass(int i, Array<scalar>& m) {
    // OpenFOAM 13 with several velocity groups: + the population balance's
    // interfacial mass transfer dmdt of the phase (phaseSystem::
    // correctContinuityError and compressibilityEqns take both).
    const Array<scalar>* pbDmdt = nullptr;
    if (of13_ && pb13_.on && static_cast<std::size_t>(i) < pb13_.dmdt.size() &&
        !pb13_.dmdt[static_cast<std::size_t>(i)].empty())
        pbDmdt = &pb13_.dmdt[static_cast<std::size_t>(i)];
    const auto addDmdt = [&](bool have) {
        if (!pbDmdt) return have;
        const label nc = ctx_->nCells();
        if (!have) zeroedArrayS(m, nc);
        scalar* o = m.data();
        const scalar* d = pbDmdt->data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + d[c]; });
        return true;
    };
    if (fvOptions_->empty()) {
        m = Array<scalar>();
        return addDmdt(of13PhaseChangeMass(i, m));
    }
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    fv::volScalarField& rho = const_cast<fv::volScalarField&>(*ph.thermo->rhoField());
    fv::fvScalarMatrix M(rho);
    if (!addPhaseSources(*fvOptions_, M, "thermo:rho." + ph.name)) {
        m = Array<scalar>();
        return addDmdt(of13PhaseChangeMass(i, m));
    }
    // OpenFOAM's (M & rho) of the option matrix (its sources on the
    // left-hand side; Vela's options add theirs to the right-hand side).
    const label nc = ctx_->nCells();
    m = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const scalar* D = M.ldu().diag().data();
    const scalar* S = M.source().data();
    const scalar* r = rho.internal().data();
    scalar* o = m.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (S[c] - D[c] * r[c]) / v.m.V[c]; });
    of13PhaseChangeMass(i, m);
    return addDmdt(true);
}

void TwoPhaseEulerSolver::addOptionMassToPressure(int i, Array<scalar>& s) {
    Array<scalar> m;
    if (!phaseOptionMass(i, m)) return;
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    const scalar* mm = m.data();
    const scalar* r = phases_[static_cast<std::size_t>(i)].thermo->rhoField()->internal().data();
    scalar* S = s.data();
    parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (mm[c] / r[c]); });
}

void TwoPhaseEulerSolver::assembleMomentum(int i, const Array<scalar>& Kd, const Array<scalar>& Vm, bool finalIter,
                                           const Array<Vec3>* vmOther, const Array<Vec3>* vmMrfOther) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    // The other phase's DDtU (two phases), or the multiphase sum.
    const Vec3* ddOther = vmOther || of13_ ? nullptr
                          : faceMomentum_  ? ugradUPsi_[static_cast<std::size_t>(1 - i)].data()
                                           : phases_[static_cast<std::size_t>(1 - i)].DDtU.data();
    fv::volVectorField& U = *ph.U;
    const std::string un = U.name();
    const RDt rDt = rdt();
    const fv::GradScheme gs = schemes_.grad("grad(" + un + ")");

    // fvm::ddt(alpha, rho, U) + fvm::div(alphaRhoPhi, U) - fvm::Sp(contErr, U)
    const fv::DivScheme ds = schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + un + ")");
    // linearUpwind names its own gradient scheme (e.g. "limited").
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    auto M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*ph.alphaRhoPhi, U, ds, dg));
    {
        scalar* D = M->ldu().diag().data();
        Vec3* S = M->source().data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alpha0.data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar* r0 = ph.rho0.data();
        const Vec3* u0 = U.oldTime().data();
        const scalar* ce = ph.contErr.data();
        if (faceMomentum_ && of13_) {
            // OpenFOAM 13 UfEqn: no ddt, fvm::SuSp(fvc::ddt(alpha, rho) -
            // contErr, U).
            const Vec3* u = U.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar sp = rDt[c] * (a[c] * r[c] - a0[c] * r0[c]) - ce[c];
                    D[c] += V * maxS(sp, scalar(0));
                    S[c] -= (V * minS(sp, scalar(0))) * u[c];
                });
        } else if (faceMomentum_) {
            // UfEqn: no ddt, - fvm::Sp(fvc::div(alphaRhoPhi), U) and
            // fvm::SuSp(-continuityErrorSources, U) (reactingEulerFoam; the
            // twoPhaseEulerFoam pUf equations have no source term).
            const auto dv = fv::fvc::div(*ph.alphaRhoPhi);
            const scalar* d = dv.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { D[c] = D[c] - v.m.V[c] * d[c]; });
            if (reacting_ && !ph.contErrSrc.empty()) {
                const scalar* cs = ph.contErrSrc.data();
                const Vec3* u = U.internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar sp = -cs[c];
                        D[c] += v.m.V[c] * maxS(sp, scalar(0));
                        S[c] -= (v.m.V[c] * minS(sp, scalar(0))) * u[c];
                    });
            }
        } else if (reacting_ && bw_) {
            // backward fvm::ddt(alpha, rho, U): diag c rDeltaT alpha rho V,
            // source rDeltaT V (c0 alpha0 rho0 U0 - c00 alpha00 rho00 U00).
            const BwCoef w = bwCoef(ph.U00.has);
            const Vec3* u00 = ph.U00.use(U.oldTime());
            const scalar* a00 = ph.alpha00.use(ph.alpha0);
            const scalar* r00 = ph.rho00.use(ph.rho0);
            const Vec3* u = U.internal().data();
            const scalar cr = w.c * rDt.s, rd = rDt.s;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = cr * a[c] * r[c] * V + D[c];
                    S[c] = (rd * V) * (w.c0 * a0[c] * r0[c] * u0[c] - w.c00 * a00[c] * r00[c] * u00[c]) + S[c];
                    const scalar sp = -ce[c];
                    D[c] += V * maxS(sp, scalar(0));
                    S[c] -= (V * minS(sp, scalar(0))) * u[c];
                });
        } else if (reacting_) {
            // + fvm::SuSp(-contErr, U); Crank-Nicolson fvm::ddt(alpha, rho, U)
            // as in the twoPhaseEulerFoam branch below.
            CnStep st;
            st.rDtCoef = rDt.s;
            const Vec3* d0 = nullptr;
            if (cn_) {
                const std::string k = ph.alpha->name() + ",thermo:rho." + ph.name + "," + un;
                CnDdt0<Vec3>& z = cnVector("ddt0(" + k + ")", 0);
                st = cnStep("ddt(" + k + ")", z);
                const Vec3* u00 = ph.U00.use(U.oldTime());
                const scalar* a00 = ph.alpha00.use(ph.alpha0);
                const scalar* r00 = ph.rho00.use(ph.rho0);
                if (st.evaluate) euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, a0, r0, u0, a00, r00, u00);
                d0 = z.c.data();
            }
            const Vec3* u = U.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = (d0 ? st.rDtCoef : rDt[c]) * a[c] * r[c] * V + D[c];
                    if (d0)
                        S[c] = (st.rDtCoef * a0[c] * r0[c] * u0[c] + st.oc * d0[c]) * V + S[c];
                    else
                        S[c] = rDt[c] * a0[c] * r0[c] * u0[c] * v.m.V0[c] + S[c];
                    const scalar sp = -ce[c];
                    D[c] += V * maxS(sp, scalar(0));
                    S[c] -= (V * minS(sp, scalar(0))) * u[c];
                });
        } else if (cn_) {
            // fvm::ddt(alpha, rho, U): diag rDtCoef alpha rho V, source
            // (rDtCoef alpha0 rho0 U0 + oc ddt0) V.
            const std::string k = ph.alpha->name() + ",thermo:rho." + ph.name + "," + un;
            CnDdt0<Vec3>& z = cnVector("ddt0(" + k + ")", 0);
            const CnStep st = cnStep("ddt(" + k + ")", z);
            const Vec3* u00 = ph.U00.use(U.oldTime());
            const scalar* a00 = ph.alpha00.use(ph.alpha0);
            const scalar* r00 = ph.rho00.use(ph.rho0);
            if (st.evaluate) euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, a0, r0, u0, a00, r00, u00);
            const Vec3* d0 = z.c.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = st.rDtCoef * a[c] * r[c] * V + D[c];
                    S[c] = (st.rDtCoef * a0[c] * r0[c] * u0[c] + st.oc * d0[c]) * V + S[c];
                    D[c] -= V * ce[c];
                });
        } else {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = rDt[c] * a[c] * r[c] * V + D[c];
                    S[c] = rDt[c] * a0[c] * r0[c] * u0[c] * V + S[c];
                    D[c] -= V * ce[c];
                });
        }
    }
    // + MRF.DDt(alpha rho + Vm, U): the field (alpha rho + Vm)(Omega x U),
    // zero outside the zones, added to the matrix before the stress term
    // (OpenFOAM's order of summation).
    if (!mrf_->empty()) {
        Array<Vec3> acc(nc);
        Vec3* ac = acc.data();
        parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = Vec3{}; });
        mrf_->addAcceleration(U, acc);
        Vec3* S = M->source().data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar* vm = Vm.data();
        // UfEqn (faceMomentum): MRF.DDt(alpha rho, U) only; the virtual
        // mass's frame term is in UgradU.
        if (faceMomentum_)
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * ((a[c] * r[c]) * ac[c]); });
        else
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * ((a[c] * r[c] + vm[c]) * ac[c]); });
        // MRF.DDt(Vm, U - U_other): the other phases' part.
        if (vmMrfOther) {
            const Vec3* mo = vmMrfOther->data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * mo[c]; });
        }
    }
    // + divDevRhoReff: - div((alpha rho nuEff) dev2(T(grad(U)))) -
    // laplacian(alpha rho nuEff, U), nuEff = nut + mu/rho. phasePressure
    // has none.
    if (dynamic_cast<const models::KineticTheory*>(ph.turbulence.get())) {
        kineticTheoryStress(i, *M);
    } else if (!dynamic_cast<const models::PhasePressure*>(ph.turbulence.get())) {
        // (OpenFOAM Foundation names the phase density rho.<phase>.)
        const std::string gname = "((" + ph.alpha->name() + (io::foundationDialect() ? "*rho." : "*thermo:rho.") +
                                  ph.name + ")*nuEff." + ph.name + ")";
        (void)schemes_.div("div((" + gname + "*dev2(T(grad(" + un + ")))))");
        fv::volScalarField gamma = calculated(ctx, gname);
        {
            fv::volScalarField nuEff = calculated(ctx, "nuEff");
            phaseNuEff(i, nuEff);
            const SP a = rd(*ph.alpha);
            const SP r = rd(*ph.thermo->rhoField());
            const SP ne = rd(nuEff);
            const SW o = wr(gamma);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * r(k, b) * ne(k, b); });
        }
        const auto gradUp = fv::fvc::gradShared(U, gs);
        const fv::volTensorField& gradU = *gradUp;
        fv::volTensorField tau(ctx, "tau", Tensor{}, "calculated");
        {
            const scalar* mi = gamma.internal().data();
            const scalar* mb = gamma.boundary().data();
            const Tensor* gi = gradU.internal().data();
            const Tensor* gb = gradU.boundary().data();
            Tensor* ti = tau.internal().data();
            Tensor* tb = tau.boundary().data();
            // OpenFOAM 13 (linearViscousStress): div(interpolate(gamma) (Sf &
            // interpolate(dev2(T(grad(U)))))).
            const bool split = of13_;
            parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = muDev2T(split ? scalar(1) : mi[c], gi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = muDev2T(split ? scalar(1) : mb[b], gb[b]); });
        }
        auto divTau = of13_ ? fv::fvc::div(gamma, tau) : fv::fvc::div(tau);
        fv::fvVectorMatrix L =
            -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gname + "," + un + ")"), gs);
        L.addSource(divTau.internal(), 1);
        *M += L;
    }
    // == - Vm (fvm::ddt(U) + fvm::div(phi, U) - fvm::Sp(div(phi), U) - DDtU_other)
    // (OpenFOAM 13: the drag and virtual mass couple in the pressure
    // corrector instead.)
    if (!of13_) {
        const fv::DivScheme dsp = schemes_.div("div(" + ph.phi->name() + "," + un + ")");
        const fv::GradScheme dgp = dsp.interp.gradName.empty() ? gs : schemes_.grad(dsp.interp.gradName);
        fv::fvVectorMatrix B = fv::fvm::div(*ph.phi, U, dsp, dgp);
        const auto divPhi = fv::fvc::div(*ph.phi);
        // faceMomentum: UgradU_i carries + MRF.DDt(U) (Omega x U).
        Array<Vec3> accU;
        if (faceMomentum_ && !mrf_->empty()) {
            accU = Array<Vec3>(nc);
            Vec3* ac = accU.data();
            parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = Vec3{}; });
            mrf_->addAcceleration(U, accU);
        }
        {
            scalar* D = B.ldu().diag().data();
            Vec3* S = B.source().data();
            const Vec3* u0 = U.oldTime().data();
            // Crank-Nicolson fvm::ddt(U): diag rDtCoef V, source (rDtCoef U0
            // + oc ddt0(U)) V (ddt0(U) shared with DDtU's fvc::ddt(U)).
            CnStep cst;
            cst.rDtCoef = rDt.s;
            const Vec3* cd0 = nullptr;
            if (cn_ && !faceMomentum_) {
                CnDdt0<Vec3>& z = cnVector("ddt0(" + un + ")", 0);
                cst = cnStep("ddt(" + un + ")", z);
                const Vec3* u00 = ph.U00.use(U.oldTime());
                const std::size_t ui = static_cast<std::size_t>(i);
                const bool snaps = ui < cnZSnap_.size() && !cnZSnap_[ui].empty();
                if (ui < cnVmUses_.size() && (cnVmUses_[ui].size() > 1 || snaps)) {
                    // reactingMultiphaseEulerFoam: one fvm::ddt(U) per
                    // virtual-mass pair, each advancing ddt0(U); the summed
                    // Vm row scaling below takes sum(Vm_k ddt0_k)/Vm.
                    cnVmZ_ = Array<Vec3>(nc);
                    Vec3* w = cnVmZ_.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { w[c] = Vec3{}; });
                    std::size_t use = 0;
                    for (const Array<scalar>& vk : cnVmUses_[ui]) {
                        const bool snap = snaps && use < cnZSnap_[ui].size();
                        if (cst.evaluate && !snap)
                            euler::cnAdvanceProduct<Vec3>(z.c, nc, cst.rDtCoef0, cst.oc, nullptr, nullptr, u0, nullptr,
                                                          nullptr, u00);
                        const scalar* k = vk.data();
                        const Vec3* zc = snap ? cnZSnap_[ui][use].data() : z.c.data();
                        ++use;
                        parallel_for(nc, VELA_LAMBDA(label c) { w[c] = w[c] + k[c] * zc[c]; });
                    }
                    const scalar* vs = Vm.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { w[c] = vs[c] != 0 ? w[c] / vs[c] : Vec3{}; });
                    cd0 = cnVmZ_.data();
                    if (snaps) cnZSnap_[ui].clear();
                } else {
                    if (cst.evaluate)
                        euler::cnAdvanceProduct<Vec3>(z.c, nc, cst.rDtCoef0, cst.oc, nullptr, nullptr, u0, nullptr,
                                                      nullptr, u00);
                    cd0 = z.c.data();
                }
            }
            const Vec3* acU = accU.empty() ? nullptr : accU.data();
            const scalar* dp = divPhi.internal().data();
            const Vec3* dd = ddOther;
            const bool face = faceMomentum_;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    if (face) {
                        // UgradU_i - (UgradU_j & U_j): no ddt terms.
                        D[c] = D[c] - V * dp[c];
                        if (acU) S[c] -= V * acU[c];
                        if (dd) S[c] += V * dd[c];
                        return;
                    }
                    if (cd0) {
                        D[c] = cst.rDtCoef * V + D[c];
                        S[c] = (cst.rDtCoef * u0[c] + cst.oc * cd0[c]) * V + S[c];
                    } else {
                        D[c] = rDt[c] * V + D[c];
                        S[c] = rDt[c] * u0[c] * V + S[c];
                    }
                    D[c] -= V * dp[c];
                    if (dd) S[c] += V * dd[c];
                });
        }
        // Row scaling by Vm (OpenFOAM's volScalarField * fvMatrix).
        {
            const linalg::LduMatrix& A = B.ldu();
            (void)A;
            const label nlf = B.ldu().nFaces();
            const auto addr = ctx.ldu().view();
            const label* lo = addr.lowerAddr;
            const label* up = addr.upperAddr;
            Span<scalar> lowerSpan = B.ldu().lower();
            scalar* L = lowerSpan.data();
            scalar* Uu = B.ldu().upper().data();
            scalar* D = B.ldu().diag().data();
            Vec3* S = B.source().data();
            const scalar* vm = Vm.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    D[c] *= vm[c];
                    S[c] = S[c] * vm[c];
                });
            // Coupled faces are interface coefficients nlf.. (one-sided, in the
            // row of the patch cell = the mesh owner).
            const label nif = ctx.nInternalFaces();
            const label* fo = ctx.view().m.owner;
            if (nif > 0)
                parallel_for(
                    nif, VELA_LAMBDA(label f) {
                        if (f < nlf) {
                            Uu[f] *= vm[lo[f]];
                            L[f] *= vm[up[f]];
                        } else {
                            Uu[f] *= vm[fo[f]];
                            L[f] *= vm[fo[f]];
                        }
                    });
            Vec3* ic = B.internalCoeffs().data();
            Vec3* bc = B.boundaryCoeffs().data();
            const label ni = ctx.nInternalFaces();
            if (nb > 0)
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        const scalar s = vm[v.m.owner[ni + b]];
                        ic[b] = ic[b] * s;
                        bc[b] = bc[b] * s;
                    });
            // + sum Vm DDtU_other (multiphase).
            if (vmOther) {
                const Vec3* mo = vmOther->data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * mo[c]; });
            }
        }
        if (reacting_) {
            // momentumTransfer: mt = -fvm::Sp(Kd, U) - Vm (...), U1Eqn =
            // UEqn - mt (before the relaxation); only the diagonal is not
            // exact negation.
            scalar* D = B.ldu().diag().data();
            const scalar* k = Kd.data();
            // The mass-transfer pairs: phase transfer, thermal phase change,
            // or the population balance's pDmdt (velocity group pairs).
            const std::vector<std::pair<std::pair<int, int>, const scalar*>> mtPairs = massTransferPairs();
            if (!mtPairs.empty()) {
                // + the mass transfer, pair by pair: phase 1 of a pair +=
                // dmdt21 U2 - fvm::Sp(dmdt21, U1), phase 2 -= dmdt12 U1 -
                // fvm::Sp(dmdt12, U2) (dmdt21 = posPart(dmdt), dmdt12 =
                // negPart(dmdt)); D and S hold mt until the end.
                Vec3* S = B.source().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        D[c] = -(v.m.V[c] * k[c]) - D[c];
                        S[c] = -S[c];
                    });
                for (const auto& mp : mtPairs) {
                    const int pa = mp.first.first, pb = mp.first.second;
                    if (pa != i && pb != i) continue;
                    const scalar* m = mp.second;
                    const Vec3* uo = phases_[static_cast<std::size_t>(i == pa ? pb : pa)].U->internal().data();
                    if (i == pa)
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar V = v.m.V[c];
                                const scalar d21 = maxS(m[c], scalar(0));
                                D[c] = D[c] + -(V * d21);
                                S[c] = S[c] + -(V * (d21 * uo[c]));
                            });
                    else
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar V = v.m.V[c];
                                const scalar d12 = minS(m[c], scalar(0));
                                D[c] = D[c] - -(V * d12);
                                S[c] = S[c] - -(V * (d12 * uo[c]));
                            });
                }
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        D[c] = -D[c];
                        S[c] = -S[c];
                    });
            } else {
                parallel_for(nc, VELA_LAMBDA(label c) { D[c] = -(-(v.m.V[c] * k[c]) - D[c]); });
            }
        }
        *M += B;
    }
    // == populationBalanceSystem::momentumTransfer() (OpenFOAM 13) +
    // fvOptions(alpha, rho, U)
    if (of13_ && pb13_.on) addPopBal13Momentum(i, *M);
    if (!fvOptions_->empty()) addPhaseSources(*fvOptions_, *M, un);
    if (!of13Pc_.empty()) of13PhaseChangeMomentum(i, *M);
    const double relax = fv::relaxFactor(case_.fvSolution(), "equations", un, finalIter);
    if (relax > 0) M->relax(static_cast<scalar>(relax));
    if (faceMomentum_) U.correctBoundaryConditions();
    if (!reacting_ && !faceMomentum_) {
        // += fvm::Sp(Kd, U)
        M->addSp(Kd);
        U.correctBoundaryConditions();
    }
    UEqn_[static_cast<std::size_t>(i)] = std::move(M);
}

// ============================================================== energy

void TwoPhaseEulerSolver::solveEnergy(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const RDt rDt = rdt();
    const int np = nPhases();
    Array<scalar> Kh;
    // Multiphase: the heat transfer of all pairs into each phase's matrix,
    // OneResistanceHeatTransferPhaseSystem::heatTransfer: per pair
    // K (T_other - T + he/Cpv) - fvm::Sp(K/Cpv, he) (diagonal tD, source tS).
    std::vector<Array<scalar>> tD, tS;
    std::vector<bool> heUpdated(static_cast<std::size_t>(np), false);
    // fluid.correctEnergyTransport(): every phase's alphat (with its wall
    // functions, from the energy conditions as the last corrector left them),
    // then the interface thermodynamics.
    if (reacting_)
        for (int i = 0; i < np; ++i) correctEnergyTransport(i);
    if (multiphaseSystem_ && !thermalPhaseChange_) {
        tD.resize(static_cast<std::size_t>(np));
        tS.resize(static_cast<std::size_t>(np));
        for (int i = 0; i < np; ++i) {
            zeroedArrayS(tD[static_cast<std::size_t>(i)], nc);
            zeroedArrayS(tS[static_cast<std::size_t>(i)], nc);
        }
        for (const MPair& pr : mpairs_) {
            if (!pr.ht[0] && !pr.ht[1]) continue;
            Array<scalar> Kp;
            pairHeatTransfer(pr, Kp);
            for (int side = 0; side < 2; ++side) {
                const int i = side == 0 ? pr.a : pr.b;
                const int j = side == 0 ? pr.b : pr.a;
                Phase& ph = phases_[static_cast<std::size_t>(i)];
                fv::volScalarField cpv = calculated(ctx, "Cpv");
                phaseCp(i, cpv, true);
                scalar* dX = tD[static_cast<std::size_t>(i)].data();
                scalar* sX = tS[static_cast<std::size_t>(i)].data();
                const scalar* kh = Kp.data();
                const scalar* To = phases_[static_cast<std::size_t>(j)].thermo->T().internal().data();
                const scalar* Ti = ph.thermo->T().internal().data();
                if (!heUpdated[static_cast<std::size_t>(i)]) updatePhaseEnergyBoundaries(i);
                heUpdated[static_cast<std::size_t>(i)] = true;
                const scalar* h = ph.thermo->he().internal().data();
                const scalar* cv = cpv.internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        dX[c] += -(V * (kh[c] / cv[c]));
                        sX[c] += -(V * (kh[c] * ((To[c] - Ti[c]) + h[c] / cv[c])));
                    });
            }
        }
        // The mass transfer of the population balance's pairs, per pair
        // (phase 1, phase 2):
        //   eqn1 += dmdt21 he2 - fvm::Sp(dmdt21, he1) + dmdt21 (K2 - K1)
        //   eqn2 -= dmdt12 he1 - fvm::Sp(dmdt12, he2) + dmdt12 (K1 - K2)
        // (dmdt21 = posPart(dmdt), dmdt12 = negPart(dmdt)), each a matrix
        // of its own added to the phase's.
        addMassTransferEnergy(tD, tS);
    } else if (thermalPhaseChange_) {
        // correctEnergyTransport: the interface temperature and the
        // interfacial mass transfer at the start of each energy corrector.
        correctInterfaceThermo();
        tD.resize(static_cast<std::size_t>(np));
        tS.resize(static_cast<std::size_t>(np));
        for (int i = 0; i < np; ++i) {
            updatePhaseEnergyBoundaries(i);
            heUpdated[static_cast<std::size_t>(i)] = true;
            phaseChangeHeatTransfer(i, tD[static_cast<std::size_t>(i)], tS[static_cast<std::size_t>(i)]);
        }
    } else {
        heatTransferCoefficient(Kh);
        // basicTwoPhaseSystem with phase transfer: its mass transfer terms
        // (added to the heat transfer below).
        if (!deposition_.empty()) {
            tD.resize(2);
            tS.resize(2);
            for (int i = 0; i < 2; ++i) {
                zeroedArrayS(tD[static_cast<std::size_t>(i)], nc);
                zeroedArrayS(tS[static_cast<std::size_t>(i)], nc);
            }
            addMassTransferEnergy(tD, tS);
        }
    }
    const Vec3 g = g_;
    std::vector<std::unique_ptr<fv::fvScalarMatrix>> Eq(static_cast<std::size_t>(np));
    for (int i = 0; i < np; ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        // Isothermal phases have no energy equation.
        if (ph.isothermalPhase) continue;
        const Phase& po = phases_[static_cast<std::size_t>(multiphaseSystem_ ? i : 1 - i)];
        thermo::FluidThermo& th = *ph.thermo;
        fv::volScalarField& he = th.he();
        const bool enthalpy = th.properties().energy == thermo::ThermoProperties::sensibleEnthalpy;
        // The phase's energy field name, e.<phase> or h.<phase>.
        const std::string hn = (enthalpy ? "h." : "e.") + ph.name;
        // OpenFOAM updates the energy (and so the temperature) conditions
        // once per energy corrector, at the first fvm term on he (the heat
        // transfer when there is one): stateful conditions (relaxed wall
        // temperatures) must not update twice.
        if (!heUpdated[static_cast<std::size_t>(i)]) updatePhaseEnergyBoundaries(i);
        if (k2412()) createK2412(i);
        const fv::GradScheme gs = schemes_.grad("grad(" + hn + ")");
        const fv::DivScheme hds = schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + hn + ")");
        auto M =
            std::make_unique<fv::fvScalarMatrix>(fv::fvm::div(*ph.alphaRhoPhi, he, hds, schemes_.divGrad(hds, hn)));
        const fv::DivScheme Kds = schemes_.div("div(" + ph.alphaRhoPhi->name() + ",K." + ph.name + ")");
        const auto divK = fv::fvc::div(*ph.alphaRhoPhi, *ph.K, Kds, schemes_.divGrad(Kds, "K." + ph.name));
        const auto divP = fv::fvc::div(*ph.alphaPhi, *pStatic_, schemes_.div("div(" + ph.alphaPhi->name() + ",p)"),
                                       schemes_.grad("grad(p)"));
        {
            scalar* D = M->ldu().diag().data();
            scalar* S = M->source().data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* a0 = ph.alpha0.data();
            const scalar* r = th.rhoField()->internal().data();
            const scalar* r0 = ph.rho0.data();
            const scalar* h0 = he.oldTime().data();
            const scalar* ce = ph.contErr.data();
            const scalar* k = ph.K->internal().data();
            // reactingEulerFoam rebuilds K after each corrector, so its old
            // level is K itself.
            const scalar* k0 = reacting_ && !k2412() ? k : ph.K0.data();
            const scalar* dk = divK.internal().data();
            const scalar* dpp = divP.internal().data();
            const scalar* p = pStatic_->internal().data();
            // p ddt(alpha1) in both phases' equations (as OpenFOAM v1912's
            // twoPhaseEulerFoam); reactingEulerFoam and v2412's
            // twoPhaseEulerFoam use the phase's own.
            const bool ownAlpha = reacting_ || (!io::foundationDialect() && io::v2412Dialect());
            const Phase& pw = ownAlpha ? ph : phases_[0];
            const scalar* b1 = pw.alpha->internal().data();
            const scalar* b10 = pw.alpha0.data();
            const scalar pwL = reacting_ ? ph.pressureWorkAlphaLimit : scalar(0);
            const bool pw2412 = reacting_ && !io::foundationDialect() && io::v2412Dialect();
            // Enthalpy: - alpha dpdt. reactingEulerFoam: when the phase's
            // thermo has dpdt (filtered in the same way); twoPhaseEulerFoam
            // shares one dpdt field, computed when either thermo has dpdt.
            bool anyDpdt = false;
            for (const Phase& q : phases_) anyDpdt = anyDpdt || q.thermo->dpdt();
            const scalar* dpdt = enthalpy && (reacting_ ? th.dpdt() : anyDpdt) ? dpdt_.data() : nullptr;
            // Crank-Nicolson (twoPhaseEulerFoam): fvm::ddt(alpha, rho, he),
            // fvc::ddt(alpha, rho, K) and fvc::ddt(alpha1), in OpenFOAM's
            // order (ddt0(alpha1) advances once in each phase's equation).
            CnStep sh, sk, sa;
            sh.rDtCoef = sk.rDtCoef = sa.rDtCoef = rDt.s;
            const scalar *dh0 = nullptr, *dk0 = nullptr, *da0 = nullptr;
            if (cn_) {
                const std::string ar = ph.alpha->name() + ",thermo:rho." + ph.name + ",";
                const scalar* a00 = ph.alpha00.use(ph.alpha0);
                const scalar* r00 = ph.rho00.use(ph.rho0);
                {
                    CnDdt0<scalar>& z = cnScalar("ddt0(" + ar + hn + ")", 0);
                    sh = cnStep("ddt(" + ar + hn + ")", z);
                    const scalar* h00 = ph.he00.use(he.oldTime());
                    if (sh.evaluate)
                        euler::cnAdvanceProduct<scalar>(z.c, nc, sh.rDtCoef0, sh.oc, a0, r0, h0, a00, r00, h00);
                    dh0 = z.c.data();
                }
                {
                    const std::string kn = ar + ph.K->name();
                    CnDdt0<scalar>& z = cnScalar("ddt0(" + kn + ")", 0);
                    sk = cnStep("ddt(" + kn + ")", z);
                    if (sk.evaluate)
                        // reactingEulerFoam's K is a new field at every
                        // use: its old and old-old levels are copies of it.
                        euler::cnAdvanceProduct<scalar>(z.c, nc, sk.rDtCoef0, sk.oc, a0, r0, k0, a00, r00,
                                                        reacting_ && !k2412() ? k : ph.K00.use(ph.K0));
                    dk0 = z.c.data();
                }
                if (!enthalpy) {
                    // ddt(alpha1) (twoPhaseEulerFoam) or the phase's own
                    // ddt(alpha) (reactingEulerFoam).
                    Phase& p1 = ownAlpha ? ph : phases_[0];
                    CnDdt0<scalar>& z = cnScalar("ddt0(" + p1.alpha->name() + ")", 0);
                    sa = cnStep("ddt(" + p1.alpha->name() + ")", z);
                    if (sa.evaluate)
                        euler::cnAdvanceProduct<scalar>(z.c, nc, sa.rDtCoef0, sa.oc, nullptr, nullptr, b10, nullptr,
                                                        nullptr, p1.alpha00.use(p1.alpha0));
                    da0 = z.c.data();
                }
            }
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = (dh0 ? sh.rDtCoef : rDt[c]) * a[c] * r[c] * V + D[c];
                    if (dh0)
                        S[c] = (sh.rDtCoef * a0[c] * r0[c] * h0[c] + sh.oc * dh0[c]) * V + S[c];
                    else
                        S[c] = rDt[c] * a0[c] * r0[c] * h0[c] * V + S[c];
                    D[c] -= V * ce[c];
                    scalar ddtK = (dk0 ? sk.rDtCoef : rDt[c]) * (a[c] * r[c] * k[c] - a0[c] * r0[c] * k0[c]);
                    if (dk0) ddtK -= sk.oc * dk0[c];
                    S[c] -= V * ddtK;
                    S[c] -= V * dk[c];
                    S[c] += V * (ce[c] * k[c]);
                    if (enthalpy) {
                        if (dpdt) {
                            scalar pw = a[c] * dpdt[c];
                            if (pwL > 0) pw = (maxS(a[c] - pwL, scalar(0)) / maxS(a[c] - pwL, pwL)) * pw;
                            S[c] += V * pw;
                        }
                        return;
                    }
                    scalar ddtA = (da0 ? sa.rDtCoef : rDt[c]) * (b1[c] - b10[c]);
                    if (da0) ddtA -= sa.oc * da0[c];
                    // OpenFOAM v2412's reactingEulerFoam: (ddt(alpha) -
                    // contErr/rho) p.
                    scalar pw = pw2412 ? dpp[c] + (ddtA - ce[c] / r[c]) * p[c] : dpp[c] + p[c] * ddtA;
                    // filterPressureWork: max(alpha - L, 0)/max(alpha - L, L).
                    if (pwL > 0) pw = (maxS(a[c] - pwL, scalar(0)) / maxS(a[c] - pwL, pwL)) * pw;
                    S[c] -= V * pw;
                });
        }
        {
            // - laplacian(alphaf alphaEff_f, he)
            // thermo.alphaEff(mut): v1912 passes the phase's mut as alphat.
            const auto af = fv::fvc::interpolate(*ph.alpha);
            const fv::volScalarField ae = [&] {
                if (!ph.turbulence) return th.alphahe();
                if (ph.alphat && !ph.alphatWriteOnly) return th.alphaEff(*ph.alphat);
                fv::volScalarField mut = calculated(ctx, "mut");
                phaseMut(i, mut);
                return th.alphaEff(mut);
            }();
            const auto aef = fv::fvc::interpolate(ae);
            fv::surfaceScalarField gamma(ctx, "alphaEff_f", scalar(0));
            scalar* o = gamma.values().data();
            const scalar* x = af.values().data();
            const scalar* y = aef.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = x[f] * y[f]; });
            fv::fvScalarMatrix L = fv::fvm::laplacian(gamma, he,
                                                      schemes_.laplacian("laplacian((interpolate(" + ph.alpha->name() +
                                                                         ")*interpolate(alphaEff))," + hn + ")"),
                                                      gs);
            *M -= L;
        }
        if (ph.chemistry && ph.reactionDone) {
            // == alpha Qdot (ReactingPhaseModel: the combustion model's Qdot)
            scalar* S = M->source().data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* q = ph.Qdot.data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (a[c] * q[c]); });
        }
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", hn, finalIter);
        // reactingEulerFoam relaxes after the heat transfer and gravity work.
        if (relax > 0 && !reacting_) M->relax(static_cast<scalar>(relax));
        {
            // -= (Kh (T_o - T) + Kh he/Cpv - fvm::Sp(Kh/Cpv, he) + alpha rho (U & g))
            // (reacting: Kh (T_o - T + he/Cpv))
            fv::volScalarField cpv = calculated(ctx, "Cpv");
            phaseCp(i, cpv, true);
            scalar* D = M->ldu().diag().data();
            scalar* S = M->source().data();
            const scalar* kh = Kh.data();
            const scalar* To = po.thermo->T().internal().data();
            const scalar* Ti = th.T().internal().data();
            const scalar* h = he.internal().data();
            const scalar* cv = cpv.internal().data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* r = th.rhoField()->internal().data();
            const Vec3* u = ph.U->internal().data();
            const bool re = reacting_;
            if (multiphaseSystem_ || thermalPhaseChange_) {
                const scalar* mD = tD[static_cast<std::size_t>(i)].data();
                const scalar* mS = tS[static_cast<std::size_t>(i)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        D[c] -= mD[c];
                        S[c] -= mS[c] - V * (a[c] * r[c] * dot(u[c], g));
                    });
            } else if (!tD.empty()) {
                // + the phase transfer's mass transfer terms.
                const scalar* mD = tD[static_cast<std::size_t>(i)].data();
                const scalar* mS = tS[static_cast<std::size_t>(i)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        const scalar f1 = kh[c] * ((To[c] - Ti[c]) + h[c] / cv[c]);
                        const scalar dX = -(V * (kh[c] / cv[c])) + mD[c];
                        const scalar sX = (-(V * f1) + mS[c]) - V * (a[c] * r[c] * dot(u[c], g));
                        D[c] -= dX;
                        S[c] -= sX;
                    });
            } else {
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        const scalar f1 = re ? kh[c] * ((To[c] - Ti[c]) + h[c] / cv[c])
                                             : kh[c] * (To[c] - Ti[c]) + kh[c] * h[c] / cv[c];
                        const scalar dX = -(V * (kh[c] / cv[c]));
                        const scalar sX = -(V * f1) - V * (a[c] * r[c] * dot(u[c], g));
                        D[c] -= dX;
                        S[c] -= sX;
                    });
            }
        }
        if (relax > 0 && reacting_) M->relax(static_cast<scalar>(relax));
        // -= fvOptions(alpha, rho, he)
        if (!fvOptions_->empty()) addPhaseSources(*fvOptions_, *M, hn);
        Eq[static_cast<std::size_t>(i)] = std::move(M);
    }
    for (int i = 0; i < np; ++i) {
        if (!Eq[static_cast<std::size_t>(i)]) continue;
        const thermo::FluidThermo& thi = *phases_[static_cast<std::size_t>(i)].thermo;
        const std::string hn = (thi.properties().energy == thermo::ThermoProperties::sensibleEnthalpy ? "h." : "e.") +
                               phases_[static_cast<std::size_t>(i)].name;
        // fvOptions.constrain(EEqn); solve; fvOptions.correct(he)
        if (!fvOptions_->empty()) fvOptions_->constrain(*Eq[static_cast<std::size_t>(i)], hn);
        auto perf = Eq[static_cast<std::size_t>(i)]->solve(linearSolver(finalIter ? hn + "Final" : hn));
        for (auto& sp : perf) sp.fieldName = hn;  // the phase's energy, e.<phase> or h.<phase>
        logSolve(perf);
        if (!fvOptions_->empty()) fvOptions_->correct(phases_[static_cast<std::size_t>(i)].thermo->he(), hn);
    }
    for (int i = 0; i < np; ++i) {
        thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(i)].thermo;
        // MultiComponentPhaseModel::correctThermo: the composition first.
        if (phases_[static_cast<std::size_t>(i)].multiComponent) {
            correctComposition(i);
            // The interfacial transfer follows the corrected fractions.
            if (interfaceComposition_) updateCompositionDmdt();
        }
        // ReactingPhaseModel::correctThermo sits below AnisothermalPhaseModel's:
        // the reaction is corrected after the composition and BEFORE the
        // thermo, i.e. with the temperature, density and viscosity of the
        // previous thermo correction.
        if (phases_[static_cast<std::size_t>(i)].chemistry) correctPhaseReaction(i);
        if (!phases_[static_cast<std::size_t>(i)].isothermalPhase) th.correct();
        if (phases_[static_cast<std::size_t>(i)].isothermalPhase) {
            // IsothermalPhaseModel::correctThermo (its base corrects only the
            // composition): he = he(p, T), the thermo, then T back.
            const Array<scalar> Tc = th.T().internal().clone();
            const Array<scalar> Tb = th.T().boundary().clone();
            th.setEnergyFrom(th.T());
            th.correct();
            th.T().setInternal(Tc);
            Array<scalar>& tb = th.T().boundary();
            const scalar* src = Tb.data();
            scalar* dst = tb.data();
            parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { dst[b] = src[b]; });
        }
        const scalar* T = th.T().internal().data();
        // Cells and (non-empty) boundary faces in one reduction (exact in
        // any order): one host wait instead of two.
        const scalar* Tb = th.T().boundary().data();
        const scalar mn = -parallel_max<scalar>(
            nc + ctx.nBoundaryFaces(),
            VELA_LAMBDA(label k) {
                if (k < nc) return -T[k];
                const label b = k - nc;
                return v.boundaryActive[b] != 0 ? -Tb[b] : std::numeric_limits<scalar>::lowest();
            },
            std::numeric_limits<scalar>::lowest());
        log_ << "min T." << phases_[static_cast<std::size_t>(i)].name << " " << num(mn) << "\n";
    }
    profileMark("energy");
}

// ============================================================== pressure

void TwoPhaseEulerSolver::phaseCompressibility(int i, Array<scalar>& diag, Array<scalar>& source,
                                               bool finalIter) const {
    // (contErr - (ddt(alpha) + div(alphaPhi)) rho)/rho
    //   + (alpha psi/rho) correction(fvm::ddt(p_rgh))
    if (transonic_) {
        transonicCompressibility(i, diag, source, finalIter);
        return;
    }
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    // (const for the pressure assembly; Crank-Nicolson's ddt0 state and the
    // lazily created old-old levels still change)
    TwoPhaseEulerSolver& self = const_cast<TwoPhaseEulerSolver&>(*this);
    Phase& ph = self.phases_[static_cast<std::size_t>(i)];
    const auto divAP = fv::fvc::div(*ph.alphaPhi);
    const RDt rDt = rdt();
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    scalar* D = diag.data();
    scalar* S = source.data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* r = ph.thermo->rhoField()->internal().data();
    const scalar* ps = ph.thermo->psi().internal().data();
    const scalar* ce = (ph.contErrFlow.empty() ? ph.contErr : ph.contErrFlow).data();
    const scalar* p = p_->internal().data();
    const scalar* p0 = pRghOld_.data();
    const scalar* dap = divAP.internal().data();
    // Crank-Nicolson: fvc::ddt(alpha_i) and the (corrected) fvm::ddt(p_rgh),
    // each advancing its ddt0 (twoPhaseEulerFoam's pEqnComp_i).
    CnStep sa, sp;
    sa.rDtCoef = sp.rDtCoef = rDt.s;
    const scalar *da0 = nullptr, *dp0 = nullptr;
    if (cn_) {
        {
            CnDdt0<scalar>& z = self.cnScalar("ddt0(" + ph.alpha->name() + ")", 0);
            sa = cnStep("ddt(" + ph.alpha->name() + ")", z);
            if (sa.evaluate)
                euler::cnAdvanceProduct<scalar>(z.c, nc, sa.rDtCoef0, sa.oc, nullptr, nullptr, a0, nullptr, nullptr,
                                                ph.alpha00.use(ph.alpha0));
            da0 = z.c.data();
        }
        {
            CnDdt0<scalar>& z = self.cnScalar("ddt0(" + p_->name() + ")", 0);
            sp = cnStep("ddt(" + p_->name() + ")", z);
            const scalar* p00 = self.pRgh00_.use(pRghOld_);
            if (sp.evaluate)
                euler::cnAdvanceProduct<scalar>(z.c, nc, sp.rDtCoef0, sp.oc, nullptr, nullptr, p0, nullptr, nullptr,
                                                p00);
            dp0 = z.c.data();
        }
    }
    if (bw_) {
        // backward (OpenFOAM 13/14, static mesh): (ddt(alpha, rho) +
        // div(alphaRhoPhi) - (ddt(alpha) + div(alphaPhi)) rho)/rho + (alpha
        // psi/rho) correction(fvm::ddt(p_rgh)), each ddt weighted by its own
        // field's old levels as they stand now (the continuity error was
        // evaluated earlier, possibly with other weights).
        const BwCoef wr = bwCoef(ph.rho00.has);
        const scalar* a00 = ph.alpha00.use(ph.alpha0);
        const scalar* r0 = ph.rho0.data();
        const scalar* r00 = ph.rho00.use(ph.rho0);
        const BwCoef wa = bwCoef(ph.alpha00.has);
        const BwCoef wp = bwCoef(self.pRgh00_.has);
        const scalar* p00 = self.pRgh00_.use(pRghOld_);
        const auto divARP = fv::fvc::div(*ph.alphaRhoPhi);
        const scalar* darp = divARP.internal().data();
        const scalar rd = rDt.s, cr = wp.c * rDt.s;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                const scalar d0 = cr * V;
                const scalar s0 = (rd * V) * (wp.c0 * p0[c] - wp.c00 * p00[c]);
                const scalar Mphi = (-(d0 * p[c]) + s0) / (-V);
                const scalar s1 = s0 + V * Mphi;
                const scalar fct = a[c] * ps[c] / r[c];
                const scalar ddtAR = rd * (wr.c * a[c] * r[c] - wr.c0 * a0[c] * r0[c] + wr.c00 * a00[c] * r00[c]);
                const scalar ddtA = rd * (wa.c * a[c] - wa.c0 * a0[c] + wa.c00 * a00[c]);
                const scalar e = ((ddtAR + darp[c]) - (ddtA + dap[c]) * r[c]) / r[c];
                D[c] = d0 * fct;
                S[c] = s1 * fct - V * e;
            });
        (void)ce;
        return;
    }
    // (a moving mesh: the old parts in the old volumes; OpenFOAM 13 adds the
    // mesh dilatation alpha div(meshPhi))
    const bool moving = v.m.V0 != v.m.V;
    Array<scalar> divMeshPhi;
    if (moving && of13_) {
        fv::surfaceScalarField mp(ctx, "meshPhi", scalar(0));
        mp.values() = meshPhi_.clone();
        divMeshPhi = fv::fvc::div(mp).internal().clone();
    }
    const scalar* dmp = divMeshPhi.empty() ? nullptr : divMeshPhi.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar d0 = (dp0 ? sp.rDtCoef : rDt[c]) * V;
            const scalar s0 = dp0 ? (sp.rDtCoef * p0[c] + sp.oc * dp0[c]) * V : rDt[c] * p0[c] * v.m.V0[c];
            const scalar Mphi = (-(d0 * p[c]) + s0) / (-V);
            const scalar s1 = s0 + V * Mphi;
            const scalar fct = a[c] * ps[c] / r[c];
            scalar ddtA = (da0 ? sa.rDtCoef : rDt[c]) * (moving ? a[c] - a0[c] * v.m.V0[c] / V : a[c] - a0[c]);
            if (da0) ddtA -= sa.oc * da0[c];
            const scalar e = (ce[c] - (ddtA + dap[c]) * r[c]) / r[c];
            D[c] = d0 * fct;
            S[c] = dmp ? (-(V * e) - V * (dmp[c] * a[c])) + s1 * fct : s1 * fct - V * e;
        });
}

void TwoPhaseEulerSolver::transonicCompressibility(int i, Array<scalar>& diag, Array<scalar>& source,
                                                   bool finalIter) const {
    // PIMPLE transonic yes:
    //   e + correction((alpha/rho)(psi ddt(p_rgh) + div(phid, p_rgh)
    //                              - Sp(div(phid), p_rgh))), relaxed,
    // with e = (contErr - (ddt(alpha) + div(alphaPhi)) rho)/rho and
    // phid = interpolate(psi) phi_i. The matrix part goes to
    // transonicComp_[i]; diag is zero and source holds -V e (the sources
    // added later by the callers go there too).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const label ni = ctx.nInternalFaces();
    const label nb = ctx.nBoundaryFaces();
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    fv::volScalarField& p = *p_;
    const fv::volScalarField& psi = ph.thermo->psi();
    const RDt rDt = rdt();

    const fv::surfaceScalarField psif = fv::fvc::interpolate(psi);
    fv::surfaceScalarField phid(ctx, "phid." + ph.name, scalar(0));
    {
        const scalar* a = psif.values().data();
        const scalar* b = ph.phi->values().data();
        scalar* o = phid.values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = a[f] * b[f]; });
    }
    const fv::DivScheme dS = schemes_.div("div(phid." + ph.name + "," + p.name() + ")");
    const fv::GradScheme gS = schemes_.grad(dS.interp.gradName.empty() ? "grad(" + p.name() + ")" : dS.interp.gradName);
    const auto divPhid = fv::fvc::div(phid);

    if (transonicComp_.size() < phases_.size()) transonicComp_.resize(phases_.size());
    auto M = std::make_unique<fv::fvScalarMatrix>(p);
    {
        // psi*fvm::ddt(p_rgh)
        scalar* D = M->ldu().diag().data();
        scalar* S = M->source().data();
        const scalar* ps = psi.internal().data();
        const scalar* p0 = pRghOld_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                D[c] = (rDt[c] * V) * ps[c];
                S[c] = (rDt[c] * p0[c] * V) * ps[c];
            });
    }
    *M += fv::fvm::div(phid, p, dS, gS);
    if (M->hasFaceFluxCorrection())
        throw std::runtime_error("div(phid." + ph.name + "," + p.name() +
                                 "): a corrected scheme cannot be scaled (OpenFOAM refuses it too)");
    *M -= fv::fvm::Sp(divPhid.internal(), p);
    // (alpha/rho)*M: each row scaled (OpenFOAM fvMatrix::operator*=).
    {
        Array<scalar> f(nc);
        scalar* fp = f.data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { fp[c] = a[c] / r[c]; });
        scalar* D = M->ldu().diag().data();
        scalar* S = M->source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                D[c] *= fp[c];
                S[c] *= fp[c];
            });
        scalar* U = M->ldu().upper().data();
        scalar* L = M->ldu().lower().data();
        parallel_for(
            ni, VELA_LAMBDA(label k) {
                // Coupled faces (cyclic, processor: the last nGhosts
                // internal faces) are their owner row's interface
                // coefficients, scaled with the row as OpenFOAM scales the
                // coupled patch coefficients.
                U[k] *= fp[v.m.owner[k]];
                const label n = v.m.neighbour[k];
                if (n < nc) L[k] *= fp[n];
            });
        scalar* ic = M->internalCoeffs().data();
        scalar* bc = M->boundaryCoeffs().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const scalar s = fp[v.m.owner[ni + b]];
                    ic[b] *= s;
                    bc[b] *= s;
                });
    }
    // correction(M) = M - (M & p_rgh)
    {
        const Array<scalar> Mp = M->applyToPsi();
        M->addSource(Mp, 1);
    }
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    {
        const auto divAP = fv::fvc::div(*ph.alphaPhi);
        scalar* D = diag.data();
        scalar* S = source.data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alpha0.data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar* ce = (ph.contErrFlow.empty() ? ph.contErr : ph.contErrFlow).data();
        const scalar* dap = divAP.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar e = (ce[c] - (rDt[c] * (a[c] - a0[c]) + dap[c]) * r[c]) / r[c];
                D[c] = 0;
                S[c] = -(v.m.V[c] * e);
            });
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", p.name(), finalIter);
    if (rf > 0) M->relax(static_cast<scalar>(rf));
    transonicComp_[static_cast<std::size_t>(i)] = std::move(M);
}

std::unique_ptr<fv::fvScalarMatrix> TwoPhaseEulerSolver::transonicPressureMatrix(
    const fv::fvScalarMatrix& incomp, const std::vector<const Array<scalar>*>& sources, bool incompFirst) const {
    // pEqnComp_1 + pEqnComp_2 + pEqnIncomp (two phases) or pEqnIncomp +
    // sum pEqnComp_i (N phases); each part's extra sources (-V e, fvOptions
    // mass, mass transfer) are added to its own matrix first.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    auto S = std::make_unique<fv::fvScalarMatrix>(*p_);
    if (incompFirst) *S += incomp;
    for (std::size_t k = 0; k < sources.size(); ++k) {
        const fv::fvScalarMatrix& T = *transonicComp_[k];
        fv::fvScalarMatrix Ti(*p_);
        Ti += T;
        scalar* s = Ti.source().data();
        const scalar* e = sources[k]->data();
        parallel_for(nc, VELA_LAMBDA(label c) { s[c] += e[c]; });
        *S += Ti;
    }
    if (!incompFirst) *S += incomp;
    return S;
}

Array<scalar> TwoPhaseEulerSolver::compressibilityApply(int i, const Array<scalar>& diag,
                                                        const Array<scalar>& source) const {
    // (pEqnComp_i & p_rgh)
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    Array<scalar> out(nc);
    scalar* o = out.data();
    const scalar* d = diag.data();
    const scalar* s = source.data();
    const scalar* pr = p_->internal().data();
    if (transonic_) {
        const Array<scalar> m = transonicComp_[static_cast<std::size_t>(i)]->applyToPsi();
        const scalar* mp = m.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = mp[c] - s[c] / v.m.V[c]; });
    } else {
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (-d[c] * pr[c] + s[c]) / (-v.m.V[c]); });
    }
    return out;
}

void TwoPhaseEulerSolver::correctPressure(const fv::volScalarField& Kd, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    Phase& p1 = phases_[0];
    Phase& p2 = phases_[1];
    const label* own = v.m.owner;

    // alphaf1, alphaf2 = 1 - alphaf1.
    const fv::surfaceScalarField af1 = fv::fvc::interpolate(*p1.alpha);
    fv::surfaceScalarField af2(ctx, "alphaf2", scalar(0));
    {
        const scalar* a = af1.values().data();
        scalar* o = af2.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = scalar(1) - a[f]; });
    }
    const std::array<const fv::surfaceScalarField*, 2> af = {&af1, &af2};

    // rAU = 1/(A + max(residualAlpha - alpha, 0) rho/deltaT) (A extrapolated
    // to the boundary) and alpharAUf = interpolate(max(alpha, residualAlpha) rAU).
    std::array<std::unique_ptr<fv::volScalarField>, 2> rAU;
    std::array<std::unique_ptr<fv::surfaceScalarField>, 2> alpharAUf, rAUKd;
    for (int i = 0; i < 2; ++i) {
        const Phase& ph = phases_[static_cast<std::size_t>(i)];
        rAU[static_cast<std::size_t>(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "rAU." + ph.name));
        fv::volScalarField& r = *rAU[static_cast<std::size_t>(i)];
        const Array<scalar> A = UEqn_[static_cast<std::size_t>(i)]->A();
        const scalar* pa = A.data();
        const SP al = rd(*ph.alpha);
        const SP rho = rd(*ph.thermo->rhoField());
        const scalar ra = ph.residualAlpha;
        const SW o = wr(r);
        const RDt rt = rdt();
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar Ak = pa[b ? own[ni + k] : k];
                o(k, b) = scalar(1) / (Ak + rt.byDt(maxS(ra - al(k, b), scalar(0)) * rho(k, b), k, b));
            });
        fv::volScalarField x = calculated(ctx, "alpharAU");
        {
            const SP rr = rd(r);
            const SW ox = wr(x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { ox(k, b) = maxS(al(k, b), ra) * rr(k, b); });
        }
        alpharAUf[static_cast<std::size_t>(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
    }

    // reactingEulerFoam: the pressure equation's drag (fluid.Kd()) is
    // recomputed after the energy equations; the explicit drag fluxes keep
    // the momentum equations' (Kds_).
    std::unique_ptr<fv::volScalarField> KdPe;
    if (reacting_) {
        KdPe = std::make_unique<fv::volScalarField>(calculated(ctx, "Kd"));
        dragCoefficient(*KdPe);
    }
    const fv::volScalarField& KdP = reacting_ ? *KdPe : Kd;

    // Particle-pressure fluxes phiF1 = Df1 snGrad(alpha1)|Sf|, phiF2 = -Df2
    // snGrad(alpha1)|Sf|, Df_i = interpolate(rAU_i pPrime_i) (no turbulent
    // dispersion, lift or wall lubrication); Df1 + Df2 kept for the
    // implicit phase-pressure term of the next phase-fraction solve.
    std::array<fv::surfaceScalarField, 2> phiF = {fv::surfaceScalarField(ctx, "phiF1", scalar(0)),
                                                  fv::surfaceScalarField(ctx, "phiF2", scalar(0))};
    const bool forces = hasInterfacialForce();
    if (hasPhasePressure() || hasTurbulentDispersion() || forces) {
        // Df_i = interpolate(rAU_i (D + pPrime_i)).
        fv::volScalarField D = calculated(ctx, "D");
        turbulentDispersion(D);
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> Df;
        for (int i = 0; i < 2; ++i) {
            fv::volScalarField pp = calculated(ctx, "pPrime");
            phasePPrime(i, pp);
            fv::volScalarField x = calculated(ctx, "rAUpPrime");
            const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
            const SP q = rd(pp);
            const SP dd = rd(D);
            const SW o = wr(x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = r(k, b) * (dd(k, b) + q(k, b)); });
            Df[static_cast<std::size_t>(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
        }
        // flux(rAU_i F), the lift and wall-lubrication fluxes.
        std::array<fv::surfaceScalarField, 2> phiFF = {fv::surfaceScalarField(ctx, "flF1", scalar(0)),
                                                       fv::surfaceScalarField(ctx, "flF2", scalar(0))};
        if (forces) {
            fv::volVectorField F = calculatedV(ctx, "F");
            interfacialForce(F);
            for (int i = 0; i < 2; ++i) {
                fv::volVectorField x = calculatedV(ctx, "rAUF");
                const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
                const VP f = rd(F);
                const VW o = wr(x);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = r(k, b) * f(k, b); });
                phiFF[static_cast<std::size_t>(i)] = fv::fvc::flux(x);
            }
        }
        const scalar* ff1 = phiFF[0].values().data();
        const scalar* ff2 = phiFF[1].values().data();
        // reactingEulerFoam: snGrad of the stored pair's first phase, with
        // the opposite sign when that is phase 2.
        const Phase& pa = tdStoredSecond_ && reacting_ ? p2 : p1;
        const scalar sgn = tdStoredSecond_ && reacting_ ? scalar(-1) : scalar(1);
        const fv::surfaceScalarField sn =
            fv::fvc::snGrad(*pa.alpha, schemes_.snGrad("snGrad(" + pa.alpha->name() + ")"),
                            schemes_.grad("grad(" + pa.alpha->name() + ")"));
        const scalar* d1 = Df[0]->values().data();
        const scalar* d2 = Df[1]->values().data();
        const scalar* g = sn.values().data();
        scalar* o1 = phiF[0].values().data();
        scalar* o2 = phiF[1].values().data();
        if (reacting_ && hasPhasePressure()) {
            // MomentumTransferPhaseSystem::phiFs: the lift and wall-lubrication
            // fluxes, then each phase's interpolate(rAU_i pPrime_i)
            // snGrad(alpha_i)|Sf|, then the turbulent dispersion
            // (+-interpolate(rAU_i D) snGrad(alpha_s1)|Sf|). DByAf_i =
            // interpolate(rAU_i pPrime_i) (+ the dispersion's of the stored
            // first phase) for the implicit phase pressure.
            std::array<std::unique_ptr<fv::surfaceScalarField>, 2> Pf, Tf;
            std::array<std::unique_ptr<fv::surfaceScalarField>, 2> sg;
            for (int i = 0; i < 2; ++i) {
                fv::volScalarField pp = calculated(ctx, "pPrime");
                phasePPrime(i, pp);
                fv::volScalarField x = calculated(ctx, "rAUpPrime");
                fv::volScalarField y = calculated(ctx, "rAUD");
                const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
                const SP q = rd(pp);
                const SP dd = rd(D);
                const SW ox = wr(x);
                const SW oy = wr(y);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) {
                        ox(k, b) = r(k, b) * q(k, b);
                        oy(k, b) = r(k, b) * dd(k, b);
                    });
                Pf[static_cast<std::size_t>(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
                Tf[static_cast<std::size_t>(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(y));
                const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
                sg[static_cast<std::size_t>(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::snGrad(
                    ai, schemes_.snGrad("snGrad(" + ai.name() + ")"), schemes_.grad("grad(" + ai.name() + ")")));
            }
            const bool td = hasTurbulentDispersion();
            const int s1 = tdStoredSecond_ ? 1 : 0;
            const scalar* p1f = Pf[0]->values().data();
            const scalar* p2f = Pf[1]->values().data();
            const scalar* t1f = Tf[0]->values().data();
            const scalar* t2f = Tf[1]->values().data();
            const scalar* g1 = sg[0]->values().data();
            const scalar* g2 = sg[1]->values().data();
            const scalar* gs1 = sg[static_cast<std::size_t>(s1)]->values().data();
            // Signs instead of branches on captured flags (exact: +-1 and 0
            // weights; nvcc 12.6 mis-compiles some flag-selected sums).
            const scalar w1 = td ? (s1 == 0 ? scalar(1) : scalar(-1)) : scalar(0);
            const scalar w2 = td ? (s1 == 0 ? scalar(-1) : scalar(1)) : scalar(0);
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    const scalar m = v.m.magSf[f];
                    const scalar sa = gs1[f] * m;
                    o1[f] = (ff1[f] + p1f[f] * (g1[f] * m)) + w1 * (t1f[f] * sa);
                    o2[f] = (-ff2[f] + p2f[f] * (g2[f] * m)) + w2 * (t2f[f] * sa);
                });
            if (implicitPhasePressure_) {
                if (!pPrimeByA_) pPrimeByA_ = std::make_unique<fv::surfaceScalarField>(ctx, "pPrimeByA", scalar(0));
                scalar* o = pPrimeByA_->values().data();
                const scalar u1 = td && s1 == 0 ? scalar(1) : scalar(0);
                const scalar u2 = td && s1 == 1 ? scalar(1) : scalar(0);
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        o[f] = v.active(f) != 0 ? (p1f[f] + u1 * t1f[f]) + (p2f[f] + u2 * t2f[f]) : scalar(0);
                    });
            }
        } else {
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    const scalar sa = sgn * (g[f] * v.m.magSf[f]);
                    o1[f] = d1[f] * sa + ff1[f];
                    o2[f] = -(d2[f] * sa) - ff2[f];
                });
        }
        if (implicitPhasePressure_ && !(reacting_ && hasPhasePressure())) {
            if (!pPrimeByA_) pPrimeByA_ = std::make_unique<fv::surfaceScalarField>(ctx, "pPrimeByA", scalar(0));
            scalar* o = pPrimeByA_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? d1[f] + d2[f] : scalar(0); });
        }
    }

    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    const label nCorr = pd ? pd->getOrDefault<label>("nCorrectors", 1) : 1;
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");

    const bool mrf = !mrf_->empty();
    for (label corr = 1; corr <= nCorr; ++corr) {
        const bool finalCorr = corr == nCorr;
        for (int i = 0; i < 2; ++i) continuityErrors(i);
        mixtureDensity();
        pRghFromP();
        // MRF.correctBoundaryFlux: the fixed boundary fluxes of each phase
        // from its velocity, relative to the rotating frames. OpenFOAM does
        // this with or without MRF zones, so conditions whose values change
        // (interstitialInletVelocity) carry over to the fluxes.
        if (nb > 0)
            for (Phase& ph : phases_) {
                Array<scalar> fb(nb);
                scalar* o = fb.data();
                const Vec3* ub = ph.U->boundary().data();
                parallel_for(nb, VELA_LAMBDA(label b) { o[b] = dot(v.m.Sf[ni + b], ub[b]); });
                if (mrf) mrf_->makeRelativeBoundary(fb);
                scalar* pf = ph.phi->values().data();
                const scalar* fx = ph.phiFixed.data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0) pf[ni + b] = o[b];
                    });
            }
        if (!hasPRghOld_) {
            // OpenFOAM stores p_rgh's old level the first time the pressure
            // equation asks for it.
            pRghOld_ = p.internal().clone();
            hasPRghOld_ = true;
        }

        // HbyA = rAU (H + max(residualAlpha - alpha, 0) rho U.oldTime()/deltaT);
        // the faces of U's fixed conditions keep U's values.
        std::array<std::unique_ptr<fv::volVectorField>, 2> HbyA;
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[static_cast<std::size_t>(i)];
            HbyA[static_cast<std::size_t>(i)] =
                std::make_unique<fv::volVectorField>(calculatedV(ctx, "HbyA." + ph.name));
            const Array<Vec3> H = UEqn_[static_cast<std::size_t>(i)]->H();
            const Vec3* ph_ = H.data();
            const SP al = rd(*ph.alpha);
            const SP rho = rd(*ph.thermo->rhoField());
            const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
            const VP u0 = {ph.U->oldTime().data(), ph.U0B.data()};
            const scalar ra = ph.residualAlpha;
            fv::volVectorField& Hb = *HbyA[static_cast<std::size_t>(i)];
            Hb.boundary() = ph.U->boundary().clone();
            Array<Vec3> tb(nb);
            const VW o = {Hb.internal().data(), tb.data()};
            const bool re = reacting_;
            const RDt rt = rdt();
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const Vec3 Hk = ph_[b ? own[ni + k] : k];
                    // reacting: byDt(max(residualAlpha - alpha, 0) rho) U.oldTime()
                    o(k, b) = re ? r(k, b) * (Hk + rt.byDt(maxS(ra - al(k, b), scalar(0)) * rho(k, b), k, b) * u0(k, b))
                                 : r(k, b) * (Hk + maxS(ra - al(k, b), scalar(0)) * rho(k, b) * u0(k, b) / dt);
                });
            assignBoundaryLike(*ph.U, Hb.boundary().data(), tb);
            evaluateSymmetryPatches(Hb);
        }

        // ghSnGradRho = ghf snGrad(rho) |Sf|
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        // phig_i = alpharAUf_i (ghSnGradRho - alphaf_o interpolate(rho_i - rho_o) (g & Sf))
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> phig;
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[static_cast<std::size_t>(i)];
            const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
            fv::volScalarField dr = calculated(ctx, "rhoDiff");
            {
                const SP a = rd(*ph.thermo->rhoField());
                const SP b2 = rd(*po.thermo->rhoField());
                const SW o = wr(dr);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) - b2(k, b); });
            }
            const fv::surfaceScalarField drf = fv::fvc::interpolate(dr);
            phig[static_cast<std::size_t>(i)] =
                std::make_unique<fv::surfaceScalarField>(ctx, "phig." + ph.name, scalar(0));
            scalar* o = phig[static_cast<std::size_t>(i)]->values().data();
            const scalar* ar = alpharAUf[static_cast<std::size_t>(i)]->values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* ao = af[static_cast<std::size_t>(1 - i)]->values().data();
            const scalar* d = drf.values().data();
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    o[f] = ar[f] * (ghs - ao[f] * d[f] * dot(g, v.m.Sf[f]));
                });
        }

        // ddtPhiCorr filter: phiCorrCoeff1 = pos0(alphaf1Bar - 0.99),
        // phiCorrCoeff2 = pos0(0.01 - alphaf1Bar), zero on the boundary;
        // alphaf1Bar = interpolate(average(alphaf1)).
        Array<scalar> bar(nf), bar2;
        const auto faceAverage = [&](const fv::surfaceScalarField& afi, Array<scalar>& out) {
            fv::volScalarField avg(ctx, "average(alphaf)", scalar(0), "zeroGradient");
            Array<scalar> num(nc), den(nc);
            scalar* n_ = num.data();
            scalar* d_ = den.data();
            const scalar* a = afi.values().data();
            // surfaceSum(|Sf| alphaf)/surfaceSum(|Sf|), faces in index order.
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar sn = 0, sd = 0;
                    for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                        const label f = v.m.cellFaces[k];
                        if (f >= ni && v.boundaryActive[f - ni] == 0) continue;
                        sn += v.m.magSf[f] * a[f];
                        sd += v.m.magSf[f];
                    }
                    n_[c] = sn;
                    d_[c] = sd;
                });
            scalar* o = avg.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = n_[c] / d_[c]; });
            avg.correctBoundaryConditions();
            const fv::surfaceScalarField af = fv::fvc::interpolate(avg);
            const scalar* x = af.values().data();
            out = Array<scalar>(nf);
            scalar* ob = out.data();
            parallel_for(nf, VELA_LAMBDA(label f) { ob[f] = x[f]; });
        };
        faceAverage(af1, bar);
        // reactingEulerFoam filters each phase by its own fraction:
        // pos0(interpolate(average(interpolate(alpha2))) - 0.99).
        if (reacting_) faceAverage(fv::fvc::interpolate(*p2.alpha), bar2);

        // phiHbyA_i = flux(HbyA_i) + phiCorrCoeff_i interpolate(alpha0 rho0 rAU)
        //   (phi_i.oldTime() - flux(U_i.oldTime()))/deltaT - phig_i
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> phiHbyAi;
        for (int i = 0; i < 2; ++i) {
            const Phase& ph = phases_[static_cast<std::size_t>(i)];
            phiHbyAi[static_cast<std::size_t>(i)] =
                std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*HbyA[static_cast<std::size_t>(i)]));
            fv::volVectorField U0 = calculatedV(ctx, "U0");
            U0.internal() = ph.U->oldTime().clone();
            U0.boundary() = ph.U0B.clone();
            const fv::surfaceScalarField flU0 = fv::fvc::flux(U0);
            fv::volScalarField arr = calculated(ctx, "alphaRhorAU0");
            {
                const SP a0 = rd(ph.alpha0, ph.alpha0B);
                const SP r0 = rd(ph.rho0, ph.rho0B);
                const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
                const SW o = wr(arr);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a0(k, b) * r0(k, b) * r(k, b); });
            }
            const fv::surfaceScalarField arrf = fv::fvc::interpolate(arr);
            scalar* o = phiHbyAi[static_cast<std::size_t>(i)]->values().data();
            const scalar* w = arrf.values().data();
            // MRF.absolute(phi.oldTime())
            Array<scalar> phi0Abs;
            if (mrf) {
                phi0Abs = ph.phi0.clone();
                mrf_->makeAbsolute(phi0Abs);
            }
            const scalar* phi0 = mrf ? phi0Abs.data() : ph.phi0.data();
            const scalar* fu0 = flU0.values().data();
            const scalar* pg = phig[static_cast<std::size_t>(i)]->values().data();
            const scalar* pf = phiF[static_cast<std::size_t>(i)].values().data();
            const scalar* br = bar.data();
            const bool first = i == 0;
            if (reacting_) {
                // phiHbyA_i = flux(HbyA_i) - phigF_i - ddtCorrByA_i,
                // ddtCorrByA_i = -pos0(alphafBar_i - 0.99) (phi0 - flux(U0))
                //   interpolate(alpha0 rho0 rAU/deltaT).
                fv::volScalarField arrDt = calculated(ctx, "byDt(alphaRhorAU0)");
                {
                    const SP x = rd(arr);
                    const SW ox = wr(arrDt);
                    const RDt rt = rdt();
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { ox(k, b) = rt.byDt(x(k, b), k, b); });
                }
                const fv::surfaceScalarField wf = fv::fvc::interpolate(arrDt);
                const scalar* w2 = wf.values().data();
                const scalar* bi = first ? bar.data() : bar2.data();
                // phiCorrCoeff is zero on cyclicAMI faces too (v1912
                // MomentumTransferPhaseSystem::ddtCorrByAs).
                const scalar* gm = ddtCorrGhostMask();
                const label npi = mesh_->nPolyInternalFaces();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) {
                            o[f] = 0;
                            return;
                        }
                        scalar coeff = f < ni && bi[f] - scalar(0.99) >= 0 ? scalar(1) : scalar(0);
                        if (gm != nullptr && f >= npi && f < ni) coeff *= gm[f - npi];
                        const scalar ddtCorr = (-coeff * (phi0[f] - fu0[f])) * w2[f];
                        o[f] = (o[f] - (pg[f] + pf[f])) - ddtCorr;
                    });
                continue;
            }
            // phiCorrCoeff_i is zero on cyclicAMI faces (v1912 pU/pEqn.H).
            const scalar* gmp = ddtCorrGhostMask();
            const label npip = mesh_->nPolyInternalFaces();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    scalar coeff = 0;
                    if (f < ni) {
                        coeff = first ? (br[f] - scalar(0.99) >= 0 ? scalar(1) : scalar(0))
                                      : (scalar(0.01) - br[f] >= 0 ? scalar(1) : scalar(0));
                        if (gmp != nullptr && f >= npip) coeff *= gmp[f - npip];
                    }
                    o[f] = ((o[f] + coeff * w[f] * (phi0[f] - fu0[f]) / dt) - pf[f]) - pg[f];
                });
        }

        // rAUKd_i = interpolate(rAU_i Kd); reacting: phiKd_i from the
        // pressure equation's drag, and the explicit drag flux
        // phiKdPhi_i = -interpolate(rAU_i Kd_UEqn) phi_o from the momentum
        // equations' drag.
        std::array<std::unique_ptr<fv::surfaceScalarField>, 2> rAUKdExpl;
        for (int i = 0; i < 2; ++i) {
            for (int which = 0; which < (reacting_ ? 2 : 1); ++which) {
                fv::volScalarField x = calculated(ctx, "rAUKd");
                const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
                const SP k = rd(which == 0 ? KdP : Kd);
                const SW o = wr(x);
                cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = r(j, b) * k(j, b); });
                (which == 0 ? rAUKd : rAUKdExpl)[static_cast<std::size_t>(i)] =
                    std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
            }
        }

        // phiHbyA = alphaf1 (phiHbyA1 + rAUKd1 phi2) + alphaf2 (phiHbyA2 + rAUKd2 phi1);
        // rAUf = mag(alphaf1 alpharAUf1 + alphaf2 alpharAUf2).
        fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(0));
        // The drag fluxes use the absolute phase fluxes (MRF.absolute).
        Array<scalar> phi1Abs, phi2Abs;
        if (mrf) {
            phi1Abs = p1.phi->values().clone();
            phi2Abs = p2.phi->values().clone();
            mrf_->makeAbsolute(phi1Abs);
            mrf_->makeAbsolute(phi2Abs);
        }
        {
            scalar* o = phiHbyA.values().data();
            scalar* orf = rAUf.values().data();
            const scalar* a1 = af1.values().data();
            const scalar* a2 = af2.values().data();
            const scalar* h1 = phiHbyAi[0]->values().data();
            const scalar* h2 = phiHbyAi[1]->values().data();
            const scalar* k1 = (reacting_ ? rAUKdExpl : rAUKd)[0]->values().data();
            const scalar* k2 = (reacting_ ? rAUKdExpl : rAUKd)[1]->values().data();
            const scalar* f1 = mrf ? phi1Abs.data() : p1.phi->values().data();
            const scalar* f2 = mrf ? phi2Abs.data() : p2.phi->values().data();
            const scalar* r1 = alpharAUf[0]->values().data();
            const scalar* r2 = alpharAUf[1]->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        orf[f] = 0;
                        return;
                    }
                    o[f] = a1[f] * (h1[f] + k1[f] * f2[f]) + a2[f] * (h2[f] + k2[f] * f1[f]);
                    orf[f] = absS(a1[f] * r1[f] + a2[f] * r2[f]);
                });
        }
        if (mrf) mrf_->makeRelative(phiHbyA);
        // fixedFluxPressure: snGrad = (phiHbyA - (alphaf1 phi1 + alphaf2 phi2))/(|Sf| rAUf)
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
            if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
            const label s0 = mp->start();
            const scalar* ph = phiHbyA.values().data();
            const scalar* a1 = af1.values().data();
            const scalar* a2 = af2.values().data();
            const scalar* f1 = p1.phi->values().data();
            const scalar* f2 = p2.phi->values().data();
            const scalar* ra = rAUf.values().data();
            scalar* g = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    g[k] = (ph[f] - (a1[f] * f1[f] + a2[f] * f2[f])) / (v.m.magSf[f] * ra[f]);
                });
        }

        // The compressibility parts (the conditions updated first, as the
        // matrix constructors of OpenFOAM do: prghPressure takes its value).
        p.updateCoeffs();
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* pp = dynamic_cast<fv::PrghPressurePatchField*>(&p.patchField(i));
            if (!pp || pp->size() == 0) continue;
            const scalar* rv = pp->refValue().data();
            scalar* pb = p.boundary().data() + pp->boundaryStart();
            parallel_for(pp->size(), VELA_LAMBDA(label k) { pb[k] = rv[k]; });
        }
        Array<scalar> d1, s1, d2, s2;
        phaseCompressibility(0, d1, s1, finalIter);
        phaseCompressibility(1, d2, s2, finalIter);
        addOptionMassToPressure(0, s1);
        addOptionMassToPressure(1, s2);
        // pEqnComp_i -= dmdt_i/rho_i
        for (int i = 0; i < 2; ++i) {
            Array<scalar> md;
            if (!phaseMassTransferDmdt(i, md)) continue;
            scalar* S = (i == 0 ? s1 : s2).data();
            const scalar* m = md.data();
            const scalar* r = phases_[static_cast<std::size_t>(i)].thermo->rhoField()->internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (m[c] / r[c]); });
        }
        // p_rgh_0
        const Array<scalar> pRgh0 = p.internal().clone();
        const Array<scalar> pRgh0B = p.boundary().clone();

        const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            const bool finalNonOrth = nonOrth == nNonOrth;
            fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
            M.negate();
            std::unique_ptr<fv::fvScalarMatrix> Mt;
            if (transonic_) {
                M.addSource(divPhiHbyA.internal(), -1);
                Mt = transonicPressureMatrix(M, {&s1, &s2}, false);
            } else {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* dv = divPhiHbyA.internal().data();
                const scalar* a = d1.data();
                const scalar* b = d2.data();
                const scalar* sa = s1.data();
                const scalar* sb = s2.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        S[c] -= v.m.V[c] * dv[c];
                        D[c] = (a[c] + b[c]) + D[c];
                        S[c] = (sa[c] + sb[c]) + S[c];
                    });
            }
            // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
            (void)finalIter;
            const bool finalInner = finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            logSolve((Mt ? *Mt : M).solve(linearSolver(finalInner ? pName + "Final" : pName)));
            profileMark("pressure solve");
            if (!finalNonOrth) continue;

            // phi = phiHbyA + flux; mSfGradp = flux/rAUf.
            const auto fl = M.flux();
            fv::surfaceScalarField mSfGradp(ctx, "mSfGradp", scalar(0));
            {
                const scalar* a = phiHbyA.values().data();
                const scalar* b = fl.values().data();
                const scalar* ra = rAUf.values().data();
                scalar* out = phi_->values().data();
                scalar* m = mSfGradp.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        out[f] = v.active(f) != 0 ? a[f] + b[f] : scalar(0);
                        m[f] = v.active(f) != 0 ? b[f] / ra[f] : scalar(0);
                    });
            }
            // Partial-elimination phase-flux corrector.
            {
                const scalar* ph = phi_->values().data();
                const scalar* m = mSfGradp.values().data();
                const scalar* h1 = phiHbyAi[0]->values().data();
                const scalar* h2 = phiHbyAi[1]->values().data();
                const scalar* r1 = alpharAUf[0]->values().data();
                const scalar* r2 = alpharAUf[1]->values().data();
                const scalar* k1 = rAUKd[0]->values().data();
                const scalar* k2 = rAUKd[1]->values().data();
                const scalar* a1 = af1.values().data();
                const scalar* a2 = af2.values().data();
                const scalar* fx1 = p1.phiFixed.data();
                const scalar* fx2 = p2.phiFixed.data();
                scalar* f1 = p1.phi->values().data();
                scalar* f2 = p2.phi->values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) return;
                        const scalar phi1s = h1[f] + r1[f] * m[f];
                        const scalar phi2s = h2[f] + r2[f] * m[f];
                        const scalar phir =
                            ((phi1s + k1[f] * phi2s) - (phi2s + k2[f] * phi1s)) / (scalar(1) - k1[f] * k2[f]);
                        const bool bf = f >= ni;
                        if (!bf || fx1[f - ni] == 0) f1[f] = ph[f] + a2[f] * phir;
                        if (!bf || fx2[f - ni] == 0) f2[f] = ph[f] - a1[f] * phir;
                    });
            }
            // dgdt = alpha1 (comp2 & p_rgh) - alpha2 (comp1 & p_rgh)
            {
                scalar* g = dgdt_.data();
                const scalar* a1 = p1.alpha->internal().data();
                const scalar* a2 = p2.alpha->internal().data();
                const Array<scalar> c1 = compressibilityApply(0, d1, s1);
                const Array<scalar> c2 = compressibilityApply(1, d2, s2);
                const scalar* m1 = c1.data();
                const scalar* m2 = c2.data();
                parallel_for(nc, VELA_LAMBDA(label c) { g[c] = a1[c] * m2[c] - a2[c] * m1[c]; });
            }
            // Partial-elimination phase-velocity corrector:
            // Us_i = HbyA_i + reconstruct(alpharAUf_i mSfGradp - phig_i).
            std::array<std::unique_ptr<fv::volVectorField>, 2> Us;
            for (int i = 0; i < 2; ++i) {
                fv::surfaceScalarField q(ctx, "alpharAUfmSfGradp-phig", scalar(0));
                {
                    scalar* o = q.values().data();
                    const scalar* r = alpharAUf[static_cast<std::size_t>(i)]->values().data();
                    const scalar* m = mSfGradp.values().data();
                    const scalar* pg = phig[static_cast<std::size_t>(i)]->values().data();
                    const scalar* pf = phiF[static_cast<std::size_t>(i)].values().data();
                    parallel_for(
                        nf,
                        VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? (r[f] * m[f] - pf[f]) - pg[f] : scalar(0); });
                }
                const fv::volVectorField rec = fv::fvc::reconstruct(q, emulateV1912Aliasing());
                Us[static_cast<std::size_t>(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "Us"));
                const VP h = rd(*HbyA[static_cast<std::size_t>(i)]);
                const VP rc = rd(rec);
                const VW o = wr(*Us[static_cast<std::size_t>(i)]);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = h(k, b) + rc(k, b); });
            }
            {
                // D_i = rAU_i Kd; U = alpha1 (Us1 + D1 U2) + alpha2 (Us2 + D2 U1);
                // Ur = ((1 - D2) Us1 - (1 - D1) Us2)/(1 - D1 D2);
                // U1 = U + alpha2 Ur, U2 = U - alpha1 Ur.
                fv::volVectorField Ur = calculatedV(ctx, "Ur");
                {
                    const SP r1 = rd(*rAU[0]);
                    const SP r2 = rd(*rAU[1]);
                    const SP k = rd(KdP);
                    const SP a1 = rd(*p1.alpha);
                    const SP a2 = rd(*p2.alpha);
                    const VP us1 = rd(*Us[0]);
                    const VP us2 = rd(*Us[1]);
                    const VP u1 = rd(*p1.U);
                    const VP u2 = rd(*p2.U);
                    const VW om = wr(*U_);
                    const VW ou = wr(Ur);
                    cellsAndFaces(
                        ctx, VELA_LAMBDA(label j, bool b) {
                            const scalar D1 = r1(j, b) * k(j, b);
                            const scalar D2 = r2(j, b) * k(j, b);
                            om(j, b) = a1(j, b) * (us1(j, b) + D1 * u2(j, b)) + a2(j, b) * (us2(j, b) + D2 * u1(j, b));
                            ou(j, b) =
                                ((scalar(1) - D2) * us1(j, b) - (scalar(1) - D1) * us2(j, b)) / (scalar(1) - D1 * D2);
                        });
                }
                for (int i = 0; i < 2; ++i) {
                    Phase& ph = phases_[static_cast<std::size_t>(i)];
                    const SP ao = rd(*phases_[static_cast<std::size_t>(1 - i)].alpha);
                    const VP um = rd(*U_);
                    const VP ur = rd(Ur);
                    Array<Vec3> tb(nb);
                    const VW o = {ph.U->internal().data(), tb.data()};
                    const scalar sgn = i == 0 ? scalar(1) : scalar(-1);
                    cellsAndFaces(
                        ctx, VELA_LAMBDA(label j, bool b) {
                            o(j, b) = sgn > 0 ? um(j, b) + ao(j, b) * ur(j, b) : um(j, b) - ao(j, b) * ur(j, b);
                        });
                    assignBoundary(*ph.U, tb);
                    ph.U->correctBoundaryConditions();
                }
                mixtureVelocity();
            }
        }

        // p = max(p_rgh + rho gh, pMin); p_rgh = p - rho gh.
        {
            const scalar pMin = pMin_;
            const SP pr = rd(p);
            const SP r = rd(*rho_);
            const SP gh = rd(*gh_);
            Array<scalar> tb(nb);
            const SW o = {pStatic_->internal().data(), tb.data()};
            const scalar pRef = foundationPRef_;
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(pr(k, b) + r(k, b) * gh(k, b) + pRef, pMin); });
            assignBoundary(*pStatic_, tb);
        }
        pRghFromP();
        // rho_i += psi_i (p_rgh - p_rgh_0)
        for (Phase& ph : phases_) {
            thermo::FluidThermo& th = *ph.thermo;
            Array<scalar> dc(nc), db(nb);
            scalar* oc = dc.data();
            scalar* ob = db.data();
            const scalar* psc = th.psi().internal().data();
            const scalar* psb = th.psi().boundary().data();
            const scalar* pi = p.internal().data();
            const scalar* pb = p.boundary().data();
            const scalar* qi = pRgh0.data();
            const scalar* qb = pRgh0B.data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * (pi[c] - qi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = psb[b] * (pb[b] - qb[b]); });
            th.correctRho(dc, db, -std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max());
        }
        mixtureDensity();
        pRghFromP();
        p.correctBoundaryConditions();
    }
}

// ============================================================== time loop

void TwoPhaseEulerSolver::storeStepOldTimes() {
    // OpenFOAM 13/14 backward: the set-up fvc::ddt(p) (dpdt) creates p's old
    // and old-old levels before the first step (p_0 written from then on).
    if (bw_ && !hasPOld_) {
        bool dpdt = false;
        for (const Phase& ph : phases_) dpdt = dpdt || ph.thermo->dpdt();
        if (dpdt) {
            pOld_ = pStatic_->internal().clone();
            hasPOld_ = true;
            p00_.use(pOld_);
        }
    }
    // Crank-Nicolson, backward: the old-old levels that exist take the old
    // ones.
    if (cn_ || bw_) {
        for (Phase& ph : phases_) {
            ph.U00.shift(ph.U->oldTime());
            ph.he00.shift(ph.thermo->he().oldTime());
            if (ph.hasAlpha0) ph.alpha00.shift(ph.alpha0);
            ph.rho00.shift(ph.rho0);
            ph.K00.shift(ph.K0);
            ph.phi00.shift(ph.phi0);
            if (ph.multiComponent) {
                if (ph.Y00.size() != static_cast<std::size_t>(ph.thermo->nSpecies()))
                    ph.Y00.resize(static_cast<std::size_t>(ph.thermo->nSpecies()));
                for (label k = 0; k < ph.thermo->nSpecies(); ++k)
                    ph.Y00[static_cast<std::size_t>(k)].shift(ph.thermo->Y(k).oldTime());
            }
        }
        if (hasPRghOld_) pRgh00_.shift(pRghOld_);
        if (hasPOld_) p00_.shift(pOld_);
    }
    for (Phase& ph : phases_) {
        ph.U->storeOldTime();
        ph.U0B = ph.U->boundary().clone();
        ph.thermo->storeOldTimes();
        if (ph.multiComponent)
            for (label k = 0; k < ph.thermo->nSpecies(); ++k) ph.thermo->Y(k).storeOldTime();
        if (ph.kappai) ph.kappai->storeOldTime();
        if (ph.velocityGroup && pb13_.on)
            for (std::size_t g = 0; g < pb13_.f.size(); ++g)
                if (pb13_.gph[g] == static_cast<int>(&ph - phases_.data())) {
                    pb13_.f[g]->storeOldTime();
                    if (pb13_.fractal) pb13_.kappa[g]->storeOldTime();
                }
        if (ph.hasAlpha0) {
            ph.alpha0 = ph.alpha->internal().clone();
            ph.alpha0B = ph.alpha->boundary().clone();
        }
        ph.rho0 = ph.thermo->rhoField()->internal().clone();
        ph.rho0B = ph.thermo->rhoField()->boundary().clone();
        ph.K0 = ph.K->internal().clone();
        ph.phi0 = ph.phi->values().clone();
        if (ph.of13Uf.size() != 0) ph.of13Uf0 = ph.of13Uf.clone();
        if (of13_ && !mrf_->empty()) {
            // Uf starts as interpolate(U), or as read (of13InitMrfUf).
            if (ph.of13PhiUf.size() == 0) ph.of13PhiUf = fv::fvc::flux(*ph.U).values().clone();
            ph.of13PhiUf0 = ph.of13PhiUf.clone();
        }
        if (ph.turbulence) ph.turbulence->storeOldTimes();
    }
    for (PopulationBalance::Group& g : popBal_.groups)
        if (g.f) g.f0 = g.f->internal().clone();
    if (mixture_.initialised) {
        mixture_.km->storeOldTime();
        mixture_.epsm->storeOldTime();
    }
    if (hasPRghOld_) pRghOld_ = p_->internal().clone();
    bool dpdt = false;
    for (const Phase& ph : phases_) dpdt = dpdt || ph.thermo->dpdt();
    // twoPhaseEulerFoam: nothing asks for p's old time before the first
    // fvc::ddt(p) at the end of the first pressure corrector, which creates
    // it from the current p (dpdt is zero there and relative to that p for
    // the rest of the first step); from the second step on it is the step's
    // starting p.
    if (dpdt && (reacting_ || hasPOld_)) {
        pOld_ = pStatic_->internal().clone();
        hasPOld_ = true;
    }
}

void TwoPhaseEulerSolver::updatePhaseEnergyBoundaries(int i) {
    if (beforeEnergyBoundaries_) beforeEnergyBoundaries_(i);
    if (of13_) of13ExternalWallCoeffs(i);
    phases_[static_cast<std::size_t>(i)].thermo->updateEnergyBoundaries();
}

void TwoPhaseEulerSolver::beginStep() {
    // The Tomiyama aspect ratio uses the wall distance.
    bool wallAspect = needsWallDistance(aspect_[0]) || needsWallDistance(aspect_[1]);
    for (const MPair& pr : mpairs_)
        wallAspect = wallAspect || needsWallDistance(pr.aspect[0]) || needsWallDistance(pr.aspect[1]);
    if (wallAspect) ensureWallDistance();
    clearSolverRecords();
    storeStepOldTimes();
}

void TwoPhaseEulerSolver::step() {
    beginStep();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        // OpenFOAM 13 moveMesh and motionCorrector: the first outer corrector.
        if (outer == 1 && of13_ && meshMoving()) of13MoveMesh(outer == nOuter);
        outerCorrector(outer == nOuter);
    }
}

void TwoPhaseEulerSolver::outerCorrector(bool finalIter) {
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const bool final = finalIter;
    do {
        if (reacting_) {
            // reactingTwoPhaseEulerFoam: fluid.solve(), fluid.correct(),
            // UEqns (drag and virtual mass in the matrices), EEqns, pEqn,
            // fluid.correctKinematics() (laminar phases only).
            if (multiphaseSystem_) {
                if (of13_)
                    stepOf13(final, d);
                else if (faceMomentum_)
                    stepMultiphaseFace(final, d);
                else
                    stepMultiphase(final, d);
                continue;
            }
            solveAlpha(final);
            // PopulationBalancePhaseSystem::solve(): the size groups after
            // the phase fractions.
            solvePopulationBalance(final);
            // phase.correct(): the diameter (IATE: with the continuity error
            // of the previous correction), then the continuity error.
            for (int i = 0; i < 2; ++i)
                if (phases_[static_cast<std::size_t>(i)].iate) correctIATEReacting(i, final);
            correctDiameters();
            for (int i = 0; i < 2; ++i) continuityErrors(i);
            correctPhaseTransfer();
            solveSpecies(final);
            if (faceMomentum_) {
                stepFaceMomentum(final, *d);
                continue;
            }
            log_ << "Constructing momentum equations\n";
            for (Phase& ph : phases_) ph.U->updateCoeffs();
            lazyFirstKinematics();
            fv::volScalarField Kd = calculated(*ctx_, "Kd");
            dragCoefficient(Kd);
            Array<scalar> Vm;
            virtualMassCoefficient(Vm);
            // MRF.DDt(Vm, U - U_other): the other phase's part, Vm (Omega x
            // U_other) (DUDt itself has no MRF term in reactingEulerFoam).
            std::array<Array<Vec3>, 2> vmMrf;
            if (!mrf_->empty())
                for (int i = 0; i < 2; ++i) {
                    const label nc = ctx_->nCells();
                    Array<Vec3> acc(nc);
                    Vec3* ac = acc.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = Vec3{}; });
                    mrf_->addAcceleration(*phases_[static_cast<std::size_t>(1 - i)].U, acc);
                    vmMrf[static_cast<std::size_t>(i)] = Array<Vec3>(nc);
                    Vec3* o = vmMrf[static_cast<std::size_t>(i)].data();
                    const scalar* vm = Vm.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = vm[c] * ac[c]; });
                }
            for (int i = 0; i < 2; ++i) {
                if (i == 1 && deferFirstDUDt_) {
                    substantiveDerivative(0, false);
                    deferFirstDUDt_ = false;
                }
                assembleMomentum(i, Kd.internal(), Vm, final, nullptr,
                                 mrf_->empty() ? nullptr : &vmMrf[static_cast<std::size_t>(i)]);
            }
            profileMark("momentum");
            const label nE = std::max<label>(1, d->getOrDefault<label>("nEnergyCorrectors", 1));
            for (label e = 0; e < nE; ++e) {
                solveEnergy(final);
                // fluid.correct() at the end of EEqns.H: IATE again, then the
                // continuity errors.
                for (int i = 0; i < 2; ++i)
                    if (phases_[static_cast<std::size_t>(i)].iate) correctIATEReacting(i, final);
                correctLinearTsubDiameters();
                for (int i = 0; i < 2; ++i) continuityErrors(i);
                correctPhaseTransfer();
            }
            correctPressure(Kd, final);
            for (int i = 0; i < 2; ++i) substantiveDerivative(i, false);
            for (int i = 0; i < 2; ++i) updateKineticEnergy(i);
            updateDpdt();
            // if (pimple.turbCorr()) fluid.correctTurbulence();
            if (final || turbulenceEveryOuter_) correctPhaseTurbulence(final);
            continue;
        }
        solveAlpha(final);
        for (int i = 0; i < 2; ++i)
            if (phases_[static_cast<std::size_t>(i)].iate) correctIATE(i, final);
        for (int i = 0; i < 2; ++i) continuityErrors(i);
        if (faceMomentum_) {
            stepFaceMomentumTwoPhase(final);
            continue;
        }
        log_ << "Constructing momentum equations\n";
        for (Phase& ph : phases_) mrf_->correctBoundaryVelocity(*ph.U);
        // OpenFOAM constructs U1Eqn and U2Eqn before the drag: the matrix
        // constructors update the velocity conditions, which the drag on the
        // boundary faces then sees (interstitialInletVelocity).
        for (Phase& ph : phases_) ph.U->updateCoeffs();
        fv::volScalarField Kd = calculated(*ctx_, "Kd");
        dragCoefficient(Kd);
        Array<scalar> Vm;
        virtualMassCoefficient(Vm);
        for (int i = 0; i < 2; ++i) assembleMomentum(i, Kd.internal(), Vm, final);
        profileMark("momentum");
        solveEnergy(final);
        correctPressure(Kd, final);
        for (int i = 0; i < 2; ++i) updateKineticEnergy(i);
        // pEqn.H ends with dpdt = fvc::ddt(p) when either thermo has dpdt
        // (Crank-Nicolson: its ddt0(p) is written).
        updateDpdt();
        for (int i = 0; i < 2; ++i) substantiveDerivative(i);
        // fluid.correctTurbulence() on the final outer corrector
        // (turbOnFinalIterOnly).
        if (final) correctPhaseTurbulence(final);
    } while (false);
}

void TwoPhaseEulerSolver::updateDpdt() {
    // fluid.correctKinematics(): dpdt = fvc::ddt(p) (Euler) when a phase's
    // thermo has dpdt, with p's value at the start of the time step.
    bool need = false;
    for (const Phase& ph : phases_) need = need || ph.thermo->dpdt();
    if (!need) return;
    const label nc = ctx_->nCells();
    const scalar* p = pStatic_->internal().data();
    if (!hasPOld_) {
        pOld_ = pStatic_->internal().clone();
        hasPOld_ = true;
    }
    if (dpdt_.size() != nc) zeroedArrayS(dpdt_, nc);
    const RDt rDt = rdt();
    const scalar* p0 = pOld_.data();
    scalar* o = dpdt_.data();
    if (cn_) {
        CnDdt0<scalar>& z = cnScalar("ddt0(" + pStatic_->name() + ")", 0);
        const CnStep st = cnStep("ddt(" + pStatic_->name() + ")", z);
        if (st.evaluate)
            euler::cnAdvanceProduct<scalar>(z.c, nc, st.rDtCoef0, st.oc, nullptr, nullptr, p0, nullptr, nullptr,
                                            p00_.use(pOld_));
        const scalar* d0 = z.c.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = st.rDtCoef * (p[c] - p0[c]) - st.oc * d0[c]; });
        return;
    }
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt[c] * (p[c] - p0[c]); });
}

void TwoPhaseEulerSolver::correctDiameters() {
    // fluid.correct(): isothermal d = d0 (p0/p)^(1/3), kept until the next
    // outer corrector (the turbulence after the pressure corrector sees it).
    diametersCorrected_ = true;
    for (Phase& ph : phases_) {
        if (ph.linearTsub) {
            correctLinearTsubDiameter(static_cast<int>(&ph - phases_.data()));
            continue;
        }
        if (!ph.isothermal || ph.iate || ph.velocityGroup) continue;
        ph.dStored.reset();
        auto d = std::make_unique<fv::volScalarField>(calculated(*ctx_, "d." + ph.name));
        phaseDiameter(static_cast<int>(&ph - phases_.data()), *d);
        ph.dStored = std::move(d);
    }
}

void TwoPhaseEulerSolver::correctLinearTsubDiameters() {
    for (std::size_t i = 0; i < phases_.size(); ++i)
        if (phases_[i].linearTsub) correctLinearTsubDiameter(static_cast<int>(i));
}

void TwoPhaseEulerSolver::correctLinearTsubDiameter(int i) {
    // linearTsub::correct(): with a saturation model (thermal phase change),
    // Tsub = T_liquid - Tsat(p) and d = max(d1, min(d2, (d1 (Tsub - Tsub2)
    // + d2 (Tsub - Tsub1))/(Tsub2 - Tsub1))), cells and boundary faces;
    // without one d keeps d1.
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.dStored) {
        auto d = std::make_unique<fv::volScalarField>(calculated(*ctx_, "d." + ph.name));
        const SW o = wr(*d);
        const scalar d1 = ph.tsubD1;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = d1; });
        ph.dStored = std::move(d);
    }
    if (!thermalPhaseChange_) return;
    int l = -1;
    for (std::size_t j = 0; j < phases_.size(); ++j)
        if (phases_[j].name == ph.tsubLiquid) l = static_cast<int>(j);
    if (l < 0) throw std::runtime_error(ph.name + ": linearTsub: liquidPhase " + ph.tsubLiquid + " not found");
    const Phase& liq = phases_[static_cast<std::size_t>(l)];
    const fv::volScalarField& p = liq.thermo->p();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    Array<scalar> tsI(nc), tsB(nb);
    saturationTemperature(p.internal().data(), nc, tsI.data());
    if (nb > 0) saturationTemperature(p.boundary().data(), nb, tsB.data());
    const SP T = rd(liq.thermo->T());
    const scalar* si = tsI.data();
    const scalar* sb = tsB.data();
    const scalar d1 = ph.tsubD1, d2 = ph.tsubD2, T1 = ph.tsubT1, T2 = ph.tsubT2;
    const SW o = wr(*ph.dStored);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            const scalar Tsub = T(k, b) - (b ? sb[k] : si[k]);
            o(k, b) = maxS(d1, minS(d2, (d1 * (Tsub - T2) + d2 * (Tsub - T1)) / (T2 - T1)));
        });
}

void TwoPhaseEulerSolver::createPhaseAlphat(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.turbulence->findField("nut")) return;
    const fv::FvContext& ctx = *ctx_;
    // EddyDiffusivity: alphat = rho nut/Prt, Prt from the model's
    // coefficients (default 1).
    ph.alphatData = case_.readField("alphat." + ph.name, startTimeName_);
    ph.alphat = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ph.alphatData));
    double prt = 1.0;
    ph.turbProps->coeffs.readIfPresent("Prt", prt);
    ph.Prt = static_cast<scalar>(prt);
    std::vector<scalar> wallPrt(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0);
    for (label p = 0; p < ph.alphat->nPatches(); ++p) {
        const io::PatchFieldData& pd = ph.alphatData.patches[static_cast<std::size_t>(p)];
        if (pd.type == "compressible::alphatWallFunction") {
            const scalar prtw = static_cast<scalar>(pd.dict.getOrDefault<double>("Prt", 0.85));
            const fv::PatchField<scalar>& pf = ph.alphat->patchField(p);
            for (label j = 0; j < pf.size(); ++j) wallPrt[static_cast<std::size_t>(pf.boundaryStart() + j)] = prtw;
        } else if (pd.type == "compressible::alphatPhaseChangeJayatillekeWallFunction" ||
                   pd.type == "compressible::alphatWallBoilingWallFunction") {
            readPhaseChangeWall(i, p, pd.dict, pd.type == "compressible::alphatWallBoilingWallFunction");
            const fv::PatchField<scalar>& pf = ph.alphat->patchField(p);
            for (label j = 0; j < pf.size(); ++j) wallPrt[static_cast<std::size_t>(pf.boundaryStart() + j)] = -1;
        } else if (io::foundationCompressibleForms() && pd.type == "compressible::alphatJayatillekeWallFunction") {
            // OpenFOAM 13 (multiphaseEuler steps only): set in
            // of13JayatillekeAlphat from the nut wall function's y+.
            ph.of13JayWalls.push_back({p, static_cast<scalar>(pd.dict.getOrDefault<double>("Prt", 0.85))});
            const fv::PatchField<scalar>& pf = ph.alphat->patchField(p);
            for (label j = 0; j < pf.size(); ++j) wallPrt[static_cast<std::size_t>(pf.boundaryStart() + j)] = -1;
        } else if (io::foundationDialect() && fv::isWallBoilingAlphatType(pd.type)) {
            // OpenFOAM 13: the wallBoiling fvModel's alphat of this phase.
            if (const io::Entry* e = pd.dict.findEntry("libs")) e->markUsed();
            const fv::PatchField<scalar>& pf = ph.alphat->patchField(p);
            for (label j = 0; j < pf.size(); ++j) wallPrt[static_cast<std::size_t>(pf.boundaryStart() + j)] = -1;
        } else if (pd.type.find("alphat") != std::string::npos && !(ph.isothermalPhase && io::foundationDialect())) {
            // (an isothermal Foundation phase solves no energy: its alphat
            // conditions only keep their values)
            io::refuse("bc", "alphat." + ph.name + " patch " + ctx.patches()[p].name + ": " + pd.type +
                                 " is not implemented in reacting Euler cases "
                                 "(compressible::alphatWallFunction, alphatPhaseChangeJayatillekeWallFunction "
                                 "and alphatWallBoilingWallFunction are)");
        }
    }
    ph.alphatWallPrt.assign(wallPrt);
}

void TwoPhaseEulerSolver::correctEnergyTransport(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.alphat) return;
    const fv::volScalarField& nut = *ph.turbulence->findField("nut");
    const fv::volScalarField& rho = *ph.thermo->rhoField();
    const scalar Prt = ph.Prt;
    const scalar* rc = rho.internal().data();
    const scalar* rb = rho.boundary().data();
    const scalar* tc = nut.internal().data();
    const scalar* tb = nut.boundary().data();
    const scalar* wp = ph.alphatWallPrt.data();
    scalar* ac = ph.alphat->internal().data();
    scalar* ab = ph.alphat->boundary().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { ac[c] = rc[c] * tc[c] / Prt; });
    const label nb = ctx_->nBoundaryFaces();
    // Phase-change wall function faces (wp < 0) keep their values: they
    // are the previous values the wall functions update from.
    if (nb > 0)
        parallel_for(
            nb, VELA_LAMBDA(label b) { ab[b] = wp[b] < 0 ? ab[b] : rb[b] * tb[b] / (wp[b] > 0 ? wp[b] : Prt); });
    for (auto& w : ph.pcWalls) phaseChangeWallAlphat(i, *w);
    if (of13_) of13BoilingAlphat(i);
    if (!ph.of13JayWalls.empty()) {
        if (!of13_)
            io::refuse("bc",
                       "alphat." + ph.name +
                           ": compressible::alphatJayatillekeWallFunction needs OpenFOAM 13's multiphaseEuler steps");
        of13JayatillekeAlphat(i);
    }
    // OpenFOAM 13 alphat_ = rho nut/Prt is a field assignment that a
    // fixedValue condition ignores (an inlet's alphat stays as read).
    for (label p = 0; p < ph.alphat->nPatches(); ++p) {
        if (of13_)
            models::EddyViscosity::fixAlphatPatchValues(*ph.alphat, p);
        else
            models::EddyViscosity::fixPatchValues(*ph.alphat, p);
    }
    ph.alphat->correctBoundaryConditions();
}

void TwoPhaseEulerSolver::correctPhaseTurbulence(bool final) {
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!ph.turbulence) continue;
        updateTurbulenceInputs(i);
        if (dynamic_cast<models::KineticTheory*>(ph.turbulence.get())) {
            correctKineticTheory(i, final);
            continue;
        }
        ph.turbulence->correctViscosity();
        if (!mixture_.on) {
            if (!ph.turbulence->frozen()) ph.turbulence->correct(final);
            // v1912: EddyDiffusivity::correctNut updates alphat with nut.
            // OpenFOAM 13 updates alphat only in predict(), before the
            // energy equations, so the written alphat lags nut.
            if (!of13_) correctEnergyTransport(i);
        }
    }
    if (mixture_.on) {
        correctMixtureKEpsilon(final);
        // Only the liquid's correctNut runs (the gas's nut is set from it),
        // so the gas's alphat waits for the next energy corrector.
        if (!of13_) correctEnergyTransport(1);
    }
    profileMark("turbulence");
}

void TwoPhaseEulerSolver::courant(scalar& mean, scalar& co) const {
    if (multiphaseSystem_) {
        courantMultiphase(mean, co);
        return;
    }
    courantNumber(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    // Relative-velocity Courant number: 0.5 max(sum |phi1 - phi2|/V) deltaT.
    const fv::FvView v = ctx_->view();
    const scalar* a = phases_[0].phi->values().data();
    const scalar* b = phases_[1].phi->values().data();
    const scalar mx = parallel_max<scalar>(
        v.m.nCells,
        VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(a[f] - b[f]);
            }
            return s / v.m.V[c];
        },
        std::numeric_limits<scalar>::lowest());
    const scalar urCo = scalar(0.5) * mx * static_cast<scalar>(time_->deltaT());
    log_ << "Max Ur Courant Number = " << num(urCo) << "\n";
    co = std::max(co, urCo);
}

void TwoPhaseEulerSolver::setDeltaT(bool initial, scalar co) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    if (!adjust) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    const double dt = time_->deltaT();
    if (initial) {
        if (time_->timeIndex() == 0 && co > kSmallValue)
            time_->setDeltaT(std::min(maxCo * dt / co, std::min(dt, maxDeltaT)));
        return;
    }
    if (of13_) {
        // OpenFOAM 13 foamRun adjustDeltaT: min(deltaTFactor deltaT,
        // min(maxDeltaT, maxCo/CoNum deltaT)), without v1912's 1 + 0.1 cap.
        const double fac = c.dict.getOrDefault<double>("deltaTFactor", 1.2);
        double lim = maxDeltaT;
        if (co > 1e-15) lim = std::min(lim, maxCo / co * dt);
        time_->setDeltaT(std::min(fac * dt, lim));
        log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        return;
    }
    const double maxFact = maxCo / (co + 1e-15);
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

void TwoPhaseEulerSolver::refuseLocalTimeStepping() const {
    const std::string src = case_.fvSchemes().sourceName() + ": ddtSchemes localEuler";
    if (!reacting_)
        io::refuse("twoPhaseEulerFoamDdt", src +
                                               ": twoPhaseEulerFoam has no local time stepping (OpenFOAM v1912 "
                                               "offers it in reactingTwoPhaseEulerFoam and "
                                               "reactingMultiphaseEulerFoam)");
    // (OpenFOAM 13's multiphaseEuler has trDeltaTf.)
    if (multiphaseSystem_ && faceMomentum_ && !io::foundationDialect())
        io::refuse("twoPhaseEulerFoamDdt", src +
                                               " with faceMomentum in reactingMultiphaseEulerFoam has no reference "
                                               "behaviour (OpenFOAM v1912 has no rDeltaTf field there and stops)");
    for (const Phase& ph : phases_) {
        const std::string w = src + ": phase " + ph.name;
    }
}

// setRDeltaT.H: rDeltaT = max(1/maxDeltaT, surfaceSum(maxPhi)/((2 maxCo) V)),
// maxPhi = max(|phi1|, |phi2|) (two phases) or max(phi, |phi_i|) (N
// phases), boundary = cell values, then fvc::smooth(rDeltaTSmoothingCoeff).
// With faceMomentum (two phases) also rDeltaTf = interpolate(rDeltaT).
void TwoPhaseEulerSolver::setRDeltaT() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    const io::Dictionary& d = pd ? *pd : empty;
    const scalar maxCo = d.getOrDefault<scalar>("maxCo", scalar(0.2));
    const double maxDeltaT = d.getOrDefault<double>("maxDeltaT", 1e300);
    const scalar smoothingCoeff = d.getOrDefault<scalar>("rDeltaTSmoothingCoeff", scalar(0.02));
    Array<scalar> maxPhi(nf);
    {
        scalar* m = maxPhi.data();
        if (multiphaseSystem_ || of13_) {
            // OpenFOAM 13: max(phi, |phi_i|) over the moving phases.
            const scalar* ph = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = ph[f]; });
            for (const Phase& p : phases_) {
                if (of13_ && p.stationary) continue;
                const scalar* q = p.phi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = maxS(m[f], absS(q[f])); });
            }
        } else {
            const scalar* a = phases_[0].phi->values().data();
            const scalar* b = phases_[1].phi->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = maxS(absS(a[f]), absS(b[f])); });
        }
    }
    {
        scalar* rd = rDeltaT_->internal().data();
        const scalar* m = maxPhi.data();
        const scalar rMax = static_cast<scalar>(1.0 / maxDeltaT);
        // OpenFOAM 13 clips to minDeltaT as well (rMin), after maxDeltaT.
        const bool hasMin = of13_ && d.found("minDeltaT");
        const scalar rMin = hasMin ? static_cast<scalar>(1.0 / d.get<double>("minDeltaT")) : scalar(0);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar sum = 0;
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    if (v.active(f) != 0) sum += m[f];
                }
                scalar r = maxS(rMax, sum / ((2 * maxCo) * v.m.V[c]));
                if (hasMin) r = minS(r, rMin);
                rd[c] = r;
            });
        if (of13_ && !d.found("maxDeltaT")) {
            const scalar mn = -parallel::max(
                parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -rd[c]; }, -std::numeric_limits<scalar>::max()));
            if (mn < static_cast<scalar>(1e-300))
                io::refuse("of13LocalTimeStepping",
                           "local time stepping with a zero flux cell needs PIMPLE maxDeltaT (OpenFOAM 13 stops here)");
        }
    }
    {
        std::vector<scalar> h = rDeltaT_->internal().toHost();
        h.resize(static_cast<std::size_t>(nc));
        fv::fvc::smooth(*polyMesh_, h, smoothingCoeff, ltsProcs_);
        rDeltaT_->setInternal(h);
    }
    {
        // extrapolatedCalculated: the boundary takes the (smoothed) cell
        // values; coupled faces interpolate across the coupling.
        const scalar* rd = rDeltaT_->internal().data();
        scalar* rb = rDeltaT_->boundary().data();
        const label ni = ctx.nInternalFaces();
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { rb[b] = rd[v.m.owner[ni + b]]; });
        rDeltaT_->evaluateCoupled();
    }
    {
        const scalar* rd = rDeltaT_->internal().data();
        const scalar big = std::numeric_limits<scalar>::max();
        const scalar mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return 1 / rd[c]; }, -big));
        const scalar mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / rd[c]); }, -big));
        log_ << "Flow time scale min/max = " << num(mn) << ", " << num(mx) << "\n";
    }
    if (faceMomentum_) {
        const fv::surfaceScalarField f = fv::fvc::interpolate(*rDeltaT_);
        rDeltaTf_ = f.values().clone();
    }
}

int TwoPhaseEulerSolver::run() {
    scalar mean = 0, co = 0;
    if (!lts_) {
        courant(mean, co);
        setDeltaT(true, co);
    }
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        if (lts_) {
            setRDeltaT();
        } else {
            courant(mean, co);
            // OpenFOAM 13: nSubCycles = ceil(f(CoNum)), with the Courant
            // number of the old time step (preSolve, before the new deltaT).
            if (of13_ && of13NSubCycles_)
                nAlphaSubCycles_ = static_cast<label>(std::ceil(of13NSubCycles_->value(static_cast<double>(co))));
            setDeltaT(false, co);
        }
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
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

// ============================================================== output

const fv::volScalarField* TwoPhaseEulerSolver::findExtraScalarField(const std::string& name) const {
    if (name == "p") return pStatic_.get();
    for (const Phase& ph : phases_) {
        if (name == ph.alpha->name()) return ph.alpha.get();
        if (name == "T." + ph.name) return &ph.thermo->T();
        if (ph.kappai && name == ph.kappai->name()) return ph.kappai.get();
        if (ph.dIate && name == ph.dIate->name()) return ph.dIate.get();
        if (ph.velocityGroup)
            for (const PopulationBalance::Group& g : popBal_.groups)
                if (g.f && name == g.f->name()) return g.f.get();
        if (ph.velocityGroup && pb13_.on)
            for (const auto& f : pb13_.f)
                if (name == f->name()) return f.get();
        if (ph.velocityGroup && pb13_.on)
            for (const auto& k : pb13_.kappa)
                if (name == k->name()) return k.get();
        if (pb13_.alphas && name == pb13_.alphas->name()) return pb13_.alphas.get();
        if (pb13_.dsm && name == pb13_.dsm->name()) return pb13_.dsm.get();
        if (popBal_.alphas && name == popBal_.alphas->name()) return popBal_.alphas.get();
        if (popBal_.dsm && name == popBal_.dsm->name()) return popBal_.dsm.get();
        if (ph.turbulence) {
            const std::string suffix = "." + ph.name;
            if (name.size() > suffix.size() && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0)
                if (const fv::volScalarField* f = ph.turbulence->findField(name.substr(0, name.size() - suffix.size())))
                    return f;
        }
    }
    return nullptr;
}

void TwoPhaseEulerSolver::appendOldTimeData(std::vector<io::FieldData>& data) const {
    if (!cn_ && !bw_) {
        IncompressibleSolver::appendOldTimeData(data);
        return;
    }
    // <field>_0: the old level of the fields whose old-old level existed at a
    // storing of the old levels (calculated patches with the current
    // boundary values: neither code reads them back).
    const auto find = [&](const std::string& name) -> const io::FieldData* {
        for (const io::FieldData& d : data)
            if (d.name == name) return &d;
        return nullptr;
    };
    std::vector<io::FieldData> add;
    const auto old = [&](const std::string& name, const Array<scalar>& cells, const fv::volScalarField& f) {
        const io::FieldData* w = find(name);
        if (!w) return;
        add.push_back(cellFieldData<scalar>(*ctx_, name + "_0", w->dimensions, cells.toHost(), f.boundary().toHost()));
    };
    for (const Phase& ph : phases_) {
        if (ph.U00.writeOld)
            if (const io::FieldData* w = find(ph.U->name())) add.push_back(toOldTimeFieldData(*ph.U, *w));
        if (ph.alpha00.writeOld) old(ph.alpha->name(), ph.alpha0, *ph.alpha);
        for (std::size_t k = 0; k < ph.Y00.size(); ++k) {
            const fv::volScalarField& Y = ph.thermo->Y(static_cast<label>(k));
            if (ph.Y00[k].writeOld) old(Y.name(), Y.oldTime(), Y);
        }
    }
    if (pRgh00_.writeOld) old(p_->name(), pRghOld_, *p_);
    if (p00_.writeOld) old(pStatic_->name(), pOld_, *pStatic_);
    // backward: the phase fluxes' old levels (phi.<phase>_0, calculated).
    if (bw_)
        for (const Phase& ph : phases_) {
            if (!ph.phi00.writeOld || ph.phi0.size() == 0) continue;
            fv::surfaceScalarField f0(*ctx_, ph.phi->name() + "_0", scalar(0));
            f0.values() = ph.phi0.clone();
            io::FieldData f = toFieldData(f0, dimensions(0, 3, -1));
            f.name = ph.phi->name() + "_0";
            add.push_back(std::move(f));
        }
    // ddt0(...): AUTO_WRITE from the step that creates them (boundary values
    // written as zero; they enter no cell value).
    const std::vector<scalar> zb(static_cast<std::size_t>(ctx_->nBoundaryFaces()), scalar(0));
    const std::vector<Vec3> zv(static_cast<std::size_t>(ctx_->nBoundaryFaces()), Vec3{});
    for (const auto& [key, z] : cnScalar_)
        add.push_back(cellFieldData<scalar>(*ctx_, key, euler::ddt0Dimensions(key), z.c.toHost(), zb));
    for (const auto& [key, z] : cnVector_)
        add.push_back(cellFieldData<Vec3>(*ctx_, key, euler::ddt0Dimensions(key), z.c.toHost(), zv));
    for (io::FieldData& d : add) data.push_back(std::move(d));
}

void TwoPhaseEulerSolver::readExtraRestartOldTimes() {
    if (!cn_ && !bw_) return;
    const std::string& t = startTimeName_;
    const long long run = time_->startTimeIndex();
    const auto cells = [&](const std::string& name, auto& out) {
        using T = typename std::decay_t<decltype(out)>::value_type;
        std::vector<T> c, b;
        readCellFieldValues<T>(*ctx_, case_.readField(name, t), c, b);
        out = std::move(c);
    };
    // DDt0Fields read on a restart (their first use is at the start or in
    // the first step): off-centred from the first step, advanced at every
    // use after the start.
    std::vector<std::string> sk, vk;
    for (const Phase& ph : phases_) {
        const std::string a = ph.alpha->name(), ar = a + ",thermo:rho." + ph.name;
        const bool enthalpy = ph.thermo->properties().energy == thermo::ThermoProperties::sensibleEnthalpy;
        for (const std::string& k : {a, ar, ar + "," + (enthalpy ? "h." : "e.") + ph.name, ar + "," + ph.K->name()})
            sk.push_back("ddt0(" + k + ")");
        vk.push_back("ddt0(" + ar + "," + ph.U->name() + ")");
        vk.push_back("ddt0(" + ph.U->name() + ")");
        if (ph.multiComponent)
            for (label k = 0; k < ph.thermo->nSpecies(); ++k) {
                const std::string yn = ph.thermo->Y(k).name();
                sk.push_back("ddt0(" + ar + "," + yn + ")");
                sk.push_back("ddt0((residualAlpha*thermo:rho." + ph.name + ")," + yn + ")");
            }
    }
    sk.push_back("ddt0(" + p_->name() + ")");
    sk.push_back("ddt0(" + pStatic_->name() + ")");
    for (const std::string& key : sk) {
        if (!case_.hasField(key, t)) continue;
        std::vector<scalar> c;
        cells(key, c);
        CnDdt0<scalar>& z = cnScalar_[key];
        z.c.assign(c);
        z.start = -2;
        z.index = run;
    }
    for (const std::string& key : vk) {
        if (!case_.hasField(key, t)) continue;
        std::vector<Vec3> c;
        cells(key, c);
        CnDdt0<Vec3>& z = cnVector_[key];
        z.c.assign(c);
        z.start = -2;
        z.index = run;
    }
    // <field>_0 (readOldTimeIfPresent): the old level at the start, the
    // old-old one from the first step.
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (case_.hasField(ph.alpha->name() + "_0", t)) {
            std::vector<scalar> c;
            cells(ph.alpha->name() + "_0", c);
            ph.alpha00.pending.assign(c);
            // alpha2's old level exists from the start (not first asked for
            // after the phase-fraction solution).
            if (!ph.hasAlpha0) {
                ph.alpha0 = ph.alpha->internal().clone();
                ph.alpha0B = ph.alpha->boundary().clone();
                ph.hasAlpha0 = true;
            }
        }
        if (ph.multiComponent) {
            ph.Y00.resize(static_cast<std::size_t>(ph.thermo->nSpecies()));
            for (label k = 0; k < ph.thermo->nSpecies(); ++k) {
                const std::string yn = ph.thermo->Y(k).name() + "_0";
                if (!case_.hasField(yn, t)) continue;
                // (Read with its conditions: v1912 writes Y's own patch types.)
                const fv::VolField<scalar> f0 = makeOldTimeField<scalar>(*ctx_, case_.readField(yn, t));
                ph.Y00[static_cast<std::size_t>(k)].pending = f0.internal().clone();
            }
        }
        // (phi.<phase>_0 is not read back: OpenFOAM's phase flux gets its old
        // levels again in the first step.)
        if (case_.hasField(ph.U->name() + "_0", t)) {
            std::vector<Vec3> c;
            cells(ph.U->name() + "_0", c);
            ph.U00.pending.assign(c);
            // createDDtU.H: fvc::ddt(U) at the start sees U_0 as U's old level
            // (reactingEulerFoam has none: its DUDt is lazy).
            if (!reacting_) substantiveDerivative(i, false, &ph.U00.pending);
        } else if (!reacting_ && cnVector_.count("ddt0(" + ph.U->name() + ")")) {
            substantiveDerivative(i, false);
        }
    }
    if (case_.hasField(p_->name() + "_0", t)) {
        std::vector<scalar> c;
        cells(p_->name() + "_0", c);
        pRgh00_.pending.assign(c);
        if (!hasPRghOld_) {
            pRghOld_ = p_->internal().clone();
            hasPRghOld_ = true;
        }
    }
    if (case_.hasField(pStatic_->name() + "_0", t)) {
        std::vector<scalar> c, b;
        readCellFieldValues<scalar>(*ctx_, case_.readField(pStatic_->name() + "_0", t), c, b);
        p00_.pending.assign(c);
        // heRhoThermo's constructor computes the thermo's old levels when p
        // has one (two here: p_0 and its copy), so after the first step's
        // shift each phase density's old-old level is rho(p_0, T).
        Array<scalar> pc, pb;
        pc.assign(c);
        pb.assign(b);
        // (OpenFOAM 13/14: the densities get their old levels lazily, at
        // the first time derivative of the run.)
        for (Phase& ph : phases_) {
            if (bw_) break;
            Array<scalar> rc, rb;
            ph.thermo->rhoAt(pc, pb, rc, rb);
            ph.rho00.pending = std::move(rc);
        }
        if (!hasPOld_) {
            pOld_ = pStatic_->internal().clone();
            hasPOld_ = true;
        }
        // reactingEulerFoam's set-up dpdt = fvc::ddt(p): p's old level is
        // p_0, with the read ddt0(p) (not advanced at the start).
        if (reacting_) {
            const Array<scalar> pNow = pOld_.clone();
            pOld_ = Array<scalar>();
            pOld_.assign(c);
            updateDpdt();
            pOld_ = pNow.clone();
        }
    }
}

void TwoPhaseEulerSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    // The mixture velocity (twoPhaseEulerFoam only) and flux (no U file: the
    // base writes neither).
    // The fluxes are oriented: v1912's phase models read phi.<phase> without
    // setting it, and refuse to add it to an unoriented flux.
    if (!reacting_) data.push_back(toFieldData(*U_, dimensions(0, 1, -1), "calculated"));
    data.push_back(toFieldData(*phi_, dimensions(0, 3, -1)));
    data.back().extra.setText("oriented", "oriented");
    // OpenFOAM 13 local time stepping: rDeltaT (and rDeltaTf with
    // faceMomentum) are AUTO_WRITE.
    if (of13_ && lts_) {
        data.push_back(toFieldData(*rDeltaT_, dimensions(0, 0, -1), "extrapolatedCalculated"));
        if (faceMomentum_ && rDeltaTf_.size() == ctx_->nFaces()) {
            fv::surfaceScalarField f(*ctx_, "rDeltaTf", scalar(0));
            f.values() = rDeltaTf_.clone();
            data.push_back(toFieldData(f, dimensions(0, 0, -1)));
        }
    }
    // v1912/v2412 reactingMultiphaseEulerFoam (multiphaseSystem::calcAlphas,
    // after each alpha solve): alphas = sum_i i alpha_i, AUTO_WRITE.
    if (multiphaseSystem_ && !of13_) {
        fv::volScalarField alphas = calculated(*ctx_, "alphas");
        const SW o = wr(alphas);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(0); });
        scalar level = 0;
        for (const Phase& ph : phases_) {
            const SP a = rd(*ph.alpha);
            const scalar l = level;
            cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) += l * a(k, b); });
            level += 1;
        }
        data.push_back(toFieldData(alphas, dimensions(0, 0, 0), "calculated"));
    }
    for (const Phase& ph : phases_) {
        data.push_back(ph.alphaFromFile ? toFieldData(*ph.alpha, ph.alphaData)
                                        : toFieldData(*ph.alpha, dimensions(0, 0, 0), "calculated"));
        if (!ph.stationary) {
            data.push_back(toFieldData(*ph.U, ph.UData));
            // OpenFOAM 13 on a moving mesh: the phase's face velocity.
            if (ph.of13Uf.size() == ctx_->nFaces())
                data.push_back(toFieldData(*ctx_, "Uf." + ph.name, ph.of13Uf, dimensions(0, 1, -1)));
            io::FieldData f = toFieldData(*ph.phi, dimensions(0, 3, -1));
            f.extra.setText("oriented", "oriented");
            // The phase model's flux types (fixedValue where U is fixed, slip
            // or partialSlip): v1912 reads them back from the file on a restart.
            for (label p = 0; p < ph.U->nPatches() && static_cast<std::size_t>(p) < f.patches.size(); ++p) {
                const fv::PatchField<Vec3>& pf = ph.U->patchField(p);
                const std::string t = pf.type();
                if (t == "slip" || t == "partialSlip" || (pf.fixesValue() && !pf.assignable() && t != "calculated"))
                    if (f.patches[static_cast<std::size_t>(p)].type == "calculated")
                        f.patches[static_cast<std::size_t>(p)].type = "fixedValue";
            }
            f.name = ph.phi->name();
            data.push_back(std::move(f));
            // OpenFOAM 13/14 MovingPhaseModel: alphaRhoPhi.<phase> is
            // AUTO_WRITE (calculated; OpenFOAM 14 zeroFixedValue where the
            // phase's flux is held at zero).
            if (of13_ && ph.alphaRhoPhi) {
                io::FieldData r = toFieldData(*ph.alphaRhoPhi, dimensions(1, 0, -1));
                const std::size_t pi = static_cast<std::size_t>(&ph - phases_.data());
                if (pi < of14ZeroFluxB_.size() && of14ZeroFluxB_[pi].size() > 0) {
                    const std::vector<scalar> z = of14ZeroFluxB_[pi].toHost();
                    for (label p = 0; p < ph.U->nPatches() && static_cast<std::size_t>(p) < r.patches.size(); ++p) {
                        const fv::PatchField<Vec3>& pf = ph.U->patchField(p);
                        if (pf.size() == 0 || z[static_cast<std::size_t>(pf.boundaryStart())] == 0) continue;
                        io::PatchFieldData& pd = r.patches[static_cast<std::size_t>(p)];
                        pd.type = "zeroFixedValue";
                        pd.dict = io::Dictionary();
                        pd.dict.setText("type", "zeroFixedValue");
                        pd.hasValue = false;
                        pd.value.clear();
                    }
                }
                data.push_back(std::move(r));
            }
            // OpenFOAM 13/14 with MRF zones: Uf.<phase> (AUTO_WRITE) =
            // interpolate(U) with its normal part from the absolute flux
            // (MovingPhaseModel::correctUf).
            if (of13_ && !mrf_->empty() && ph.of13PhiUf.size() == ctx_->nFaces()) {
                const fv::SurfaceField<Vec3> Ui = fv::fvc::interpolateDefault(*ph.U);
                const fv::FvView v = ctx_->view();
                const Vec3* ui = Ui.values().data();
                const scalar* pu = ph.of13PhiUf.data();
                Array<Vec3> uf(ctx_->nFaces());
                Vec3* o = uf.data();
                parallel_for(
                    ctx_->nFaces(), VELA_LAMBDA(label f) {
                        const scalar m = v.m.magSf[f];
                        if (m > 0) {
                            const Vec3 n = v.m.Sf[f] / m;
                            o[f] = ui[f] + n * (pu[f] / m - dot(n, ui[f]));
                        } else {
                            o[f] = ui[f];
                        }
                    });
                data.push_back(toFieldData(*ctx_, "Uf." + ph.name, uf, dimensions(0, 1, -1)));
            }
        }
        data.push_back(ph.thermo->TwriteData());
        if (ph.multiComponent)
            for (label k = 0; k < ph.thermo->nSpecies(); ++k)
                data.push_back(toFieldData(ph.thermo->Y(k), ph.thermo->Ydata(k)));
        if (ph.turbulence)
            for (io::FieldData& f : ph.turbulence->writeData()) data.push_back(std::move(f));
        if (ph.alphat) data.push_back(toFieldData(*ph.alphat, alphatWriteData(static_cast<int>(&ph - phases_.data()))));
        if (ph.dStored) data.push_back(toFieldData(*ph.dStored, dimensions(0, 1, 0), "calculated"));
        if (ph.combustionKappa) data.push_back(toFieldData(*ph.combustionKappa, dimensions(0, 0, 0)));
        if (ph.iate) {
            data.push_back(toFieldData(*ph.kappai, ph.kappaiData));
            data.push_back(toFieldData(*ph.dIate, dimensions(0, 1, 0), "calculated"));
        }
        if (ph.velocityGroup && pb13_.on) {
            // OpenFOAM 13: the size groups f<i>.<phase> and d.<phase>.
            for (std::size_t g = 0; g < pb13_.f.size(); ++g)
                if (pb13_.gph[g] == static_cast<int>(&ph - phases_.data()))
                    data.push_back(toFieldData(*pb13_.f[g], pb13_.fData[g]));
            if (pb13_.fractal)
                for (std::size_t g = 0; g < pb13_.kappa.size(); ++g)
                    if (pb13_.gph[g] == static_cast<int>(&ph - phases_.data()))
                        data.push_back(toFieldData(*pb13_.kappa[g], pb13_.kappaData[g]));
            data.push_back(toFieldData(*ph.dIate, dimensions(0, 1, 0), "calculated"));
        } else if (ph.velocityGroup) {
            // f.<phase>.<balance> (as read), its size groups and the Sauter
            // diameter.
            const int pi = static_cast<int>(&ph - phases_.data());
            for (std::size_t g = 0; g < popBal_.vgs.size(); ++g) {
                if (popBal_.vgs[g].phase != pi) continue;
                data.push_back(toFieldData(*popBal_.vgs[g].fField, popBal_.vgs[g].fData));
                for (const PopulationBalance::Group& gr : popBal_.groups)
                    if (gr.vg == static_cast<int>(g)) data.push_back(toFieldData(*gr.f, gr.data));
            }
            data.push_back(toFieldData(*ph.dIate, dimensions(0, 1, 0), "calculated"));
        }
    }
    // The population balance's pair mass transfers and, with more than one
    // velocity group, its fraction, Sauter diameter and velocity.
    for (const PopulationBalance::MassPair& m : popBal_.pDmdt) {
        fv::volScalarField f = calculated(*ctx_, "pDmdt." + m.name);
        if (!m.m.empty()) f.setInternal(m.m);
        data.push_back(toFieldData(f, dimensions(1, -3, -1), "calculated"));
    }
    if (pb13_.alphas) {
        data.push_back(toFieldData(*pb13_.alphas, dimensions(0, 0, 0), "calculated"));
        data.push_back(toFieldData(*pb13_.dsm, dimensions(0, 1, 0), "calculated"));
        data.push_back(toFieldData(*pb13_.U, dimensions(0, 1, -1), "calculated"));
    }
    if (popBal_.alphas) {
        data.push_back(toFieldData(*popBal_.alphas, dimensions(0, 0, 0), "calculated"));
        data.push_back(toFieldData(*popBal_.dsm, dimensions(0, 1, 0), "calculated"));
        data.push_back(toFieldData(*popBal_.U, dimensions(0, 1, -1), "calculated"));
    }
    // mixtureKEpsilon's fields, once its first correct has made them.
    if (mixture_.initialised) {
        data.push_back(toFieldData(*mixture_.km, mixture_.kmData));
        data.push_back(toFieldData(*mixture_.epsm, mixture_.epsmData));
        // (OpenFOAM 13: the walls keep their epsilonmWallFunction, which
        // runs here as a fixed value, so that a restart reads it back.)
        if (io::foundationDialect())
            for (io::PatchFieldData& pt : data.back().patches)
                for (const std::string& w : mixture_.wallPatches)
                    if (pt.name == w) {
                        pt.type = "epsilonmWallFunction";
                        pt.dict.setText("type", pt.type);
                    }
        data.push_back(toFieldData(*mixture_.Ct2, dimensions(0, 0, 0), "calculated"));
        data.push_back(toFieldData(*mixture_.rhom, dimensions(1, -3, 0), "calculated"));
    }
    data.push_back(toFieldData(*pStatic_, pData_));
    for (const Of13PhaseChange& pc : of13Pc_) {
        // OpenFOAM 13's <name>:mDot and (massDiffusionLimitedPhaseChange)
        // <name>:Ts, volScalarField::Internal, AUTO_WRITE.
        const auto internalField = [&](const Array<scalar>& a, const std::string& n, const io::DimensionSet& dims) {
            const std::vector<scalar> h = a.toHost();
            io::FieldData d;
            d.name = n;
            d.className = "volScalarField::Internal";
            d.nComponents = 1;
            d.dimensions = dims;
            d.internalUniform = true;
            for (std::size_t c = 1; c < h.size() && d.internalUniform; ++c) d.internalUniform = h[c] == h[0];
            for (std::size_t c = 0; c < (d.internalUniform ? std::min<std::size_t>(h.size(), 1) : h.size()); ++c)
                d.internal.push_back(double(h[c]));
            data.push_back(std::move(d));
        };
        if (pc.kind == 1) {
            io::DimensionSet K;
            K.exponents[3] = 1;
            internalField(pc.Ts, pc.name + ":Ts", K);
        }
        if (pc.kind == 2)
            of13WallBoilingWrite(pc, data);
        else if (pc.kind == 5)
            of13SurfaceBoilingWrite(pc, data);
        else if (pc.kind != 3)
            internalField(pc.mDot, pc.name + ":mDot", dimensions(1, -3, -1));
    }
    if (thermalPhaseChange_)
        for (const PcPair& pr : pcPairs_) {
            // iDmdt is a field of the thermal system only (the interface
            // composition system keeps its parts unwritten).
            if (!interfaceComposition_) {
                fv::volScalarField m = calculated(*ctx_, "iDmdt." + pr.name);
                m.setInternal(pr.iDmdt);
                m.correctBoundaryConditions();
                data.push_back(toFieldData(m, dimensions(1, -3, -1), "calculated"));
                if (pr.wall) {
                    // ThermalPhaseChangePhaseSystem's wall mass and latent heat
                    // transfer (AUTO_WRITE).
                    fv::volScalarField wm = calculated(*ctx_, "wDmdt." + pr.name);
                    wm.setInternal(pr.wDmdt);
                    wm.correctBoundaryConditions();
                    data.push_back(toFieldData(wm, dimensions(1, -3, -1), "calculated"));
                    fv::volScalarField wl = calculated(*ctx_, "wMDotL." + pr.name);
                    wl.setInternal(pr.wMDotL);
                    wl.correctBoundaryConditions();
                    data.push_back(toFieldData(wl, dimensions(1, -1, -3), "calculated"));
                }
            }
            fv::volScalarField tf = calculated(*ctx_, "Tf." + pr.name);
            tf.setInternal(pr.Tf);
            tf.correctBoundaryConditions();
            io::DimensionSet dT;
            dT.exponents[3] = 1;
            data.push_back(toFieldData(tf, dT, "calculated"));
        }
    // Ur = U1 - U2 and the compressibility source dgdt (twoPhaseEulerFoam).
    if (reacting_) return;
    {
        fv::volVectorField Ur = calculatedV(*ctx_, "Ur");
        const VP u1 = rd(*phases_[0].U);
        const VP u2 = rd(*phases_[1].U);
        const VW o = wr(Ur);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = u1(k, b) - u2(k, b); });
        data.push_back(toFieldData(Ur, dimensions(0, 1, -1), "calculated"));
    }
    {
        fv::volScalarField g = calculated(*ctx_, "dgdt");
        g.setInternal(dgdt_);
        g.correctBoundaryConditions();
        data.push_back(toFieldData(g, dimensions(0, 0, -1), "calculated"));
    }
}

}  // namespace vela::solvers
