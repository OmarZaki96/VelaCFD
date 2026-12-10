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
#include <ostream>
#include <stdexcept>
#include <type_traits>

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
        if (i + 1 >= t.size() || !t[i].isWord() || !t[i + 1].isPunct('{')) bad();
        n.name = t[i].text;
        ++i;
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

TwoPhaseEulerSolver::TwoPhaseEulerSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [] {
          Setup s{"p_rgh", false, true};
          s.pressureReference = true;
          s.readU = false;
          return s;
      }()) {
    // Cyclic, cyclicAMI (also rotational cyclicPeriodicAMI) patches and
    // decomposed runs (processor, processorCyclic) are supported; other
    // coupled patches (cyclicACMI, ...) are not validated.
    for (const Patch& pt : ctx_->patches())
        if (ctx_->coupledPatch(ctx_->patchIndex(pt.name)) && pt.type != "cyclic" && pt.type != "processor" &&
            pt.type != "processorCyclic" && pt.type != "cyclicAMI" && pt.type != "cyclicPeriodicAMI")
            io::refuse("twoPhaseEulerFoamCoupled", "patch " + pt.name + ": " + pt.type +
                                                       " patches in twoPhaseEulerFoam cases are not implemented yet");
    for (const char* term : {"default"}) {
        lts_ = schemes_.ddt(term).kind == fv::DdtScheme::Kind::localEuler;
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler && !lts_)
            io::refuse("twoPhaseEulerFoamDdt", case_.fvSchemes().sourceName() +
                                                   ": twoPhaseEulerFoam cases need the Euler ddt scheme (others "
                                                   "are not implemented yet)");
    }
    // fvOptions: the semi-implicit sources (other option types weight their
    // sources by the phase fraction and density in ways not implemented).
    for (const auto& o : fvOptions_->options())
        if (o->type() != "scalarSemiImplicitSource" && o->type() != "vectorSemiImplicitSource" &&
            o->type() != "limitTemperature")
            io::refuse("twoPhaseEulerFoamFvOptions", "fvOptions " + o->name() + ": type " + o->type() +
                                                         " in twoPhaseEulerFoam cases is not implemented yet "
                                                         "(scalarSemiImplicitSource, vectorSemiImplicitSource, "
                                                         "limitTemperature with phase)");
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
        faceMomentum_ = d->getOrDefault<bool>("faceMomentum", false);
        transonic_ = d->getOrDefault<bool>("transonic", false);
        (void)d->getOrDefault<label>("nCorrectors", 1);
    }
    readGravity();
    makeGh();
    log_ << "Creating twoPhaseSystem\n\n";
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
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

TwoPhaseEulerSolver::~TwoPhaseEulerSolver() {
    for (const Phase& ph : phases_) {
        if (ph.alpha) ctx_->registry().remove(ph.alpha->name());
        if (ph.U) ctx_->registry().remove(ph.U->name());
        if (ph.phi) ctx_->registry().remove(ph.phi->name());
        if (reacting_) ctx_->registry().remove("thermo:rho." + ph.name);
    }
    if (rho_) ctx_->registry().remove("rho");
    if (mixture_.phim) ctx_->registry().remove("phim");
    if (pStatic_) ctx_->registry().remove("p");
}

void TwoPhaseEulerSolver::readPhaseProperties() {
    const std::string file = case_.constantDir() + "/phaseProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static io::Dictionary pp;  // kept alive for the unread-keyword scan
    pp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(pp, file, {});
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
    const auto names = pp.get<std::vector<std::string>>("phases");
    if (multiphaseSystem_) {
        if (names.size() < 2) throw std::runtime_error(file + ": phases must name at least two phases");
        phases_ = std::vector<Phase>(names.size());
        UEqn_ = std::vector<std::unique_ptr<fv::fvVectorMatrix>>(names.size());
    } else if (names.size() != 2) {
        throw std::runtime_error(file + ": phases must name two phases");
    }
    pMin_ = entryValue(pp, "pMin");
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

void TwoPhaseEulerSolver::readPhase(Phase& ph, const io::Dictionary& d) {
    if (reacting_) {
        const std::string t = d.get<std::string>("type");
        const bool mc =
            t == "multiComponentPhaseModel" || t == "reactingPhaseModel" || t == "multiComponentIsothermalPhaseModel";
        ph.stationary = t == "pureStationaryIsothermalPhaseModel";
        if (t == "pureStationaryPhaseModel")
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
                             t == "pureStationaryIsothermalPhaseModel";
        ph.multiComponent = mc;
        ph.reactingPhase = t == "reactingPhaseModel";
        // Sct: the turbulent Schmidt number of multi-component phases; pure
        // phases have no species to diffuse and do not read it.
        if (ph.multiComponent)
            ph.Sct = entryValue(d, "Sct");
        else
            (void)d.findEntry("Sct");
    }
    ph.residualAlpha = entryValue(d, "residualAlpha");
    ph.alphaMax = d.findEntry("alphaMax") ? entryValue(d, "alphaMax") : scalar(1);
    const std::string dm = d.get<std::string>("diameterModel");
    if (dm == "constant") {
        const io::Dictionary* c = d.findDict("constantCoeffs");
        if (!c) throw std::runtime_error(d.sourceName() + ": " + ph.name + ": constantCoeffs not found");
        ph.d = entryValue(*c, "d");
    } else if (dm == "isothermal") {
        const io::Dictionary* c = d.findDict("isothermalCoeffs");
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
    } else if (dm == "IATE" && !multiphaseSystem_) {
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
        io::refuse("diameterModel", d.sourceName() + ": " + ph.name + ": diameterModel " + dm +
                                        (reacting_ ? " in reactingTwoPhaseEulerFoam cases is not implemented yet "
                                                     "(constant, isothermal, linearTsub, IATE; velocityGroup in "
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
                          t.model == "LaheyKEpsilon" || t.model == "continuousGasKEpsilon");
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
    if (t == 2) m.c2 = entryValue(d, "residualRe");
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
    if (m.damping > 0) m.c4 = entryValue(*damp, "Cd");
}

void TwoPhaseEulerSolver::initFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();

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
        if (ph.velocityGroup)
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

        thermo::ThermoSettings s = thermo::readThermophysicalProperties(case_, ph.name);
        if (s.type != "heRhoThermo")
            io::refuse("thermophysicalProperties", s.file + ": type " + s.type +
                                                       " is not implemented for twoPhaseEulerFoam phases "
                                                       "(heRhoThermo)");
        if (reacting_) ph.pressureWorkAlphaLimit = s.dict.getOrDefault<scalar>("pressureWorkAlphaLimit", scalar(0));
        io::FieldData td = case_.readField("T." + ph.name, startTimeName_);
        // A pureMixture ignores a species list, its inert specie and the
        // species' dictionaries (bubbleColumnEvaporating's liquid has them).
        if (s.species.empty()) {
            (void)s.dict.findEntry("inertSpecie");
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
                ph.combustionKappa = std::make_unique<fv::volScalarField>(
                    ctx, cm + "<rhoReactionThermo>:kappa." + ph.name, scalar(0), "calculated");
            }
            zeroedArrayS(ph.Qdot, nc);
        }
        ph.K = std::make_unique<fv::volScalarField>(calculated(ctx, "K." + ph.name));
        zeroedArrayS(ph.contErr, nc);
        ph.DDtU = Array<Vec3>(nc);
    }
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
    }
    // The phase densities, as conditions look them up (thermo:rho.<phase>),
    // and temperatures (copiedFixedValue); fixedMultiPhaseHeatFlux walls
    // take the phase sums from the solver.
    if (reacting_) {
        for (Phase& ph : phases_) {
            ctx_->registry().add("thermo:rho." + ph.name, *ph.thermo->rhoField());
            ctx_->registry().add("T." + ph.name, ph.thermo->T());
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
        substantiveDerivative(i, false);
    }
    readAlphaSettings();
    // TwoResistanceHeatTransferPhaseSystem: the initial interface
    // temperature, as if there were no mass transfer.
    if (thermalPhaseChange_) initInterfaceThermo();
}

void TwoPhaseEulerSolver::readAlphaSettings() {
    const std::string an = phases_[0].alpha->name();
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), an);
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    nAlphaCorr_ = ad.get<label>("nAlphaCorr");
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
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    fv::fvScalarMatrix M = fv::fvm::ddt(k, static_cast<scalar>(time_->deltaT()), schemes_.ddt("ddt(" + n + ")"),
                                        static_cast<scalar>(time_->deltaT0()));
    M += fv::fvm::div(*ph.phi, k, schemes_.div("div(" + ph.phi->name() + "," + n + ")"), gs);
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
    // heThermo::kappa(): Cp alpha.
    phaseCp(i, kappa, false);
    const thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(i)].thermo;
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
    void addSources(fv::fvScalarMatrix& eqn) override { s_.fvOptions_->addSup(eqn); }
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

void TwoPhaseEulerSolver::createPhaseTurbulence() {
    // reactingMultiphaseEulerFoam's turbulence library has only the generic
    // models (v1912: Stokes, kEpsilon, kOmegaSST, Smagorinsky, kEqn); the
    // two-phase ones (mixtureKEpsilon, continuousGasKEqn, NicenoKEqn,
    // SmagorinskyZhang, phasePressure, kineticTheory) do not exist there.
    if (multiphaseSystem_)
        for (const Phase& ph : phases_) {
            const io::TurbulenceProperties& t = *ph.turbProps;
            if (t.simulationType == "laminar" || !t.turbulence) continue;
            const bool ok = (t.simulationType == "RAS" && (t.model == "kEpsilon" || t.model == "kOmegaSST")) ||
                            (t.simulationType == "LES" && (t.model == "Smagorinsky" || t.model == "kEqn"));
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
        if (reacting_) createPhaseAlphat(i);
        // The Johnson-Jackson wall conditions read the kinetic theory's
        // alphaMax.
        if (auto* kt = dynamic_cast<models::KineticTheory*>(ph.turbulence.get())) {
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
        if (m->niceno() && !drag_[static_cast<std::size_t>(1 - i)].present)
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
    for (int i = 0; i < 2; ++i) {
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
        if (m->lahey() && !drag_[static_cast<std::size_t>(1 - i)].present)
            io::refuse(m->type(), "LaheyKEpsilon of " + n + " needs the (" + po.name + " in " + n + ") drag model");
        if (!m->lahey() && !vmPresent_[static_cast<std::size_t>(i)])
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
        if (!drag_[0].present || !vmPresent_[0])
            io::refuse("mixtureKEpsilon", "mixtureKEpsilon needs the (" + phases_[0].name + " in " + phases_[1].name +
                                              ") drag and virtual mass models");
        MixtureTurbulence& mx = mixture_;
        mx.on = true;
        const fv::FvContext& ctx = *ctx_;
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
                    pt.type != "cyclic" && pt.type != "processor")
                    io::refuse("mixtureKEpsilon", "patch " + pt.name + ": boundary condition " + pt.type + " of " +
                                                      ml.kData().name + "/" + ml.epsilonData().name +
                                                      " is not implemented for the mixture fields (fixedValue, "
                                                      "zeroGradient, kqRWallFunction, epsilonWallFunction, "
                                                      "inletOutlet, calculated, cyclic)");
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
    const scalar Cp = m.Cp(), C3 = m.C3();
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
    if (vmLamb_[static_cast<std::size_t>(i)])
        throw std::runtime_error("continuousGasKEpsilon with Lamb virtual mass is not implemented");
    const scalar Cvm = Cvm_[static_cast<std::size_t>(i)];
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
        const scalar* atur = ph.alphat ? ph.alphat->boundary().data() : nullptr;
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

namespace {

// kineticTheory submodels (OpenFOAM v1912 twoPhaseEulerFoam), in its order
// of operations.
struct KtCoeffs {
    scalar e, alphaMax, alphaMinFriction, residualAlpha, maxNut;
    scalar Fr, eta, p, phi, alphaDeltaMin;
    // Submodels: viscosity (Gidaspow, Syamlal, HrenyaSinclair, none),
    // conductivity (Gidaspow, Syamlal, HrenyaSinclair), granular pressure
    // (Lun, SyamlalRogersOBrien), radial (SinclairJackson, CarnahanStarling,
    // LunSavage), friction (JohnsonJackson, Schaeffer,
    // JohnsonJacksonSchaeffer).
    int visc, cond, press, radial, fric;
    scalar L;  // HrenyaSinclair
};
KtCoeffs ktCoeffs(const models::KineticTheory& m) {
    return {m.e,
            m.alphaMax,
            m.alphaMinFriction,
            m.residualAlpha,
            m.maxNut,
            m.Fr,
            m.eta,
            m.pExp,
            m.phiFric,
            m.alphaDeltaMin,
            m.viscosityModel,
            m.conductivityModel,
            m.granularPressureModel,
            m.radialModel,
            m.frictionalStressModel,
            m.L};
}
constexpr scalar ktSqrtPi = scalar(1.7724538509055159);  // sqrt(pi)
// SinclairJackson g0 = 1/(1 - cbrt(min(alpha, alphaMinFriction)/alphaMax));
// CarnahanStarling 1/(1 - a) + 3a/(2(1 - a)^2) + a^2/(2(1 - a)^3).
VELA_HD inline scalar ktG0(const KtCoeffs& c, scalar a) {
    // LunSavage pow(1 - a/alphaMax, -2.5 alphaMax).
    if (c.radial == 2) return powS(scalar(1) - a / c.alphaMax, scalar(-2.5) * c.alphaMax);
    if (c.radial == 1) {
        const scalar m = scalar(1) - a;
        return ((scalar(1.0) / m) + (3 * a) / (2 * sqrS(m))) + sqrS(a) / (2 * (m * m * m));
    }
    return scalar(1.0) / (scalar(1.0) - cbrtS(minS(a, c.alphaMinFriction) / c.alphaMax));
}
// SinclairJackson g0prime; CarnahanStarling 2.5/(1 - a)^2 + 4a/(1 - a)^3
// + 1.5 a^2/(1 - a)^4.
VELA_HD inline scalar ktG0Prime(const KtCoeffs& c, scalar a) {
    // LunSavage 2.5 pow(1 - a/alphaMax, -2.5 alphaMax - 1).
    if (c.radial == 2) return scalar(2.5) * powS(scalar(1) - a / c.alphaMax, scalar(-2.5) * c.alphaMax - scalar(1));
    if (c.radial == 1) {
        const scalar m = scalar(1) - a;
        const scalar m2 = sqrS(m);
        return ((scalar(2.5) / m2) + (4 * a) / (m2 * m)) + (scalar(1.5) * sqrS(a)) / sqrS(m2);
    }
    const scalar r = cbrtS(minS(maxS(a, scalar(1e-3)), c.alphaMinFriction) / c.alphaMax);
    return (scalar(1.0) / (3 * c.alphaMax)) / sqrS(r - sqrS(r));
}
// HrenyaSinclair's lamda = 1 + da/(6 sqrt(2) (a + 1e-5))/L.
VELA_HD inline scalar ktHsLamda(const KtCoeffs& c, scalar a, scalar da) {
    return scalar(1) + (da / (scalar(6 * 1.4142135623730951) * (a + scalar(1e-5)))) / c.L;
}
// Gidaspow viscosity nu (Syamlal, HrenyaSinclair, none: see below).
VELA_HD inline scalar ktNu(const KtCoeffs& c, scalar a, scalar Theta, scalar g0, scalar da) {
    const scalar e1 = scalar(1.0) + c.e;
    if (c.visc == 3) return scalar(0) * a;  // none
    if (c.visc == 2) {
        // HrenyaSinclair: Syamlal's first two terms, then (1/6) sqrt(pi) a
        // (0.5 lamda + 0.25 (3e - 1))/(0.5 (3 - e) lamda) + (10/96) sqrt(pi)
        // /((1 + e) 0.5 (3 - e) g0 lamda).
        const scalar lam = ktHsLamda(c, a, da);
        const scalar t1 = scalar(4.0 / 5.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(1.0 / 15.0) * ktSqrtPi) * g0 * e1 * (3 * c.e - scalar(1)) * sqrS(a) / (scalar(3) - c.e);
        const scalar t3 = ((scalar(1.0 / 6.0) * ktSqrtPi) * a) *
                          (scalar(0.5) * lam + scalar(0.25) * (3 * c.e - scalar(1))) /
                          ((scalar(0.5) * (scalar(3) - c.e)) * lam);
        const scalar t4 = (scalar(10.0 / 96.0) * ktSqrtPi) / ((e1 * scalar(0.5) * (scalar(3) - c.e)) * g0 * lam);
        return da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
    }
    if (c.visc == 1) {
        // Syamlal: (4/5) a^2 g0 (1 + e)/sqrt(pi) + (1/15) sqrt(pi) g0 (1 + e)
        // (3e - 1) a^2/(3 - e) + (1/6) a sqrt(pi)/(3 - e).
        const scalar t1 = scalar(4.0 / 5.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(1.0 / 15.0) * ktSqrtPi) * g0 * e1 * (3 * c.e - scalar(1)) * sqrS(a) / (scalar(3) - c.e);
        const scalar t3 = (scalar(1.0 / 6.0) * a) * ktSqrtPi / (scalar(3) - c.e);
        return da * sqrtS(Theta) * ((t1 + t2) + t3);
    }
    const scalar t1 = scalar(4.0 / 5.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
    const scalar t2 = (scalar(1.0 / 15.0) * ktSqrtPi) * g0 * e1 * sqrS(a);
    const scalar t3 = (scalar(1.0 / 6.0) * ktSqrtPi) * a;
    const scalar t4 = (scalar(10.0 / 96.0) * ktSqrtPi) / (e1 * g0);
    return da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
}
// Gidaspow conductivity kappa.
VELA_HD inline scalar ktKappa(const KtCoeffs& c, scalar a, scalar Theta, scalar g0, scalar rho, scalar da) {
    const scalar e1 = scalar(1.0) + c.e;
    if (c.cond == 2) {
        // HrenyaSinclair: Syamlal's first two terms, then (15/16) sqrt(pi) a
        // (0.5 e^2 + 0.25 e - 0.75 + lamda)/(den lamda) + (25/64) sqrt(pi)
        // /((1 + e) den lamda g0).
        const scalar lam = ktHsLamda(c, a, da);
        const scalar den = scalar(49.0 / 16.0) - 33 * c.e / scalar(16.0);
        const scalar t1 = 2 * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(9.0 / 8.0) * ktSqrtPi) * g0 * scalar(0.25) * sqrS(e1) * (2 * c.e - scalar(1)) * sqrS(a) / den;
        const scalar k0 = (scalar(0.5) * sqrS(c.e) + scalar(0.25) * c.e) - scalar(0.75);
        const scalar t3 = ((scalar(15.0 / 16.0) * ktSqrtPi) * a) * (k0 + lam) / (den * lam);
        const scalar t4 = (scalar(25.0 / 64.0) * ktSqrtPi) / (((e1 * den) * lam) * g0);
        return rho * da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
    }
    if (c.cond == 1) {
        // Syamlal: 2 a^2 g0 (1 + e)/sqrt(pi) + (9/8) sqrt(pi) g0 0.25 (1 + e)^2
        // (2e - 1) a^2/(49/16 - 33e/16) + (15/32) sqrt(pi) a/(49/16 - 33e/16).
        const scalar den = scalar(49.0 / 16.0) - 33 * c.e / scalar(16.0);
        const scalar t1 = 2 * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(9.0 / 8.0) * ktSqrtPi) * g0 * scalar(0.25) * sqrS(e1) * (2 * c.e - scalar(1)) * sqrS(a) / den;
        const scalar t3 = (scalar(15.0 / 32.0) * ktSqrtPi) * a / den;
        return rho * da * sqrtS(Theta) * ((t1 + t2) + t3);
    }
    const scalar t1 = scalar(2.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
    const scalar t2 = (scalar(9.0 / 8.0) * ktSqrtPi) * g0 * scalar(0.5) * e1 * sqrS(a);
    const scalar t3 = (scalar(15.0 / 16.0) * ktSqrtPi) * a;
    const scalar t4 = (scalar(25.0 / 64.0) * ktSqrtPi) / (e1 * g0);
    return rho * da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
}
// Bulk viscosity (4/3) alpha^2 da g0 (1 + e) sqrt(Theta)/sqrt(pi).
VELA_HD inline scalar ktLambda(const KtCoeffs& c, scalar a, scalar sqrtTheta, scalar g0, scalar da) {
    return scalar(4.0 / 3.0) * sqrS(a) * da * g0 * (scalar(1.0) + c.e) * sqrtTheta / ktSqrtPi;
}
// Granular pressure coefficient (in front of Theta): Lun rho a (1 + 2 (1 + e)
// a g0), SyamlalRogersOBrien 2 rho (1 + e) a^2 g0.
VELA_HD inline scalar ktPsCoeff(const KtCoeffs& c, scalar a, scalar g0, scalar rho) {
    if (c.press == 1) return 2 * rho * (scalar(1.0) + c.e) * sqrS(a) * g0;
    return rho * a * (scalar(1.0) + 2 * (scalar(1.0) + c.e) * a * g0);
}
// Its alpha derivative: Lun rho (1 + a (1 + e) (4 g0 + 2 g0' a)),
// SyamlalRogersOBrien rho a (1 + e) (4 g0 + 2 g0' a).
VELA_HD inline scalar ktPsCoeffPrime(const KtCoeffs& c, scalar a, scalar g0, scalar g0p, scalar rho) {
    if (c.press == 1) return rho * a * (scalar(1.0) + c.e) * (scalar(4.0) * g0 + scalar(2.0) * g0p * a);
    return rho * (scalar(1.0) + a * (scalar(1.0) + c.e) * (scalar(4.0) * g0 + scalar(2.0) * g0p * a));
}
// Frictional pressure and its alpha derivative: JohnsonJackson, or
// Schaeffer 1e24 max(a - alphaMinFriction, 0)^10 (1e25 ...^9).
VELA_HD inline scalar ktPf(const KtCoeffs& c, scalar a) {
    if (c.fric == 1) return scalar(1e24) * powS(maxS(a - c.alphaMinFriction, scalar(0)), scalar(10.0));
    return c.Fr * powS(maxS(a - c.alphaMinFriction, scalar(0)), c.eta) /
           powS(maxS(c.alphaMax - a, c.alphaDeltaMin), c.p);
}
VELA_HD inline scalar ktPfPrime(const KtCoeffs& c, scalar a) {
    if (c.fric == 1) return scalar(1e25) * powS(maxS(a - c.alphaMinFriction, scalar(0)), scalar(9.0));
    const scalar x = maxS(a - c.alphaMinFriction, scalar(0));
    return c.Fr * (c.eta * powS(x, c.eta - scalar(1.0)) * (c.alphaMax - a) + c.p * powS(x, c.eta)) /
           powS(maxS(c.alphaMax - a, c.alphaDeltaMin), c.p + scalar(1.0));
}

// OpenFOAM's Schaeffer nu(phase, ..., pf/rho, D): in cells where alpha >
// alphaMinFriction 0.5 (pf/rho) sin(phi)/(sqrt(tr(D)^2/3 - II(D)) + SMALL),
// else 0; on (uncoupled) patches (pf/rho) sin(phi)/(|snGrad(U)| + SMALL),
// with U's patch snGrad (value - cell) deltaCoeffs.
void schaefferNu(const fv::FvContext& ctx, const KtCoeffs& kc, const fv::volScalarField& alpha,
                 const fv::volScalarField& rho, const fv::volVectorField& U, const fv::volTensorField& gradU,
                 Array<scalar>& nfI, Array<scalar>& nfB) {
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    nfI = Array<scalar>(nc);
    nfB = Array<scalar>(nb);
    const scalar sinPhi = std::sin(kc.phi);
    {
        scalar* o = nfI.data();
        const scalar* a = alpha.internal().data();
        const scalar* r = rho.internal().data();
        const Tensor* g = gradU.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (!(a[c] > kc.alphaMinFriction)) {
                    o[c] = 0;
                    return;
                }
                const Tensor& G = g[c];
                const scalar xy = scalar(0.5) * (G.xy + G.yx), xz = scalar(0.5) * (G.xz + G.zx);
                const scalar yz = scalar(0.5) * (G.yz + G.zy);
                const scalar tr = (G.xx + G.yy) + G.zz;
                const scalar II = G.xx * G.yy + G.yy * G.zz + G.xx * G.zz - sqrS(xy) - sqrS(yz) - sqrS(xz);
                const scalar pf = ktPf(kc, a[c]) / r[c];
                o[c] = scalar(0.5) * pf * sinPhi / (sqrtS(scalar(1.0 / 3.0) * sqrS(tr) - II) + scalar(1e-15));
            });
    }
    if (nb > 0) {
        scalar* o = nfB.data();
        const scalar* a = alpha.boundary().data();
        const scalar* r = rho.boundary().data();
        const Vec3* ub = U.boundary().data();
        const Vec3* ui = U.internal().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const label f = ni + b;
                const Vec3 sn = (ub[b] - ui[v.m.owner[f]]) * v.m.deltaCoeffs[f];
                const scalar pf = ktPf(kc, a[b]) / r[b];
                o[b] = pf * sinPhi / (sqrtS(dot(sn, sn)) + scalar(1e-15));
            });
    }
    // Coupled patches (cyclic, processor): the coupled evaluation of the
    // cell values (OpenFOAM's nuf.correctBoundaryConditions()). Building
    // the field exchanges halos, so every rank does it.
    bool anyCoupled = false;
    for (label p = 0; p < U.nPatches(); ++p) anyCoupled = anyCoupled || U.patchField(p).coupled();
    if (!parallel::any(anyCoupled)) return;
    fv::volScalarField nuf = calculated(ctx, "Schaeffer:nu");
    nuf.setInternal(nfI);
    if (nb > 0) nuf.boundary() = nfB.clone();
    nuf.evaluateCoupled();
    if (nb > 0) nfB = nuf.boundary().clone();
}

}  // namespace

void TwoPhaseEulerSolver::phasePPrime(int i, fv::volScalarField& out) const {
    // g0 min(exp(preAlphaExp (alpha - alphaMax)), expMax); boundary 0.
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const auto* m = dynamic_cast<const models::PhasePressure*>(ph.turbulence.get());
    scalar* oi = out.internal().data();
    scalar* ob = out.boundary().data();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = 0; });
    if (const auto* kt = dynamic_cast<const models::KineticTheory*>(ph.turbulence.get())) {
        // Theta Lun granularPressureCoeffPrime(alpha, g0, g0prime, rho, e)
        // + JohnsonJackson frictionalPressurePrime, on the raw fraction.
        const KtCoeffs kc = ktCoeffs(*kt);
        const scalar* a = ph.alpha->internal().data();
        const scalar* th = kt->findField("Theta")->internal().data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar g0 = ktG0(kc, a[c]);
                const scalar g0p = ktG0Prime(kc, a[c]);
                oi[c] = th[c] * ktPsCoeffPrime(kc, a[c], g0, g0p, r[c]) + ktPfPrime(kc, a[c]);
            });
        return;
    }
    if (!m) {
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = 0; });
        return;
    }
    const scalar g0 = m->g0(), pre = m->preAlphaExp(), aMax = m->alphaMax(), eMax = m->expMax();
    const scalar* a = ph.alpha->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = g0 * minS(std::exp(pre * (a[c] - aMax)), eMax); });
}

void TwoPhaseEulerSolver::correctKineticTheory(int i, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    auto& m = dynamic_cast<models::KineticTheory&>(*ph.turbulence);
    const KtCoeffs kc = ktCoeffs(m);
    fv::volScalarField& Theta = m.Theta();
    const std::string tn = Theta.name();

    // alpha = max(alpha, 0); da; grad(U); D = symm(grad(U)); g0.
    fv::volScalarField alpha = calculated(ctx, "alpha");
    {
        const SP a = rd(*ph.alpha);
        const SW o = wr(alpha);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(a(k, b), scalar(0)); });
    }
    fv::volScalarField da = calculated(ctx, "d");
    phaseDiameter(i, da);
    const auto gradUp = fv::fvc::gradShared(*ph.U, schemes_.grad("grad(" + ph.U->name() + ")"));
    const fv::volTensorField& gradU = *gradUp;
    fv::volScalarField gs0 = calculated(ctx, "gs0");
    {
        const SP a = rd(alpha);
        const SW o = wr(gs0);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = ktG0(kc, a(k, b)); });
    }
    const SP a = rd(alpha);
    const SP g0 = rd(gs0);
    const SP dd = rd(da);
    const SP rho = rd(*ph.thermo->rhoField());
    fv::volScalarField& nut = m.nutField();
    fv::volScalarField& lambda = m.lambda();
    const SW nutW = wr(nut);
    const SW lamW = wr(lambda);

    if (m.equilibrium) {
        equilibriumTheta(i, alpha, gs0, da, gradU);
    } else {
        {
            // nut and lambda from the old Theta.
            const SP th = rd(Theta);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    nutW(k, b) = ktNu(kc, a(k, b), th(k, b), g0(k, b), dd(k, b));
                    lamW(k, b) = ktLambda(kc, a(k, b), sqrtS(th(k, b)), g0(k, b), dd(k, b));
                });
        }
        // Drag of the phase dispersed in the other (unblended, as
        // lookupSubModel<dragModel>(phase, otherPhase).K()).
        fv::volScalarField beta = calculated(ctx, "beta");
        dispersedDrag(i, beta);
        // The kappa field (cells and faces) for the conduction term.
        fv::volScalarField kappa = calculated(ctx, "kappa." + ph.name);
        {
            const SP th = rd(Theta);
            const SW o = wr(kappa);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    o(k, b) = ktKappa(kc, a(k, b), th(k, b), g0(k, b), rho(k, b), dd(k, b));
                });
        }
        // The model keeps gs0 and kappa (OpenFOAM's gs0_ and kappa_, which the
        // Johnson-Jackson wall conditions read while Theta's equation is built).
        m.gs0().internal() = gs0.internal().clone();
        m.gs0().boundary() = gs0.boundary().clone();
        m.kappa().internal() = kappa.internal().clone();
        m.kappa().boundary() = kappa.boundary().clone();
        // Per cell: the SuSp coefficient (PsCoeff I) && grad(U), the explicit
        // source tau && grad(U), and the implicit coefficients -gammaCoeff - J1 +
        // J2/(Theta + ThetaSmall), each a separate fvm::Sp.
        Array<scalar> susp(nc), tauG(nc), spG(nc), spJ1(nc), spJ2(nc);
        {
            scalar* oSu = susp.data();
            scalar* oTau = tauG.data();
            scalar* oG = spG.data();
            scalar* oJ1 = spJ1.data();
            scalar* oJ2 = spJ2.data();
            const Tensor* g = gradU.internal().data();
            const scalar* th = Theta.internal().data();
            const scalar* nu = nut.internal().data();
            const scalar* lam = lambda.internal().data();
            const scalar* bt = beta.internal().data();
            const Vec3* U = ph.U->internal().data();
            const Vec3* Uc = po.U->internal().data();
            const scalar thSmall = scalar(1.0e-6);
            const scalar thSmallSqrt = sqrtS(thSmall);
            const scalar c12 = scalar(12.0) * (scalar(1.0) - sqrS(kc.e));
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const Tensor& G = g[c];
                    const scalar al = a(c, false), r = rho(c, false), gc = g0(c, false), d = dd(c, false);
                    const scalar sqrtTh = sqrtS(th[c]);
                    // D = symm(grad U); tau = rho (2 nut D + (lambda - 2/3 nut) tr(D) I)
                    const scalar Dxx = G.xx, Dyy = G.yy, Dzz = G.zz;
                    const scalar Dxy = scalar(0.5) * (G.xy + G.yx);
                    const scalar Dxz = scalar(0.5) * (G.xz + G.zx);
                    const scalar Dyz = scalar(0.5) * (G.yz + G.zy);
                    const scalar trD = (Dxx + Dyy) + Dzz;
                    const scalar n2 = scalar(2.0) * nu[c];
                    const scalar q = (lam[c] - scalar(2.0 / 3.0) * nu[c]) * trD;
                    const scalar txx = r * (n2 * Dxx + q), tyy = r * (n2 * Dyy + q), tzz = r * (n2 * Dzz + q);
                    const scalar txy = r * (n2 * Dxy), txz = r * (n2 * Dxz), tyz = r * (n2 * Dyz);
                    oTau[c] = txx * G.xx + txy * G.xy + txz * G.xz + txy * G.yx + tyy * G.yy + tyz * G.yz + txz * G.zx +
                              tyz * G.zy + tzz * G.zz;
                    const scalar Ps = ktPsCoeff(kc, al, gc, r);
                    oSu[c] = Ps * G.xx + Ps * G.yy + Ps * G.zz;
                    const scalar gam =
                        c12 * maxS(sqrS(al), kc.residualAlpha) * r * gc * (scalar(1.0) / d) * sqrtTh / ktSqrtPi;
                    oG[c] = -gam;
                    oJ1[c] = -(scalar(3.0) * bt[c]);
                    const Vec3 dU = U[c] - Uc[c];
                    const scalar J2 = scalar(0.25) * sqrS(bt[c]) * d * dot(dU, dU) /
                                      (maxS(al, kc.residualAlpha) * r * ktSqrtPi * (sqrtTh + thSmallSqrt));
                    oJ2[c] = J2 / (th[c] + thSmall);
                });
        }

        // 1.5 (ddt(alpha, rho, Theta) + div(alphaRhoPhi, Theta)
        //      - Sp(ddt(alpha, rho) + div(alphaRhoPhi), Theta))
        // - laplacian(kappa, Theta)
        // == -SuSp(PsCoeff tr(grad U), Theta) + tau && grad(U) + Sp(-gammaCoeff)
        //    + Sp(-J1) + Sp(J2/(Theta + ThetaSmall))
        // alpha here is the local max(alpha, 0), whose old time is itself.
        const fv::GradScheme gs = schemes_.grad("grad(" + tn + ")");
        fv::fvScalarMatrix M =
            fv::fvm::div(*ph.alphaRhoPhi, Theta, schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + tn + ")"), gs);
        {
            const RDt rt = rdt();
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* r0 = ph.rho0.data();
            const scalar* t0 = Theta.oldTime().data();
            const Array<scalar> divARP = fv::fvc::surfaceIntegrate(*ph.alphaRhoPhi);
            const scalar* dv = divARP.data();
            const scalar* th = Theta.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar al = a(c, false), r = rho(c, false);
                    D[c] = rt[c] * al * r * V + D[c];
                    S[c] = rt[c] * al * r0[c] * t0[c] * V + S[c];
                    // - fvc::Sp(ddt(alpha, rho) + div(alphaRhoPhi), Theta)
                    const scalar x = rt[c] * (al * r - al * r0[c]) + dv[c] / V;
                    S[c] += V * (x * th[c]);
                });
        }
        M.scale(scalar(1.5));
        {
            fv::volScalarField& kap = kappa;
            M -= fv::fvm::laplacian(kap, Theta, schemes_.laplacian("laplacian(kappa,Theta)"), gs);
        }
        {
            // The right-hand side as its own matrix (diagonal and source only),
            // then M -= it.
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* su = susp.data();
            const scalar* tg = tauG.data();
            const scalar* sg = spG.data();
            const scalar* s1 = spJ1.data();
            const scalar* s2 = spJ2.data();
            const scalar* th = Theta.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar mn = su[c] < 0 ? su[c] : scalar(0);
                    const scalar mx = su[c] > 0 ? su[c] : scalar(0);
                    scalar bD = -(V * mx);
                    scalar bS = -(-(V * mn * th[c]));
                    bS -= V * tg[c];
                    bD += V * sg[c];
                    bD += V * s1[c];
                    bD += V * s2[c];
                    D[c] -= bD;
                    S[c] -= bS;
                });
        }
        if (!fvOptions_->empty()) fvOptions_->addSup(M);
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", tn, finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        fvOptions_->constrain(M);
        logSolve(M.solve(linearSolver(finalIter ? tn + "Final" : tn)));
        fvOptions_->correct(Theta);
    }  // !equilibrium
    {
        // Theta.max(0), Theta.min(100), cells and boundary faces.
        scalar* ti = Theta.internal().data();
        scalar* tb = Theta.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = minS(maxS(ti[c], scalar(0)), scalar(100)); });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = minS(maxS(tb[b], scalar(0)), scalar(100)); });
        Theta.updateGhosts();
    }

    // nut, lambda from the new Theta; the frictional viscosity
    // (JohnsonJackson 0.5 (pf/rho) sin(phi); Schaeffer see schaefferNu);
    // nut = min(nut, maxNut) + min(nuFric, maxNut - nut).
    {
        const SP th = rd(Theta);
        const SP ar = rd(*ph.alpha);
        const SW fr = wr(m.nuFric());
        const scalar sinPhi = std::sin(kc.phi);
        Array<scalar> nfI, nfB;
        // (JohnsonJacksonSchaeffer: JohnsonJackson's pressure, Schaeffer's nu.)
        const bool schaeffer = kc.fric == 1 || kc.fric == 2;
        if (schaeffer) schaefferNu(ctx, kc, *ph.alpha, *ph.thermo->rhoField(), *ph.U, gradU, nfI, nfB);
        const scalar* sfi = schaeffer ? nfI.data() : nullptr;
        const scalar* sfb = schaeffer ? nfB.data() : nullptr;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                scalar n = ktNu(kc, a(k, b), th(k, b), g0(k, b), dd(k, b));
                lamW(k, b) = ktLambda(kc, a(k, b), sqrtS(th(k, b)), g0(k, b), dd(k, b));
                scalar nf;
                if (sfi) {
                    nf = b ? sfb[k] : sfi[k];
                } else {
                    const scalar pf = ktPf(kc, ar(k, b));
                    nf = scalar(0.5) * (pf / rho(k, b)) * sinPhi;
                }
                n = minS(n, kc.maxNut);
                nf = minS(nf, kc.maxNut - n);
                fr(k, b) = nf;
                nutW(k, b) = n + nf;
            });
    }
    m.fixNutPatchValues();
    nut.updateGhosts();
}

void TwoPhaseEulerSolver::equilibriumTheta(int i, const fv::volScalarField& alpha, const fv::volScalarField& gs0,
                                           const fv::volScalarField& da, const fv::volTensorField& gradU) {
    // kineticTheoryModel equilibrium on (dissipation = production, Eq. 4.14):
    // K1 = 2 (1 + e) rho g0, K3 = 0.5 da rho (sqrt(pi)/(3 (3 - e)) (1 + 0.4
    // (1 + e) (3e - 1) alpha g0) + 1.6 alpha g0 (1 + e)/sqrt(pi)), K2 = 4 da
    // rho (1 + e) alpha g0/(3 sqrt(pi)) - 2 K3/3, K4 = 12 (1 - e^2) rho g0
    // /(da sqrt(pi)), trD = alpha/(alpha + residualAlpha) div(phi), t1 = K1
    // alpha + rho, Theta = sqr((-t1 trD + sqrt(t1^2 trD^2 + 4 K4 alpha (2 K3
    // tr(D & D) + K2 trD^2)))/(2 max(alpha, residualAlpha) K4)), assigned to
    // Theta (fixed-value patches keep theirs; div(phi) on the boundary is
    // the cell's); then kappa from it.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label ni = ctx.nInternalFaces();
    const label* own = v.m.owner;
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    auto& m = dynamic_cast<models::KineticTheory&>(*ph.turbulence);
    const KtCoeffs kc = ktCoeffs(m);
    fv::volScalarField& Theta = m.Theta();
    m.gs0().internal() = gs0.internal().clone();
    m.gs0().boundary() = gs0.boundary().clone();
    const SP a = rd(alpha);
    const SP g0 = rd(gs0);
    const SP dd = rd(da);
    const SP rho = rd(*ph.thermo->rhoField());
    const Array<scalar> divPhi = fv::fvc::surfaceIntegrate(*ph.phi);
    const scalar* dp = divPhi.data();
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    fv::volScalarField th = calculated(ctx, "Theta");
    {
        const SW o = wr(th);
        const scalar e = kc.e, res = kc.residualAlpha;
        const scalar e1 = scalar(1) + e;
        const scalar c3 = ktSqrtPi / (3 * (scalar(3.0) - e));
        const scalar k34 = (scalar(0.4) * e1) * (3 * e - scalar(1));
        const scalar c4 = 12 * (scalar(1) - sqrS(e));
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar al = a(k, b), r = rho(k, b), gc = g0(k, b), d = dd(k, b);
                const Tensor& G = b ? gb[k] : gi[k];
                const label cc = b ? own[ni + k] : k;
                const scalar dv = dp[cc] / v.m.V[cc];  // surfaceIntegrate: the face sum
                const scalar K1 = (2 * e1) * r * gc;
                const scalar K3 =
                    (scalar(0.5) * d) * r * (c3 * (scalar(1) + k34 * al * gc) + scalar(1.6) * al * gc * e1 / ktSqrtPi);
                const scalar K2 = (4 * d) * r * e1 * al * gc / (3 * ktSqrtPi) - 2 * K3 / scalar(3.0);
                const scalar K4 = c4 * r * gc / (d * ktSqrtPi);
                const scalar trD = (al / (al + res)) * dv;
                const scalar tr2D = sqrS(trD);
                const scalar Dxx = G.xx, Dyy = G.yy, Dzz = G.zz;
                const scalar Dxy = scalar(0.5) * (G.xy + G.yx);
                const scalar Dxz = scalar(0.5) * (G.xz + G.zx);
                const scalar Dyz = scalar(0.5) * (G.yz + G.zy);
                const scalar txx = (Dxx * Dxx + Dxy * Dxy) + Dxz * Dxz;
                const scalar tyy = (Dxy * Dxy + Dyy * Dyy) + Dyz * Dyz;
                const scalar tzz = (Dxz * Dxz + Dyz * Dyz) + Dzz * Dzz;
                const scalar trD2 = (txx + tyy) + tzz;
                const scalar t1 = K1 * al + r;
                const scalar l1 = (-t1) * trD;
                const scalar l2 = sqrS(t1) * tr2D;
                const scalar l3 = (scalar(4.0) * K4) * al * ((2 * K3) * trD2 + K2 * tr2D);
                o(k, b) = sqrS((l1 + sqrtS(l2 + l3)) / ((2 * maxS(al, res)) * K4));
            });
    }
    Theta.setInternal(th.internal());
    assignBoundaryLike(Theta, Theta.boundary().data(), th.boundary());
    {
        const SP t = rd(Theta);
        const SW o = wr(m.kappa());
        cellsAndFaces(
            ctx,
            VELA_LAMBDA(label k, bool b) { o(k, b) = ktKappa(kc, a(k, b), t(k, b), g0(k, b), rho(k, b), dd(k, b)); });
    }
}

void TwoPhaseEulerSolver::kineticTheoryStress(int i, fv::fvVectorMatrix& M) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    auto& m = dynamic_cast<models::KineticTheory&>(*ph.turbulence);
    fv::volVectorField& U = *ph.U;
    const std::string un = U.name();
    const std::string rn = "thermo:rho." + ph.name;
    const std::string gname = "(" + rn + "*" + m.nut().name() + ")";
    const fv::GradScheme gs = schemes_.grad("grad(" + un + ")");
    (void)schemes_.div("div(((" + gname + "*dev2(T(grad(" + un + "))))+(((" + rn + "*" + m.lambda().name() + ")*div(" +
                       ph.phi->name() + "))*I)))");
    fv::volScalarField gamma = calculated(ctx, gname);
    fv::volScalarField bulk = calculated(ctx, "bulk");
    {
        const auto divPhi = fv::fvc::div(*ph.phi);
        const SP r = rd(*ph.thermo->rhoField());
        const SP n = rd(m.nut());
        const SP l = rd(m.lambda());
        const SP dp = rd(divPhi);
        const SW o = wr(gamma);
        const SW ob = wr(bulk);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                o(k, b) = r(k, b) * n(k, b);
                ob(k, b) = r(k, b) * l(k, b) * dp(k, b);
            });
    }
    const auto gradUp = fv::fvc::gradShared(U, gs);
    const fv::volTensorField& gradU = *gradUp;
    fv::volTensorField tau(ctx, "tau", Tensor{}, "calculated");
    {
        const scalar* mi = gamma.internal().data();
        const scalar* mb = gamma.boundary().data();
        const scalar* bi = bulk.internal().data();
        const scalar* bb = bulk.boundary().data();
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        const auto f = [] VELA_HD(scalar mu, scalar bk, const Tensor& g) {
            Tensor t = muDev2T(mu, g);
            t.xx = t.xx + bk;
            t.yy = t.yy + bk;
            t.zz = t.zz + bk;
            return t;
        };
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = f(mi[c], bi[c], gi[c]); });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = f(mb[b], bb[b], gb[b]); });
    }
    auto divTau = fv::fvc::div(tau);
    fv::fvVectorMatrix L = -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gname + "," + un + ")"), gs);
    L.addSource(divTau.internal(), 1);
    M += L;
}

void TwoPhaseEulerSolver::updateTurbulenceInputs(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.alphaRho) return;
    {
        const SP a = rd(*ph.alpha);
        const SP r = rd(*ph.thermo->rhoField());
        const SW o = wr(*ph.alphaRho);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * r(k, b); });
    }
    phaseNu(i, *ph.nu);
}

void TwoPhaseEulerSolver::phaseNuEff(int i, fv::volScalarField& o) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const fv::volScalarField* nut = ph.turbulence ? ph.turbulence->findField("nut") : nullptr;
    const SP mu = rd(ph.thermo->mu());
    const SP r = rd(*ph.thermo->rhoField());
    const SW w = wr(o);
    if (!nut) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = mu(k, b) / r(k, b); });
        return;
    }
    const SP n = rd(*nut);
    const auto* cg = dynamic_cast<const models::PhaseKEpsilon*>(ph.turbulence.get());
    if (cg && !cg->lahey()) {
        // continuousGasKEpsilon::nuEff: blend nut + (1 - blend) rhoEff
        // nutEff/rho + nu, blend = clamp((alpha - 0.5)/(alphaInversion -
        // 0.5), 0, 1), rhoEff = rho + (Cvm + 3/20) rho_other.
        const SP ne = rd(*cg->nutEff());
        const SP a = rd(*ph.alpha);
        const SP ro = rd(*phases_[static_cast<std::size_t>(1 - i)].thermo->rhoField());
        const scalar aInv = cg->alphaInversion();
        if (vmLamb_[static_cast<std::size_t>(i)])
            throw std::runtime_error("continuousGasKEqn with Lamb virtual mass is not implemented");
        const scalar Cvm = Cvm_[static_cast<std::size_t>(i)];
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                const scalar blend = maxS(minS((a(k, b) - scalar(0.5)) / (aInv - scalar(0.5)), scalar(1)), scalar(0));
                const scalar rhoEff = r(k, b) + (Cvm + scalar(3.0) / scalar(20.0)) * ro(k, b);
                w(k, b) = blend * n(k, b) + (scalar(1.0) - blend) * rhoEff * ne(k, b) / r(k, b) + mu(k, b) / r(k, b);
            });
        return;
    }
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = n(k, b) + mu(k, b) / r(k, b); });
}

void TwoPhaseEulerSolver::phaseMut(int i, fv::volScalarField& o) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const fv::volScalarField* nut = ph.turbulence ? ph.turbulence->findField("nut") : nullptr;
    const SW w = wr(o);
    if (!nut) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = 0; });
        return;
    }
    const SP n = rd(*nut);
    const SP r = rd(*ph.thermo->rhoField());
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = r(k, b) * n(k, b); });
}

// ============================================================ mixtureKEpsilon

namespace {

// dev(twoSymm(g)) && g, as the RAS models form it.
VELA_HD inline scalar devTwoSymmDdot(const Tensor& g) {
    Tensor t = g + transpose(g);
    const scalar d = tr(t) / scalar(3);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    scalar s = 0;
    for (int i = 0; i < 9; ++i) s += t[i] * g[i];
    return s;
}

models::MixtureKEpsilon& mixtureModel(const std::unique_ptr<models::IncompressibleMomentumTransport>& t) {
    auto* m = dynamic_cast<models::MixtureKEpsilon*>(t.get());
    if (!m) throw std::logic_error("mixtureKEpsilon: phase model missing");
    return *m;
}

// OpenFOAM's field = value: assignable boundary faces take the new values
// (fixed-value patches keep theirs), then the conditions are evaluated.
void assignField(fv::volScalarField& f, const fv::volScalarField& x) {
    f.internal() = x.internal().clone();
    assignBoundaryLike(f, f.boundary().data(), x.boundary());
    f.correctBoundaryConditions();
}

// OpenFOAM's field == value: every boundary face takes the new value, fixed
// values included.
void forceField(fv::volScalarField& f, const fv::volScalarField& x) {
    f.internal() = x.internal().clone();
    f.boundary() = x.boundary().clone();
    for (label i = 0; i < f.nPatches(); ++i) models::EddyViscosity::fixPatchValues(f, i);
    f.updateGhosts();
}

}  // namespace

void TwoPhaseEulerSolver::mixtureCt2(fv::volScalarField& out) {
    // beta = (6 Cmu/(4 sqrt(3/2))) Kd/rho_l (k_l/epsilon_l)
    // Ct0 = (3 + beta)/(1 + beta + 2 rho_g/rho_l)
    // fAlphad = (180 + (-4.71e3 + 4.26e4 alpha_g) alpha_g) alpha_g
    const fv::FvContext& ctx = *ctx_;
    models::MixtureKEpsilon& ml = mixtureModel(phases_[1].turbulence);
    fv::volScalarField Kd = calculated(ctx, "Kd");
    dragCoefficient(Kd);
    const scalar coef = scalar(6) * ml.Cmu() / (scalar(4) * std::sqrt(scalar(3.0) / scalar(2.0)));
    const SP K = rd(Kd);
    const SP rl = rd(*phases_[1].thermo->rhoField());
    const SP rg = rd(*phases_[0].thermo->rhoField());
    const SP kl = rd(ml.kRef());
    const SP el = rd(ml.epsilonRef());
    const SP ag = rd(*phases_[0].alpha);
    const SW o = wr(out);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar beta = coef * K(k, b) / rl(k, b) * (kl(k, b) / el(k, b));
            const scalar Ct0 = (scalar(3) + beta) / (scalar(1) + beta + scalar(2) * rg(k, b) / rl(k, b));
            const scalar a = ag(k, b);
            const scalar fAlphad = (scalar(180) + (scalar(-4.71e3) + scalar(4.26e4) * a) * a) * a;
            const scalar x = scalar(1) + (Ct0 - scalar(1)) * std::exp(-fAlphad);
            o(k, b) = x * x;
        });
}

void TwoPhaseEulerSolver::mixtureBubbleG(Array<scalar>& out) const {
    // Cp alpha_l rho_l (|Ur|^3 + (CdRe nu_l/d_g)^(4/3) |Ur|^(5/3)) alpha_g/d_g,
    // CdRe of the (gas in liquid) drag model (SchillerNaumann).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const Phase& pg = phases_[0];
    const Phase& pl = phases_[1];
    const models::MixtureKEpsilon& ml = mixtureModel(pl.turbulence);
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nul = calculated(ctx, "nu");
    phaseDiameter(0, d);
    phaseNu(1, nul);
    const scalar* dd = d.internal().data();
    const scalar* nu = nul.internal().data();
    const scalar* al = pl.alpha->internal().data();
    const scalar* ag = pg.alpha->internal().data();
    const scalar* rl = pl.thermo->rhoField()->internal().data();
    const Vec3* Ul = pl.U->internal().data();
    const Vec3* Ug = pg.U->internal().data();
    const scalar resRe = drag_[0].residualRe;
    const scalar Cp = ml.Cp();
    out = Array<scalar>(nc);
    scalar* o = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar magUr = magV(Ul[c] - Ug[c]);
            // SchillerNaumann CdRe from the pair Re = |Ur| d_g/nu_l.
            const scalar Re = magV(Ug[c] - Ul[c]) * dd[c] / nu[c];
            const scalar neg = Re - scalar(1000) < 0 ? scalar(1) : scalar(0);
            const scalar pos0 = Re - scalar(1000) >= 0 ? scalar(1) : scalar(0);
            const scalar CdRe = neg * scalar(24.0) * (scalar(1.0) + scalar(0.15) * powS(Re, scalar(0.687))) +
                                pos0 * scalar(0.44) * maxS(Re, resRe);
            const scalar ur3 = magUr * magUr * magUr;
            const scalar t =
                ur3 + powS(CdRe * nu[c] / dd[c], scalar(4.0) / scalar(3.0)) * powS(magUr, scalar(5.0) / scalar(3.0));
            o[c] = Cp * al[c] * rl[c] * t * ag[c] / dd[c];
        });
}

void TwoPhaseEulerSolver::correctMixtureKEpsilon(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    Phase& pg = phases_[0];
    Phase& pl = phases_[1];
    models::MixtureKEpsilon& mg = mixtureModel(pg.turbulence);
    models::MixtureKEpsilon& ml = mixtureModel(pl.turbulence);
    MixtureTurbulence& mx = mixture_;
    if (vmLamb_[0]) throw std::runtime_error("mixtureKEpsilon with Lamb virtual mass is not implemented");
    const scalar Cvm = Cvm_[0];
    const auto rhoEffs = [&](fv::volScalarField& rlE, fv::volScalarField& rgE) {
        const SP rl = rd(*pl.thermo->rhoField());
        const SP rg = rd(*pg.thermo->rhoField());
        const SW a = wr(rlE);
        const SW b = wr(rgE);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool bf) {
                a(k, bf) = rl(k, bf);
                b(k, bf) = rg(k, bf) + Cvm * rl(k, bf);
            });
    };
    fv::volScalarField rlE = calculated(ctx, "rholEff");
    fv::volScalarField rgE = calculated(ctx, "rhogEff");
    rhoEffs(rlE, rgE);
    const SP al = rd(*pl.alpha);
    const SP ag = rd(*pg.alpha);
    const SP rlp = rd(rlE);
    const SP rgp = rd(rgE);
    // rhom = alpha_l rholEff + alpha_g rhogEff
    const auto computeRhom = [&](fv::volScalarField& r) {
        const SW o = wr(r);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = al(k, b) * rlp(k, b) + ag(k, b) * rgp(k, b); });
    };
    // mix(fc, fd) = (alpha_l rholEff fc + alpha_g rhogEff fd)/rhom
    const auto mix = [&](const fv::volScalarField& fc, const fv::volScalarField& fd, fv::volScalarField& o) {
        const SP c = rd(fc);
        const SP d = rd(fd);
        const SP rm = rd(*mx.rhom);
        const SW w = wr(o);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                w(k, b) = (al(k, b) * rlp(k, b) * c(k, b) + ag(k, b) * rgp(k, b) * d(k, b)) / rm(k, b);
            });
    };
    // mixU(fc, fd) = (alpha_l rholEff fc + alpha_g rhogEff Ct2 fd)
    //               /(alpha_l rholEff + alpha_g rhogEff Ct2)
    const auto mixU = [&](const fv::volScalarField& fc, const fv::volScalarField& fd, fv::volScalarField& o) {
        const SP c = rd(fc);
        const SP d = rd(fd);
        const SP ct = rd(*mx.Ct2);
        const SW w = wr(o);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar x = al(k, b) * rlp(k, b);
                const scalar y = ag(k, b) * rgp(k, b) * ct(k, b);
                w(k, b) = (x * c(k, b) + y * d(k, b)) / (x + y);
            });
    };

    // initMixtureFields
    if (!mx.initialised) {
        mx.initialised = true;
        mx.Ct2 = std::make_unique<fv::volScalarField>(calculated(ctx, "Ct2"));
        mixtureCt2(*mx.Ct2);
        mx.rhom = std::make_unique<fv::volScalarField>(calculated(ctx, "rhom"));
        computeRhom(*mx.rhom);
        // km and epsilonm with the inletOutlet values of the liquid's k and
        // epsilon (correctInletOutlet).
        for (int f = 0; f < 2; ++f) {
            fv::volScalarField& m = f == 0 ? *mx.km : *mx.epsm;
            const fv::volScalarField& ref = f == 0 ? ml.kRef() : ml.epsilonRef();
            for (label i = 0; i < m.nPatches(); ++i) {
                auto* a = dynamic_cast<fv::MixedPatchField<scalar>*>(&m.patchField(i));
                const auto* b = dynamic_cast<const fv::MixedPatchField<scalar>*>(&ref.patchField(i));
                using K = fv::MixedPatchField<scalar>::Kind;
                if (a && b && a->kind() == K::inletOutlet && b->kind() == K::inletOutlet && a->size() > 0)
                    a->refValue() = b->refValue().clone();
            }
        }
    }
    computeRhom(*mx.rhom);

    // Mixture flux phim = mixFlux(phi_l, phi_g)
    {
        const auto alf = fv::fvc::interpolate(*pl.alpha);
        const auto agf = fv::fvc::interpolate(*pg.alpha);
        const auto rlf = fv::fvc::interpolate(rlE);
        const auto rgf = fv::fvc::interpolate(rgE);
        const auto ctf = fv::fvc::interpolate(*mx.Ct2);
        const scalar* a = alf.values().data();
        const scalar* b = agf.values().data();
        const scalar* x = rlf.values().data();
        const scalar* y = rgf.values().data();
        const scalar* ct = ctf.values().data();
        const scalar* fl = pl.phi->values().data();
        const scalar* fg = pg.phi->values().data();
        scalar* o = mx.phim->values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const scalar ax = a[f] * x[f];
                const scalar by = b[f] * y[f] * ct[f];
                o[f] = (ax * fl[f] + by * fg[f]) / (ax + by);
            });
    }
    // Mixture velocity divergence divUm = mixU(div(phi_l), div(phi_g))
    fv::volScalarField divUm = calculated(ctx, "divUm");
    {
        const auto dl = fv::fvc::div(*pl.phi);
        const auto dg = fv::fvc::div(*pg.phi);
        mixU(dl, dg, divUm);
    }
    // Production of each phase, with the wall functions' values in the
    // wall cells (k and epsilon boundaries updated).
    const auto production = [&](models::MixtureKEpsilon& m, const fv::volVectorField& U, fv::volScalarField& G) {
        const auto gradU = fv::fvc::grad(U, schemes_.grad("grad(" + U.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* nu = m.nutRef().internal().data();
        scalar* g = G.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { g[c] = nu[c] * devTwoSymmDdot(gu[c]); });
        Array<scalar> Gi = G.internal().clone();
        m.epsilonWallFunction(Gi);
        G.internal() = std::move(Gi);
    };
    for (Phase* ph : {&pl, &pg}) ph->turbulence->correctViscosity();
    fv::volScalarField Gc = calculated(ctx, "Gc");
    fv::volScalarField Gd = calculated(ctx, "Gd");
    production(ml, *pl.U, Gc);
    production(mg, *pg.U, Gd);
    fv::volScalarField Gm = calculated(ctx, "Gm");
    mix(Gc, Gd, Gm);
    fv::volScalarField nutm = calculated(ctx, "nutm");
    mixU(ml.nutRef(), mg.nutRef(), nutm);
    // km == mix(k_l, k_g), epsilonm == mix(epsilon_l, epsilon_g), bounded.
    fv::volScalarField& km = *mx.km;
    fv::volScalarField& epsm = *mx.epsm;
    const bool firstStep = km.nOldTimes() == 0;
    {
        fv::volScalarField t = calculated(ctx, "t");
        mix(ml.kRef(), mg.kRef(), t);
        forceField(km, t);
        ml.bound(km, ml.kMin());
        mix(ml.epsilonRef(), mg.epsilonRef(), t);
        forceField(epsm, t);
        ml.bound(epsm, ml.epsilonMin());
    }
    // OpenFOAM creates the mixture fields in the first correct: their old
    // time is their value when the equations first ask for it.
    if (firstStep) {
        km.storeOldTime();
        epsm.storeOldTime();
    }
    Array<scalar> bubbleG;
    mixtureBubbleG(bubbleG);
    const scalar* bg = bubbleG.data();
    const scalar* rm = mx.rhom->internal().data();
    const double dt = time_->deltaT(), dt0 = time_->deltaT0();
    const auto equation = [&](fv::volScalarField& psi, scalar sigma) {
        const std::string n = psi.name();
        fv::volScalarField D = calculated(ctx, n == "km" ? "DkEff" : "DepsilonEff");
        {
            const SP nm = rd(nutm);
            const SW o = wr(D);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = nm(k, b) / sigma; });
        }
        const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
        fv::fvScalarMatrix M =
            fv::fvm::ddt(psi, static_cast<scalar>(dt), schemes_.ddt("ddt(" + n + ")"), static_cast<scalar>(dt0));
        M += fv::fvm::div(*mx.phim, psi, schemes_.div("div(phim," + n + ")"), gs);
        {
            const auto dp = fv::fvc::div(*mx.phim);
            Array<scalar> sp = dp.internal().clone();
            scalar* s = sp.data();
            parallel_for(nc, VELA_LAMBDA(label c) { s[c] = -s[c]; });
            M.addSp(sp);
        }
        M -= fv::fvm::laplacian(D, psi, schemes_.laplacian("laplacian(" + D.name() + "," + n + ")"), gs);
        return M;
    };
    // Dissipation equation.
    {
        fv::fvScalarMatrix M = equation(epsm, mg.sigmaEps());
        const scalar C1 = mg.C1(), C2 = mg.C2(), C3 = mg.C3();
        const scalar* g = Gm.internal().data();
        const scalar* e = epsm.internal().data();
        const scalar* k = km.internal().data();
        const scalar* du = divUm.internal().data();
        Array<scalar> su(nc), susp(nc), sp(nc), src(nc);
        scalar* a = su.data();
        scalar* b = susp.data();
        scalar* c2 = sp.data();
        scalar* d = src.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = C1 * g[c] * e[c] / k[c];
                b[c] = scalar(2.0) / scalar(3.0) * C1 * du[c];
                c2[c] = C2 * e[c] / k[c];
                d[c] = C3 * e[c] * bg[c] / (rm[c] * k[c]);
            });
        M.addSource(su, 1);
        M.addSuSp(susp);
        M.addSp(sp);
        M.addSource(src, 1);
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", "epsilonm", finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        logSolve(M.solve(linearSolver(finalIter ? "epsilonmFinal" : "epsilonm")));
        ml.bound(epsm, ml.epsilonMin());
    }
    // Turbulent kinetic energy equation.
    {
        fv::fvScalarMatrix M = equation(km, mg.sigmak());
        const scalar* g = Gm.internal().data();
        const scalar* e = epsm.internal().data();
        const scalar* k = km.internal().data();
        const scalar* du = divUm.internal().data();
        Array<scalar> su(nc), susp(nc), sp(nc), src(nc);
        scalar* a = su.data();
        scalar* b = susp.data();
        scalar* c2 = sp.data();
        scalar* d = src.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = g[c];
                b[c] = scalar(2.0) / scalar(3.0) * du[c];
                c2[c] = e[c] / k[c];
                d[c] = bg[c] / rm[c];
            });
        M.addSource(su, 1);
        M.addSuSp(susp);
        M.addSp(sp);
        M.addSource(src, 1);
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", "km", finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        logSolve(M.solve(linearSolver(finalIter ? "kmFinal" : "km")));
        ml.bound(km, ml.kMin());
        km.correctBoundaryConditions();
    }
    // The phases' fields: k_l = Cc2 km, epsilon_l = Cc2 epsilonm with
    // Cc2 = rhom/(alpha_l rholEff + alpha_g rhogEff Ct2); then Ct2 anew and
    // k_g = Ct2 k_l, epsilon_g = Ct2 epsilon_l, nut_g = Ct2 (nu_l/nu_g) nut_l.
    fv::volScalarField Cc2 = calculated(ctx, "Cc2");
    {
        const SP rmp = rd(*mx.rhom);
        const SP ct = rd(*mx.Ct2);
        const SW o = wr(Cc2);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                o(k, b) = rmp(k, b) / (al(k, b) * rlp(k, b) + ag(k, b) * rgp(k, b) * ct(k, b));
            });
    }
    const auto product = [&](const fv::volScalarField& a, const fv::volScalarField& b, fv::volScalarField& o) {
        const SP x = rd(a);
        const SP y = rd(b);
        const SW w = wr(o);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { w(k, bf) = x(k, bf) * y(k, bf); });
    };
    fv::volScalarField t = calculated(ctx, "t");
    product(Cc2, km, t);
    assignField(ml.kRef(), t);
    product(Cc2, epsm, t);
    assignField(ml.epsilonRef(), t);
    ml.correctNut();
    mixtureCt2(*mx.Ct2);
    product(*mx.Ct2, ml.kRef(), t);
    assignField(mg.kRef(), t);
    product(*mx.Ct2, ml.epsilonRef(), t);
    assignField(mg.epsilonRef(), t);
    {
        fv::volScalarField nul = calculated(ctx, "nul");
        fv::volScalarField nug = calculated(ctx, "nug");
        phaseNu(1, nul);
        phaseNu(0, nug);
        const SP ct = rd(*mx.Ct2);
        const SP a = rd(nul);
        const SP b = rd(nug);
        const SP n = rd(ml.nutRef());
        const SW o = wr(t);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = ct(k, bf) * (a(k, bf) / b(k, bf)) * n(k, bf); });
        fv::volScalarField& nutg = mg.nutRef();
        nutg.internal() = t.internal().clone();
        assignBoundaryLike(nutg, nutg.boundary().data(), t.boundary());
        nutg.updateGhosts();
        mg.updateNuEff();
    }
}

void TwoPhaseEulerSolver::blending(int model, fv::volScalarField& f1, fv::volScalarField& f2) const {
    // linear: f1 from phase 1's fraction and limits, f2 from phase 2's.
    const Blending& bl = blending_[static_cast<std::size_t>(model)];
    if (bl.none) {
        const scalar c1 = bl.f1, c2 = bl.f2;
        const SW o1 = wr(f1);
        const SW o2 = wr(f2);
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                o1(k, b) = c1;
                o2(k, b) = c2;
            });
        return;
    }
    const scalar mf1 = bl.maxFull[0], mp1 = bl.maxPart[0], mf2 = bl.maxFull[1], mp2 = bl.maxPart[1];
    const SP a1 = rd(*phases_[0].alpha);
    const SP a2 = rd(*phases_[1].alpha);
    const SW o1 = wr(f1);
    const SW o2 = wr(f2);
    if (bl.hyperbolic) {
        // reacting: f1 = (1 + tanh((4/s)(alpha2 - minContinuousAlpha2)))/2,
        // f2 the same of phase 1; twoPhaseEulerFoam: f1 from (alpha1 -
        // maxDispersedAlpha1), f2 from (maxDispersedAlpha2 - alpha2).
        const scalar c = scalar(4) / bl.scale;
        const bool re = reacting_;
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                const scalar x1 = re ? a2(k, b) - mf2 : a1(k, b) - mf1;
                const scalar x2 = re ? a1(k, b) - mf1 : mf2 - a2(k, b);
                o1(k, b) = (scalar(1) + std::tanh(c * x1)) / scalar(2);
                o2(k, b) = (scalar(1) + std::tanh(c * x2)) / scalar(2);
            });
        return;
    }
    if (reacting_) {
        // reactingEulerFoam: f1 (the "1 in 2" weight) from phase 2's
        // continuous limits, f2 from phase 1's.
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                o1(k, b) = minS(maxS((a2(k, b) - mp2) / (mf2 - mp2 + kSmallValue), scalar(0)), scalar(1));
                o2(k, b) = minS(maxS((a1(k, b) - mp1) / (mf1 - mp1 + kSmallValue), scalar(0)), scalar(1));
            });
        return;
    }
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            o1(k, b) = minS(maxS((a1(k, b) - mf1) / (mp1 - mf1 + kSmallValue), scalar(0)), scalar(1));
            o2(k, b) = minS(maxS((mp2 - a2(k, b)) / (mp2 - mf2 + kSmallValue), scalar(0)), scalar(1));
        });
}

void TwoPhaseEulerSolver::dispersedDrag(int disp, fv::volScalarField& K) const { dragOrCdRe(disp, K, false); }

void TwoPhaseEulerSolver::dispersedCdRe(int disp, fv::volScalarField& CdRe) const { dragOrCdRe(disp, CdRe, true); }

void TwoPhaseEulerSolver::dragOrCdRe(int disp, fv::volScalarField& K, bool cdReOnly) const {
    dragOrCdRe(disp, 1 - disp, drag_[static_cast<std::size_t>(disp)], aspect_[static_cast<std::size_t>(disp)], sigma_,
               K, cdReOnly ? 1 : 0);
}

void TwoPhaseEulerSolver::dragOrCdRe(int disp, int cont, const DragModel& dm, const AspectModel& am, scalar sigma,
                                     fv::volScalarField& K, int mode) const {
    const bool cdReOnly = mode == 1, kiOnly = mode == 2;
    if (dm.type == 14) {
        if (cdReOnly)
            io::refuse("AttouFerschneiderCdRe",
                       "the AttouFerschneider drag model defines no drag coefficient (OpenFOAM v1912 stops with "
                       "\"Not implemented\"), so models that need CdRe (turbulent dispersion Burns/Gosman, "
                       "mixtureKEpsilon) cannot use it");
        attouFerschneiderK(dm, disp, cont, K);
        return;
    }
    // dragModel: Ki = 0.75 CdRe Cs rho_c nu_c/d^2 (Cs the swarm correction,
    // 1 without one), K = max(alpha_d, residualAlpha_d) Ki; CdRe per model
    // with Re = |Ur| d/nu_c (the v1912 expressions, in their operation
    // order).
    const fv::FvContext& ctx = *ctx_;
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    const int type = dm.type;
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseDiameter(disp, d);
    phaseNu(cont, nuc);
    // Eotvos number (IshiiZuber, Tomiyama models) and aspect ratio
    // (TomiyamaAnalytic) of the pair.
    fv::volScalarField Eo = calculated(ctx, "Eo");
    fv::volScalarField E = calculated(ctx, "E");
    if (type == 6 || type == 9 || type == 10 || type == 11) eotvos(disp, cont, sigma, d, Eo);
    if (type == 9) aspectRatio(am, disp, cont, sigma, E);
    const SP dd = rd(d);
    const SP nu = rd(nuc);
    const SP rc = rd(*pc.thermo->rhoField());
    const SP mud = rd(pd.thermo->mu());
    const SP muc = rd(pc.thermo->mu());
    const SP eo = rd(Eo);
    const SP ee = rd(E);
    const SP ad = rd(*pd.alpha);
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    const scalar resA = pd.residualAlpha, resAc = pc.residualAlpha;
    const scalar resRe = dm.residualRe, resEo = dm.residualEo, resE = dm.residualE, Acoef = dm.A;
    const bool swarm = dm.swarm;
    const scalar swResA = dm.swarmResidualAlpha, swL = dm.swarmL;
    const SP ac = rd(*pc.alpha);
    const SW o = wr(K);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar magUr = magV(Ud(k, b) - Uc(k, b));
            const scalar Re = magUr * dd(k, b) / nu(k, b);
            const auto step = [](bool x) { return x ? scalar(1) : scalar(0); };
            // Ergun: 4/3 (150 max(1 - alpha_c, ra_c)/max(alpha_c, ra_c) + 1.75 Re)
            const auto ergun = [&] {
                return (scalar(4.0) / scalar(3.0)) *
                       (scalar(150) * maxS(scalar(1) - ac(k, b), resAc) / maxS(ac(k, b), resAc) + scalar(1.75) * Re);
            };
            // WenYu: Res = alpha2 Re, alpha2 = max(1 - alpha_d, ra_c);
            // CdsRes alpha2^-3.65 max(alpha_c, ra_c)
            const auto wenYu = [&] {
                const scalar a2 = maxS(scalar(1) - ad(k, b), resAc);
                const scalar Res = a2 * Re;
                const scalar n = Res - scalar(1000) < 0 ? scalar(1) : scalar(0);
                const scalar q = Res - scalar(1000) >= 0 ? scalar(1) : scalar(0);
                const scalar CdsRes = n * scalar(24.0) * (scalar(1.0) + scalar(0.15) * powS(Res, scalar(0.687))) +
                                      q * scalar(0.44) * maxS(Res, resRe);
                return CdsRes * powS(a2, scalar(-3.65)) * maxS(ac(k, b), resAc);
            };
            // alpha2 = max(1 - alpha_d, residualAlpha_c) of the dense models.
            const scalar a2 = maxS(scalar(1) - ad(k, b), resAc);
            scalar CdRe;
            if (type == 1) {
                CdRe = ergun();
            } else if (type == 2) {
                CdRe = wenYu();
            } else if (type == 3) {
                const scalar x = ac(k, b) - scalar(0.8);
                CdRe = (x >= 0 ? scalar(1) : scalar(0)) * wenYu() + (x < 0 ? scalar(1) : scalar(0)) * ergun();
            } else if (type == 4) {
                // GidaspowSchillerNaumann
                const scalar Res = a2 * Re;
                const scalar CdsRe = step(Res - scalar(1000) < 0) * scalar(24) *
                                         (scalar(1.0) + scalar(0.15) * powS(Res, scalar(0.687))) / a2 +
                                     step(Res - scalar(1000) >= 0) * scalar(0.44) * maxS(Res, resRe);
                CdRe = CdsRe * powS(a2, scalar(-2.65)) * maxS(ac(k, b), resAc);
            } else if (type == 5) {
                // Gibilaro
                CdRe = (scalar(4.0) / scalar(3.0)) * (scalar(17.3) / a2 + scalar(0.336) * Re) * maxS(ac(k, b), resAc) *
                       powS(a2, scalar(-2.8));
            } else if (type == 6) {
                // IshiiZuber
                const scalar md = mud(k, b), mc = muc(k, b);
                const scalar muStar = (md + scalar(0.4) * mc) / (md + mc);
                const scalar muMix = mc * powS(maxS(scalar(1) - ad(k, b), scalar(1e-3)), scalar(-2.5) * muStar);
                const scalar ReM = Re * mc / muMix;
                const scalar CdReS =
                    step(scalar(1000) - ReM >= 0) * scalar(24) * (scalar(1) + scalar(0.1) * powS(ReM, scalar(0.75))) +
                    step(scalar(1000) - ReM < 0) * scalar(0.44) * ReM;
                const scalar F = maxS((mc / muMix) * sqrtS(scalar(1) - ad(k, b)), scalar(1e-3));
                const scalar Ealpha = (scalar(1) + scalar(17.67) * powS(F, scalar(0.8571428))) / (scalar(18.67) * F);
                const scalar CdReEllipse = Ealpha * scalar(0.6666) * sqrtS(eo(k, b)) * Re;
                CdRe = step(CdReEllipse - CdReS >= 0) *
                           minS(CdReEllipse, Re * sqrS(scalar(1) - ad(k, b)) * scalar(2.66667)) +
                       step(CdReEllipse - CdReS < 0) * CdReS;
            } else if (type == 7) {
                // Lain
                CdRe = step(Re - scalar(1.5) < 0) * scalar(16.0) +
                       step(Re - scalar(1.5) >= 0) * step(Re - scalar(80) < 0) * scalar(14.9) * powS(Re, scalar(0.22)) +
                       step(Re - scalar(80) >= 0) * step(Re - scalar(1500) < 0) * scalar(48) *
                           (scalar(1) - scalar(2.21) / sqrtS(maxS(Re, kSmallValue))) +
                       step(Re - scalar(1500) >= 0) * scalar(2.61) * Re;
            } else if (type == 8) {
                // SyamlalOBrien
                const scalar A = powS(a2, scalar(4.14));
                const scalar B = step(a2 - scalar(0.85) < 0) * (scalar(0.8) * powS(a2, scalar(1.28))) +
                                 step(a2 - scalar(0.85) >= 0) * powS(a2, scalar(2.65));
                const scalar Vr =
                    scalar(0.5) * (A - scalar(0.06) * Re +
                                   sqrtS(sqrS(scalar(0.06) * Re) + scalar(0.12) * Re * (scalar(2) * B - A) + sqrS(A)));
                const scalar CdsRe = sqrS(scalar(0.63) * sqrtS(Re) + scalar(4.8) * sqrtS(Vr));
                CdRe = CdsRe * maxS(ac(k, b), resAc) / sqrS(Vr);
            } else if (type == 9) {
                // TomiyamaAnalytic
                const scalar Eom = maxS(eo(k, b), resEo);
                const scalar Em = maxS(ee(k, b), resE);
                const scalar OmEsq = maxS(scalar(1) - sqrS(Em), sqrS(resE));
                const scalar rt = sqrtS(OmEsq);
                const scalar F = maxS(std::asin(rt) - Em * rt, resE) / OmEsq;
                CdRe = (scalar(8.0) / scalar(3.0)) * Eom /
                       (Eom * powS(Em, scalar(2.0) / scalar(3.0)) / OmEsq +
                        scalar(16) * powS(Em, scalar(4.0) / scalar(3.0))) /
                       sqrS(F) * maxS(Re, resRe);
            } else if (type == 10) {
                // TomiyamaCorrelated
                CdRe = maxS(Acoef * minS(scalar(1) + scalar(0.15) * powS(Re, scalar(0.687)), scalar(3)),
                            scalar(8) * eo(k, b) * Re / (scalar(3) * eo(k, b) + scalar(12)));
            } else if (type == 11) {
                // TomiyamaKataokaZunSakaguchi
                const scalar Eom = maxS(eo(k, b), resEo);
                CdRe = maxS(scalar(24) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))) / maxS(Re, resRe),
                            scalar(8) * Eom / (scalar(3) * (Eom + scalar(4.0)))) *
                       maxS(Re, resRe);
            } else if (type == 12) {
                // Beetstra (alpha1 limited by the continuous residualAlpha)
                const scalar a1 = maxS(ad(k, b), resAc);
                const scalar Res = a2 * Re;
                const scalar ResLim = maxS(Res, resRe);
                const scalar F0 = scalar(10) * a1 / sqrS(a2) + sqrS(a2) * (scalar(1) + scalar(1.5) * sqrtS(a1));
                const scalar F1 =
                    scalar(0.413) * Res / (scalar(24) * sqrS(a2)) *
                    (scalar(1.0) / a2 + scalar(3) * a1 * a2 + scalar(8.4) * powS(ResLim, scalar(-0.343))) /
                    (scalar(1) +
                     powS(scalar(10.0), scalar(3) * a1) * powS(ResLim, -(scalar(1) + scalar(4) * a1) / scalar(2.0)));
                CdRe = scalar(24) * a2 * (F0 + F1);
            } else if (type == 13) {
                // Tenneti
                const scalar a1 = maxS(ad(k, b), resAc);
                const scalar Res = a2 * Re;
                const scalar CdReIsolated =
                    step(Res - scalar(1000) < 0) * scalar(24) * (scalar(1) + scalar(0.15) * powS(Res, scalar(0.687))) +
                    step(Res - scalar(1000) >= 0) * scalar(0.44) * maxS(Res, resRe);
                const scalar a13 = a1 * sqrS(a1);
                const scalar F0 = scalar(5.81) * a1 / (a2 * sqrS(a2)) + scalar(0.48) * cbrtS(a1) / sqrS(sqrS(a2));
                const scalar F1 = a13 * Res * (scalar(0.95) + scalar(0.61) * a13 / sqrS(a2));
                CdRe = CdReIsolated + scalar(24) * sqrS(a2) * (F0 + F1);
            } else {
                const scalar neg = Re - scalar(1000) < 0 ? scalar(1) : scalar(0);
                const scalar pos0 = Re - scalar(1000) >= 0 ? scalar(1) : scalar(0);
                CdRe = neg * scalar(24.0) * (scalar(1.0) + scalar(0.15) * powS(Re, scalar(0.687))) +
                       pos0 * scalar(0.44) * maxS(Re, resRe);
            }
            if (cdReOnly) {
                o(k, b) = CdRe;
                return;
            }
            // Tomiyama swarm correction: Cs = max(alpha_c, residualAlpha)^(3 - 2 l).
            const scalar Cs = swarm ? powS(maxS(ac(k, b), swResA), scalar(3) - scalar(2) * swL) : scalar(1);
            const scalar Ki = scalar(0.75) * CdRe * Cs * rc(k, b) * nu(k, b) / sqrS(dd(k, b));
            o(k, b) = kiOnly ? Ki : maxS(ad(k, b), resA) * Ki;
        });
}

void TwoPhaseEulerSolver::attouFerschneiderK(const DragModel& dm, int a, int b, fv::volScalarField& K) const {
    // v1912 AttouFerschneider::K(), by the pair's phases:
    // gas-liquid E2 mu_g (oms/d_s)^2 R^2/max(a_g, ra_g)
    //            + E2 rho_g |U_g - U_l| (1 - a_g)/d_s R,
    //   oms = max(1 - a_g, ra_l), R = cbrt(max(a_s, ra_s)/oms);
    // gas-solid  E1 mu_g (oms/d_s)^2 R^2/max(a_g, ra_g)
    //            + E2 rho_g |U_g| (1 - a_g)/d_s R, oms = max(1 - a_g, ra_s);
    // liquid-solid E1 mu_l (max(a_s, ra_s)/d_s)^2/max(a_l, ra_l)
    //            + E2 rho_l |U_g| a_s/d_s.
    const fv::FvContext& ctx = *ctx_;
    const int g = dm.afGas, l = dm.afLiquid, so = dm.afSolid;
    const auto is = [&](int x, int y) { return (a == x && b == y) || (a == y && b == x); };
    int kind;
    if (is(g, l))
        kind = 0;
    else if (is(g, so))
        kind = 1;
    else if (is(l, so))
        kind = 2;
    else
        throw std::runtime_error("AttouFerschneider: the pair (" + phases_[static_cast<std::size_t>(a)].name + ", " +
                                 phases_[static_cast<std::size_t>(b)].name +
                                 ") does not contain two of the gas, liquid and solid phases");
    const Phase& pg = phases_[static_cast<std::size_t>(g)];
    const Phase& pl = phases_[static_cast<std::size_t>(l)];
    const Phase& ps = phases_[static_cast<std::size_t>(so)];
    fv::volScalarField ds = calculated(ctx, "d");
    phaseDiameter(so, ds);
    const SP dd = rd(ds);
    const SP ag = rd(*pg.alpha);
    const SP al = rd(*pl.alpha);
    const SP as = rd(*ps.alpha);
    const SP mug = rd(pg.thermo->mu());
    const SP mul = rd(pl.thermo->mu());
    const SP rg = rd(*pg.thermo->rhoField());
    const SP rl = rd(*pl.thermo->rhoField());
    const VP Ug = rd(*pg.U);
    const VP Ul = rd(*pl.U);
    const scalar rag = pg.residualAlpha, ral = pl.residualAlpha, ras = ps.residualAlpha;
    const scalar E1 = dm.E1, E2 = dm.E2;
    const SW o = wr(K);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool bf) {
            const scalar d = dd(k, bf), aG = ag(k, bf), aS = as(k, bf);
            if (kind == 2) {
                o(k, bf) = E1 * mul(k, bf) * sqrS(maxS(aS, ras) / d) / maxS(al(k, bf), ral) +
                           E2 * rl(k, bf) * magV(Ug(k, bf)) * aS / d;
                return;
            }
            const scalar oms = maxS(scalar(1) - aG, kind == 0 ? ral : ras);
            const scalar R = cbrtS(maxS(aS, ras) / oms);
            const scalar mag = kind == 0 ? magV(Ug(k, bf) - Ul(k, bf)) : magV(Ug(k, bf));
            o(k, bf) = (kind == 0 ? E2 : E1) * mug(k, bf) * sqrS(oms / d) * sqrS(R) / maxS(aG, rag) +
                       E2 * rg(k, bf) * mag * (scalar(1) - aG) / d * R;
        });
}

void TwoPhaseEulerSolver::aspectRatio(const AspectModel& am, int disp, int cont, scalar sigma,
                                      fv::volScalarField& E) const {
    const fv::FvContext& ctx = *ctx_;
    const SW o = wr(E);
    if (am.type <= 0) {
        // constant (E0)
        const scalar E0 = am.E0;
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = E0; });
        return;
    }
    fv::volScalarField d = calculated(ctx, "d");
    phaseDiameter(disp, d);
    if (am.type == 3) {
        // Wellek: 1/(1 + 0.163 Eo^0.757)
        fv::volScalarField Eo = calculated(ctx, "Eo");
        eotvos(disp, cont, sigma, d, Eo);
        const SP eo = rd(Eo);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                o(k, b) = scalar(1) / (scalar(1) + scalar(0.163) * powS(eo(k, b), scalar(0.757)));
            });
        return;
    }
    // VakhrushevEfremov from Ta = Re Mo^0.23, Mo = |g| nu_c (nu_c rho_c/sigma)^3;
    // Tomiyama: VakhrushevEfremov times max(1 - 0.35 y/d, 0.65).
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseNu(cont, nuc);
    const SP dd = rd(d);
    const SP nu = rd(nuc);
    const SP rc = rd(*pc.thermo->rhoField());
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    const scalar magG = magV(g_), sig = sigma;
    const bool wall = am.type == 2;
    if (wall && !yWall_) throw std::logic_error("Tomiyama aspect ratio: wall distance not initialised");
    const SP y = wall ? rd(*yWall_) : dd;
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar Re = magV(Ud(k, b) - Uc(k, b)) * dd(k, b) / nu(k, b);
            const scalar x = nu(k, b) * rc(k, b) / sig;
            const scalar Mo = magG * nu(k, b) * (x * sqrS(x));
            const scalar Ta = Re * powS(Mo, scalar(0.23));
            const scalar t =
                scalar(0.81) + scalar(0.206) * std::tanh(scalar(1.6) - scalar(2) * std::log10(maxS(Ta, scalar(1))));
            scalar e = (Ta - scalar(1) < 0 ? scalar(1) : scalar(0)) * scalar(1) +
                       (Ta - scalar(1) >= 0 ? scalar(1) : scalar(0)) * (Ta - scalar(39.8) < 0 ? scalar(1) : scalar(0)) *
                           (t * sqrS(t)) +
                       (Ta - scalar(39.8) >= 0 ? scalar(1) : scalar(0)) * scalar(0.24);
            if (wall) e = e * maxS(scalar(1) - scalar(0.35) * y(k, b) / dd(k, b), scalar(0.65));
            o(k, b) = e;
        });
}

void TwoPhaseEulerSolver::virtualMassCvm(bool lamb, scalar Cvm, int disp, int cont, const AspectModel& am, scalar sigma,
                                         fv::volScalarField& out) const {
    const SW o = wr(out);
    if (!lamb) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = Cvm; });
        return;
    }
    // Lamb: E = min(max(E, SMALL), 1 - SMALL),
    // Cvm = (sqrt(1 - E^2) - E acos(E))/(E acos(E) - E^2 sqrt(1 - E^2)).
    fv::volScalarField E = calculated(*ctx_, "E");
    aspectRatio(am, disp, cont, sigma, E);
    const SP e = rd(E);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            const scalar Em = minS(maxS(e(k, b), kSmallValue), scalar(1) - kSmallValue);
            const scalar rt = sqrtS(scalar(1) - sqrS(Em));
            o(k, b) = (rt - Em * std::acos(Em)) / (Em * std::acos(Em) - sqrS(Em) * rt);
        });
}

void TwoPhaseEulerSolver::heatTransferK(int type, scalar Nu0, int disp, int cont, scalar resA, bool cpv,
                                        scalar* o) const {
    // RanzMarshall: 6 max(alpha_d, residualAlpha) kappa_c Nu/d^2 with
    // Nu = 2 + 0.6 sqrt(Re) cbrt(Pr), Pr = nu_c Cp_c rho_c/kappa_c;
    // spherical: 60 max(alpha_d, residualAlpha) kappa_c/d^2; constantNu:
    // 6 max(alpha_d, residualAlpha) kappa_c Nu/d^2.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nuc = calculated(ctx, "nu");
    fv::volScalarField cpc = calculated(ctx, "Cp");
    fv::volScalarField kc = calculated(ctx, "kappa");
    phaseDiameter(disp, d);
    phaseKappa(cont, kc);
    if (type == 0) {
        phaseNu(cont, nuc);
        phaseCp(cont, cpc, cpv);
    }
    const scalar* dd = d.internal().data();
    const scalar* nu = nuc.internal().data();
    const scalar* cp = cpc.internal().data();
    const scalar* ka = kc.internal().data();
    const scalar* rc = pc.thermo->rhoField()->internal().data();
    const scalar* ad = pd.alpha->internal().data();
    const Vec3* Ud = pd.U->internal().data();
    const Vec3* Uc = pc.U->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            if (type == 1) {
                o[c] = scalar(60.0) * maxS(ad[c], resA) * ka[c] / sqrS(dd[c]);
            } else if (type == 2) {
                o[c] = scalar(6.0) * maxS(ad[c], resA) * ka[c] * Nu0 / sqrS(dd[c]);
            } else {
                const scalar Re = magV(Ud[c] - Uc[c]) * dd[c] / nu[c];
                const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                const scalar Nu = scalar(2) + scalar(0.6) * sqrtS(Re) * cbrtS(Pr);
                o[c] = scalar(6.0) * maxS(ad[c], resA) * ka[c] * Nu / sqrS(dd[c]);
            }
        });
}

TwoPhaseEulerSolver::AspectModel TwoPhaseEulerSolver::readAspectModel(const std::string& src, const io::Dictionary& d,
                                                                      const std::string& pair) const {
    AspectModel a;
    const std::string type = d.get<std::string>("type");
    if (type == "constant") {
        a.type = 0;
        a.E0 = entryValue(d, "E0");
    } else if (type == "VakhrushevEfremov") {
        a.type = 1;
    } else if (type == "Tomiyama") {
        a.type = 2;
    } else if (type == "Wellek") {
        a.type = 3;
    } else {
        io::refuse("aspectRatioModel", src + ": aspect ratio model " + type + " for " + pair +
                                           " is not implemented (constant, VakhrushevEfremov, Tomiyama, "
                                           "Wellek)");
    }
    return a;
}

TwoPhaseEulerSolver::DragModel TwoPhaseEulerSolver::readDragModel(const std::string& src, const io::Dictionary& d,
                                                                  const std::string& pair, int disp) const {
    // v1912's twoPhaseEulerFoam library lacks the last three.
    static const char* const names[] = {"SchillerNaumann",
                                        "Ergun",
                                        "WenYu",
                                        "GidaspowErgunWenYu",
                                        "GidaspowSchillerNaumann",
                                        "Gibilaro",
                                        "IshiiZuber",
                                        "Lain",
                                        "SyamlalOBrien",
                                        "TomiyamaAnalytic",
                                        "TomiyamaCorrelated",
                                        "TomiyamaKataokaZunSakaguchi",
                                        "Beetstra",
                                        "Tenneti",
                                        "AttouFerschneider"};
    // AttouFerschneider needs the gas, liquid and solid phases of a
    // multiphase system.
    const int n = reacting_ ? (multiphaseSystem_ ? 15 : 14) : 11;
    const std::string type = d.get<std::string>("type");
    DragModel m;
    m.present = true;
    m.type = -1;
    for (int i = 0; i < n; ++i)
        if (type == names[i]) m.type = i;
    if (m.type < 0) {
        std::string list;
        for (int i = 0; i < n; ++i) list += std::string(i ? ", " : "") + names[i];
        io::refuse("dragModel", src + ": drag model " + type + " for " + pair + " is not implemented (" + list +
                                    (reacting_ ? ", segregated)" : ", segregated)"));
    }
    const int t = m.type;
    if (t == 14) {
        const auto idx = [&](const char* key) {
            const std::string nm = d.get<std::string>(key);
            for (std::size_t i = 0; i < phases_.size(); ++i)
                if (phases_[i].name == nm) return static_cast<int>(i);
            throw std::runtime_error(src + ": AttouFerschneider " + key + " phase " + nm + " is not a phase");
        };
        m.afGas = idx("gas");
        m.afLiquid = idx("liquid");
        m.afSolid = idx("solid");
        m.E1 = entryValue(d, "E1");
        m.E2 = entryValue(d, "E2");
    }
    if (t == 0 || t == 2 || t == 3 || t == 4 || t == 9 || t == 11 || t == 12 || t == 13)
        m.residualRe = entryValue(d, "residualRe");
    if (t == 9 || t == 11) m.residualEo = entryValue(d, "residualEo");
    if (t == 9) m.residualE = entryValue(d, "residualE");
    if (t == 10) m.A = entryValue(d, "A");
    if (const io::Dictionary* s = d.findDict("swarmCorrection")) {
        const std::string st = s->get<std::string>("type");
        if (st == "Tomiyama") {
            m.swarm = true;
            m.swarmResidualAlpha = s->findEntry("residualAlpha")
                                       ? entryValue(*s, "residualAlpha")
                                       : phases_[static_cast<std::size_t>(disp)].residualAlpha;
            m.swarmL = entryValue(*s, "l");
        } else if (st != "none") {
            io::refuse("swarmCorrection",
                       src + ": swarm correction " + st + " for " + pair + " is not implemented (none, Tomiyama)");
        }
    }
    return m;
}

bool TwoPhaseEulerSolver::hasInterfacialForce() const {
    for (int k = 0; k < 2; ++k)
        if (lift_[static_cast<std::size_t>(k)].present || wallLub_[static_cast<std::size_t>(k)].present) return true;
    return false;
}

bool TwoPhaseEulerSolver::hasTurbulentDispersion() const { return turbDisp_[0].present || turbDisp_[1].present; }

void TwoPhaseEulerSolver::eotvos(int disp, const fv::volScalarField& dd, fv::volScalarField& Eo) const {
    eotvos(disp, 1 - disp, sigma_, dd, Eo);
}

void TwoPhaseEulerSolver::eotvos(int disp, int cont, scalar sigma, const fv::volScalarField& dd,
                                 fv::volScalarField& Eo) const {
    const SP rd_ = rd(*phases_[static_cast<std::size_t>(disp)].thermo->rhoField());
    const SP rc = rd(*phases_[static_cast<std::size_t>(cont)].thermo->rhoField());
    const SP d = rd(dd);
    const scalar magG = magV(g_), sig = sigma;
    const SW o = wr(Eo);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = absS(rd_(k, b) - rc(k, b)) * magG * sqrS(d(k, b)) / sig; });
}

void TwoPhaseEulerSolver::interfacialForce(fv::volVectorField& F) {
    // twoPhaseSystem::F() = lift F + wall lubrication F, each blended as
    // BlendedInterfacialModel::F: x += F_(1 in 2) (1 - f1); x -= F_(2 in 1) f2;
    // the model F = alpha_d Fi.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    {
        Vec3* fi = F.internal().data();
        Vec3* fb = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { fi[c] = Vec3{}; });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { fb[b] = Vec3{}; });
    }
    fv::volVectorField L = calculatedV(ctx, "lift");
    fv::volVectorField W = calculatedV(ctx, "wallLubrication");
    bool anyL = false, anyW = false;
    liftAndWallLubrication(L, W, anyL, anyW);
    const VP l = rd(L);
    const VP w = rd(W);
    const VW o = wr(F);
    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = l(k, b) + w(k, b); });
}

void TwoPhaseEulerSolver::liftAndWallLubrication(fv::volVectorField& L, fv::volVectorField& W, bool& anyL, bool& anyW) {
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    anyL = blendedForce(3, L);
    anyW = blendedForce(4, W);
    // correctFixedFluxBCs: zero where phase 1's flux is fixed; reacting
    // cases take v1912's pair orientation (MPair::forceSign).
    for (auto* x : {&L, &W}) {
        if ((x == &L && !anyL) || (x == &W && !anyW)) continue;
        const std::size_t w = x == &L ? 0 : 1;
        if (reacting_ && forceSign_[w] < 0) {
            const VW o = wr(*x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = -o(k, b); });
        }
        const scalar* fx = phases_[static_cast<std::size_t>(reacting_ ? forceFixedPhase_[w] : 0)].phiFixed.data();
        Vec3* xb = x->boundary().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (fx[b] != 0) xb[b] = Vec3{};
                });
    }
}

bool TwoPhaseEulerSolver::blendedForce(int model, fv::volVectorField& x) {
    const fv::FvContext& ctx = *ctx_;
    const std::array<ForceModel, 2>& ms = model == 3 ? lift_ : wallLub_;
    bool any = false;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(model, f1, f2);
    const SP bf1 = rd(f1);
    const SP bf2 = rd(f2);
    const bool reacting = reacting_;
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = ms[static_cast<std::size_t>(k)];
        if (!m.present) continue;
        any = true;
        fv::volVectorField Fk = calculatedV(ctx, "F");
        pairForce(model, m, k, 1 - k, aspect_[static_cast<std::size_t>(k)], sigma_, Fk);
        const VP Fm = rd(Fk);
        const VW o = wr(x);
        // twoPhaseEulerFoam weights (1 in 2) by 1 - f1, reactingEulerFoam
        // by f1; (2 in 1) is subtracted, weighted by f2.
        if (k == 0)
            cellsAndFaces(
                ctx, VELA_LAMBDA(label kk, bool b) {
                    o(kk, b) = o(kk, b) + Fm(kk, b) * (reacting ? bf1(kk, b) : scalar(1) - bf1(kk, b));
                });
        else
            cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = o(kk, b) - Fm(kk, b) * bf2(kk, b); });
    }
    return any;
}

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

void TwoPhaseEulerSolver::zeroGradWallValues(fv::volVectorField& x) {
    const fv::FvContext& ctx = *ctx_;
    const label ni = ctx.nInternalFaces();
    if (!wallBoundaryFaces_) {
        std::vector<label> faces;
        for (const Patch& pt : polyMesh_->patches)
            if (isWallPatchType(pt.type))
                for (label f = pt.start; f < pt.start + pt.size; ++f) faces.push_back(f - ni);
        wallBoundaryFaces_ = std::make_unique<Array<label>>(faces);
    }
    const label n = static_cast<label>(wallBoundaryFaces_->size());
    if (n == 0) return;
    const fv::FvView v = ctx.view();
    const label* wf = wallBoundaryFaces_->data();
    const Vec3* xi = x.internal().data();
    Vec3* xb = x.boundary().data();
    parallel_for(
        n, VELA_LAMBDA(label j) {
            const label b = wf[j];
            xb[b] = xi[v.m.owner[ni + b]];
        });
}

void TwoPhaseEulerSolver::liftCoefficient(const ForceModel& m, int t, int disp, int cont, const AspectModel& am,
                                          scalar sigma, fv::volScalarField& Cl) {
    const fv::FvContext& ctx = *ctx_;
    const SW w = wr(Cl);
    if (t == 0) {
        const scalar c1 = m.c1;
        cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { w(kk, b) = c1; });
        return;
    }
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    fv::volScalarField d = calculated(ctx, "d");
    phaseDiameter(disp, d);
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseNu(cont, nuc);
    const SP dd = rd(d);
    const SP nu = rd(nuc);
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    if (t == 1) {
        // Tomiyama: EoH2 = EoH(d/cbrt(E)), Re = |Ur| d/nu_c.
        fv::volScalarField E = calculated(ctx, "E");
        aspectRatio(am, disp, cont, sigma, E);
        fv::volScalarField dh = calculated(ctx, "dH");
        {
            const SW o = wr(dh);
            const SP e = rd(E);
            cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = dd(kk, b) / cbrtS(e(kk, b)); });
        }
        fv::volScalarField Eo = calculated(ctx, "Eo");
        eotvos(disp, cont, sigma, dh, Eo);
        const SP eo = rd(Eo);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const scalar EoH = eo(kk, b);
                const scalar f =
                    ((scalar(0.0010422) * (EoH * EoH * EoH) - scalar(0.0159) * sqrS(EoH)) - scalar(0.0204) * EoH) +
                    scalar(0.474);
                const scalar Re = magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b);
                const scalar x4 = EoH - scalar(4);
                const scalar x10 = EoH - scalar(10.7);
                const scalar a =
                    (x4 < 0 ? scalar(1) : scalar(0)) * minS(scalar(0.288) * std::tanh(scalar(0.121) * Re), f);
                const scalar bb = (x4 >= 0 ? scalar(1) : scalar(0)) * (x10 < 0 ? scalar(1) : scalar(0)) * f;
                const scalar cc = (x10 >= 0 ? scalar(1) : scalar(0)) * scalar(-0.288);
                w(kk, b) = (a + bb) + cc;
            });
        return;
    }
    // LegendreMagnaudet and Moraga: |grad(U_c)| (fvc::grad).
    const auto gUp = fv::fvc::gradShared(*pc.U, schemes_.grad("grad(" + pc.U->name() + ")"));
    const fv::volTensorField& gU = *gUp;
    const Tensor* gi = gU.internal().data();
    const Tensor* gb = gU.boundary().data();
    if (t == 2) {
        const scalar resRe = m.c2;
        const scalar pi = scalar(3.14159265358979323846);
        const scalar pi4 = sqrS(sqrS(pi));
        const scalar c6 = sqrS(scalar(6) * scalar(2.255));
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Tensor& G = b ? gb[kk] : gi[kk];
                const scalar Re = maxS(magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b), resRe);
                const scalar Sr = sqrS(dd(kk, b)) / (Re * nu(kk, b)) * std::sqrt(magSqrT(G));
                const scalar s = Sr + scalar(0.2) * Re;
                const scalar low = c6 * sqrS(Sr) / ((pi4 * Re) * (s * sqrS(s)));
                const scalar high = sqrS(scalar(0.5) * (Re + scalar(16)) / (Re + scalar(29)));
                w(kk, b) = std::sqrt(low + high);
            });
        return;
    }
    cellsAndFaces(
        ctx, VELA_LAMBDA(label kk, bool b) {
            const Tensor& G = b ? gb[kk] : gi[kk];
            scalar Re = magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b);
            scalar sqrSr = sqrS(dd(kk, b)) / nu(kk, b) * std::sqrt(magSqrT(G));
            // v1912 clamps with Re.min(1200) then Re.max(18800), i.e.
            // max(min(Re, 1200), 18800) = 18800 (and sqrSr = 0.04).
            Re = maxS(minS(Re, scalar(1200.0)), scalar(18800.0));
            sqrSr = maxS(minS(sqrSr, scalar(0.0016)), scalar(0.04));
            w(kk, b) = scalar(0.2) * std::exp((-Re) * sqrSr / scalar(3.6e5) - scalar(0.12)) *
                       std::exp(Re * sqrSr / scalar(3.0e7));
        });
}

void TwoPhaseEulerSolver::pairForce(int model, const ForceModel& m, int disp, int cont, const AspectModel& am,
                                    scalar sigma, fv::volVectorField& F, bool fiOnly) {
    const fv::FvContext& ctx = *ctx_;
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    const SP ad = rd(*pd.alpha);
    const SP rc = rd(*pc.thermo->rhoField());
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    fv::volVectorField Fi = calculatedV(ctx, "Fi");
    const VW o = wr(Fi);
    if (model == 3) {
        // Fi = Cl rho_c (Ur ^ curl(U_c)); curl = 2 *skew(grad(U_c)).
        fv::volScalarField Cl = calculated(ctx, "Cl");
        liftCoefficient(m, m.type == 4 ? m.inner : m.type, disp, cont, am, sigma, Cl);
        const auto gUp = fv::fvc::gradShared(*pc.U, schemes_.grad("curl(" + pc.U->name() + ")"));
        const fv::volTensorField& gU = *gUp;
        const SP cl = rd(Cl);
        const Tensor* gi = gU.internal().data();
        const Tensor* gb = gU.boundary().data();
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Tensor& G = b ? gb[kk] : gi[kk];
                // skew, then the Hodge dual (yz, -xz, xy), times 2.
                const scalar syz = scalar(0.5) * (G.yz - G.zy);
                const scalar sxz = scalar(0.5) * (G.xz - G.zx);
                const scalar sxy = scalar(0.5) * (G.xy - G.yx);
                const Vec3 curl{scalar(2.0) * syz, scalar(2.0) * (-sxz), scalar(2.0) * sxy};
                const Vec3 Ur = Ud(kk, b) - Uc(kk, b);
                o(kk, b) = (cl(kk, b) * rc(kk, b)) * cross(Ur, curl);
            });
    } else {
        // Wall lubrication: coefficient rho_c |Ur - (Ur & n) n|^2 n.
        ensureWallDistance();
        fv::volScalarField d = calculated(ctx, "d");
        phaseDiameter(disp, d);
        fv::volScalarField Eo = calculated(ctx, "Eo");
        if (m.type != 0) eotvos(disp, cont, sigma, d, Eo);
        const SP dd = rd(d);
        const SP y = rd(*yWall_);
        const VP n = rd(*nWall_);
        const SP eo = rd(Eo);
        const int type = m.type;
        const scalar c1 = m.c1, c2 = m.c2, c3 = m.c3;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Vec3 Ur = Ud(kk, b) - Uc(kk, b);
                const Vec3 nn = n(kk, b);
                const Vec3 t = Ur - dot(Ur, nn) * nn;
                const scalar yy = y(kk, b);
                scalar coeff;
                if (type == 0) {
                    coeff = maxS(scalar(0), c1 / dd(kk, b) + c2 / yy);
                } else {
                    const scalar e = eo(kk, b);
                    const scalar fEo =
                        ((e - scalar(1.0) >= 0 ? scalar(1) : scalar(0)) *
                             (e - scalar(5.0) < 0 ? scalar(1) : scalar(0)) *
                             std::exp(scalar(-0.933) * e + scalar(0.179)) +
                         (e - scalar(5.0) >= 0 ? scalar(1) : scalar(0)) *
                             (e - scalar(33.0) < 0 ? scalar(1) : scalar(0)) * (scalar(0.00599) * e - scalar(0.0187))) +
                        (e - scalar(33.0) >= 0 ? scalar(1) : scalar(0)) * scalar(0.179);
                    if (type == 1) {
                        const scalar yT = yy / (c2 * dd(kk, b));
                        coeff = fEo * maxS(scalar(0), (scalar(1.0) - yT) / (c1 * yy * powS(yT, c3 - scalar(1.0))));
                    } else {
                        coeff = fEo * scalar(0.5) * dd(kk, b) * (scalar(1) / sqrS(yy) - scalar(1) / sqrS(c1 - yy));
                    }
                }
                o(kk, b) = ((coeff * rc(kk, b)) * dot(t, t)) * nn;
            });
        if (reacting_) zeroGradWallValues(Fi);
    }
    // F = alpha_d Fi, then the wall damping of a wallDamped lift.
    const VP fi = rd(Fi);
    const VW of = wr(F);
    cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { of(kk, b) = fiOnly ? fi(kk, b) : ad(kk, b) * fi(kk, b); });
    if (!fiOnly && model == 3 && m.type == 4 && m.damping != 0) {
        ensureWallDistance();
        fv::volScalarField d = calculated(ctx, "d");
        phaseDiameter(disp, d);
        const SP dd = rd(d);
        const SP y = rd(*yWall_);
        const scalar Cd = m.c4;
        const int damping = m.damping;
        const scalar pi = scalar(3.14159265358979323846);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const scalar r = minS(y(kk, b) / (Cd * dd(kk, b)), scalar(1));
                scalar l;
                if (damping == 1)
                    l = r;
                else if (damping == 2)
                    l = scalar(0.5) * (scalar(1) - std::cos(pi * r));
                else
                    l = std::sin(pi / scalar(2) * r);
                of(kk, b) = l * of(kk, b);
            });
    }
}

void TwoPhaseEulerSolver::turbulentDispersion(fv::volScalarField& D, int only) const {
    // BlendedInterfacialModel::D: x += D_(1 in 2) (1 - f1) + D_(2 in 1) f2
    // (reactingEulerFoam: D_(1 in 2) f1), then zero where phase 1's flux is
    // fixed (reacting: the first phase of the turbulentDispersion table).
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    {
        const SW o = wr(D);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    }
    if (!hasTurbulentDispersion()) return;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(5, f1, f2);
    const SP bf1 = rd(f1);
    const SP bf2 = rd(f2);
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = turbDisp_[static_cast<std::size_t>(k)];
        if (!m.present || (only >= 0 && only != k)) continue;
        const Phase& pd = phases_[static_cast<std::size_t>(k)];
        const Phase& pc = phases_[static_cast<std::size_t>(1 - k)];
        const fv::volScalarField* kc = pc.turbulence ? pc.turbulence->findField("k") : nullptr;
        const fv::volScalarField* nutc = pc.turbulence ? pc.turbulence->findField("nut") : nullptr;
        if (m.type <= 1 && !kc)
            throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no k");
        if (m.type >= 2 && !nutc)
            throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no nut");
        const SP ad = rd(*pd.alpha);
        const SP ac = rd(*pc.alpha);
        const SP rc = rd(*pc.thermo->rhoField());
        const SP kk = kc ? rd(*kc) : rc;
        const SP nt = nutc ? rd(*nutc) : rc;
        fv::volScalarField cd = calculated(ctx, "CdRe");
        fv::volScalarField nuc = calculated(ctx, "nu");
        fv::volScalarField d = calculated(ctx, "d");
        if (m.type >= 2) {
            dispersedCdRe(k, cd);
            phaseNu(1 - k, nuc);
            phaseDiameter(k, d);
        }
        const SP cdre = rd(cd);
        const SP nu = rd(nuc);
        const SP dd = rd(d);
        const int type = m.type;
        const scalar c1 = m.c1, c2 = m.c2;
        const bool first = k == 0;
        const bool re = reacting_;
        const SW o = wr(D);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label j, bool b) {
                scalar x;
                if (type == 0) {
                    x = c1 * ad(j, b) * rc(j, b) * kk(j, b);
                } else if (type == 1) {
                    x = c1 * rc(j, b) * kk(j, b);
                } else if (type == 2) {
                    x = scalar(0.75) * cdre(j, b) * nu(j, b) * nt(j, b) / (c1 * sqrS(dd(j, b))) * rc(j, b) * ad(j, b) *
                        (scalar(1.0) / maxS(ad(j, b), c2) + scalar(1.0) / maxS(ac(j, b), c2));
                } else {
                    x = scalar(0.75) * cdre(j, b) * ad(j, b) * nu(j, b) * nt(j, b) / (c1 * sqrS(dd(j, b))) * rc(j, b);
                }
                // reactingEulerFoam weights the (1 in 2) model by f1.
                o(j, b) = o(j, b) + x * (first ? (re ? bf1(j, b) : scalar(1) - bf1(j, b)) : bf2(j, b));
            });
    }
    const scalar* fx = phases_[static_cast<std::size_t>(reacting_ ? forceFixedPhase_[2] : 0)].phiFixed.data();
    scalar* db = D.boundary().data();
    if (nb > 0)
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fx[b] != 0) db[b] = 0;
            });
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
    Array<scalar> upd;
    bool first = true;
    for (const Phase& ph : phases_) {
        if (ph.stationary) continue;
        const SP a = rd(*ph.alpha);
        if (first) {
            upd = reactingArithmeticFaces(*ph.alpha);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b); });
            first = false;
            continue;
        }
        const scalar* u = upd.data();
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                if (b && u[k] == 0) return;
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

void TwoPhaseEulerSolver::substantiveDerivative(int i, bool mrf) {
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
    const fv::GradScheme gs = schemes_.grad("grad(" + un + ")");
    const auto divPhiU = fv::fvc::div(*ph.phi, *ph.U, ds, gs);
    const auto divPhi = fv::fvc::div(*ph.phi);
    const RDt rDt = rdt();
    Vec3* o = ph.DDtU.data();
    const Vec3* u = ph.U->internal().data();
    const Vec3* u0 = ph.U->oldTime().data();
    const Vec3* dpu = divPhiU.internal().data();
    const scalar* dp = divPhi.internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (rDt[c] * (u[c] - u0[c]) + dpu[c]) - dp[c] * u[c]; });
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
    for (int i = 0; i < nPhases(); ++i) {
        substantiveDerivative(i, false);
        updateKineticEnergy(i);
    }
}

void TwoPhaseEulerSolver::pRghFromP() {
    // p_rgh = p - rho gh (boundary faces that take assignments).
    fv::volScalarField& p = *p_;
    const SP ps = rd(*pStatic_);
    const SP r = rd(*rho_);
    const SP gh = rd(*gh_);
    Array<scalar> tb(ctx_->nBoundaryFaces());
    const SW o = {p.internal().data(), tb.data()};
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = ps(k, b) - r(k, b) * gh(k, b); });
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
            const auto i1 = fv::fvc::interpolate(*phi_, alpha1, alphaScheme.interp, gs);
            const auto i2 = fv::fvc::interpolate(mphir, oneMinus, alpharScheme.interp,
                                                 schemes_.grad("grad(" + oneMinus.name() + ")"));
            fv::surfaceScalarField inner(ctx, "phirAlpha2", scalar(0));
            {
                scalar* o = inner.values().data();
                const scalar* mp = mphir.values().data();
                const scalar* w = i2.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? -(mp[f] * w[f]) : scalar(0); });
            }
            const auto i3 = fv::fvc::interpolate(inner, alpha1, alpharScheme.interp, gs);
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
            for (label idx = 1; idx <= nAlphaSubCycles_; ++idx) {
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
            scalar s[2] = {parallel_sum<scalar>(
                               nc, VELA_LAMBDA(label c) { return a[c] * v.m.V[c]; }),
                           parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; })};
            parallel::sum(s, 2);
            scalar mn = minOf(nc, a);
            scalar mx =
                parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return a[c]; }, std::numeric_limits<scalar>::lowest());
            const label nb = ctx.nBoundaryFaces();
            if (nb > 0) {
                mn = std::min(mn, -parallel_max<scalar>(
                                      nb,
                                      VELA_LAMBDA(label b) {
                                          return v.boundaryActive[b] != 0 ? -ab[b]
                                                                          : std::numeric_limits<scalar>::lowest();
                                      },
                                      std::numeric_limits<scalar>::lowest()));
                mx = std::max(mx, parallel_max<scalar>(
                                      nb,
                                      VELA_LAMBDA(label b) {
                                          return v.boundaryActive[b] != 0 ? ab[b]
                                                                          : std::numeric_limits<scalar>::lowest();
                                      },
                                      std::numeric_limits<scalar>::lowest()));
            }
            log_ << an << " volume fraction = " << num(s[0] / s[1]) << "  Min(" << an << ") = " << num(mn) << "  Max("
                 << an << ") = " << num(mx) << "\n";
        }
        // alpha1 within [0, 1], alpha2 = 1 - alpha1.
        {
            const SW a = wr(alpha1);
            const SP a1 = rd(alpha1);
            Array<scalar> tb(ctx.nBoundaryFaces());
            const SW o = {alpha2.internal().data(), tb.data()};
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    a(k, b) = minS(maxS(a(k, b), scalar(0)), scalar(1));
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
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt[c] * (a[c] * r[c] - a0[c] * r0[c]) + d[c]; });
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
    if (fvOptions_->empty()) return false;
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    fv::volScalarField& rho = const_cast<fv::volScalarField&>(*ph.thermo->rhoField());
    fv::fvScalarMatrix M(rho);
    if (!addPhaseSources(*fvOptions_, M, "thermo:rho." + ph.name)) return false;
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
    return true;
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
    const Vec3* ddOther = vmOther         ? nullptr
                          : faceMomentum_ ? ugradUPsi_[static_cast<std::size_t>(1 - i)].data()
                                          : phases_[static_cast<std::size_t>(1 - i)].DDtU.data();
    fv::volVectorField& U = *ph.U;
    const std::string un = U.name();
    const RDt rDt = rdt();
    const fv::GradScheme gs = schemes_.grad("grad(" + un + ")");

    // fvm::ddt(alpha, rho, U) + fvm::div(alphaRhoPhi, U) - fvm::Sp(contErr, U)
    const fv::DivScheme ds = schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + un + ")");
    auto M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*ph.alphaRhoPhi, U, ds, gs));
    {
        scalar* D = M->ldu().diag().data();
        Vec3* S = M->source().data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alpha0.data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar* r0 = ph.rho0.data();
        const Vec3* u0 = U.oldTime().data();
        const scalar* ce = ph.contErr.data();
        if (faceMomentum_) {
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
        } else if (reacting_) {
            // + fvm::SuSp(-contErr, U)
            const Vec3* u = U.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = rDt[c] * a[c] * r[c] * V + D[c];
                    S[c] = rDt[c] * a0[c] * r0[c] * u0[c] * V + S[c];
                    const scalar sp = -ce[c];
                    D[c] += V * maxS(sp, scalar(0));
                    S[c] -= (V * minS(sp, scalar(0))) * u[c];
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
        const std::string gname = "((" + ph.alpha->name() + "*thermo:rho." + ph.name + ")*nuEff." + ph.name + ")";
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
            parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = muDev2T(mi[c], gi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = muDev2T(mb[b], gb[b]); });
        }
        auto divTau = fv::fvc::div(tau);
        fv::fvVectorMatrix L =
            -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gname + "," + un + ")"), gs);
        L.addSource(divTau.internal(), 1);
        *M += L;
    }
    // == - Vm (fvm::ddt(U) + fvm::div(phi, U) - fvm::Sp(div(phi), U) - DDtU_other)
    {
        const fv::DivScheme dsp = schemes_.div("div(" + ph.phi->name() + "," + un + ")");
        fv::fvVectorMatrix B = fv::fvm::div(*ph.phi, U, dsp, gs);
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
                    D[c] = rDt[c] * V + D[c];
                    S[c] = rDt[c] * u0[c] * V + S[c];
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
    // == fvOptions(alpha, rho, U)
    if (!fvOptions_->empty()) addPhaseSources(*fvOptions_, *M, un);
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
                if (!heUpdated[static_cast<std::size_t>(i)]) ph.thermo->updateEnergyBoundaries();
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
            phases_[static_cast<std::size_t>(i)].thermo->updateEnergyBoundaries();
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
        if (!heUpdated[static_cast<std::size_t>(i)]) th.updateEnergyBoundaries();
        const fv::GradScheme gs = schemes_.grad("grad(" + hn + ")");
        auto M = std::make_unique<fv::fvScalarMatrix>(
            fv::fvm::div(*ph.alphaRhoPhi, he, schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + hn + ")"), gs));
        const auto divK =
            fv::fvc::div(*ph.alphaRhoPhi, *ph.K, schemes_.div("div(" + ph.alphaRhoPhi->name() + ",K." + ph.name + ")"),
                         schemes_.grad("grad(K." + ph.name + ")"));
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
            const scalar* k0 = reacting_ ? k : ph.K0.data();
            const scalar* dk = divK.internal().data();
            const scalar* dpp = divP.internal().data();
            const scalar* p = pStatic_->internal().data();
            // p ddt(alpha1) in both phases' equations (as OpenFOAM v1912's
            // twoPhaseEulerFoam); reactingEulerFoam uses the phase's own.
            const Phase& pw = reacting_ ? ph : phases_[0];
            const scalar* b1 = pw.alpha->internal().data();
            const scalar* b10 = pw.alpha0.data();
            const scalar pwL = reacting_ ? ph.pressureWorkAlphaLimit : scalar(0);
            // Enthalpy: - alpha dpdt. reactingEulerFoam: when the phase's
            // thermo has dpdt (filtered in the same way); twoPhaseEulerFoam
            // shares one dpdt field, computed when either thermo has dpdt.
            bool anyDpdt = false;
            for (const Phase& q : phases_) anyDpdt = anyDpdt || q.thermo->dpdt();
            const scalar* dpdt = enthalpy && (reacting_ ? th.dpdt() : anyDpdt) ? dpdt_.data() : nullptr;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = rDt[c] * a[c] * r[c] * V + D[c];
                    S[c] = rDt[c] * a0[c] * r0[c] * h0[c] * V + S[c];
                    D[c] -= V * ce[c];
                    const scalar ddtK = rDt[c] * (a[c] * r[c] * k[c] - a0[c] * r0[c] * k0[c]);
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
                    scalar pw = dpp[c] + p[c] * (rDt[c] * (b1[c] - b10[c]));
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
                if (ph.alphat) return th.alphaEff(*ph.alphat);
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
        scalar mn = minOf(nc, T);
        if (ctx.nBoundaryFaces() > 0) {
            const scalar* Tb = th.T().boundary().data();
            mn = std::min(mn, -parallel_max<scalar>(
                                  ctx.nBoundaryFaces(),
                                  VELA_LAMBDA(label b) {
                                      return v.boundaryActive[b] != 0 ? -Tb[b] : std::numeric_limits<scalar>::lowest();
                                  },
                                  std::numeric_limits<scalar>::lowest()));
        }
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
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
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
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar d0 = rDt[c] * V;
            const scalar s0 = rDt[c] * p0[c] * V;
            const scalar Mphi = (-(d0 * p[c]) + s0) / (-V);
            const scalar s1 = s0 + V * Mphi;
            const scalar fct = a[c] * ps[c] / r[c];
            const scalar e = (ce[c] - (rDt[c] * (a[c] - a0[c]) + dap[c]) * r[c]) / r[c];
            D[c] = d0 * fct;
            S[c] = s1 * fct - V * e;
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
            if (!mp || mp->type() != "fixedFluxPressure" || mp->size() == 0) continue;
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
            const bool finalInner = finalIter && finalCorr && finalNonOrth;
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
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(pr(k, b) + r(k, b) * gh(k, b), pMin); });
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
    for (Phase& ph : phases_) {
        ph.U->storeOldTime();
        ph.U0B = ph.U->boundary().clone();
        ph.thermo->storeOldTimes();
        if (ph.multiComponent)
            for (label k = 0; k < ph.thermo->nSpecies(); ++k) ph.thermo->Y(k).storeOldTime();
        if (ph.kappai) ph.kappai->storeOldTime();
        if (ph.hasAlpha0) {
            ph.alpha0 = ph.alpha->internal().clone();
            ph.alpha0B = ph.alpha->boundary().clone();
        }
        ph.rho0 = ph.thermo->rhoField()->internal().clone();
        ph.rho0B = ph.thermo->rhoField()->boundary().clone();
        ph.K0 = ph.K->internal().clone();
        ph.phi0 = ph.phi->values().clone();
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

void TwoPhaseEulerSolver::step() {
    // The Tomiyama aspect ratio uses the wall distance.
    bool wallAspect = needsWallDistance(aspect_[0]) || needsWallDistance(aspect_[1]);
    for (const MPair& pr : mpairs_)
        wallAspect = wallAspect || needsWallDistance(pr.aspect[0]) || needsWallDistance(pr.aspect[1]);
    if (wallAspect) ensureWallDistance();
    clearSolverRecords();
    storeStepOldTimes();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (reacting_) {
            // reactingTwoPhaseEulerFoam: fluid.solve(), fluid.correct(),
            // UEqns (drag and virtual mass in the matrices), EEqns, pEqn,
            // fluid.correctKinematics() (laminar phases only).
            if (multiphaseSystem_) {
                if (faceMomentum_)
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
            for (int i = 0; i < 2; ++i)
                assembleMomentum(i, Kd.internal(), Vm, final, nullptr,
                                 mrf_->empty() ? nullptr : &vmMrf[static_cast<std::size_t>(i)]);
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
            if (final) correctPhaseTurbulence(final);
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
        // pEqn.H ends with dpdt = fvc::ddt(p) when either thermo has dpdt.
        updateDpdt();
        for (int i = 0; i < 2; ++i) substantiveDerivative(i);
        // fluid.correctTurbulence() on the final outer corrector
        // (turbOnFinalIterOnly).
        if (final) correctPhaseTurbulence(final);
    }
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
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt[c] * (p[c] - p0[c]); });
}

void TwoPhaseEulerSolver::correctDiameters() {
    // fluid.correct(): isothermal d = d0 (p0/p)^(1/3), kept until the next
    // outer corrector (the turbulence after the pressure corrector sees it).
    for (Phase& ph : phases_) {
        if (ph.linearTsub) {
            correctLinearTsubDiameter(static_cast<int>(&ph - phases_.data()));
            continue;
        }
        if (!ph.isothermal || ph.iate) continue;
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
        } else if (pd.type.find("alphat") != std::string::npos) {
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
    for (label p = 0; p < ph.alphat->nPatches(); ++p) models::EddyViscosity::fixPatchValues(*ph.alphat, p);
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
            ph.turbulence->correct(final);
            // EddyDiffusivity::correctNut updates alphat with nut.
            correctEnergyTransport(i);
        }
    }
    if (mixture_.on) {
        correctMixtureKEpsilon(final);
        // Only the liquid's correctNut runs (the gas's nut is set from it),
        // so the gas's alphat waits for the next energy corrector.
        correctEnergyTransport(1);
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
    if (multiphaseSystem_ && faceMomentum_)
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
        if (multiphaseSystem_) {
            const scalar* ph = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = ph[f]; });
            for (const Phase& p : phases_) {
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
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar sum = 0;
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    if (v.active(f) != 0) sum += m[f];
                }
                rd[c] = maxS(rMax, sum / ((2 * maxCo) * v.m.V[c]));
            });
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

void TwoPhaseEulerSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    // The mixture velocity (twoPhaseEulerFoam only) and flux (no U file: the
    // base writes neither).
    if (!reacting_) data.push_back(toFieldData(*U_, dimensions(0, 1, -1), "calculated"));
    data.push_back(toFieldData(*phi_, dimensions(0, 3, -1)));
    for (const Phase& ph : phases_) {
        data.push_back(ph.alphaFromFile ? toFieldData(*ph.alpha, ph.alphaData)
                                        : toFieldData(*ph.alpha, dimensions(0, 0, 0), "calculated"));
        if (!ph.stationary) {
            data.push_back(toFieldData(*ph.U, ph.UData));
            io::FieldData f = toFieldData(*ph.phi, dimensions(0, 3, -1));
            f.name = ph.phi->name();
            data.push_back(std::move(f));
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
        if (ph.velocityGroup) {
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
    if (popBal_.alphas) {
        data.push_back(toFieldData(*popBal_.alphas, dimensions(0, 0, 0), "calculated"));
        data.push_back(toFieldData(*popBal_.dsm, dimensions(0, 1, 0), "calculated"));
        data.push_back(toFieldData(*popBal_.U, dimensions(0, 1, -1), "calculated"));
    }
    // mixtureKEpsilon's fields, once its first correct has made them.
    if (mixture_.initialised) {
        data.push_back(toFieldData(*mixture_.km, mixture_.kmData));
        data.push_back(toFieldData(*mixture_.epsm, mixture_.epsmData));
        data.push_back(toFieldData(*mixture_.Ct2, dimensions(0, 0, 0), "calculated"));
        data.push_back(toFieldData(*mixture_.rhom, dimensions(1, -3, 0), "calculated"));
    }
    data.push_back(toFieldData(*pStatic_, pData_));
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
