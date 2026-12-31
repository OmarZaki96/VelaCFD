// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// N incompressible phases with VOF interfaces and phase change (vela/solvers/
// ico_reacting_multiphase_inter.hpp), OpenFOAM icoReactingMultiphaseInterFoam
// on a static mesh. The term order follows OpenFOAM's expressions so that the
// round-off of the two codes stays comparable.
#include "vela/solvers/ico_reacting_multiphase_inter.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "euler_io.hpp"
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
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// Sums v[0], v[1] and maxima v[2], v[3] over all processors.
SumsMaxes<2> reduceStats(SumsMaxes<2> q) {
    scalar sums[2] = {q.v[0], q.v[1]};
    parallel::sum(sums, 2);
    scalar maxes[2] = {q.v[2], q.v[3]};
    parallel::max(maxes, 2);
    q.v[0] = sums[0];
    q.v[1] = sums[1];
    q.v[2] = maxes[0];
    q.v[3] = maxes[1];
    return q;
}

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar absS(scalar a) { return a < 0 ? -a : a; }
VELA_HD inline scalar posS(scalar a) { return a > 0 ? scalar(1) : scalar(0); }
VELA_HD inline scalar negS(scalar a) { return a < 0 ? scalar(1) : scalar(0); }
VELA_HD inline scalar clamp01(scalar a) { return maxS(minS(a, scalar(1)), scalar(0)); }

constexpr double kTstd = 298.15;  // OpenFOAM constant::standard::Tstd
#ifdef VELA_SINGLE_PRECISION
constexpr double kSmall = 1e-6;
#else
constexpr double kSmall = 1e-15;
#endif
constexpr double kGreat = 1e15;

fv::volScalarField calculated(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

std::pair<std::string, std::string> sortedPair(const std::string& a, const std::string& b) {
    return a < b ? std::make_pair(a, b) : std::make_pair(b, a);
}

// A phase-pair table of phaseProperties or fvSolution: "( (a and b) {...}
// (c to d) {...} )", or with values instead of dictionaries.
struct PairItem {
    std::string first, kind, second;
    io::Dictionary dict;
    double value = 0;
};

std::vector<PairItem> pairItems(const io::Dictionary& d, const std::string& key, bool values) {
    std::vector<PairItem> out;
    const io::Entry* e = d.findEntry(key);
    if (!e) return out;
    if (!e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " must be a list of phase pairs");
    const io::TokenList& t = e->stream();
    std::size_t i = 0;
    const auto bad = [&] { throw std::runtime_error(d.sourceName() + ": cannot read the phase-pair list " + key); };
    if (i >= t.size() || !t[i].isPunct('(')) bad();
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) {
        PairItem p;
        if (i + 4 >= t.size() || !t[i].isPunct('(') || !t[i + 1].isWord() || !t[i + 2].isWord() || !t[i + 3].isWord() ||
            !t[i + 4].isPunct(')'))
            bad();
        p.first = t[i + 1].text;
        p.kind = t[i + 2].text;
        p.second = t[i + 3].text;
        if (p.kind != "and" && p.kind != "to")
            throw std::runtime_error(d.sourceName() + ": " + key + ": phase pair (" + p.first + " " + p.kind + " " +
                                     p.second + "): use (a and b) or (a to b)");
        i += 5;
        if (values) {
            if (i >= t.size() || !t[i].isNumber()) bad();
            p.value = t[i].number();
            ++i;
        } else {
            if (i >= t.size() || !t[i].isPunct('{')) bad();
            std::size_t depth = 0, j = i;
            std::string text;
            for (; j < t.size(); ++j) {
                if (t[j].isPunct('{')) ++depth;
                if (t[j].isPunct('}') && --depth == 0) break;
                if (j > i) text += t[j].toString() + (t[j].isPunct(';') ? "\n" : " ");
            }
            if (j >= t.size()) bad();
            p.dict = io::parseDictionary(
                text, d.sourceName() + ": " + key + " (" + p.first + " " + p.kind + " " + p.second + ")");
            i = j + 1;
        }
        out.push_back(std::move(p));
    }
    if (i >= t.size()) bad();
    e->markUsed();
    return out;
}

// The bucket order of an OpenFOAM hash table of 128 buckets, new entries at
// the head of their bucket: `hashes` in insertion order; returns the
// insertion indices in iteration order.
std::vector<std::size_t> bucketOrder(const std::vector<std::uint32_t>& hashes) {
    std::vector<std::vector<std::size_t>> buckets(128);
    for (std::size_t i = 0; i < hashes.size(); ++i) {
        auto& bk = buckets[hashes[i] & 127u];
        bk.insert(bk.begin(), i);
    }
    std::vector<std::size_t> out;
    for (const auto& bk : buckets) out.insert(out.end(), bk.begin(), bk.end());
    return out;
}

scalar dimensionedEntry(const io::Dictionary& d, const std::string& key) { return euler::entryValue(d, key); }

}  // namespace

// ============================================================== set-up

IcoReactingMultiphaseInterSolver::IcoReactingMultiphaseInterSolver(const std::string& caseDir, std::ostream& log)
    : MultiphaseInterSolver(caseDir, log, [] {
          DeferSetup d;
          // createFields.H/pEqn.H: setRefCell and the p level shift when no
          // boundary fixes p_rgh (closed domains).
          d.pressureReference = true;
          // A dynamicFvMesh (v2412 tutorial mixerVesselAMI2D: solidBody).
          d.movingMesh = true;
          return d;
      }()) {
    logContinuityErrors_ = false;
    // multiphaseInterSystem::nHatfv limits the phase fractions to [0, 1].
    limitedNormals_ = io::esiSince(2206);
    // pEqn.H: fvc::ddtCorr(U, phi), without Uf, on a moving mesh too.
    ddtCorrOldPhiOnMovingMesh_ = true;
    if (lts_)
        io::refuse("icoReactingMultiphaseInterFoamLTS",
                   "local time stepping (localEuler) is not available in icoReactingMultiphaseInterFoam");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)", "ddt(rhoCp,T)", "ddt(rho)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("icoReactingMultiphaseInterFoamDdt",
                       case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                           " must be Euler in icoReactingMultiphaseInterFoam cases (others are not implemented yet)");
    }
    if (!fvOptions_->empty())
        io::refuse("icoReactingMultiphaseInterFoamFvOptions",
                   "fvOptions in icoReactingMultiphaseInterFoam cases are not implemented yet");
    if (turbulenceProps_->simulationType == "twoPhaseTransport")
        io::refuse("icoReactingMultiphaseInterFoamTurbulence",
                   "simulationType twoPhaseTransport is not available in icoReactingMultiphaseInterFoam");
    if (turbulenceProps_->simulationType == "RAS" && turbulenceProps_->model != "kEpsilon")
        io::refuse("icoReactingMultiphaseInterFoamTurbulence",
                   "RAS model " + turbulenceProps_->model +
                       ": OpenFOAM v1912 icoReactingMultiphaseInterFoam builds only kEpsilon (RAS), Smagorinsky "
                       "and kEqn (LES)");
    if (turbulenceProps_->simulationType == "LES" && turbulenceProps_->model != "Smagorinsky" &&
        turbulenceProps_->model != "kEqn")
        io::refuse("icoReactingMultiphaseInterFoamTurbulence",
                   "LES model " + turbulenceProps_->model +
                       ": OpenFOAM v1912 icoReactingMultiphaseInterFoam builds only kEpsilon (RAS), Smagorinsky "
                       "and kEqn (LES)");
    readGravity();
    readPhaseSystem();
    readThermos();
    initIcoFields();
    startTimeIndex_ = time_->timeIndex();
    createTurbulence();
    // v2412: interFoam's initCorrectPhi.H (the start-up flux correction)
    // and createUfIfPresent.H.
    if (meshDynamic() || io::esiSince(2106)) setupCorrectPhiAndMotion();
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

IcoReactingMultiphaseInterSolver::~IcoReactingMultiphaseInterSolver() = default;

void IcoReactingMultiphaseInterSolver::readPhaseSystem() {
    log_ << "Creating multiphaseSystem\n\n";
    const std::string file = case_.constantDir() + "/phaseProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary pp;  // kept alive for the unread-keyword scan
    pp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(pp, file, {});
    const std::string type = pp.get<std::string>("type");
    if (type != "massTransferMultiphaseSystem")
        io::refuse("phaseProperties", file + ": type " + type +
                                          " is not available (OpenFOAM v1912 icoReactingMultiphaseInterFoam "
                                          "has massTransferMultiphaseSystem)");
    const auto names = pp.get<std::vector<std::string>>("phases");
    if (names.size() < 2) throw std::runtime_error(file + ": phases must name at least two phases");

    // phaseModels_: a hash table of the phases, in its iteration order.
    std::vector<std::uint32_t> h;
    for (const std::string& n : names) h.push_back(euler::lookup3Hash(n));
    for (std::size_t i : bucketOrder(h)) {
        Phase ph;
        ph.name = names[i];
        phases_.push_back(std::move(ph));
    }
    const auto index = [&](const std::string& n) -> label {
        for (std::size_t i = 0; i < phases_.size(); ++i)
            if (phases_[i].name == n) return static_cast<label>(i);
        throw std::runtime_error(file + ": " + n + " is not one of the phases");
    };
    states_.resize(phases_.size());
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        const io::Dictionary& d = pp.subDict(phases_[i].name);
        const std::string t = d.get<std::string>("type");
        PhaseState& s = states_[i];
        if (t == "pureMovingPhaseModel")
            s.kind = Kind::pureMoving;
        else if (t == "pureStaticPhaseModel")
            s.kind = Kind::pureStatic;
        else if (t == "pureStaticSolidPhaseModel")
            s.kind = Kind::pureStaticSolid;
        else if (t == "multiComponentMovingPhaseModel")
            s.kind = Kind::multiComponentMoving;
        else
            io::refuse("phaseProperties", file + ": phase " + phases_[i].name + " type " + t +
                                              " is not available (pureMovingPhaseModel, pureStaticPhaseModel, "
                                              "pureStaticSolidPhaseModel, multiComponentMovingPhaseModel)");
    }

    // surfaceTension: constant sigma per pair.
    for (const PairItem& p : pairItems(pp, "surfaceTension", false)) {
        if (p.kind != "and")
            throw std::runtime_error(file + ": surfaceTension (" + p.first + " " + p.kind + " " + p.second +
                                     "): an unordered pair (a and b) is expected");
        const std::string t = p.dict.get<std::string>("type");
        if (t != "constant")
            io::refuse("phaseProperties", file + ": surfaceTension type " + t + " is not available (constant)");
        index(p.first);
        index(p.second);
        // A repeated pair keeps its first entry (OpenFOAM's table insert).
        sigmas_.emplace(sortedPair(p.first, p.second), dimensionedEntry(p.dict, "sigma"));
    }
    if (!sigmas_.empty()) {
        for (std::size_t i = 0; i < phases_.size(); ++i)
            for (std::size_t j = i + 1; j < phases_.size(); ++j)
                if (!sigmas_.count(sortedPair(phases_[i].name, phases_[j].name)))
                    throw std::runtime_error(file + ": surfaceTension has no entry for (" + phases_[i].name +
                                             " and " + phases_[j].name + ")");
    }

    // interfacePorous: VollerPrakash.
    std::map<std::pair<std::string, std::string>, bool> seenPorous;
    for (const PairItem& p : pairItems(pp, "interfacePorous", false)) {
        if (p.kind != "and")
            throw std::runtime_error(file + ": interfacePorous: an unordered pair (a and b) is expected");
        if (!seenPorous.emplace(sortedPair(p.first, p.second), true).second) continue;
        const std::string t = p.dict.get<std::string>("type");
        if (t != "VollerPrakash")
            io::refuse("phaseProperties", file + ": interfacePorous type " + t + " is not available (VollerPrakash)");
        Porous m;
        m.i = index(p.first);
        m.k = index(p.second);
        m.Cu = static_cast<scalar>(p.dict.get<double>("Cu"));
        const std::string solid = p.dict.get<std::string>("solidPhase");
        bool found = false;
        for (std::size_t i = 0; i < phases_.size(); ++i)
            if ("alpha." + phases_[i].name == solid) {
                m.solid = static_cast<label>(i);
                found = true;
            }
        if (!found)
            io::refuse("phaseProperties",
                       file + ": interfacePorous solidPhase " + solid + " must be a phase fraction alpha.<phase>");
        porous_.push_back(m);
    }

    // massTransferModel: Lee.
    std::map<std::pair<std::string, std::string>, bool> seenMass;
    for (const PairItem& p : pairItems(pp, "massTransferModel", false)) {
        if (p.kind != "to")
            throw std::runtime_error(file + ": massTransferModel: an ordered pair (from to to) is expected");
        if (!seenMass.emplace(std::make_pair(p.first, p.second), true).second) continue;
        const std::string t = p.dict.get<std::string>("type");
        const bool v2412Model =
            t == "interfaceOxideRate" || t == "kineticGasEvaporation" || t == "diffusionGasEvaporation";
        // (Their present forms are v2206's.)
        if (t != "Lee" && !(v2412Model && io::esiSince(2206)))
            io::refuse("phaseProperties",
                       file + ": massTransferModel type " + t +
                           " is not implemented yet (Lee is; cases of v2206 or later also have interfaceOxideRate, "
                           "kineticGasEvaporation and diffusionGasEvaporation)");
        const bool kinetic = t == "kineticGasEvaporation";
        const std::string variable = p.dict.getOrDefault<std::string>("variable", "temperature");
        if (variable != "temperature")
            io::refuse("phaseProperties",
                       file + ": massTransferModel variable " + variable + " (the models act on the temperature only)");
        MassTransfer m;
        m.from = index(p.first);
        m.to = index(p.second);
        m.kinetic = kinetic;
        const auto nonNegative = [&](const char* key) {
            const scalar x = static_cast<scalar>(p.dict.get<double>(key));
            if (x < 0) throw std::runtime_error(file + ": massTransferModel " + t + ": " + key + " must be >= 0");
            return x;
        };
        if (t == "Lee") {
            m.C = dimensionedEntry(p.dict, "C");
            m.Tactivate = dimensionedEntry(p.dict, "Tactivate");
            m.alphaMin = static_cast<scalar>(p.dict.getOrDefault<double>("alphaMin", 0));
        } else if (kinetic) {
            m.model = MassModel::kineticGasEvaporation;
            m.C = dimensionedEntry(p.dict, "C");
            m.Tactivate = dimensionedEntry(p.dict, "Tactivate");
            m.isoAlpha = static_cast<scalar>(p.dict.getOrDefault<double>("isoAlpha", 0.5));
            if (p.dict.found("Mv")) (void)dimensionedEntry(p.dict, "Mv");  // replaced by the "to" thermo's W
        } else if (t == "interfaceOxideRate") {
            m.model = MassModel::interfaceOxideRate;
            m.C = nonNegative("C");
            m.Tliquidus = nonNegative("Tliquidus");
            m.Tsolidus = nonNegative("Tsolidus");
            m.oxideCrit = nonNegative("oxideCrit");
            m.isoAlpha = static_cast<scalar>(p.dict.getOrDefault<double>("isoAlpha", 0.5));
        } else {
            m.model = MassModel::diffusionGasEvaporation;
            m.C = dimensionedEntry(p.dict, "C");
            m.Tactivate = p.dict.found("Tactivate") ? dimensionedEntry(p.dict, "Tactivate") : scalar(0);
            m.isoAlpha = static_cast<scalar>(p.dict.getOrDefault<double>("isoAlpha", 0.5));
            const io::Dictionary& sd = p.dict.subDict("saturationPressure");
            const std::string st = sd.get<std::string>("type");
            if (st != "Antoine")
                io::refuse("phaseProperties", file + ": diffusionGasEvaporation saturationPressure type " + st +
                                                  " is not implemented yet (Antoine is)");
            m.antoineA = dimensionedEntry(sd, "A");
            m.antoineB = dimensionedEntry(sd, "B");
            m.antoineC = dimensionedEntry(sd, "C");
        }
        // interfaceCompositionModel: includeVolChange (default true); with
        // any model false v2006 and later leave volTransfer out of the p_rgh equation.
        m.includeVolChange = p.dict.getOrDefault<bool>("includeVolChange", true);
        if (!m.includeVolChange && !io::esiSince(2006))
            io::refuse("phaseProperties", file +
                                              ": massTransferModel includeVolChange false is only "
                                              "implemented for cases of OpenFOAM v2006 or later");
        m.species = p.dict.getOrDefault<std::string>("species", "none");
        if (p.dict.found("Le")) m.Le = dimensionedEntry(p.dict, "Le");
        if (m.model == MassModel::diffusionGasEvaporation && m.species == "none")
            throw std::runtime_error(file + ": massTransferModel " + t + " needs a species");
        massTransfer_.push_back(std::move(m));
    }
    for (std::size_t a = 0; a < massTransfer_.size(); ++a)
        for (std::size_t b = a + 1; b < massTransfer_.size(); ++b)
            if (massTransfer_[a].species != "none" && massTransfer_[a].species == massTransfer_[b].species)
                io::refuse("phaseProperties", file + ": two mass transfer models of the specie " +
                                                  massTransfer_[a].species + " are not implemented yet");

    // totalPhasePairs: one ordered key per two phases, from a double loop
    // over the phases, in hash-table order.
    {
        std::vector<std::pair<label, label>> inserted;
        std::vector<std::uint32_t> hashes;
        const label n = nPhases();
        for (label a = 0; a < n; ++a)
            for (label b = a + 1; b < n; ++b) {
                inserted.emplace_back(a, b);
                const std::string& fa = phases_[static_cast<std::size_t>(a)].name;
                const std::string& fb = phases_[static_cast<std::size_t>(b)].name;
                hashes.push_back(euler::lookup3Hash(fa, euler::lookup3Hash(fb)));
            }
        for (std::size_t i : bucketOrder(hashes)) totalPairs_.push_back(inserted[i]);
    }
    if (pp.found("Prt")) Prt_ = dimensionedEntry(pp, "Prt");

    // alpha controls (solverDict("alpha")): sub-cycles, correctors and the
    // compression factor of each pair.
    const std::string alphaName = "alpha";
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    nAlphaCorrectors_ = ad.get<label>("nAlphaCorr");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    for (const PairItem& p : pairItems(ad, "cAlphas", true)) cAlphas_.emplace(sortedPair(p.first, p.second), p.value);
    for (std::size_t i = 0; i < phases_.size(); ++i)
        for (std::size_t j = 0; j < phases_.size(); ++j)
            if (i != j && !cAlphas_.count(sortedPair(phases_[i].name, phases_[j].name)))
                throw std::runtime_error(ad.sourceName() + ": cAlphas: Phase compression factor (cAlpha) not found "
                                                           "for (" +
                                         phases_[i].name + " and " + phases_[j].name + ")");
    for (Phase& ph : phases_) {
        const std::string field = "alpha." + ph.name;
        const io::Dictionary& d = io::solverDict(case_.fvSolution(), field);
        ph.mules = fv::mules::readControls(d, false);
    }
    phase1_ = phases_[0].name;
    phase2_ = phases_[1].name;
}

void IcoReactingMultiphaseInterSolver::readThermos() {
    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, Tdata_));
    ctx_->registry().add(*T_);
    // p = p_rgh until the mixture density is known.
    pStatic_ = std::make_unique<fv::volScalarField>(calculated(*ctx_, "p"));
    pStatic_->internal() = p_->internal().clone();
    pStatic_->boundary() = p_->boundary().clone();
    ctx_->registry().add(*pStatic_);
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        PhaseState& s = states_[k];
        const std::string& name = phases_[k].name;
        thermo::ThermoSettings ts = thermo::readThermophysicalProperties(case_, name, true);
        const bool solid = s.kind == Kind::pureStaticSolid;
        if (solid != (ts.type == "heSolidThermo"))
            io::refuse("thermophysicalProperties", ts.file + ": type " + ts.type + " does not fit the phase type (" +
                                                       (solid ? "pureStaticSolidPhaseModel needs heSolidThermo"
                                                              : "moving and static phases need heRhoThermo") +
                                                       ")");
        if (!solid && ts.type != "heRhoThermo")
            io::refuse("thermophysicalProperties", ts.file + ": type " + ts.type + " (heRhoThermo expected)");
        if (ts.props.energy != thermo::ThermoProperties::sensibleEnthalpy)
            io::refuse("thermophysicalProperties", ts.file + ": energy sensibleEnthalpy expected");
        const bool multi = ts.multiComponent();
        if (multi != (s.kind == Kind::multiComponentMoving))
            io::refuse("thermophysicalProperties",
                       ts.file + ": " +
                           (multi ? "a multi-component mixture needs multiComponentMovingPhaseModel"
                                  : "multiComponentMovingPhaseModel needs a multi-component mixture"));
        // This is an incompressible solver (phaseSystem::incompressible).
        for (const thermo::ThermoProperties& sp :
             multi ? ts.speciesProps : std::vector<thermo::ThermoProperties>{ts.props}) {
            if (sp.eos != thermo::ThermoProperties::rhoConst &&
                sp.eos != thermo::ThermoProperties::incompressiblePerfectGas &&
                sp.eos != thermo::ThermoProperties::icoPolynomial && sp.eos != thermo::ThermoProperties::Boussinesq &&
                sp.eos != thermo::ThermoProperties::icoTabulated)
                io::refuse("thermophysicalProperties",
                           ts.file +
                               ": One or more phases are not incompressible (rhoConst, "
                               "incompressiblePerfectGas, icoPolynomial, icoTabulated or Boussinesq expected)");
        }
        std::vector<io::FieldData> Yd;
        if (multi) {
            if (ts.inertSpecie.empty()) throw std::runtime_error(ts.file + ": inertSpecie is required");
            for (const std::string& sp : ts.species) {
                const std::string fn = sp + "." + name;
                if (!case_.hasField(fn, startTimeName_))
                    io::refuse("icoReactingMultiphaseInterFoamSpecies",
                               "specie " + fn + ": no field file " + startTimeName_ + "/" + fn +
                                   " (Ydefault is not supported yet)");
                Yd.push_back(case_.readField(fn, startTimeName_));
            }
        }
        if (addDiffusion_.size() <= k) {
            addDiffusion_.resize(k + 1, 0);
            Sct_.resize(k + 1, scalar(1));
        }
        if (multi && io::esiSince(2206)) {
            // MultiComponentPhaseModel since v2206: a turbulent diffusion step of
            // the species after their MULES solve.
            addDiffusion_[k] = ts.dict.getOrDefault<bool>("addDiffusion", false) ? 1 : 0;
            Sct_[k] = static_cast<scalar>(ts.dict.getOrDefault<double>("Sct", 1.0));
        }
        io::FieldData td = Tdata_;
        td.name = "T." + name;
        s.thermo = std::make_unique<thermo::FluidThermo>(*ctx_, std::move(ts), std::move(td), *pStatic_, Yd);
        s.rho = std::make_unique<fv::volScalarField>(calculated(*ctx_, "thermo:rho." + name));
        s.mu = std::make_unique<fv::volScalarField>(calculated(*ctx_, "thermo:mu." + name));
        if (multi) {
            s.inert = s.thermo->inertIndex();
            if (s.inert < 0) throw std::runtime_error("phase " + name + ": the inert specie is not a specie");
            const std::string field = "alpha." + name;
            const io::Dictionary& ad = io::solverDict(case_.fvSolution(), field);
            s.cYi = static_cast<scalar>(ad.get<double>("cYi"));
            if (ad.getOrDefault<double>("nYiSubCycles", 1) > 1)
                io::refuse("icoReactingMultiphaseInterFoamSpecies",
                           ad.sourceName() + ": nYiSubCycles > 1 is not implemented yet");
        }
    }
    // Mass transfer: the latent heat of each model's specie.
    for (MassTransfer& m : massTransfer_) {
        const auto localHc = [&](label k) -> scalar {
            const thermo::FluidThermo& th = *states_[static_cast<std::size_t>(k)].thermo;
            const thermo::ThermoSettings& ts = th.settings();
            const thermo::ThermoProperties* p = &ts.props;
            if (ts.multiComponent()) {
                const std::string sp = m.species.substr(0, m.species.find('.'));
                bool found = false;
                for (std::size_t i = 0; i < ts.species.size(); ++i)
                    if (ts.species[i] == sp) {
                        p = &ts.speciesProps[i];
                        found = true;
                    }
                if (!found)
                    throw std::runtime_error("massTransferModel (" + phases_[static_cast<std::size_t>(m.from)].name +
                                             " to " + phases_[static_cast<std::size_t>(m.to)].name + "): specie " +
                                             sp + " is not a specie of phase " +
                                             phases_[static_cast<std::size_t>(k)].name);
            }
            return p->Hf;  // Hc(): the chemical enthalpy
        };
        m.L = localHc(m.from) - localHc(m.to);
        if (m.kinetic) {
            // Mv = W of the transferred specie in the "to" thermo [kg/mol].
            const thermo::ThermoSettings& ts = states_[static_cast<std::size_t>(m.to)].thermo->settings();
            scalar W = ts.props.W;
            if (ts.multiComponent()) {
                const std::string sp = m.species.substr(0, m.species.find('.'));
                for (std::size_t i = 0; i < ts.species.size(); ++i)
                    if (ts.species[i] == sp) W = ts.speciesProps[i].W;
            }
            m.Mv = W * scalar(1e-3);
        }
        if (m.species != "none") {
            const PhaseState& to = states_[static_cast<std::size_t>(m.to)];
            const std::string want = "." + phases_[static_cast<std::size_t>(m.to)].name;
            if (to.kind != Kind::multiComponentMoving || m.species.size() <= want.size() ||
                m.species.compare(m.species.size() - want.size(), want.size(), want) != 0)
                io::refuse("phaseProperties", "massTransferModel species " + m.species +
                                                  ": a specie <name>.<to phase> of a multi-component "
                                                  "receiving phase is expected");
        }
        const std::string pair = phases_[static_cast<std::size_t>(m.from)].name + "To" +
                                 static_cast<char>(std::toupper(phases_[static_cast<std::size_t>(m.to)].name[0])) +
                                 phases_[static_cast<std::size_t>(m.to)].name.substr(1);
        m.dmdt = std::make_unique<fv::volScalarField>(calculated(*ctx_, "dmdt." + pair));
        m.dmdtData.name = "dmdt." + pair;
    }
}

void IcoReactingMultiphaseInterSolver::initIcoFields() {
    const fv::FvContext& ctx = *ctx_;
    // phaseSystem's phi: read if present, else zero.
    if (!case_.hasField("phi", startTimeName_)) {
        scalar* ph = phi_->values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { ph[f] = 0; });
    }
    readPhaseFractions();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        for (const auto& t : phases_[k].theta)
            if (!t.empty())
                io::refuse("bc", "alpha." + phases_[k].name +
                                     ": alphaContactAngle is not available in icoReactingMultiphaseInterFoam");
        states_[k].alphaPhi = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi." + phases_[k].name, scalar(0));
        alphaStep_.push_back(phases_[k].alpha->internal().clone());
    }
    for (std::size_t k = 0; k < phases_.size(); ++k)
        if (states_[k].kind == Kind::multiComponentMoving) initSpecies(static_cast<label>(k));
    correctThermo();

    rho_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rho"));
    nu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "nu"));
    rhoNu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "(rho*nuEff)"));
    mu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "mu"));
    updateRho();
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();
    rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
    ctx_->registry().add(*rhoPhi_);
    // The tutorials' T solver entry carries residualAlpha, which v2412's
    // TEqn does not read.
    if (const io::Dictionary* sv = case_.fvSolution().findDict("solvers"))
        for (const char* n : {"T", "TFinal"})
            if (const io::Entry* e = sv->findEntry(n); e && e->isDict())
                if (const io::Entry* r = e->dict().findEntry("residualAlpha")) r->markUsed();
    // kappaMethod fluidThermo (externalWallHeatFluxTemperature,
    // lumpedMassWallTemperature): OpenFOAM v2412 finds the
    // multiphaseInterSystem and takes its kappaEff(patchi) =
    // kappa(patchi) + Cp mut(patchi)/Prt, the TEqn's kappaEff on the faces.
    ctx_->registry().setBoundaryKappaEff([this] { return boundaryKappaEff(); });
    makeGh();
    updateStaticPressure(true);
    updateViscosity();

    rhoCp_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rhoCp"));
    {
        Array<scalar> cp, cpb;
        mixtureSum(Property::Cp, cp, cpb);
        scalar* oi = rhoCp_->internal().data();
        scalar* ob = rhoCp_->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ci = cp.data();
        const scalar* cb = cpb.data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oi[c] = ri[c] * ci[c]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * cb[b]; });
    }
    // Courant controls (alphaCourantNo.H reads them every step).
    const io::ControlDict& c = case_.control();
    maxAlphaDdt_ = c.dict.getOrDefault<double>("maxAlphaDdt", kGreat);
    maxDi_ = c.dict.getOrDefault<double>("maxDi", kGreat);
}

void IcoReactingMultiphaseInterSolver::initSpecies(label k) {
    // MultiComponentPhaseModel: X<specie>.<phase> with the mass fractions'
    // boundary conditions; X_i = W Y_i/W_i for every specie but the inert
    // one, which takes 1 - the sum of the others.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    PhaseState& s = states_[static_cast<std::size_t>(k)];
    thermo::FluidThermo& th = *s.thermo;
    const thermo::ThermoSettings& ts = th.settings();
    const label n = th.nSpecies(), nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    Array<scalar> Wc(nc), Wb(nb);
    {
        scalar* wc = Wc.data();
        scalar* wb = Wb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { wc[c] = mv.cell(c).W; });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                wb[b] = v.active(v.m.nInternalFaces + b) != 0 ? mv.face(b).W : scalar(1);
            });
    }
    Array<scalar> totC(nc), totB(nb);
    {
        scalar* tc = totC.data();
        scalar* tb = totB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { tc[c] = 0; });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = 0; });
    }
    for (label i = 0; i < n; ++i) {
        io::FieldData xd = th.Ydata(i);
        xd.name = "X" + ts.species[static_cast<std::size_t>(i)] + "." + phases_[static_cast<std::size_t>(k)].name;
        s.X.push_back(std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, xd)));
        if (i == s.inert) {
            s.Xmules.emplace_back();
            continue;
        }
        s.Xmules.push_back(fv::mules::readControls(io::solverDict(case_.fvSolution(), xd.name), false));
        fv::volScalarField& X = *s.X.back();
        const scalar Wi = ts.speciesProps[static_cast<std::size_t>(i)].W;
        const scalar* yc = th.Y(i).internal().data();
        const scalar* yb = th.Y(i).boundary().data();
        const scalar* wc = Wc.data();
        const scalar* wb = Wb.data();
        scalar* xc = X.internal().data();
        Array<scalar> xb(nb);
        scalar* xbp = xb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { xc[c] = wc[c] * yc[c] / Wi; });
        parallel_for(nb, VELA_LAMBDA(label b) { xbp[b] = wb[b] * yb[b] / Wi; });
        euler::assignBoundary(X, xb);
        X.correctBoundaryConditions();
        // OpenFOAM v2412's calculateVolumeFractions then overwrites, on
        // every patch where Y_i fixes its value (fixedValue, calculated,
        // mixed and inletOutlet alike), the evaluated value with W Y_i/W_i
        // from Y_i's own boundary value (v1912 keeps the evaluated one). On
        // a restart that is the value read from the file, which can differ
        // from the evaluated one at inletOutlet faces whose flux has changed
        // sign; the first step's limiter and fluxes use it.
        for (label pi = 0; io::v2412Dialect() && pi < X.nPatches(); ++pi) {
            const fv::PatchField<scalar>& ypf = th.Y(i).patchField(pi);
            if (ypf.size() == 0 || !ypf.fixesValue()) continue;
            const label b0 = ypf.boundaryStart();
            scalar* xbo = X.boundary().data();
            parallel_for(ypf.size(), VELA_LAMBDA(label j) { xbo[b0 + j] = xbp[b0 + j]; });
        }
        scalar* tc = totC.data();
        scalar* tb = totB.data();
        const scalar* xi = X.internal().data();
        const scalar* xbb = X.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { tc[c] += xi[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] += xbb[b]; });
    }
    fv::volScalarField& Xin = *s.X[static_cast<std::size_t>(s.inert)];
    {
        scalar* xc = Xin.internal().data();
        Array<scalar> xb(nb);
        scalar* xbp = xb.data();
        const scalar* tc = totC.data();
        const scalar* tb = totB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { xc[c] = scalar(1) - tc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { xbp[b] = scalar(1) - tb[b]; });
        euler::assignBoundary(Xin, xb);
        Xin.correctBoundaryConditions();
    }
    s.Xold.resize(static_cast<std::size_t>(n));
}

const fv::volScalarField* IcoReactingMultiphaseInterSolver::findExtraScalarField(const std::string& name) const {
    if (T_ && name == "T") return T_.get();
    for (const PhaseState& s : states_) {
        if (!s.thermo) continue;
        for (label i = 0; i < s.thermo->nSpecies(); ++i)
            if (s.thermo->Y(i).name() == name) return &s.thermo->Y(i);
        for (const auto& x : s.X)
            if (x->name() == name) return x.get();
    }
    for (const MassTransfer& m : massTransfer_)
        if (m.dmdt && m.dmdt->name() == name) return m.dmdt.get();
    return MultiphaseInterSolver::findExtraScalarField(name);
}

void IcoReactingMultiphaseInterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    for (const Phase& ph : phases_) data.push_back(toFieldData(*ph.alpha, ph.data));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0), "calculated"));
    data.push_back(toFieldData(*T_, Tdata_));
    for (const PhaseState& s : states_)
        for (label i = 0; i < s.thermo->nSpecies(); ++i)
            data.push_back(toFieldData(s.thermo->Y(i), s.thermo->Ydata(i)));
    for (const MassTransfer& m : massTransfer_)
        data.push_back(toFieldData(*m.dmdt, dimensions(1, -3, -1), "calculated"));
}

// ============================================================== mixture

void IcoReactingMultiphaseInterSolver::phaseProperty(label i, Property q, Array<scalar>& cells,
                                                     Array<scalar>& boundary) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const PhaseState& s = states_[static_cast<std::size_t>(i)];
    if (q == Property::rho || q == Property::mu) {
        const fv::volScalarField& f = q == Property::rho ? *s.rho : *s.mu;
        cells = f.internal().clone();
        boundary = f.boundary().clone();
        return;
    }
    cells = Array<scalar>(ctx_->nCellsWithGhosts());
    boundary = Array<scalar>(nb);
    const thermo::FluidThermo::MixtureView mv = s.thermo->mixtureView();
    const scalar* pc = pStatic_->internal().data();
    const scalar* pb = pStatic_->boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    const bool cp = q == Property::Cp;
    // kappa: the current Cp times the alpha stored at the last thermo
    // update (heThermo::kappa()); solids evaluate it.
    const bool stored = !cp && s.kind != Kind::pureStaticSolid && s.alphahC.size() == ctx.nCells();
    const scalar* ac = stored ? s.alphahC.data() : nullptr;
    const scalar* ab = stored ? s.alphahB.data() : nullptr;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const thermo::ThermoProperties tp = mv.cell(c);
            oc[c] = cp ? tp.Cp(pc[c], Tc[c]) : ac ? tp.Cp(pc[c], Tc[c]) * ac[c] : tp.kappa(pc[c], Tc[c]);
        });
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            if (v.active(v.m.nInternalFaces + b) == 0) {
                ob[b] = 0;
                return;
            }
            const thermo::ThermoProperties tp = mv.face(b);
            ob[b] = cp ? tp.Cp(pb[b], Tb[b]) : ab ? tp.Cp(pb[b], Tb[b]) * ab[b] : tp.kappa(pb[b], Tb[b]);
        });
}

void IcoReactingMultiphaseInterSolver::mixtureSum(Property q, Array<scalar>& cells, Array<scalar>& boundary) const {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    cells = Array<scalar>(ctx_->nCellsWithGhosts());
    boundary = Array<scalar>(nb);
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        Array<scalar> qc, qb;
        phaseProperty(static_cast<label>(k), q, qc, qb);
        const scalar* ai = phases_[k].alpha->internal().data();
        const scalar* ab = phases_[k].alpha->boundary().data();
        const scalar* xi = qc.data();
        const scalar* xb = qb.data();
        if (k == 0) {
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = ai[c] * xi[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * xb[b]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] += ai[c] * xi[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] += ab[b] * xb[b]; });
        }
    }
}

void IcoReactingMultiphaseInterSolver::correctThermo() {
    // heRhoThermo::correct with updateT false: rho, mu (and alpha) at the
    // shared T and p. heSolidThermo sets rho only (its mu is never set in
    // OpenFOAM v1912; zero here).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar* pc = pStatic_->internal().data();
    const scalar* pb = pStatic_->boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    for (PhaseState& s : states_) {
        const thermo::FluidThermo::MixtureView mv = s.thermo->mixtureView();
        const bool solid = s.kind == Kind::pureStaticSolid;
        scalar* rc = s.rho->internal().data();
        scalar* rb = s.rho->boundary().data();
        scalar* mc = s.mu->internal().data();
        scalar* mb = s.mu->boundary().data();
        if (s.alphahC.size() != ctx.nCells()) s.alphahC = Array<scalar>(ctx.nCells());
        if (s.alphahB.size() != nb) s.alphahB = Array<scalar>(nb);
        scalar* ac = s.alphahC.data();
        scalar* ab = s.alphahB.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const thermo::ThermoProperties tp = mv.cell(c);
                rc[c] = tp.rho(pc[c], Tc[c]);
                mc[c] = solid ? scalar(0) : tp.mu(pc[c], Tc[c]);
                ac[c] = solid ? scalar(0) : tp.kappa(pc[c], Tc[c]) / tp.Cp(pc[c], Tc[c]);
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (v.active(v.m.nInternalFaces + b) == 0) {
                    rb[b] = 0;
                    mb[b] = 0;
                    ab[b] = 0;
                    return;
                }
                const thermo::ThermoProperties tp = mv.face(b);
                rb[b] = tp.rho(pb[b], Tb[b]);
                mb[b] = solid ? scalar(0) : tp.mu(pb[b], Tb[b]);
                ab[b] = solid ? scalar(0) : tp.kappa(pb[b], Tb[b]) / tp.Cp(pb[b], Tb[b]);
            });
        if (ctx.nGhosts() > 0) {
            s.rho->updateGhosts();
            s.mu->updateGhosts();
        }
    }
}

void IcoReactingMultiphaseInterSolver::updateRho() {
    Array<scalar> c, b;
    mixtureSum(Property::rho, c, b);
    rho_->internal() = std::move(c);
    rho_->boundary() = std::move(b);
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void IcoReactingMultiphaseInterSolver::updateViscosity() {
    // CompressibleTurbulenceModel::nu() = mixture mu/rho.
    Array<scalar> mc, mb;
    mixtureSum(Property::mu, mc, mb);
    mu_->internal() = std::move(mc);
    mu_->boundary() = std::move(mb);
    if (ctx_->nGhosts() > 0) mu_->updateGhosts();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* mi = mu_->internal().data();
    const scalar* mbv = mu_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    scalar* ni = nu_->internal().data();
    scalar* nbv = nu_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ni[i] = mi[i] / ri[i]; });
    parallel_for(nb, VELA_LAMBDA(label i) { nbv[i] = rb[i] != 0 ? mbv[i] / rb[i] : scalar(0); });
}

void IcoReactingMultiphaseInterSolver::solveContinuity() {
    // solve(fvm::ddt(rho) + fvc::div(rhoPhi)), diagonal: rho = source/diag.
    const fv::FvView v = ctx_->view();
    const auto d = fv::fvc::div(*rhoPhi_);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* di = d.internal().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar diag = rDt * V;
            scalar src = rDt * r0[c] * V;
            src -= V * di[c];
            r[c] = src / diag;
        });
    log_ << "diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0\n";
}

void IcoReactingMultiphaseInterSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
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

void IcoReactingMultiphaseInterSolver::logScalarRange(const std::string& what, const fv::volScalarField& f,
                                                      const char* sep) const {
    // min/max over cells and the active boundary faces (GeometricField).
    const fv::FvView v = ctx_->view();
    const scalar* c = f.internal().data();
    const scalar* b = f.boundary().data();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar big = std::numeric_limits<scalar>::max();
    scalar mx = parallel_max<scalar>(nc, VELA_LAMBDA(label i) { return c[i]; }, -big);
    scalar mn = -parallel_max<scalar>(nc, VELA_LAMBDA(label i) { return -c[i]; }, -big);
    if (nb > 0) {
        mx = std::max(mx, parallel_max<scalar>(
                              nb, VELA_LAMBDA(label i) { return v.active(v.m.nInternalFaces + i) ? b[i] : -big; },
                              -big));
        mn = std::min(mn, -parallel_max<scalar>(
                              nb, VELA_LAMBDA(label i) { return v.active(v.m.nInternalFaces + i) ? -b[i] : -big; },
                              -big));
    }
    mx = parallel::max(mx);
    mn = -parallel::max(-mn);
    log_ << what << num(mn) << sep << num(mx) << "\n";
}

// ============================================================== alpha

void IcoReactingMultiphaseInterSolver::inflowBoundaryFlux(fv::surfaceScalarField& corr,
                                                          const fv::volScalarField& psi) const {
    const fv::FvView v = ctx_->view();
    const label nInt = v.m.nInternalFaces;
    scalar* o = corr.values().data();
    const scalar* ph = phi_->values().data();
    const scalar* pb = psi.boundary().data();
    parallel_for(
        ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) {
            const label f = nInt + b;
            if (v.active(f) == 0) return;
            if (ph[f] < 0) o[f] = pb[b] * ph[f];
        });
}

fv::surfaceScalarField IcoReactingMultiphaseInterSolver::alphaCorrection(label i, fv::surfaceScalarField& phic) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    const fv::surfaceScalarField& phi = *phi_;
    const label n = nPhases();
    Phase& pi = phases_[static_cast<std::size_t>(i)];
    fv::volScalarField& ai = *pi.alpha;
    const fv::GradScheme gradI = schemes_.grad("grad(" + ai.name() + ")");
    // fvc::flux(phi, alpha1, "div(phi,alpha.<phase1>)")
    const fv::DivScheme alphaScheme = schemes_.div("div(phi," + ai.name() + ")");
    const auto aif = fv::fvc::interpolate(phi, ai, alphaScheme.interp, gradI);
    fv::surfaceScalarField c(ctx, "phi" + ai.name() + "Corr");
    {
        scalar* o = c.values().data();
        const scalar* ph = phi.values().data();
        const scalar* af = aif.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * af[f] : scalar(0); });
    }
    for (label j = 0; j < n; ++j) {
        if (j == i) continue;
        const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
        const scalar cAlpha = cAlphas_.at(sortedPair(pi.name, phases_[static_cast<std::size_t>(j)].name));
        // phic = min(cAlpha phic, max(phic)), cumulative over the pairs.
        {
            scalar* pc = phic.values().data();
            const scalar mx = parallel::max(parallel_max<scalar>(
                nf, VELA_LAMBDA(label f) { return v.active(f) != 0 ? pc[f] : scalar(0); }, scalar(0)));
            parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = minS(cAlpha * pc[f], mx); });
        }
        const auto nh = nHatf(i, j);
        fv::surfaceScalarField mphir(ctx, "-phir");
        {
            scalar* m = mphir.values().data();
            const scalar* pc = phic.values().data();
            const scalar* h = nh.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = -(pc[f] * h[f]); });
        }
        const fv::DivScheme rs = schemes_.div("div(phir," + aj.name() + "," + ai.name() + ")");
        const fv::GradScheme gradJ = schemes_.grad("grad(" + aj.name() + ")");
        const auto ajf = fv::fvc::interpolate(mphir, aj, rs.interp, gradJ);
        fv::surfaceScalarField mflux(ctx, "-flux(-phir,alpha)");
        {
            scalar* m = mflux.values().data();
            const scalar* p = mphir.values().data();
            const scalar* a = ajf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
        }
        const auto air = fv::fvc::interpolate(mflux, ai, rs.interp, gradI);
        scalar* o = c.values().data();
        const scalar* m = mflux.values().data();
        const scalar* a = air.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) o[f] += m[f] * a[f];
            });
    }
    inflowBoundaryFlux(c, ai);
    return c;
}

fv::surfaceScalarField IcoReactingMultiphaseInterSolver::implicitUpwind(fv::volScalarField& psi,
                                                                        const Array<scalar>& psi0, scalar dt,
                                                                        const Array<scalar>& Sp,
                                                                        const Array<scalar>& Su,
                                                                        const std::string& solverName) {
    // EulerDdt(psi) + Gauss upwind div(phi, psi) == Su + fvm::Sp(Sp, psi)
    const fv::FvView v = ctx_->view();
    static const fv::DivScheme upwind = fv::parseDivScheme("Gauss upwind");
    fv::fvScalarMatrix M = fv::fvm::div(*phi_, psi, upwind);
    const scalar rDt = scalar(1) / dt;
    scalar* D = M.ldu().diag().data();
    scalar* S = M.source().data();
    const scalar* p0 = psi0.data();
    const scalar* sp = Sp.data();
    const scalar* su = Su.data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            D[c] = rDt * V + D[c];
            S[c] = rDt * p0[c] * V + S[c];
            D[c] -= V * sp[c];
            S[c] += V * su[c];
        });
    logSolve(M.solve(linearSolver(solverName)));
    return M.flux();
}

void IcoReactingMultiphaseInterSolver::calculateSuSp() {
    const label nc = ctx_->nCells();
    for (const auto& [i1, i2] : totalPairs_) {
        const label m12 = massTransferModel(i1, i2), m21 = massTransferModel(i2, i1);
        if (m12 < 0 && m21 < 0) {
            // dmdtNet = 0: adds nothing (since v2006: its ddtAlphaMax is 0).
            if (io::esiSince(2006)) ddtAlphaMax_ = 0;
            continue;
        }
        PhaseState& s1 = states_[static_cast<std::size_t>(i1)];
        PhaseState& s2 = states_[static_cast<std::size_t>(i2)];
        const scalar* r1 = s1.rho->internal().data();
        const scalar* r2 = s2.rho->internal().data();
        const scalar* d12 = m12 >= 0 ? massTransfer_[static_cast<std::size_t>(m12)].dmdt->internal().data() : nullptr;
        const scalar* d21 = m21 >= 0 ? massTransfer_[static_cast<std::size_t>(m21)].dmdt->internal().data() : nullptr;
        const scalar* a1 = phases_[static_cast<std::size_t>(i1)].alpha->internal().data();
        const scalar* a2 = phases_[static_cast<std::size_t>(i2)].alpha->internal().data();
        scalar* Sp1 = s1.Sp.data();
        scalar* Su1 = s1.Su.data();
        scalar* Sp2 = s2.Sp.data();
        scalar* Su2 = s2.Su.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar coeffs1 = scalar(1) / r1[c];
                const scalar coeffs2 = scalar(1) / r2[c];
                const scalar dmdt21 = d21 ? d21[c] : scalar(0);
                const scalar dmdt12 = d12 ? d12[c] : scalar(0);
                const scalar net = dmdt21 - dmdt12;
                const scalar c12 = coeffs1 - coeffs2;
                {
                    const scalar d = net;
                    const scalar aL = maxS(minS(a1[c], scalar(1)), scalar(0));
                    Su1[c] += coeffs1 * d;
                    if (d > 0) {
                        if (c12 > 0)
                            Sp1[c] -= d * c12;
                        else if (c12 < 0)
                            Su1[c] -= d * c12 * aL;
                    } else if (d < 0) {
                        if (c12 > 0)
                            Su1[c] -= d * c12 * aL;
                        else if (c12 < 0)
                            Sp1[c] -= d * c12;
                    }
                }
                {
                    const scalar d = -net;
                    const scalar c21 = -c12;
                    const scalar aL = maxS(minS(a2[c], scalar(1)), scalar(0));
                    Su2[c] += coeffs2 * d;
                    if (d > 0) {
                        if (c21 > 0)
                            Sp2[c] -= d * c21;
                        else if (c21 < 0)
                            Su2[c] -= d * c21 * aL;
                    } else if (d < 0) {
                        if (c21 > 0)
                            Su2[c] -= c21 * d * aL;
                        else if (c21 < 0)
                            Sp2[c] -= d * c21;
                    }
                }
            });
        // ddtAlphaMax = max(ddtAlphaMax, gMax(dmdt21 coeffs1), gMax(dmdt12 coeffs2))
        const scalar m1 = parallel_max<scalar>(
            nc, VELA_LAMBDA(label c) { return (d21 ? d21[c] : scalar(0)) * (scalar(1) / r1[c]); },
            -std::numeric_limits<scalar>::max());
        const scalar m2 = parallel_max<scalar>(
            nc, VELA_LAMBDA(label c) { return (d12 ? d12[c] : scalar(0)) * (scalar(1) / r2[c]); },
            -std::numeric_limits<scalar>::max());
        // Since v2006 it is assigned per pair (the last pair's value stays).
        const scalar pairMax = parallel::max(std::max(m1, m2));
        ddtAlphaMax_ = io::esiSince(2006) ? pairMax : std::max(ddtAlphaMax_, pairMax);
    }
}

label IcoReactingMultiphaseInterSolver::massTransferModel(label i, label j) const {
    for (std::size_t m = 0; m < massTransfer_.size(); ++m)
        if (massTransfer_[m].from == i && massTransfer_[m].to == j) return static_cast<label>(m);
    return -1;
}

void IcoReactingMultiphaseInterSolver::solveFluid() {
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (!io::esiSince(2006) || nAlphaSubCycles_ <= 1) {
        solveAlphasPass(dt, nAlphaSubCycles_);
        return;
    }
    // multiphaseSystem::solve since v2006: subCycle of the first phase around the
    // whole solveAlphas, each sub-cycle of dt/n from the phase fractions at
    // its start (every phase's old time follows the sub-cycle's time
    // index); rhoPhi = sum (dt_sub/dt) rhoPhi_sub. After the sub-cycles the
    // first phase's old time is the step's again, the others keep the last
    // sub-cycle's start.
    const label nSub = nAlphaSubCycles_;
    const label nf = ctx_->nFaces();
    const scalar dts = dt / static_cast<scalar>(nSub);
    const scalar w = dts / dt;
    const Array<scalar> stepOld0 = alphaStep_[0].clone();
    Array<scalar> sum(nf);
    scalar* sm = sum.data();
    parallel_for(nf, VELA_LAMBDA(label f) { sm[f] = 0; });
    // timeVaryingMassSorption phase fraction conditions follow the
    // sub-steps' old times and time step.
    const auto eachSorption = [&](const auto& fn) {
        for (Phase& ph : phases_)
            for (label pi = 0; pi < static_cast<label>(ctx_->patches().size()); ++pi)
                if (auto* ms = dynamic_cast<fv::TimeVaryingMassSorptionPatchField*>(&ph.alpha->patchField(pi))) fn(*ms);
    };
    for (label k = 0; k < nSub; ++k) {
        for (std::size_t i = 0; i < phases_.size(); ++i) {
            alphaStep_[i] = phases_[i].alpha->internal().clone();
        }
        eachSorption([&](fv::TimeVaryingMassSorptionPatchField& ms) { ms.beginSubStep(dts); });
        solveAlphasPass(dts, 1);
        const scalar* rp = rhoPhi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { sm[f] += w * rp[f]; });
    }
    rhoPhi_->values() = std::move(sum);
    eachSorption([](fv::TimeVaryingMassSorptionPatchField& ms) { ms.endSubCycle(); });
    alphaStep_[0] = stepOld0.clone();
}

void IcoReactingMultiphaseInterSolver::solveAlphasPass(scalar dt, label nSub) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const label n = nPhases();
    const scalar rDt = scalar(1) / dt;
    const bool since2006 = io::esiSince(2006);
    ddtAlphaMax_ = 0;

    // phic = |phi/|Sf||, zero on non-coupled boundary faces.
    fv::surfaceScalarField phic(ctx, "phic", scalar(0));
    {
        scalar* pc = phic.values().data();
        const scalar* ph = phi_->values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                pc[f] = (v.active(f) != 0 && f < v.m.nInternalFaces) ? absS(ph[f] / v.m.magSf[f]) : scalar(0);
            });
    }
    const Array<scalar> divU = fv::fvc::div(*phi_).internal().clone();
    for (label acorr = 0; acorr < nAlphaCorrectors_; ++acorr) {
        std::vector<fv::surfaceScalarField> corrs;
        corrs.reserve(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) corrs.push_back(alphaCorrection(i, phic));
        // Su = div(phi) min(max(alpha, 0), 1), Sp = 0, then the mass transfer.
        // Since v2006 MassTransferPhaseSystem::alphaTransfer adds the div(phi)
        // term once per total phase pair the phase is in.
        for (label i = 0; i < n; ++i) {
            PhaseState& s = states_[static_cast<std::size_t>(i)];
            s.Su = Array<scalar>(nc);
            s.Sp = Array<scalar>(nc);
            scalar* su = s.Su.data();
            scalar* sp = s.Sp.data();
            const scalar* du = divU.data();
            const scalar* a = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
            label times = 1;
            if (since2006) {
                times = 0;
                for (const auto& [i1, i2] : totalPairs_)
                    if (i1 == i || i2 == i) ++times;
            }
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar x = du[c] * minS(maxS(a[c], scalar(0)), scalar(1));
                    scalar t = 0;
                    for (label r = 0; r < times; ++r) t += x;
                    su[c] = t;
                    sp[c] = 0;
                });
        }
        calculateSuSp();
        for (label i = 0; i < n; ++i) {
            Phase& pi = phases_[static_cast<std::size_t>(i)];
            PhaseState& s = states_[static_cast<std::size_t>(i)];
            fv::mules::limitCorr(*pi.alpha, alphaStep_[static_cast<std::size_t>(i)], rDt, *phi_,
                                 corrs[static_cast<std::size_t>(i)], scalar(1), scalar(0), pi.mules, nullptr,
                                 nullptr, s.Sp.data(), s.Su.data());
        }
        {
            std::vector<fv::surfaceScalarField*> ptrs;
            for (auto& c : corrs) ptrs.push_back(&c);
            fv::mules::limitSum(ptrs);
        }
        for (label i = 0; i < n; ++i) {
            Phase& pi = phases_[static_cast<std::size_t>(i)];
            PhaseState& s = states_[static_cast<std::size_t>(i)];
            fv::volScalarField& a = *pi.alpha;
            fv::surfaceScalarField& phiAlpha = corrs[static_cast<std::size_t>(i)];
            const Array<scalar>& a0 = alphaStep_[static_cast<std::size_t>(i)];
            {
                const auto fl = implicitUpwind(a, a0, dt, s.Sp, s.Su, a.name());
                scalar* o = phiAlpha.values().data();
                const scalar* b = fl.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] += b[f]; });
            }
            scalar* ap = s.alphaPhi->values().data();
            if (nSub > 1) {
                const scalar dts = dt / static_cast<scalar>(nSub);
                const scalar rDts = scalar(1) / dts;
                Array<scalar> psi0 = a0.clone();
                for (label k = 1; k <= nSub; ++k) {
                    // (index Sp), (Su - (index - 1) Sp alpha1)
                    Array<scalar> spk(nc), suk(nc);
                    {
                        scalar* o1 = spk.data();
                        scalar* o2 = suk.data();
                        const scalar* sp = s.Sp.data();
                        const scalar* su = s.Su.data();
                        const scalar* x = a.internal().data();
                        const scalar kk = static_cast<scalar>(k), km = static_cast<scalar>(k - 1);
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                o1[c] = kk * sp[c];
                                o2[c] = su[c] - km * sp[c] * x[c];
                            });
                    }
                    const Array<scalar> before = a.internal().clone();
                    fv::mules::explicitSolve(a, psi0, rDts, *phi_, phiAlpha, scalar(1), scalar(0), pi.mules,
                                             nullptr, spk.data(), suk.data());
                    log_ << "MULES: Solving for " << a.name() << "\n";
                    const scalar* p = phiAlpha.values().data();
                    if (k == 1)
                        parallel_for(nf, VELA_LAMBDA(label f) { ap[f] = p[f]; });
                    else
                        parallel_for(nf, VELA_LAMBDA(label f) { ap[f] += p[f]; });
                    // The next sub-cycle's old time is this one's result.
                    psi0 = a.internal().clone();
                    (void)before;
                }
                const scalar ns = static_cast<scalar>(nSub);
                parallel_for(nf, VELA_LAMBDA(label f) { ap[f] /= ns; });
            } else {
                fv::mules::explicitSolve(a, a0, rDt, *phi_, phiAlpha, scalar(1), scalar(0), pi.mules, nullptr,
                                         s.Sp.data(), s.Su.data());
                log_ << "MULES: Solving for " << a.name() << "\n";
                const scalar* p = phiAlpha.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { ap[f] = p[f]; });
            }
        }
        if (acorr != nAlphaCorrectors_ - 1) continue;

        // rhoPhi = sum over the moving phases of interpolate(rho_i) alphaPhi_i
        // (a static phase's alphaPhi() is reset to zero when asked for).
        scalar* rp = rhoPhi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { rp[f] = 0; });
        Array<scalar> sumC(nc), sumB(nb);
        scalar* sc = sumC.data();
        scalar* sb = sumB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { sc[c] = 0; });
        parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = 0; });
        for (label i = 0; i < n; ++i) {
            const fv::volScalarField& a = *phases_[static_cast<std::size_t>(i)].alpha;
            const scalar* x = a.internal().data();
            const scalar* xb = a.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { sc[c] += x[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { sb[b] += xb[b]; });
            const PhaseState& s = states_[static_cast<std::size_t>(i)];
            if (!s.moving()) continue;
            const auto rf = fv::fvc::interpolate(*s.rho);
            const scalar* r = rf.values().data();
            const scalar* ap = s.alphaPhi->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) rp[f] += r[f] * ap[f];
                });
        }
        {
            using Stats = SumsMaxes<2>;
            const Stats q = reduceStats(parallel_sum<Stats>(
                nc, VELA_LAMBDA(label c) {
                    Stats e;
                    e.v[0] = sc[c] * v.m.V[c];
                    e.v[1] = v.m.V[c];
                    e.v[2] = sc[c];
                    e.v[3] = -sc[c];
                    return e;
                }));
            log_ << "Phase-sum volume fraction, min, max = " << num(q.v[0] / q.v[1]) << ' ' << num(-q.v[3]) << ' '
                 << num(q.v[2]) << "\n";
        }
        // alpha += alpha (1 - sumAlpha); fixedValue and mixed conditions
        // (inletOutlet included) ignore the update.
        for (label i = 0; i < n; ++i) {
            Phase& pi = phases_[static_cast<std::size_t>(i)];
            fv::volScalarField& a = *pi.alpha;
            if (pi.updatable.size() != nb) pi.updatable = euler::reactingArithmeticFaces(a).clone();
            const scalar* u = pi.updatable.data();
            scalar* x = a.internal().data();
            scalar* xb = a.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { x[c] += x[c] * (scalar(1) - sc[c]); });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (u[b] != 0) xb[b] += xb[b] * (scalar(1) - sb[b]);
                });
            using Stats = SumsMaxes<2>;
            const Stats q = reduceStats(parallel_sum<Stats>(
                nc, VELA_LAMBDA(label c) {
                    Stats e;
                    e.v[0] = x[c] * v.m.V[c];
                    e.v[1] = v.m.V[c];
                    e.v[2] = x[c];
                    e.v[3] = -x[c];
                    return e;
                }));
            log_ << a.name() << " volume fraction = " << num(q.v[0] / q.v[1]) << "  Min(alpha) = " << num(-q.v[3])
                 << "  Max(alpha) = " << num(q.v[2]) << "\n";
        }
    }
    alpha1_->internal() = phases_[0].alpha->internal().clone();
    alpha1_->boundary() = phases_[0].alpha->boundary().clone();
    profileMark("alpha equation");
}

// ============================================================== species

void IcoReactingMultiphaseInterSolver::solveSpecies() {
    for (label k = 0; k < nPhases(); ++k)
        if (states_[static_cast<std::size_t>(k)].kind == Kind::multiComponentMoving) solvePhaseSpecies(k);
    profileMark("species");
}

void IcoReactingMultiphaseInterSolver::solvePhaseSpecies(label k) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const label n = nPhases();
    PhaseState& s = states_[static_cast<std::size_t>(k)];
    thermo::FluidThermo& th = *s.thermo;
    const label nSp = th.nSpecies();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar rDt = scalar(1) / dt;
    const fv::volScalarField& alpha1 = *phases_[static_cast<std::size_t>(k)].alpha;

    // The sources: massSpeciesTransfer for every specie a mass transfer
    // model names (Su_phase + Sp_phase alpha.oldTime()), zero otherwise.
    std::vector<Array<scalar>> Sus(static_cast<std::size_t>(nSp)), Sps(static_cast<std::size_t>(nSp));
    for (label i = 0; i < nSp; ++i) {
        Sus[static_cast<std::size_t>(i)] = Array<scalar>(nc);
        Sps[static_cast<std::size_t>(i)] = Array<scalar>(nc);
        scalar* su = Sus[static_cast<std::size_t>(i)].data();
        scalar* sp = Sps[static_cast<std::size_t>(i)].data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                su[c] = 0;
                sp[c] = 0;
            });
        const std::string yname = th.Y(i).name();
        for (const MassTransfer& m : massTransfer_) {
            if (m.species != yname) continue;
            const scalar* pSu = s.Su.data();
            const scalar* pSp = s.Sp.data();
            const scalar* a0 = alphaStep_[static_cast<std::size_t>(k)].data();
            parallel_for(nc, VELA_LAMBDA(label c) { su[c] += pSu[c] + pSp[c] * a0[c]; });
        }
    }

    // phir = sum over the other phases of phic nHatf(alpha1, alpha2), phic =
    // min(cYi |phi/|Sf||, max), zero on non-coupled boundary faces.
    fv::surfaceScalarField phir(ctx, "phir", scalar(0));
    {
        Array<scalar> phicA(nf);
        scalar* pc = phicA.data();
        const scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = v.active(f) != 0 ? absS(ph[f] / v.m.magSf[f]) : scalar(0); });
        const scalar mx = parallel::max(parallel_max<scalar>(nf, VELA_LAMBDA(label f) { return pc[f]; }, scalar(0)));
        const scalar cY = s.cYi;
        parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = minS(cY * pc[f], mx); });
        scalar* pr = phir.values().data();
        for (label j = 0; j < n; ++j) {
            if (j == k) continue;
            const auto nh = nHatf(k, j);
            const scalar* h = nh.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { pr[f] += pc[f] * h[f]; });
        }
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const label f = v.m.nInternalFaces + b;
                if (v.active(f) != 0) pr[f] = 0;
            });
    }
    const fv::DivScheme rs = schemes_.div("div(Yiphir," + alpha1.name() + ")");
    std::vector<fv::surfaceScalarField> corrs;
    corrs.reserve(static_cast<std::size_t>(nSp));
    for (label i = 0; i < nSp; ++i) {
        fv::volScalarField& Yi = *s.X[static_cast<std::size_t>(i)];
        corrs.emplace_back(ctx, "phi" + Yi.name() + "Corr", scalar(0));
        if (i == s.inert) continue;
        fv::surfaceScalarField& c = corrs.back();
        const fv::GradScheme gradY = schemes_.grad("grad(" + Yi.name() + ")");
        const fv::DivScheme ys = schemes_.div("div(phi," + Yi.name() + ")");
        {
            const auto yf = fv::fvc::interpolate(*phi_, Yi, ys.interp, gradY);
            scalar* o = c.values().data();
            const scalar* ph = phi_->values().data();
            const scalar* y = yf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * y[f] : scalar(0); });
        }
        for (label j = 0; j < n; ++j) {
            if (j == k) continue;
            const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
            fv::surfaceScalarField mphir(ctx, "-phir");
            {
                scalar* m = mphir.values().data();
                const scalar* p = phir.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = -p[f]; });
            }
            const auto ajf = fv::fvc::interpolate(mphir, aj, rs.interp, schemes_.grad("grad(" + aj.name() + ")"));
            fv::surfaceScalarField mflux(ctx, "-flux(-phir,alpha)");
            {
                scalar* m = mflux.values().data();
                const scalar* p = mphir.values().data();
                const scalar* a = ajf.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
            }
            const auto yr = fv::fvc::interpolate(mflux, Yi, rs.interp, gradY);
            scalar* o = c.values().data();
            const scalar* m = mflux.values().data();
            const scalar* y = yr.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += m[f] * y[f];
                });
        }
        inflowBoundaryFlux(c, Yi);
        fv::mules::limitCorr(Yi, s.Xold[static_cast<std::size_t>(i)], rDt, *phi_, c, scalar(1), scalar(0),
                             s.Xmules[static_cast<std::size_t>(i)], nullptr, nullptr, Sps[static_cast<std::size_t>(i)].data(),
                             Sus[static_cast<std::size_t>(i)].data());
    }
    Array<scalar> YtC(nc), YtB(nb);
    scalar* ytc = YtC.data();
    scalar* ytb = YtB.data();
    parallel_for(nc, VELA_LAMBDA(label c) { ytc[c] = 0; });
    parallel_for(nb, VELA_LAMBDA(label b) { ytb[b] = 0; });
    for (label i = 0; i < nSp; ++i) {
        if (i == s.inert) continue;
        fv::volScalarField& Yi = *s.X[static_cast<std::size_t>(i)];
        fv::surfaceScalarField& c = corrs[static_cast<std::size_t>(i)];
        const Array<scalar>& y0 = s.Xold[static_cast<std::size_t>(i)];
        {
            const auto fl = implicitUpwind(Yi, y0, dt, Sps[static_cast<std::size_t>(i)],
                                           Sus[static_cast<std::size_t>(i)], Yi.name() + "Final");
            scalar* o = c.values().data();
            const scalar* b = fl.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] += b[f]; });
        }
        fv::mules::explicitSolve(Yi, y0, rDt, *phi_, c, scalar(1), scalar(0), s.Xmules[static_cast<std::size_t>(i)],
                                 nullptr, Sps[static_cast<std::size_t>(i)].data(),
                                 Sus[static_cast<std::size_t>(i)].data());
        log_ << "MULES: Solving for " << Yi.name() << "\n";
        if (addDiffusion_[static_cast<std::size_t>(k)] != 0) {
            // v2412 addDiffusion: fvm::ddt(Yi) - fvc::ddt(Yi)
            // - fvm::laplacian(alpha nut/Sct, Yi), solver diffusion<Yi>.
            const fv::volScalarField* nut = turbulence_->findField("nut");
            fv::volScalarField gamma = calculated(ctx, "((" + alpha1.name() + "*nut)|Sct)");
            {
                const scalar Sct = Sct_[static_cast<std::size_t>(k)];
                scalar* gi = gamma.internal().data();
                scalar* gb = gamma.boundary().data();
                const scalar* ai = alpha1.internal().data();
                const scalar* ab = alpha1.boundary().data();
                const scalar* ti = nut ? nut->internal().data() : nullptr;
                const scalar* tb = nut ? nut->boundary().data() : nullptr;
                parallel_for(nc, VELA_LAMBDA(label c) { gi[c] = ti ? ai[c] * ti[c] / Sct : scalar(0); });
                parallel_for(nb, VELA_LAMBDA(label b) { gb[b] = tb ? ab[b] * tb[b] / Sct : scalar(0); });
            }
            const std::string lname = "laplacian(" + gamma.name() + "," + Yi.name() + ")";
            const fv::GradScheme gradY = schemes_.grad("grad(" + Yi.name() + ")");
            fv::fvScalarMatrix M = fv::fvm::laplacian(gamma, Yi, schemes_.laplacian(lname), gradY);
            M.negate();
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* y = Yi.internal().data();
                const scalar* yo = y0.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        D[c] = rDt * V + D[c];
                        S[c] = (rDt * yo[c] * V + V * (rDt * (y[c] - yo[c]))) + S[c];
                    });
            }
            logSolve(M.solve(linearSolver("diffusion" + Yi.name())));
            Yi.correctBoundaryConditions();
        }
        const scalar* x = Yi.internal().data();
        const scalar* xb = Yi.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label cc) { ytc[cc] += x[cc]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ytb[b] += xb[b]; });
    }
    // X_inert = 1 - Yt, then max(0) (cells and every boundary face).
    {
        fv::volScalarField& Xin = *s.X[static_cast<std::size_t>(s.inert)];
        scalar* xc = Xin.internal().data();
        Array<scalar> xb(nb);
        scalar* xbp = xb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { xc[c] = scalar(1) - ytc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { xbp[b] = scalar(1) - ytb[b]; });
        euler::assignBoundary(Xin, xb);
        scalar* xo = Xin.internal().data();
        scalar* xbo = Xin.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { xo[c] = maxS(xo[c], scalar(0)); });
        parallel_for(nb, VELA_LAMBDA(label b) { xbo[b] = maxS(xbo[b], scalar(0)); });
    }
    massFractionsFromX(k);
}

void IcoReactingMultiphaseInterSolver::massFractionsFromX(label k) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    PhaseState& s = states_[static_cast<std::size_t>(k)];
    thermo::FluidThermo& th = *s.thermo;
    const thermo::ThermoSettings& ts = th.settings();
    const label nSp = th.nSpecies();
    Array<scalar> Wc(nc), Wb(nb);
    scalar* wc = Wc.data();
    scalar* wb = Wb.data();
    for (label i = 0; i < nSp; ++i) {
        const scalar Wi = ts.speciesProps[static_cast<std::size_t>(i)].W;
        const scalar* x = s.X[static_cast<std::size_t>(i)]->internal().data();
        const scalar* xb = s.X[static_cast<std::size_t>(i)]->boundary().data();
        if (i == 0) {
            parallel_for(nc, VELA_LAMBDA(label c) { wc[c] = x[c] * Wi; });
            parallel_for(nb, VELA_LAMBDA(label b) { wb[b] = xb[b] * Wi; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { wc[c] += x[c] * Wi; });
            parallel_for(nb, VELA_LAMBDA(label b) { wb[b] += xb[b] * Wi; });
        }
    }
    for (label i = 0; i < nSp; ++i) {
        const scalar Wi = ts.speciesProps[static_cast<std::size_t>(i)].W;
        fv::volScalarField& Y = th.Y(i);
        const scalar* x = s.X[static_cast<std::size_t>(i)]->internal().data();
        const scalar* xb = s.X[static_cast<std::size_t>(i)]->boundary().data();
        scalar* yc = Y.internal().data();
        Array<scalar> yb(nb);
        scalar* ybp = yb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = x[c] * Wi / wc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ybp[b] = wb[b] != 0 ? xb[b] * Wi / wb[b] : scalar(0); });
        euler::assignBoundary(Y, yb);
        logScalarRange(Y.name() + " mass fraction =   Min(Y) = ", Y, "  Max(Y) = ");
    }
}

// ============================================================== energy

void IcoReactingMultiphaseInterSolver::leeRate(std::size_t mi, Array<scalar>& cells, Array<scalar>& boundary) const {
    leeRate(mi, Told_, ToldB_, cells, boundary);
}

void IcoReactingMultiphaseInterSolver::leeRate(std::size_t mi, const Array<scalar>& Tc, const Array<scalar>& Tb,
                                               Array<scalar>& cells, Array<scalar>& boundary) const {
    // Lee::Kexp(T): C from rho_from (T0 - Tact) pos(from - alphaMin)
    // pos(T0 - Tact)/Tact, from = clamp01(alpha_from), T0 = T.oldTime()
    // (v1912's heatTransfer; v2412's correctMassSources: T); C < 0 turns
    // it around (Tact - T0).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const MassTransfer& m = massTransfer_[mi];
    const fv::volScalarField& af = *phases_[static_cast<std::size_t>(m.from)].alpha;
    const fv::volScalarField& rf = *states_[static_cast<std::size_t>(m.from)].rho;
    cells = Array<scalar>(ctx_->nCellsWithGhosts());
    boundary = Array<scalar>(nb);
    const scalar C = m.C, Ta = m.Tactivate, aMin = m.alphaMin;
    const bool positive = C > 0;
    const auto rate = [=] VELA_HD(scalar a, scalar r, scalar T0) {
        const scalar from = clamp01(a);
        if (positive) return C * from * r * (T0 - Ta) * posS(from - aMin) * posS(T0 - Ta) / Ta;
        return -C * from * r * posS(from - aMin) * (Ta - T0) * posS(Ta - T0) / Ta;
    };
    {
        scalar* o = cells.data();
        const scalar* a = af.internal().data();
        const scalar* r = rf.internal().data();
        const scalar* t0 = Tc.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rate(a[c], r[c], t0[c]); });
    }
    {
        scalar* o = boundary.data();
        const scalar* a = af.boundary().data();
        const scalar* r = rf.boundary().data();
        const scalar* t0 = Tb.data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                o[b] = v.active(v.m.nInternalFaces + b) != 0 ? rate(a[b], r[b], t0[b]) : scalar(0);
            });
    }
}

std::vector<scalar> IcoReactingMultiphaseInterSolver::interfaceAreaV2412(label k, scalar iso, std::vector<char>* cut) {
    // cutCellIso of the point values of alpha_k (volPointInterpolation) at
    // iso: |isoface area|/V in the cut cells.
    const PolyMesh& pm = polyMeshRef();
    if (!isoCut_) {
        fv::IsoAdvection::Controls c;
        c.v2412 = true;
        isoCut_ = std::make_unique<fv::IsoAdvection>(pm, c);
        // Decomposed: point values add the copies across processors.
        if (parallel::nRanks() > 1) isoCut_->setProcessorPatches(parallel::processorPatches(pm, case_.meshExtras()));
        isoCutTimeIndex_ = time_->timeIndex();
    } else if (meshMoving() && isoCutTimeIndex_ != time_->timeIndex()) {
        isoCut_->meshMoved();
        isoCutTimeIndex_ = time_->timeIndex();
    }
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField& af = *phases_[static_cast<std::size_t>(k)].alpha;
    const std::vector<label>& pf = ctx.mesh().polyFaces();
    const label nIntP = pm.nInternalFaces(), nIntFv = ctx.nInternalFaces(), nc = ctx.nCells();
    std::vector<scalar> alpha = af.internalToHost();
    alpha.resize(static_cast<std::size_t>(nc));
    std::vector<scalar> alphaB = af.boundaryToHost();
    if (nIntFv > nIntP) {
        // Coupled faces held as internal faces: the neighbour cell value.
        af.updateGhosts();
        const std::vector<scalar> full = af.internal().toHost();
        for (label i = nIntP; i < nIntFv; ++i) {
            const std::size_t b = static_cast<std::size_t>(pf[static_cast<std::size_t>(i)] - nIntP);
            alphaB[b] = full[static_cast<std::size_t>(nc + i - nIntP)];
        }
    }
    return isoCut_->isoFaceAreaDensity(alpha, alphaB, iso, cut);
}

void IcoReactingMultiphaseInterSolver::kineticInterface(std::size_t mi) {
    // kineticGasEvaporation::updateInterface: cutCellIso of the point
    // values of alpha_from (volPointInterpolation) at isoAlpha;
    // interfaceArea = |isoface area|/V in the cut cells. Then
    // htc = 2|C|/(2 - |C|) L rhov/sqrt(2 pi Tact^3 R/Mv), L = |Hc_from -
    // Hc_to|, rhov = rho_to (C > 0) or rho_from.
    MassTransfer& m = massTransfer_[mi];
    const std::vector<scalar> area = interfaceAreaV2412(m.from, m.isoAlpha);
    const label nc = ctx_->nCells();
    const scalar pi = scalar(3.14159265358979323846);
    const scalar R = scalar(6.0221417930e+23) * scalar(1.38065e-23);
    const scalar Ta = m.Tactivate;
    const scalar HK = std::sqrt(2 * pi * Ta * Ta * Ta * R / m.Mv);
    const scalar aC = std::abs(m.C);
    const scalar coef = 2 * aC / (2 - aC) * std::abs(m.L) / HK;
    const PhaseState& rv = states_[static_cast<std::size_t>(m.C > 0 ? m.to : m.from)];
    const std::vector<scalar> rho = rv.rho->internalToHost();
    std::vector<scalar> ha(static_cast<std::size_t>(nc));
    for (std::size_t c = 0; c < ha.size(); ++c) ha[c] = coef * rho[c] * area[c];
    m.htcArea = Array<scalar>(ha);
}

std::vector<Vec3> IcoReactingMultiphaseInterSolver::nVolHatV2412(label a, label b) const {
    // gradAlphaf = clamp(alpha_b) grad(clamp(alpha_a)) - clamp(alpha_a)
    // grad(clamp(alpha_b)); n = gradAlphaf/(|gradAlphaf| + 1e-8/cbrt(average V)).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const fv::volScalarField A = normalAlpha(a), B = normalAlpha(b);
    const std::vector<Vec3> gA = fv::fvc::grad(A, schemes_.grad("grad(" + A.name() + ")")).internalToHost();
    const std::vector<Vec3> gB = fv::fvc::grad(B, schemes_.grad("grad(" + B.name() + ")")).internalToHost();
    const std::vector<scalar> av = A.internalToHost(), bv = B.internalToHost();
    const std::vector<scalar> V = ctx.mesh().hostCellVolumes();
    scalar sumV = 0;
    for (label c = 0; c < nc; ++c) sumV += V[static_cast<std::size_t>(c)];
    const scalar deltaN = scalar(1e-8) / std::cbrt(sumV / static_cast<scalar>(nc));
    std::vector<Vec3> n(static_cast<std::size_t>(nc));
    for (std::size_t c = 0; c < n.size(); ++c) {
        const Vec3 g = bv[c] * gA[c] - av[c] * gB[c];
        n[c] = g / (mag(g) + deltaN);
    }
    return n;
}

void IcoReactingMultiphaseInterSolver::interfaceKexpV2412(std::size_t mi, Array<scalar>& cells,
                                                          Array<scalar>& boundary) {
    MassTransfer& m = massTransfer_[mi];
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const std::size_t ncs = static_cast<std::size_t>(nc);
    std::vector<scalar> out(static_cast<std::size_t>(ctx.nCellsWithGhosts()), scalar(0));
    std::vector<char> isCut;
    const std::vector<scalar> cut = interfaceAreaV2412(m.from, m.isoAlpha, &isCut);
    const std::vector<scalar> T = T_->internalToHost();
    const std::vector<scalar> rhoTo = states_[static_cast<std::size_t>(m.to)].rho->internalToHost();
    switch (m.model) {
        case MassModel::interfaceOxideRate: {
            // mDot = C Salpha Soxide ST, Salpha = 1 in the cut cells,
            // Soxide = max((oxideCrit - alpha_to)/oxideCrit, 0),
            // ST = exp(1 - 1/max((T - Tsol)/(Tliq - Tsol), 1e-6)), plus
            // rho_to source() in the cells of timeVaryingMassSorption
            // patches of alpha_to.
            const fv::volScalarField& to = *phases_[static_cast<std::size_t>(m.to)].alpha;
            const std::vector<scalar> at = to.internalToHost();
            for (std::size_t c = 0; c < ncs; ++c) {
                const scalar Sa = isCut[c] != 0 ? scalar(1) : scalar(0);
                const scalar So = std::max((m.oxideCrit - at[c]) / m.oxideCrit, scalar(0));
                const scalar ST = std::exp(
                    scalar(1) - scalar(1) / std::max((T[c] - m.Tsolidus) / (m.Tliquidus - m.Tsolidus), scalar(1e-6)));
                out[c] = m.C * Sa * So * ST;
            }
            const PolyMesh& pm = polyMeshRef();
            for (label pi = 0; pi < static_cast<label>(ctx.patches().size()); ++pi) {
                const auto* ms = dynamic_cast<const fv::TimeVaryingMassSorptionPatchField*>(&to.patchField(pi));
                if (!ms) continue;
                const Patch& patch = ctx.patches()[static_cast<std::size_t>(pi)];
                const auto pp = std::find_if(pm.patches.begin(), pm.patches.end(),
                                             [&](const Patch& q) { return q.name == patch.name; });
                if (pp == pm.patches.end() || pp->size != patch.size)
                    throw std::logic_error("interfaceOxideRate: patch " + patch.name + " not found in the mesh");
                Array<scalar> src(patch.size);
                ms->source(to.internal().data(), src.data());
                const std::vector<scalar> sh = src.toHost();
                for (label i = 0; i < patch.size; ++i) {
                    const std::size_t c = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pp->start + i)]);
                    out[c] += rhoTo[c] * sh[static_cast<std::size_t>(i)];
                }
            }
            break;
        }
        case MassModel::diffusionGasEvaporation: {
            // XvSat = pSat(T)/p, YvSat = XvSat Wv/(XvSat Wv + (1 - XvSat) W);
            // Ygm = max(from YvSat + to Yv, 0); mDot = -pos(T - Tact) C rho_to
            // Dto (grad(Ygm) . nVolHatfv(to, from)) interfaceArea/(1 - YvSat).
            PhaseState& st = states_[static_cast<std::size_t>(m.to)];
            const thermo::FluidThermo& th = *st.thermo;
            const thermo::ThermoSettings& ts = th.settings();
            const std::string spName = m.species.substr(0, m.species.find('.'));
            label vi = -1;
            for (std::size_t i = 0; i < ts.species.size(); ++i)
                if (ts.species[i] == spName) vi = static_cast<label>(i);
            const thermo::ThermoProperties& vp = ts.speciesProps[static_cast<std::size_t>(vi)];
            const scalar Wv = static_cast<scalar>(vp.W);
            const fv::FvView v = ctx.view();
            const thermo::FluidThermo::MixtureView mv = th.mixtureView();
            Array<scalar> WcA(nc), WbA(nb);
            {
                scalar* wc = WcA.data();
                scalar* wb = WbA.data();
                parallel_for(nc, VELA_LAMBDA(label c) { wc[c] = mv.cell(c).W; });
                parallel_for(
                    nb,
                    VELA_LAMBDA(label b) { wb[b] = v.active(v.m.nInternalFaces + b) != 0 ? mv.face(b).W : scalar(1); });
            }
            const std::vector<scalar> Wc = WcA.toHost(), Wb = WbA.toHost();
            const std::vector<scalar> pc = pStatic_->internalToHost(), pb = pStatic_->boundaryToHost();
            const std::vector<scalar> Tb = T_->boundaryToHost();
            const fv::volScalarField& af = *phases_[static_cast<std::size_t>(m.from)].alpha;
            const fv::volScalarField& at = *phases_[static_cast<std::size_t>(m.to)].alpha;
            const fv::volScalarField& Yv = th.Y(vi);
            const std::vector<scalar> afc = af.internalToHost(), afb = af.boundaryToHost();
            const std::vector<scalar> atc = at.internalToHost(), atb = at.boundaryToHost();
            const std::vector<scalar> yc = Yv.internalToHost(), yb = Yv.boundaryToHost();
            const scalar A = m.antoineA, B = m.antoineB, Cc = m.antoineC;
            const auto yvSat = [&](scalar Tx, scalar px, scalar W) {
                const scalar XvSat = std::exp(A + B / (Cc + Tx)) / px;
                return XvSat * (Wv / (XvSat * Wv + (1 - XvSat) * W));
            };
            std::vector<scalar> ysC(ncs), gC(static_cast<std::size_t>(ctx.nCellsWithGhosts()), scalar(0)),
                gB(static_cast<std::size_t>(nb), scalar(0));
            for (std::size_t c = 0; c < ncs; ++c) {
                ysC[c] = yvSat(T[c], pc[c], Wc[c]);
                gC[c] = std::max(afc[c] * ysC[c] + atc[c] * yc[c], scalar(0));
            }
            const std::vector<char> activeB = [&] {
                std::vector<char> a(static_cast<std::size_t>(nb), 1);
                for (const Patch& p : ctx.patches())
                    if (p.type == "empty")
                        for (label i = 0; i < p.size; ++i)
                            a[static_cast<std::size_t>(p.start - ctx.nInternalFaces() + i)] = 0;
                return a;
            }();
            for (std::size_t b = 0; b < gB.size(); ++b)
                if (activeB[b]) gB[b] = std::max(afb[b] * yvSat(Tb[b], pb[b], Wb[b]) + atb[b] * yb[b], scalar(0));
            fv::volScalarField Ygm = calculated(ctx, "Ygm");
            Ygm.internal() = Array<scalar>(gC);
            Ygm.boundary() = Array<scalar>(gB);
            const std::vector<Vec3> gradY = fv::fvc::grad(Ygm, schemes_.grad("grad(Ygm)")).internalToHost();
            const std::vector<Vec3> nHat = nVolHatV2412(m.to, m.from);
            for (std::size_t c = 0; c < ncs; ++c) {
                const scalar area = cut[c];
                const scalar D = vp.alphah(pc[c], T[c]) / vp.rho(pc[c], T[c]) / m.Le;
                const scalar g = dot(gradY[c], nHat[c]);
                out[c] = -posS(T[c] - m.Tactivate) * m.C * rhoTo[c] * D * g * area / (1 - ysC[c]);
            }
            break;
        }
        case MassModel::lee:
        case MassModel::kineticGasEvaporation:
            break;
    }
    cells = Array<scalar>(out);
    boundary = Array<scalar>(static_cast<std::size_t>(nb));
    scalar* bo = boundary.data();
    parallel_for(nb, VELA_LAMBDA(label b) { bo[b] = 0; });
}

void IcoReactingMultiphaseInterSolver::correctMassSourcesV2412() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    for (std::size_t mi = 0; mi < massTransfer_.size(); ++mi) {
        MassTransfer& m = massTransfer_[mi];
        Array<scalar> kc, kb;
        if (m.kinetic) {
            // Kexp: mDotc = htc max(T - Tact, 0) interfaceArea (C < 0:
            // max(Tact - T, 0)); zero on the boundary.
            kineticInterface(mi);
            kc = Array<scalar>(ctx_->nCellsWithGhosts());
            kb = Array<scalar>(nb);
            scalar* o = kc.data();
            scalar* ob = kb.data();
            const scalar* h = m.htcArea.data();
            const scalar* t = T_->internal().data();
            const scalar Ta = m.Tactivate;
            const bool positive = m.C > 0;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar dT = positive ? t[c] - Ta : Ta - t[c];
                    o[c] = h[c] * (dT > 0 ? dT : scalar(0));
                });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = 0; });
        } else if (m.model != MassModel::lee) {
            interfaceKexpV2412(mi, kc, kb);
        } else {
            leeRate(mi, T_->internal(), T_->boundary(), kc, kb);
        }
        m.dmdt->internal() = std::move(kc);
        m.dmdt->boundary() = std::move(kb);
        if (ctx_->nGhosts() > 0) m.dmdt->updateGhosts();
    }
}

Array<scalar> IcoReactingMultiphaseInterSolver::heatTransferV2412(Array<scalar>& diag) {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    Array<scalar> src(nc);
    diag = Array<scalar>(nc);
    scalar* S = src.data();
    scalar* D = diag.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            S[c] = 0;
            D[c] = 0;
        });
    const scalar* T = T_->internal().data();
    const label n = nPhases();
    // v2006 to v2112 have other signs: the k to i model's latent heat, the i
    // to k model's Sp and Su, and those of a condensing Lee model.
    const bool since2206 = io::esiSince(2206), since2012 = io::esiSince(2012);
    for (label i = 0; i < n; ++i) {
        for (label k = i + 1; k < n; ++k) {
            const label ik = massTransferModel(i, k), ki = massTransferModel(k, i);
            if (ik < 0 && ki < 0) continue;
            // Sp, Su: the sums of KSp(T), KSu(T) of the pair's models; net:
            // dmdt k to i of the step (correctMassSources).
            Array<scalar> sp(nc), su(nc), net(nc);
            scalar* pSp = sp.data();
            scalar* pSu = su.data();
            scalar* d = net.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    pSp[c] = 0;
                    pSu[c] = 0;
                    d[c] = 0;
                });
            for (const label mm : {ik, ki}) {
                if (mm < 0) continue;
                const MassTransfer& m = massTransfer_[static_cast<std::size_t>(mm)];
                const scalar* x = m.dmdt->internal().data();
                if (mm == ik)
                    parallel_for(nc, VELA_LAMBDA(label c) { d[c] -= x[c]; });
                else
                    parallel_for(nc, VELA_LAMBDA(label c) { d[c] += x[c]; });
                if (m.model == MassModel::interfaceOxideRate || m.model == MassModel::diffusionGasEvaporation) {
                    // No KSp, KSu: Su += dmdt.
                    parallel_for(nc, VELA_LAMBDA(label c) { pSu[c] += x[c]; });
                    continue;
                }
                const scalar Ta = m.Tactivate, C = m.C;
                const bool positive = C > 0;
                const scalar sign = !since2206 && mm == ik ? scalar(-1) : scalar(1);
                if (m.kinetic) {
                    // KSp = htc A pos(T - Tact), KSu = -htc A Tact pos(T - Tact);
                    // C < 0: htc A pos(Tact - T), +htc A Tact pos(Tact - T).
                    const scalar* h = m.htcArea.data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar on = positive ? posS(T[c] - Ta) : posS(Ta - T[c]);
                            pSp[c] += h[c] * on;
                            pSu[c] += (positive ? -h[c] : h[c]) * Ta * on;
                        });
                } else {
                    // Lee: coeff = C from rho_from pos(from - alphaMin);
                    // KSp = coeff/Tact pos(T - Tact), KSu = -coeff pos(T - Tact);
                    // C < 0: -coeff/Tact pos(Tact - T), -coeff pos(Tact - T)
                    // (+coeff/Tact before v2206 and in v2606, in v2006 +coeff too).
                    const scalar condSp = since2206 && io::esiVersion() < 2606 ? scalar(-1) : scalar(1);
                    const scalar condSu = since2012 ? scalar(-1) : scalar(1);
                    const scalar* a = phases_[static_cast<std::size_t>(m.from)].alpha->internal().data();
                    const scalar* r = states_[static_cast<std::size_t>(m.from)].rho->internal().data();
                    const scalar aMin = m.alphaMin;
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar from = clamp01(a[c]);
                            const scalar coeff = C * from * r[c] * posS(from - aMin);
                            if (positive) {
                                const scalar on = posS(T[c] - Ta);
                                pSp[c] += sign * (coeff / Ta * on);
                                pSu[c] -= sign * (coeff * on);
                            } else {
                                const scalar on = posS(Ta - T[c]);
                                pSp[c] += sign * condSp * (coeff / Ta * on);
                                pSu[c] += sign * condSu * (coeff * on);
                            }
                        });
                }
            }
            // calculateL: L = -neg(net) L_ik - pos(net) L_ki (before v2206
            // + pos(net) L_ki).
            const scalar kiSign = since2206 ? scalar(-1) : scalar(1);
            const scalar Lik = ik >= 0 ? massTransfer_[static_cast<std::size_t>(ik)].L : scalar(0);
            const scalar Lki = ki >= 0 ? massTransfer_[static_cast<std::size_t>(ki)].L : scalar(0);
            const bool hik = ik >= 0, hki = ki >= 0;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar L = 0;
                    if (hik) L -= negS(d[c]) * Lik;
                    if (hki) L += kiSign * posS(d[c]) * Lki;
                    D[c] += v.m.V[c] * pSp[c] * L;
                    S[c] += v.m.V[c] * pSu[c] * L;
                });
        }
    }
    return src;
}

Array<scalar> IcoReactingMultiphaseInterSolver::heatTransfer() {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    Array<scalar> src(nc);
    scalar* S = src.data();
    parallel_for(nc, VELA_LAMBDA(label c) { S[c] = 0; });
    const scalar Tstd = static_cast<scalar>(kTstd);
    const label n = nPhases();
    for (label i = 0; i < n; ++i) {
        for (label k = i + 1; k < n; ++k) {
            const label ik = massTransferModel(i, k), ki = massTransferModel(k, i);
            if (ik < 0 && ki < 0) continue;  // dmdtNet = 0: adds nothing
            Array<scalar> net(nc);
            scalar* d = net.data();
            parallel_for(nc, VELA_LAMBDA(label c) { d[c] = 0; });
            for (const label m : {ik, ki}) {
                if (m < 0) continue;
                MassTransfer& mt = massTransfer_[static_cast<std::size_t>(m)];
                Array<scalar> kc, kb;
                leeRate(static_cast<std::size_t>(m), kc, kb);
                const scalar* x = kc.data();
                if (m == ik)
                    parallel_for(nc, VELA_LAMBDA(label c) { d[c] -= x[c]; });
                else
                    parallel_for(nc, VELA_LAMBDA(label c) { d[c] += x[c]; });
                mt.dmdt->internal() = std::move(kc);
                mt.dmdt->boundary() = std::move(kb);
                if (ctx_->nGhosts() > 0) mt.dmdt->updateGhosts();
            }
            Array<scalar> cpi, cpib, cpk, cpkb;
            phaseProperty(i, Property::Cp, cpi, cpib);
            phaseProperty(k, Property::Cp, cpk, cpkb);
            const scalar Lik = ik >= 0 ? massTransfer_[static_cast<std::size_t>(ik)].L : scalar(0);
            const scalar Lki = ki >= 0 ? massTransfer_[static_cast<std::size_t>(ki)].L : scalar(0);
            const bool hik = ik >= 0, hki = ki >= 0;
            const scalar* ci = cpi.data();
            const scalar* ck = cpk.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar L = 0;
                    if (hik) L -= negS(d[c]) * Lik;
                    if (hki) L += posS(d[c]) * Lki;
                    const scalar f = d[c] * (L - (ck[c] - ci[c]) * Tstd);
                    S[c] += v.m.V[c] * f;
                });
        }
    }
    return src;
}

Array<scalar> IcoReactingMultiphaseInterSolver::boundaryKappaEff() const {
    Array<scalar> kc, kb, cc, cb;
    mixtureSum(Property::kappa, kc, kb);
    mixtureSum(Property::Cp, cc, cb);
    const fv::volScalarField* nut = turbulence_ ? turbulence_->findField("nut") : nullptr;
    if (nut) {
        scalar* o = kb.data();
        const scalar* c = cb.data();
        const scalar* r = rho_->boundary().data();
        const scalar* t = nut->boundary().data();
        const scalar Prt = Prt_;
        parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { o[b] = o[b] + c[b] * (r[b] * t[b]) / Prt; });
    }
    return kb;
}

void IcoReactingMultiphaseInterSolver::solveTemperature(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& T = *T_;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // rhoCp = rho Cp; rhoCpPhi = interpolate(Cp) rhoPhi;
    // kappaEff = kappa + Cp mut/Prt.
    Array<scalar> cpc, cpb, kc, kb;
    mixtureSum(Property::Cp, cpc, cpb);
    mixtureSum(Property::kappa, kc, kb);
    {
        scalar* oi = rhoCp_->internal().data();
        scalar* ob = rhoCp_->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ci = cpc.data();
        const scalar* cb = cpb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ri[c] * ci[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * cb[b]; });
    }
    fv::volScalarField CpF = calculated(ctx, "Cp");
    CpF.internal() = cpc.clone();
    CpF.boundary() = cpb.clone();
    const auto Cpf = fv::fvc::interpolate(CpF);
    fv::surfaceScalarField rhoCpPhi(ctx, "rhoCpPhi", scalar(0));
    {
        scalar* o = rhoCpPhi.values().data();
        const scalar* c = Cpf.values().data();
        const scalar* r = rhoPhi_->values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? c[f] * r[f] : scalar(0); });
    }
    fv::volScalarField kappaEff = calculated(ctx, "kappaEff");
    {
        const fv::volScalarField* nut = turbulence_->findField("nut");
        const scalar Prt = Prt_;
        scalar* oi = kappaEff.internal().data();
        scalar* ob = kappaEff.boundary().data();
        const scalar* ki = kc.data();
        const scalar* kbp = kb.data();
        const scalar* ci = cpc.data();
        const scalar* cb = cpb.data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ti = nut ? nut->internal().data() : nullptr;
        const scalar* tb = nut ? nut->boundary().data() : nullptr;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar mut = ti ? ri[c] * ti[c] : scalar(0);
                oi[c] = ki[c] + ci[c] * mut / Prt;
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const scalar mut = tb ? rb[b] * tb[b] : scalar(0);
                ob[b] = kbp[b] + cb[b] * mut / Prt;
            });
    }
    // Since v2006: the implicit form of the mass-transfer heat (its diagonal).
    Array<scalar> htDiag;
    const Array<scalar> ht = io::esiSince(2006) ? heatTransferV2412(htDiag) : heatTransfer();

    const fv::GradScheme gs = schemes_.grad("grad(T)");
    const auto divRhoCpPhi = fv::fvc::div(rhoCpPhi);
    fv::fvScalarMatrix M = fv::fvm::div(rhoCpPhi, T, schemes_.div("div(phi,T)"), gs);
    {
        // fvm::ddt(rhoCp, T) - fvm::Sp(fvc::ddt(rhoCp) + fvc::div(rhoCpPhi), T)
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        const scalar* r = rhoCp_->internal().data();
        const scalar* r0 = rhoCpOld_.data();
        const scalar* t0 = Told_.data();
        const scalar* dv = divRhoCpPhi.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                D[c] = rDt * r[c] * V + D[c];
                S[c] = rDt * r0[c] * t0[c] * V + S[c];
                const scalar x = rDt * (r[c] - r0[c]) + dv[c];
                D[c] -= V * x;
            });
    }
    {
        fv::fvScalarMatrix L = fv::fvm::laplacian(kappaEff, T, schemes_.laplacian("laplacian(kappa,T)"), gs);
        M -= L;
    }
    {
        // == heatTransfer(T): its source is V sum(f), the equation's - V f.
        scalar* S = M.source().data();
        const scalar* h = ht.data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= h[c]; });
        if (!htDiag.empty()) {
            scalar* D = M.ldu().diag().data();
            const scalar* hd = htDiag.data();
            parallel_for(nc, VELA_LAMBDA(label c) { D[c] += hd[c]; });
        }
    }
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", T.name(), finalIter);
    if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    // The solve evaluates T's boundary; OpenFOAM's TEqn.H does not evaluate
    // it again, so conditions whose coefficients depend on T (a coded
    // externalWallHeatFluxTemperature h) keep this step's update.
    logSolve(M.solve(linearSolver(finalIter ? "TFinal" : "T")));
    correctThermo();
    logScalarRange("min/max(T) = ", T, ", ");
    profileMark("energy");
}

// ============================================================== momentum, pressure

void IcoReactingMultiphaseInterSolver::addInterfacePorosity(fv::fvVectorMatrix& UEqn) {
    const fv::FvView v = ctx_->view();
    const label n = nPhases();
    for (label i = 0; i < n; ++i)
        for (label k = i + 1; k < n; ++k)
            for (const Porous& p : porous_) {
                if (!((p.i == i && p.k == k) || (p.i == k && p.k == i))) continue;
                // VollerPrakash S = Cu alpha_s^2/((1 - alpha_s)^3 + 1e-3)
                const scalar Cu = p.Cu;
                const scalar* as = phases_[static_cast<std::size_t>(p.solid)].alpha->internal().data();
                scalar* D = UEqn.ldu().diag().data();
                parallel_for(
                    ctx_->nCells(), VELA_LAMBDA(label c) {
                        const scalar x = scalar(1) - as[c];
                        const scalar S = Cu * (as[c] * as[c]) / (x * x * x + scalar(1e-3));
                        D[c] += v.m.V[c] * S;
                    });
            }
}

void IcoReactingMultiphaseInterSolver::addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) {
    // + dmdtNet (-1/rho_1 + 1/rho_2) per total phase pair, on OpenFOAM's
    // div(phiHbyA) - laplacian(rAUf, p_rgh); this matrix is its negative.
    if (massTransfer_.empty()) return;
    // v2412 includeVolChange(): false when any model sets it false.
    for (const MassTransfer& m : massTransfer_)
        if (!m.includeVolChange) return;
    const label nc = ctx_->nCells();
    if (firstNonOrth) {
        pSrc_ = Array<scalar>(nc);
        scalar* sr = pSrc_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { sr[c] = 0; });
        const fv::FvView v = ctx_->view();
        for (const auto& [i1, i2] : totalPairs_) {
            const label m12 = massTransferModel(i1, i2), m21 = massTransferModel(i2, i1);
            if (m12 < 0 && m21 < 0) continue;
            const scalar* d12 =
                m12 >= 0 ? massTransfer_[static_cast<std::size_t>(m12)].dmdt->internal().data() : nullptr;
            const scalar* d21 =
                m21 >= 0 ? massTransfer_[static_cast<std::size_t>(m21)].dmdt->internal().data() : nullptr;
            const scalar* r1 = states_[static_cast<std::size_t>(i1)].rho->internal().data();
            const scalar* r2 = states_[static_cast<std::size_t>(i2)].rho->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar net = (d21 ? d21[c] : scalar(0)) - (d12 ? d12[c] : scalar(0));
                    const scalar x = net * (-(scalar(1) / r1[c]) + scalar(1) / r2[c]);
                    sr[c] += v.m.V[c] * x;
                });
        }
    }
    scalar* S = pEqn.source().data();
    const scalar* sr = pSrc_.data();
    parallel_for(nc, VELA_LAMBDA(label c) { S[c] += sr[c]; });
}

fv::surfaceScalarField IcoReactingMultiphaseInterSolver::pRghFaceForce() const {
    if (!sigmas_.empty()) return MultiphaseInterSolver::pRghFaceForce();
    // No surface tension models: - ghf snGrad(rho) alone.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    fv::surfaceScalarField out(ctx, "faceForce", scalar(0));
    scalar* o = out.values().data();
    const auto snR = fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
    const scalar* sr = snR.values().data();
    const scalar* gf = ghf_->values().data();
    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? scalar(0) - gf[f] * sr[f] : scalar(0); });
    return out;
}

// ============================================================== time step

scalar IcoReactingMultiphaseInterSolver::maxDiffusionNumber() const {
    // max over the phases of max(diffNo()) dt; diffNo = 0 for moving
    // phases, deltaCoeffs^2 interpolate(kappa)/interpolate(Cp rho) for
    // static ones (faces and boundary faces).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    scalar mx = 0;
    bool first = true;
    for (std::size_t k = 0; k < states_.size(); ++k) {
        scalar m = 0;
        if (!states_[k].moving()) {
            Array<scalar> kc, kb, cc, cb;
            phaseProperty(static_cast<label>(k), Property::kappa, kc, kb);
            phaseProperty(static_cast<label>(k), Property::Cp, cc, cb);
            fv::volScalarField kap = calculated(ctx, "kappa");
            kap.internal() = std::move(kc);
            kap.boundary() = std::move(kb);
            if (ctx.nGhosts() > 0) kap.updateGhosts();
            fv::volScalarField cpr = calculated(ctx, "(Cp*rho)");
            {
                scalar* oi = cpr.internal().data();
                scalar* ob = cpr.boundary().data();
                const scalar* ci = cc.data();
                const scalar* cbp = cb.data();
                const scalar* ri = states_[k].rho->internal().data();
                const scalar* rb = states_[k].rho->boundary().data();
                parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oi[c] = ci[c] * ri[c]; });
                parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = cbp[b] * rb[b]; });
            }
            if (ctx.nGhosts() > 0) cpr.updateGhosts();
            const auto kf = fv::fvc::interpolate(kap);
            const auto cf = fv::fvc::interpolate(cpr);
            const scalar* kp = kf.values().data();
            const scalar* cp = cf.values().data();
            m = parallel_max<scalar>(
                nf,
                VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return -std::numeric_limits<scalar>::max();
                    const scalar dc = v.m.deltaCoeffs[f];
                    return dc * dc * kp[f] / cp[f];
                },
                -std::numeric_limits<scalar>::max());
        }
        mx = first ? m : std::max(mx, m);
        first = false;
    }
    return parallel::max(mx) * static_cast<scalar>(time_->deltaT());
}

void IcoReactingMultiphaseInterSolver::alphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    // nearInterface = sum over the pairs (i < j) of pos(alpha_i - 0.1)
    // pos(0.9 - alpha_i) pos(alpha_j - 0.1) pos(0.9 - alpha_j).
    const fv::FvView v = ctx_->view();
    const label nc = v.m.nCells;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    meanCo = maxCo = 0;
    ddtAlphaNum_ = diffNum_ = 0;
    if (v.m.nInternalFaces > 0) {
        Array<scalar> nearA(nc);
        scalar* near = nearA.data();
        parallel_for(nc, VELA_LAMBDA(label c) { near[c] = 0; });
        const label n = nPhases();
        for (label i = 0; i < n; ++i)
            for (label j = i + 1; j < n; ++j) {
                const scalar* a1 = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
                const scalar* a2 = phases_[static_cast<std::size_t>(j)].alpha->internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        near[c] += posS(a1[c] - scalar(0.1)) * posS(scalar(0.9) - a1[c]) *
                                   posS(a2[c] - scalar(0.1)) * posS(scalar(0.9) - a2[c]);
                    });
            }
        const scalar* phi = phi_->values().data();
        const SumsMaxes<2> q = reduceStats(parallel_sum<SumsMaxes<2>>(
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
            }));
        maxCo = scalar(0.5) * (q.v[2] > 0 ? q.v[2] : scalar(0)) * dt;
        meanCo = scalar(0.5) * (q.v[0] / q.v[1]) * dt;
        ddtAlphaNum_ = static_cast<double>(ddtAlphaMax_ * dt);
        diffNum_ = static_cast<double>(maxDiffusionNumber());
    }
}

void IcoReactingMultiphaseInterSolver::logAlphaCourantExtras() {
    log_ << "Maximum ddtAlpha : " << num(static_cast<scalar>(ddtAlphaNum_)) << "\n";
    log_ << "Maximum DiffNum : " << num(static_cast<scalar>(diffNum_)) << "\n";
}

double IcoReactingMultiphaseInterSolver::extraMaxDeltaTFactor() const {
    const io::ControlDict& c = case_.control();
    const double maxAlphaDdt = c.dict.getOrDefault<double>("maxAlphaDdt", kGreat);
    const double maxDi = c.dict.getOrDefault<double>("maxDi", kGreat);
    return std::min(maxAlphaDdt / (ddtAlphaNum_ + kSmall), maxDi / (diffNum_ + kSmall));
}

// ============================================================== time step

void IcoReactingMultiphaseInterSolver::refreshGhostsAfterMotion() {
    // The coupled (AMI) donors follow the moved mesh: the ghost values of
    // the fields the next equations read are gathered again (OpenFOAM
    // evaluates its coupled patch values when it uses them).
    if (ctx_->nGhosts() == 0) return;
    for (Phase& ph : phases_) ph.alpha->updateGhosts();
    for (PhaseState& s : states_) {
        if (s.rho) s.rho->updateGhosts();
        if (s.mu) s.mu->updateGhosts();
        for (auto& x : s.X) x->updateGhosts();
    }
    T_->updateGhosts();
    rho_->updateGhosts();
    mu_->updateGhosts();
    p_->updateGhosts();
}

void IcoReactingMultiphaseInterSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    rho0_ = rho_->internal().clone();
    Told_ = T_->internal().clone();
    ToldB_ = T_->boundary().clone();
    rhoCpOld_ = rhoCp_->internal().clone();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        alphaStep_[k] = phases_[k].alpha->internal().clone();
        for (std::size_t i = 0; i < states_[k].X.size(); ++i) states_[k].Xold[i] = states_[k].X[i]->internal().clone();
    }

    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    // v2412 (solutionControl frozenFlow): only the species and T equations
    // are solved; v1912's icoReactingMultiphaseInterFoam never asks.
    const bool frozenFlow = io::esiSince(2406) && d->getOrDefault<bool>("frozenFlow", false);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);

    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    // (createDyMControls.H reads it on a static mesh too, where it only
    // decides whether rAU is kept between the correctors.)
    const bool correctPhiEntry = d->getOrDefault<bool>("correctPhi", meshMoving());
    const bool correctPhi = meshMoving() && correctPhiEntry;
    const bool moveMeshOuter = meshMoving() && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (meshMoving()) d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number

    // Since v2006: fluid.correctMassSources(T) first (every model's dmdt from
    // the temperature at the start of the step).
    if (io::esiSince(2006) && !massTransfer_.empty()) correctMassSourcesV2412();
    // The phase system is solved before the mesh moves (on the previous
    // step's mesh and relative flux).
    solveFluid();
    updateRho();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            // mesh.update(); gh and ghf on the moved mesh; with correctPhi
            // the corrected flux of Uf made relative.
            moveMesh(correctPhi, final);
            makeGh(false);
            refreshGhostsAfterMotion();
            profileMark("mesh motion");
        }
        storePrevIter();
        // Since v2006 there is no continuity solve in the loop (rho stays
        // fluid.rho() of the step start). Since v2406 YEqns/TEqn come before
        // UEqn, which sees the phase properties fluid.correct() updated from
        // the new T.
        const bool energyFirst = io::esiSince(2406);
        if (energyFirst) {
            solveSpecies();
            solveTemperature(final);
            if (frozenFlow) continue;
        } else if (!io::esiSince(2006)) {
            solveContinuity();
        }
        updateViscosity();
        auto UEqn = assembleUEqn(final);
        addInterfacePorosity(*UEqn);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, final);
        if (!energyFirst) {
            solveSpecies();
            solveTemperature(final);
        }
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            updateViscosity();
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
    updateRho();
}

}  // namespace vela::solvers
