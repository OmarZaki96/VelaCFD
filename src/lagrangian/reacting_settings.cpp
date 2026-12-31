// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/lagrangian/reacting_settings.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::lagrangian {

namespace {

[[noreturn]] void refuse(const std::string& key, const std::string& msg) { io::refuse(key, msg); }

// "explicit 1" / "semiImplicit 1": returns semi-implicit, sets the coefficient.
bool readScheme(const io::Dictionary& schemes, const std::string& key, double& coeff, const std::string& rel) {
    if (!schemes.found(key)) return false;
    const io::TokenList& tl = schemes.lookupStream(key);
    if (tl.empty()) refuse("sourceTerms", rel + ": empty source term scheme for " + key);
    const std::string t = io::toString(io::TokenList(tl.begin(), tl.begin() + 1));
    if (t != "explicit" && t != "semiImplicit")
        refuse("sourceTerms", rel + ": source term scheme " + t + " for " + key + " (explicit, semiImplicit)");
    coeff = tl.size() > 1 ? std::stod(io::toString(io::TokenList(tl.begin() + 1, tl.end()))) : 1.0;
    return t == "semiImplicit";
}

std::vector<CompositionPhase> readPhases(const io::Dictionary& coeffs, const std::string& rel) {
    std::vector<CompositionPhase> phases;
    // phases ( gas { ... } liquid { ... } ... ): a list of dictionary
    // entries, read as one dictionary keeping their order.
    std::string text = io::toString(coeffs.lookupStream("phases"));
    const std::size_t a = text.find('('), b = text.rfind(')');
    if (a == std::string::npos || b == std::string::npos || b < a)
        refuse("phases", rel + ": phases must be a list ( gas {...} liquid {...} ... )");
    text = text.substr(a + 1, b - a - 1);
    const io::Dictionary list = io::parseDictionary(text, rel + ": phases");
    for (const std::string& k : list.keys()) {
        CompositionPhase ph;
        if (k == "gas")
            ph.type = 0;
        else if (k == "liquid")
            ph.type = 1;
        else if (k == "solid")
            ph.type = 2;
        else
            refuse("phases", rel + ": phase type " + k + " (gas, liquid, solid)");
        const io::Dictionary& d = list.subDict(k);
        double sum = 0;
        for (const std::string& n : d.keys()) {
            ph.names.push_back(n);
            ph.Y0.push_back(d.get<double>(n));
            sum += ph.Y0.back();
        }
        if (!ph.names.empty() && std::fabs(sum - 1.0) > 1e-15)
            refuse("phases", rel + ": the mass fractions of phase " + k + " sum to " + std::to_string(sum));
        ph.carrierIds.assign(ph.names.size(), -1);
        phases.push_back(std::move(ph));
    }
    return phases;
}

// phaseProperties::reorder: the phase's components become `names` (all of
// them, in that order); a component that is not among them is an error.
void reorderPhase(CompositionPhase& ph, const std::vector<std::string>& names, const std::string& what,
                  const std::string& rel) {
    if (ph.names.empty()) return;
    std::vector<double> Y(names.size(), 0.0);
    for (std::size_t i = 0; i < ph.names.size(); ++i) {
        std::size_t j = 0;
        while (j < names.size() && names[j] != ph.names[i]) ++j;
        if (j == names.size())
            refuse("compositionModel", rel + ": " + ph.names[i] + " is not one of the thermophysicalProperties " + what);
        Y[j] = ph.Y0[i];
    }
    ph.names = names;
    ph.Y0 = Y;
    ph.carrierIds.assign(names.size(), -1);
}

// solidMixtureProperties: built-in solids, and dictionaries that override
// their values (solidProperties::readIfPresent).
void readSolids(const io::Dictionary& sd, ReactingSettings& s, const std::string& rel) {
    for (const std::string& k : sd.keys()) {
        SolidProps p;
        auto builtInProps = [&]() {
            if (k == "C" || k == "ash") return SolidProps{2010, 710, 0.04, 0.0, 1.0, 12.011};
            if (k == "CaCO3") return SolidProps{2710, 850, 1.3, 0.0, 1.0, 100.086};
            refuse("solids", rel + ": solid " + k + " (built-in: C, ash, CaCO3; others need defaultCoeffs no)");
            return SolidProps{};
        };
        if (const io::Dictionary* d = sd.findDict(k)) {
            if (d->found("defaultCoeffs")) {
                // solidProperties::New: defaultCoeffs yes, the built-in
                // solid; no, every property from <name>Coeffs (or the
                // dictionary itself), Hf included.
                if (d->get<bool>("defaultCoeffs")) {
                    p = builtInProps();
                } else {
                    const io::Dictionary* c = d->findDict(k + "Coeffs");
                    const io::Dictionary& cd = c ? *c : *d;
                    p.rho = cd.get<double>("rho");
                    p.Cp = cd.get<double>("Cp");
                    p.kappa = cd.found("kappa") ? cd.get<double>("kappa") : cd.get<double>("K");
                    p.Hf = cd.get<double>("Hf");
                    p.emissivity = cd.get<double>("emissivity");
                    p.W = cd.get<double>("W");
                }
            } else {
                p = builtInProps();
                p.rho = d->getOrDefault<double>("rho", p.rho);
                p.Cp = d->getOrDefault<double>("Cp", p.Cp);
                p.kappa = d->getOrDefault<double>("kappa", d->getOrDefault<double>("K", p.kappa));
                if (d->found("Hf")) d->findEntry("Hf")->markUsed();  // v1912 reads "Hf_"
                p.emissivity = d->getOrDefault<double>("emissivity", p.emissivity);
                p.W = d->getOrDefault<double>("W", p.W);
            }
        } else {
            p = builtInProps();
            if (const io::Entry* e = sd.findEntry(k)) e->markUsed();
        }
        if (s.solids.size() >= static_cast<std::size_t>(kMaxSolids)) refuse("solids", rel + ": too many solids");
        s.solidNames.push_back(k);
        s.solids.push_back(p);
    }
}

// ReactingHeterogeneousCloud: heterogeneousReactingModel (none or
// MUCSheterogeneousRate) and the checks of ReactingHeterogeneousCloud::
// checkParcelProperties (solid parcels only, no liquids).
void readHeterogeneous(ReactingSettings& s, const io::Dictionary& sm, const io::Dictionary& cp,
                       const CompositionPhase& sp, const std::string& rel) {
    HeterogeneousSettings& h = s.hetero;
    if (s.YMixture0[static_cast<std::size_t>(s.idSolid)] != 1.0 ||
        s.YMixture0[static_cast<std::size_t>(s.idGas)] != 0.0 ||
        s.YMixture0[static_cast<std::size_t>(s.idLiquid)] != 0.0)
        refuse("compositionModel", rel + ": heterogeneous parcels must be all solid (YSolidTot0 1)");
    if (!s.liquids.names.empty())
        refuse("compositionModel", rel + ": heterogeneous clouds cannot have thermophysicalProperties liquids");
    const std::string m = sm.getOrDefault<std::string>("heterogeneousReactingModel", "none");
    if (m == "none") {
        h.nF = 0;
        if (cp.found("hRetentionCoeff")) cp.findEntry("hRetentionCoeff")->markUsed();
        return;
    }
    if (m != "MUCSheterogeneousRate")
        refuse("heterogeneousReactingModel",
               rel + ": heterogeneous reacting model " + m + " (none, MUCSheterogeneousRate)");
    h.model = 1;
    // Demand-driven constants, read once the model runs.
    h.hRetentionCoeff = cp.get<double>("hRetentionCoeff");
    if (h.hRetentionCoeff < 0 || h.hRetentionCoeff > 1)
        refuse("hRetentionCoeff", rel + ": hRetentionCoeff must be in the range 0 to 1");
    const io::Dictionary& c = sm.subDict(m + "Coeffs");
    h.nF = c.getOrDefault<int>("nF", 1);
    h.D12 = c.get<double>("D12");
    h.epsilon = c.get<double>("epsilon");
    h.gamma = c.get<double>("gamma");
    h.sigma = c.get<double>("sigma");
    h.E = c.get<double>("E");
    h.A = c.get<double>("A");
    h.Aeff = c.get<double>("Aeff");
    h.Ea = c.get<double>("Ea");
    h.nuFuel = c.get<double>("nuFuel");
    h.nuOx = c.get<double>("nuOx");
    h.nuProd = c.get<double>("nuProd");
    // The O2 entry is never read (the carrier specie is named O2).
    if (c.found("O2")) c.findEntry("O2")->markUsed();
    auto local = [&](const std::string& key) {
        const std::string n = c.get<std::string>(key);
        for (std::size_t i = 0; i < sp.names.size(); ++i)
            if (sp.names[i] == n) return static_cast<int>(i);
        refuse("heterogeneousReactingModel", rel + ": " + key + " " + n + " is not a solid parcel component");
        return -1;
    };
    h.fuel = local("fuel");
    h.prod = local("product");
    if (h.nF < 1 || h.fuel >= h.nF)
        refuse("heterogeneousReactingModel", rel + ": nF must be larger than the fuel's solid index");
}

bool switchOn(const std::string& v) { return v == "on" || v == "true" || v == "yes" || v == "y" || v == "1"; }

}  // namespace

int ReactingSettings::nY() const {
    if (kind == CloudKind::reacting) return phases.empty() ? 0 : static_cast<int>(phases[0].names.size());
    if (kind == CloudKind::reactingMultiphase || kind == CloudKind::heterogeneous) {
        int n = 3;
        for (const CompositionPhase& p : phases) n += static_cast<int>(p.names.size());
        if (kind == CloudKind::heterogeneous) n += hetero.nF;
        return n;
    }
    return 0;
}

int ReactingSettings::phaseOffset(int k) const {
    if (kind == CloudKind::reacting) return 0;
    int o = 3;
    // Components stored in the order gas, liquid, solid.
    const int order[3] = {idGas, idLiquid, idSolid};
    for (int j = 0; j < 3; ++j) {
        if (order[j] == k) return o;
        o += static_cast<int>(phases[static_cast<std::size_t>(order[j])].names.size());
    }
    return o;
}

ReactingSettings readReactingSettings(CloudKind kind, const io::Dictionary& dict, const io::Dictionary& thermoDict,
                                      const std::string& rel, bool spray) {
    ReactingSettings s;
    s.kind = kind;
    s.spray = spray;
    const bool thermoOnly = kind == CloudKind::thermo;
    const io::Dictionary& cp = dict.subDict("constantProperties");
    s.T0 = cp.get<double>("T0");
    s.Cp0 = cp.get<double>("Cp0");
    s.TMin = cp.getOrDefault<double>("TMin", 200.0);
    s.TMax = cp.getOrDefault<double>("TMax", 5000.0);
    if (!thermoOnly) {
        s.pMin = cp.getOrDefault<double>("pMin", 1000.0);
        s.minParcelMass = cp.getOrDefault<double>("minParcelMass", 1e-15);
        if (cp.found("constantVolume")) {
            s.constantVolume = cp.get<bool>("constantVolume");
        } else {
            // v2412 form: volumeUpdateMethod constantRho | constantVolume | updateRhoAndVolume.
            const std::string m = cp.get<std::string>("volumeUpdateMethod");
            if (m == "constantRho")
                s.constantVolume = false;
            else if (m == "constantVolume")
                s.constantVolume = true;
            else if (m == "updateRhoAndVol")
                s.updateRhoAndVol = true;
            else
                throw std::runtime_error("constantProperties: volumeUpdateMethod " + m +
                                         " is not supported (constantRho, constantVolume, updateRhoAndVol)");
            if (s.updateRhoAndVol && kind != CloudKind::reactingMultiphase)
                throw std::runtime_error(
                    "constantProperties: volumeUpdateMethod updateRhoAndVol is only supported on reactingMultiphase "
                    "clouds");
        }
    }

    const io::Dictionary& sol = dict.subDict("solution");
    if (const io::Dictionary* ig = sol.findDict("integrationSchemes")) {
        const std::string t = ig->getOrDefault<std::string>("T", "Euler");
        if (t == "analytical")
            s.integT = 1;
        else if (t != "Euler")
            refuse("integrationSchemes", rel + ": integration scheme " + t + " for T (Euler, analytical)");
    }
    if (const io::Dictionary* st = sol.findDict("sourceTerms"); st && st->findDict("schemes")) {
        const io::Dictionary& sch = st->subDict("schemes");
        s.hSemiImplicit = readScheme(sch, "h", s.hCoeff, rel);
        // Both schemes are supported (the cloud applies them).
        if (!thermoOnly) {
            (void)readScheme(sch, "rho", s.rhoCoeff, rel);
            (void)readScheme(sch, "Yi", s.YiCoeff, rel);
        }
        // The radiation sources are only relaxed (steady clouds) and scaled.
        double rc = 1;
        (void)readScheme(sch, "radiation", rc, rel);
    }
    if (sol.getOrDefault<bool>("radiation", false))
        refuse("radiation", rel + ": solution radiation is not supported (subModels radiation on is)");

    const io::Dictionary& sm = dict.subDict("subModels");
    // ThermoCloud: subModels radiation (on/off) and the parcels' radiation
    // constants epsilon0 and f0.
    if (sm.found("radiation")) {
        s.radiation = switchOn(sm.get<std::string>("radiation"));
        // ReactingParcel (one-phase reacting and spray parcels) adds the
        // radiation to its heat transfer and to the cloud's radiation sums;
        // Vela's one-phase parcels do not have it yet.
        if (s.radiation && kind == CloudKind::reacting)
            refuse("radiation", rel +
                                    ": subModels radiation on for a one-phase reacting or spray cloud is not "
                                    "supported yet (thermo, coal and multiphase clouds are)");
        if (s.radiation) {
            s.epsilon0 = cp.get<double>("epsilon0");
            s.f0 = cp.get<double>("f0");
        }
    }

    // Heat transfer.
    const std::string ht = sm.getOrDefault<std::string>("heatTransferModel", "none");
    if (ht == "RanzMarshall") {
        s.heatTransfer = true;
        const io::Dictionary& rc = sm.subDict("RanzMarshallCoeffs");
        s.bird = rc.get<bool>("BirdCorrection");
        if (!io::foundationDialect() && io::esiVersion() >= 2412) {
            s.ranzMarshall.general = true;
            s.ranzMarshall.a = rc.getOrDefault<double>("a", 2.0);
            s.ranzMarshall.b = rc.getOrDefault<double>("b", 0.6);
            s.ranzMarshall.m = rc.getOrDefault<double>("m", 0.5);
            s.ranzMarshall.n = rc.getOrDefault<double>("n", 1.0 / 3.0);
        }
    } else if (ht != "none") {
        refuse("heatTransferModel", rel + ": heat transfer model " + ht + " (none, RanzMarshall)");
    }
    if (thermoOnly) {
        // OpenFOAM 13 (a cloud `type` entry): ThermoParcel::calc sets Cp =
        // composition().Cp(0, (1), p, T0) after the heat transfer, which
        // for a solid phase 0 is the carrier's first solid (solids()[0]).
        if (dict.found("type") && sm.found("compositionModel")) {
            const std::string cm = sm.get<std::string>("compositionModel");
            if (cm != "singlePhaseMixture")
                refuse("compositionModel", rel + ": composition model " + cm + " (singlePhaseMixture)");
            const std::vector<CompositionPhase> ph = readPhases(sm.subDict("singlePhaseMixtureCoeffs"), rel);
            if (!ph.empty() && ph[0].type == 1) {
                // A liquid phase: the carrier liquids' Cp(p, T0) at the
                // phase's mass fractions (liquidMixtureProperties::Cp).
                const io::Dictionary* lq = thermoDict.findDict("liquids");
                const thermo::LiquidMixture lm = lq ? thermo::readLiquidMixture(*lq) : thermo::LiquidMixture{};
                std::vector<double> Y(lm.names.size(), 0.0);
                for (std::size_t k = 0; k < ph[0].names.size(); ++k) {
                    const auto it = std::find(lm.names.begin(), lm.names.end(), ph[0].names[k]);
                    if (it == lm.names.end())
                        refuse("compositionModel", rel + ": liquid " + ph[0].names[k] +
                                                       " of the cloud's composition is not a carrier liquid");
                    Y[static_cast<std::size_t>(it - lm.names.begin())] = ph[0].Y0[k];
                }
                if (Y.empty() || Y.size() > static_cast<std::size_t>(thermo::kMaxLiquids))
                    refuse("compositionModel", rel + ": an OpenFOAM 13 thermoCloud with a liquid phase needs 1 to " +
                                                   std::to_string(thermo::kMaxLiquids) + " carrier liquids");
                s.thermoLiquidY13 = Y;
                return s;
            }
            ReactingSettings sol;
            if (const io::Dictionary* sd = thermoDict.findDict("solids")) readSolids(*sd, sol, rel);
            if (ph.empty() || ph[0].type != 2 || sol.solids.empty())
                refuse("compositionModel", rel +
                                               ": an OpenFOAM 13 thermoCloud whose first composition phase is "
                                               "not solid or liquid (with carrier solids or liquids) is not "
                                               "supported yet");
            s.thermoCp13 = sol.solids[0].Cp;
        }
        return s;
    }

    // Liquids and solids of the carrier thermo.
    if (const io::Dictionary* lq = thermoDict.findDict("liquids")) s.liquids = thermo::readLiquidMixture(*lq);
    if (const io::Dictionary* sd = thermoDict.findDict("solids")) readSolids(*sd, s, rel);
    // Composition.
    const std::string cm = sm.get<std::string>("compositionModel");
    if (kind == CloudKind::reacting) {
        if (cm != "singlePhaseMixture")
            refuse("compositionModel", rel + ": composition model " + cm + " (singlePhaseMixture)");
        s.phases = readPhases(sm.subDict("singlePhaseMixtureCoeffs"), rel);
        if (s.phases.size() != 1) refuse("compositionModel", rel + ": singlePhaseMixture needs exactly one phase");
        s.YMixture0 = s.phases[0].Y0;
        if (s.phases[0].type == 1) s.idLiquid = 0;
        if (s.phases[0].type == 0) s.idGas = 0;
        if (s.phases[0].type == 2) s.idSolid = 0;
    } else {
        if (cm != "singleMixtureFraction")
            refuse("compositionModel", rel + ": composition model " + cm + " (singleMixtureFraction)");
        const io::Dictionary& c = sm.subDict("singleMixtureFractionCoeffs");
        s.phases = readPhases(c, rel);
        for (std::size_t k = 0; k < s.phases.size(); ++k) {
            const int t = s.phases[k].type;
            (t == 0 ? s.idGas : t == 1 ? s.idLiquid : s.idSolid) = static_cast<int>(k);
        }
        if (s.phases.size() != 3 || s.idGas < 0 || s.idLiquid < 0 || s.idSolid < 0)
            refuse("compositionModel", rel + ": singleMixtureFraction needs one gas, one liquid and one solid phase");
        s.YMixture0.assign(3, 0.0);
        s.YMixture0[static_cast<std::size_t>(s.idGas)] = c.get<double>("YGasTot0");
        s.YMixture0[static_cast<std::size_t>(s.idLiquid)] = c.get<double>("YLiquidTot0");
        s.YMixture0[static_cast<std::size_t>(s.idSolid)] = c.get<double>("YSolidTot0");
        const double sum = s.YMixture0[0] + s.YMixture0[1] + s.YMixture0[2];
        if (std::fabs(sum - 1.0) > 1e-15) refuse("compositionModel", rel + ": the phase fractions do not sum to 1");
        // The solid phase becomes the thermo's solids, in their order
        // (phaseProperties::reorder); the solid properties are indexed by
        // the component.
        CompositionPhase& sp = s.phases[static_cast<std::size_t>(s.idSolid)];
        if (!sp.names.empty() && s.solidNames.empty())
            refuse("solids", rel + ": the parcels' solid components need thermophysicalProperties solids");
        reorderPhase(sp, s.solidNames, "solids", rel);
        const CompositionPhase& gp = s.phases[static_cast<std::size_t>(s.idGas)];
        if (kind == CloudKind::heterogeneous) readHeterogeneous(s, sm, cp, sp, rel);
        CoalSettings& cs = s.coal;
        // Devolatilisation (ReactingMultiphaseCloud only).
        if (kind == CloudKind::reactingMultiphase) {
        const std::string dv = sm.getOrDefault<std::string>("devolatilisationModel", "none");
        if (dv == "constantRateDevolatilisation") {
            cs.devol = 1;
            cs.TDevol = cp.get<double>("TDevol");
            cs.LDevol = cp.get<double>("LDevol");
            const io::Dictionary& c = sm.subDict(dv + "Coeffs");
            cs.residualCoeff = c.get<double>("residualCoeff");
            // volatileData ( (name A0) ... )
            std::string text = io::toString(c.lookupStream("volatileData"));
            for (char& ch : text)
                if (ch == '(' || ch == ')') ch = ' ';
            std::istringstream in(text);
            std::string name, a0;
            while (in >> name >> a0) {
                if (cs.nVolatile >= kMaxVolatiles) refuse("volatileData", rel + ": too many volatiles");
                int id = -1;
                for (std::size_t i = 0; i < gp.names.size(); ++i)
                    if (gp.names[i] == name) id = static_cast<int>(i);
                if (id < 0) refuse("volatileData", rel + ": volatile " + name + " is not a gas phase component");
                cs.volatileGas[cs.nVolatile] = id;
                cs.A0[cs.nVolatile] = std::stod(a0);
                cs.YVolatile0[cs.nVolatile] =
                    s.YMixture0[static_cast<std::size_t>(s.idGas)] * gp.Y0[static_cast<std::size_t>(id)];
                ++cs.nVolatile;
            }
            if (cs.nVolatile == 0) refuse("volatileData", rel + ": no volatile components");
        } else if (dv != "none") {
            refuse("devolatilisationModel",
                   rel + ": devolatilisation model " + dv + " (none, constantRateDevolatilisation)");
        }
        // Surface reaction.
        const std::string sr = sm.getOrDefault<std::string>("surfaceReactionModel", "none");
        if (sr == "COxidationKineticDiffusionLimitedRate") {
            cs.surface = 1;
            cs.hRetentionCoeff = cp.get<double>("hRetentionCoeff");
            const io::Dictionary& c = sm.subDict(sr + "Coeffs");
            cs.Sb = c.get<double>("Sb");
            cs.C1 = c.get<double>("C1");
            cs.C2 = c.get<double>("C2");
            cs.E = c.get<double>("E");
            for (std::size_t i = 0; i < sp.names.size(); ++i)
                if (sp.names[i] == "C") cs.CsLocal = static_cast<int>(i);
            if (cs.CsLocal < 0) refuse("surfaceReactionModel", rel + ": " + sr + " needs a solid component C");
        } else if (sr != "none") {
            refuse("surfaceReactionModel",
                   rel + ": surface reaction model " + sr + " (none, COxidationKineticDiffusionLimitedRate)");
        }
        }
    }
    // The liquid phase's components must be liquids of the thermo, in the
    // same order (OpenFOAM indexes the liquid properties by the component).
    if (s.idLiquid >= 0) {
        const CompositionPhase& lp = s.phases[static_cast<std::size_t>(s.idLiquid)];
        if (lp.names != s.liquids.names)
            refuse("compositionModel",
                   rel + ": the liquid phase components must be the thermophysicalProperties liquids, in order");
    }

    // Phase change (and the gas constant of the parcel models).
    s.phaseChange.RR = thermo::universalGasConstant();
    if (io::foundationLibraries()) s.phaseChange.small = std::numeric_limits<double>::epsilon();
    const std::string pcm = sm.getOrDefault<std::string>("phaseChangeModel", "none");
    if (pcm == "liquidEvaporation" || pcm == "liquidEvaporationBoil") {
        PhaseChangeSettings& p = s.phaseChange;
        p.model = pcm == "liquidEvaporation" ? 1 : 2;
        const io::Dictionary& c = sm.subDict(pcm + "Coeffs");
        if (p.model == 1 && io::foundationDialect()) {
            p.raoult = true;
            p.condensation = c.getOrDefault<bool>("condensation", false);
        }
        const std::string et = c.get<std::string>("enthalpyTransfer");
        if (et == "latentHeat")
            p.enthalpyTransfer = 0;
        else if (et == "enthalpyDifference")
            p.enthalpyTransfer = 1;
        else
            refuse("enthalpyTransfer", rel + ": enthalpyTransfer " + et + " (latentHeat, enthalpyDifference)");
        const std::vector<std::string> act = c.get<std::vector<std::string>>("activeLiquids");
        if (act.size() > static_cast<std::size_t>(thermo::kMaxLiquids))
            refuse("activeLiquids", rel + ": too many active liquids");
        for (const std::string& a : act) {
            int lid = -1;
            for (std::size_t i = 0; i < s.liquids.names.size(); ++i)
                if (s.liquids.names[i] == a) lid = static_cast<int>(i);
            if (lid < 0) refuse("activeLiquids", rel + ": active liquid " + a + " is not a liquid of the thermo");
            p.liqId[p.nActive++] = lid;
        }
        if (s.idLiquid < 0) refuse("phaseChangeModel", rel + ": phase change needs a liquid phase");
    } else if (pcm == "liquidEvapFuchsKnudsen") {
        // OpenFOAM v2412: evaporation and condensation of a (liquid solid)
        // solution.
        PhaseChangeSettings& p = s.phaseChange;
        p.model = 3;
        const io::Dictionary& c = sm.subDict(pcm + "Coeffs");
        const std::string et = c.get<std::string>("enthalpyTransfer");
        if (et == "latentHeat")
            p.enthalpyTransfer = 0;
        else if (et == "enthalpyDifference")
            p.enthalpyTransfer = 1;
        else
            refuse("enthalpyTransfer", rel + ": enthalpyTransfer " + et + " (latentHeat, enthalpyDifference)");
        p.gamma = c.get<double>("gamma");
        p.alpham = c.get<double>("alpham");
        const std::vector<std::string> sol = c.get<std::vector<std::string>>("solution");
        if (sol.size() != 2) refuse("solution", rel + ": solution must be (liquid solid)");
        const std::string act = c.get<std::string>("activityCoefficient");
        if (act != "Hoff") refuse("activityCoefficient", rel + ": activityCoefficient " + act + " (Hoff)");
        p.ic = c.get<double>("ic");
        if (s.idLiquid < 0 || s.idSolid < 0)
            refuse("phaseChangeModel", rel + ": liquidEvapFuchsKnudsen needs a liquid and a solid phase");
        const auto local = [&](int phase, const std::string& n) {
            const std::vector<std::string>& names = s.phases[static_cast<std::size_t>(phase)].names;
            for (std::size_t i = 0; i < names.size(); ++i)
                if (names[i] == n) return static_cast<int>(i);
            return -1;
        };
        p.liqId[0] = local(s.idLiquid, sol[0]);
        p.solId = local(s.idSolid, sol[1]);
        if (p.liqId[0] < 0 || p.solId < 0)
            refuse("solution",
                   rel + ": solution (" + sol[0] + " " + sol[1] + ") is not a liquid and a solid component");
        if (static_cast<std::size_t>(p.solId) >= s.solids.size())
            refuse("solution", rel + ": solid " + sol[1] + " has no solid properties");
        p.nActive = 1;
        if (kind != CloudKind::reactingMultiphase)
            refuse("phaseChangeModel", rel + ": liquidEvapFuchsKnudsen is only supported on reactingMultiphase clouds");
    } else if (pcm != "none") {
        refuse("phaseChangeModel", rel + ": phase change model " + pcm +
                                       " (none, liquidEvaporation, liquidEvaporationBoil, liquidEvapFuchsKnudsen)");
    }
    if (spray) {
        if (kind != CloudKind::reacting)
            refuse("sprayCloud", rel + ": a spray cloud is a reacting (single phase) cloud");
        if (s.idLiquid < 0) refuse("compositionModel", rel + ": a spray cloud needs a liquid phase");
        // OpenFOAM 13 spells it atomisationModel.
        const char* ak = sm.found("atomisationModel") ? "atomisationModel" : "atomizationModel";
        const std::string a = sm.getOrDefault<std::string>(ak, "none");
        if (a == "blobsSheetAtomization") {
            s.atomization = 1;
            const io::Dictionary* c = sm.findDict("blobsSheetAtomizationCoeffs");
            if (!c) refuse("atomizationModel", rel + ": blobsSheetAtomizationCoeffs not found");
            s.BSB = c->get<double>("B");
            s.BSangle = c->get<double>("angle");
        } else if (a == "LISA") {
            s.atomization = 2;
            const io::Dictionary* c = sm.findDict("LISACoeffs");
            if (!c) refuse("atomizationModel", rel + ": LISACoeffs not found");
            s.LISACl = c->get<double>("Cl");
            s.LISAcTau = c->get<double>("cTau");
            (void)c->get<double>("Q");  // read, not used (v1912 uses rhoAv/rho)
            s.LISAExp = c->get<double>("lisaExp");
            std::vector<double> dir;
            for (const io::Token& t : c->lookupStream("injectorDirection"))
                if (t.isNumber()) dir.push_back(t.number());
            if (dir.size() != 3) refuse("atomizationModel", rel + ": LISACoeffs/injectorDirection is not a vector");
            // Vector::normalise: v/|v| (zero below ROOTVSMALL).
            const double m = std::sqrt((dir[0] * dir[0] + dir[1] * dir[1]) + dir[2] * dir[2]);
            for (int k = 0; k < 3; ++k) s.LISADir[k] = m < 1e-150 ? 0.0 : dir[static_cast<std::size_t>(k)] / m;
            const std::string m2 = c->get<std::string>("SMDCalculationMethod");
            s.LISASmd = m2 == "method1" ? 1 : 2;  // v1912: anything else is method2
        } else if (a != "none") {
            refuse("atomizationModel", rel + ": atomization model " + a +
                                           " is not supported yet (none, blobsSheetAtomization, LISA)");
        }
        const std::string b = sm.getOrDefault<std::string>("breakupModel", "none");
        if (b == "ReitzDiwakar") {
            s.breakup = 1;
            // solveOscillationEq is ignored (ReitzDiwakar never solves the
            // TAB equation).
            const io::Dictionary* c = sm.findDict("ReitzDiwakarCoeffs");
            if (!c) refuse("breakupModel", rel + ": ReitzDiwakarCoeffs not found");
            if (!c->getOrDefault<bool>("defaultCoeffs", false)) {
                s.Cbag = c->get<double>("Cbag");
                s.Cb = c->get<double>("Cb");
                s.Cstrip = c->get<double>("Cstrip");
                s.Cs = c->get<double>("Cs");
            }
            s.y0 = c->getOrDefault<double>("y0", 0.0);
            s.yDot0 = c->getOrDefault<double>("yDot0", 0.0);
        } else if (b == "TAB") {
            // TAB: the oscillation equation is always solved; Comega, Cmu
            // and WeCrit from TABCoeffs (defaults 8, 5, 12 without it).
            s.breakup = 2;
            const io::Dictionary* c = sm.findDict("TABCoeffs");
            if (!c) refuse("breakupModel", rel + ": TABCoeffs not found");
            if (c->found("solveOscillationEq")) c->findEntry("solveOscillationEq")->markUsed();
            s.TABComega = c->get<double>("Comega");
            s.TABCmu = c->get<double>("Cmu");
            s.TABtwoWeCrit = 2 * c->get<double>("WeCrit");
            const std::string m = c->get<std::string>("SMDCalculationMethod");
            s.smdMethod = m == "method1" ? 1 : 2;  // v1912: anything else is method2 (with a warning)
            s.y0 = c->getOrDefault<double>("y0", 0.0);
            s.yDot0 = c->getOrDefault<double>("yDot0", 0.0);
        } else if (b == "ETAB") {
            // ETAB: the TAB equation with Comega, Cmu and WeCrit from
            // TABCoeffs when the subModels dictionary has one (defaults 8,
            // 5 and 2 WeCrit = 12 otherwise); k1, k2, WeTransition from
            // ETABCoeffs unless defaultCoeffs.
            s.breakup = 3;
            const io::Dictionary* c = sm.findDict("ETABCoeffs");
            if (!c) refuse("breakupModel", rel + ": ETABCoeffs not found");
            if (const io::Dictionary* t = sm.findDict("TABCoeffs")) {
                s.TABComega = t->get<double>("Comega");
                s.TABCmu = t->get<double>("Cmu");
                s.TABtwoWeCrit = 2 * t->get<double>("WeCrit");
            }
            if (!c->getOrDefault<bool>("defaultCoeffs", false)) {
                s.ETABk1 = c->get<double>("k1");
                s.ETABk2 = c->get<double>("k2");
                s.ETABWeTransition = c->get<double>("WeTransition");
            }
            const double wt = s.ETABWeTransition;
            s.ETABAWe = (s.ETABk2 / s.ETABk1 * std::sqrt(wt) - 1.0) / ((wt * wt) * (wt * wt));
            s.y0 = c->getOrDefault<double>("y0", 0.0);
            s.yDot0 = c->getOrDefault<double>("yDot0", 0.0);
        } else if (b == "PilchErdman") {
            s.breakup = 4;
            const io::Dictionary* c = sm.findDict("PilchErdmanCoeffs");
            if (!c) refuse("breakupModel", rel + ": PilchErdmanCoeffs not found");
            if (!c->getOrDefault<bool>("defaultCoeffs", false)) {
                s.PEB1 = c->get<double>("B1");
                s.PEB2 = c->get<double>("B2");
            }
            s.y0 = c->getOrDefault<double>("y0", 0.0);
            s.yDot0 = c->getOrDefault<double>("yDot0", 0.0);
        } else if (b == "ReitzKHRT") {
            // ReitzKHRT: Kelvin-Helmholtz stripping (child parcels) and
            // Rayleigh-Taylor breakup; solveOscillationEq is ignored.
            s.breakup = 5;
            const io::Dictionary* c = sm.findDict("ReitzKHRTCoeffs");
            if (!c) refuse("breakupModel", rel + ": ReitzKHRTCoeffs not found");
            if (c->found("solveOscillationEq")) c->findEntry("solveOscillationEq")->markUsed();
            if (!c->getOrDefault<bool>("defaultCoeffs", false)) {
                s.KHB0 = c->get<double>("B0");
                s.KHB1 = c->get<double>("B1");
                s.KHCtau = c->get<double>("Ctau");
                s.KHCRT = c->get<double>("CRT");
                s.KHmsLimit = c->get<double>("msLimit");
                s.KHWeberLimit = c->get<double>("WeberLimit");
            }
            s.y0 = c->getOrDefault<double>("y0", 0.0);
            s.yDot0 = c->getOrDefault<double>("yDot0", 0.0);
        } else if (b == "SHF") {
            // SHF (Schmehl): bag, multimode and shear breakup with the
            // product size drawn from a distribution; shear breakup makes
            // a child parcel. v1912 has no default coefficients.
            s.breakup = 6;
            static const char* const kSHFKeys[29] = {
                "weCorrCoeff", "weBuCrit", "weBuBag", "weBuMM", "ohnCoeffCrit", "ohnCoeffBag", "ohnCoeffMM",
                "ohnExpCrit", "ohnExpBag", "ohnExpMM", "Cinit", "C1", "C2", "C3", "Cexp1", "Cexp2", "Cexp3",
                "Weconst", "Wecrit1", "Wecrit2", "CoeffD", "OnExpD", "WeExpD", "mu", "sigma", "d32Coeff",
                "cDmaxBM", "cDmaxS", "corePerc"};
            const io::Dictionary* c = sm.findDict("SHFCoeffs");
            if (!c) refuse("breakupModel", rel + ": SHFCoeffs not found");
            for (int i = 0; i < 29; ++i) {
                if (!c->found(kSHFKeys[i]))
                    refuse("breakupModel", rel + ": SHFCoeffs entry " + std::string(kSHFKeys[i]) + " not found");
                s.SHF[i] = c->get<double>(kSHFKeys[i]);
            }
            s.y0 = c->getOrDefault<double>("y0", 0.0);
            s.yDot0 = c->getOrDefault<double>("yDot0", 0.0);
        } else if (b != "none") {
            refuse("breakupModel", rel + ": breakup model " + b +
                                       " is not supported yet (none, ReitzDiwakar, TAB, ETAB, PilchErdman, ReitzKHRT, SHF)");
        }
    }
    return s;
}

void mapCarrierSpecies(ReactingSettings& s, const std::vector<std::string>& carrierSpecies, const std::string& rel,
                       const std::vector<thermo::ThermoProperties>* props) {
    auto find = [&](const std::string& n) {
        for (std::size_t i = 0; i < carrierSpecies.size(); ++i)
            if (carrierSpecies[i] == n) return static_cast<int>(i);
        return -1;
    };
    for (CompositionPhase& ph : s.phases)
        for (std::size_t i = 0; i < ph.names.size(); ++i) ph.carrierIds[i] = find(ph.names[i]);
    PhaseChangeSettings& p = s.phaseChange;
    for (int k = 0; k < p.nActive; ++k) {
        const std::string& n = s.liquids.names[static_cast<std::size_t>(p.liqId[k])];
        p.carrierId[k] = find(n);
        if (p.carrierId[k] < 0) refuse("activeLiquids", rel + ": active liquid " + n + " is not a carrier specie");
    }
    HeterogeneousSettings& h = s.hetero;
    if (h.model != 0) {
        h.O2 = find("O2");
        if (h.O2 < 0) refuse("heterogeneousReactingModel", rel + ": MUCSheterogeneousRate needs a carrier O2");
        if (!props) throw std::logic_error("mapCarrierSpecies: the heterogeneous reaction needs the carrier thermo");
        h.WO2 = double((*props)[static_cast<std::size_t>(h.O2)].W);
    }
    CoalSettings& cs = s.coal;
    if (cs.surface) {
        // COxidationKineticDiffusionLimitedRate: carrier O2 and CO2, WC =
        // W(CO2) - W(O2), the heat of formation of CO2.
        cs.O2 = find("O2");
        cs.CO2 = find("CO2");
        if (cs.O2 < 0 || cs.CO2 < 0)
            refuse("surfaceReactionModel", rel + ": COxidationKineticDiffusionLimitedRate needs carrier O2 and CO2");
        if (!props) throw std::logic_error("mapCarrierSpecies: the surface reaction needs the carrier thermo");
        const thermo::ThermoProperties& o2 = (*props)[static_cast<std::size_t>(cs.O2)];
        const thermo::ThermoProperties& co2 = (*props)[static_cast<std::size_t>(cs.CO2)];
        cs.WO2 = double(o2.W);
        cs.WC = double(co2.W) - cs.WO2;
        cs.HcCO2 = co2.capacity == thermo::ThermoProperties::janaf ? double(co2.janafHc()) : double(co2.Hf);
    }
}

}  // namespace vela::lagrangian
