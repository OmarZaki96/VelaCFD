// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/lagrangian/reacting_settings.hpp"

#include <cmath>
#include <stdexcept>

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

}  // namespace

int ReactingSettings::nY() const {
    if (kind == CloudKind::reacting) return phases.empty() ? 0 : static_cast<int>(phases[0].names.size());
    if (kind == CloudKind::reactingMultiphase) {
        int n = 3;
        for (const CompositionPhase& p : phases) n += static_cast<int>(p.names.size());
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
    const io::Dictionary& cp = dict.subDict("constantProperties");
    s.T0 = cp.get<double>("T0");
    s.Cp0 = cp.get<double>("Cp0");
    s.TMin = cp.getOrDefault<double>("TMin", 200.0);
    s.TMax = cp.getOrDefault<double>("TMax", 5000.0);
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
        else
            throw std::runtime_error("constantProperties: volumeUpdateMethod " + m +
                                     " is not supported (use constantRho or constantVolume)");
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
        (void)readScheme(sch, "rho", s.rhoCoeff, rel);
        (void)readScheme(sch, "Yi", s.YiCoeff, rel);
    }
    if (sol.getOrDefault<bool>("radiation", false) || dict.getOrDefault<bool>("radiation", false))
        refuse("radiation", rel + ": cloud radiation is not supported yet");

    const io::Dictionary& sm = dict.subDict("subModels");
    if (const std::string r = sm.getOrDefault<std::string>("radiation", "off"); r != "off" && r != "false")
        refuse("radiation", rel + ": cloud radiation is not supported yet");

    // Heat transfer.
    const std::string ht = sm.getOrDefault<std::string>("heatTransferModel", "none");
    if (ht == "RanzMarshall") {
        s.heatTransfer = true;
        s.bird = sm.subDict("RanzMarshallCoeffs").get<bool>("BirdCorrection");
    } else if (ht != "none") {
        refuse("heatTransferModel", rel + ": heat transfer model " + ht + " (none, RanzMarshall)");
    }

    // Liquids of the carrier thermo.
    if (const io::Dictionary* lq = thermoDict.findDict("liquids")) s.liquids = thermo::readLiquidMixture(*lq);
    if (const io::Dictionary* sd = thermoDict.findDict("solids"); sd && !sd->keys().empty())
        refuse("solids", rel + ": solid properties are not supported yet");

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
        if (!s.phases[static_cast<std::size_t>(s.idSolid)].names.empty())
            refuse("compositionModel", rel + ": solid parcel components are not supported yet");
        auto noneModel = [&](const char* key) {
            const std::string v = sm.getOrDefault<std::string>(key, "none");
            if (v != "none") refuse(key, rel + ": " + key + " " + v + " is not supported yet (none)");
        };
        noneModel("devolatilisationModel");
        noneModel("surfaceReactionModel");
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
    const std::string pcm = sm.getOrDefault<std::string>("phaseChangeModel", "none");
    if (pcm == "liquidEvaporation" || pcm == "liquidEvaporationBoil") {
        PhaseChangeSettings& p = s.phaseChange;
        p.model = pcm == "liquidEvaporation" ? 1 : 2;
        const io::Dictionary& c = sm.subDict(pcm + "Coeffs");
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
    } else if (pcm != "none") {
        refuse("phaseChangeModel",
               rel + ": phase change model " + pcm + " (none, liquidEvaporation, liquidEvaporationBoil)");
    }
    if (spray) {
        if (kind != CloudKind::reacting)
            refuse("sprayCloud", rel + ": a spray cloud is a reacting (single phase) cloud");
        if (s.idLiquid < 0) refuse("compositionModel", rel + ": a spray cloud needs a liquid phase");
        // OpenFOAM 13 spells it atomisationModel.
        const char* ak = sm.found("atomisationModel") ? "atomisationModel" : "atomizationModel";
        if (const std::string a = sm.getOrDefault<std::string>(ak, "none"); a != "none")
            refuse("atomizationModel", rel + ": atomization model " + a + " is not supported yet (none)");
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
        } else if (b != "none") {
            refuse("breakupModel", rel + ": breakup model " + b + " is not supported yet (none, ReitzDiwakar)");
        }
    }
    return s;
}

void mapCarrierSpecies(ReactingSettings& s, const std::vector<std::string>& carrierSpecies, const std::string& rel) {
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
}

}  // namespace vela::lagrangian
