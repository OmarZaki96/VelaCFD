// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/thermo/chemistry.hpp"

#include "chemistry_isat.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::thermo {

// ============================================================== settings

ChemistrySettings readChemistrySettings(const io::Case& c, bool combustion, const std::string& phase, bool allowTdac) {
    ChemistrySettings s;
    const std::string sfx = phase.empty() ? std::string() : "." + phase;
    const std::string cp = c.constantDir() + "/combustionProperties" + sfx;
    if (combustion && !io::fileExists(cp)) return s;
    if (!combustion) return readChemistryProperties(c, s, phase);
    const io::Dictionary comb = io::readDictionary(cp, c.parseOptions());
    const std::string model = comb.getOrDefault<std::string>("combustionModel", "none");
    if (model == "none") return s;
    if (!comb.getOrDefault<bool>("active", true)) {
        if (model == "PaSR" || model == "EDC") s.inactiveCombustionModel = model;
        return s;
    }
    if (model != "laminar" && model != "PaSR" && model != "EDC" && model != "diffusionMulticomponent")
        io::refuse("combustionModel", cp + ": combustionModel " + model +
                                          " is not supported yet (laminar, PaSR, EDC, diffusionMulticomponent)");
    s.combustionModel = model;
    static const io::Dictionary empty;
    const io::Dictionary* cd = comb.findDict(model + "Coeffs");
    const io::Dictionary& coeffs = cd ? *cd : empty;
    if (model == "diffusionMulticomponent") {
        s.dmcFuels = coeffs.get<std::vector<std::string>>("fuels");
        s.dmcOxidants = coeffs.get<std::vector<std::string>>("oxidants");
        const auto list = [&](const char* k) {
            std::vector<scalar> v;
            if (coeffs.found(k))
                for (double x : coeffs.get<std::vector<double>>(k)) v.push_back(static_cast<scalar>(x));
            return v;
        };
        s.dmcOxidantRes = list("oxidantRes");
        if (!coeffs.found("oxidantRes"))
            throw std::runtime_error(cp + ": diffusionMulticomponentCoeffs: oxidantRes not found");
        s.dmcCi = list("Ci");
        s.dmcYoxStream = list("YoxStream");
        s.dmcYfStream = list("YfStream");
        s.dmcSigma = list("sigma");
        s.dmcFtCorr = list("ftCorr");
        s.dmcAlpha = static_cast<scalar>(coeffs.getOrDefault<double>("alpha", 1));
        if (coeffs.getOrDefault<bool>("laminarIgn", false))
            io::refuse("combustionModel", cp + ": diffusionMulticomponent laminarIgn yes is not supported yet");
    }
    if (model != "EDC" && model != "diffusionMulticomponent" &&
        !coeffs.getOrDefault<bool>("integrateReactionRate", true))
        io::refuse("combustionModel", cp + ": " + model + " integrateReactionRate false is not supported yet");
    if (model == "PaSR") s.Cmix = static_cast<scalar>(coeffs.get<double>("Cmix"));
    if (model != "EDC" && coeffs.found("maxIntegrationTime"))
        s.maxIntegrationTime = coeffs.get<double>("maxIntegrationTime");
    if (model == "EDC") {
        const std::string v = coeffs.getOrDefault<std::string>("version", "v2005");
        const char* names[] = {"v1981", "v1996", "v2005", "v2016"};
        const scalar e1[] = {3, 2, 2, 2}, e2[] = {3, 3, 2, 2};
        s.edcVersion = -1;
        for (int k = 0; k < 4; ++k)
            if (v == names[k]) s.edcVersion = k;
        if (s.edcVersion < 0)
            throw std::runtime_error(cp + ": EDC version " + v + " is not one of v1981, v1996, v2005, v2016");
        s.C1 = static_cast<scalar>(coeffs.getOrDefault<double>("C1", 0.05774));
        s.C2 = static_cast<scalar>(coeffs.getOrDefault<double>("C2", 0.5));
        s.Cgamma = static_cast<scalar>(coeffs.getOrDefault<double>("Cgamma", 2.1377));
        s.Ctau = static_cast<scalar>(coeffs.getOrDefault<double>("Ctau", 0.4083));
        s.exp1 = static_cast<scalar>(coeffs.getOrDefault<double>("exp1", e1[s.edcVersion]));
        s.exp2 = static_cast<scalar>(coeffs.getOrDefault<double>("exp2", e2[s.edcVersion]));
    }
    s = readChemistryProperties(c, s, phase);
    // (a flow solver also has to skip v1912's inactive species, which are
    // neither solved nor written, and write the TabulationResults field)
    if (s.tdac && !allowTdac)
        io::refuse("chemistryType", c.constantDir() + "/chemistryProperties" + sfx +
                                        ": chemistry method TDAC is not supported by this solver yet");
    return s;
}

namespace {
// Marks every keyword of `d` as read (settings this run does not use).
void markAllUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAllUsed(e->dict());
    }
}
}  // namespace

ChemistrySettings readChemistryProperties(const io::Case& c, ChemistrySettings s, const std::string& phase) {
    const std::string ch = c.constantDir() + "/chemistryProperties" + (phase.empty() ? std::string() : "." + phase);
    const io::Dictionary d = io::readDictionary(ch, c.parseOptions());
    s.on = d.get<bool>("chemistry");
    if (!s.on) return s;
    const io::Dictionary& type = d.subDict("chemistryType");
    s.solver = type.get<std::string>("solver");
    const std::string method = type.getOrDefault<std::string>("method", "standard");
    if (method != "standard" && method != "TDAC")
        io::refuse("chemistryType", ch + ": chemistry method " + method + " is not supported yet (standard, TDAC)");
    if (method == "TDAC") {
        s.tdac = true;
        if (type.get<std::string>("solver") != "ode")
            io::refuse("chemistryType", ch + ": TDAC with solver " + type.get<std::string>("solver") +
                                            " (v1912 builds TDAC with ode only)");
        const io::Dictionary& red = d.subDict("reduction");
        s.reduction = red.getOrDefault<bool>("active", false);
        s.reductionLog = red.getOrDefault<bool>("log", false);
        if (s.reductionLog && red.getOrDefault<bool>("active", false))
            io::notices().ignored(red, "log", "the TDAC/ timing files (cpu_*.out, nActiveSpecies.out) are not written");
        s.reductionTol = static_cast<scalar>(red.getOrDefault<double>("tolerance", 1e-4));
        const std::string rm = red.get<std::string>("method");
        if (rm != "none" && rm != "DAC")
            io::refuse("reduction", ch + ": reduction method " + rm + " is not supported yet (none, DAC)");
        if (rm == "none") s.reduction = false;
        if (s.reduction) {
            if (red.getOrDefault<bool>("automaticSIS", true))
                io::refuse("reduction", ch + ": DAC automaticSIS on is not supported yet (set automaticSIS off)");
            s.initialSet = red.subDict("initialSet").keys();
            if (red.found("fuelSpecies")) markAllUsed(red.subDict("fuelSpecies"));  // (automaticSIS only)
        }
        const io::Dictionary& tab = d.subDict("tabulation");
        const std::string tm = tab.get<std::string>("method");
        if (tm != "none" && tm != "ISAT")
            io::refuse("tabulation", ch + ": tabulation method " + tm + " is not supported (none, ISAT)");
        s.tabulation = tm == "ISAT" && tab.getOrDefault<bool>("active", false);
        if (s.tabulation) {
            // VelaCFD's own ISAT (Pope 1997, Contino et al. 2011): the same
            // settings, its own tree and growth rules, so results agree
            // with v1912 to about the tolerance, not to round-off.
            s.isatTolerance = tab.getOrDefault<double>("tolerance", 1e-4);
            if (tab.found("scaleFactor")) {
                const io::Dictionary& sf = tab.subDict("scaleFactor");
                for (const std::string& k : sf.keys()) {
                    const double v = sf.get<double>(k);
                    if (k == "otherSpecies")
                        s.scaleOther = v;
                    else if (k == "Temperature")
                        s.scaleT = v;
                    else if (k == "Pressure")
                        s.scaleP = v;
                    else if (k == "deltaT")
                        s.scaleDeltaT = v;
                    else
                        s.scaleSpecies.emplace_back(k, v);
                }
            }
            s.maxNLeafs = tab.getOrDefault<label>("maxNLeafs", 5000);
            s.chPMaxLifeTime = tab.getOrDefault<label>("chPMaxLifeTime", 100);
            s.maxGrowth = tab.getOrDefault<label>("maxGrowth", 10);
            s.checkEntireTreeInterval = tab.getOrDefault<label>("checkEntireTreeInterval", 1);
            s.maxDepthFactor = tab.getOrDefault<double>("maxDepthFactor", 2);
            s.minBalanceThreshold = tab.getOrDefault<label>("minBalanceThreshold", 30);
            s.growPoints = tab.getOrDefault<bool>("growPoints", true);
            s.maxNumNewDim = tab.getOrDefault<label>("maxNumNewDim", 0);
            if (tab.getOrDefault<bool>("MRURetrieve", false))
                io::refuse("tabulation", ch + ": ISAT MRURetrieve on is not supported (set MRURetrieve false)");
            if (tab.getOrDefault<bool>("log", false))
                io::notices().ignored(tab, "log", "the TDAC/ ISAT statistics files are not written");
        }
        markAllUsed(tab);
        if (d.found("importantSpecies")) markAllUsed(d.subDict("importantSpecies"));  // (unread in v1912)
    }
    if (s.solver != "EulerImplicit" && s.solver != "ode")
        io::refuse("chemistryType",
                   ch + ": chemistry solver " + s.solver + " is not supported yet (EulerImplicit, ode)");
    s.deltaTChemIni = static_cast<scalar>(d.get<double>("initialChemicalTimeStep"));
    s.deltaTChemMax = static_cast<scalar>(d.getOrDefault<double>("maxChemicalTimeStep", 1e15));
    s.Treact = static_cast<scalar>(d.getOrDefault<double>("Treact", 0));
    if (s.solver == "EulerImplicit") {
        const io::Dictionary& ei = d.subDict("EulerImplicitCoeffs");
        s.cTauChem = static_cast<scalar>(ei.get<double>("cTauChem"));
        s.eqRateLimiter = ei.get<bool>("equilibriumRateLimiter");
    } else {
        const io::Dictionary& oc = d.subDict("odeCoeffs");
        s.odeSolver = oc.get<std::string>("solver");
        if (s.odeSolver != "seulex" && s.odeSolver != "Rosenbrock34")
            io::refuse("odeCoeffs",
                       ch + ": ODE solver " + s.odeSolver + " is not supported yet (seulex, Rosenbrock34)");
        s.absTol = static_cast<scalar>(oc.getOrDefault<double>("absTol", 1e-15));
        s.relTol = static_cast<scalar>(oc.getOrDefault<double>("relTol", 1e-4));
        s.maxSteps = static_cast<int>(oc.getOrDefault<label>("maxSteps", 10000));
        if (s.odeSolver == "Rosenbrock34") {
            s.safeScale = static_cast<scalar>(oc.getOrDefault<double>("safeScale", 0.9));
            s.alphaInc = static_cast<scalar>(oc.getOrDefault<double>("alphaIncrease", 0.2));
            s.alphaDec = static_cast<scalar>(oc.getOrDefault<double>("alphaDecrease", 0.25));
            s.minScale = static_cast<scalar>(oc.getOrDefault<double>("minScale", 0.2));
            s.maxScale = static_cast<scalar>(oc.getOrDefault<double>("maxScale", 10));
        }
    }
    return s;
}

// ============================================================== reactions

namespace {

// One side of "a A + b B^e = ...": optional stoichiometric coefficient,
// specie name, optional ^exponent (default: the coefficient).
void parseSide(const std::string& text, const std::vector<std::string>& species, const std::string& where,
               ReactionTerm* terms, int& n) {
    std::istringstream is(text);
    std::string tok;
    n = 0;
    bool wantTerm = true;
    scalar pending = 1;
    bool havePending = false;
    while (is >> tok) {
        if (tok == "+") {
            if (wantTerm) throw std::runtime_error(where + ": misplaced '+'");
            wantTerm = true;
            continue;
        }
        if (!wantTerm) throw std::runtime_error(where + ": expected '+' before " + tok);
        // A coefficient written apart ("2 O2") or joined ("2O2").
        std::size_t k = 0;
        while (k < tok.size() && (std::isdigit(static_cast<unsigned char>(tok[k])) || tok[k] == '.')) ++k;
        if (k == tok.size()) {
            pending = static_cast<scalar>(std::atof(tok.c_str()));
            havePending = true;
            continue;
        }
        ReactionTerm t;
        t.stoich = havePending ? pending : scalar(1);
        if (k > 0) t.stoich = static_cast<scalar>(std::atof(tok.substr(0, k).c_str()));
        havePending = false;
        std::string name = tok.substr(k);
        t.exponent = t.stoich;
        const std::size_t caret = name.find('^');
        if (caret != std::string::npos) {
            t.exponent = static_cast<scalar>(std::atof(name.substr(caret + 1).c_str()));
            name.resize(caret);
        }
        for (std::size_t i = 0; i < species.size(); ++i)
            if (species[i] == name) t.index = static_cast<int>(i);
        if (t.index < 0) throw std::runtime_error(where + ": unknown specie " + name);
        if (n >= kMaxReactionTerms)
            throw std::runtime_error(where + ": more than " + std::to_string(kMaxReactionTerms) + " species on a side");
        terms[n++] = t;
        wantTerm = false;
    }
    if (n == 0 || wantTerm) throw std::runtime_error(where + ": incomplete reaction side '" + text + "'");
}

}  // namespace

namespace {

ArrheniusCoeffs readArrhenius(const io::Dictionary& d) {
    ArrheniusCoeffs k;
    k.A = static_cast<scalar>(d.get<double>("A"));
    k.beta = static_cast<scalar>(d.get<double>("beta"));
    k.Ta = static_cast<scalar>(d.get<double>("Ta"));
    return k;
}

// thirdBodyEfficiencies: "coeffs" ((specie value) ...) for every specie,
// or defaultEfficiency.
std::vector<scalar> readEfficiencies(const io::Dictionary& d, const std::vector<std::string>& species,
                                     const std::string& where) {
    const std::size_t n = species.size();
    std::vector<scalar> eff(n, 0);
    if (!d.findEntry("coeffs")) {
        const scalar e = static_cast<scalar>(d.get<double>("defaultEfficiency"));
        for (scalar& v : eff) v = e;
        return eff;
    }
    using T = io::Token::Type;
    const io::TokenList& ts = d.lookupStream("coeffs");
    std::size_t i = 0;
    auto punct = [&](char ch) { return i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == ch; };
    auto number = [&](double& v) {
        if (i >= ts.size()) return false;
        if (ts[i].type == T::Scalar)
            v = ts[i].scalarValue;
        else if (ts[i].type == T::Label)
            v = static_cast<double>(ts[i].labelValue);
        else
            return false;
        ++i;
        return true;
    };
    if (i < ts.size() && ts[i].type == T::Label) ++i;  // list size
    if (!punct('(')) throw std::runtime_error(where + ": coeffs must be a list of (specie efficiency)");
    ++i;
    std::size_t count = 0;
    while (i < ts.size() && !punct(')')) {
        if (!punct('(')) throw std::runtime_error(where + ": coeffs: expected (specie efficiency)");
        ++i;
        if (i >= ts.size() || (ts[i].type != T::Word && ts[i].type != T::String))
            throw std::runtime_error(where + ": coeffs: expected a specie name");
        const std::string name = ts[i++].text;
        double v = 0;
        if (!number(v)) throw std::runtime_error(where + ": coeffs: expected an efficiency for " + name);
        if (!punct(')')) throw std::runtime_error(where + ": coeffs: expected ) after " + name);
        ++i;
        std::size_t k = 0;
        while (k < n && species[k] != name) ++k;
        if (k == n) throw std::runtime_error(where + ": coeffs: unknown specie " + name);
        eff[k] = static_cast<scalar>(v);
        ++count;
    }
    if (count != n)
        throw std::runtime_error(where + ": number of efficiencies = " + std::to_string(count) +
                                 " is not equal to the number of species " + std::to_string(n));
    return eff;
}

// The reaction thermo (OpenFOAM Reaction::setThermo): the sums over each
// side of stoich W thermo (specie and janaf operator+=), then rhs minus
// lhs (operator==). Species have mass Y = 1.
struct SideThermo {
    double Y = 0, W = 0, Tcommon = 0;
    double lo[7] = {0, 0, 0, 0, 0, 0, 0};
    double hi[7] = {0, 0, 0, 0, 0, 0, 0};
};

SideThermo sideThermo(const ReactionTerm* t, int n, const std::vector<ThermoProperties>& thermo) {
    constexpr double small = 1e-15;
    auto term = [&](const ReactionTerm& r) {
        const ThermoProperties& p = thermo[static_cast<std::size_t>(r.index)];
        SideThermo s;
        s.Y = static_cast<double>(r.stoich) * static_cast<double>(p.W);
        s.W = p.W;
        s.Tcommon = p.Tcommon;
        for (int j = 0; j < 7; ++j) {
            s.lo[j] = p.lo[j];
            s.hi[j] = p.hi[j];
        }
        return s;
    };
    SideThermo m = term(t[0]);
    for (int k = 1; k < n; ++k) {
        const SideThermo o = term(t[k]);
        double Y1 = m.Y;
        const double sumY = m.Y + o.Y;
        if (std::abs(sumY) > small) m.W = sumY / (m.Y / m.W + o.Y / o.W);
        m.Y = sumY;
        if (std::abs(m.Y) > small) {
            Y1 /= m.Y;
            const double Y2 = o.Y / m.Y;
            for (int j = 0; j < 7; ++j) {
                m.hi[j] = Y1 * m.hi[j] + Y2 * o.hi[j];
                m.lo[j] = Y1 * m.lo[j] + Y2 * o.lo[j];
            }
        }
    }
    return m;
}

void setReactionThermo(ReactionData& d, const std::vector<ThermoProperties>& thermo) {
    constexpr double small = 1e-15, great = 1e15;
    const SideThermo l = sideThermo(d.lhs, d.nl, thermo);
    const SideThermo r = sideThermo(d.rhs, d.nr, thermo);
    double diffY = r.Y - l.Y;
    if (std::abs(diffY) < small) diffY = small;
    const double diffRW = r.Y / r.W - l.Y / l.W;
    const double W = std::abs(diffRW) > small ? diffY / diffRW : great;
    const double Y1 = r.Y / diffY, Y2 = l.Y / diffY;
    d.Y = static_cast<scalar>(diffY);
    d.W = static_cast<scalar>(W);
    d.Tcommon = static_cast<scalar>(r.Tcommon);
    for (int j = 0; j < 7; ++j) {
        d.hi[j] = static_cast<scalar>(Y1 * r.hi[j] - Y2 * l.hi[j]);
        d.lo[j] = static_cast<scalar>(Y1 * r.lo[j] - Y2 * l.lo[j]);
    }
}

}  // namespace

Mechanism readReactions(const io::Dictionary& chemistryFile, const std::vector<std::string>& species,
                        const std::vector<ThermoProperties>& thermo) {
    Mechanism mech;
    const io::Dictionary* rd = chemistryFile.findDict("reactions");
    if (!rd) return mech;
    const std::string supported =
        "(ir)reversible Arrhenius, thirdBodyArrhenius, LandauTeller, Janev, powerSeries, "
        "Arrhenius{Lindemann,Troe,SRI}{FallOff,ChemicallyActivated}, (ir)reversible LangmuirHinshelwood, "
        "nonEquilibriumReversible Arrhenius, thirdBodyArrhenius and "
        "LandauTeller, irreversibleinfinite";
    // The coefficients of the simple rates (k and x) from `rd`.
    const auto readSimple = [&](int rateType, const io::Dictionary& rd, ArrheniusCoeffs& k, scalar* x) {
        k = readArrhenius(rd);
        if (rateType == ReactionData::LandauTeller) {
            x[0] = static_cast<scalar>(rd.get<double>("B"));
            x[1] = static_cast<scalar>(rd.get<double>("C"));
        } else if (rateType == ReactionData::Janev || rateType == ReactionData::PowerSeries) {
            const std::size_t n = rateType == ReactionData::Janev ? 9 : 4;
            const std::vector<double> b = rd.get<std::vector<double>>(rateType == ReactionData::Janev ? "b" : "coeffs");
            if (b.size() != n)
                throw std::runtime_error(rd.sourceName() + ": " + std::to_string(n) + " coefficients expected");
            for (std::size_t i = 0; i < n; ++i) x[i] = static_cast<scalar>(b[i]);
        }
    };
    for (const std::string& key : rd->keys()) {
        const io::Dictionary& r = rd->subDict(key);
        const std::string where = r.sourceName() + ": reaction " + key;
        const std::string type = r.get<std::string>("type");
        ReactionData d;
        std::string rate;
        if (type.rfind("irreversible", 0) == 0) {
            rate = type.substr(12);
        } else if (type.rfind("reversible", 0) == 0) {
            rate = type.substr(10);
            d.reversible = 1;
        } else if (type.rfind("nonEquilibriumReversible", 0) == 0) {
            rate = type.substr(24);
            d.reversible = 1;
            d.nonEquilibrium = 1;
        } else {
            io::refuse("reactions", where + ": reaction type " + type + " is not supported yet (" + supported + ")");
        }
        const int simple = rate == "ArrheniusReaction"      ? ReactionData::Arrhenius
                           : rate == "LandauTellerReaction" ? ReactionData::LandauTeller
                           : rate == "JanevReaction"        ? ReactionData::Janev
                           : rate == "powerSeriesReaction"  ? ReactionData::PowerSeries
                                                            : -1;
        if (d.nonEquilibrium && rate == "thirdBodyArrheniusReaction") {
            // v1912 NonEquilibriumReversibleReaction with
            // thirdBodyArrheniusReactionRate: forward and reverse each read
            // A, beta, Ta and their own efficiencies from their sub-dictionary.
            d.rate = ReactionData::ThirdBody;
            const io::Dictionary& fd = r.subDict("forward");
            const io::Dictionary& rv = r.subDict("reverse");
            d.k = readArrhenius(fd);
            d.kRev = readArrhenius(rv);
            d.eff = static_cast<int>(mech.efficiencies.size());
            const std::vector<scalar> ef = readEfficiencies(fd, species, where);
            mech.efficiencies.insert(mech.efficiencies.end(), ef.begin(), ef.end());
            d.effRev = static_cast<int>(mech.efficiencies.size());
            const std::vector<scalar> er = readEfficiencies(rv, species, where);
            mech.efficiencies.insert(mech.efficiencies.end(), er.begin(), er.end());
        } else if (d.nonEquilibrium && simple != ReactionData::Arrhenius && simple != ReactionData::LandauTeller) {
            io::refuse("reactions", where + ": reaction type " + type + " is not supported yet (" + supported + ")");
        } else if (d.nonEquilibrium) {
            d.rate = simple;
            readSimple(simple, r.subDict("forward"), d.k, d.x);
            readSimple(simple, r.subDict("reverse"), d.kRev, d.xRev);
        } else if (simple >= 0) {
            d.rate = simple;
            readSimple(simple, r, d.k, d.x);
        } else if (rate == "thirdBodyArrheniusReaction") {
            d.rate = ReactionData::ThirdBody;
            d.k = readArrhenius(r);
            d.eff = static_cast<int>(mech.efficiencies.size());
            const std::vector<scalar> e = readEfficiencies(r, species, where);
            mech.efficiencies.insert(mech.efficiencies.end(), e.begin(), e.end());
        } else if (rate == "ArrheniusLindemannFallOffReaction" || rate == "ArrheniusTroeFallOffReaction" ||
                   rate == "ArrheniusSRIFallOffReaction" || rate == "ArrheniusLindemannChemicallyActivatedReaction" ||
                   rate == "ArrheniusTroeChemicallyActivatedReaction" ||
                   rate == "ArrheniusSRIChemicallyActivatedReaction") {
            const bool ca = rate.find("ChemicallyActivated") != std::string::npos;
            const int fn = rate.find("Troe") != std::string::npos ? 1 : rate.find("SRI") != std::string::npos ? 2 : 0;
            static const int rates[2][3] = {
                {ReactionData::Lindemann, ReactionData::Troe, ReactionData::SRI},
                {ReactionData::ChemActLindemann, ReactionData::ChemActTroe, ReactionData::ChemActSRI}};
            d.rate = rates[ca ? 1 : 0][fn];
            // v1912 FallOffReactionRate reads the k0, kInf, F and
            // thirdBodyEfficiencies sub-dictionaries, but
            // ChemicallyActivatedReactionRate reads all four from the
            // reaction dictionary itself, so k0 == kInf there.
            d.k0 = readArrhenius(ca ? r : r.subDict("k0"));
            d.k = readArrhenius(ca ? r : r.subDict("kInf"));
            if (fn == 1) {
                const io::Dictionary& F = ca ? r : r.subDict("F");
                d.alpha = static_cast<scalar>(F.get<double>("alpha"));
                d.Tsss = static_cast<scalar>(F.get<double>("Tsss"));
                d.Ts = static_cast<scalar>(F.get<double>("Ts"));
                d.Tss = static_cast<scalar>(F.get<double>("Tss"));
            } else if (fn == 2) {
                const io::Dictionary& F = ca ? r : r.subDict("F");
                const char* names[] = {"a", "b", "c", "d", "e"};
                for (int i = 0; i < 5; ++i) d.x[i] = static_cast<scalar>(F.get<double>(names[i]));
            }
            d.eff = static_cast<int>(mech.efficiencies.size());
            const std::vector<scalar> e = readEfficiencies(ca ? r : r.subDict("thirdBodyEfficiencies"), species, where);
            mech.efficiencies.insert(mech.efficiencies.end(), e.begin(), e.end());
        } else if (rate == "LangmuirHinshelwoodReaction" && !d.nonEquilibrium) {
            // v1912 LangmuirHinshelwoodReactionRate: coeffs is a list of
            // five (A Ta) pairs; the inhibiting species are always CO, C3H6
            // and NO (v1912 indexes c with -1 when one is missing).
            d.rate = ReactionData::LangmuirHinshelwood;
            const auto coeffs = r.get<std::vector<std::array<double, 2>>>("coeffs");
            if (coeffs.size() != 5)
                throw std::runtime_error(where + ": LangmuirHinshelwood coeffs needs 5 (A Ta) pairs, got " +
                                         std::to_string(coeffs.size()));
            d.k.A = static_cast<scalar>(coeffs[0][0]);
            d.k.Ta = static_cast<scalar>(coeffs[0][1]);
            for (int i = 1; i < 5; ++i) {
                d.x[i - 1] = static_cast<scalar>(coeffs[i][0]);
                d.x[i + 3] = static_cast<scalar>(coeffs[i][1]);
            }
            const char* names[] = {"CO", "C3H6", "NO"};
            for (int i = 0; i < 3; ++i) {
                for (std::size_t s = 0; s < species.size(); ++s)
                    if (species[s] == names[i]) d.lh[i] = static_cast<int>(s);
                if (d.lh[i] < 0)
                    io::refuse("reactions", where + ": LangmuirHinshelwood reactions need the specie " + names[i] +
                                                " (OpenFOAM v1912 reads past the concentrations without it)");
            }
        } else if (rate == "infiniteReaction" && !d.reversible) {
            d.rate = ReactionData::Infinite;
        } else {
            io::refuse("reactions", where + ": reaction type " + type + " is not supported yet (" + supported + ")");
        }
        const std::string eq = r.get<std::string>("reaction");
        const std::size_t e = eq.find('=');
        if (e == std::string::npos) throw std::runtime_error(where + ": no '=' in \"" + eq + "\"");
        parseSide(eq.substr(0, e), species, where, d.lhs, d.nl);
        parseSide(eq.substr(e + 1), species, where, d.rhs, d.nr);
        setReactionThermo(d, thermo);
        mech.reactions.push_back(d);
    }
    return mech;
}

// ============================================================== kernels

namespace {

constexpr scalar kSmall = scalar(1e-15);    // OpenFOAM SMALL
constexpr scalar kGreat = scalar(1e15);     // OpenFOAM GREAT
constexpr scalar kVSmall = scalar(1e-300);  // OpenFOAM VSMALL
constexpr scalar kVGreat = scalar(1e300);   // OpenFOAM VGREAT
constexpr scalar kPstd = scalar(1e5);       // standard pressure [Pa]

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar sqrS(scalar a) { return a * a; }

// A vector (or a row-major matrix) of one thread's work array: element i
// is p[i*s]. Threads interleave on the GPU (coalesced) and own contiguous
// blocks on the CPU.
struct SV {
    scalar* p;
    label s;
    VELA_HD scalar& operator[](int i) const { return p[static_cast<label>(i) * s]; }
};
struct IV {
    int* p;
    label s;
    VELA_HD int& operator[](int i) const { return p[static_cast<label>(i) * s]; }
};

// The mechanism as the kernels see it.
struct MechView {
    const ReactionData* R;
    int nR;
    const scalar* eff;
    const ThermoProperties* sp;
    int n;
    scalar RR;  // universal gas constant [J/(kmol K)]
};

VELA_HD inline scalar arrhenius(const ArrheniusCoeffs& k, scalar T) {
    scalar ak = k.A;
    if (absS(k.beta) > kVSmall) ak *= std::pow(T, k.beta);
    if (absS(k.Ta) > kVSmall) ak *= std::exp(-k.Ta / T);
    return ak;
}

VELA_HD inline scalar thirdBodyM(const MechView& m, int eff, SV c) {
    const scalar* e = m.eff + eff;
    scalar M = 0;
    for (int i = 0; i < m.n; ++i) M += e[i] * c[i];
    return M;
}

VELA_HD inline scalar troeF(const ReactionData& R, scalar T, scalar Pr) {
    const scalar logFcent = std::log10(
        maxS((1 - R.alpha) * std::exp(-T / R.Tsss) + R.alpha * std::exp(-T / R.Ts) + std::exp(-R.Tss / T), kSmall));
    const scalar c = scalar(-0.4) - scalar(0.67) * logFcent;
    const scalar d = scalar(0.14);
    const scalar n = scalar(0.75) - scalar(1.27) * logFcent;
    const scalar logPr = std::log10(maxS(Pr, kSmall));
    return std::pow(scalar(10), logFcent / (1 + sqrS((logPr + c) / (n - d * (logPr + c)))));
}

// OpenFOAM's SRIFallOffFunction (x: a, b, c, d, e).
VELA_HD inline scalar sriF(const ReactionData& R, scalar T, scalar Pr) {
    const scalar lp = std::log10(maxS(Pr, kSmall));
    const scalar X = 1 / (1 + lp * lp);
    return R.x[3] * std::pow(R.x[0] * std::exp(-R.x[1] / T) + std::exp(-T / R.x[2]), X) * std::pow(T, R.x[4]);
}

// The simple (concentration-independent) rates: Arrhenius, LandauTeller,
// Janev, powerSeries.
VELA_HD inline scalar simpleRate(int rate, const ArrheniusCoeffs& k, const scalar* x, scalar T) {
    switch (rate) {
        case ReactionData::LandauTeller: {
            scalar lta = k.A;
            if (absS(k.beta) > kVSmall) lta *= std::pow(T, k.beta);
            scalar e = 0;
            if (absS(k.Ta) > kVSmall) e -= k.Ta / T;
            if (absS(x[0]) > kVSmall) e += x[0] / std::cbrt(T);
            if (absS(x[1]) > kVSmall) e += x[1] / std::pow(T, scalar(2) / scalar(3));
            if (absS(e) > kVSmall) lta *= std::exp(e);
            return lta;
        }
        case ReactionData::Janev: {
            scalar lta = k.A;
            if (absS(k.beta) > kVSmall) lta *= std::pow(T, k.beta);
            scalar e = 0;
            if (absS(k.Ta) > kVSmall) e -= k.Ta / T;
            const scalar lnT = std::log(T);
            for (int n = 0; n < 9; ++n) e += x[n] * std::pow(lnT, scalar(n));
            return lta * std::exp(e);
        }
        case ReactionData::PowerSeries: {
            scalar lta = k.A;
            if (absS(k.beta) > kVSmall) lta *= std::pow(T, k.beta);
            scalar e = 0;
            for (int n = 0; n < 4; ++n) e += x[n] / std::pow(T, scalar(n + 1));
            return lta * std::exp(e);
        }
        default:
            return arrhenius(k, T);
    }
}

// Forward rate constant.
VELA_HD inline scalar rateKf(const MechView& m, const ReactionData& R, scalar T, SV c) {
    switch (R.rate) {
        case ReactionData::ThirdBody:
            return thirdBodyM(m, R.eff, c) * arrhenius(R.k, T);
        case ReactionData::Lindemann:
        case ReactionData::Troe:
        case ReactionData::SRI:
        case ReactionData::ChemActLindemann:
        case ReactionData::ChemActTroe:
        case ReactionData::ChemActSRI: {
            const scalar k0 = arrhenius(R.k0, T);
            const scalar kInf = arrhenius(R.k, T);
            const scalar Pr = k0 * thirdBodyM(m, R.eff, c) / kInf;
            const scalar F = R.rate == ReactionData::Troe || R.rate == ReactionData::ChemActTroe ? troeF(R, T, Pr)
                             : R.rate == ReactionData::SRI || R.rate == ReactionData::ChemActSRI ? sriF(R, T, Pr)
                                                                                                 : scalar(1);
            if (R.rate >= ReactionData::ChemActLindemann) return k0 * (1 / (1 + Pr)) * F;
            return kInf * (Pr / (1 + Pr)) * F;
        }
        case ReactionData::LangmuirHinshelwood: {
            // A0 e^(-Ta0/T) / (T (1 + K1 cCO + K2 cC3H6)^2 (1 + K3 cCO^2 cC3H6^2)
            // (1 + K4 cNO^0.7)), Ki = Ai e^(-Tai/T); v1912's evaluation order.
            const scalar cCO = c[R.lh[0]], cC3H6 = c[R.lh[1]], cNO = c[R.lh[2]];
            const scalar* A = R.x;
            const scalar* Ta = R.x + 4;
            const scalar num = R.k.A * std::exp(-R.k.Ta / T);
            const scalar s1 = 1 + A[0] * std::exp(-Ta[0] / T) * cCO + A[1] * std::exp(-Ta[1] / T) * cC3H6;
            const scalar f3 = 1 + A[2] * std::exp(-Ta[2] / T) * sqrS(cCO) * sqrS(cC3H6);
            const scalar f4 = 1 + A[3] * std::exp(-Ta[3] / T) * std::pow(cNO, scalar(0.7));
            return num / (T * sqrS(s1) * f3 * f4);
        }
        default:
            return simpleRate(R.rate, R.k, R.x, T);
    }
}

// Equilibrium constant in concentration units of the reaction thermo.
VELA_HD inline scalar reactionKc(const MechView& m, const ReactionData& R, scalar T) {
    const scalar* a = T < R.Tcommon ? R.lo : R.hi;
    const scalar Ha =
        ((((a[4] / scalar(5) * T + a[3] / scalar(4)) * T + a[2] / scalar(3)) * T + a[1] / scalar(2)) * T + a[0]) * T +
        a[5];
    const scalar S =
        (((a[4] / scalar(4) * T + a[3] / scalar(3)) * T + a[2] / scalar(2)) * T + a[1]) * T + a[0] * std::log(T) + a[6];
    const scalar G = Ha - T * S;
    const scalar arg = -R.Y * G / (m.RR * T);
    const scalar Kp = arg < 600 ? std::exp(arg) : kVGreat;
    const scalar nm = R.Y / R.W;
    if (absS(nm - kSmall) <= kVSmall) return Kp;
    return Kp * std::pow(kPstd / (m.RR * T), nm);
}

VELA_HD inline scalar rateKr(const MechView& m, const ReactionData& R, scalar kf, scalar T, SV c) {
    if (!R.reversible) return 0;
    if (R.nonEquilibrium && R.rate == ReactionData::ThirdBody) return thirdBodyM(m, R.effRev, c) * arrhenius(R.kRev, T);
    if (R.nonEquilibrium) return simpleRate(R.rate, R.kRev, R.xRev, T);
    return kf / maxS(reactionKc(m, R, T), scalar(1e-6));
}

// One side's rate coefficient: k times the product of the concentrations
// to their exponents, except for the reference specie (the lowest
// concentration), which keeps exponent - 1 so that the rate is p*c[ref].
VELA_HD inline scalar sideRate(const ReactionTerm* t, int n, scalar k, SV c, int& ref) {
    int sRef = 0;
    ref = t[0].index;
    scalar p = k;
    for (int s = 1; s < n; ++s) {
        const int si = t[s].index;
        if (c[si] < c[ref]) {
            p *= std::pow(maxS(c[ref], scalar(0)), t[sRef].exponent);
            ref = si;
            sRef = s;
        } else {
            p *= std::pow(maxS(c[si], scalar(0)), t[s].exponent);
        }
    }
    const scalar cr = maxS(c[ref], scalar(0));
    const scalar e = t[sRef].exponent;
    if (e < 1) {
        p = cr > kSmall ? p * std::pow(cr, e - 1) : scalar(0);
    } else {
        p *= std::pow(cr, e - 1);
    }
    return p;
}

// Net rate of one reaction (StandardChemistryModel::omega).
VELA_HD inline scalar reactionOmega(const MechView& m, const ReactionData& R, SV c, scalar T, scalar& pf, int& lRef,
                                    scalar& pr, int& rRef) {
    const scalar kf = rateKf(m, R, T, c);
    const scalar kr = rateKr(m, R, kf, T, c);
    pf = sideRate(R.lhs, R.nl, kf, c, lRef);
    pr = sideRate(R.rhs, R.nr, kr, c, rRef);
    return pf * maxS(c[lRef], scalar(0)) - pr * maxS(c[rRef], scalar(0));
}

// dcdt of the species (the first n entries; the others are zeroed up to nz).
VELA_HD inline void omegaAll(const MechView& m, SV c, scalar T, SV dcdt, int nz) {
    for (int i = 0; i < nz; ++i) dcdt[i] = 0;
    for (int r = 0; r < m.nR; ++r) {
        const ReactionData& R = m.R[r];
        scalar pf, pr;
        int lRef, rRef;
        const scalar w = reactionOmega(m, R, c, T, pf, lRef, pr, rRef);
        for (int s = 0; s < R.nl; ++s) dcdt[R.lhs[s].index] -= R.lhs[s].stoich * w;
        for (int s = 0; s < R.nr; ++s) dcdt[R.rhs[s].index] += R.rhs[s].stoich * w;
    }
}

// LU decomposition with implicit (row-scaled) partial pivoting, in place
// (Crout's method), and the substitutions.
VELA_HD inline void luDecompose(SV a, int m, IV piv, SV vv) {
    for (int i = 0; i < m; ++i) {
        scalar big = 0;
        for (int j = 0; j < m; ++j) {
            const scalar t = absS(a[i * m + j]);
            if (t > big) big = t;
        }
        vv[i] = big == 0 ? scalar(0) : scalar(1) / big;
    }
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < j; ++i) {
            scalar sum = a[i * m + j];
            for (int k = 0; k < i; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
        }
        int iMax = 0;
        scalar big = 0;
        for (int i = j; i < m; ++i) {
            scalar sum = a[i * m + j];
            for (int k = 0; k < j; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
            const scalar t = vv[i] * absS(sum);
            if (t >= big) {
                big = t;
                iMax = i;
            }
        }
        piv[j] = iMax;
        if (j != iMax) {
            for (int k = 0; k < m; ++k) {
                const scalar t = a[j * m + k];
                a[j * m + k] = a[iMax * m + k];
                a[iMax * m + k] = t;
            }
            vv[iMax] = vv[j];
        }
        if (a[j * m + j] == 0) a[j * m + j] = kSmall;
        if (j != m - 1) {
            const scalar r = scalar(1) / a[j * m + j];
            for (int i = j + 1; i < m; ++i) a[i * m + j] *= r;
        }
    }
}

VELA_HD inline void luBacksubstitute(SV a, int m, IV piv, SV b) {
    int ii = 0;
    for (int i = 0; i < m; ++i) {
        const int ip = piv[i];
        scalar sum = b[ip];
        b[ip] = b[i];
        if (ii != 0) {
            for (int j = ii - 1; j < i; ++j) sum -= a[i * m + j] * b[j];
        } else if (sum != 0) {
            ii = i + 1;
        }
        b[i] = sum;
    }
    for (int i = m - 1; i >= 0; --i) {
        scalar sum = b[i];
        for (int j = i + 1; j < m; ++j) sum -= a[i * m + j] * b[j];
        b[i] = sum / a[i * m + i];
    }
}

// The mixture of the species with mass weights w (specie operator+=,
// janaf += ; transport is not needed).
VELA_HD inline ThermoProperties massMixture(const ThermoProperties* sp, int n, SV w) {
    ThermoProperties m = sp[0];
    scalar Ym = w[0];
    for (int k = 1; k < n; ++k) {
        const ThermoProperties& s = sp[k];
        const scalar Yk = w[k];
        const scalar Y1 = Ym;
        const scalar sumY = Ym + Yk;
        if (absS(sumY) > kSmall) m.W = sumY / (Ym / m.W + Yk / s.W);
        Ym = sumY;
        if (absS(Ym) > kSmall) {
            const scalar a = Y1 / Ym, b = Yk / Ym;
            m.Tlow = m.Tlow > s.Tlow ? m.Tlow : s.Tlow;
            m.Thigh = m.Thigh < s.Thigh ? m.Thigh : s.Thigh;
            for (int j = 0; j < 7; ++j) {
                m.hi[j] = a * m.hi[j] + b * s.hi[j];
                m.lo[j] = a * m.lo[j] + b * s.lo[j];
            }
        }
    }
    return m;
}

// Temperature from the absolute enthalpy (Newton, tolerance 1e-4 T0).
VELA_HD inline scalar THa(const ThermoProperties& m, scalar ha, scalar T0) {
    scalar Test = T0, Tnew = T0;
    const scalar Ttol = T0 * scalar(1e-4);
    int iter = 0;
    do {
        Test = Tnew;
        Tnew = m.limit(Test - (m.janafHa(Test) - ha) / m.janafCp(Test));
        if (iter++ > 100) return Test;
    } while (absS(Tnew - Test) > Ttol);
    return Tnew;
}

// ------------------------------------------------------------ EulerImplicit

// Work: RR (n*n), w (n), vv (n); ints: piv (n).
VELA_HD inline label eulerImplicitWork(int n) { return static_cast<label>(n) * n + 2 * n; }

// One EulerImplicit step from c over min(deltaT, the stable step); returns
// the step taken and updates subDeltaT (the cell's chemical time step) and T.
VELA_HD inline scalar eulerImplicitStep(const MechView& m, SV c, scalar& T, scalar deltaT, scalar& subDeltaT,
                                        scalar cTauChem, bool eqRateLimiter, SV work, IV piv) {
    const int n = m.n;
    SV RR{work.p, work.s};
    SV w{work.p + static_cast<label>(n) * n * work.s, work.s};
    SV vv{w.p + static_cast<label>(n) * work.s, work.s};
    for (int i = 0; i < n * n; ++i) RR[i] = 0;
    for (int i = 0; i < n; ++i) c[i] = maxS(scalar(0), c[i]);
    scalar cTot = 0;
    for (int i = 0; i < n; ++i) cTot += c[i];
    for (int i = 0; i < n; ++i) w[i] = m.sp[i].W * c[i];
    const scalar ha = massMixture(m.sp, n, w).janafHa(T);
    const scalar deltaTEst = minS(deltaT, subDeltaT);
    for (int r = 0; r < m.nR; ++r) {
        const ReactionData& R = m.R[r];
        scalar pf, pr;
        int lRef, rRef;
        const scalar omegai = reactionOmega(m, R, c, T, pf, lRef, pr, rRef);
        scalar corr = 1;
        if (eqRateLimiter) corr = omegai < 0 ? scalar(1) / (1 + pr * deltaTEst) : scalar(1) / (1 + pf * deltaTEst);
        for (int s = 0; s < R.nl; ++s) {
            const int si = R.lhs[s].index;
            const scalar sl = R.lhs[s].stoich;
            RR[si * n + rRef] -= sl * pr * corr;
            RR[si * n + lRef] += sl * pf * corr;
        }
        for (int s = 0; s < R.nr; ++s) {
            const int si = R.rhs[s].index;
            const scalar sr = R.rhs[s].stoich;
            RR[si * n + lRef] -= sr * pf * corr;
            RR[si * n + rRef] += sr * pr * corr;
        }
    }
    scalar tMin = kGreat;
    for (int i = 0; i < n; ++i) {
        scalar d = 0;
        for (int j = 0; j < n; ++j) d -= RR[i * n + j] * c[j];
        if (d < -kSmall) {
            tMin = minS(tMin, -(c[i] + kSmall) / d);
        } else {
            d = maxS(d, kSmall);
            const scalar cm = maxS(cTot - c[i], scalar(1e-5));
            tMin = minS(tMin, cm / d);
        }
    }
    subDeltaT = cTauChem * tMin;
    deltaT = minS(deltaT, subDeltaT);
    for (int i = 0; i < n; ++i) {
        RR[i * n + i] += 1 / deltaT;
        c[i] = c[i] / deltaT;
    }
    luDecompose(RR, n, piv, vv);
    luBacksubstitute(RR, n, piv, c);
    for (int i = 0; i < n; ++i) c[i] = maxS(scalar(0), c[i]);
    for (int i = 0; i < n; ++i) w[i] = m.sp[i].W * c[i];
    T = THa(massMixture(m.sp, n, w), ha, T);
    return deltaT;
}

// ------------------------------------------------------------ ODE system

// The chemistry ODE system on y = (c, T, p), N = n + 2 equations
// (StandardChemistryModel derivatives / jacobian). Work: cc (n), dcdt2 (N).
struct ChemOde {
    MechView m;
    SV cc, dcdt2;

    VELA_HD int nEqns() const { return m.n + 2; }

    VELA_HD void derivatives(SV y, SV dcdt) const {
        const int n = m.n;
        const scalar T = y[n];
        for (int i = 0; i < n; ++i) cc[i] = maxS(y[i], scalar(0));
        omegaAll(m, cc, T, dcdt, n + 2);
        scalar rho = 0;
        for (int i = 0; i < n; ++i) rho += m.sp[i].W * cc[i];
        scalar cp = 0;
        for (int i = 0; i < n; ++i) cp += cc[i] * (m.sp[i].janafCp(T) * m.sp[i].W);
        cp /= rho;
        scalar dT = 0;
        for (int i = 0; i < n; ++i) dT += (m.sp[i].janafHa(T) * m.sp[i].W) * dcdt[i];
        dT /= rho * cp;
        dcdt[n] = -dT;
        dcdt[n + 1] = 0;
    }

    // dfdc: N*N row-major; dcdt: the species rates (OpenFOAM passes them
    // where a solver expects df/dx).
    VELA_HD void jacobian(SV y, SV dcdt, SV dfdc) const {
        const int n = m.n, N = n + 2;
        const scalar T = y[n];
        for (int i = 0; i < n; ++i) cc[i] = maxS(y[i], scalar(0));
        for (int i = 0; i < N * N; ++i) dfdc[i] = 0;
        omegaAll(m, cc, T, dcdt, N);
        for (int r = 0; r < m.nR; ++r) {
            const ReactionData& R = m.R[r];
            const scalar kf0 = rateKf(m, R, T, cc);
            const scalar kr0 = rateKr(m, R, kf0, T, cc);
            for (int j = 0; j < R.nl; ++j) {
                const int sj = R.lhs[j].index;
                scalar kf = kf0;
                for (int i = 0; i < R.nl; ++i) {
                    const int si = R.lhs[i].index;
                    const scalar el = R.lhs[i].exponent;
                    if (i == j) {
                        if (el < 1) {
                            if (cc[si] > kSmall)
                                kf *= el * std::pow(cc[si], el - 1);
                            else
                                kf = 0;
                        } else {
                            kf *= el * std::pow(cc[si], el - 1);
                        }
                    } else {
                        kf *= std::pow(cc[si], el);
                    }
                }
                for (int i = 0; i < R.nl; ++i) dfdc[R.lhs[i].index * N + sj] -= R.lhs[i].stoich * kf;
                for (int i = 0; i < R.nr; ++i) dfdc[R.rhs[i].index * N + sj] += R.rhs[i].stoich * kf;
            }
            for (int j = 0; j < R.nr; ++j) {
                const int sj = R.rhs[j].index;
                scalar kr = kr0;
                for (int i = 0; i < R.nr; ++i) {
                    const int si = R.rhs[i].index;
                    const scalar er = R.rhs[i].exponent;
                    if (i == j) {
                        if (er < 1) {
                            if (cc[si] > kSmall)
                                kr *= er * std::pow(cc[si], er - 1);
                            else
                                kr = 0;
                        } else {
                            kr *= er * std::pow(cc[si], er - 1);
                        }
                    } else {
                        kr *= std::pow(cc[si], er);
                    }
                }
                for (int i = 0; i < R.nl; ++i) dfdc[R.lhs[i].index * N + sj] += R.lhs[i].stoich * kr;
                for (int i = 0; i < R.nr; ++i) dfdc[R.rhs[i].index * N + sj] -= R.rhs[i].stoich * kr;
            }
        }
        // dc/dT by central differences.
        const scalar delta = scalar(1e-3);
        omegaAll(m, cc, T + delta, dcdt2, n);
        for (int i = 0; i < n; ++i) dfdc[i * N + n] = dcdt2[i];
        omegaAll(m, cc, T - delta, dcdt2, n);
        for (int i = 0; i < n; ++i) dfdc[i * N + n] = scalar(0.5) * (dfdc[i * N + n] - dcdt2[i]) / delta;
        dfdc[n * N + n] = 0;
        dfdc[(n + 1) * N + n] = 0;
    }
};

VELA_HD inline label chemOdeWork(int n) { return static_cast<label>(n) + (n + 2); }

struct OdeParams {
    int solver;  // 0 seulex, 1 Rosenbrock34
    scalar absTol, relTol;
    int maxSteps;
    scalar safeScale, alphaInc, alphaDec, minScale, maxScale;
};

struct StepState {
    bool forward;
    scalar dxTry, dxDid;
    bool first, last, reject, prevReject;
};

VELA_HD inline scalar normalizeError(const OdeParams& P, SV y0, SV y, SV err, int N) {
    scalar maxErr = 0;
    for (int i = 0; i < N; ++i) {
        const scalar tol = P.absTol + P.relTol * maxS(absS(y0[i]), absS(y[i]));
        maxErr = maxS(maxErr, absS(err[i]) / tol);
    }
    return maxErr;
}

// ------------------------------------------------------------ Rosenbrock34

// Work (N = n + 2): k1..k4, err, dydx, dfdx, dydx0, yTemp, vv (10 N),
// dfdy, a (2 N*N); ints: piv (N).
VELA_HD inline label rosenbrock34Work(int N) { return 10 * static_cast<label>(N) + 2 * static_cast<label>(N) * N; }

template <class Ode>
struct Rosenbrock34 {
    const Ode& ode;
    const OdeParams& P;
    SV k1, k2, k3, k4, err, dydx, dfdx, dydx0, yTemp, vv, dfdy, a;
    IV piv;

    // One step from y0 over dx into y; returns the normalised error.
    VELA_HD scalar step(SV y0, SV dydx0v, scalar dx, SV y) const {
        constexpr scalar a21 = 2, a31 = scalar(48.0 / 25.0), a32 = scalar(6.0 / 25.0), c21 = -8,
                         c31 = scalar(372.0 / 25.0), c32 = scalar(12.0 / 5.0), c41 = scalar(-112.0 / 125.0),
                         c42 = scalar(-54.0 / 125.0), c43 = scalar(-2.0 / 5.0), b1 = scalar(19.0 / 9.0),
                         b2 = scalar(1.0 / 2.0), b3 = scalar(25.0 / 108.0), b4 = scalar(125.0 / 108.0),
                         e1 = scalar(34.0 / 108.0), e2 = scalar(7.0 / 36.0), e4 = scalar(125.0 / 108.0),
                         gamma = scalar(1.0 / 2.0), d1 = scalar(1.0 / 2.0), d2 = scalar(-3.0 / 2.0),
                         d3 = scalar(605.0 / 250.0), d4 = scalar(29.0 / 250.0);
        const int N = ode.nEqns();
        ode.jacobian(y0, dfdx, dfdy);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) a[i * N + j] = -dfdy[i * N + j];
            a[i * N + i] += 1 / (gamma * dx);
        }
        luDecompose(a, N, piv, vv);
        for (int i = 0; i < N; ++i) k1[i] = dydx0v[i] + dx * d1 * dfdx[i];
        luBacksubstitute(a, N, piv, k1);
        for (int i = 0; i < N; ++i) y[i] = y0[i] + a21 * k1[i];
        ode.derivatives(y, dydx);
        for (int i = 0; i < N; ++i) k2[i] = dydx[i] + dx * d2 * dfdx[i] + c21 * k1[i] / dx;
        luBacksubstitute(a, N, piv, k2);
        for (int i = 0; i < N; ++i) y[i] = y0[i] + a31 * k1[i] + a32 * k2[i];
        ode.derivatives(y, dydx);
        for (int i = 0; i < N; ++i) k3[i] = dydx[i] + dx * d3 * dfdx[i] + (c31 * k1[i] + c32 * k2[i]) / dx;
        luBacksubstitute(a, N, piv, k3);
        for (int i = 0; i < N; ++i)
            k4[i] = dydx[i] + dx * d4 * dfdx[i] + (c41 * k1[i] + c42 * k2[i] + c43 * k3[i]) / dx;
        luBacksubstitute(a, N, piv, k4);
        for (int i = 0; i < N; ++i) {
            y[i] = y0[i] + b1 * k1[i] + b2 * k2[i] + b3 * k3[i] + b4 * k4[i];
            err[i] = e1 * k1[i] + e2 * k2[i] + e4 * k4[i];
        }
        return normalizeError(P, y0, y, err, N);
    }

    // adaptiveSolver::solve
    VELA_HD bool solve(scalar& x, SV y, StepState& st) const {
        const int N = ode.nEqns();
        const scalar x0 = x;
        scalar dx = st.dxTry;
        scalar e = 0;
        ode.derivatives(y, dydx0);
        do {
            e = step(y, dydx0, dx, yTemp);
            if (e > 1) {
                const scalar scale = maxS(P.safeScale * std::pow(e, -P.alphaDec), P.minScale);
                dx *= scale;
                if (dx < kVSmall) return false;
            }
        } while (e > 1);
        x += dx;
        for (int i = 0; i < N; ++i) y[i] = yTemp[i];
        if (e > std::pow(P.maxScale / P.safeScale, -1 / P.alphaInc)) {
            st.dxTry = minS(maxS(P.safeScale * std::pow(e, -P.alphaInc), P.minScale), P.maxScale) * dx;
        } else {
            st.dxTry = P.safeScale * P.maxScale * dx;
        }
        st.dxDid = x - x0;
        return true;
    }
};

// ------------------------------------------------------------ seulex

constexpr int kSeulexKMax = 12;
constexpr int kSeulexIMax = kSeulexKMax + 1;

// Work (N = n + 2): dfdx, y0, ySeq, scale, dy, yTemp, dydx, vv (8 N),
// table (12 N), dfdy, a (2 N*N); ints: piv (N).
VELA_HD inline label seulexWork(int N) {
    return (8 + kSeulexKMax) * static_cast<label>(N) + 2 * static_cast<label>(N) * N;
}

template <class Ode>
struct Seulex {
    const Ode& ode;
    const OdeParams& P;
    SV dfdx, y0, ySeq, scale, dy, yTemp, dydx, vv, table, dfdy, a;
    IV piv;
    int nSeq[kSeulexIMax] = {};
    scalar cpu[kSeulexIMax] = {};
    scalar dxOpt[kSeulexIMax] = {};
    scalar temp[kSeulexIMax] = {};
    scalar jacRedo = 0, theta = 0;
    int kTarg = 0;

    VELA_HD void init() {
        jacRedo = minS(scalar(1e-4), P.relTol);
        theta = 2 * jacRedo;
        kTarg = 0;
        const scalar cpuFunc = 1, cpuJac = 5, cpuLU = 1, cpuSolve = 1;
        nSeq[0] = 2;
        nSeq[1] = 3;
        for (int i = 2; i < kSeulexIMax; ++i) nSeq[i] = 2 * nSeq[i - 2];
        cpu[0] = cpuJac + cpuLU + nSeq[0] * (cpuFunc + cpuSolve);
        for (int k = 0; k < kSeulexKMax; ++k) cpu[k + 1] = cpu[k] + (nSeq[k + 1] - 1) * (cpuFunc + cpuSolve) + cpuLU;
    }
    VELA_HD scalar coeff(int k, int l) const {
        const scalar ratio = scalar(nSeq[k]) / nSeq[l];
        return 1 / (ratio - 1);
    }
    VELA_HD scalar& tab(int k, int i) const { return table[k * ode.nEqns() + i]; }

    VELA_HD bool seul(SV yStart, scalar dxTot, int k, SV y) {
        const int N = ode.nEqns();
        const int nSteps = nSeq[k];
        const scalar dx = dxTot / nSteps;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) a[i * N + j] = -dfdy[i * N + j];
            a[i * N + i] += 1 / dx;
        }
        luDecompose(a, N, piv, vv);
        ode.derivatives(yStart, dy);
        luBacksubstitute(a, N, piv, dy);
        for (int i = 0; i < N; ++i) yTemp[i] = yStart[i];
        for (int nn = 1; nn < nSteps; ++nn) {
            for (int i = 0; i < N; ++i) yTemp[i] += dy[i];
            if (nn == 1 && k <= 1) {
                scalar dy1 = 0;
                for (int i = 0; i < N; ++i) dy1 += sqrS(dy[i] / scale[i]);
                dy1 = std::sqrt(dy1);
                ode.derivatives(yTemp, dydx);
                for (int i = 0; i < N; ++i) dy[i] = dydx[i] - dy[i] / dx;
                luBacksubstitute(a, N, piv, dy);
                const scalar denom = minS(1, dy1 + kSmall);
                scalar dy2 = 0;
                for (int i = 0; i < N; ++i) {
                    if (absS(dy[i]) > scale[i] * denom) {
                        theta = 1;
                        return false;
                    }
                    dy2 += sqrS(dy[i] / scale[i]);
                }
                dy2 = std::sqrt(dy2);
                theta = dy2 / denom;
                if (theta > 1) return false;
            }
            ode.derivatives(yTemp, dy);
            luBacksubstitute(a, N, piv, dy);
        }
        for (int i = 0; i < N; ++i) y[i] = yTemp[i] + dy[i];
        return true;
    }

    VELA_HD void extrapolate(int k, SV y) const {
        const int N = ode.nEqns();
        for (int j = k - 1; j > 0; --j)
            for (int i = 0; i < N; ++i) tab(j - 1, i) = tab(j, i) + coeff(k, j) * (tab(j, i) - tab(j - 1, i));
        for (int i = 0; i < N; ++i) y[i] = tab(0, i) + coeff(k, 0) * (tab(0, i) - y[i]);
    }

    VELA_HD bool solve(scalar& x, SV y, StepState& st) {
        constexpr scalar f1 = scalar(0.6), f2 = scalar(0.93), f3 = scalar(0.1), f4 = 4, f5 = scalar(0.5),
                         kF1 = scalar(0.7), kF2 = scalar(0.9);
        const int N = ode.nEqns();
        temp[0] = kGreat;
        scalar dx = st.dxTry;
        for (int i = 0; i < N; ++i) y0[i] = y[i];
        dxOpt[0] = absS(scalar(0.1) * dx);
        if (st.first || st.prevReject) theta = 2 * jacRedo;
        if (st.first) {
            const scalar logTol = -std::log10(P.relTol + P.absTol) * scalar(0.6) + scalar(0.5);
            const int lt = static_cast<int>(logTol);
            kTarg = lt < kSeulexKMax - 1 ? lt : kSeulexKMax - 1;
            if (kTarg < 1) kTarg = 1;
        }
        for (int i = 0; i < N; ++i) scale[i] = P.absTol + P.relTol * absS(y[i]);
        bool jacUpdated = false;
        if (theta > jacRedo) {
            ode.jacobian(y, dfdx, dfdy);
            jacUpdated = true;
        }
        int k = 0;
        scalar dxNew = absS(dx);
        bool firstk = true;
        while (firstk || st.reject) {
            dx = st.forward ? dxNew : -dxNew;
            firstk = false;
            st.reject = false;
            scalar errOld = 0;
            for (k = 0; k <= kTarg + 1; ++k) {
                if (!seul(y0, dx, k, ySeq)) {
                    st.reject = true;
                    dxNew = absS(dx) * f5;
                    break;
                }
                if (k == 0) {
                    for (int i = 0; i < N; ++i) y[i] = ySeq[i];
                } else {
                    for (int i = 0; i < N; ++i) tab(k - 1, i) = ySeq[i];
                }
                if (k != 0) {
                    extrapolate(k, y);
                    scalar err = 0;
                    for (int i = 0; i < N; ++i) {
                        scale[i] = P.absTol + P.relTol * absS(y0[i]);
                        err += sqrS((y[i] - tab(0, i)) / scale[i]);
                    }
                    err = std::sqrt(err / N);
                    if (err > 1 / kSmall || (k > 1 && err >= errOld)) {
                        st.reject = true;
                        dxNew = absS(dx) * f5;
                        break;
                    }
                    errOld = minS(4 * err, 1);
                    const scalar expo = scalar(1) / (k + 1);
                    const scalar facmin = std::pow(f3, expo);
                    scalar fac;
                    if (err == 0) {
                        fac = 1 / facmin;
                    } else {
                        fac = f2 / std::pow(err / f1, expo);
                        fac = maxS(facmin / f4, minS(1 / facmin, fac));
                    }
                    dxOpt[k] = absS(dx * fac);
                    temp[k] = cpu[k] / dxOpt[k];
                    if ((st.first || st.last) && err <= 1) break;
                    if (k == kTarg - 1 && !st.prevReject && !st.first && !st.last) {
                        if (err <= 1) {
                            break;
                        } else if (err > nSeq[kTarg] * nSeq[kTarg + 1] * 4) {
                            st.reject = true;
                            kTarg = k;
                            if (kTarg > 1 && temp[k - 1] < kF1 * temp[k]) kTarg--;
                            dxNew = dxOpt[kTarg];
                            break;
                        }
                    }
                    if (k == kTarg) {
                        if (err <= 1) {
                            break;
                        } else if (err > nSeq[k + 1] * 2) {
                            st.reject = true;
                            if (kTarg > 1 && temp[k - 1] < kF1 * temp[k]) kTarg--;
                            dxNew = dxOpt[kTarg];
                            break;
                        }
                    }
                    if (k == kTarg + 1) {
                        if (err > 1) {
                            st.reject = true;
                            if (kTarg > 1 && temp[kTarg - 1] < kF1 * temp[kTarg]) kTarg--;
                            dxNew = dxOpt[kTarg];
                        }
                        break;
                    }
                }
            }
            if (st.reject) {
                st.prevReject = true;
                if (!jacUpdated) {
                    theta = 2 * jacRedo;
                    if (theta > jacRedo && !jacUpdated) {
                        ode.jacobian(y, dfdx, dfdy);
                        jacUpdated = true;
                    }
                }
            }
        }
        st.dxDid = dx;
        x += dx;
        int kopt;
        if (k == 1) {
            kopt = 2;
        } else if (k <= kTarg) {
            kopt = k;
            if (temp[k - 1] < kF1 * temp[k]) {
                kopt = k - 1;
            } else if (temp[k] < kF2 * temp[k - 1]) {
                kopt = k + 1 < kSeulexKMax - 1 ? k + 1 : kSeulexKMax - 1;
            }
        } else {
            kopt = k - 1;
            if (k > 2 && temp[k - 2] < kF1 * temp[k - 1]) kopt = k - 2;
            if (temp[k] < kF2 * temp[kopt]) kopt = k < kSeulexKMax - 1 ? k : kSeulexKMax - 1;
        }
        if (st.prevReject) {
            kTarg = kopt < k ? kopt : k;
            dxNew = minS(absS(dx), dxOpt[kTarg]);
            st.prevReject = false;
        } else {
            if (kopt <= k) {
                dxNew = dxOpt[kopt];
            } else {
                if (k < kTarg && temp[k] < kF2 * temp[k - 1]) {
                    dxNew = dxOpt[k] * cpu[kopt + 1] / cpu[k];
                } else {
                    dxNew = dxOpt[k] * cpu[kopt] / cpu[k];
                }
            }
            kTarg = kopt;
        }
        st.dxTry = st.forward ? dxNew : -dxNew;
        return true;
    }
};

// ODESolver::solve(xStart, xEnd, y, dxTry); false after maxSteps.
template <class Solver>
VELA_HD bool odeIntegrate(Solver& solver, int maxSteps, scalar xStart, scalar xEnd, SV y, scalar& dxTry) {
    StepState st{dxTry > 0, dxTry, 0, true, false, false, false};
    scalar x = xStart;
    for (int nStep = 0; nStep < maxSteps; ++nStep) {
        const scalar dxTry0 = st.dxTry;
        st.reject = false;
        if ((x + st.dxTry - xEnd) * (x + st.dxTry - xStart) > 0) {
            st.last = true;
            st.dxTry = xEnd - x;
        }
        if (!solver.solve(x, y, st)) return false;
        if ((x - xEnd) * (xEnd - xStart) >= 0) {
            if (nStep > 0 && st.last) st.dxTry = dxTry0;
            dxTry = st.dxTry;
            return true;
        }
        st.first = false;
        if (st.reject) st.prevReject = true;
    }
    return false;
}

}  // namespace

// ============================================================== Chemistry

namespace {

// Scalars and ints of one cell's work arrays.
void workSizes(const ChemistrySettings& s, int n, label& nScalar, label& nInt) {
    const int N = n + 2;
    if (s.solver == "EulerImplicit") {
        nScalar = 2 * static_cast<label>(n) + eulerImplicitWork(n);  // c, c0, work
        nInt = n;
    } else {
        nScalar = 2 * static_cast<label>(N) + chemOdeWork(n);  // y, c0, ChemOde
        nScalar += s.odeSolver == "seulex" ? seulexWork(N) : rosenbrock34Work(N);
        nInt = N;
    }
}

// Device lambdas cannot live in a constructor (nvcc), hence this helper.
void fillArray(Array<scalar>& a, scalar v) {
    scalar* d = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label i) { d[i] = v; });
}

}  // namespace

Chemistry::~Chemistry() = default;

Chemistry::Chemistry(const fv::FvContext& ctx, const FluidThermo& thermo, const ChemistrySettings& settings)
    : thermo_(thermo), settings_(settings) {
    const ThermoSettings& ts = thermo.settings();
    if (ts.mixture != "reactingMixture")
        io::refuse("thermophysicalProperties", ts.file + ": chemistry needs mixture reactingMixture");
    nSpecie_ = static_cast<int>(ts.species.size());
    for (const ThermoProperties& p : ts.speciesProps)
        if (p.capacity != ThermoProperties::janaf)
            io::refuse("thermophysicalProperties", ts.file + ": chemistry needs janaf thermo");
    const Mechanism mech = readReactions(ts.reactions, ts.species, ts.speciesProps);
    for (const ReactionData& r : mech.reactions)
        if (r.rate == ReactionData::Infinite)
            io::refuse("reactions", ts.file +
                                        ": an irreversibleinfiniteReaction in a chemistry model (it is for "
                                        "singleStepReactingMixture's combustion models)");
    reactions_.assign(mech.reactions);
    hostReactions_ = mech.reactions;
    for (const ThermoProperties& p : ts.speciesProps) W_.push_back(p.W);
    if (!mech.efficiencies.empty()) efficiencies_.assign(mech.efficiencies);
    nCells_ = ctx.nCells();
    deltaTChem_ = Array<scalar>(nCells_);
    fillArray(deltaTChem_, settings.deltaTChemIni);
    RR_ = Array<scalar>(static_cast<label>(nSpecie_) * nCells_);
    fillArray(RR_, scalar(0));
    std::vector<scalar> hc;
    for (const ThermoProperties& p : ts.speciesProps) hc.push_back(p.janafHc());
    Hc_.assign(hc);
    failed_ = Array<int>(1);
    if (settings.tdac) {
        tabulationResults_.assign(static_cast<std::size_t>(nCells_), 0);
        hostEfficiencies_ = mech.efficiencies;
        hostSpecies_ = ts.speciesProps;
        if (settings.reduction) {
            // v1912 DAC: the initial set in specie order.
            for (int i = 0; i < nSpecie_; ++i)
                if (std::find(settings.initialSet.begin(), settings.initialSet.end(), ts.species[i]) !=
                    settings.initialSet.end())
                    initialSet_.push_back(i);
            if (initialSet_.size() != settings.initialSet.size())
                throw std::runtime_error("chemistryProperties: " +
                                         std::to_string(settings.initialSet.size() - initialSet_.size()) +
                                         " species in the initial set are not in the mechanism");
            active_.assign(static_cast<std::size_t>(nSpecie_), 0);
        }
    }
}

void Chemistry::setReactionRatesFromFuel(const std::vector<const scalar*>& Rijk, const std::vector<label>& fuel) {
    const label nc = nCells_;
    scalar* RR = RR_.data();
    for (const ReactionData& r : hostReactions_) {
        for (int l = 0; l < r.nl; ++l) {
            scalar* o = RR + static_cast<std::size_t>(r.lhs[l].index) * nc;
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
        }
        for (int l = 0; l < r.nr; ++l) {
            scalar* o = RR + static_cast<std::size_t>(r.rhs[l].index) * nc;
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
        }
    }
    for (std::size_t k = 0; k < hostReactions_.size(); ++k) {
        const ReactionData& r = hostReactions_[k];
        const label fi = fuel[k];
        scalar fuelStoic = 1;
        for (int l = 0; l < r.nl; ++l)
            if (r.lhs[l].index == fi) {
                fuelStoic = r.lhs[l].stoich;
                break;
            }
        const scalar MwFuel = W_[static_cast<std::size_t>(fi)];
        const scalar* R = Rijk[k];
        for (int side = 0; side < 2; ++side) {
            const int n = side == 0 ? r.nl : r.nr;
            for (int l = 0; l < n; ++l) {
                const ReactionTerm& t = side == 0 ? r.lhs[l] : r.rhs[l];
                scalar* o = RR + static_cast<std::size_t>(t.index) * nc;
                const scalar st = t.stoich, w = W_[static_cast<std::size_t>(t.index)];
                const scalar sgn = side == 0 ? scalar(-1) : scalar(1);
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] += (sgn * R[c]) * st * w / fuelStoic / MwFuel; });
            }
        }
    }
}

void Chemistry::solve(scalar deltaT) { solveImpl(deltaT, nullptr); }

void Chemistry::solve(const scalar* deltaTCells) { solveImpl(0, deltaTCells); }

scalar Chemistry::deltaTMin() const {
    scalar m = scalar(1e300);
    if (!settings_.on || dtMin_.size() == 0) return m;
    for (scalar v : dtMin_.toHost()) m = v < m ? v : m;
    return m;
}

scalar Chemistry::deltaTChem(label cell) const { return deltaTChem_.toHost()[static_cast<std::size_t>(cell)]; }

void Chemistry::solveImpl(scalar deltaTUniform, const scalar* deltaTCells) {
    if (!settings_.on) return;
    if (settings_.tdac) {
        solveTdac(deltaTUniform, deltaTCells);
        return;
    }
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant())};
    const scalar* const* Y = mv.Yc;
    const scalar* Tc = thermo_.T().internal().data();
    const scalar* pc = thermo_.p().internal().data();
    // thermo.rho(): psi p (hePsiThermo) or the stored density (heRhoThermo).
    const scalar* psi = thermo_.psi().internal().data();
    const scalar* rhoT = thermo_.rhoField() ? thermo_.rhoField()->internal().data() : nullptr;
    scalar* dtChem = deltaTChem_.data();
    if (dtMin_.size() != nCells_) dtMin_ = Array<scalar>(nCells_);
    scalar* dtMinC = dtMin_.data();
    scalar* RR = RR_.data();
    const label nc = nCells_;
    const ChemistrySettings& s = settings_;
    const scalar Treact = s.Treact, dtMax = s.deltaTChemMax, cTau = s.cTauChem;
    const bool limiter = s.eqRateLimiter;
    const bool euler = s.solver == "EulerImplicit";
    const OdeParams P{s.odeSolver == "seulex" ? 0 : 1,
                      s.absTol,
                      s.relTol,
                      s.maxSteps,
                      s.safeScale,
                      s.alphaInc,
                      s.alphaDec,
                      s.minScale,
                      s.maxScale};

    // Work arrays for a chunk of cells: at most 256 MB, or on a GPU an
    // eighth of its memory up to 4 GB. A large mechanism needs tens of kB
    // per cell (GRI-Mech: 56 kB), and every chunk is one launch with a
    // thread per cell, so 256 MB (under 5000 cells) would leave most of a
    // large GPU idle.
    label nScalar = 0, nInt = 0;
    workSizes(s, n, nScalar, nInt);
    const std::size_t budgetBytes =
        std::max(std::size_t(256) << 20, std::min(mem::deviceMemoryBytes() / 8, std::size_t(4) << 30));
    const label budget = static_cast<label>(budgetBytes / (sizeof(scalar) * std::size_t(nScalar)));
    const label chunk = std::max<label>(1, std::min<label>(nc, budget));
    if (work_.size() != chunk * nScalar) work_ = Array<scalar>(chunk * nScalar);
    if (iwork_.size() != chunk * nInt) iwork_ = Array<int>(chunk * nInt);
    scalar* work = work_.data();
    int* iwork = iwork_.data();
    int* failed = failed_.data();
    parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });

    for (label base = 0; base < nc; base += chunk) {
        const label count = std::min<label>(chunk, nc - base);
        parallel_for(
            count, VELA_LAMBDA(label t) {
                const label cell = base + t;
                const scalar deltaT = deltaTCells ? deltaTCells[cell] : deltaTUniform;
#if defined(VELA_ENABLE_CUDA)
                const label stride = chunk;
                scalar* w0 = work + t;
                int* i0 = iwork + t;
#else
                const label stride = 1;
                scalar* w0 = work + t * nScalar;
                int* i0 = iwork + t * nInt;
#endif
                auto vec = [&](label& off, label len) {
                    SV v{w0 + off * stride, stride};
                    off += len;
                    return v;
                };
                scalar Ti = Tc[cell];
                if (!(Ti > Treact)) {
                    for (int i = 0; i < n; ++i) RR[static_cast<std::size_t>(i) * nc + cell] = 0;
                    dtMinC[cell] = scalar(1e300);  // GREAT: no step limit from this cell
                    return;
                }
                const scalar rhoi = rhoT ? rhoT[cell] : psi[cell] * pc[cell];
                const int N = n + 2;
                label off = 0;
                SV c = vec(off, euler ? n : N);
                SV c0 = vec(off, euler ? n : N);
                IV piv{i0, stride};
                for (int i = 0; i < n; ++i) {
                    c[i] = rhoi * Y[i][cell] / m.sp[i].W;
                    c0[i] = c[i];
                }
                scalar sub = dtChem[cell];
                if (euler) {
                    SV ew = vec(off, eulerImplicitWork(n));
                    scalar timeLeft = deltaT;
                    while (timeLeft > kSmall) {
                        const scalar dt = eulerImplicitStep(m, c, Ti, timeLeft, sub, cTau, limiter, ew, piv);
                        timeLeft -= dt;
                    }
                } else {
                    ChemOde ode{m, vec(off, n), vec(off, N)};
                    c[n] = Ti;
                    c[n + 1] = pc[cell];
                    bool ok;
                    if (P.solver == 0) {
                        Seulex<ChemOde> so{ode,
                                  P,
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, N),
                                  vec(off, static_cast<label>(kSeulexKMax) * N),
                                  vec(off, static_cast<label>(N) * N),
                                  vec(off, static_cast<label>(N) * N),
                                  piv};
                        so.init();
                        ok = odeIntegrate(so, P.maxSteps, 0, deltaT, c, sub);
                    } else {
                        Rosenbrock34<ChemOde> ro{ode,
                                        P,
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, N),
                                        vec(off, static_cast<label>(N) * N),
                                        vec(off, static_cast<label>(N) * N),
                                        piv};
                        ok = odeIntegrate(ro, P.maxSteps, 0, deltaT, c, sub);
                    }
                    if (!ok) failed[0] = 1;
                    for (int i = 0; i < n; ++i) c[i] = maxS(scalar(0), c[i]);
                }
                dtMinC[cell] = sub;  // before the deltaTChemMax clamp (v1912 deltaTMin)
                dtChem[cell] = minS(sub, dtMax);
                for (int i = 0; i < n; ++i)
                    RR[static_cast<std::size_t>(i) * nc + cell] = (c[i] - c0[i]) * m.sp[i].W / deltaT;
            });
    }
    if (!euler && failed_.toHost()[0])
        throw std::runtime_error("chemistry: the ODE solver " + s.odeSolver +
                                 " did not reach the end of the time "
                                 "step within maxSteps " +
                                 std::to_string(s.maxSteps) + " steps in some cell");
}

// ------------------------------------------------------------------ TDAC
// v1912 TDACChemistryModel: each cell on the host, in cell order. With DAC
// reduction the ODE system holds the species of the cell's simplified
// mechanism (in specie order); the others keep their concentrations (third
// bodies) and the reactions with an inactive specie are skipped.

namespace {

struct TdacMaps {
    bool reduced = false;
    int ns = 0;                    // species in the ODE system
    std::vector<char> disabled;    // per reaction
    std::vector<int> s2c, c2s;     // simplified <-> complete indices
    std::vector<scalar> completeC; // the complete concentrations
};

// The derivative factor of one reaction side with respect to its specie j
// (StandardChemistryModel::jacobian).
VELA_HD inline scalar sideDerivative(const ReactionTerm* t, int nt, scalar k, int j, SV cc) {
    for (int i = 0; i < nt; ++i) {
        const int si = t[i].index;
        const scalar e = t[i].exponent;
        if (i == j) {
            if (e < 1) {
                if (cc[si] > kSmall)
                    k *= e * std::pow(cc[si], e - 1);
                else
                    k = 0;
            } else {
                k *= e * std::pow(cc[si], e - 1);
            }
        } else {
            k *= std::pow(cc[si], e);
        }
    }
    return k;
}

// TDACChemistryModel::derivatives and jacobian (the maps as raw pointers so
// that the ODE solvers' host-device code can call them).
struct TdacOde {
    MechView m;  // the complete mechanism
    int ns;      // species in the ODE system
    bool reduced;
    const char* disabled;      // per reaction
    const int* s2c;            // simplified -> complete
    const int* c2s;            // complete -> simplified
    const scalar* completeC;   // the complete concentrations
    SV cc, dcdt2;              // complete-size work

    VELA_HD int nEqns() const { return ns + 2; }
    VELA_HD int index(int si) const { return reduced ? c2s[si] : si; }
    VELA_HD void fill(SV y) const {
        if (reduced) {
            for (int i = 0; i < m.n; ++i) cc[i] = completeC[i];
            for (int i = 0; i < ns; ++i) cc[s2c[i]] = maxS(y[i], scalar(0));
        } else {
            for (int i = 0; i < m.n; ++i) cc[i] = maxS(y[i], scalar(0));
        }
    }
    VELA_HD void omega(scalar T, SV dcdt, int nz) const {
        for (int i = 0; i < nz; ++i) dcdt[i] = 0;
        for (int r = 0; r < m.nR; ++r) {
            if (disabled[r]) continue;
            const ReactionData& R = m.R[r];
            scalar pf, pr;
            int lRef, rRef;
            const scalar w = reactionOmega(m, R, cc, T, pf, lRef, pr, rRef);
            for (int s = 0; s < R.nl; ++s) dcdt[index(R.lhs[s].index)] -= R.lhs[s].stoich * w;
            for (int s = 0; s < R.nr; ++s) dcdt[index(R.rhs[s].index)] += R.rhs[s].stoich * w;
        }
    }
    VELA_HD void derivatives(SV y, SV dcdt) const {
        const scalar T = y[ns];
        fill(y);
        omega(T, dcdt, ns + 2);
        // rho and cp of the complete set, dT of the simplified one
        scalar rho = 0;
        for (int i = 0; i < m.n; ++i) rho += m.sp[i].W * cc[i];
        scalar cp = 0;
        for (int i = 0; i < m.n; ++i) cp += cc[i] * (m.sp[i].janafCp(T) * m.sp[i].W);
        cp /= rho;
        scalar dT = 0;
        for (int i = 0; i < ns; ++i) {
            const int si = reduced ? s2c[i] : i;
            dT += (m.sp[si].janafHa(T) * m.sp[si].W) * dcdt[i];
        }
        dT /= rho * cp;
        dcdt[ns] = -dT;
        dcdt[ns + 1] = 0;
    }
    VELA_HD void jacobian(SV y, SV dcdt, SV dfdc) const {
        const int n = ns, N = n + 2;
        const scalar T = y[n];
        fill(y);
        for (int i = 0; i < N * N; ++i) dfdc[i] = 0;
        for (int r = 0; r < m.nR; ++r) {
            if (disabled[r]) continue;
            const ReactionData& R = m.R[r];
            const scalar kf0 = rateKf(m, R, T, cc);
            const scalar kr0 = rateKr(m, R, kf0, T, cc);
            for (int j = 0; j < R.nl; ++j) {
                const int sj = index(R.lhs[j].index);
                const scalar kf = sideDerivative(R.lhs, R.nl, kf0, j, cc);
                for (int i = 0; i < R.nl; ++i) dfdc[index(R.lhs[i].index) * N + sj] -= R.lhs[i].stoich * kf;
                for (int i = 0; i < R.nr; ++i) dfdc[index(R.rhs[i].index) * N + sj] += R.rhs[i].stoich * kf;
            }
            for (int j = 0; j < R.nr; ++j) {
                const int sj = index(R.rhs[j].index);
                const scalar kr = sideDerivative(R.rhs, R.nr, kr0, j, cc);
                for (int i = 0; i < R.nl; ++i) dfdc[index(R.lhs[i].index) * N + sj] += R.lhs[i].stoich * kr;
                for (int i = 0; i < R.nr; ++i) dfdc[index(R.rhs[i].index) * N + sj] -= R.rhs[i].stoich * kr;
            }
        }
        const scalar delta = scalar(1e-3);
        omega(T + delta, dcdt2, n);
        for (int i = 0; i < n; ++i) dfdc[i * N + n] = dcdt2[i];
        omega(T - delta, dcdt2, n);
        for (int i = 0; i < n; ++i) dfdc[i * N + n] = scalar(0.5) * (dfdc[i * N + n] - dcdt2[i]) / delta;
        dfdc[n * N + n] = 0;
        dfdc[(n + 1) * N + n] = 0;
        omega(T, dcdt, n + 2);
    }
};

// v1912 DAC::reduceMechanism with automaticSIS off: the direct interaction
// coefficients rAB = |sum over the reactions of A and B of nu_A omega| /
// max(production, consumption of A), propagated from the initial set
// (breadth first) as products along the paths; species reached with R >=
// tolerance are active, reactions with an inactive specie are disabled.
class Dac {
public:
    Dac(int n, std::vector<int> initialSet, scalar tol)
        : n_(n), sis_(std::move(initialSet)), tol_(tol), pos_(static_cast<std::size_t>(n) * n, -1),
          num_(n), other_(n), PA_(n), CA_(n), R_(n), mark_(n, 0) {}

    void reduce(const MechView& m, SV c, scalar T, TdacMaps& mp, std::vector<char>& everActive) {
        for (int i = 0; i < n_; ++i) {
            for (int o : other_[i]) pos_[static_cast<std::size_t>(i) * n_ + o] = -1;
            num_[i].clear();
            other_[i].clear();
            PA_[i] = 0;
            CA_[i] = 0;
            R_[i] = 0;
        }
        std::vector<scalar> wA;
        std::vector<int> wAID;
        std::vector<int> fifo;
        for (int r = 0; r < m.nR; ++r) {
            const ReactionData& R = m.R[r];
            scalar pf, pr;
            int lRef, rRef;
            const scalar omegai = reactionOmega(m, R, c, T, pf, lRef, pr, rRef);
            wA.clear();
            wAID.clear();
            const auto term = [&](int ss, scalar sl) {
                // the other species of the reaction, lhs then rhs, once each
                fifo.clear();
                for (int j = 0; j < R.nl; ++j) fifo.push_back(R.lhs[j].index);
                for (int j = 0; j < R.nr; ++j) fifo.push_back(R.rhs[j].index);
                for (int sj : fifo) mark_[sj] = 1;
                mark_[ss] = 0;
                for (int cur : fifo) {
                    if (!mark_[cur]) continue;
                    mark_[cur] = 0;
                    int& p = pos_[static_cast<std::size_t>(ss) * n_ + cur];
                    if (p == -1) {
                        p = static_cast<int>(num_[ss].size());
                        num_[ss].push_back(sl * omegai);
                        other_[ss].push_back(cur);
                    } else {
                        num_[ss][p] += sl * omegai;
                    }
                }
                bool found = false;
                for (std::size_t id = 0; id < wAID.size(); ++id)
                    if (ss == wAID[id]) {
                        wA[id] += sl * omegai;
                        found = true;
                    }
                if (!found) {
                    wA.push_back(sl * omegai);
                    wAID.push_back(ss);
                }
            };
            for (int s = 0; s < R.nl; ++s) term(R.lhs[s].index, -R.lhs[s].stoich);
            for (int s = 0; s < R.nr; ++s) term(R.rhs[s].index, R.rhs[s].stoich);
            for (std::size_t id = 0; id < wAID.size(); ++id) {
                if (wA[id] > 0)
                    PA_[wAID[id]] = PA_[wAID[id]] == 0 ? wA[id] : PA_[wAID[id]] + wA[id];
                else
                    CA_[wAID[id]] = CA_[wAID[id]] == 0 ? -wA[id] : CA_[wAID[id]] + -wA[id];
            }
        }
        std::vector<char> active(static_cast<std::size_t>(n_), 0);
        int count = 0;
        std::vector<int> Q;
        for (int q : sis_) {
            active[q] = 1;
            ++count;
            Q.push_back(q);
            R_[q] = 1;
        }
        for (std::size_t h = 0; h < Q.size(); ++h) {
            const int u = Q[h];
            const scalar Den = std::max(PA_[u], CA_[u]);
            if (Den == 0) continue;
            for (std::size_t v = 0; v < num_[u].size(); ++v) {
                const int o = other_[u][v];
                scalar rAB = std::fabs(num_[u][v]) / Den;
                if (rAB > 1) rAB = 1;
                if (rAB >= tol_) {
                    const scalar Rtemp = R_[u] * rAB;
                    if (R_[o] < Rtemp && Rtemp >= tol_) {
                        Q.push_back(o);
                        R_[o] = Rtemp;
                        if (!active[o]) {
                            active[o] = 1;
                            ++count;
                        }
                    }
                }
            }
        }
        mp.reduced = true;
        mp.disabled.assign(static_cast<std::size_t>(m.nR), 0);
        for (int r = 0; r < m.nR; ++r) {
            const ReactionData& R = m.R[r];
            for (int s = 0; s < R.nl && !mp.disabled[r]; ++s)
                if (!active[R.lhs[s].index]) mp.disabled[r] = 1;
            for (int s = 0; s < R.nr && !mp.disabled[r]; ++s)
                if (!active[R.rhs[s].index]) mp.disabled[r] = 1;
        }
        mp.ns = count;
        mp.s2c.assign(static_cast<std::size_t>(count), 0);
        mp.c2s.assign(static_cast<std::size_t>(n_), -1);
        int j = 0;
        for (int i = 0; i < n_; ++i)
            if (active[i]) {
                mp.s2c[j] = i;
                mp.c2s[i] = j++;
                everActive[i] = 1;
            }
    }

private:
    int n_;
    std::vector<int> sis_;
    scalar tol_;
    std::vector<int> pos_;  // n x n: position of B in A's list, -1 if none
    std::vector<std::vector<scalar>> num_;
    std::vector<std::vector<int>> other_;
    std::vector<scalar> PA_, CA_, R_;
    std::vector<char> mark_;
};

}  // namespace

void Chemistry::solveTdac(scalar deltaTUniform, const scalar* deltaTCells) {
    ++timeSteps_;
    const int n = nSpecie_, N = n + 2;
    const label nc = nCells_;
    const MechView m{hostReactions_.data(),
                     static_cast<int>(hostReactions_.size()),
                     hostEfficiencies_.data(),
                     hostSpecies_.data(),
                     n,
                     static_cast<scalar>(universalGasConstant())};
    std::vector<std::vector<scalar>> Y(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) Y[i] = thermo_.Y(i).internal().toHost();
    const std::vector<scalar> T = thermo_.T().internal().toHost();
    const std::vector<scalar> p = thermo_.p().internal().toHost();
    const std::vector<scalar> rho = thermo_.rhoField() ? thermo_.rhoField()->internal().toHost()
                                                       : std::vector<scalar>();
    const std::vector<scalar> psi = thermo_.psi().internal().toHost();
    std::vector<scalar> dt = deltaTCells ? std::vector<scalar>(deltaTCells, deltaTCells + nc)
                                         : std::vector<scalar>(static_cast<std::size_t>(nc), deltaTUniform);
    std::vector<scalar> dtChem = deltaTChem_.toHost();
    std::vector<scalar> dtMin(static_cast<std::size_t>(nc), scalar(1e300));
    std::vector<scalar> RR(static_cast<std::size_t>(n) * nc, 0);
    const ChemistrySettings& s = settings_;
    const OdeParams P{s.odeSolver == "seulex" ? 0 : 1, s.absTol, s.relTol, s.maxSteps, s.safeScale,
                      s.alphaInc,                     s.alphaDec, s.minScale, s.maxScale};
    // Work for the largest system.
    std::vector<scalar> w(static_cast<std::size_t>(2 * N + n + N + 12 * N + kSeulexKMax * N + 3 * N * N), 0);
    std::vector<int> iw(static_cast<std::size_t>(N), 0);
    std::size_t off = 0;
    const auto vec = [&](std::size_t len) {
        SV v{w.data() + off, 1};
        off += len;
        return v;
    };
    SV c = vec(N), c0 = vec(N), sc = vec(N), cc = vec(n), dcdt2 = vec(N);
    const std::size_t odeOff = off;
    IV piv{iw.data(), 1};
    TdacMaps mp;
    Dac reducer(n, initialSet_, s.reductionTol);
    std::fill(tabulationResults_.begin(), tabulationResults_.end(), scalar(2));
    // ISAT: the composition (Y, T, p and, when it may vary, the time step)
    const int nd = n + 2 + (variableTimeStep_ ? 1 : 0);
    if (s.tabulation && !table_) {
        isat::Settings is;
        is.tolerance = s.isatTolerance;
        is.scale.assign(static_cast<std::size_t>(nd), s.scaleOther);
        const std::vector<std::string>& names = thermo_.settings().species;
        for (const auto& [name, v] : s.scaleSpecies) {
            const auto it = std::find(names.begin(), names.end(), name);
            if (it == names.end())
                throw std::runtime_error("chemistryProperties: tabulation/scaleFactor " + name +
                                         " is neither a specie nor otherSpecies, Temperature, Pressure, deltaT");
            is.scale[static_cast<std::size_t>(it - names.begin())] = v;
        }
        is.scale[n] = s.scaleT;
        is.scale[n + 1] = s.scaleP;
        if (variableTimeStep_) is.scale[n + 2] = s.scaleDeltaT;
        is.maxLeafs = s.maxNLeafs;
        is.maxLifeTime = s.chPMaxLifeTime;
        is.maxGrowth = s.maxGrowth;
        is.checkInterval = s.checkEntireTreeInterval;
        is.maxDepthFactor = s.maxDepthFactor;
        is.minBalanceThreshold = s.minBalanceThreshold;
        is.growPoints = s.growPoints;
        is.maxNumNewDim = s.maxNumNewDim;
        table_ = std::make_unique<isat::Table>(nd, is);
    }
    std::vector<double> phiq(static_cast<std::size_t>(nd)), Rphiq(static_cast<std::size_t>(nd)), Amap;
    std::vector<char> activeDims(static_cast<std::size_t>(nd), 1);
    for (label cell = 0; cell < nc; ++cell) {
        const scalar rhoi = rho.empty() ? psi[cell] * p[cell] : rho[cell];
        const scalar pi = p[cell];
        scalar Ti = T[cell];
        for (int i = 0; i < n; ++i) {
            c[i] = rhoi * Y[i][cell] / m.sp[i].W;
            c0[i] = c[i];
        }
        if (table_) {
            for (int i = 0; i < n; ++i) phiq[i] = Y[i][cell];
            phiq[n] = Ti;
            phiq[n + 1] = pi;
            if (variableTimeStep_) phiq[n + 2] = dt[cell];
            if (table_->retrieve(phiq.data(), Rphiq.data())) {
                for (int i = 0; i < n; ++i) {
                    c[i] = rhoi * static_cast<scalar>(Rphiq[i]) / m.sp[i].W;
                    RR[static_cast<std::size_t>(i) * nc + cell] = (c[i] - c0[i]) * m.sp[i].W / dt[cell];
                }
                continue;  // TabulationResults 2 (retrieved)
            }
        }
        if (s.reduction) {
            reducer.reduce(m, c, Ti, mp, active_);
        } else {
            mp.reduced = false;
            mp.ns = n;
            mp.disabled.assign(hostReactions_.size(), 0);
        }
        scalar sub = dtChem[cell];
        scalar timeLeft = dt[cell];
        while (timeLeft > kSmall) {
            const scalar dti = timeLeft;
            const int ns = mp.ns, Ns = ns + 2;
            // the ODE state: the simplified (or complete) concentrations, T, p
            if (mp.reduced) {
                mp.completeC.assign(c.p, c.p + n);
                for (int i = 0; i < ns; ++i) sc[i] = c[mp.s2c[i]];
            } else {
                for (int i = 0; i < ns; ++i) sc[i] = c[i];
            }
            sc[ns] = Ti;
            sc[ns + 1] = pi;
            if (!mp.reduced) mp.completeC.assign(c.p, c.p + n);
            const TdacOde ode{m,           ns,          mp.reduced,          mp.disabled.data(), mp.s2c.data(),
                              mp.c2s.data(), mp.completeC.data(), cc, dcdt2};
            off = odeOff;
            bool ok;
            if (P.solver == 0) {
                Seulex<TdacOde> so{ode,
                                   P,
                                   vec(Ns),
                                   vec(Ns),
                                   vec(Ns),
                                   vec(Ns),
                                   vec(Ns),
                                   vec(Ns),
                                   vec(Ns),
                                   vec(Ns),
                                   vec(static_cast<std::size_t>(kSeulexKMax) * Ns),
                                   vec(static_cast<std::size_t>(Ns) * Ns),
                                   vec(static_cast<std::size_t>(Ns) * Ns),
                                   piv};
                so.init();
                ok = odeIntegrate(so, P.maxSteps, 0, dti, sc, sub);
            } else {
                Rosenbrock34<TdacOde> ro{ode,
                                         P,
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(Ns),
                                         vec(static_cast<std::size_t>(Ns) * Ns),
                                         vec(static_cast<std::size_t>(Ns) * Ns),
                                         piv};
                ok = odeIntegrate(ro, P.maxSteps, 0, dti, sc, sub);
            }
            if (!ok)
                throw std::runtime_error("chemistry: the ODE solver " + s.odeSolver +
                                         " did not reach the end of the time step within maxSteps " +
                                         std::to_string(s.maxSteps) + " steps in cell " + std::to_string(cell));
            for (int i = 0; i < ns; ++i) c[mp.reduced ? mp.s2c[i] : i] = maxS(scalar(0), sc[i]);
            Ti = sc[ns];
            timeLeft -= dti;
        }
        if (table_) {
            // The mapping and its gradient for the table: A = (I - dt J)^-1
            // of the (reduced) system at the end state (Contino et al.),
            // in mass fractions.
            const int ns = mp.ns, Ns = ns + 2;
            if (mp.reduced) mp.completeC.assign(c.p, c.p + n);
            const TdacOde ode{m,           ns,          mp.reduced,          mp.disabled.data(), mp.s2c.data(),
                              mp.c2s.data(), mp.completeC.data(), cc, dcdt2};
            std::vector<scalar> x(static_cast<std::size_t>(Ns)), f0(static_cast<std::size_t>(Ns)),
                f1(static_cast<std::size_t>(Ns));
            double ctot = 0;
            for (int i = 0; i < ns; ++i) {
                x[i] = c[mp.reduced ? mp.s2c[i] : i];
                ctot += x[i];
            }
            x[ns] = Ti;
            x[ns + 1] = pi;
            ode.derivatives(SV{x.data(), 1}, SV{f0.data(), 1});
            std::vector<double> M(static_cast<std::size_t>(Ns) * Ns, 0);
            for (int j = 0; j < ns + 1; ++j) {
                const scalar xj = x[j];
                const scalar h = j < ns ? scalar(1e-7) * std::max<scalar>(std::fabs(xj), scalar(1e-6) * ctot + scalar(1e-30))
                                        : scalar(1e-7) * std::max<scalar>(std::fabs(xj), 1);
                x[j] = xj + h;
                ode.derivatives(SV{x.data(), 1}, SV{f1.data(), 1});
                x[j] = xj;
                for (int i = 0; i < Ns; ++i) M[i * Ns + j] = -dt[cell] * (f1[i] - f0[i]) / h;
            }
            for (int i = 0; i < Ns; ++i) M[i * Ns + i] += 1;
            if (!isat::invert(Ns, M)) {
                M.assign(static_cast<std::size_t>(Ns) * Ns, 0);
                for (int i = 0; i < Ns; ++i) M[i * Ns + i] = 1;
            }
            Amap.assign(static_cast<std::size_t>(nd) * nd, 0);
            const auto full = [&](int i) { return i < ns ? (mp.reduced ? mp.s2c[i] : i) : n + (i - ns); };
            const auto wOf = [&](int k) { return k < n ? static_cast<double>(m.sp[k].W) : 0.0; };
            for (int i = 0; i < nd; ++i) Amap[i * nd + i] = 1;  // inactive species, p, deltaT
            for (int i = 0; i < ns + 1; ++i) {
                const int fi = full(i);
                for (int j = 0; j < ns + 1; ++j) {
                    const int fj = full(j);
                    double a = M[i * Ns + j];
                    // dY_i/dY_j = (W_i/rho) dc_i/dc_j (rho/W_j); T rows/columns without the factor
                    if (fi < n) a *= wOf(fi) / rhoi;
                    if (fj < n) a *= rhoi / wOf(fj);
                    Amap[fi * nd + fj] = a;
                }
            }
            if (variableTimeStep_) {
                // dR/d(deltaT): the rates at the end state
                for (int i = 0; i < ns + 1; ++i) {
                    const int fi = full(i);
                    Amap[fi * nd + n + 2] = fi < n ? f0[i] * wOf(fi) / rhoi : f0[i];
                }
            }
            for (int i = 0; i < n; ++i) {
                Rphiq[i] = c[i] * m.sp[i].W / rhoi;
                activeDims[i] = mp.reduced ? static_cast<char>(mp.c2s[i] >= 0) : 1;
            }
            Rphiq[n] = Ti;
            Rphiq[n + 1] = pi;
            if (variableTimeStep_) Rphiq[n + 2] = dt[cell];
            const int grown = table_->add(phiq.data(), Rphiq.data(), Amap.data(), activeDims.data());
            tabulationResults_[cell] = grown ? 1 : 0;
        }
        dtMin[cell] = sub;
        dtChem[cell] = minS(sub, s.deltaTChemMax);
        for (int i = 0; i < n; ++i) RR[static_cast<std::size_t>(i) * nc + cell] = (c[i] - c0[i]) * m.sp[i].W / dt[cell];
    }
    if (table_) table_->update();
    deltaTChem_.assign(dtChem);
    dtMin_.assign(dtMin);
    RR_.assign(RR);
}

void Chemistry::tc(scalar* out) const {
    const label nc = nCells_;
    if (!settings_.on) {
        parallel_for(nc, VELA_LAMBDA(label c) { out[c] = kSmall; });
        return;
    }
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant())};
    const scalar* const* Y = mv.Yc;
    const scalar* Tc = thermo_.T().internal().data();
    const scalar* pc = thermo_.p().internal().data();
    const scalar* psi = thermo_.psi().internal().data();
    const scalar* rhoT = thermo_.rhoField() ? thermo_.rhoField()->internal().data() : nullptr;
    // One concentration vector per cell in the work buffer.
    const label chunk = std::max<label>(
        1, std::min<label>(nc, static_cast<label>((std::size_t(256) << 20) / (sizeof(scalar) * std::size_t(n)))));
    Array<scalar> work(chunk * n);
    scalar* w = work.data();
    for (label base = 0; base < nc; base += chunk) {
        const label count = std::min<label>(chunk, nc - base);
        parallel_for(
            count, VELA_LAMBDA(label t) {
                const label cell = base + t;
#if defined(VELA_ENABLE_CUDA)
                SV c{w + t, chunk};
#else
                SV c{w + t * n, 1};
#endif
                const scalar rhoi = rhoT ? rhoT[cell] : psi[cell] * pc[cell];
                const scalar Ti = Tc[cell];
                scalar cSum = 0;
                for (int i = 0; i < n; ++i) {
                    c[i] = rhoi * Y[i][cell] / m.sp[i].W;
                    cSum += c[i];
                }
                scalar sum = kSmall;
                for (int r = 0; r < m.nR; ++r) {
                    const ReactionData& R = m.R[r];
                    scalar pf, pr;
                    int lRef, rRef;
                    reactionOmega(m, R, c, Ti, pf, lRef, pr, rRef);
                    const scalar cf = maxS(c[lRef], scalar(0));
                    for (int s = 0; s < R.nr; ++s) sum += R.rhs[s].stoich * pf * cf;
                }
                out[cell] = m.nR * cSum / sum;
            });
    }
}

void Chemistry::reactionRate(label ri, scalar* out) const {
    const label nc = nCells_;
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant())};
    const scalar* const* Y = mv.Yc;
    const scalar* Tc = thermo_.T().internal().data();
    const scalar* pc = thermo_.p().internal().data();
    const scalar* psi = thermo_.psi().internal().data();
    const scalar* rhoT = thermo_.rhoField() ? thermo_.rhoField()->internal().data() : nullptr;
    const label chunk = std::max<label>(
        1, std::min<label>(nc, static_cast<label>((std::size_t(256) << 20) / (sizeof(scalar) * std::size_t(n)))));
    Array<scalar> work(chunk * n);
    scalar* w = work.data();
    const int r = static_cast<int>(ri);
    for (label base = 0; base < nc; base += chunk) {
        const label count = std::min<label>(chunk, nc - base);
        parallel_for(
            count, VELA_LAMBDA(label t) {
                const label cell = base + t;
#if defined(VELA_ENABLE_CUDA)
                SV c{w + t, chunk};
#else
                SV c{w + t * n, 1};
#endif
                const scalar rhoi = rhoT ? rhoT[cell] : psi[cell] * pc[cell];
                for (int i = 0; i < n; ++i) c[i] = rhoi * Y[i][cell] / m.sp[i].W;
                scalar pf, pr;
                int lRef, rRef;
                out[cell] = reactionOmega(m, m.R[r], c, Tc[cell], pf, lRef, pr, rRef);
            });
    }
}

void Chemistry::Qdot(scalar* out) const {
    const label nc = nCells_;
    const int n = nSpecie_;
    const scalar* RR = RR_.data();
    const scalar* hc = Hc_.data();
    const bool on = settings_.on;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar q = 0;
            if (on)
                for (int i = 0; i < n; ++i) q -= hc[i] * RR[static_cast<std::size_t>(i) * nc + c];
            out[c] = q;
        });
}

}  // namespace vela::thermo
