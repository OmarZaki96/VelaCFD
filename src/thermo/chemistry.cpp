// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/thermo/chemistry.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <type_traits>

#include "chemistry_isat.hpp"
#include "vela/core/case_local.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::thermo {

// ============================================================== settings

ChemistrySettings readChemistrySettings(const io::Case& c, bool combustion, const std::string& phase, bool allowTdac) {
    ChemistrySettings s;
    const std::string sfx = phase.empty() ? std::string() : "." + phase;
    const std::string cp = io::combustionPropertiesFile(c.constantDir(), sfx);
    if (combustion && cp.empty()) return s;
    if (!combustion) return readChemistryProperties(c, s, phase);
    const io::Dictionary comb = io::readDictionary(cp, c.parseOptions());
    const std::string model = io::combustionModelName(comb, "none");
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

namespace {
// OpenFOAM 13's chemistryProperties (chemistryModel with EulerImplicit; no
// Treact, no equilibriumRateLimiter).
// OpenFOAM 14 (of14): no chemistryType; the model is the dictionary's
// `type` (standard) and the ODE solver's settings are in `ode`. OpenFOAM
// 14's standard model is OpenFOAM 13's chemistryModel with the ode solver.
ChemistrySettings readChemistryProperties13(const io::Dictionary& d, const std::string& ch, ChemistrySettings s,
                                            bool of14 = false) {
    if (of14) {
        const std::string type = d.getOrDefault<std::string>("type", "standard");
        if (type != "standard")
            io::refuse("chemistryType",
                       ch + ": OpenFOAM 14 chemistryModel type " + type + " is not supported yet (standard)");
    } else {
        const io::Dictionary& type = d.subDict("chemistryType");
        const std::string method = type.getOrDefault<std::string>("method", "chemistryModel");
        if (method != "chemistryModel")
            io::refuse("chemistryType",
                       ch + ": OpenFOAM 13 chemistry method " + method + " is not supported yet (chemistryModel)");
    }
    if (s.solver != "EulerImplicit" && s.solver != "ode")
        io::refuse("chemistryType", ch + ": OpenFOAM 13 chemistry solver " + s.solver +
                                        " is not supported yet (EulerImplicit, ode; OpenFOAM 13 integrates mass "
                                        "fractions, unlike v1912)");
    const std::string jac = d.getOrDefault<std::string>("jacobian", "fast");
    if (jac != "fast" && jac != "exact")
        throw std::runtime_error(ch + ": jacobian " + jac + " is not one of fast, exact");
    s.exactJacobian = jac == "exact";
    s.deltaTChemIni = static_cast<scalar>(d.get<double>("initialChemicalTimeStep"));
    s.deltaTChemMax = static_cast<scalar>(
        d.getOrDefault<double>("maxChemicalTimeStep", 1 / static_cast<double>(std::numeric_limits<scalar>::epsilon())));
    // Treact and equilibriumRateLimiter are v1912 settings OpenFOAM 13 never
    // reads (it reacts at every temperature, with no rate limiter): left
    // unread there as here, so not a difference to report.
    if (const io::Entry* e = d.findEntry("Treact")) e->markUsed();
    // TDAC: OpenFOAM 13's chemistryModel reduces the mechanism when there
    // is a reduction dictionary and tabulates with one for tabulation.
    if (d.found("reduction")) {
        const io::Dictionary& red = d.subDict("reduction");
        const std::string rm = red.get<std::string>("method");
        if (rm != "none" && rm != "DAC")
            io::refuse("reduction", ch + ": reduction method " + rm + " is not supported yet (none, DAC)");
        if (red.getOrDefault<bool>("log", false))
            io::notices().ignored(red, "log", "the reduction statistics files are not written");
        if (rm == "DAC") {
            s.reduction = true;
            s.reductionTol = static_cast<scalar>(red.getOrDefault<double>("tolerance", 1e-4));
            if (red.getOrDefault<bool>("automaticSIS", true))
                io::refuse("reduction", ch + ": DAC automaticSIS on is not supported yet (set automaticSIS off)");
            s.initialSet = red.get<std::vector<std::string>>("initialSet");
        }
        markAllUsed(red);  // fuelSpecies, phiTol, NOxThreshold, forceFuelInclusion: automaticSIS only
    }
    if (d.found("tabulation")) {
        const io::Dictionary& tab = d.subDict("tabulation");
        const std::string tm = tab.get<std::string>("method");
        if (tm != "none" && tm != "ISAT")
            io::refuse("tabulation", ch + ": tabulation method " + tm + " is not supported (none, ISAT)");
        if (tm == "ISAT") {
            // Pope's (1997) table with the record keeping measured on
            // OpenFOAM 13 (isat::Settings::pope1997).
            s.tabulation = true;
            s.isatTolerance = tab.getOrDefault<double>("tolerance", 1e-4);
            const io::Dictionary& sf = tab.subDict("scaleFactor");
            s.scaleOther = sf.get<double>("otherSpecies");
            s.scaleT = sf.get<double>("Temperature");
            s.scaleP = sf.get<double>("Pressure");
            s.scaleDeltaT = sf.get<double>("deltaT");
            for (const std::string& k : sf.keys())
                if (k != "otherSpecies" && k != "Temperature" && k != "Pressure" && k != "deltaT")
                    s.scaleSpecies.emplace_back(k, sf.get<double>(k));
            const label big = std::numeric_limits<int>::max();
            s.maxNLeafs = tab.get<label>("maxNLeafs");
            s.chPMaxLifeTime = tab.getOrDefault<label>("chPMaxLifeTime", big);
            s.maxGrowth = static_cast<int>(tab.getOrDefault<label>("maxGrowth", big));
            s.checkEntireTreeInterval = tab.getOrDefault<label>("checkEntireTreeInterval", big);
            const double leafs = static_cast<double>(s.maxNLeafs);
            s.maxDepthFactor =
                tab.getOrDefault<double>("maxDepthFactor", (leafs - 1) / (std::log(leafs) / std::log(2.0)));
            s.minBalanceThreshold = static_cast<label>(tab.getOrDefault<double>("minBalanceThreshold", 0.1 * leafs));
            s.growPoints = tab.getOrDefault<bool>("growPoints", true);
            s.maxNumNewDim = static_cast<int>(tab.getOrDefault<label>("maxNumNewDim", 0));
            if (tab.getOrDefault<bool>("MRURetrieve", false))
                io::refuse("tabulation", ch + ": ISAT MRURetrieve on is not supported (set MRURetrieve false)");
            if (tab.getOrDefault<bool>("log", false))
                io::notices().ignored(tab, "log", "the ISAT statistics files are not written");
        }
        markAllUsed(tab);
    }
    s.tdac = s.reduction || s.tabulation;
    if (s.solver == "EulerImplicit") {
        const io::Dictionary& ei = d.subDict("EulerImplicitCoeffs");
        s.cTauChem = static_cast<scalar>(ei.get<double>("cTauChem"));
        if (const io::Entry* e = ei.findEntry("equilibriumRateLimiter")) e->markUsed();
        if (d.found("odeCoeffs")) markAllUsed(d.subDict("odeCoeffs"));  // (unread with EulerImplicit)
    } else {
        // OpenFOAM 13 ODESolver: absTol defaults to SMALL (DBL_EPSILON).
        const io::Dictionary& oc = d.subDict(of14 ? "ode" : "odeCoeffs");
        s.odeSolver = oc.get<std::string>("solver");
        if (s.odeSolver != "seulex")
            io::refuse(of14 ? "ode" : "odeCoeffs", ch + ": OpenFOAM " + (of14 ? "14" : "13") + " ODE solver " +
                                                       s.odeSolver + " is not supported yet (seulex)");
        s.absTol = static_cast<scalar>(
            oc.getOrDefault<double>("absTol", static_cast<double>(std::numeric_limits<scalar>::epsilon())));
        s.relTol = static_cast<scalar>(oc.getOrDefault<double>("relTol", 1e-4));
        s.maxSteps = static_cast<int>(oc.getOrDefault<double>("maxSteps", 10000));
        if (d.found("EulerImplicitCoeffs")) markAllUsed(d.subDict("EulerImplicitCoeffs"));  // (unread with ode)
    }
    for (const char* k : {"log", "cpuLoad"}) {
        if (!d.found(k) || !d.get<bool>(k)) continue;
        // OpenFOAM 13's cpuLoad only times the cells for the load-balancing
        // distributor (a mesh object, never written): nothing to write.
        if (io::foundationDialect() && std::string(k) == "cpuLoad") continue;
        io::notices().ignored(d, k, "the chemistry timing files are not written");
    }
    return s;
}
}  // namespace

ChemistrySettings readChemistryProperties(const io::Case& c, ChemistrySettings s, const std::string& phase) {
    const std::string ch = c.constantDir() + "/chemistryProperties" + (phase.empty() ? std::string() : "." + phase);
    const io::Dictionary d = io::readDictionary(ch, c.parseOptions());
    // OpenFOAM 14: chemistry defaults to on, and there is no chemistryType
    // (a chemistryModel `type`, standard, and the ODE solver's settings in
    // `ode`): OpenFOAM 13's chemistryModel with the ode solver.
    if (io::foundationDialect() && !d.found("chemistryType")) {
        s.on = d.getOrDefault<bool>("chemistry", true);
        if (!s.on) return s;
        if (!d.found("ode")) {
            std::string other = "(none)";
            for (const io::Entry* e : d.entries())
                if (e->isDict()) other = e->keyword();
            io::refuse("chemistryType", ch + ": OpenFOAM 14 chemistry without an `ode` dictionary (found " + other +
                                            ") is not supported yet");
        }
        s.of13 = io::foundationCompressibleForms();
        s.solver = "ode";
        return readChemistryProperties13(d, ch, s, true);
    }
    s.on = d.get<bool>("chemistry");
    if (!s.on) return s;
    s.of13 = io::foundationCompressibleForms();
    if (io::v2412Dialect()) s.minKc = std::max(scalar(1e-300), std::numeric_limits<scalar>::min());
    const io::Dictionary& type = d.subDict("chemistryType");
    s.solver = type.get<std::string>("solver");
    if (s.of13) return readChemistryProperties13(d, ch, s);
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
    // OpenFOAM 13 also takes the activation energy Ea (per kmol): Ta =
    // Ea/RR, unless Ta is given.
    if (d.found("Ta") || !d.found("Ea"))
        k.Ta = static_cast<scalar>(d.get<double>("Ta"));
    else
        k.Ta = static_cast<scalar>(d.get<double>("Ea") / universalGasConstant());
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
                        const std::vector<ThermoProperties>& thermo, bool of13) {
    Mechanism mech;
    const io::Dictionary* rd = chemistryFile.findDict("reactions");
    if (!rd) return mech;
    // OpenFOAM 13 ReactionList: the file's Tlow/Thigh are the reactions'
    // default temperature range.
    scalar TlowFile = 0, ThighFile = scalar(1) / std::numeric_limits<scalar>::epsilon();
    if (of13) {
        TlowFile = static_cast<scalar>(chemistryFile.getOrDefault<double>("Tlow", 0));
        ThighFile = static_cast<scalar>(chemistryFile.getOrDefault<double>("Thigh", ThighFile));
    }
    const std::string supported =
        "(ir)reversible Arrhenius, thirdBodyArrhenius, LandauTeller, Janev, powerSeries, "
        "Arrhenius{Lindemann,Troe,SRI}{FallOff,ChemicallyActivated}, (ir)reversible LangmuirHinshelwood, "
        "nonEquilibriumReversible Arrhenius, thirdBodyArrhenius and "
        "LandauTeller, irreversibleinfinite, irreversiblePhaseSurfaceArrhenius";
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
        if (rate == "PhaseSurfaceArrheniusReaction") {
            // OpenFOAM 13 multiphaseEuler: Arrhenius times the named phase's
            // surface area per unit volume (irreversible only).
            if (!of13 || d.reversible)
                io::refuse("reactions", where + ": reaction type " + type +
                                            " (OpenFOAM 13 has irreversiblePhaseSurfaceArrhenius only)");
            const std::string ph = r.get<std::string>("phase");
            auto it = std::find(mech.surfacePhases.begin(), mech.surfacePhases.end(), ph);
            if (it == mech.surfacePhases.end()) it = mech.surfacePhases.insert(mech.surfacePhases.end(), ph);
            d.surface = static_cast<int>(it - mech.surfacePhases.begin());
            rate = "ArrheniusReaction";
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
            // reaction dictionary itself, so k0 == kInf there. OpenFOAM 13
            // reads the sub-dictionaries for both.
            const bool flat = ca && !of13;
            d.k0 = readArrhenius(flat ? r : r.subDict("k0"));
            d.k = readArrhenius(flat ? r : r.subDict("kInf"));
            if (fn == 1) {
                const io::Dictionary& F = flat ? r : r.subDict("F");
                d.alpha = static_cast<scalar>(F.get<double>("alpha"));
                d.Tsss = static_cast<scalar>(F.get<double>("Tsss"));
                d.Ts = static_cast<scalar>(F.get<double>("Ts"));
                d.Tss = static_cast<scalar>(F.get<double>("Tss"));
            } else if (fn == 2) {
                const io::Dictionary& F = flat ? r : r.subDict("F");
                const char* names[] = {"a", "b", "c", "d", "e"};
                for (int i = 0; i < 5; ++i) d.x[i] = static_cast<scalar>(F.get<double>(names[i]));
            }
            d.eff = static_cast<int>(mech.efficiencies.size());
            const std::vector<scalar> e =
                readEfficiencies(flat ? r : r.subDict("thirdBodyEfficiencies"), species, where);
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
        if (of13) {
            d.TlowR = static_cast<scalar>(r.getOrDefault<double>("Tlow", TlowFile));
            d.ThighR = static_cast<scalar>(r.getOrDefault<double>("Thigh", ThighFile));
        }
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

// The threads that integrate one cell. SerialLanes: one thread (the
// default path, and the host). WarpLanes: the 32 lanes of a warp on the GPU
// (VELA_CHEM_WARP), one lane elsewhere. Every lane runs the integrator's
// control flow and its sums redundantly (the same values in the same
// order); element-wise loops are spread over the lanes (each), with a
// barrier before and after so that no lane reads an element another is
// writing.
struct SerialLanes {
    VELA_HD int lane() const { return 0; }
    VELA_HD void sync() const {}
    template <class G>
    VELA_HD void each(int n, G&& g) const {
        for (int i = 0; i < n; ++i) g(i);
    }
    // g() on one lane.
    template <class G>
    VELA_HD void one(G&& g) const {
        g();
    }
};
struct WarpLanes {
    VELA_HD int lane() const {
#if defined(__CUDA_ARCH__)
        return static_cast<int>(threadIdx.x & 31);
#else
        return 0;
#endif
    }
    VELA_HD int width() const {
#if defined(__CUDA_ARCH__)
        return 32;
#else
        return 1;
#endif
    }
    VELA_HD void sync() const {
#if defined(__CUDA_ARCH__)
        __syncwarp();
#endif
    }
    template <class G>
    VELA_HD void each(int n, G&& g) const {
        sync();
        for (int i = lane(); i < n; i += width()) g(i);
        sync();
    }
    template <class G>
    VELA_HD void one(G&& g) const {
        sync();
        if (lane() == 0) g();
        sync();
    }
};

// The mechanism as the kernels see it.
struct MechView {
    const ReactionData* R;
    int nR;
    const scalar* eff;
    const ThermoProperties* sp;
    int n;
    scalar RR;  // universal gas constant [J/(kmol K)]
    // phaseSurfaceArrhenius: per surface phase the cells' area per unit
    // volume, and the cell being evaluated (OpenFOAM 13 kernels only).
    const scalar* const* surf = nullptr;
    label cell = 0;
    // The least equilibrium constant a reversible reaction divides by: 1e-6
    // in v1912, VSMALL in v2412.
    scalar minKc = scalar(1e-6);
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
    return kf / maxS(reactionKc(m, R, T), m.minKc);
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
VELA_HD inline void luDecompose(SV a, int m, IV piv, SV vv, scalar smallPivot = kSmall) {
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
        if (a[j * m + j] == 0) a[j * m + j] = smallPivot;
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
    // seulex's SMALL and GREAT (v1912 values).
    static constexpr scalar kSmallC = kSmall;
    static constexpr scalar kGreatC = kGreat;
    MechView m;
    SV cc, dcdt2;
    int* evals = nullptr;  // work counter: +1 per derivatives, +3 per jacobian

    VELA_HD int nEqns() const { return m.n + 2; }
    // The integrators' element-wise loops and linear algebra (one thread).
    template <class G>
    VELA_HD void each(int n, G&& g) const {
        SerialLanes{}.each(n, g);
    }
    VELA_HD void lu(SV a, int m, IV piv, SV vv) const { luDecompose(a, m, piv, vv); }
    VELA_HD void backsub(SV a, int m, IV piv, SV b) const { luBacksubstitute(a, m, piv, b); }

    VELA_HD void derivatives(SV y, SV dcdt) const {
        const int n = m.n;
        if (evals) *evals += 1;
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
        if (evals) *evals += 3;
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

// ------------------------------------------------------------ warp per cell

// The mechanism's scatter loops as gathers (built on the host by replaying
// them, so every sum keeps the order of the one-thread code): the species
// rates (omegaAll) and the jacobian's species entries.
// idx: reaction (rates) or derivative term (jacobian); neg: subtract; s:
// stoichiometric coefficient.
using GatherItem = ChemGatherItem;
struct TeamMech {
    const int* spStart;  // n + 1
    const GatherItem* spItems;
    const int* termStart;  // nR + 1: reaction r's lhs then rhs terms
    int nEntries;
    const int* entryPos;    // row * N + col
    const int* entryStart;  // nEntries + 1
    const GatherItem* entryItems;
    int nTerms;
};

// Work beyond ChemOde's: reaction rates (nR), derivative terms (nTerms) and
// a species buffer (n).
VELA_HD inline label teamOdeWork(int n, int nR, int nTerms) { return static_cast<label>(nR) + nTerms + n; }

// luDecompose by rows of lanes: the right-looking elimination does the same
// operations in the same order as Crout's (every element gets its updates
// in increasing k, the pivot from the same column values, the same row
// swaps), so the factors are identical.
template <class L>
VELA_HD void luDecomposeLanes(const L& lanes, SV a, int m, IV piv, SV vv) {
    lanes.each(m, [&](int i) {
        scalar big = 0;
        for (int j = 0; j < m; ++j) {
            const scalar t = absS(a[i * m + j]);
            if (t > big) big = t;
        }
        vv[i] = big == 0 ? scalar(0) : scalar(1) / big;
    });
    for (int j = 0; j < m; ++j) {
        int iMax = 0;
        scalar big = 0;
        for (int i = j; i < m; ++i) {
            const scalar t = vv[i] * absS(a[i * m + j]);
            if (t >= big) {
                big = t;
                iMax = i;
            }
        }
        if (j != iMax) {
            lanes.each(m, [&](int k) {
                const scalar t = a[j * m + k];
                a[j * m + k] = a[iMax * m + k];
                a[iMax * m + k] = t;
            });
        }
        lanes.one([&] {
            piv[j] = iMax;
            if (j != iMax) vv[iMax] = vv[j];
            if (a[j * m + j] == 0) a[j * m + j] = kSmall;
        });
        if (j != m - 1) {
            const scalar r = scalar(1) / a[j * m + j];
            const int rest = m - j - 1;
            lanes.each(rest, [&](int t) { a[(j + 1 + t) * m + j] *= r; });
            lanes.each(rest * rest, [&](int t) {
                const int i = j + 1 + t / rest, c = j + 1 + t % rest;
                a[i * m + c] -= a[i * m + j] * a[j * m + c];
            });
        }
    }
}

// luBacksubstitute by lanes: the permutation, then the forward substitution
// by columns (each row gets its terms in the same order as the one-thread
// code, from the first nonzero row on); the back substitution by columns
// adds each row's terms in the opposite order (round-off).
template <class L>
VELA_HD void luBacksubstituteLanes(const L& lanes, SV a, int m, IV piv, SV b) {
    lanes.one([&] {
        for (int i = 0; i < m; ++i) {
            const int ip = piv[i];
            const scalar t = b[ip];
            b[ip] = b[i];
            b[i] = t;
        }
    });
    bool started = false;
    for (int j = 0; j < m - 1; ++j) {
        if (!started && b[j] != 0) started = true;
        if (!started) continue;
        const scalar bj = b[j];
        lanes.each(m - j - 1, [&](int t) {
            const int r = j + 1 + t;
            b[r] -= a[r * m + j] * bj;
        });
    }
    for (int i = m - 1; i >= 0; --i) {
        lanes.one([&] { b[i] = b[i] / a[i * m + i]; });
        const scalar bi = b[i];
        lanes.each(i, [&](int r) { b[r] -= a[r * m + i] * bi; });
    }
}

// ChemOde with the work of one cell spread over lanes.
template <class L>
struct TeamOde {
    // seulex's SMALL and GREAT (v1912 values).
    static constexpr scalar kSmallC = kSmall;
    static constexpr scalar kGreatC = kGreat;
    MechView m;
    TeamMech t;
    SV cc, dcdt2, w, terms, tmp;
    int* evals;
    L lanes;
    // The back substitution on one lane in the one-thread order (identical
    // results, VELA_CHEM_WARP=1) instead of by columns over the lanes.
    bool exactBack;

    VELA_HD int nEqns() const { return m.n + 2; }
    template <class G>
    VELA_HD void each(int n, G&& g) const {
        lanes.each(n, g);
    }
    VELA_HD void lu(SV a, int mm, IV piv, SV vv) const { luDecomposeLanes(lanes, a, mm, piv, vv); }
    VELA_HD void backsub(SV a, int mm, IV piv, SV b) const {
        if (exactBack)
            lanes.one([&] { luBacksubstitute(a, mm, piv, b); });
        else
            luBacksubstituteLanes(lanes, a, mm, piv, b);
    }

    // omegaAll: the reactions' rates over the lanes, then each specie's sum.
    VELA_HD void omega(SV c, scalar T, SV dcdt, int nz) const {
        lanes.each(m.nR, [&](int r) {
            scalar pf, pr;
            int lRef, rRef;
            w[r] = reactionOmega(m, m.R[r], c, T, pf, lRef, pr, rRef);
        });
        lanes.each(nz, [&](int i) {
            scalar d = 0;
            if (i < m.n) {
                for (int k = t.spStart[i]; k < t.spStart[i + 1]; ++k) {
                    const GatherItem& g = t.spItems[k];
                    if (g.neg)
                        d -= g.s * w[g.idx];
                    else
                        d += g.s * w[g.idx];
                }
            }
            dcdt[i] = d;
        });
    }

    VELA_HD void derivatives(SV y, SV dcdt) const {
        const int n = m.n;
        if (evals) *evals += 1;
        lanes.sync();
        const scalar T = y[n];
        lanes.each(n, [&](int i) { cc[i] = maxS(y[i], scalar(0)); });
        omega(cc, T, dcdt, n + 2);
        lanes.each(n, [&](int i) { tmp[i] = cc[i] * (m.sp[i].janafCp(T) * m.sp[i].W); });
        scalar rho = 0;
        for (int i = 0; i < n; ++i) rho += m.sp[i].W * cc[i];
        scalar cp = 0;
        for (int i = 0; i < n; ++i) cp += tmp[i];
        cp /= rho;
        lanes.each(n, [&](int i) { tmp[i] = (m.sp[i].janafHa(T) * m.sp[i].W) * dcdt[i]; });
        scalar dT = 0;
        for (int i = 0; i < n; ++i) dT += tmp[i];
        dT /= rho * cp;
        lanes.one([&] {
            dcdt[n] = -dT;
            dcdt[n + 1] = 0;
        });
    }

    VELA_HD void jacobian(SV y, SV dcdt, SV dfdc) const {
        const int n = m.n, N = n + 2;
        if (evals) *evals += 3;
        lanes.sync();
        const scalar T = y[n];
        lanes.each(n, [&](int i) { cc[i] = maxS(y[i], scalar(0)); });
        lanes.each(N * N, [&](int i) { dfdc[i] = 0; });
        omega(cc, T, dcdt, N);
        lanes.each(m.nR, [&](int r) {
            const ReactionData& R = m.R[r];
            const scalar kf0 = rateKf(m, R, T, cc);
            const scalar kr0 = rateKr(m, R, kf0, T, cc);
            const int o = t.termStart[r];
            for (int j = 0; j < R.nl; ++j) {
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
                terms[o + j] = kf;
            }
            for (int j = 0; j < R.nr; ++j) {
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
                terms[o + R.nl + j] = kr;
            }
        });
        lanes.each(t.nEntries, [&](int e) {
            scalar d = 0;
            for (int k = t.entryStart[e]; k < t.entryStart[e + 1]; ++k) {
                const GatherItem& g = t.entryItems[k];
                if (g.neg)
                    d -= g.s * terms[g.idx];
                else
                    d += g.s * terms[g.idx];
            }
            dfdc[t.entryPos[e]] = d;
        });
        const scalar delta = scalar(1e-3);
        omega(cc, T + delta, dcdt2, n);
        lanes.each(n, [&](int i) { dfdc[i * N + n] = dcdt2[i]; });
        omega(cc, T - delta, dcdt2, n);
        lanes.each(n, [&](int i) { dfdc[i * N + n] = scalar(0.5) * (dfdc[i * N + n] - dcdt2[i]) / delta; });
        lanes.one([&] {
            dfdc[n * N + n] = 0;
            dfdc[(n + 1) * N + n] = 0;
        });
    }
};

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
        ode.each(N, [&](int i) {
            for (int j = 0; j < N; ++j) a[i * N + j] = -dfdy[i * N + j];
            a[i * N + i] += 1 / (gamma * dx);
        });
        ode.lu(a, N, piv, vv);
        ode.each(N, [&](int i) { k1[i] = dydx0v[i] + dx * d1 * dfdx[i]; });
        ode.backsub(a, N, piv, k1);
        ode.each(N, [&](int i) { y[i] = y0[i] + a21 * k1[i]; });
        ode.derivatives(y, dydx);
        ode.each(N, [&](int i) { k2[i] = dydx[i] + dx * d2 * dfdx[i] + c21 * k1[i] / dx; });
        ode.backsub(a, N, piv, k2);
        ode.each(N, [&](int i) { y[i] = y0[i] + a31 * k1[i] + a32 * k2[i]; });
        ode.derivatives(y, dydx);
        ode.each(N, [&](int i) { k3[i] = dydx[i] + dx * d3 * dfdx[i] + (c31 * k1[i] + c32 * k2[i]) / dx; });
        ode.backsub(a, N, piv, k3);
        ode.each(N,
                 [&](int i) { k4[i] = dydx[i] + dx * d4 * dfdx[i] + (c41 * k1[i] + c42 * k2[i] + c43 * k3[i]) / dx; });
        ode.backsub(a, N, piv, k4);
        ode.each(N, [&](int i) {
            y[i] = y0[i] + b1 * k1[i] + b2 * k2[i] + b3 * k3[i] + b4 * k4[i];
            err[i] = e1 * k1[i] + e2 * k2[i] + e4 * k4[i];
        });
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
        ode.each(N, [&](int i) { y[i] = yTemp[i]; });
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
        ode.each(N, [&](int i) {
            for (int j = 0; j < N; ++j) a[i * N + j] = -dfdy[i * N + j];
            a[i * N + i] += 1 / dx;
        });
        ode.lu(a, N, piv, vv);
        ode.derivatives(yStart, dy);
        ode.backsub(a, N, piv, dy);
        ode.each(N, [&](int i) { yTemp[i] = yStart[i]; });
        for (int nn = 1; nn < nSteps; ++nn) {
            ode.each(N, [&](int i) { yTemp[i] += dy[i]; });
            if (nn == 1 && k <= 1) {
                scalar dy1 = 0;
                for (int i = 0; i < N; ++i) dy1 += sqrS(dy[i] / scale[i]);
                dy1 = std::sqrt(dy1);
                ode.derivatives(yTemp, dydx);
                ode.each(N, [&](int i) { dy[i] = dydx[i] - dy[i] / dx; });
                ode.backsub(a, N, piv, dy);
                const scalar denom = minS(1, dy1 + Ode::kSmallC);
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
            ode.backsub(a, N, piv, dy);
        }
        ode.each(N, [&](int i) { y[i] = yTemp[i] + dy[i]; });
        return true;
    }

    VELA_HD void extrapolate(int k, SV y) const {
        const int N = ode.nEqns();
        for (int j = k - 1; j > 0; --j)
            ode.each(N, [&](int i) { tab(j - 1, i) = tab(j, i) + coeff(k, j) * (tab(j, i) - tab(j - 1, i)); });
        ode.each(N, [&](int i) { y[i] = tab(0, i) + coeff(k, 0) * (tab(0, i) - y[i]); });
    }

    VELA_HD bool solve(scalar& x, SV y, StepState& st) {
        constexpr scalar f1 = scalar(0.6), f2 = scalar(0.93), f3 = scalar(0.1), f4 = 4, f5 = scalar(0.5),
                         kF1 = scalar(0.7), kF2 = scalar(0.9);
        const int N = ode.nEqns();
        temp[0] = Ode::kGreatC;
        scalar dx = st.dxTry;
        ode.each(N, [&](int i) { y0[i] = y[i]; });
        dxOpt[0] = absS(scalar(0.1) * dx);
        if (st.first || st.prevReject) theta = 2 * jacRedo;
        if (st.first) {
            const scalar logTol = -std::log10(P.relTol + P.absTol) * scalar(0.6) + scalar(0.5);
            const int lt = static_cast<int>(logTol);
            kTarg = lt < kSeulexKMax - 1 ? lt : kSeulexKMax - 1;
            if (kTarg < 1) kTarg = 1;
        }
        ode.each(N, [&](int i) { scale[i] = P.absTol + P.relTol * absS(y[i]); });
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
                    ode.each(N, [&](int i) { y[i] = ySeq[i]; });
                } else {
                    ode.each(N, [&](int i) { tab(k - 1, i) = ySeq[i]; });
                }
                if (k != 0) {
                    extrapolate(k, y);
                    ode.each(N, [&](int i) { scale[i] = P.absTol + P.relTol * absS(y0[i]); });
                    scalar err = 0;
                    for (int i = 0; i < N; ++i) err += sqrS((y[i] - tab(0, i)) / scale[i]);
                    err = std::sqrt(err / N);
                    if (err > 1 / Ode::kSmallC || (k > 1 && err >= errOld)) {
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

// The arguments of one cell's chemistry integration (device or host arrays).
struct CellChem {
    MechView m;
    const scalar* const* Y;
    const scalar *Tc, *pc, *psi, *rhoT;
    scalar *dtChem, *dtMinC, *RR;
    label nc;  // RR: specie i of cell c at i*nc + c
    scalar deltaTUniform;
    const scalar* deltaTCells;
    scalar Treact, dtMax, cTau;
    bool limiter, euler;
    OdeParams P;
    int* failed;
    int* cost;               // per cell: the ODE work of this solve (derivative evaluations, jacobians 3)
    bool exactBack = false;  // warp per cell: the back substitution on one lane (TeamOde)
};

// StandardChemistryModel::solve in one cell; w0/i0: its work arrays with
// element stride `stride`. tm: the integration spread over the lanes of L
// (TeamOde; not EulerImplicit), else one thread (ChemOde).
template <class L>
VELA_HD inline void solveCellChemT(const CellChem& A, const TeamMech* tm, const L& lanes, label cell, scalar* w0,
                                   int* i0, label stride) {
    const MechView& m = A.m;
    const int n = m.n;
    const scalar* const* Y = A.Y;
    const scalar *Tc = A.Tc, *pc = A.pc, *psi = A.psi, *rhoT = A.rhoT;
    scalar *dtChem = A.dtChem, *dtMinC = A.dtMinC, *RR = A.RR;
    const label nc = A.nc;
    const scalar* deltaTCells = A.deltaTCells;
    const scalar deltaTUniform = A.deltaTUniform, Treact = A.Treact, dtMax = A.dtMax, cTau = A.cTau;
    const bool limiter = A.limiter, euler = A.euler;
    const OdeParams& P = A.P;
    int* failed = A.failed;
    int* cost = A.cost;
    int evals = 0;
    const scalar deltaT = deltaTCells ? deltaTCells[cell] : deltaTUniform;
    auto vec = [&](label& off, label len) {
        SV v{w0 + off * stride, stride};
        off += len;
        return v;
    };
    scalar Ti = Tc[cell];
    if (!(Ti > Treact)) {
        lanes.each(n, [&](int i) { RR[static_cast<std::size_t>(i) * nc + cell] = 0; });
        lanes.one([&] {
            dtMinC[cell] = scalar(1e300);  // GREAT: no step limit from this cell
            if (cost) cost[cell] = 0;
        });
        return;
    }
    const scalar rhoi = rhoT ? rhoT[cell] : psi[cell] * pc[cell];
    const int N = n + 2;
    label off = 0;
    SV c = vec(off, euler ? n : N);
    SV c0 = vec(off, euler ? n : N);
    IV piv{i0, stride};
    lanes.each(n, [&](int i) {
        c[i] = rhoi * Y[i][cell] / m.sp[i].W;
        c0[i] = c[i];
    });
    scalar sub = dtChem[cell];
    auto integrate = [&](const auto& ode) {
        using Ode = std::decay_t<decltype(ode)>;
        if (P.solver == 0) {
            Seulex<Ode> so{ode,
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
            return odeIntegrate(so, P.maxSteps, 0, deltaT, c, sub);
        }
        Rosenbrock34<Ode> ro{ode,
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
        return odeIntegrate(ro, P.maxSteps, 0, deltaT, c, sub);
    };
    if (euler) {
        SV ew = vec(off, eulerImplicitWork(n));
        scalar timeLeft = deltaT;
        while (timeLeft > kSmall) {
            const scalar dt = eulerImplicitStep(m, c, Ti, timeLeft, sub, cTau, limiter, ew, piv);
            evals += N;
            timeLeft -= dt;
        }
    } else {
        lanes.one([&] {
            c[n] = Ti;
            c[n + 1] = pc[cell];
        });
        bool ok;
        if (tm) {
            const SV cc = vec(off, n), dc2 = vec(off, N);
            const SV w = vec(off, m.nR), terms = vec(off, tm->nTerms), tmp = vec(off, n);
            ok = integrate(TeamOde<L>{m, *tm, cc, dc2, w, terms, tmp, &evals, lanes, A.exactBack});
        } else {
            ok = integrate(ChemOde{m, vec(off, n), vec(off, N), &evals});
        }
        if (!ok) lanes.one([&] { failed[0] = 1; });
        lanes.each(n, [&](int i) { c[i] = maxS(scalar(0), c[i]); });
    }
    lanes.one([&] {
        dtMinC[cell] = sub;  // before the deltaTChemMax clamp (v1912 deltaTMin)
        dtChem[cell] = minS(sub, dtMax);
        if (cost) cost[cell] = evals;
    });
    lanes.each(n, [&](int i) { RR[static_cast<std::size_t>(i) * nc + cell] = (c[i] - c0[i]) * m.sp[i].W / deltaT; });
}

VELA_HD inline void solveCellChem(const CellChem& A, label cell, scalar* w0, int* i0, label stride) {
    solveCellChemT(A, nullptr, SerialLanes{}, cell, w0, i0, stride);
}

// ------------------------------------------------------- OpenFOAM 13 chemistry
// OpenFOAM 13's chemistryModel integrates the mass fractions, not the molar
// concentrations: one cell starts from the old-time Y, T and p, and
// EulerImplicit steps the mass-fraction system with the jacobian of
// chemistryModel::jacobian (dY/dt from the molar rates, d(dY/dt)/dY through
// dc/dY), the temperature explicitly with dT/dt = -sum_i ha_i dY_i/dt / Cp.
// The reaction rates are RR_i = rho0 (Y_i - Y0_i)/deltaT with the solver's
// old-time density. No Treact and no equilibrium rate limiter. The
// constants are OpenFOAM 13's (small = machine epsilon).

namespace {

constexpr scalar k13Small = std::numeric_limits<scalar>::epsilon();
constexpr scalar k13Great = scalar(1) / std::numeric_limits<scalar>::epsilon();
constexpr scalar k13VSmall = std::numeric_limits<scalar>::min();
constexpr scalar k13VGreat = std::numeric_limits<scalar>::max() / 10;
// sqrt(small) and sqrt(vGreat) for double and float.
constexpr scalar k13RootSmall = sizeof(scalar) == 8 ? scalar(1.4901161193847656e-08) : scalar(3.4526698e-04);
constexpr scalar k13RootVGreat = sizeof(scalar) == 8 ? scalar(4.2406901532612515e+153) : scalar(5.8335e+18);

// OpenFOAM 13's integerPow (exponentiation by squaring).
VELA_HD inline scalar integerPow13(scalar x, long e) {
    if (e == 0) return 1;
    scalar xx = e > 0 ? x : 1 / x;
    scalar y = 1;
    for (long i = e; i != 0; i /= 2) {
        if (i % 2) y *= xx;
        xx *= xx;
    }
    return y;
}

// pow(x, specieExponent): integral exponents by integerPow.
VELA_HD inline scalar powExp13(scalar x, scalar e) {
    const scalar f = std::floor(e);
    if (f == e && absS(e) < scalar(1e9)) return integerPow13(x, static_cast<long>(f));
    return std::pow(x, e);
}

// One concentration factor of Reaction::C: c^e, or 0 below small for e < 1.
VELA_HD inline scalar concFactor13(scalar c, scalar e) {
    return c >= k13Small || e >= 1 ? powExp13(maxS(c, scalar(0)), e) : scalar(0);
}

// Its derivative e c^(e - 1) (same cut-off).
VELA_HD inline scalar concDerivative13(scalar c, scalar e) {
    return c >= k13Small || e >= 1 ? e * powExp13(maxS(c, scalar(0)), e - 1) : scalar(0);
}

VELA_HD inline scalar arrhenius13(const ArrheniusCoeffs& k, scalar T) {
    scalar ak = k.A;
    if (absS(k.beta) > k13VSmall) ak *= std::pow(T, k.beta);
    if (absS(k.Ta) > k13VSmall) ak *= std::exp(-k.Ta / T);
    return ak;
}

// Kc of the reaction thermo (species::thermo::Kc with janafThermo::gStd).
VELA_HD inline scalar reactionKc13(const MechView& m, const ReactionData& R, scalar T) {
    const scalar* a = T < R.Tcommon ? R.lo : R.hi;
    const scalar gStd =
        (a[0] * (1 - std::log(T)) -
         (((a[4] / scalar(20.0) * T + a[3] / scalar(12.0)) * T + a[2] / scalar(6.0)) * T + a[1] / scalar(2.0)) * T -
         a[6]) *
            T +
        a[5];
    const scalar arg = -R.Y * gStd / (m.RR * T);
    const scalar Kp = arg < 600 ? std::exp(arg) : k13RootVGreat;
    const scalar nm = R.Y / R.W;
    if (absS(nm - k13Small) <= k13VSmall) return Kp;
    return Kp * std::pow(kPstd / (m.RR * T), nm);
}

// OpenFOAM 13's rate constants and their derivatives (reactionRate classes,
// ReversibleReaction, NonEquilibriumReversibleReaction): kf and kr of every
// rate type, dk/dT, and dk/dc where the rate depends on the concentrations
// (third-body efficiencies). The fall-off and chemically activated rates
// differentiate only their kInf or k0 factor, as OpenFOAM 13 does
// (FALL_OFF_FUNCTION_JACOBIAN false), so their dk/dc is zero.

VELA_HD inline scalar arrheniusDdT13(const ArrheniusCoeffs& k, scalar T) {
    return arrhenius13(k, T) * (k.beta + k.Ta / T) / T;
}

VELA_HD inline scalar troeF13(const ReactionData& R, scalar T, scalar Pr) {
    const scalar logPr = std::log10(maxS(Pr, k13Small));
    const scalar Fcent = (1 - R.alpha) * std::exp(-T / R.Tsss) + R.alpha * std::exp(-T / R.Ts) + std::exp(-R.Tss / T);
    const scalar logFcent = std::log10(maxS(Fcent, k13Small));
    const scalar c = scalar(-0.4) - scalar(0.67) * logFcent;
    const scalar d = scalar(0.14);
    const scalar n = scalar(0.75) - scalar(1.27) * logFcent;
    const scalar x1 = n - d * (logPr + c);
    const scalar x2 = (logPr + c) / x1;
    const scalar x3 = 1 + sqrS(x2);
    const scalar x4 = logFcent / x3;
    return std::pow(scalar(10), x4);
}

VELA_HD inline scalar sriF13(const ReactionData& R, scalar T, scalar Pr) {
    const scalar logPr = std::log10(maxS(Pr, k13Small));
    const scalar X = 1 / (1 + sqrS(logPr));
    const scalar psi = R.x[0] * std::exp(-R.x[1] / T) + std::exp(-T / R.x[2]);
    return R.x[3] * std::pow(psi, X) * std::pow(T, R.x[4]);
}

// The concentration-independent rates (Arrhenius, LandauTeller, Janev,
// powerSeries) and their temperature derivatives.
VELA_HD inline scalar simpleRate13(int rate, const ArrheniusCoeffs& k, const scalar* x, scalar T, scalar* ddT) {
    switch (rate) {
        case ReactionData::LandauTeller: {
            scalar lta = k.A;
            if (absS(k.beta) > k13VSmall) lta *= std::pow(T, k.beta);
            scalar e = 0, deriv = 0;
            if (absS(k.Ta) > k13VSmall) {
                const scalar TaT = k.Ta / T;
                e -= TaT;
                deriv += TaT;
            }
            if (absS(x[0]) > k13VSmall) {
                const scalar BT = x[0] / std::cbrt(T);
                e += BT;
                deriv -= BT / 3;
            }
            if (absS(x[1]) > k13VSmall) {
                const scalar CT = x[1] / sqrS(std::cbrt(T));
                e += CT;
                deriv -= 2 * CT / 3;
            }
            if (absS(e) > k13VSmall) lta *= std::exp(e);
            if (ddT) *ddT = lta * (k.beta + deriv) / T;
            return lta;
        }
        case ReactionData::Janev: {
            scalar lta = k.A;
            if (absS(k.beta) > k13VSmall) lta *= std::pow(T, k.beta);
            scalar e = 0;
            if (absS(k.Ta) > k13VSmall) e -= k.Ta / T;
            const scalar lnT = std::log(T);
            for (int n = 0; n < 9; ++n) e += x[n] * std::pow(lnT, scalar(n));
            scalar deriv = x[1];
            for (int n = 2; n < 9; ++n) deriv += n * x[n] * std::pow(lnT, scalar(n - 1));
            lta *= std::exp(e);
            if (ddT) *ddT = lta * (k.beta + k.Ta / T + deriv) / T;
            return lta;
        }
        case ReactionData::PowerSeries: {
            scalar lta = k.A;
            if (absS(k.beta) > k13VSmall) lta *= std::pow(T, k.beta);
            scalar e = 0, deriv = 0;
            for (int n = 0; n < 4; ++n) {
                const scalar cT = x[n] / std::pow(T, scalar(n + 1));
                e += cT;
                deriv -= (n + 1) * cT;
            }
            lta *= std::exp(e);
            if (ddT) *ddT = lta * (k.beta + deriv) / T;
            return lta;
        }
        default: {
            const scalar ak = arrhenius13(k, T);
            if (ddT) *ddT = ak * (k.beta + k.Ta / T) / T;
            return ak;
        }
    }
}

VELA_HD inline bool isFallOff13(int rate) {
    return rate >= ReactionData::Lindemann && rate <= ReactionData::ChemActSRI && rate != ReactionData::Infinite;
}

// The forward rate constant and dkf/dT (OpenFOAM 13 operator() and ddT).
VELA_HD inline scalar kf13Base(const MechView& m, const ReactionData& R, scalar T, SV c, scalar* ddT);

// kf13Base times, phaseSurfaceArrhenius, the phase's area per unit volume.
VELA_HD inline scalar kf13(const MechView& m, const ReactionData& R, scalar T, SV c, scalar* ddT) {
    const scalar k = kf13Base(m, R, T, c, ddT);
    if (R.surface < 0) return k;
    const scalar a = m.surf[R.surface][m.cell];
    if (ddT) *ddT = *ddT * a;
    return k * a;
}

VELA_HD inline scalar kf13Base(const MechView& m, const ReactionData& R, scalar T, SV c, scalar* ddT) {
    if (R.rate == ReactionData::ThirdBody) {
        const scalar M = thirdBodyM(m, R.eff, c);
        const scalar k = arrhenius13(R.k, T);
        if (ddT) *ddT = M * arrheniusDdT13(R.k, T);
        return M * k;
    }
    if (isFallOff13(R.rate)) {
        const scalar k0 = arrhenius13(R.k0, T);
        const scalar kInf = arrhenius13(R.k, T);
        const scalar M = thirdBodyM(m, R.eff, c);
        const scalar Pr = k0 / kInf * M;
        const scalar F = R.rate == ReactionData::Troe || R.rate == ReactionData::ChemActTroe ? troeF13(R, T, Pr)
                         : R.rate == ReactionData::SRI || R.rate == ReactionData::ChemActSRI ? sriF13(R, T, Pr)
                                                                                             : scalar(1);
        if (R.rate >= ReactionData::ChemActLindemann) {
            if (ddT) *ddT = arrheniusDdT13(R.k0, T) / (1 + Pr) * F;
            return k0 / (1 + Pr) * F;
        }
        if (ddT) *ddT = arrheniusDdT13(R.k, T) * (Pr / (1 + Pr)) * F;
        return kInf * (Pr / (1 + Pr)) * F;
    }
    return simpleRate13(R.rate, R.k, R.x, T, ddT);
}

// The non-equilibrium reverse rate constant (same rate type, own
// coefficients and, third-body, own efficiencies) and its dk/dT.
VELA_HD inline scalar krNonEq13(const MechView& m, const ReactionData& R, scalar T, SV c, scalar* ddT) {
    if (R.rate == ReactionData::ThirdBody) {
        const scalar M = thirdBodyM(m, R.effRev, c);
        if (ddT) *ddT = M * arrheniusDdT13(R.kRev, T);
        return M * arrhenius13(R.kRev, T);
    }
    return simpleRate13(R.rate, R.kRev, R.xRev, T, ddT);
}

VELA_HD inline scalar kr13(const MechView& m, const ReactionData& R, scalar kf, scalar T, SV c) {
    if (!R.reversible) return 0;
    if (R.nonEquilibrium) return krNonEq13(m, R, T, c, nullptr);
    return kf / maxS(reactionKc13(m, R, T), k13RootSmall);
}

// d(ln Kc)/dT of the reaction thermo (species::thermo::dKcdTbyKc).
VELA_HD inline scalar dKcdTbyKc13(const MechView& m, const ReactionData& R, scalar T) {
    const scalar* a = T < R.Tcommon ? R.lo : R.hi;
    const scalar s = (((a[4] / scalar(4.0) * T + a[3] / scalar(3.0)) * T + a[2] / scalar(2.0)) * T + a[1]) * T +
                     a[0] * std::log(T) + a[6];
    const scalar gStd =
        (a[0] * (1 - std::log(T)) -
         (((a[4] / scalar(20.0) * T + a[3] / scalar(12.0)) * T + a[2] / scalar(6.0)) * T + a[1] / scalar(2.0)) * T -
         a[6]) *
            T +
        a[5];
    const scalar d = (s + gStd / T) * R.Y / (m.RR * T);
    const scalar nm = R.Y / R.W;
    if (absS(nm - k13Small) <= k13VSmall) return d;
    return d - nm / T;
}

VELA_HD inline scalar dkrdT13(const MechView& m, const ReactionData& R, scalar T, SV c, scalar dkfdT, scalar kr) {
    if (!R.reversible) return 0;
    if (R.nonEquilibrium) {
        scalar d = 0;
        krNonEq13(m, R, T, c, &d);
        return d;
    }
    const scalar Kc = maxS(reactionKc13(m, R, T), k13RootSmall);
    return dkfdT / Kc - (Kc > k13RootSmall ? kr * dKcdTbyKc13(m, R, T) : scalar(0));
}

// Whether kf or kr depends on the concentrations with a non-zero
// derivative: third-body rates (the fall-off forms differentiate only
// kInf or k0, which do not).
VELA_HD inline bool hasDkdc13(const ReactionData& R) { return R.rate == ReactionData::ThirdBody; }

// The concentration derivatives of kf and kr times the forward and reverse
// concentration products: dw/dc_j = dkf/dc_j Cf - dkr/dc_j Cr.
VELA_HD inline scalar dwdc13(const MechView& m, const ReactionData& R, int j, scalar T, scalar Cf, scalar Cr) {
    const scalar dkfdc = m.eff[R.eff + j] * arrhenius13(R.k, T);
    scalar dkrdc = 0;
    if (R.reversible) {
        if (R.nonEquilibrium)
            dkrdc = m.eff[R.effRev + j] * arrhenius13(R.kRev, T);
        else
            dkrdc = dkfdc / maxS(reactionKc13(m, R, T), k13RootSmall);
    }
    return dkfdc * Cf - dkrdc * Cr;
}

VELA_HD inline void concProducts13(const ReactionData& R, SV c, scalar& Cf, scalar& Cr) {
    Cf = 1;
    Cr = 1;
    for (int i = 0; i < R.nl; ++i) Cf *= concFactor13(c[R.lhs[i].index], R.lhs[i].exponent);
    for (int i = 0; i < R.nr; ++i) Cr *= concFactor13(c[R.rhs[i].index], R.rhs[i].exponent);
}

// The reduced mechanism of TDAC (chemistryReductionMethod): the active
// species (simplified <-> complete indices), the disabled reactions and the
// complete mass fractions, whose inactive entries stay fixed. nullptr: the
// complete mechanism.
struct Red13 {
    int ns;        // active species
    IV disabled;   // per reaction
    IV s2c;        // simplified -> complete
    IV c2s;        // complete -> simplified (-1: inactive)
    SV Ycomplete;  // the complete mass fractions
};

VELA_HD inline int redIndex13(const Red13* rd, int si) { return rd ? rd->c2s[si] : si; }
VELA_HD inline int redSpecie13(const Red13* rd, int i) { return rd ? rd->s2c[i] : i; }

// Reaction::dNdtByV of every (enabled) reaction at the clipped temperature.
VELA_HD inline void dNdtByV13(const MechView& m, SV c, scalar T, SV dNdt, const Red13* rd = nullptr) {
    for (int r = 0; r < m.nR; ++r) {
        if (rd && rd->disabled[r]) continue;
        const ReactionData& R = m.R[r];
        const scalar Tc = minS(maxS(T, R.TlowR), R.ThighR);
        const scalar kf = kf13(m, R, Tc, c, nullptr);
        const scalar kr = kr13(m, R, kf, Tc, c);
        scalar Cf, Cr;
        concProducts13(R, c, Cf, Cr);
        const scalar omega = kf * Cf - kr * Cr;
        for (int i = 0; i < R.nl; ++i) dNdt[redIndex13(rd, R.lhs[i].index)] -= R.lhs[i].stoich * omega;
        for (int i = 0; i < R.nr; ++i) dNdt[redIndex13(rd, R.rhs[i].index)] += R.rhs[i].stoich * omega;
    }
}

// Reaction::ddNdtByVdcTp of every (enabled) reaction: dNdtByV and its
// derivatives (N x N, row-major, N = active species + 2; the temperature
// column is N - 2) at the unclipped temperature.
VELA_HD inline void ddNdtByVdcTp13(const MechView& m, SV c, scalar T, SV dNdt, SV D, int N, const Red13* rd = nullptr) {
    const int n = m.n, Tsi = N - 2;
    for (int r = 0; r < m.nR; ++r) {
        if (rd && rd->disabled[r]) continue;
        const ReactionData& R = m.R[r];
        scalar dkfdT = 0;
        const scalar kf = kf13(m, R, T, c, &dkfdT);
        const scalar kr = kr13(m, R, kf, T, c);
        scalar Cf, Cr;
        concProducts13(R, c, Cf, Cr);
        const scalar omega = kf * Cf - kr * Cr;
        for (int i = 0; i < R.nl; ++i) dNdt[redIndex13(rd, R.lhs[i].index)] -= R.lhs[i].stoich * omega;
        for (int i = 0; i < R.nr; ++i) dNdt[redIndex13(rd, R.rhs[i].index)] += R.rhs[i].stoich * omega;
        for (int j = 0; j < R.nl; ++j) {
            const int sj = redIndex13(rd, R.lhs[j].index);
            scalar d = 1;
            for (int i = 0; i < R.nl; ++i) {
                const scalar ci = c[R.lhs[i].index], el = R.lhs[i].exponent;
                d *= i == j ? concDerivative13(ci, el) : concFactor13(ci, el);
            }
            for (int i = 0; i < R.nl; ++i) D[redIndex13(rd, R.lhs[i].index) * N + sj] -= R.lhs[i].stoich * kf * d;
            for (int i = 0; i < R.nr; ++i) D[redIndex13(rd, R.rhs[i].index) * N + sj] += R.rhs[i].stoich * kf * d;
        }
        for (int j = 0; j < R.nr; ++j) {
            const int sj = redIndex13(rd, R.rhs[j].index);
            scalar d = 1;
            for (int i = 0; i < R.nr; ++i) {
                const scalar ci = c[R.rhs[i].index], er = R.rhs[i].exponent;
                d *= i == j ? concDerivative13(ci, er) : concFactor13(ci, er);
            }
            for (int i = 0; i < R.nl; ++i) D[redIndex13(rd, R.lhs[i].index) * N + sj] += R.lhs[i].stoich * kr * d;
            for (int i = 0; i < R.nr; ++i) D[redIndex13(rd, R.rhs[i].index) * N + sj] -= R.rhs[i].stoich * kr * d;
        }
        {
            const scalar dkrdT = dkrdT13(m, R, T, c, dkfdT, kr);
            const scalar dwdT = dkfdT * Cf - dkrdT * Cr;
            for (int i = 0; i < R.nl; ++i) D[redIndex13(rd, R.lhs[i].index) * N + Tsi] -= R.lhs[i].stoich * dwdT;
            for (int i = 0; i < R.nr; ++i) D[redIndex13(rd, R.rhs[i].index) * N + Tsi] += R.rhs[i].stoich * dwdT;
        }
        if (hasDkdc13(R)) {
            for (int j = 0; j < n; ++j) {
                const int sj = redIndex13(rd, j);
                if (sj < 0) continue;
                const scalar dwdc = dwdc13(m, R, j, T, Cf, Cr);
                for (int i = 0; i < R.nl; ++i) D[redIndex13(rd, R.lhs[i].index) * N + sj] -= R.lhs[i].stoich * dwdc;
                for (int i = 0; i < R.nr; ++i) D[redIndex13(rd, R.rhs[i].index) * N + sj] += R.rhs[i].stoich * dwdc;
            }
        }
    }
}

// Reaction::omega: the forward and reverse rates, kf and kr at the
// temperature clipped to the reaction's range.
VELA_HD inline scalar omega13(const MechView& m, const ReactionData& R, scalar T, SV c, scalar& wf, scalar& wr) {
    const scalar Tc = minS(maxS(T, R.TlowR), R.ThighR);
    const scalar kf = kf13(m, R, Tc, c, nullptr);
    const scalar kr = kr13(m, R, kf, Tc, c);
    scalar Cf, Cr;
    concProducts13(R, c, Cf, Cr);
    wf = kf * Cf;
    wr = kr * Cr;
    return wf - wr;
}

// The complete mass fractions of the state y (active species, T, p): y's
// (clipped at 0) and, for inactive species, the fixed ones.
VELA_HD inline void completeY13(const MechView& m, SV y, SV Y, const Red13* rd) {
    if (rd) {
        for (int i = 0; i < m.n; ++i) Y[i] = rd->Ycomplete[i];
        for (int i = 0; i < rd->ns; ++i) Y[rd->s2c[i]] = maxS(y[i], scalar(0));
    } else {
        for (int i = 0; i < m.n; ++i) Y[i] = maxS(y[i], scalar(0));
    }
}

// chemistryModel::derivatives: dY/dt, dT/dt (and dp/dt = 0) of the
// mass-fraction system y = (Y, T, p) of the active species, with the rates
// at the clipped temperatures. Scratch: c, Y (complete).
VELA_HD inline void derivatives13(const MechView& m, SV y, SV c, SV Y, SV dYTpdt, const Red13* rd = nullptr) {
    const int n = m.n, ns = rd ? rd->ns : n;
    completeY13(m, y, Y, rd);
    const scalar T = y[ns], p = y[ns + 1];
    scalar rhoM = 0;
    for (int i = 0; i < n; ++i) rhoM += Y[i] / (p / (m.sp[i].R * T));
    rhoM = 1 / rhoM;
    for (int i = 0; i < n; ++i) c[i] = rhoM / m.sp[i].W * Y[i];
    for (int i = 0; i < ns + 2; ++i) dYTpdt[i] = 0;
    dNdtByV13(m, c, T, dYTpdt, rd);
    for (int i = 0; i < ns; ++i) dYTpdt[i] *= m.sp[redSpecie13(rd, i)].W / rhoM;
    scalar CpM = 0;
    for (int i = 0; i < n; ++i) CpM += Y[i] * m.sp[i].janafCp(T);
    scalar dTdt = 0;
    for (int i = 0; i < ns; ++i) dTdt -= dYTpdt[i] * m.sp[redSpecie13(rd, i)].janafHa(T);
    dYTpdt[ns] = dTdt / CpM;
    dYTpdt[ns + 1] = 0;
}

VELA_HD inline scalar janafDCpdT13(const ThermoProperties& s, scalar T) {
    const scalar* a = s.janafCoeffs(T);
    return ((4 * a[4] * T + 3 * a[3]) * T + 2 * a[2]) * T + a[1];
}

// chemistryModel::jacobian: dYTpdt and J (N x N, N = active species + 2,
// row-major) at y. Scratch: Y, c, v, ha, Cp (complete), row (N).
VELA_HD inline void jacobianFull13(const MechView& m, SV y, bool exact, SV Y, SV c, SV v, SV ha, SV Cp, SV row,
                                   SV dYTpdt, SV J, const Red13* rd = nullptr) {
    const int n = m.n, ns = rd ? rd->ns : n, N = ns + 2;
    completeY13(m, y, Y, rd);
    const scalar T = y[ns], p = y[ns + 1];
    for (int i = 0; i < n; ++i) v[i] = 1 / (p / (m.sp[i].R * T));
    scalar rhoM = 0;
    for (int i = 0; i < n; ++i) rhoM += Y[i] * v[i];
    rhoM = 1 / rhoM;
    for (int i = 0; i < n; ++i) c[i] = rhoM / m.sp[i].W * Y[i];
    // perfectGas alphav = 1/T.
    scalar alphavM = 0;
    for (int i = 0; i < n; ++i) alphavM += Y[i] * rhoM * v[i] * (1 / T);
    for (int i = 0; i < N; ++i) dYTpdt[i] = 0;
    for (int i = 0; i < N * N; ++i) J[i] = 0;
    ddNdtByVdcTp13(m, c, T, dYTpdt, J, N, rd);
    // dN/dt/V -> dY/dt; row by row in place (the row's molar derivatives are
    // all read before it is overwritten).
    for (int i = 0; i < ns; ++i) {
        const scalar WiByrhoM = m.sp[redSpecie13(rd, i)].W / rhoM;
        dYTpdt[i] *= WiByrhoM;
        const scalar dYidt = dYTpdt[i];
        for (int j = 0; j < ns; ++j) {
            const int sj = redSpecie13(rd, j);
            scalar d = 0;
            if (exact) {
                for (int k = 0; k < ns; ++k) {
                    const int sk = redSpecie13(rd, k);
                    const scalar dckdYj = rhoM / m.sp[sk].W * ((k == j) - rhoM * v[sj] * Y[sk]);
                    d += J[i * N + k] * dckdYj;
                }
            } else {
                d = J[i * N + j] * (rhoM / m.sp[sj].W);
            }
            row[j] = WiByrhoM * d + rhoM * v[sj] * dYidt;
        }
        scalar ddNidtByVdT = J[i * N + ns];
        for (int j = 0; j < ns; ++j) ddNidtByVdT -= J[i * N + j] * c[redSpecie13(rd, j)] * alphavM;
        for (int j = 0; j < ns; ++j) J[i * N + j] = row[j];
        J[i * N + ns] = WiByrhoM * ddNidtByVdT + alphavM * dYidt;
        J[i * N + ns + 1] = 0;
    }
    scalar CpM = 0, dCpMdT = 0;
    for (int i = 0; i < n; ++i) {
        Cp[i] = m.sp[i].janafCp(T);
        CpM += Y[i] * Cp[i];
        dCpMdT += Y[i] * janafDCpdT13(m.sp[i], T);
    }
    scalar dTdt = 0;
    for (int i = 0; i < ns; ++i) {
        const int si = redSpecie13(rd, i);
        ha[si] = m.sp[si].janafHa(T);
        dTdt -= dYTpdt[i] * ha[si];
    }
    dTdt /= CpM;
    dYTpdt[ns] = dTdt;
    dYTpdt[ns + 1] = 0;
    for (int i = 0; i < ns; ++i) {
        scalar d = 0;
        for (int j = 0; j < ns; ++j) d -= J[j * N + i] * ha[redSpecie13(rd, j)];
        d -= Cp[redSpecie13(rd, i)] * dTdt;
        d /= CpM;
        J[ns * N + i] = d;
    }
    scalar ddTdtdT = 0;
    for (int i = 0; i < ns; ++i) {
        const int si = redSpecie13(rd, i);
        ddTdtdT -= dYTpdt[i] * Cp[si] + J[i * N + ns] * ha[si];
    }
    ddTdtdT -= dTdt * dCpMdT;
    ddTdtdT /= CpM;
    J[ns * N + ns] = ddTdtdT;
    J[ns * N + ns + 1] = 0;
    for (int i = 0; i < N; ++i) J[(ns + 1) * N + i] = 0;
}

// Work of jacobianFull13: Y, c, v, ha, Cp (5 n) and row (N).
VELA_HD inline label jacobian13Work(int n) { return 5 * static_cast<label>(n) + (n + 2); }

// The OpenFOAM 13 chemistry ODE system on y = (Y, T, p) for the integrators
// (chemistryModel::derivatives / jacobian; OpenFOAM passes dYTpdt where an
// integrator expects df/dx).
struct ChemOde13 {
    MechView m;
    bool exact;
    SV Y, c, v, ha, Cp, row;
    const Red13* rd = nullptr;  // TDAC's reduced mechanism
    static constexpr scalar kSmallC = k13Small;
    static constexpr scalar kGreatC = k13Great;

    VELA_HD int nEqns() const { return (rd ? rd->ns : m.n) + 2; }
    template <class G>
    VELA_HD void each(int n, G&& g) const {
        SerialLanes{}.each(n, g);
    }
    VELA_HD void lu(SV a, int mm, IV piv, SV vv) const { luDecompose(a, mm, piv, vv, k13Small); }
    VELA_HD void backsub(SV a, int mm, IV piv, SV b) const { luBacksubstitute(a, mm, piv, b); }
    VELA_HD void derivatives(SV y, SV dydx) const { derivatives13(m, y, c, Y, dydx, rd); }
    VELA_HD void jacobian(SV y, SV dfdx, SV dfdy) const {
        jacobianFull13(m, y, exact, Y, c, v, ha, Cp, row, dfdx, dfdy, rd);
    }
};

// EulerImplicit::solve: one step over min(deltaT, cTauChem tMin) from Y;
// returns the step and sets subDeltaT. Work: see eulerImplicit13Work.
VELA_HD inline label eulerImplicit13Work(int n) {
    const label N = n + 2;
    // eulerImplicitStep13: Yj c v ha Cp (5 n) row R cTp (3 N) J (N N) src vv
    // (2 n) E (n n).
    return 5 * static_cast<label>(n) + 3 * N + N * N + 2 * static_cast<label>(n) + static_cast<label>(n) * n;
}

VELA_HD inline scalar eulerImplicitStep13(const MechView& m, SV Y, scalar p, scalar& T, scalar deltaT,
                                          scalar& subDeltaT, scalar cTauChem, bool exact, SV work, IV piv,
                                          const Red13* rd = nullptr) {
    const int n = rd ? rd->ns : m.n, N = n + 2;
    const label ln = n, lN = N, lc = m.n;
    label off = 0;
    auto vec = [&](label len) {
        SV s{work.p + off * work.s, work.s};
        off += len;
        return s;
    };
    SV Yj = vec(lc), c = vec(lc), v = vec(lc), ha = vec(lc), Cp = vec(lc), row = vec(lN);
    SV R = vec(lN), J = vec(lN * lN), cTp = vec(lN), src = vec(ln), E = vec(ln * ln), vv = vec(ln);
    for (int i = 0; i < n; ++i) cTp[i] = maxS(scalar(0), Y[i]);
    cTp[n] = T;
    cTp[n + 1] = p;
    // The jacobian clips OpenFOAM's complete Y_, which is the solver's
    // composition without reduction (so its total below is that of the
    // clipped fractions) but not with it (the reduced copy keeps its values).
    scalar cTot = 0;
    if (rd) {
        for (int i = 0; i < n; ++i) cTot += Y[i];
    }
    jacobianFull13(m, cTp, exact, Yj, c, v, ha, Cp, row, R, J, rd);
    if (!rd) {
        for (int i = 0; i < n; ++i) Y[i] = cTp[i];
        for (int i = 0; i < n; ++i) cTot += Y[i];
    }
    scalar tMin = k13Great;
    for (int i = 0; i < n; ++i) {
        if (R[i] < -k13Small)
            tMin = minS(tMin, -(cTp[i] + k13Small) / R[i]);
        else
            tMin = minS(tMin, maxS(cTot - cTp[i], scalar(1e-5)) / maxS(R[i], k13Small));
    }
    subDeltaT = cTauChem * tMin;
    deltaT = minS(deltaT, subDeltaT);
    // E = 1/deltaT - J; source = R + E cTp (the diagonal first, then the
    // others in order).
    for (int i = 0; i < n; ++i) {
        const scalar Eii = 1 / deltaT - J[i * N + i];
        E[i * n + i] = Eii;
        scalar s = R[i] + Eii * cTp[i];
        for (int j = 0; j < n; ++j) {
            if (i != j) {
                E[i * n + j] = -J[i * N + j];
                s += E[i * n + j] * cTp[j];
            }
        }
        src[i] = s;
    }
    luDecompose(E, n, piv, vv, k13Small);
    luBacksubstitute(E, n, piv, src);
    for (int i = 0; i < n; ++i) Y[i] = maxS(scalar(0), src[i]);
    T += deltaT * R[n];
    return deltaT;
}

struct CellChem13 {
    MechView m;
    const scalar* const* Y;  // the cells' mass fractions (old time = current here)
    const scalar *T0, *p0, *rho0;
    scalar *dtChem, *dtMinC, *RR;
    label nc;
    scalar deltaTUniform;
    const scalar* deltaTCells;
    scalar dtMax, cTau;
    bool exact;
    bool ode;  // ode (seulex) instead of EulerImplicit
    OdeParams P;
    int* failed;
};

// Work of one cell: Y (n) and the solver's.
VELA_HD inline label cellChem13Work(int n, bool ode) {
    const label N = n + 2;
    return ode ? N + seulexWork(static_cast<int>(N)) + jacobian13Work(n) : n + eulerImplicit13Work(n);
}

// chemistryModel::solve in one cell.
VELA_HD inline void solveCellChem13(const CellChem13& A, label cell, scalar* w0, int* i0, label stride) {
    MechView m = A.m;
    m.cell = cell;
    const int n = m.n, N = n + 2;
    const scalar deltaT = A.deltaTCells ? A.deltaTCells[cell] : A.deltaTUniform;
    label off = 0;
    auto vec = [&](label len) {
        SV s{w0 + off * stride, stride};
        off += len;
        return s;
    };
    IV piv{i0, stride};
    SV Y = vec(A.ode ? N : n);
    for (int i = 0; i < n; ++i) Y[i] = A.Y[i][cell];
    scalar T = A.T0[cell];
    const scalar p = A.p0[cell];
    scalar sub = A.dtChem[cell];
    if (A.ode) {
        // ode::solve integrates the whole step at once (the loop of
        // chemistryModel::solve runs once).
        Y[n] = T;
        Y[n + 1] = p;
        const ChemOde13 ode{m, A.exact, vec(n), vec(n), vec(n), vec(n), vec(n), vec(N), nullptr};
        Seulex<ChemOde13> so{ode,
                             A.P,
                             vec(N),
                             vec(N),
                             vec(N),
                             vec(N),
                             vec(N),
                             vec(N),
                             vec(N),
                             vec(N),
                             vec(static_cast<label>(kSeulexKMax) * N),
                             vec(static_cast<label>(N) * N),
                             vec(static_cast<label>(N) * N),
                             piv};
        so.init();
        if (deltaT > k13Small) {
            if (!odeIntegrate(so, A.P.maxSteps, 0, deltaT, Y, sub)) A.failed[0] = 1;
            for (int i = 0; i < n; ++i) Y[i] = maxS(scalar(0), Y[i]);
        }
    } else {
        SV work = vec(eulerImplicit13Work(n));
        scalar timeLeft = deltaT;
        while (timeLeft > k13Small) {
            const scalar dt = eulerImplicitStep13(m, Y, p, T, timeLeft, sub, A.cTau, A.exact, work, piv);
            timeLeft -= dt;
        }
    }
    A.dtMinC[cell] = sub;
    A.dtChem[cell] = minS(sub, A.dtMax);
    const scalar rho0 = A.rho0[cell];
    for (int i = 0; i < n; ++i) A.RR[static_cast<std::size_t>(i) * A.nc + cell] = rho0 * (Y[i] - A.Y[i][cell]) / deltaT;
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

Chemistry::~Chemistry() {
    const double sum = tableSeconds_[0] + tableSeconds_[1] + tableSeconds_[2] + tableSeconds_[3];
    if (sum <= 0 || !std::getenv("VELA_PROFILE")) return;
    const double st = timeSteps_ > 0 ? 1e3 / static_cast<double>(timeSteps_) : 0;
    std::printf(
        "Chemistry table (VELA_PROFILE, ms per solve): copies in %.3g, lookups %.3g, solves and growth %.3g, "
        "copies out %.3g; %ld solves, %.4g%% of the cells retrieved\n",
        st * tableSeconds_[0], st * tableSeconds_[1], st * tableSeconds_[2], st * tableSeconds_[3],
        static_cast<long>(timeSteps_), tableLookups_ > 0 ? 100.0 * tableHits_ / tableLookups_ : 0.0);
}

Chemistry::Chemistry(const fv::FvContext& ctx, const FluidThermo& thermo, const ChemistrySettings& settings)
    : thermo_(thermo), settings_(settings) {
    const ThermoSettings& ts = thermo.settings();
    if (ts.mixture != "reactingMixture")
        io::refuse("thermophysicalProperties", ts.file + ": chemistry needs mixture reactingMixture");
    nSpecie_ = static_cast<int>(ts.species.size());
    for (const ThermoProperties& p : ts.speciesProps)
        if (p.capacity != ThermoProperties::janaf)
            io::refuse("thermophysicalProperties", ts.file + ": chemistry needs janaf thermo");
    const Mechanism mech = readReactions(ts.reactions, ts.species, ts.speciesProps, settings.of13);
    for (const ReactionData& r : mech.reactions)
        if (r.rate == ReactionData::Infinite)
            io::refuse("reactions", ts.file +
                                        ": an irreversibleinfiniteReaction in a chemistry model (it is for "
                                        "singleStepReactingMixture's combustion models)");
    if (settings.of13) {
        // The specific volumes and densities of the OpenFOAM 13 jacobian
        // are perfectGas.
        for (const ReactionData& r : mech.reactions)
            if (r.rate == ReactionData::LangmuirHinshelwood)
                io::refuse("reactions", ts.file +
                                            ": LangmuirHinshelwood reactions with OpenFOAM 13 chemistry are not "
                                            "supported yet");
        for (const ThermoProperties& p : ts.speciesProps)
            if (p.eos != ThermoProperties::perfectGas)
                io::refuse("thermophysicalProperties",
                           ts.file + ": OpenFOAM 13 chemistry needs equationOfState perfectGas yet");
    }
    if (!mech.surfacePhases.empty() && settings.tdac)
        io::refuse("chemistryProperties", ts.file + ": phaseSurfaceArrhenius reactions with TDAC are not supported");
    surfacePhases_ = mech.surfacePhases;
    surfaceAreaHost_.assign(surfacePhases_.size(), nullptr);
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
                throw std::runtime_error(
                    "chemistryProperties: " + std::to_string(settings.initialSet.size() - initialSet_.size()) +
                    " species in the initial set are not in the mechanism");
            active_.assign(static_cast<std::size_t>(nSpecie_), 0);
        }
    }
    buildGathers(mech);
}

void Chemistry::syncActive() {
    // OpenFOAM's syncSpeciesActive: a specie active on any process is active
    // on all of them, so every process solves the same species equations.
    if (active_.empty() || parallel::nRanks() < 2) return;
    std::vector<scalar> a(active_.begin(), active_.end());
    parallel::max(a.data(), static_cast<int>(a.size()));
    for (std::size_t i = 0; i < a.size(); ++i) active_[i] = a[i] > 0 ? 1 : 0;
}

void Chemistry::buildGathers(const Mechanism& mech) {
    // Replays omegaAll's and ChemOde::jacobian's scatter loops, keeping each
    // target's terms in the order the one-thread code adds them.
    const int n = nSpecie_, N = n + 2;
    const std::vector<ReactionData>& R = mech.reactions;
    std::vector<std::vector<ChemGatherItem>> sp(static_cast<std::size_t>(n));
    std::vector<int> termStart(1, 0);
    std::vector<int> pos;  // entries in order of first use
    std::vector<std::vector<ChemGatherItem>> items;
    std::vector<int> slot(static_cast<std::size_t>(N) * N, -1);
    auto add = [&](int row, int col, int term, int neg, scalar st) {
        int& e = slot[static_cast<std::size_t>(row) * N + col];
        if (e < 0) {
            e = static_cast<int>(pos.size());
            pos.push_back(row * N + col);
            items.emplace_back();
        }
        items[static_cast<std::size_t>(e)].push_back(ChemGatherItem{term, neg, st});
    };
    for (std::size_t r = 0; r < R.size(); ++r) {
        const ReactionData& d = R[r];
        for (int k = 0; k < d.nl; ++k)
            sp[static_cast<std::size_t>(d.lhs[k].index)].push_back(ChemGatherItem{int(r), 1, d.lhs[k].stoich});
        for (int k = 0; k < d.nr; ++k)
            sp[static_cast<std::size_t>(d.rhs[k].index)].push_back(ChemGatherItem{int(r), 0, d.rhs[k].stoich});
        const int o = termStart.back();
        for (int j = 0; j < d.nl; ++j) {
            const int sj = d.lhs[j].index;
            for (int i = 0; i < d.nl; ++i) add(d.lhs[i].index, sj, o + j, 1, d.lhs[i].stoich);
            for (int i = 0; i < d.nr; ++i) add(d.rhs[i].index, sj, o + j, 0, d.rhs[i].stoich);
        }
        for (int j = 0; j < d.nr; ++j) {
            const int sj = d.rhs[j].index;
            for (int i = 0; i < d.nl; ++i) add(d.lhs[i].index, sj, o + d.nl + j, 0, d.lhs[i].stoich);
            for (int i = 0; i < d.nr; ++i) add(d.rhs[i].index, sj, o + d.nl + j, 1, d.rhs[i].stoich);
        }
        termStart.push_back(o + d.nl + d.nr);
    }
    nTerms_ = termStart.back();
    std::vector<int> spStart(1, 0), entryStart(1, 0);
    std::vector<ChemGatherItem> spItems, entryItems;
    for (const auto& v : sp) {
        spItems.insert(spItems.end(), v.begin(), v.end());
        spStart.push_back(static_cast<int>(spItems.size()));
    }
    for (const auto& v : items) {
        entryItems.insert(entryItems.end(), v.begin(), v.end());
        entryStart.push_back(static_cast<int>(entryItems.size()));
    }
    auto put = [](auto& a, const auto& v) {
        if (!v.empty()) a.assign(v);
    };
    put(spStart_, spStart);
    put(spItems_, spItems);
    put(termStart_, termStart);
    put(entryPos_, pos);
    put(entryStart_, entryStart);
    put(entryItems_, entryItems);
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

void Chemistry::solveFoundation(scalar deltaTUniform, const scalar* deltaTCells, const scalar* rho0, const scalar* p0) {
    if (!settings_.on) return;
    if (settings_.tdac) {
        if (settings_.tabulation) {
            solveTdac13(deltaTUniform, deltaTCells, rho0, p0);
        } else {
            ++timeSteps_;
            std::fill(tabulationResults_.begin(), tabulationResults_.end(), scalar(2));
            solveReduced(deltaTUniform, deltaTCells, rho0, p0);
        }
        syncActive();
        return;
    }
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant()),
               nullptr,
               0,
               settings_.minKc};
    if (!surfacePhases_.empty()) {
        for (std::size_t k = 0; k < surfacePhases_.size(); ++k)
            if (!surfaceAreaHost_[k])
                throw std::runtime_error("chemistry: no surface area for phase " + surfacePhases_[k] +
                                         " (phaseSurfaceArrhenius)");
        surfaceArea_.assign(surfaceAreaHost_);
        m.surf = surfaceArea_.data();
    }
    const label nc = nCells_;
    if (dtMin_.size() != nc) dtMin_ = Array<scalar>(nc);
    const ChemistrySettings& s = settings_;
    const bool ode13 = s.solver == "ode";
    const OdeParams P{0, s.absTol, s.relTol, s.maxSteps, s.safeScale, s.alphaInc, s.alphaDec, s.minScale, s.maxScale};
    if (ode13) {
        int* failed = failed_.data();
        parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
    }
    const CellChem13 A{m,
                       mv.Yc,
                       thermo_.T().internal().data(),
                       p0,
                       rho0,
                       deltaTChem_.data(),
                       dtMin_.data(),
                       RR_.data(),
                       nc,
                       deltaTUniform,
                       deltaTCells,
                       settings_.deltaTChemMax,
                       settings_.cTauChem,
                       settings_.exactJacobian,
                       ode13,
                       P,
                       failed_.data()};
    const label nScalar = cellChem13Work(n, ode13), nInt = n + 2;
    const label budget = static_cast<label>((std::size_t(256) << 20) / (sizeof(scalar) * std::size_t(nScalar)));
    const label chunk = std::max<label>(1, std::min<label>(nc, budget));
    if (work_.size() != chunk * nScalar) work_ = Array<scalar>(chunk * nScalar);
    if (iwork_.size() != chunk * nInt) iwork_ = Array<int>(chunk * nInt);
    scalar* work = work_.data();
    int* iwork = iwork_.data();
    for (label base = 0; base < nc; base += chunk) {
        const label count = std::min<label>(chunk, nc - base);
        parallel_for(
            count, VELA_LAMBDA(label t) {
#if defined(VELA_ENABLE_CUDA)
                solveCellChem13(A, base + t, work + t, iwork + t, chunk);
#else
                solveCellChem13(A, base + t, work + t * nScalar, iwork + t * nInt, 1);
#endif
            });
    }
    if (ode13 && failed_.toHost()[0])
        throw std::runtime_error(
            "chemistry: the ODE solver seulex did not reach the end of the time step within "
            "maxSteps " +
            std::to_string(s.maxSteps) + " steps in some cell");
}

void Chemistry::setSurfaceArea(std::size_t slot, const scalar* Av) { surfaceAreaHost_.at(slot) = Av; }

void Chemistry::solve(const scalar* deltaTCells) { solveImpl(0, deltaTCells); }

scalar Chemistry::deltaTMin() const {
    scalar m = std::numeric_limits<scalar>::max();
    if (!settings_.on || dtMin_.size() == 0) return m;
    for (scalar v : dtMin_.toHost()) m = v < m ? v : m;
    return m;
}

scalar Chemistry::deltaTChem(label cell) const { return deltaTChem_.toHost()[static_cast<std::size_t>(cell)]; }

scalar Chemistry::minDeltaTChem() const {
    const std::vector<scalar> d = deltaTChem_.toHost();
    scalar m = std::numeric_limits<scalar>::max();
    for (const scalar v : d) m = std::min(m, v);
    return m;
}

namespace {
bool chemHostEnabled();
double envDouble(const char* name, double def);
int chemWarpMode(int nSpecie);
}  // namespace

void Chemistry::solveImpl(scalar deltaTUniform, const scalar* deltaTCells) {
    if (!settings_.on) return;
    if (settings_.tdac) {
        solveTdac(deltaTUniform, deltaTCells);
        syncActive();
        return;
    }
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant()),
               nullptr,
               0,
               settings_.minKc};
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
    // Warp per cell (opt-in): a cell's ODE work spread over the 32 lanes of a
    // warp, for mechanisms whose cells all cost alike (no few stiff cells).
    // 1: the back substitutions on one lane in the one-thread order, so the
    // results are those of the one-thread integrator; 2: everything over the
    // lanes (round-off differences from the one-thread integrator, which an
    // adaptive ODE solver amplifies up to its tolerance). A100, GRI-Mech
    // counterFlowFlame2D (53 species, 4000 cells): 89.6 ms/step without,
    // 47.1 with 1, 45.0 with 2; aachenBomb (5 species): 82 without, 124 with.
    const int warpOpt = chemWarpMode(n);
    const bool warp = warpOpt > 0 && !euler;
    if (warp) nScalar += teamOdeWork(n, static_cast<int>(reactions_.size()), nTerms_);
    const TeamMech tm{spStart_.data(),  spItems_.data(),    termStart_.data(),  static_cast<int>(entryPos_.size()),
                      entryPos_.data(), entryStart_.data(), entryItems_.data(), nTerms_};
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
    if (cost_.size() != nc) {
        cost_ = Array<int>(nc);
        int* cd = cost_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { cd[c] = 0; });
    }
    const CellChem A{
        m,           Y,      Tc,    pc,   psi,     rhoT,  dtChem, dtMinC, RR,           nc,          deltaTUniform,
        deltaTCells, Treact, dtMax, cTau, limiter, euler, P,      failed, cost_.data(), warpOpt == 1};

    // The few stiff cells (near a flame or a spray) take thousands of times
    // the ODE work of the rest, and one GPU thread runs them tens of times
    // slower than a CPU core: they alone would set the kernel's time. So
    // the costliest cells of the last solve run on the host, overlapped
    // with the kernel (hostChemistryCells). Deterministic: the choice
    // depends only on the work counts.
    const std::vector<label> hostCells = hostChemistryCells(nc);
    static const bool report = envDouble("VELA_CHEM_HOST_REPORT", 0) > 0;
    if (report && !costHost_.empty()) {
        long long total = 0, onHost = 0;
        int maxCost = 0;
        for (int c : costHost_) {
            total += c;
            maxCost = std::max(maxCost, c);
        }
        for (label c : hostCells) onHost += costHost_[static_cast<std::size_t>(c)];
        std::fprintf(stderr, "chemistry host cells: %ld of %ld (work %lld of %lld, max %d)\n",
                     static_cast<long>(hostCells.size()), static_cast<long>(nc), onHost, total, maxCost);
    }
    const unsigned char* skip = nullptr;
    if (!hostCells.empty()) {
        std::vector<unsigned char> mask(static_cast<std::size_t>(nc), 0);
        for (label c : hostCells) mask[static_cast<std::size_t>(c)] = 1;
        skip_.assign(mask);
        skip = skip_.data();
        startHostChemistry(&A, hostCells, deltaTCells, nScalar, nInt);  // copies the inputs to the host
    }

    for (label base = 0; base < nc; base += chunk) {
        const label count = std::min<label>(chunk, nc - base);
        if (warp) {
#if defined(VELA_ENABLE_CUDA)
            constexpr label lanesPerCell = 32;
#else
            constexpr label lanesPerCell = 1;
#endif
            parallel_for(
                count * lanesPerCell, VELA_LAMBDA(label t) {
                    const label local = t / lanesPerCell, cell = base + local;
                    if (skip && skip[cell]) return;
                    solveCellChemT(A, &tm, WarpLanes{}, cell, work + local * nScalar, iwork + local * nInt, 1);
                });
            continue;
        }
        parallel_for(
            count, VELA_LAMBDA(label t) {
                const label cell = base + t;
                if (skip && skip[cell]) return;
#if defined(VELA_ENABLE_CUDA)
                solveCellChem(A, cell, work + t, iwork + t, chunk);
#else
                solveCellChem(A, cell, work + t * nScalar, iwork + t * nInt, 1);
#endif
            });
    }
    if (!hostCells.empty()) finishHostChemistry(hostCells);  // overlapped with the kernels
    costHost_ = cost_.toHost();
    if (!euler && failed_.toHost()[0])
        throw std::runtime_error("chemistry: the ODE solver " + s.odeSolver +
                                 " did not reach the end of the time "
                                 "step within maxSteps " +
                                 std::to_string(s.maxSteps) + " steps in some cell");
}

// ------------------------------------------------------------------ TDAC
// v1912 TDACChemistryModel and OpenFOAM 13's reduction and tabulation. With
// DAC reduction the ODE system holds the species of the cell's simplified
// mechanism (in specie order); the others keep their concentrations (third
// bodies) and the reactions with an inactive specie are skipped. Without a
// table the cells are independent and run in one batch (parallel_for); the
// ISAT table's records depend on the cells before, so with one they run on
// the host, in cell order.

namespace {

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
    // seulex's SMALL and GREAT (v1912 values).
    static constexpr scalar kSmallC = kSmall;
    static constexpr scalar kGreatC = kGreat;
    MechView m;  // the complete mechanism
    int ns;      // species in the ODE system
    bool reduced;
    IV disabled;   // per reaction
    IV s2c;        // simplified -> complete
    IV c2s;        // complete -> simplified
    SV completeC;  // the complete concentrations
    SV cc, dcdt2;  // complete-size work

    VELA_HD int nEqns() const { return ns + 2; }
    // The integrators' element-wise loops and linear algebra (one thread).
    template <class G>
    VELA_HD void each(int n, G&& g) const {
        SerialLanes{}.each(n, g);
    }
    VELA_HD void lu(SV a, int m, IV piv, SV vv) const { luDecompose(a, m, piv, vv); }
    VELA_HD void backsub(SV a, int m, IV piv, SV b) const { luBacksubstitute(a, m, piv, b); }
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
            if (reduced && disabled[r]) continue;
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
            if (reduced && disabled[r]) continue;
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
struct DacView {
    bool on;    // else every specie and reaction is kept
    bool of13;  // OpenFOAM 13: Reaction::omega (rate constants at the clipped temperature)
    int nSis;   // the initial set
    const int* sis;
    scalar tol;
};

// The maps of one cell's reduced mechanism and the reduction's work.
struct DacMaps {
    IV disabled, s2c, c2s;
    SV num, PA, CA, R;                  // n x n, n, n, n
    IV pos, other, count, queue, flag;  // n x n (position of B in A's list), n x n, n, n, n
};
VELA_HD inline label dacWork(int n) { return static_cast<label>(n) * n + 3 * static_cast<label>(n); }
VELA_HD inline label dacIntWork(int n, int nR) {
    return static_cast<label>(nR) + 2 * static_cast<label>(n) * n + 5 * static_cast<label>(n);
}
VELA_HD inline DacMaps dacMaps(int n, int nR, scalar* w, int* iw, label stride) {
    const label ln = n;
    const auto sv = [&](label off) { return SV{w + off * stride, stride}; };
    const auto iv = [&](label off) { return IV{iw + off * stride, stride}; };
    const label i0 = static_cast<label>(nR) + 2 * ln * ln;
    return {iv(0),
            iv(i0),
            iv(i0 + ln),
            sv(0),
            sv(ln * ln),
            sv(ln * ln + ln),
            sv(ln * ln + 2 * ln),
            iv(nR),
            iv(nR + ln * ln),
            iv(i0 + 2 * ln),
            iv(i0 + 3 * ln),
            iv(i0 + 4 * ln)};
}

// Fills the maps for a cell with the concentrations c at T; the number of
// active species.
VELA_HD inline int reduceMechanism(const MechView& m, const DacView& D, SV c, scalar T, const DacMaps& W) {
    const int n = m.n;
    for (int i = 0; i < n * n; ++i) W.pos[i] = -1;
    for (int i = 0; i < n; ++i) {
        W.count[i] = 0;
        W.flag[i] = 0;
        W.PA[i] = 0;
        W.CA[i] = 0;
        W.R[i] = 0;
    }
    for (int r = 0; r < m.nR; ++r) {
        const ReactionData& R = m.R[r];
        scalar pf, pr, wf13, wr13;
        int lRef, rRef;
        const scalar omegai = D.of13 ? omega13(m, R, T, c, wf13, wr13) : reactionOmega(m, R, c, T, pf, lRef, pr, rRef);
        const int nt = R.nl + R.nr;
        const auto specie = [&](int k) { return k < R.nl ? R.lhs[k].index : R.rhs[k - R.nl].index; };
        // the net rate of each specie of the reaction
        scalar wA[2 * kMaxReactionTerms];
        int wAID[2 * kMaxReactionTerms];
        int nA = 0;
        for (int k = 0; k < nt; ++k) {
            const int ss = specie(k);
            const scalar w = (k < R.nl ? -R.lhs[k].stoich : R.rhs[k - R.nl].stoich) * omegai;
            // the other species of the reaction, lhs then rhs, once each
            for (int l = 0; l < nt; ++l) {
                const int cur = specie(l);
                bool seen = cur == ss;
                for (int q = 0; q < l && !seen; ++q) seen = specie(q) == cur;
                if (seen) continue;
                int& p = W.pos[ss * n + cur];
                if (p == -1) {
                    p = W.count[ss]++;
                    W.num[ss * n + p] = w;
                    W.other[ss * n + p] = cur;
                } else {
                    W.num[ss * n + p] += w;
                }
            }
            int id = 0;
            while (id < nA && wAID[id] != ss) ++id;
            if (id < nA) {
                wA[id] += w;
            } else {
                wA[nA] = w;
                wAID[nA++] = ss;
            }
        }
        for (int id = 0; id < nA; ++id) {
            if (wA[id] > 0)
                W.PA[wAID[id]] += wA[id];
            else
                W.CA[wAID[id]] += -wA[id];
        }
    }
    // R is the largest product of coefficients along any path from the
    // initial set, whatever the order: a specie waits in the queue (a ring
    // of n) once and is then taken with its latest R.
    int head = 0, waiting = 0;
    const auto push = [&](int i) {
        if (W.flag[i]) return;
        W.flag[i] = 1;
        W.queue[(head + waiting++) % n] = i;
    };
    for (int i = 0; i < D.nSis; ++i) {
        W.R[D.sis[i]] = 1;
        push(D.sis[i]);
    }
    while (waiting > 0) {
        const int u = W.queue[head];
        head = (head + 1) % n;
        --waiting;
        W.flag[u] = 0;
        const scalar Den = maxS(W.PA[u], W.CA[u]);
        if (Den == 0) continue;
        for (int v = 0; v < W.count[u]; ++v) {
            const int o = W.other[u * n + v];
            const scalar rAB = minS(absS(W.num[u * n + v]) / Den, scalar(1));
            if (!(rAB >= D.tol)) continue;
            const scalar Rtemp = W.R[u] * rAB;
            if (W.R[o] < Rtemp && Rtemp >= D.tol) {
                W.R[o] = Rtemp;
                push(o);
            }
        }
    }
    // Active: reached (R > 0; the tolerance is positive).
    int ns = 0;
    for (int i = 0; i < n; ++i) {
        W.c2s[i] = -1;
        if (W.R[i] > 0) {
            W.s2c[ns] = i;
            W.c2s[i] = ns++;
        }
    }
    for (int r = 0; r < m.nR; ++r) {
        const ReactionData& R = m.R[r];
        int off = 0;
        for (int k = 0; k < R.nl && !off; ++k) off = W.c2s[R.lhs[k].index] < 0;
        for (int k = 0; k < R.nr && !off; ++k) off = W.c2s[R.rhs[k].index] < 0;
        W.disabled[r] = off;
    }
    return ns;
}

// TDACChemistryModel::solve's integration of one cell from the complete
// concentrations c and Ti over dt. ns: the active species of the maps, or n
// with reduced false. False: the ODE solver ran out of steps.
VELA_HD inline label tdacOdeWork(int n, int solver) {
    const int N = n + 2;
    return 2 * static_cast<label>(n) + 2 * static_cast<label>(N) + (solver == 0 ? seulexWork(N) : rosenbrock34Work(N));
}
VELA_HD inline bool tdacIntegrate(const MechView& m, bool reduced, int ns, const DacMaps& W, const OdeParams& P, SV c,
                                  scalar& Ti, scalar pi, scalar dt, scalar& sub, SV work, IV piv) {
    const int n = m.n, Ns = ns + 2;
    label off = 0;
    const auto vec = [&](label len) {
        SV v{work.p + off * work.s, work.s};
        off += len;
        return v;
    };
    SV completeC = vec(n), cc = vec(n), dcdt2 = vec(n + 2), sc = vec(n + 2);
    const label odeOff = off;
    const TdacOde ode{m, ns, reduced, W.disabled, W.s2c, W.c2s, completeC, cc, dcdt2};
    scalar timeLeft = dt;
    while (timeLeft > kSmall) {
        const scalar dti = timeLeft;
        // the ODE state: the simplified (or complete) concentrations, T, p
        for (int i = 0; i < n; ++i) completeC[i] = c[i];
        for (int i = 0; i < ns; ++i) sc[i] = c[reduced ? W.s2c[i] : i];
        sc[ns] = Ti;
        sc[ns + 1] = pi;
        off = odeOff;
        bool ok;
        const label lN = Ns;
        if (P.solver == 0) {
            Seulex<TdacOde> so{ode,
                               P,
                               vec(lN),
                               vec(lN),
                               vec(lN),
                               vec(lN),
                               vec(lN),
                               vec(lN),
                               vec(lN),
                               vec(lN),
                               vec(static_cast<label>(kSeulexKMax) * lN),
                               vec(lN * lN),
                               vec(lN * lN),
                               piv};
            so.init();
            ok = odeIntegrate(so, P.maxSteps, 0, dti, sc, sub);
        } else {
            Rosenbrock34<TdacOde> ro{ode,     P,       vec(lN), vec(lN), vec(lN),      vec(lN),      vec(lN), vec(lN),
                                     vec(lN), vec(lN), vec(lN), vec(lN), vec(lN * lN), vec(lN * lN), piv};
            ok = odeIntegrate(ro, P.maxSteps, 0, dti, sc, sub);
        }
        if (!ok) return false;
        for (int i = 0; i < ns; ++i) c[reduced ? W.s2c[i] : i] = maxS(scalar(0), sc[i]);
        Ti = sc[ns];
        timeLeft -= dti;
    }
    return true;
}

// chemistryModel::solve's integration of one cell (OpenFOAM 13) from the
// complete mass fractions Y, T and p over dt.
VELA_HD inline label tdacOdeWork13(int n) {
    const int N = n + 2;
    const label a = seulexWork(N), b = eulerImplicit13Work(n);
    return static_cast<label>(n) + 2 * static_cast<label>(N) + jacobian13Work(n) + (a > b ? a : b);
}
VELA_HD inline bool tdacIntegrate13(const MechView& m, bool reduced, int ns, const DacMaps& W, bool odeSolver,
                                    bool exact, scalar cTau, const OdeParams& P, SV Y, scalar& T, scalar& p, scalar dt,
                                    scalar& sub, SV work, IV piv) {
    const int n = m.n, Ns = ns + 2;
    label off = 0;
    const auto vec = [&](label len) {
        SV v{work.p + off * work.s, work.s};
        off += len;
        return v;
    };
    SV Yc = vec(n), y = vec(n + 2);
    SV jY = vec(n), jc = vec(n), jv = vec(n), jha = vec(n), jCp = vec(n), jrow = vec(n + 2);
    const label solverOff = off;
    const Red13 red{ns, W.disabled, W.s2c, W.c2s, Yc};
    const Red13* rd = reduced ? &red : nullptr;
    scalar timeLeft = dt;
    while (timeLeft > k13Small) {
        scalar dti = timeLeft;
        for (int i = 0; i < n; ++i) Yc[i] = Y[i];
        for (int i = 0; i < ns; ++i) y[i] = Y[reduced ? W.s2c[i] : i];
        off = solverOff;
        if (odeSolver) {
            y[ns] = T;
            y[ns + 1] = p;
            const ChemOde13 o{m, exact, jY, jc, jv, jha, jCp, jrow, rd};
            const label lN = Ns;
            Seulex<ChemOde13> so{o,
                                 P,
                                 vec(lN),
                                 vec(lN),
                                 vec(lN),
                                 vec(lN),
                                 vec(lN),
                                 vec(lN),
                                 vec(lN),
                                 vec(lN),
                                 vec(static_cast<label>(kSeulexKMax) * lN),
                                 vec(lN * lN),
                                 vec(lN * lN),
                                 piv};
            so.init();
            if (!odeIntegrate(so, P.maxSteps, 0, dti, y, sub)) return false;
            for (int i = 0; i < ns; ++i) Y[reduced ? W.s2c[i] : i] = maxS(scalar(0), y[i]);
            T = y[ns];
            p = y[ns + 1];
        } else {
            SV ew = vec(eulerImplicit13Work(n));
            dti = eulerImplicitStep13(m, y, p, T, dti, sub, cTau, exact, ew, piv, rd);
            for (int i = 0; i < ns; ++i) Y[reduced ? W.s2c[i] : i] = y[i];
        }
        timeLeft -= dti;
    }
    return true;
}

// One batch of cells without a table (device pointers).
struct TdacCells {
    MechView m;
    DacView D;
    const scalar* const* Y;
    const scalar *T, *p, *rho, *psi;  // v1912: rho, or null for psi p; OpenFOAM 13: the old-time density
    scalar *dtChem, *dtMin, *RR;
    label nc;
    scalar deltaTUniform;
    const scalar* deltaTCells;
    scalar dtMax, cTau;
    bool odeSolver, exact;  // OpenFOAM 13 only
    OdeParams P;
    int* failed;
    int* ever;  // per specie: active in some cell
};

VELA_HD inline label tdacCellWork(const TdacCells& A) {
    const int n = A.m.n;
    return 2 * static_cast<label>(n) + dacWork(n) + (A.D.of13 ? tdacOdeWork13(n) : tdacOdeWork(n, A.P.solver));
}

VELA_HD inline void solveTdacCell(const TdacCells& A, label cell, scalar* w0, int* i0, label stride) {
    const MechView& m = A.m;
    const int n = m.n;
    const label ln = n;
    SV c{w0, stride}, c0{w0 + ln * stride, stride};
    const DacMaps W = dacMaps(n, m.nR, w0 + 2 * ln * stride, i0 + (ln + 2) * stride, stride);
    SV work{w0 + (2 * ln + dacWork(n)) * stride, stride};
    IV piv{i0, stride};
    const scalar dt = A.deltaTCells ? A.deltaTCells[cell] : A.deltaTUniform;
    scalar T = A.T[cell], p = A.p[cell], sub = A.dtChem[cell];
    const scalar rhoi = A.rho ? A.rho[cell] : A.psi[cell] * p;
    int ns = n;
    bool ok;
    // c: molar concentrations (v1912) or mass fractions (OpenFOAM 13)
    if (A.D.of13) {
        if (A.D.on) {
            for (int i = 0; i < n; ++i) c[i] = rhoi * A.Y[i][cell] / m.sp[i].W;
            ns = reduceMechanism(m, A.D, c, T, W);
        }
        for (int i = 0; i < n; ++i) c[i] = A.Y[i][cell];
        ok = tdacIntegrate13(m, A.D.on, ns, W, A.odeSolver, A.exact, A.cTau, A.P, c, T, p, dt, sub, work, piv);
        for (int i = 0; i < n; ++i) A.RR[static_cast<std::size_t>(i) * A.nc + cell] = rhoi * (c[i] - A.Y[i][cell]) / dt;
    } else {
        for (int i = 0; i < n; ++i) {
            c[i] = rhoi * A.Y[i][cell] / m.sp[i].W;
            c0[i] = c[i];
        }
        if (A.D.on) ns = reduceMechanism(m, A.D, c, T, W);
        ok = tdacIntegrate(m, A.D.on, ns, W, A.P, c, T, p, dt, sub, work, piv);
        for (int i = 0; i < n; ++i) A.RR[static_cast<std::size_t>(i) * A.nc + cell] = (c[i] - c0[i]) * m.sp[i].W / dt;
    }
    if (!ok) A.failed[0] = 1;
    if (A.D.on)
        for (int i = 0; i < ns; ++i) A.ever[W.s2c[i]] = 1;
    A.dtMin[cell] = sub;
    A.dtChem[cell] = minS(sub, A.dtMax);
}

void solveTdacCells(const TdacCells& A, Array<scalar>& workA, Array<int>& iworkA) {
    const label nScalar = tdacCellWork(A), nInt = static_cast<label>(A.m.n) + 2 + dacIntWork(A.m.n, A.m.nR);
    const std::size_t budget =
        std::max(std::size_t(256) << 20, std::min(mem::deviceMemoryBytes() / 8, std::size_t(4) << 30));
    const std::size_t perCell = sizeof(scalar) * std::size_t(nScalar) + sizeof(int) * std::size_t(nInt);
    const label nc = A.nc, chunk = std::max<label>(1, std::min<label>(nc, static_cast<label>(budget / perCell)));
    if (workA.size() != chunk * nScalar) workA = Array<scalar>(chunk * nScalar);
    if (iworkA.size() != chunk * nInt) iworkA = Array<int>(chunk * nInt);
    scalar* work = workA.data();
    int* iwork = iworkA.data();
    int* failed = A.failed;
    int* ever = A.ever;
    parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
    parallel_for(static_cast<label>(A.m.n), VELA_LAMBDA(label i) { ever[i] = 0; });
    for (label base = 0; base < nc; base += chunk) {
        const label count = std::min<label>(chunk, nc - base);
        parallel_for(
            count, VELA_LAMBDA(label t) {
#if defined(VELA_ENABLE_CUDA)
                solveTdacCell(A, base + t, work + t, iwork + t, chunk);
#else
                solveTdacCell(A, base + t, work + t * nScalar, iwork + t * nInt, 1);
#endif
            });
    }
}

}  // namespace

// The ISAT table over Y, T, p and deltaT.
void Chemistry::makeTable() {
    const ChemistrySettings& s = settings_;
    const int n = nSpecie_;
    isat::Settings is;
    is.tolerance = s.isatTolerance;
    is.scale.assign(static_cast<std::size_t>(n) + 3, s.scaleOther);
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
    is.scale[n + 2] = s.scaleDeltaT;
    is.errorDims = n;  // T and p are not taken from the table
    is.maxLeafs = s.maxNLeafs;
    is.maxLifeTime = s.chPMaxLifeTime;
    // (OpenFOAM grows a record maxGrowth + 1 times: measured)
    is.maxGrowth = s.maxGrowth < std::numeric_limits<int>::max() ? s.maxGrowth + 1 : s.maxGrowth;
    is.maxDepthFactor = s.maxDepthFactor;
    is.minBalanceThreshold = s.minBalanceThreshold;
    is.growPoints = s.growPoints;
    is.maxNumNewDim = s.maxNumNewDim;
    table_ = std::make_unique<isat::Table>(n + 3, is);
}

// The cells in one batch, when no table makes them depend on each other.
void Chemistry::solveReduced(scalar deltaTUniform, const scalar* deltaTCells, const scalar* rho, const scalar* p) {
    const ChemistrySettings& s = settings_;
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const MechView m{reactions_.data(),
                     static_cast<int>(reactions_.size()),
                     efficiencies_.data(),
                     mv.species,
                     nSpecie_,
                     static_cast<scalar>(universalGasConstant()),
                     nullptr,
                     0,
                     s.minKc};
    if (dtMin_.size() != nCells_) dtMin_ = Array<scalar>(nCells_);
    Array<int> sis, ever(nSpecie_);
    sis.assign(initialSet_);
    const TdacCells A{m,
                      DacView{s.reduction, s.of13, static_cast<int>(initialSet_.size()), sis.data(), s.reductionTol},
                      mv.Yc,
                      thermo_.T().internal().data(),
                      p,
                      rho,
                      thermo_.psi().internal().data(),
                      deltaTChem_.data(),
                      dtMin_.data(),
                      RR_.data(),
                      nCells_,
                      deltaTUniform,
                      deltaTCells,
                      s.deltaTChemMax,
                      s.cTauChem,
                      s.solver == "ode",
                      s.exactJacobian,
                      OdeParams{s.of13 || s.odeSolver == "seulex" ? 0 : 1, s.absTol, s.relTol, s.maxSteps, s.safeScale,
                                s.alphaInc, s.alphaDec, s.minScale, s.maxScale},
                      failed_.data(),
                      ever.data()};
    solveTdacCells(A, work_, iwork_);
    if (failed_.toHost()[0])
        throw std::runtime_error("chemistry: the ODE solver " + (s.of13 ? std::string("seulex") : s.odeSolver) +
                                 " did not reach the end of the time step within maxSteps " +
                                 std::to_string(s.maxSteps) + " steps in some cell");
    if (s.reduction) {
        const std::vector<int> e = ever.toHost();
        for (std::size_t i = 0; i < e.size(); ++i)
            if (e[i]) active_[i] = 1;
    }
}

// What the table is asked for, per cell (backend pointers).
struct TableQueries {
    const scalar* const* Y = nullptr;
    const scalar* T = nullptr;
    const scalar* p = nullptr;
    const scalar* rho = nullptr;  // null: psi p
    const scalar* psi = nullptr;
    const scalar* dtCells = nullptr;  // null: dtUniform
    scalar dtUniform = 0;
    const scalar* dtChem = nullptr;
    const ThermoProperties* sp = nullptr;
    int n = 0;
    label nc = 0;
    bool of13 = false;

    VELA_HD scalar density(label c) const { return rho ? rho[c] : psi[c] * p[c]; }
    VELA_HD scalar dt(label c) const { return dtCells ? dtCells[c] : dtUniform; }
    // The reaction rate that takes Y0 to Y, as each release forms it.
    VELA_HD scalar rate(scalar rhoi, scalar Y0, scalar Y, scalar W, scalar dti) const {
        if (of13) return rhoi * (Y - Y0) / dti;
        const scalar c0 = rhoi * Y0 / W, c = rhoi * Y / W;
        return (c - c0) * W / dti;
    }
};

// The most dimensions (species + 3) looked up in one batch; more are looked
// up on the host.
constexpr int kTableDims = 128;

// Looks up k cells at once (cells null: all). code: the record found, or
// -2 - record when the query is outside its EOA (-1: an empty table); the
// rates of the cells found go to RR.
void lookupTableCells(const TableQueries& in, const isat::View& t, const label* cells, label k, int* code, scalar* RR) {
    const TableQueries q = in;
    const isat::View v = t;
    parallel_for(
        k, VELA_LAMBDA(label m) {
            double phi[kTableDims], d[kTableDims], y[kTableDims];
            const label c = cells ? cells[m] : m;
            const int n = q.n;
            const scalar dti = q.dt(c);
            for (int i = 0; i < n; ++i) phi[i] = q.Y[i][c];
            phi[n] = q.T[c];
            phi[n + 1] = q.p[c];
            phi[n + 2] = dti;
            const int r = v.search(phi);
            if (r < 0 || !v.inside(r, phi, d, y)) {
                code[m] = -2 - r;
                return;
            }
            code[m] = r;
            const scalar rhoi = q.density(c);
            for (int i = 0; i < n; ++i)
                RR[static_cast<std::size_t>(i) * q.nc + c] =
                    q.rate(rhoi, q.Y[i][c], static_cast<scalar>(v.value(r, d, i)), q.sp[i].W, dti);
        });
}

// Y, T, p, rho, deltaT and deltaTChem of the listed cells, one after another.
void gatherTableCells(const TableQueries& in, const label* cells, label k, scalar* g) {
    const TableQueries q = in;
    parallel_for(
        k, VELA_LAMBDA(label j) {
            const label c = cells[j];
            scalar* o = g + static_cast<std::size_t>(j) * (q.n + 5);
            for (int i = 0; i < q.n; ++i) o[i] = q.Y[i][c];
            o += q.n;
            o[0] = q.T[c];
            o[1] = q.p[c];
            o[2] = q.density(c);
            o[3] = q.dt(c);
            o[4] = q.dtChem[c];
        });
}

// Rates, smallest step and deltaTChem of the listed cells (n + 2 each).
void scatterTableCells(const label* cells, label k, int n, label nc, const scalar* g, scalar* RR, scalar* dtMin,
                       scalar* dtChem) {
    parallel_for(
        k, VELA_LAMBDA(label j) {
            const label c = cells[j];
            const scalar* o = g + static_cast<std::size_t>(j) * (n + 2);
            for (int i = 0; i < n; ++i) RR[static_cast<std::size_t>(i) * nc + c] = o[i];
            dtMin[c] = o[n];
            dtChem[c] = o[n + 1];
        });
}

// Puts packed items of the given size into their slots.
template <class T>
void storeSlots(const int* ids, label k, std::size_t size, const T* packed, T* out) {
    parallel_for(
        k * static_cast<label>(size), VELA_LAMBDA(label j) {
            const std::size_t r = static_cast<std::size_t>(j) / size, m = static_cast<std::size_t>(j) % size;
            out[static_cast<std::size_t>(ids[r]) * size + m] = packed[j];
        });
}

void fillValue(scalar* a, label n, scalar v) {
    parallel_for(n, VELA_LAMBDA(label c) { a[c] = v; });
}

// The table on the backend.
struct TableStore {
    Array<double> records, planes;
    Array<int> links;
    int recordCapacity = 0, nodeCapacity = 0;

    // Sends what has changed.
    isat::View update(isat::Table& t, int n, int errorDims, double tolerance) {
        const std::size_t size = isat::Table::recordSize(n), nPlane = static_cast<std::size_t>(n) + 1;
        const bool allRecords = t.slots() > recordCapacity, allNodes = t.nodeSlots() > nodeCapacity;
        if (allRecords) {
            recordCapacity = std::max(t.slots(), 2 * recordCapacity);
            records.resize(static_cast<label>(size * static_cast<std::size_t>(recordCapacity)));
        }
        if (allNodes) {
            nodeCapacity = std::max(t.nodeSlots(), 2 * nodeCapacity);
            planes.resize(static_cast<label>(nPlane * static_cast<std::size_t>(nodeCapacity)));
            links.resize(3 * nodeCapacity);
        }
        std::vector<int> ids, lk;
        std::vector<double> data;
        t.packRecords(allRecords, ids, data);
        if (!ids.empty()) {
            const Array<int> dIds(ids);
            const Array<double> dData(data);
            storeSlots(dIds.data(), dIds.size(), size, dData.data(), records.data());
        }
        ids.clear();
        data.clear();
        t.packNodes(allNodes, ids, lk, data);
        if (!ids.empty()) {
            const Array<int> dIds(ids), dLinks(lk);
            const Array<double> dData(data);
            storeSlots(dIds.data(), dIds.size(), 3, dLinks.data(), links.data());
            storeSlots(dIds.data(), dIds.size(), nPlane, dData.data(), planes.data());
        }
        isat::View v;
        v.n = n;
        v.errorDims = errorDims;
        v.root = t.root();
        v.limit = (1 + tolerance) * (1 + tolerance);
        v.recordSize = size;
        v.links = links.data();
        v.planes = planes.data();
        v.records = records.data();
        return v;
    }
};

// One chemistry solve with the table, with the answers of a loop over the
// cells in order. All cells are looked up at once in the table as it stands,
// and the host then goes through the misses in order. Adding or growing a
// record changes the answer only for later cells that reach the same record:
// those are looked up again, a window of them at a time, when the pass
// arrives there. Once records have been dropped (a full table) that holds for
// all later cells.
void Chemistry::tabulate(const TableQueries& in, const TableMiss& solveMiss) {
    const bool timed = std::getenv("VELA_PROFILE") != nullptr;
    const auto now = [timed] {
        return timed ? std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count() : 0.0;
    };
    double mark = now();
    const auto lap = [&](int k) {
        const double e = now();
        tableSeconds_[k] += e - mark;
        mark = e;
    };
    const label nc = in.nc;
    const int n = in.n, nd = n + 3;
    const std::size_t nIn = static_cast<std::size_t>(n) + 5, nOut = static_cast<std::size_t>(n) + 2;
    label misses = 0;
    std::fill(tabulationResults_.begin(), tabulationResults_.end(), scalar(2));
    if (!table_) makeTable();
    if (RR_.size() != n * nc) RR_.resize(n * nc);
    if (dtMin_.size() != nc) dtMin_.resize(nc);
    fillValue(dtMin_.data(), nc, scalar(1e300));

    const auto gather = [&](const std::vector<label>& cells) {
        const Array<label> idx(cells);
        Array<scalar> g(static_cast<label>(cells.size() * nIn));
        gatherTableCells(in, idx.data(), idx.size(), g.data());
        return g.toHost();
    };
    // Results of the cells the host answered.
    std::vector<label> done;
    std::vector<scalar> out;
    std::vector<double> phiq(static_cast<std::size_t>(nd)), Rphiq(static_cast<std::size_t>(nd));
    // Asks the table on the host; integrates the cell when it has no answer.
    const auto onHost = [&](label cell, const scalar* Y) {
        const scalar T = Y[n], p = Y[n + 1], rhoi = Y[n + 2], dti = Y[n + 3];
        for (int i = 0; i < n; ++i) phiq[i] = Y[i];
        phiq[n] = T;
        phiq[n + 1] = p;
        phiq[n + 2] = dti;
        done.push_back(cell);
        out.resize(out.size() + nOut);
        scalar* o = out.data() + out.size() - nOut;
        o[n] = scalar(1e300);
        o[n + 1] = Y[n + 4];
        const bool hit = table_->retrieve(phiq.data(), Rphiq.data());
        lap(1);
        if (hit) {
            for (int i = 0; i < n; ++i)
                o[i] = in.rate(rhoi, Y[i], static_cast<scalar>(Rphiq[i]), hostSpecies_[i].W, dti);
            return true;
        }
        ++misses;
        scalar sub = Y[n + 4];
        tabulationResults_[cell] = solveMiss(cell, Y, T, p, rhoi, dti, sub, o, phiq) ? 1 : 0;
        o[n] = sub;
        o[n + 1] = minS(sub, settings_.deltaTChemMax);
        lap(2);
        return false;
    };

    // VELA_ISAT_SERIAL=1: every cell on the host (for timing).
    static const bool serial = std::getenv("VELA_ISAT_SERIAL") != nullptr;
    if (serial || nd > kTableDims) {
        std::vector<label> cells(static_cast<std::size_t>(nc));
        std::iota(cells.begin(), cells.end(), label(0));
        const std::vector<scalar> g = gather(cells);
        lap(0);
        for (label c = 0; c < nc; ++c) onHost(c, g.data() + static_cast<std::size_t>(c) * nIn);
    } else {
        if (!tableStore_) tableStore_ = std::make_unique<TableStore>();
        std::vector<int> code;
        // Looks cells up; the inputs of the misses among them go to missIn.
        std::vector<scalar> missIn;
        std::vector<std::size_t> missAt(static_cast<std::size_t>(nc), 0);  // place in missIn, + 1
        const auto lookup = [&](const std::vector<label>* cells) {
            const isat::View v = tableStore_->update(*table_, nd, n, settings_.isatTolerance);
            const label k = cells ? static_cast<label>(cells->size()) : nc;
            Array<int> dCode(k);
            const Array<label> idx(cells ? *cells : std::vector<label>());
            lap(0);
            lookupTableCells(in, v, cells ? idx.data() : nullptr, k, dCode.data(), RR_.data());
            std::vector<int> found = dCode.toHost();
            lap(1);
            return found;
        };
        // A record's version counts its changes; a cell's answer holds while
        // the version it was looked up with is the record's (index record + 1).
        std::vector<int> version, seen(static_cast<std::size_t>(nc), 0);
        const auto versionOf = [&](int k) -> int& {
            const std::size_t r = static_cast<std::size_t>(k >= 0 ? k + 1 : -1 - k);
            if (r >= version.size()) version.resize(std::max(r + 1, 2 * version.size()), 0);
            return version[r];
        };
        code = lookup(nullptr);
        std::vector<char> missed(static_cast<std::size_t>(table_->slots()) + 1, 0);
        std::vector<label> cells;  // those the pass has to visit
        bool any = false;
        for (const int k : code)
            if (k < 0) missed[static_cast<std::size_t>(-1 - k)] = any = true;
        if (any)
            for (label c = 0; c < nc; ++c)
                if (missed[static_cast<std::size_t>(code[c] >= 0 ? code[c] + 1 : -1 - code[c])]) cells.push_back(c);
#if defined(VELA_ENABLE_CUDA)
        const std::size_t firstWindow = 16384;
#else
        const std::size_t firstWindow = 64;
#endif
        std::size_t window = firstWindow;
        std::vector<label> stale, wanted;
        const auto fetch = [&] {  // inputs of the misses in `wanted`
            if (wanted.empty()) return;
            const std::vector<scalar> g = gather(wanted);
            for (std::size_t m = 0; m < wanted.size(); ++m) missAt[wanted[m]] = missIn.size() / nIn + m + 1;
            missIn.insert(missIn.end(), g.begin(), g.end());
            wanted.clear();
            lap(0);
        };
        for (const label c : cells)
            if (code[c] < 0) {
                wanted.push_back(c);
                if (wanted.size() >= firstWindow) break;
            }
        fetch();
        for (std::size_t j = 0; j < cells.size(); ++j) {
            const label cell = cells[j];
            if (seen[cell] != versionOf(code[cell])) {
                stale.clear();
                for (std::size_t m = j; m < cells.size() && stale.size() < window; ++m)
                    if (seen[cells[m]] != versionOf(code[cells[m]])) stale.push_back(cells[m]);
                window *= 2;
                const std::vector<int> found = lookup(&stale);
                for (std::size_t m = 0; m < stale.size(); ++m) {
                    const label c = stale[m];
                    code[c] = found[m];
                    seen[c] = versionOf(found[m]);
                    if (found[m] < 0 && !missAt[c]) wanted.push_back(c);
                }
                // The first miss is certain, those after it may be answered
                // by what it adds.
                if (wanted.size() > firstWindow) wanted.resize(firstWindow);
                fetch();
            }
            if (code[cell] >= 0) continue;
            if (!missAt[cell]) {
                wanted.push_back(cell);
                fetch();
            }
            const long rebuilds = table_->rebuilds();
            const bool hit = onHost(cell, missIn.data() + (missAt[cell] - 1) * nIn);
            if (hit) continue;  // (round-off between the GPU and the host)
            window = firstWindow;
            ++versionOf(code[cell]);
            if (table_->rebuilds() != rebuilds) {
                // Any later answer may have changed.
                cells.clear();
                for (label c = cell + 1; c < nc; ++c) {
                    cells.push_back(c);
                    seen[c] = -1;
                }
                j = static_cast<std::size_t>(-1);
            }
        }
    }
    lap(1);
    if (!done.empty()) {
        const Array<label> idx(done);
        const Array<scalar> res(out);
        scatterTableCells(idx.data(), idx.size(), n, nc, res.data(), RR_.data(), dtMin_.data(), deltaTChem_.data());
    }
    lap(3);
    tableLookups_ += nc;
    tableHits_ += nc - misses;
    table_->update();
    lap(2);
}

void Chemistry::solveTdac(scalar deltaTUniform, const scalar* deltaTCells) {
    ++timeSteps_;
    std::fill(tabulationResults_.begin(), tabulationResults_.end(), scalar(2));
    if (!settings_.tabulation) {
        // thermo.rho(): psi p (hePsiThermo) or the stored density.
        solveReduced(deltaTUniform, deltaTCells, thermo_.rhoField() ? thermo_.rhoField()->internal().data() : nullptr,
                     thermo_.p().internal().data());
        return;
    }
    const int n = nSpecie_, N = n + 2;
    const MechView m{hostReactions_.data(),
                     static_cast<int>(hostReactions_.size()),
                     hostEfficiencies_.data(),
                     hostSpecies_.data(),
                     n,
                     static_cast<scalar>(universalGasConstant()),
                     nullptr,
                     0,
                     settings_.minKc};
    const ChemistrySettings& s = settings_;
    const OdeParams P{s.odeSolver == "seulex" ? 0 : 1,
                      s.absTol,
                      s.relTol,
                      s.maxSteps,
                      s.safeScale,
                      s.alphaInc,
                      s.alphaDec,
                      s.minScale,
                      s.maxScale};
    // Work for the largest system.
    std::vector<scalar> w(static_cast<std::size_t>(4 * n + N + dacWork(n) + tdacOdeWork(n, P.solver)), 0);
    std::vector<int> iw(static_cast<std::size_t>(N + dacIntWork(n, m.nR)), 0);
    std::size_t off = 0;
    const auto vec = [&](std::size_t len) {
        SV v{w.data() + off, 1};
        off += len;
        return v;
    };
    SV c = vec(n), c0 = vec(n), completeC = vec(n), cc = vec(n), dcdt2 = vec(N);
    const DacMaps mp = dacMaps(n, m.nR, vec(dacWork(n)).p, iw.data() + N, 1);
    const SV work = vec(tdacOdeWork(n, P.solver));
    IV piv{iw.data(), 1};
    const DacView D{s.reduction, false, static_cast<int>(initialSet_.size()), initialSet_.data(), s.reductionTol};
    // ISAT's composition: Y, T, p and deltaT.
    const int nd = n + 3;
    std::vector<double> Rphiq(static_cast<std::size_t>(nd)), Amap;
    std::vector<char> activeDims(static_cast<std::size_t>(nd), 1);
    const TableMiss solveMiss = [&](label cell, const scalar* Y, scalar T, scalar pi, scalar rhoi, scalar dti,
                                    scalar& sub, scalar* rate, const std::vector<double>& phiq) {
        scalar Ti = T;
        for (int i = 0; i < n; ++i) {
            c[i] = rhoi * Y[i] / m.sp[i].W;
            c0[i] = c[i];
        }
        int ns = n;
        if (s.reduction) {
            ns = reduceMechanism(m, D, c, Ti, mp);
            for (int i = 0; i < ns; ++i) active_[mp.s2c[i]] = 1;
        }
        const auto sp = [&](int i) { return s.reduction ? mp.s2c[i] : i; };
        if (!tdacIntegrate(m, s.reduction, ns, mp, P, c, Ti, pi, dti, sub, work, piv))
            throw std::runtime_error("chemistry: the ODE solver " + s.odeSolver +
                                     " did not reach the end of the time step within maxSteps " +
                                     std::to_string(s.maxSteps) + " steps in cell " + std::to_string(cell));
        // The mapping and its gradient for the table: A = (I - dt J)^-1
        // of the (reduced) system at the end state (Contino et al.),
        // in mass fractions.
        const int Ns = ns + 2;
        for (int i = 0; i < n; ++i) completeC[i] = c[i];
        const TdacOde ode{m, ns, s.reduction, mp.disabled, mp.s2c, mp.c2s, completeC, cc, dcdt2};
        std::vector<scalar> x(static_cast<std::size_t>(Ns)), dxdt(static_cast<std::size_t>(Ns)),
            J(static_cast<std::size_t>(Ns) * Ns);
        for (int i = 0; i < ns; ++i) x[i] = c[sp(i)];
        x[ns] = Ti;
        x[ns + 1] = pi;
        ode.jacobian(SV{x.data(), 1}, SV{dxdt.data(), 1}, SV{J.data(), 1});
        std::vector<double> M(static_cast<std::size_t>(Ns) * Ns, 0);
        for (int i = 0; i < Ns * Ns; ++i) M[i] = -dti * J[i];
        for (int i = 0; i < Ns; ++i) M[i * Ns + i] += 1;
        if (!isat::invert(Ns, M)) {
            M.assign(static_cast<std::size_t>(Ns) * Ns, 0);
            for (int i = 0; i < Ns; ++i) M[i * Ns + i] = 1;
        }
        Amap.assign(static_cast<std::size_t>(nd) * nd, 0);
        const auto full = [&](int i) { return i < ns ? sp(i) : n + (i - ns); };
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
        for (int i = 0; i < n; ++i) {
            Rphiq[i] = c[i] * m.sp[i].W / rhoi;
            activeDims[i] = s.reduction ? static_cast<char>(mp.c2s[i] >= 0) : 1;
        }
        Rphiq[n] = Ti;
        Rphiq[n + 1] = pi;
        Rphiq[n + 2] = dti;
        for (int i = 0; i < n; ++i) rate[i] = (c[i] - c0[i]) * m.sp[i].W / dti;
        return table_->add(phiq.data(), Rphiq.data(), Amap.data(), activeDims.data()) != 0;
    };
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    TableQueries q;
    q.Y = mv.Yc;
    q.T = thermo_.T().internal().data();
    q.p = thermo_.p().internal().data();
    q.rho = thermo_.rhoField() ? thermo_.rhoField()->internal().data() : nullptr;
    q.psi = thermo_.psi().internal().data();
    q.dtCells = deltaTCells;
    q.dtUniform = deltaTUniform;
    q.dtChem = deltaTChem_.data();
    q.sp = mv.species;
    q.n = n;
    q.nc = nCells_;
    tabulate(q, solveMiss);
}

// OpenFOAM 13 chemistryModel::solve with reduction (DAC) and tabulation
// (ISAT): per cell, retrieve (Y, T, p, deltaT) from the table; else reduce
// the mechanism at the cell's concentrations, integrate the active species'
// mass fractions with T and p (the inactive ones fixed), and add the result
// with A = (I - deltaT J)^-1 at the end state to the table.
void Chemistry::solveTdac13(scalar deltaTUniform, const scalar* deltaTCells, const scalar* rho0, const scalar* p0) {
    ++timeSteps_;
    const int n = nSpecie_, N = n + 2;
    const MechView m{hostReactions_.data(),
                     static_cast<int>(hostReactions_.size()),
                     hostEfficiencies_.data(),
                     hostSpecies_.data(),
                     n,
                     static_cast<scalar>(universalGasConstant()),
                     nullptr,
                     0,
                     settings_.minKc};
    const ChemistrySettings& s = settings_;
    const bool ode = s.solver == "ode";
    const OdeParams P{0, s.absTol, s.relTol, s.maxSteps, s.safeScale, s.alphaInc, s.alphaDec, s.minScale, s.maxScale};
    // Work for the complete system.
    std::vector<scalar> w(
        static_cast<std::size_t>(4 * n + N + jacobian13Work(n) + 2 * N + N * N + dacWork(n) + tdacOdeWork13(n)), 0);
    std::vector<int> iw(static_cast<std::size_t>(N + dacIntWork(n, m.nR)), 0);
    std::size_t off = 0;
    const auto vec = [&](std::size_t len) {
        SV v{w.data() + off, 1};
        off += len;
        return v;
    };
    SV Y = vec(n), Y0 = vec(n), Yc = vec(n), cR = vec(n), y = vec(N);
    SV jY = vec(n), jc = vec(n), jv = vec(n), jha = vec(n), jCp = vec(n), jrow = vec(N);
    SV dY = vec(N), J = vec(static_cast<std::size_t>(N) * N);
    const DacMaps mp = dacMaps(n, m.nR, vec(dacWork(n)).p, iw.data() + N, 1);
    const SV work = vec(tdacOdeWork13(n));
    IV piv{iw.data(), 1};
    const DacView D{s.reduction, true, static_cast<int>(initialSet_.size()), initialSet_.data(), s.reductionTol};
    // ISAT's composition: Y, T, p and deltaT.
    const int nd = n + 3;
    std::vector<double> Rphiq(static_cast<std::size_t>(nd)), Amap;
    std::vector<char> activeDims(static_cast<std::size_t>(nd), 1);
    const TableMiss solveMiss = [&](label cell, const scalar* Yq, scalar Tq, scalar pq, scalar rhoi, scalar dt,
                                    scalar& sub, scalar* rate, const std::vector<double>& phiq) {
        scalar p = pq, T = Tq;
        for (int i = 0; i < n; ++i) Y[i] = Y0[i] = Yq[i];
        int ns = n;
        if (s.reduction) {
            for (int i = 0; i < n; ++i) cR[i] = rhoi * Y[i] / m.sp[i].W;
            ns = reduceMechanism(m, D, cR, T, mp);
            for (int i = 0; i < ns; ++i) active_[mp.s2c[i]] = 1;
        }
        const int Ns = ns + 2;
        const Red13 red{ns, mp.disabled, mp.s2c, mp.c2s, Yc};
        const Red13* rd = s.reduction ? &red : nullptr;
        const auto sp = [&](int i) { return s.reduction ? mp.s2c[i] : i; };
        if (!tdacIntegrate13(m, s.reduction, ns, mp, ode, s.exactJacobian, s.cTauChem, P, Y, T, p, dt, sub, work, piv))
            throw std::runtime_error(
                "chemistry: the ODE solver seulex did not reach the end of the time "
                "step within maxSteps " +
                std::to_string(s.maxSteps) + " steps in cell " + std::to_string(cell));
        // ISAT::computeA: A = (I - deltaT J)^-1 of the (reduced)
        // system at the end state, with zero T and p rows but for
        // their diagonals.
        for (int i = 0; i < n; ++i) Yc[i] = Y[i];
        for (int i = 0; i < ns; ++i) y[i] = Y[sp(i)];
        y[ns] = T;
        y[ns + 1] = p;
        jacobianFull13(m, y, s.exactJacobian, jY, jc, jv, jha, jCp, jrow, dY, J, rd);
        std::vector<double> M(static_cast<std::size_t>(Ns + 1) * (Ns + 1), 0);
        for (int i = 0; i < Ns; ++i)
            for (int j = 0; j < Ns; ++j) M[i * (Ns + 1) + j] = -dt * J[i * Ns + j];
        for (int i = 0; i < Ns; ++i) M[i * (Ns + 1) + i] += 1;
        M[Ns * (Ns + 1) + Ns] = 1;
        if (!isat::invert(Ns + 1, M)) {
            M.assign(M.size(), 0);
            for (int i = 0; i <= Ns; ++i) M[i * (Ns + 1) + i] = 1;
        }
        for (int i = 0; i < ns; ++i) {
            M[ns * (Ns + 1) + i] = 0;
            M[(ns + 1) * (Ns + 1) + i] = 0;
        }
        Amap.assign(static_cast<std::size_t>(nd) * nd, 0);
        const auto full = [&](int i) { return i < ns ? sp(i) : n + (i - ns); };
        for (int i = 0; i < nd; ++i) Amap[i * nd + i] = 1;  // inactive species
        for (int i = 0; i <= Ns; ++i)
            for (int j = 0; j <= Ns; ++j) Amap[full(i) * nd + full(j)] = M[i * (Ns + 1) + j];
        for (int i = 0; i < n; ++i) {
            Rphiq[i] = Y[i];
            activeDims[i] = s.reduction ? static_cast<char>(mp.c2s[i] >= 0) : 1;
        }
        Rphiq[n] = T;
        Rphiq[n + 1] = p;
        Rphiq[n + 2] = dt;
        for (int i = 0; i < n; ++i) rate[i] = rhoi * (Y[i] - Y0[i]) / dt;
        return table_->add(phiq.data(), Rphiq.data(), Amap.data(), activeDims.data()) != 0;
    };
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    TableQueries q;
    q.Y = mv.Yc;
    q.T = thermo_.T().internal().data();
    q.p = p0;
    q.rho = rho0;
    q.dtCells = deltaTCells;
    q.dtUniform = deltaTUniform;
    q.dtChem = deltaTChem_.data();
    q.sp = mv.species;
    q.n = n;
    q.nc = nCells_;
    q.of13 = true;
    tabulate(q, solveMiss);
}

void Chemistry::tc(scalar* out) const {
    const label nc = nCells_;
    if (!settings_.on) {
        const scalar sm = settings_.of13 ? k13Small : kSmall;
        parallel_for(nc, VELA_LAMBDA(label c) { out[c] = sm; });
        return;
    }
    const bool of13 = settings_.of13;
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant()),
               nullptr,
               0,
               settings_.minKc};
    if (!surfacePhases_.empty()) {
        if (surfaceArea_.size() != static_cast<label>(surfacePhases_.size()))
            throw std::runtime_error("chemistry: tc before the surface areas of the phaseSurfaceArrhenius reactions");
        m.surf = surfaceArea_.data();
    }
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
                MechView mc = m;
                mc.cell = cell;
                if (of13) {
                    scalar sumW = 0, sumW2 = 0;
                    for (int r = 0; r < m.nR; ++r) {
                        const ReactionData& R = m.R[r];
                        scalar wf, wr;
                        omega13(mc, R, Ti, c, wf, wr);
                        scalar f = 0, b = 0;
                        for (int s = 0; s < R.nr; ++s) f += R.rhs[s].stoich * wf;
                        sumW += f;
                        sumW2 += f * f;
                        for (int s = 0; s < R.nl; ++s) b += R.lhs[s].stoich * wr;
                        sumW += b;
                        sumW2 += b * b;
                    }
                    scalar cAll = 0;
                    for (int i = 0; i < n; ++i) cAll += c[i];
                    out[cell] = sumW2 == 0 ? k13VGreat : sumW / sumW2 * cAll;
                    return;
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
    if (hostReactions_.at(static_cast<std::size_t>(ri)).surface >= 0)
        io::refuse("functions", "the rate of a phaseSurfaceArrhenius reaction (reaction function objects)");
    const label nc = nCells_;
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const int n = nSpecie_;
    MechView m{reactions_.data(),
               static_cast<int>(reactions_.size()),
               efficiencies_.data(),
               mv.species,
               n,
               static_cast<scalar>(universalGasConstant()),
               nullptr,
               0,
               settings_.minKc};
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

// ------------------------------------------------- stiff cells on the host

namespace {
// VELA_CHEM_HOST: 0 off, 1 on (default: on in GPU builds, off on the CPU
// backend, where it only tests the plumbing).
bool chemHostEnabled() {
    static const int env = [] {
        const char* e = std::getenv("VELA_CHEM_HOST");
        return e && *e ? std::atoi(e) : -1;
    }();
#if defined(VELA_ENABLE_CUDA)
    return env != 0;
#else
    return env == 1;
#endif
}
double envDouble(const char* name, double def) {
    const char* e = std::getenv(name);
    return e && *e ? std::atof(e) : def;
}

// A100, counterFlowFlame2D (4000 cells), ms/step one thread / warp per cell:
// GRI-Mech 53 species 86.2 / 43.3, DLR 36 species 51.3 / 28.9, H2 10 species
// 9.8 / 9.2, 5 species 5.1 / 5.7; aachenBomb spray (5 species) 82 / 124.
[[maybe_unused]] constexpr int WARP_MIN_SPECIES_DEFAULT = 10;  // used by GPU builds

// VELA_CHEM_WARP: 0 one thread per cell, 1 warp per cell with the results
// of the one-thread integrator, 2 warp per cell over all lanes. Unset: 1
// in GPU builds for mechanisms of at least VELA_CHEM_WARP_MIN_SPECIES
// species (default WARP_MIN_SPECIES_DEFAULT), whose cells cost alike and fill
// a warp's lanes; 0 otherwise (the CPU backend has one lane per cell).
int chemWarpMode(int nSpecie) {
    static const int env = [] {
        const char* e = std::getenv("VELA_CHEM_WARP");
        return e && *e ? std::atoi(e) : -1;
    }();
    if (env >= 0) return env;
#if defined(VELA_ENABLE_CUDA)
    static const int minSpecies = static_cast<int>(envDouble("VELA_CHEM_WARP_MIN_SPECIES", WARP_MIN_SPECIES_DEFAULT));
    return nSpecie >= minSpecies ? 1 : 0;
#else
    (void)nSpecie;
    return 0;
#endif
}
}  // namespace

void Chemistry::scatterHostChemistry(label K, int hostFailed) {
    const int n = nSpecie_;
    const label nc = nCells_;
    const scalar* v = hostVals_.data();
    const int* ix = hostInts_.data();
    scalar* RR = RR_.data();
    scalar* dtChem = deltaTChem_.data();
    scalar* dtMinC = dtMin_.data();
    int* cost = cost_.data();
    int* failed = failed_.data();
    parallel_for(
        K, VELA_LAMBDA(label k) {
            const label c = ix[2 * k];
            const scalar* x = v + static_cast<std::size_t>(k) * (n + 2);
            for (int i = 0; i < n; ++i) RR[static_cast<std::size_t>(i) * nc + c] = x[i];
            dtChem[c] = x[n];
            dtMinC[c] = x[n + 1];
            cost[c] = ix[2 * k + 1];
            if (k == 0 && hostFailed) failed[0] = 1;
        });
}

struct Chemistry::HostChem {
    std::vector<ReactionData> reactions;
    std::vector<scalar> eff;
    std::vector<ThermoProperties> species;
    std::vector<std::vector<scalar>> Y;
    std::vector<const scalar*> Yp;
    std::vector<scalar> T, p, psi, rho, dtChem, dtCells, RR, dtMin;
    std::vector<int> cost;
    CellChem A{};
    label nScalar = 0, nInt = 0;
    int failed = 0;
};

// The cells to solve on the host: with the cells sorted by the work of the
// last solve (c1 >= c2 >= ...), the first K minimise max(R c_{K+1}, S_K/H):
// the kernel lasts about as long as its costliest cell, R times slower per
// unit of work than a host thread, and H host threads share the K cells'
// work S_K. R (VELA_CHEM_HOST_RATIO, default 300; A100 aachenBomb: 30 -> 103, 100 -> 86,
// 200-1000 -> 81-84, off 117 ms/step) and H (VELA_CHEM_HOST_THREADS,
// default 4, not the machine's thread count, so that every machine picks the
// same cells) are fixed: the choice depends on the work counts alone.
std::vector<label> Chemistry::hostChemistryCells(label nc) const {
    std::vector<label> cells;
    // Not while a CUDA graph is being captured: the host copies would not wait for it.
    if (!chemHostEnabled() || detail::capturing() || static_cast<label>(costHost_.size()) != nc || nc == 0)
        return cells;
    const double R = envDouble("VELA_CHEM_HOST_RATIO", 300);
    const double H = std::max(1.0, envDouble("VELA_CHEM_HOST_THREADS", 4));
    const label kMax = std::min<label>(nc, 65536);
    std::vector<label> idx(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) idx[static_cast<std::size_t>(c)] = c;
    auto costlier = [&](label a, label b) {
        const int ca = costHost_[static_cast<std::size_t>(a)], cb = costHost_[static_cast<std::size_t>(b)];
        return ca != cb ? ca > cb : a < b;
    };
    if (kMax < nc) {
        std::nth_element(idx.begin(), idx.begin() + kMax, idx.end(), costlier);
        std::sort(idx.begin(), idx.begin() + kMax, costlier);
    } else {
        std::sort(idx.begin(), idx.end(), costlier);
    }
    auto costAt = [&](label k) {
        return k < nc ? double(costHost_[static_cast<std::size_t>(idx[static_cast<std::size_t>(k)])]) : 0.0;
    };
    double best = R * costAt(0), S = 0;
    label bestK = 0;
    for (label k = 1; k <= kMax; ++k) {
        S += costAt(k - 1);
        const double t = std::max(R * costAt(k), S / H);
        if (t < best) {
            best = t;
            bestK = k;
        }
        if (S / H > best) break;
    }
    cells.assign(idx.begin(), idx.begin() + bestK);
    std::sort(cells.begin(), cells.end());
    return cells;
}

void Chemistry::startHostChemistry(const void* cellChem, const std::vector<label>& cells, const scalar* deltaTCells,
                                   label nScalar, label nInt) {
    const CellChem& D = *static_cast<const CellChem*>(cellChem);
    if (!host_) {
        host_ = std::make_shared<HostChem>();
        host_->reactions = reactions_.toHost();
        host_->eff = efficiencies_.toHost();
        host_->species = thermo_.settings().speciesProps;
    }
    HostChem& h = *host_;
    const label nc = D.nc;
    const int n = D.m.n;
    auto pull = [&](const scalar* d, std::vector<scalar>& v) {
        v.resize(static_cast<std::size_t>(nc));
        mem::copyBackendToHost(v.data(), d, sizeof(scalar) * static_cast<std::size_t>(nc));
    };
    h.Y.resize(static_cast<std::size_t>(n));
    h.Yp.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        pull(thermo_.Y(i).internal().data(), h.Y[static_cast<std::size_t>(i)]);
        h.Yp[static_cast<std::size_t>(i)] = h.Y[static_cast<std::size_t>(i)].data();
    }
    pull(D.Tc, h.T);
    pull(D.pc, h.p);
    pull(D.psi, h.psi);
    if (D.rhoT) pull(D.rhoT, h.rho);
    pull(D.dtChem, h.dtChem);
    if (deltaTCells) pull(deltaTCells, h.dtCells);
    h.RR.resize(static_cast<std::size_t>(n) * static_cast<std::size_t>(nc));
    h.dtMin.resize(static_cast<std::size_t>(nc));
    h.cost.resize(static_cast<std::size_t>(nc));
    h.A = D;
    h.A.m.R = h.reactions.data();
    h.A.m.eff = h.eff.empty() ? nullptr : h.eff.data();
    h.A.m.sp = h.species.data();
    h.A.Y = h.Yp.data();
    h.A.Tc = h.T.data();
    h.A.pc = h.p.data();
    h.A.psi = h.psi.data();
    h.A.rhoT = D.rhoT ? h.rho.data() : nullptr;
    h.A.dtChem = h.dtChem.data();
    h.A.dtMinC = h.dtMin.data();
    h.A.RR = h.RR.data();
    h.A.deltaTCells = deltaTCells ? h.dtCells.data() : nullptr;
    h.failed = 0;
    h.A.failed = &h.failed;
    h.A.cost = h.cost.data();
    h.nScalar = nScalar;
    h.nInt = nInt;
    (void)cells;
}

void Chemistry::finishHostChemistry(const std::vector<label>& cells) {
    // The kernels go first (they run while the host works).
    if (!detail::capturing()) detail::flushDeferredLaunches();
    HostChem& h = *host_;
    const label K = static_cast<label>(cells.size());
    const int n = h.A.m.n;
    const label nc = h.A.nc;
    std::atomic<label> next{0};
    std::atomic<int> failed{0};
    const int nt = std::max(1, std::min<int>(hostThreads(), static_cast<int>(K)));
    auto run = [&] {
        std::vector<scalar> w(static_cast<std::size_t>(h.nScalar));
        std::vector<int> iw(static_cast<std::size_t>(h.nInt));
        CellChem A = h.A;
        int f = 0;
        A.failed = &f;
        for (label k; (k = next.fetch_add(1)) < K;)
            solveCellChem(A, cells[static_cast<std::size_t>(k)], w.data(), iw.data(), 1);
        if (f) failed = 1;
    };
    std::vector<std::thread> pool;
    CaseFrame* const frame = currentCaseFrame();
    for (int t = 1; t < nt; ++t)
        pool.emplace_back([&run, frame] {
            const CaseFrameScope caseFrame(frame);  // the case's settings (vela ensemble)
            run();
        });
    run();
    for (std::thread& th : pool) th.join();
    // Back into the device arrays: per host cell its rates, time steps and work.
    std::vector<scalar> vals(static_cast<std::size_t>(K) * (static_cast<std::size_t>(n) + 2));
    std::vector<int> ints(static_cast<std::size_t>(K) * 2);
    for (label k = 0; k < K; ++k) {
        const label c = cells[static_cast<std::size_t>(k)];
        scalar* v = vals.data() + static_cast<std::size_t>(k) * (n + 2);
        for (int i = 0; i < n; ++i) v[i] = h.RR[static_cast<std::size_t>(i) * nc + c];
        v[n] = h.dtChem[static_cast<std::size_t>(c)];
        v[n + 1] = h.dtMin[static_cast<std::size_t>(c)];
        ints[static_cast<std::size_t>(2 * k)] = c;
        ints[static_cast<std::size_t>(2 * k + 1)] = h.cost[static_cast<std::size_t>(c)];
    }
    hostVals_.assign(vals);
    hostInts_.assign(ints);
    scatterHostChemistry(K, failed.load());
}

}  // namespace vela::thermo
