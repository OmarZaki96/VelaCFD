// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// hePsiThermo / heRhoThermo for a pure mixture: property evaluation on the
// device, the energy boundary conditions derived from T's, and reading of
// constant/thermophysicalProperties.
#include "vela/thermo/fluid_thermo.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>

#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/jump_cyclic.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/thermo_kernels.hpp"
#include "vela/utilities/chemkin_to_foam.hpp"

namespace vela::thermo {

// OpenFOAM 13's thermophysical library: Foundation cases, and legacy
// applications run on them.
namespace {
bool of13Thermo() { return io::foundationDialect() || io::foundationLegacy(); }
}  // namespace

double universalGasConstant() {
    // OpenFOAM Foundation (13) has no NA in etc/controlDict: its built-in
    // default 6.02214e+23 applies (v1912's file gives 6.0221417930e+23).
    return 1e3 * ((of13Thermo() ? kAvogadroFoundation : kAvogadro) * kBoltzmann);
}

namespace {

using L = io::UnreadLevel;

// OpenFOAM's standard temperature (thermodynamicConstants Tstd) [K].
constexpr double kTstd = 298.15;

// The coefficients of a <8> polynomial, keyword <name><8>.
// OpenFOAM 13's Function2s::UniformTable: low (p T), high (p T) and the
// m x n values; the values live as long as the program (ThermoProperties
// carries their device pointer).
ThermoProperties::Table2 readUniformTable2(const io::Dictionary& parent, const std::string& name) {
    static std::vector<std::unique_ptr<Array<scalar>>> store;
    const io::Dictionary& d = parent.subDict(name);
    const auto lo = d.get<std::vector<double>>("low");
    const auto hi = d.get<std::vector<double>>("high");
    if (lo.size() != 2 || hi.size() != 2)
        throw std::runtime_error(d.sourceName() + ": " + name + ": low and high need two values (p T)");
    io::TokenStream ts(d.lookupStream("values"), d.sourceName() + ": " + name + ": values");
    const io::Token& tm = ts.next();
    const io::Token& tn = ts.next();
    if (!tm.isLabel() || !tn.isLabel()) ts.error("expected the table sizes m n");
    const int m = static_cast<int>(tm.labelValue), n = static_cast<int>(tn.labelValue);
    if (m < 2 || n < 2) ts.error("the table needs at least 2 entries in each dimension");
    std::vector<scalar> v;
    v.reserve(static_cast<std::size_t>(m) * static_cast<std::size_t>(n));
    ts.expectPunct('(');
    for (int i = 0; i < m; ++i) {
        ts.expectPunct('(');
        for (int j = 0; j < n; ++j) {
            const io::Token& t = ts.next();
            if (!t.isNumber()) ts.error("expected a number");
            v.push_back(static_cast<scalar>(t.isLabel() ? static_cast<double>(t.labelValue) : t.scalarValue));
        }
        ts.expectPunct(')');
    }
    ts.expectPunct(')');
    ts.expectEnd();
    store.push_back(std::make_unique<Array<scalar>>(v));
    ThermoProperties::Table2 t;
    t.v = store.back()->data();
    t.m = m;
    t.n = n;
    t.x0 = static_cast<scalar>(lo[0]);
    t.y0 = static_cast<scalar>(lo[1]);
    t.dx = static_cast<scalar>((hi[0] - lo[0]) / (m - 1));
    t.dy = static_cast<scalar>((hi[1] - lo[1]) / (n - 1));
    return t;
}

void readPoly(const io::Dictionary& d, const std::string& name, scalar (&c)[ThermoProperties::kPoly]) {
    const std::string key = name + "<" + std::to_string(ThermoProperties::kPoly) + ">";
    const auto v = d.get<std::vector<double>>(key);
    if (v.size() != static_cast<std::size_t>(ThermoProperties::kPoly))
        throw std::runtime_error(d.sourceName() + ": " + key + " needs " + std::to_string(ThermoProperties::kPoly) +
                                 " coefficients");
    for (int i = 0; i < ThermoProperties::kPoly; ++i) c[i] = static_cast<scalar>(v[static_cast<std::size_t>(i)]);
}

// A nonUniformTable ((T value) ...) of keyword name into table k of p: the
// temperatures, the values in y and the jump-table step 0.9 min(dT).
void readTable(const io::Dictionary& d, const std::string& name, ThermoProperties& p, int k,
               scalar (&y)[ThermoProperties::kPoly]) {
    const auto rows = d.get<std::vector<std::array<double, 2>>>(name);
    if (rows.size() < 2) throw std::runtime_error(d.sourceName() + ": table " + name + " has fewer than 2 entries");
    if (rows.size() > static_cast<std::size_t>(ThermoProperties::kPoly))
        io::refuse("thermophysicalProperties", d.sourceName() + ": table " + name + " has more than " +
                                                   std::to_string(ThermoProperties::kPoly) +
                                                   " rows (not implemented yet)");
    scalar dT = std::numeric_limits<scalar>::max();
    for (std::size_t i = 0; i < rows.size(); ++i) {
        p.tabT[k][i] = static_cast<scalar>(rows[i][0]);
        y[i] = static_cast<scalar>(rows[i][1]);
        if (i > 0) {
            if (!(p.tabT[k][i] > p.tabT[k][i - 1]))
                throw std::runtime_error(d.sourceName() + ": table " + name + ": the temperatures must increase");
            dT = std::min(dT, p.tabT[k][i] - p.tabT[k][i - 1]);
        }
    }
    p.tabN[k] = static_cast<int>(rows.size());
    p.tabDT[k] = dT * scalar(0.9);
}

const std::vector<io::UnreadRule> thermoRules = {
    // Comments and alternatives that tutorials keep in the file.
    {"mixture/specie/nMoles", L::quiet},
    {"*/specie/nMoles", L::quiet},  // multi-component species
    {"mixture/specie/massFraction", L::quiet},
    // pRef of the buoyant tutorials (hotRoom), which OpenFOAM v1912 does
    // not read either.
    {"pRef", L::quiet},
    // The XiFoam tutorials keep the inhomogeneous mixtures' air-fuel ratio
    // and Sutherland coefficients next to const transport; v1912 reads
    // neither for a homogeneousMixture with const transport.
    {"stoichiometricAirFuelMassRatio", L::quiet},
    {"*/transport/As", L::quiet},
    {"*/transport/Ts", L::quiet},
    // An equationOfState dictionary kept for another equation of state
    // (the chtMultiRegionTwoPhaseEulerFoam tutorials: rho beside
    // perfectGas), which OpenFOAM does not read either.
    {"mixture/equationOfState", L::quiet},
};

std::string word(const io::Dictionary& d, const char* key) { return d.get<std::string>(key); }

// constAnIso: kappa (k1 k2 k3) along the axes e1, e2, e3 of the file's
// cartesian coordinateSystem; returns sum k_i e_i e_i^T in global axes.
// The rotation is given by two orthogonal axes (rotation or
// coordinateRotation, type axes or axesRotation) or is none.
SymmTensor anisotropicKappa(const io::Dictionary& d, const Vec3& k, const std::string& file) {
    const auto refuse = [&](const std::string& what) {
        io::refuse("thermophysicalProperties", file + ": constAnIso " + what);
    };
    if (!d.isDict("coordinateSystem"))
        throw std::runtime_error(file + ": transport constAnIso needs a coordinateSystem dictionary");
    const io::Dictionary& cs = d.subDict("coordinateSystem");
    const std::string type = cs.getOrDefault<std::string>("type", "cartesian");
    if (type != "cartesian") refuse("coordinateSystem type " + type + " (cartesian is supported)");
    if (cs.found("origin")) cs.findEntry("origin")->markUsed();  // a translation: no effect on kappa
    Vec3 e[3] = {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
    const io::Dictionary* rd = cs.isDict("rotation")             ? &cs.subDict("rotation")
                               : cs.isDict("coordinateRotation") ? &cs.subDict("coordinateRotation")
                                                                 : nullptr;
    const io::Dictionary& axes = rd ? *rd : cs;
    if (rd) {
        const std::string rt = rd->getOrDefault<std::string>("type", "axes");
        if (rt == "none") return SymmTensor(k.x, 0, 0, k.y, 0, k.z);
        if (rt != "axes" && rt != "axesRotation")
            refuse("rotation type " + rt + " (axes, axesRotation and none are supported)");
    }
    const bool h1 = axes.found("e1"), h2 = axes.found("e2"), h3 = axes.found("e3");
    if (h1 + h2 + h3 == 0 && !rd) return SymmTensor(k.x, 0, 0, k.y, 0, k.z);
    if (h1 + h2 + h3 != 2) refuse("rotation: give exactly two of e1, e2, e3");
    const auto unit = [&](const char* key) {
        const Vec3 v = axes.get<Vec3>(key);
        const scalar m = mag(v);
        if (!(m > 0)) throw std::runtime_error(file + ": coordinate axis " + key + " is zero");
        return v / m;
    };
    const auto cross = [](const Vec3& a, const Vec3& b) {
        return Vec3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    };
    Vec3 a, b;
    if (h1 && h3) {
        a = unit("e1");
        b = unit("e3");
        e[0] = a, e[2] = b, e[1] = cross(b, a);
    } else if (h1 && h2) {
        a = unit("e1");
        b = unit("e2");
        e[0] = a, e[1] = b, e[2] = cross(a, b);
    } else {
        a = unit("e2");
        b = unit("e3");
        e[1] = a, e[2] = b, e[0] = cross(a, b);
    }
    const scalar ab = a.x * b.x + a.y * b.y + a.z * b.z;
    if (ab > scalar(1e-9) || ab < scalar(-1e-9)) refuse("rotation: axes that are not orthogonal");
    const scalar kk[3] = {k.x, k.y, k.z};
    SymmTensor K;
    for (int i = 0; i < 3; ++i) {
        const Vec3& v = e[i];
        K.xx += kk[i] * v.x * v.x;
        K.xy += kk[i] * v.x * v.y;
        K.xz += kk[i] * v.x * v.z;
        K.yy += kk[i] * v.y * v.y;
        K.yz += kk[i] * v.y * v.z;
        K.zz += kk[i] * v.z * v.z;
    }
    return K;
}

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or "x x [dims] 1;".
double dimensionedValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return it->number();
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

}  // namespace

namespace {

// OpenFOAM Foundation solids in the v1912 form (heSolidThermo, pureMixture,
// constIso, hConst, rhoConst, sensibleEnthalpy):
// - thermoType constSolidThermo with uniform rho, Cv and kappa;
// - heSolidThermo with constIsoSolid transport, eConst thermo and
//   sensibleInternalEnergy.
// With a constant density e and h differ by the constant p/rho, so the
// energy equation is the same with Cp = Cv. Nothing for other files.
// keepEnergy: a stationary phase of an OpenFOAM 13 multiphaseEuler case,
// which solves for e (its ddt(alpha rho he) sees e, not e + p/rho), so the
// eConst form and internal energy stay.
std::optional<io::Dictionary> foundationSolidThermo(const io::Dictionary& d, const std::string& file, bool keepEnergy) {
    const io::Entry* te = d.findEntry("thermoType");
    // A solidDisplacement region's solidDisplacementThermo (no thermoType):
    // uniform rho, Cv and kappa as constSolidThermo's, with the elastic
    // properties the displacement solver reads.
    const bool displacement = !te && d.findDict("E") && d.findDict("Cv") && d.findDict("kappa");
    if (!te && !displacement) return std::nullopt;
    if (displacement)
        for (const char* k : {"E", "nu", "alphav", "planeStress", "thermalStress"})
            if (const io::Entry* e = d.findEntry(k)) {
                e->markUsed();
                if (e->isDict())
                    for (const io::Entry* x : e->dict().entries()) x->markUsed();
            }
    std::string rho, cv, kappa, hf = "0";
    // OpenFOAM 13/14 anisotropic solids: Kappa (a diagonal, as a vector)
    // turned by the coordinateSystem of the region's thermophysicalTransport
    // (model anisotropic). VelaCFD: v1912's constAnIso form.
    bool aniso = false;
    std::string coordinateSystem;
    const auto anisotropicTransport = [&] {
        aniso = true;
        const std::string tf = (std::filesystem::path(file).parent_path() / "thermophysicalTransport").string();
        if (!io::fileExists(tf))
            throw std::runtime_error(file + ": an anisotropic solid needs " + tf + " with model anisotropic");
        io::ParseOptions po;
        const io::Dictionary t = io::readDictionary(tf, po);
        io::notices().watch(t, tf);
        if (t.getOrDefault<std::string>("model", "isotropic") != "anisotropic")
            io::refuse("thermophysicalTransport",
                       tf + ": an anisotropic solid with model " + t.getOrDefault<std::string>("model", "isotropic"));
        if (t.found("zones"))
            io::refuse("thermophysicalTransport", tf + ": anisotropic zones (coordinate systems per cellZone)");
        if (t.getOrDefault<bool>("boundaryAligned", false))
            io::refuse("thermophysicalTransport", tf + ": anisotropic boundaryAligned true");
        coordinateSystem = "coordinateSystem {\n" + t.subDict("coordinateSystem").toString() + "}\n";
    };
    if (displacement || te->isStream()) {
        const std::string tt = displacement ? "constSolidThermo" : d.get<std::string>("thermoType");
        if (tt != "constSolidThermo" && tt != "constAnisoSolidThermo") return std::nullopt;
        const auto uniform = [&](const char* key) {
            const io::Dictionary* pd = d.findDict(key);
            if (!pd)
                throw std::runtime_error(file + ": constSolidThermo needs " + key + " { type uniform; value ...; }");
            const std::string type = pd->get<std::string>("type");
            if (type != "uniform")
                io::refuse("thermophysicalProperties",
                           file + ": constSolidThermo " + key + " of type " + type + " (uniform is supported)");
            return io::toString(pd->lookupStream("value"));
        };
        rho = uniform("rho");
        cv = uniform("Cv");
        if (tt == "constAnisoSolidThermo") {
            kappa = uniform("Kappa");
            anisotropicTransport();
        } else {
            kappa = uniform("kappa");
        }
    } else {
        const io::Dictionary& tt = te->dict();
        if (tt.getOrDefault<std::string>("type", "") != "heSolidThermo") return std::nullopt;
        const bool anisoTransport = tt.getOrDefault<std::string>("transport", "") == "constAnisoSolid";
        if ((!anisoTransport && tt.getOrDefault<std::string>("transport", "") != "constIsoSolid") ||
            tt.getOrDefault<std::string>("thermo", "") != "eConst" ||
            tt.getOrDefault<std::string>("energy", "") != "sensibleInternalEnergy")
            return std::nullopt;
        for (const char* k : {"mixture", "equationOfState", "specie"})
            if (const io::Entry* e = tt.findEntry(k)) e->markUsed();
        const std::string mixture = tt.get<std::string>("mixture");
        if ((mixture != "pureMixture" && mixture != "zonalMixture") ||
            tt.get<std::string>("equationOfState") != "rhoConst")
            return std::nullopt;
        if (mixture == "zonalMixture" && anisoTransport)
            io::refuse("thermophysicalProperties", file + ": constAnisoSolid transport in a zonalMixture");
        if (mixture == "zonalMixture") {
            // OpenFOAM 14 zonalMixture: one sub-dictionary per name of the
            // `zones` list, each a cellZone; the zones must not overlap and
            // must cover the mesh (VelaCFD: pureZoneMixture entries with
            // OpenFOAM 14's zone rules).
            const std::vector<std::string> zones = d.get<std::vector<std::string>>("zones");
            if (zones.empty()) throw std::runtime_error(file + ": zonalMixture has an empty zones list");
            std::string entries;
            for (const std::string& z : zones) {
                const io::Dictionary& m = d.subDict(z);
                std::string zhf = "0";
                const io::Dictionary& th = m.subDict("thermodynamics");
                if (th.found("hf")) zhf = io::toString(th.lookupStream("hf"));
                if (th.found("Hf")) zhf = io::toString(th.lookupStream("Hf"));
                if (const io::Dictionary* sp = m.findDict("specie"))
                    for (const io::Entry* e : sp->entries()) e->markUsed();
                entries += z + " { specie { molWeight 1; } equationOfState { rho " +
                           io::toString(m.subDict("equationOfState").lookupStream("rho")) + "; } thermodynamics { Cp " +
                           io::toString(th.lookupStream("Cv")) + "; Hf " + zhf + "; } transport { kappa " +
                           io::toString(m.subDict("transport").lookupStream("kappa")) + "; } }\n";
            }
            return io::parseDictionary(
                "thermoType { type heSolidThermo; mixture pureZoneMixture; transport constIso; "
                "thermo hConst; equationOfState rhoConst; specie specie; "
                "energy sensibleEnthalpy; }\nzonalZones yes;\nmixture {\n" +
                    entries + "}\n",
                file);
        }
        const io::Dictionary& m = d.subDict("mixture");
        rho = io::toString(m.subDict("equationOfState").lookupStream("rho"));
        const io::Dictionary& th = m.subDict("thermodynamics");
        cv = io::toString(th.lookupStream("Cv"));
        if (th.found("hf")) hf = io::toString(th.lookupStream("hf"));
        if (th.found("Hf")) hf = io::toString(th.lookupStream("Hf"));
        if (anisoTransport) {
            kappa = io::toString(m.subDict("transport").lookupStream("kappa"));
            anisotropicTransport();
        } else {
            kappa = io::toString(m.subDict("transport").lookupStream("kappa"));
        }
        if (const io::Dictionary* sp = m.findDict("specie"))
            for (const io::Entry* e : sp->entries()) e->markUsed();
    }
    const std::string transport = aniso ? "constAnIso" : "constIso";
    if (aniso && keepEnergy) io::refuse("thermophysicalProperties", file + ": an anisotropic stationary phase");
    if (keepEnergy)
        return io::parseDictionary(
            "thermoType { type heSolidThermo; mixture pureMixture; transport constIso; "
            "thermo eConst; equationOfState rhoConst; specie specie; "
            "energy sensibleInternalEnergy; }\n"
            "mixture { specie { molWeight 1; } equationOfState { rho " +
                rho + "; } thermodynamics { Cv " + cv + "; Hf " + hf + "; } transport { kappa " + kappa + "; } }\n",
            file);
    return io::parseDictionary("thermoType { type heSolidThermo; mixture pureMixture; transport " + transport +
                                   "; thermo hConst; equationOfState rhoConst; specie specie; "
                                   "energy sensibleEnthalpy; }\n"
                                   "mixture { specie { molWeight 1; } equationOfState { rho " +
                                   rho + "; } thermodynamics { Cp " + cv + "; Hf " + hf + "; } transport { kappa " +
                                   kappa + "; } }\n" + coordinateSystem,
                               file);
}

}  // namespace

ThermoSettings readThermophysicalProperties(const io::Case& c, const std::string& phase, bool constMultiComponent) {
    ThermoSettings s;
    const std::string suffix = phase.empty() ? "" : "." + phase;
    s.file = c.constantDir() + "/thermophysicalProperties" + suffix;
    // OpenFOAM Foundation (v9+) keeps the thermophysical model in
    // physicalProperties.
    if (!io::fileExists(s.file) && io::fileExists(c.constantDir() + "/physicalProperties" + suffix))
        s.file = c.constantDir() + "/physicalProperties" + suffix;
    if (!io::fileExists(s.file)) {
        io::refuse("thermophysicalProperties",
                   "constant/thermophysicalProperties (or physicalProperties) not found; compressible solvers "
                   "need it");
    }
    io::Dictionary d = io::readDictionary(s.file, c.parseOptions());
    io::notices().watch(d, s.file, thermoRules);
    if (of13Thermo()) {
        if (std::optional<io::Dictionary> solid = foundationSolidThermo(d, s.file, !phase.empty()))
            return parseThermoSettings(std::move(*solid), s.file, &c, constMultiComponent);
    }
    return parseThermoSettings(std::move(d), s.file, &c, constMultiComponent);
}

// Formation enthalpy: Hf (ESI), hf (OpenFOAM Foundation).
static double formationEnthalpy(const io::Dictionary& td) {
    return td.found("Hf") || !td.found("hf") ? td.get<double>("Hf") : td.get<double>("hf");
}

ThermoSettings parseThermoSettings(io::Dictionary dict, const std::string& source, const io::Case* cp,
                                   bool constMultiComponent) {
    ThermoSettings s;
    s.file = source;
    s.dict = std::move(dict);
    const io::Dictionary& tt = s.dict.subDict("thermoType");
    s.type = word(tt, "type");
    std::string mixture = word(tt, "mixture");
    // OpenFOAM Foundation's multicomponentMixture mixes the thermodynamic and
    // transport coefficients by mass fraction, as v1912's
    // multiComponentMixture; its defaultSpecie is v1912's inertSpecie.
    // With chemistry on, its reactions are chemistryProperties' `reactions`
    // (v1912: reactingMixture with a foamChemistryFile).
    io::Dictionary foundationChem;
    bool foundationReacting = false;
    if (of13Thermo() && mixture == "coefficientWilkeMulticomponentMixture") {
        s.wilke = true;
        mixture = "multicomponentMixture";
    }
    if (of13Thermo() && mixture == "multicomponentMixture") {
        mixture = "multiComponentMixture";
        if (s.dict.found("defaultSpecie") && !s.dict.found("inertSpecie"))
            s.dict.setText("inertSpecie", s.dict.get<std::string>("defaultSpecie"));
        // (a phase's: chemistryProperties.<phase> next to physicalProperties.<phase>)
        std::string phaseSuffix;
        {
            const std::string fn = std::filesystem::path(source).filename().string();
            const std::size_t dot = fn.find('.');
            if (dot != std::string::npos) phaseSuffix = fn.substr(dot);
        }
        const std::filesystem::path cpf =
            std::filesystem::path(source).parent_path() / ("chemistryProperties" + phaseSuffix);
        std::error_code ec;
        if (cp && io::fileExists(cpf.string())) {  // (or its .orig, as OpenFOAM reads it)
            foundationChem = io::readDictionary(cpf.string(), cp->parseOptions());
            if (foundationChem.getOrDefault<bool>("chemistry", true) && foundationChem.findDict("reactions")) {
                mixture = "reactingMixture";
                foundationReacting = true;
                // OpenFOAM 13 reaction types drop v1912's "Reaction" suffix.
                io::Dictionary& rs = *foundationChem.findDict("reactions");
                for (const std::string& k : rs.keys()) {
                    io::Dictionary* r = rs.findDict(k);
                    if (!r || !r->found("type")) continue;
                    std::string t = r->get<std::string>("type");
                    // ... and capitalise the rate type: reversibleThirdBodyArrhenius
                    // is v1912's reversiblethirdBodyArrheniusReaction.
                    for (const char* pre : {"nonEquilibriumReversible", "irreversible", "reversible"}) {
                        const std::string p = pre;
                        if (t.compare(0, p.size(), p) != 0) continue;
                        for (const char* lower : {"thirdBody", "powerSeries", "infinite"}) {
                            const std::string l = lower;
                            if (t.size() >= p.size() + l.size() &&
                                t.compare(p.size() + 1, l.size() - 1, l, 1, std::string::npos) == 0 &&
                                t[p.size()] == static_cast<char>(std::toupper(static_cast<unsigned char>(l[0]))))
                                t[p.size()] = l[0];
                        }
                        break;
                    }
                    if (t.size() < 8 || t.compare(t.size() - 8, 8, "Reaction") != 0) t += "Reaction";
                    r->setText("type", t);
                }
            }
        }
        // The single-step combustion models (OpenFOAM 13 singleStepCombustion)
        // read their one reaction from combustionProperties' `reaction` and the
        // fuel from this file: v1912's singleStepReactingMixture. The rate is
        // never used (a zero Arrhenius rate stands for it).
        const std::filesystem::path cbf =
            io::combustionPropertiesFile(std::filesystem::path(source).parent_path().string());
        if (cp && !cbf.empty() && std::filesystem::is_regular_file(cbf, ec)) {
            const io::Dictionary cb = io::readDictionary(cbf.string(), cp->parseOptions());
            const std::string m = io::combustionModelName(cb, "none");
            const io::Dictionary* rd = cb.findDict("reaction");
            if (rd && (m == "infinitelyFastChemistry" || m == "EDM" || m == "FSD" || m == "diffusion")) {
                mixture = "singleStepReactingMixture";
                foundationReacting = true;
                foundationChem =
                    io::parseDictionary("reactions { singleStep { type irreversibleArrheniusReaction; reaction \"" +
                                            rd->get<std::string>("reaction") + "\"; A 0; beta 0; Ta 0; } }",
                                        cbf.string(), cp->parseOptions());
                if (!s.dict.found("fuel")) throw std::runtime_error(s.file + ": keyword fuel is undefined");
                s.fuel = s.dict.get<std::string>("fuel");
            }
        }
    }
    const auto refuseModel = [&](const std::string& what, const std::string& name, const std::string& supported) {
        io::refuse("thermophysicalProperties",
                   s.file + ": " + what + " " + name + " is not implemented (supported: " + supported + ")");
    };
    if (s.type != "hePsiThermo" && s.type != "heRhoThermo" && s.type != "heSolidThermo" && s.type != "heheuPsiThermo")
        refuseModel("type", s.type, "hePsiThermo, heRhoThermo, heSolidThermo, heheuPsiThermo");
    s.mixture = mixture;
    const bool premixed = s.type == "heheuPsiThermo";
    const bool singleStep = mixture == "singleStepReactingMixture";
    const bool multi = !premixed && (mixture == "multiComponentMixture" || mixture == "reactingMixture" || singleStep);
    const bool egr13 = premixed && mixture == "inhomogeneousEGRMixture" && of13Thermo();
    // OpenFOAM 13's leanInhomogeneousMixture is v1912's inhomogeneousMixture:
    // species {ft, b}, the fuel fraction fu = b ft + (1 - b) fres(ft).
    const bool lean13 = premixed && mixture == "leanInhomogeneousMixture" && of13Thermo();
    if (premixed && mixture != "homogeneousMixture" && mixture != "inhomogeneousMixture" && !egr13 && !lean13)
        refuseModel("mixture", mixture + " with heheuPsiThermo",
                    of13Thermo() ? "homogeneousMixture, inhomogeneousMixture, "
                                   "leanInhomogeneousMixture, inhomogeneousEGRMixture"
                                 : "homogeneousMixture, inhomogeneousMixture");
    // OpenFOAM v2606 pureZoneMixture: per-cellZone solid properties.
    const bool zoneMix = mixture == "pureZoneMixture";
    if (zoneMix && s.type != "heSolidThermo") refuseModel("mixture", mixture + " with " + s.type, "heSolidThermo");
    if (!premixed && mixture != "pureMixture" && !multi && !zoneMix)
        refuseModel("mixture", mixture,
                    "pureMixture, multiComponentMixture, reactingMixture, singleStepReactingMixture");
    if (multi && s.type == "heSolidThermo") refuseModel("mixture", mixture + " with heSolidThermo", "pureMixture");
    if (tt.found("properties")) {
        // liquidThermo: heRhoThermo, pureMixture, `properties liquid` and
        // `mixture { <liquid>; }` (OpenFOAM Foundation also takes a
        // `<liquid> { ... }` dictionary overriding its coefficients).
        const std::string props = word(tt, "properties");
        if (props != "liquid") refuseModel("properties", props, "liquid");
        const bool v1912 = !of13Thermo();
        if (s.type != "heRhoThermo" || mixture != "pureMixture")
            refuseModel("thermoType", s.type + " " + mixture + " with properties liquid", "heRhoThermo pureMixture");
        const std::string energy = word(tt, "energy");
        if (energy != "sensibleInternalEnergy" && energy != "sensibleEnthalpy")
            refuseModel("energy", energy + " with properties liquid", "sensibleInternalEnergy, sensibleEnthalpy");
        const io::Dictionary& mix = s.dict.subDict("mixture");
        const std::vector<std::string> keys = mix.keys();
        if (keys.empty()) throw std::runtime_error(s.file + ": mixture names no liquid");
        const std::string name = keys.front();
        // (v1912 reads a `<liquid> { ... }` dictionary with defaultCoeffs and
        // <liquid>Coeffs, a different layout)
        if (v1912 && mix.isDict(name))
            refuseModel("mixture", name + " { ... } with properties liquid in v1912 cases",
                        "a built-in liquid named as `mixture { " + name + "; }`");
        const LiquidProperties defaults = makeLiquid(name);
        const LiquidProperties l = mix.isDict(name) ? makeLiquid(name, &mix.subDict(name)) : defaults;
        ThermoProperties& p = s.props;
        p.energy = energy == "sensibleEnthalpy" ? ThermoProperties::sensibleEnthalpy
                                                : ThermoProperties::sensibleInternalEnergy;
        p.capacity = ThermoProperties::liquidCapacity;
        p.eos = ThermoProperties::liquid;
        p.transport = ThermoProperties::liquidTransport;
        p.W = static_cast<scalar>(l.W);
        p.RR = static_cast<scalar>(universalGasConstant());
        p.R = static_cast<scalar>(universalGasConstant() / l.W);
        const auto pack = [](const NsrdsFunc& f, scalar* a) {
            a[0] = static_cast<scalar>(f.form);
            for (int i = 0; i < 6; ++i) a[i + 1] = static_cast<scalar>(f.c[i]);
        };
        pack(l.rho, p.rhoC);
        pack(l.Cp, p.CpC);
        pack(l.h, p.hC);
        pack(l.mu, p.muC);
        pack(l.kappa, p.kappaC);
        pack(l.sigma, p.lo);
        // hf = h(Tstd) of the built-in coefficients (OpenFOAM sets it
        // before reading a coefficient dictionary).
        p.Hf = static_cast<scalar>(defaults.h(kTstd));
        // v1912: hs = ha = h(T), hc = 0 and es = hs - p/rho.
        if (v1912) {
            p.Hf = 0;
            p.liquidEsPv = 1;
        }
        s.dpdt = s.dict.getOrDefault<bool>("dpdt", true);
        return s;
    }
    const std::string transport = word(tt, "transport");
    const std::string thermo = word(tt, "thermo");
    const std::string eos = word(tt, "equationOfState");
    const std::string specie = word(tt, "specie");
    const std::string energy = word(tt, "energy");
    const bool solid = s.type == "heSolidThermo";
    if (solid) {
        // Isotropic solid with constant properties (the multi-region
        // tutorials' form).
        if (transport != "constIso" && transport != "constAnIso")
            refuseModel("transport", transport, "constIso, constAnIso for heSolidThermo");
        const bool eForm = word(tt, "thermo") == "eConst" && word(tt, "energy") == "sensibleInternalEnergy";
        if (word(tt, "thermo") != "hConst" && !eForm)
            refuseModel("thermo", word(tt, "thermo"), "hConst for heSolidThermo");
        if (word(tt, "equationOfState") != "rhoConst")
            refuseModel("equationOfState", word(tt, "equationOfState"), "rhoConst for heSolidThermo");
        if (word(tt, "energy") != "sensibleEnthalpy" && !eForm)
            refuseModel("energy", word(tt, "energy"), "sensibleEnthalpy for heSolidThermo");
    } else if (transport != "const" && transport != "sutherland" && transport != "polynomial" && transport != "WLF" &&
               transport != "tabulated") {
        refuseModel("transport", transport,
                    io::foundationDialect() ? "const, sutherland, polynomial, WLF, tabulated (OpenFOAM 13)"
                                            : "const, sutherland, polynomial, WLF, tabulated (OpenFOAM.com)");
    }
    // OpenFOAM.com's tabulated forms (nonUniformTable): single-component.
    // OpenFOAM 13's: tabulated/hTabulated/rhoTabulated (uniform p-T
    // tables), a single-component fluid (the tables do not mix).
    const bool tabulatedForm =
        io::foundationDialect() && transport == "tabulated" && thermo == "hTabulated" && eos == "rhoTabulated";
    if (io::foundationDialect()) {
        if ((transport == "tabulated" || thermo == "hTabulated" || eos == "rhoTabulated") && (!tabulatedForm || multi))
            refuseModel("thermoType", transport + "/" + thermo + "/" + eos + " with " + mixture,
                        "tabulated/hTabulated/rhoTabulated with pureMixture (OpenFOAM 13)");
    } else if ((transport == "tabulated" || thermo == "hTabulated" || eos == "icoTabulated") && multi) {
        refuseModel("thermoType", transport + "/" + thermo + "/" + eos + " with " + mixture,
                    "tabulated, hTabulated and icoTabulated with pureMixture (OpenFOAM.com)");
    }
    // v1912 builds WLF only as WLF/eConst/rhoConst with internal energy
    // (heRhoThermo, pureMixture here).
    if (transport == "WLF" && (thermo != "eConst" || eos != "rhoConst" || energy != "sensibleInternalEnergy" || multi ||
                               s.type != "heRhoThermo"))
        refuseModel("thermoType", transport + "/" + thermo + "/" + eos + "/" + energy + " with " + mixture,
                    "WLF/eConst/rhoConst/sensibleInternalEnergy, heRhoThermo pureMixture");
    if (thermo != "hConst" && thermo != "eConst" && thermo != "hRefConst" && thermo != "eRefConst" &&
        thermo != "janaf" && thermo != "hPolynomial" && thermo != "hTabulated")
        refuseModel("thermo", thermo, "hConst, eConst, hRefConst, eRefConst, janaf, hPolynomial, hTabulated");
    if ((multi || solid) && (thermo == "hRefConst" || thermo == "eRefConst"))
        refuseModel("thermo", thermo + " with " + mixture, "single-component fluids");
    // v1912's multi-component thermos: sutherland/janaf/perfectGas, the
    // const transport with hConst or eConst and perfectGas, perfectFluid,
    // rhoConst or incompressiblePerfectGas, and (not single-step)
    // polynomial/hPolynomial/icoPolynomial.
    const bool gasForm = thermo == "janaf" && transport == "sutherland" && eos == "perfectGas";
    const bool constForm = transport == "const" && (thermo == "hConst" || thermo == "eConst") &&
                           (eos == "perfectGas" || eos == "perfectFluid" || eos == "rhoConst" ||
                            eos == "incompressiblePerfectGas" || (eos == "rPolynomial" && io::foundationDialect()));
    const bool polyForm = thermo == "hPolynomial" && transport == "polynomial" && eos == "icoPolynomial";
    // icoReactingMultiphaseInterFoam's phases: incompressible species with
    // constant or polynomial properties.
    const bool icoForm =
        constMultiComponent && mixture == "multiComponentMixture" &&
        (transport == "const" || transport == "polynomial") && (thermo == "hConst" || thermo == "hPolynomial") &&
        (eos == "rhoConst" || eos == "incompressiblePerfectGas" || eos == "icoPolynomial" || eos == "Boussinesq");
    if (multi && !gasForm && !(constForm && (mixture == "multiComponentMixture" || mixture == "reactingMixture")) &&
        !(polyForm && !singleStep) && !icoForm)
        refuseModel("thermoType", transport + "/" + thermo + "/" + eos + " with " + mixture,
                    "sutherland/janaf/perfectGas, const/hConst|eConst/perfectGas|perfectFluid|rhoConst|"
                    "incompressiblePerfectGas with multiComponentMixture, or polynomial/hPolynomial/icoPolynomial "
                    "with a multi-component mixture");
    if (eos != "perfectGas" && eos != "rhoConst" && eos != "incompressiblePerfectGas" && eos != "perfectFluid" &&
        eos != "rPolynomial" && eos != "icoPolynomial" && eos != "Boussinesq" && eos != "adiabaticPerfectFluid" &&
        eos != "PengRobinsonGas" && !(eos == "icoTabulated" && !io::foundationDialect()) && !tabulatedForm)
        refuseModel("equationOfState", eos,
                    "perfectGas, rhoConst, incompressiblePerfectGas, perfectFluid, rPolynomial, icoPolynomial, "
                    "Boussinesq, adiabaticPerfectFluid, PengRobinsonGas, icoTabulated");
    // v1912 builds PengRobinsonGas (pureMixture) with sutherland/hConst,
    // sutherland/janaf, polynomial/hPolynomial and polynomial/janaf and
    // enthalpy (heRhoThermo, hePsiThermo), and with sutherland/janaf and
    // internal energy (hePsiThermo only).
    if (eos == "PengRobinsonGas") {
        const bool hForm = (transport == "sutherland" && (thermo == "hConst" || thermo == "janaf")) ||
                           (transport == "polynomial" && (thermo == "hPolynomial" || thermo == "janaf"));
        const bool ok = energy == "sensibleEnthalpy"
                            ? hForm && (s.type == "heRhoThermo" || s.type == "hePsiThermo")
                            : transport == "sutherland" && thermo == "janaf" && s.type == "hePsiThermo";
        if (!ok || multi)
            refuseModel("thermoType",
                        transport + "/" + thermo + "/" + eos + "/" + energy + " with " + mixture + " (" + s.type + ")",
                        "pureMixture sutherland/hConst|janaf or polynomial/hPolynomial|janaf with enthalpy, or "
                        "sutherland/janaf with internal energy in hePsiThermo");
    }
    // v1912 builds Boussinesq with const/hConst, sutherland/hConst and
    // sutherland/janaf, and adiabaticPerfectFluid with const/hConst (both
    // energies) and const/eConst (internal energy), all single-component.
    // OpenFOAM Foundation cases also use const/eConst/Boussinesq with
    // internal energy: e = Cv (T - Tref) + esRef (Boussinesq adds no energy
    // and Cp = Cv), the same functions as the eConst thermo here.
    if (eos == "Boussinesq" || eos == "adiabaticPerfectFluid") {
        const bool ok =
            eos == "Boussinesq"
                ? ((transport == "const" && thermo == "hConst") ||
                   (transport == "sutherland" && (thermo == "hConst" || thermo == "janaf")) ||
                   (of13Thermo() && transport == "const" && thermo == "eConst" && energy == "sensibleInternalEnergy"))
                : (transport == "const" &&
                   (thermo == "hConst" || (thermo == "eConst" && energy == "sensibleInternalEnergy")));
        // icoReactingMultiphaseInterFoam's multi-component phases (icoForm)
        // take Boussinesq species too.
        if (!icoForm && (!ok || multi || s.type != "heRhoThermo"))
            refuseModel("thermoType", transport + "/" + thermo + "/" + eos + " with " + mixture + " (" + s.type + ")",
                        "heRhoThermo pureMixture with const/hConst, sutherland/hConst or sutherland/janaf for "
                        "Boussinesq; const/hConst or const/eConst (internal energy) for adiabaticPerfectFluid");
    }
    // OpenFOAM v1912 builds hePsiThermo only with perfectGas (psi = 0 otherwise).
    if (eos != "perfectGas" && eos != "PengRobinsonGas" && s.type == "hePsiThermo")
        refuseModel("equationOfState", eos + " with hePsiThermo", "perfectGas with hePsiThermo; use heRhoThermo");
    if (specie != "specie") refuseModel("specie", specie, "specie");
    if (premixed) {
        // XiFoam's thermo: janaf (or hConst, OpenFOAM 13's XiFluid
        // tutorials) with absolute enthalpy (absolute internal energy "ea"
        // not yet).
        if ((thermo != "janaf" && thermo != "hConst") || eos != "perfectGas")
            refuseModel("thermoType", thermo + "/" + eos + " with heheuPsiThermo",
                        "janaf/perfectGas, hConst/perfectGas");
        if (energy != "absoluteEnthalpy") refuseModel("energy", energy + " with heheuPsiThermo", "absoluteEnthalpy");
    } else if (energy != "sensibleEnthalpy" && energy != "sensibleInternalEnergy") {
        refuseModel("energy", energy, "sensibleEnthalpy, sensibleInternalEnergy");
    }

    const auto readSpecie = [&](const io::Dictionary& mix) {
        ThermoProperties p;
        p.foundationEosH = io::foundationLibraryForms();
        // `elements` (atom counts): only some mechanism reduction methods
        // read them (speciesAtoms).
        if (const io::Entry* el = mix.findEntry("elements"); el && el->isDict()) {
            for (const io::Entry* e : el->dict().entries()) e->markUsed();
        }
        const io::Dictionary& sp = mix.subDict("specie");
        p.W = static_cast<scalar>(sp.get<double>("molWeight"));
        p.RR = static_cast<scalar>(universalGasConstant());
        p.R = static_cast<scalar>(universalGasConstant() / sp.get<double>("molWeight"));
        p.eos = eos == "perfectGas"              ? ThermoProperties::perfectGas
                : eos == "rhoConst"              ? ThermoProperties::rhoConst
                : eos == "perfectFluid"          ? ThermoProperties::perfectFluid
                : eos == "rPolynomial"           ? ThermoProperties::rPolynomial
                : eos == "icoPolynomial"         ? ThermoProperties::icoPolynomial
                : eos == "Boussinesq"            ? ThermoProperties::Boussinesq
                : eos == "adiabaticPerfectFluid" ? ThermoProperties::adiabaticPerfectFluid
                : eos == "PengRobinsonGas"       ? ThermoProperties::PengRobinsonGas
                : eos == "icoTabulated"          ? ThermoProperties::icoTabulated
                : eos == "rhoTabulated"          ? ThermoProperties::rhoTabulated
                                                 : ThermoProperties::incompressiblePerfectGas;
        if (eos != "perfectGas") {
            const io::Dictionary& ed = mix.subDict("equationOfState");
            if (eos == "rhoConst") {
                p.rho0 = static_cast<scalar>(ed.get<double>("rho"));
            } else if (eos == "rhoTabulated") {
                p.tRho = readUniformTable2(ed, "rho");
            } else if (eos == "perfectFluid") {
                // Its own gas constant replaces the specie's in every relation.
                p.R = static_cast<scalar>(ed.get<double>("R"));
                p.rho0 = static_cast<scalar>(ed.get<double>("rho0"));
            } else if (eos == "rPolynomial") {
                const auto c = ed.get<std::vector<double>>("C");
                if (c.size() != 5) throw std::runtime_error(ed.sourceName() + ": rPolynomial C needs 5 coefficients");
                for (int i = 0; i < 5; ++i) p.C[i] = static_cast<scalar>(c[i]);
            } else if (eos == "icoPolynomial") {
                readPoly(ed, "rhoCoeffs", p.rhoC);
            } else if (eos == "icoTabulated") {
                readTable(ed, "rho", p, ThermoProperties::tabRho, p.rhoC);
            } else if (eos == "Boussinesq") {
                p.rho0 = static_cast<scalar>(ed.get<double>("rho0"));
                p.T0 = static_cast<scalar>(ed.get<double>("T0"));
                p.beta = static_cast<scalar>(ed.get<double>("beta"));
            } else if (eos == "PengRobinsonGas") {
                p.Tc = static_cast<scalar>(ed.get<double>("Tc"));
                (void)ed.get<double>("Vc");  // only Zc, which nothing uses
                p.Pc = static_cast<scalar>(ed.get<double>("Pc"));
                p.omega = static_cast<scalar>(ed.get<double>("omega"));
            } else if (eos == "adiabaticPerfectFluid") {
                p.p0 = static_cast<scalar>(ed.get<double>("p0"));
                p.rho0 = static_cast<scalar>(ed.get<double>("rho0"));
                p.gammaEos = static_cast<scalar>(ed.get<double>("gamma"));
                p.Beos = static_cast<scalar>(ed.get<double>("B"));
            } else {
                p.pRef = static_cast<scalar>(ed.get<double>("pRef"));
            }
        }
        const io::Dictionary& td = mix.subDict("thermodynamics");
        if (thermo == "janaf") {
            p.capacity = ThermoProperties::janaf;
            p.Tlow = static_cast<scalar>(td.get<double>("Tlow"));
            p.Thigh = static_cast<scalar>(td.get<double>("Thigh"));
            p.Tcommon = static_cast<scalar>(td.get<double>("Tcommon"));
            const auto range = [&](const char* a, scalar x, const char* op, const char* b, scalar y) {
                char buf[160];
                std::snprintf(buf, sizeof buf, ": janaf %s (%g) %s %s (%g)", a, double(x), op, b, double(y));
                throw std::runtime_error(td.sourceName() + buf);
            };
            if (p.Tlow >= p.Thigh) range("Tlow", p.Tlow, ">=", "Thigh", p.Thigh);
            if (p.Tcommon <= p.Tlow) range("Tcommon", p.Tcommon, "<=", "Tlow", p.Tlow);
            if (p.Tcommon > p.Thigh) range("Tcommon", p.Tcommon, ">", "Thigh", p.Thigh);
            const auto hiC = td.get<std::vector<double>>("highCpCoeffs");
            const auto loC = td.get<std::vector<double>>("lowCpCoeffs");
            if (hiC.size() != 7 || loC.size() != 7)
                throw std::runtime_error(td.sourceName() + ": janaf needs 7 highCpCoeffs and 7 lowCpCoeffs");
            // Stored per unit mass (times R), as OpenFOAM's janafThermo.
            for (int i = 0; i < 7; ++i) {
                p.hi[i] = static_cast<scalar>(hiC[static_cast<std::size_t>(i)] * double(p.R));
                p.lo[i] = static_cast<scalar>(loC[static_cast<std::size_t>(i)] * double(p.R));
            }
        } else if (thermo == "hTabulated") {
            if (io::foundationDialect()) {
                // OpenFOAM 13: uniform (p, T) tables of hs, Cp and Cv.
                p.capacity = ThermoProperties::hTabulated13;
                p.Hf = static_cast<scalar>(td.get<double>("hf"));
                (void)td.get<double>("sf");  // entropy only
                p.tHs = readUniformTable2(td, "hs");
                p.tCp = readUniformTable2(td, "Cp");
                p.tCv = readUniformTable2(td, "Cv");
            } else {
                // Hs = integral of Cp from Tstd + the equation of state's H; Hf, Sf.
                p.capacity = ThermoProperties::hTabulated;
                p.Hf = static_cast<scalar>(td.get<double>("Hf"));
                (void)td.get<double>("Sf");  // entropy only
                readTable(td, "Cp", p, ThermoProperties::tabCp, p.CpC);
                // integratedNonUniformTable: the integral at each row from the
                // previous ones, then shifted to zero at Tstd.
                const int n = p.tabN[ThermoProperties::tabCp];
                p.hC[0] = 0;
                for (int i = 1; i < n; ++i) p.hC[i] = p.tabIntCp(p.tabT[ThermoProperties::tabCp][i]);
                const scalar std0 = p.tabIntCp(static_cast<scalar>(kTstd));
                for (int i = 0; i < n; ++i) p.hC[i] -= std0;
            }
        } else if (thermo == "hPolynomial") {
            // ha = integral of Cp, offset so that it equals Hf at Tstd
            // (v1912). OpenFOAM v2412 offsets it to Href (default 0) at Tref
            // (default Tstd) less the equation of state's H(Pstd, Tref), so
            // its Ha leaves out Hf and Hs = Ha - Hf shifts by -Hf.
            p.capacity = ThermoProperties::hPolynomial;
            p.Hf = static_cast<scalar>(formationEnthalpy(td));
            if (td.found("Sf")) (void)td.get<double>("Sf");  // required by OpenFOAM v1912; entropy only
            readPoly(td, "CpCoeffs", p.CpC);
            p.hC[0] = 0;
            for (int i = 0; i < ThermoProperties::kPoly; ++i) p.hC[i + 1] = p.CpC[i] / static_cast<scalar>(i + 1);
            // hPolynomialThermo takes Tref/Href/Sref/Pref from v2112.
            if (io::esiSince(2112)) {
                const scalar Tref = static_cast<scalar>(td.getOrDefault<double>("Tref", kTstd));
                const scalar Href = static_cast<scalar>(td.getOrDefault<double>("Href", 0.0));
                (void)td.getOrDefault<double>("Sref", 0.0);  // entropy only
                (void)td.getOrDefault<double>("Pref", 1e5);
                p.hC[0] += (Href - ThermoProperties::poly(p.hC, Tref)) - p.eosH(static_cast<scalar>(1e5), Tref);
            } else {
                p.hC[0] += p.Hf - ThermoProperties::poly(p.hC, static_cast<scalar>(kTstd));
            }
        } else {
            const bool h = thermo == "hConst" || thermo == "hRefConst";
            p.capacity = h ? ThermoProperties::hConst : ThermoProperties::eConst;
            p.c = static_cast<scalar>(td.get<double>(h ? "Cp" : "Cv"));
            p.Hf = static_cast<scalar>(formationEnthalpy(td));
            if (td.found("Sf")) (void)td.get<double>("Sf");  // required by OpenFOAM v1912; entropy only
            // Newer releases let hConst/eConst set the sensible reference:
            // Hs = Cp (T - Tref) + Href (v2412 keys Tref, Href/Eref;
            // Foundation hsRef/esRef). Without Tref this stays v1912's
            // Cp T; ESI since v2012 (from the controlDict banner) and the
            // Foundation default Tref to Tstd.
            if ((thermo == "hConst" || thermo == "eConst") && td.found("Tref")) {
                p.Tref = static_cast<scalar>(td.get<double>("Tref"));
                const char* esi = h ? "Href" : "Eref";
                const char* fnd = h ? "hsRef" : "esRef";
                p.heRef = static_cast<scalar>(td.found(fnd) ? td.get<double>(fnd) : td.getOrDefault<double>(esi, 0.0));
            } else if ((thermo == "hConst" || thermo == "eConst") &&
                       (td.found("Href") || td.found("Eref") || td.found("hsRef") || td.found("esRef"))) {
                if (!of13Thermo() && !io::esiSince(2012))
                    throw std::runtime_error(td.sourceName() + ": " + thermo + ": a sensible reference needs Tref");
                p.Tref = static_cast<scalar>(kTstd);
                const char* fnd = h ? "hsRef" : "esRef";
                const char* esi = h ? "Href" : "Eref";
                p.heRef = static_cast<scalar>(td.found(fnd)   ? td.get<double>(fnd)
                                              : td.found(esi) ? td.get<double>(esi)
                                                              : td.getOrDefault<double>(h ? "Hsref" : "Esref", 0.0));
            } else if ((thermo == "hConst" || thermo == "eConst") && (of13Thermo() || io::esiSince(2012))) {
                // OpenFOAM Foundation and ESI since v2012: Tref defaults to
                // Tstd.
                p.Tref = static_cast<scalar>(kTstd);
            }
            // hRefConst: Hs = Cp (T - Tref) + Href; eRefConst: Es = Cv (T -
            // Tref) + Eref.
            if (thermo == "hRefConst" || thermo == "eRefConst") {
                p.Tref = static_cast<scalar>(td.get<double>("Tref"));
                p.heRef = static_cast<scalar>(td.get<double>(h ? "Href" : "Eref"));
            }
        }
        const io::Dictionary& tr = mix.subDict("transport");
        if (solid && transport == "constAnIso") {
            p.transport = ThermoProperties::constIso;
            const Vec3 k = tr.get<Vec3>("kappa");
            p.kappa0 = mag(k);
            s.anisotropic = true;
            s.kappaTensor = anisotropicKappa(s.dict, k, s.file);
        } else if (solid) {
            p.transport = ThermoProperties::constIso;
            p.kappa0 = static_cast<scalar>(tr.get<double>("kappa"));
        } else if (transport == "tabulated") {
            p.transport = ThermoProperties::tabulatedTransport;
            if (io::foundationDialect()) {
                p.transport = ThermoProperties::tabulated13;
                p.tMu = readUniformTable2(tr, "mu");
                p.tKappa = readUniformTable2(tr, "kappa");
            } else {
                readTable(tr, "mu", p, ThermoProperties::tabMu, p.muC);
                readTable(tr, "kappa", p, ThermoProperties::tabKappa, p.kappaC);
            }
        } else if (transport == "polynomial") {
            p.transport = ThermoProperties::polynomial;
            readPoly(tr, "muCoeffs", p.muC);
            readPoly(tr, "kappaCoeffs", p.kappaC);
        } else if (transport == "const") {
            p.transport = ThermoProperties::constTransport;
            p.mu0 = static_cast<scalar>(tr.get<double>("mu"));
            // OpenFOAM 14: either Pr or a constant kappa (not both).
            if (io::foundationVersion() >= 14 && tr.findEntry("kappa")) {
                if (tr.findEntry("Pr"))
                    throw io::ParseError(s.file + ": " + tr.path() +
                                         ": either Pr or kappa must be specified, but not both");
                p.constKappa = true;
                p.kappa0 = static_cast<scalar>(tr.get<double>("kappa"));
            } else {
                p.rPr = static_cast<scalar>(1.0 / tr.get<double>("Pr"));
            }
        } else if (transport == "WLF") {
            p.transport = ThermoProperties::WLF;
            p.mu0 = static_cast<scalar>(tr.get<double>("mu0"));
            p.Tr = static_cast<scalar>(tr.get<double>("Tr"));
            p.C1 = static_cast<scalar>(tr.get<double>("C1"));
            p.C2 = static_cast<scalar>(tr.get<double>("C2"));
            p.rPr = static_cast<scalar>(1.0 / tr.get<double>("Pr"));
        } else {
            p.transport = ThermoProperties::sutherland;
            p.As = static_cast<scalar>(tr.get<double>("As"));
            p.Ts = static_cast<scalar>(tr.get<double>("Ts"));
            // OpenFOAM Foundation tutorials give a Pr that sutherland (its
            // Eucken conductivity) does not read, in OpenFOAM 13 either.
            if (of13Thermo())
                if (const io::Entry* pr = tr.findEntry("Pr")) pr->markUsed();
        }
        p.energy = energy == "sensibleEnthalpy"   ? ThermoProperties::sensibleEnthalpy
                   : energy == "absoluteEnthalpy" ? ThermoProperties::absoluteEnthalpy
                                                  : ThermoProperties::sensibleInternalEnergy;
        return p;
    };
    if (premixed) {
        // homogeneousMixture: species {b}, reactants and products;
        // inhomogeneousMixture: species {ft, b}, fuel, oxidant and
        // burntProducts, and the stoichiometric air-fuel mass ratio.
        const bool homo = mixture == "homogeneousMixture";
        // OpenFOAM 13's inhomogeneousMixture transports fu as well: species
        // {ft, fu, b}, mixture(ft, fu); its inhomogeneousEGRMixture also the
        // exhaust gas fraction: {ft, fu, b, egr}, mixture(ft, fu, egr).
        const bool fu13 = !homo && !lean13 && of13Thermo();
        s.premixed = homo    ? homogeneousMixture
                     : egr13 ? inhomogeneousEGRMixture
                     : fu13  ? inhomogeneousFuMixture
                             : inhomogeneousMixture;
        s.species = homo    ? std::vector<std::string>{"b"}
                    : egr13 ? std::vector<std::string>{"ft", "fu", "b", "egr"}
                    : fu13  ? std::vector<std::string>{"ft", "fu", "b"}
                            : std::vector<std::string>{"ft", "b"};
        const std::vector<std::string> parts = homo ? std::vector<std::string>{"reactants", "products"}
                                                    : std::vector<std::string>{"fuel", "oxidant", "burntProducts"};
        for (const std::string& n : parts) s.speciesProps.push_back(readSpecie(s.dict.subDict(n)));
        s.props = s.speciesProps.front();
        if (!homo) s.stoicRatio = static_cast<scalar>(dimensionedValue(s.dict, "stoichiometricAirFuelMassRatio"));
        // OpenFOAM 13's XiFluid tutorials also give the inhomogeneous
        // mixture reactants and products, which it does not read.
        if (!homo && of13Thermo()) {
            const std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& d) {
                for (const io::Entry* e : d.entries()) {
                    e->markUsed();
                    if (e->isDict()) markAll(e->dict());
                }
            };
            for (const char* k : {"reactants", "products"})
                if (const io::Entry* e = s.dict.findEntry(k); e && e->isDict()) markAll(e->dict());
        }
    } else if (zoneMix) {
        // One sub-dictionary per cellZone, and "none" for unzoned cells.
        s.zoneMixture = true;
        const io::Dictionary& md = s.dict.subDict("mixture");
        for (const io::Entry* e : md.entries()) {
            if (!e->isDict()) continue;
            e->markUsed();
            s.zoneNames.push_back(e->keyword());
            s.zoneProps.push_back(readSpecie(e->dict()));
            s.zoneKappaTensor.push_back(s.kappaTensor);
        }
        if (s.zoneProps.empty()) throw std::runtime_error(s.file + ": pureZoneMixture has no zone entries");
        s.zonalZones = s.dict.getOrDefault<bool>("zonalZones", false);
        s.props = s.zoneProps.front();
    } else if (!multi) {
        s.props = readSpecie(s.dict.subDict("mixture"));
    } else {
        // Species list and their thermo: multiComponentMixture keeps both in
        // this file; reactingMixture (foamChemistryReader) reads the species
        // from foamChemistryFile and their thermo from foamChemistryThermoFile.
        const io::Dictionary* thermoDict = &s.dict;
        io::Dictionary chem, thermoFile;
        if (foundationReacting) {
            s.species = s.dict.get<std::vector<std::string>>("species");
            foundationChem.setText(
                "species", "(" + [&] {
                    std::string l;
                    for (const std::string& n : s.species) l += (l.empty() ? "" : " ") + n;
                    return l;
                }() + ")");
            s.reactions = foundationChem;
        } else if (mixture == "reactingMixture" || singleStep) {
            if (!cp) throw std::runtime_error(source + ": " + mixture + " needs a case directory");
            const io::Case& c = *cp;
            // v1912 defaults to chemkinReader (CHEMKINFile, ...).
            const std::string reader = s.dict.getOrDefault<std::string>(
                "chemistryReader", s.dict.found("CHEMKINFile") ? "chemkinReader" : "foamChemistryReader");
            if (reader != "foamChemistryReader" && reader != "chemkinReader")
                refuseModel("chemistryReader", reader, "foamChemistryReader chemkinReader");
            const auto path = [&](const std::string& key) {
                std::string f = s.dict.get<std::string>(key);
                bool expanded = false;
                for (const auto& [tag, dir] : {std::pair<std::string, std::string>{"<constant>", c.dir() + "/constant"},
                                               std::pair<std::string, std::string>{"<case>", c.dir()}})
                    if (f.compare(0, tag.size(), tag) == 0) {
                        f = dir + f.substr(tag.size());
                        expanded = true;
                    }
                // $FOAM_CASE (the case, not the region: the multi-region
                // tutorials write $FOAM_CASE/constant/<region>/reactions).
                for (const std::string var : {"${FOAM_CASE}", "$FOAM_CASE"})
                    if (f.compare(0, var.size(), var) == 0) {
                        f = c.dir() + f.substr(var.size());
                        expanded = true;
                    }
                return std::pair<std::string, bool>{f, expanded};
            };
            if (reader == "chemkinReader") {
                // OpenFOAM's chemkinReader: the CHEMKIN files converted as
                // chemkinToFoam does, at full precision; relative names are
                // relative to this file's directory.
                const auto chemkinPath = [&](const std::string& key) {
                    // A name expanded from <case>, <constant> or $FOAM_CASE is
                    // already relative to the working directory (the case
                    // directory may itself be relative, e.g. ".").
                    auto [f, expanded] = path(key);
                    if (!expanded && !f.empty() && f[0] != '/')
                        f = (std::filesystem::path(s.file).parent_path() / f).string();
                    return f;
                };
                const bool newFormat = s.dict.getOrDefault<bool>("newFormat", false);
                if (newFormat) std::cout << "Reading CHEMKIN thermo data in new file format\n";
                const std::string mech = chemkinPath("CHEMKINFile");
                const std::string therm = s.dict.found("CHEMKINThermoFile") ? chemkinPath("CHEMKINThermoFile") : "";
                const auto conv = utilities::convertChemkin(
                    mech, therm, chemkinPath("CHEMKINTransportFile"), newFormat,
                    s.dict.getOrDefault<double>("imbalanceTolerance", std::sqrt(1.0e-15)), true);
                chem = io::parseDictionary(conv.reactions, mech, c.parseOptions());
                thermoFile = io::parseDictionary(conv.thermo, therm.empty() ? mech : therm, c.parseOptions());
            } else {
                chem = io::readDictionary(path("foamChemistryFile").first, c.parseOptions());
                thermoFile = io::readDictionary(path("foamChemistryThermoFile").first, c.parseOptions());
            }
            s.species = chem.get<std::vector<std::string>>("species");
            s.reactions = chem;
            thermoDict = &thermoFile;
        } else {
            s.species = s.dict.get<std::vector<std::string>>("species");
        }
        if (s.species.empty()) throw std::runtime_error(s.file + ": the mixture has no species");
        for (const std::string& n : s.species) {
            const io::Dictionary& sd = thermoDict->subDict(n);
            s.speciesProps.push_back(readSpecie(sd));
            std::array<scalar, 4> atoms{};
            if (sd.found("elements")) {
                const io::Dictionary& el = sd.subDict("elements");
                const char* names[] = {"C", "H", "O", "N"};
                for (std::size_t e = 0; e < 4; ++e)
                    atoms[e] = static_cast<scalar>(el.getOrDefault<double>(names[e], 0));
                s.speciesAtoms.push_back(atoms);
            }
        }
        s.props = s.speciesProps.front();
        s.inertSpecie = s.dict.getOrDefault<std::string>("inertSpecie", "");
        // singleStepReactingMixture: the fuel and its one reaction.
        if (singleStep) s.fuel = s.dict.get<std::string>("fuel");
    }
    if (s.wilke) {
        if (static_cast<int>(s.speciesProps.size()) > kWilkeMaxSpecies)
            io::refuse("thermophysicalProperties", s.file + ": coefficientWilkeMulticomponentMixture with more than " +
                                                       std::to_string(kWilkeMaxSpecies) + " species");
        for (const ThermoProperties& sp : s.speciesProps)
            if (sp.transport != ThermoProperties::sutherland && sp.transport != ThermoProperties::constTransport &&
                sp.transport != ThermoProperties::polynomial)
                io::refuse("thermophysicalProperties",
                           s.file +
                               ": coefficientWilkeMulticomponentMixture needs const, sutherland or polynomial "
                               "transport");
    }
    if (io::foundationLibraryForms()) {
        s.props.foundationEosH = true;
        for (auto& sp : s.speciesProps) sp.foundationEosH = true;
    }
    s.dpdt = s.dict.getOrDefault<bool>("dpdt", true);
    s.updateT = s.dict.getOrDefault<bool>("updateT", true);
    if (!s.updateT)
        io::refuse("thermophysicalProperties", s.file + ": updateT false (T owned by another model) is not supported");
    return s;
}

// ============================================================== FluidThermo

namespace {

// Energy patch kinds (OpenFOAM heBoundaryTypes).
enum HeKind : int { heOther = 0, heFixed = 1, heGradient = 2, heMixed = 3 };

int energyKind(const fv::PatchField<scalar>& pf) {
    // overset keeps its type (OpenFOAM: not a fixed/gradient/mixed type).
    if (pf.isEmpty() || pf.coupled() || pf.type() == "overset") return heOther;
    const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf);
    if (!m) {
        // Symmetry and wedge keep their constraint types.
        return heOther;
    }
    using K = fv::MixedPatchField<scalar>::Kind;
    switch (m->kind()) {
        case K::fixedValue:
        case K::calculated:
            return heFixed;
        case K::zeroGradient:
        case K::fixedGradient:
            return heGradient;
        default:
            return heMixed;
    }
}

}  // namespace

FluidThermo::FluidThermo(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                         fv::volScalarField& p)
    : FluidThermo(ctx, c, startTime, p, readThermophysicalProperties(c)) {}

namespace {
// pureZoneMixture: each cell's zone from the case's cellZones (OpenFOAM
// v2606: zones in mesh order, a later zone overriding an earlier one; cells
// in no zone take "none", which must then be given).
ThermoSettings withZoneCells(const ThermoSettings& s, const io::Case& c, label nCells) {
    if (!s.zoneMixture) return s;
    ThermoSettings z = s;
    const auto index = [&](const std::string& name) {
        for (std::size_t i = 0; i < z.zoneNames.size(); ++i)
            if (z.zoneNames[i] == name) return static_cast<int>(i);
        return -1;
    };
    z.zoneOfCell.assign(static_cast<std::size_t>(nCells), -1);
    if (s.zonalZones) {
        // OpenFOAM 14 zonalThermoZones: each listed zone a cellZone; the
        // zones must not overlap and must span the mesh (other cellZones
        // are ignored).
        const auto& czs = c.meshExtras().cellZones;
        for (std::size_t k = 0; k < z.zoneNames.size(); ++k) {
            const auto it =
                std::find_if(czs.begin(), czs.end(), [&](const io::Zone& cz) { return cz.name == z.zoneNames[k]; });
            if (it == czs.end())
                throw std::runtime_error(s.file + ": zonalMixture zone " + z.zoneNames[k] + " is not a cellZone");
            for (label l : it->labels) {
                int& zc = z.zoneOfCell[static_cast<std::size_t>(l)];
                if (zc != -1) throw std::runtime_error(s.file + ": zonalMixture: cell zones must not overlap");
                zc = static_cast<int>(k);
            }
        }
        for (const int zc : z.zoneOfCell)
            if (zc == -1) throw std::runtime_error(s.file + ": zonalMixture: cell zones must span the entire mesh");
        return z;
    }
    const int none = index("none");
    for (const io::Zone& cz : c.meshExtras().cellZones) {
        const int k = index(cz.name);
        if (k < 0) throw std::runtime_error(s.file + ": pureZoneMixture has no entry for cellZone " + cz.name);
        for (label l : cz.labels) z.zoneOfCell[static_cast<std::size_t>(l)] = k;
    }
    for (std::size_t i = 0; i < z.zoneOfCell.size(); ++i) {
        if (z.zoneOfCell[i] >= 0) continue;
        if (none < 0)
            throw std::runtime_error(s.file + ": pureZoneMixture: cell " + std::to_string(i) +
                                     " is in no cellZone and the mixture has no \"none\" entry");
        z.zoneOfCell[i] = none;
    }
    return z;
}
}  // namespace

FluidThermo::FluidThermo(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                         fv::volScalarField& p, const ThermoSettings& s)
    : FluidThermo(ctx, withZoneCells(s, c, ctx.nCells()), c.readField("T", startTime), p,
                  readMassFractions(c, startTime, s),
                  s.type == "heheuPsiThermo" ? c.readField("Tu", startTime) : io::FieldData{}) {}

std::vector<io::FieldData> FluidThermo::readMassFractions(const io::Case& c, const std::string& startTime,
                                                          const ThermoSettings& s) {
    // Each specie's file, else Ydefault (OpenFOAM basicSpecieMixture). ESI
    // looks for Ydefault in the start time, then constant/, then 0/, so a
    // restart finds it although TDAC leaves inactive species and Ydefault
    // unwritten; OpenFOAM 13/14 look in the start time only (and write
    // Ydefault when it was used).
    std::vector<io::FieldData> Y;
    std::string ydir;
    for (const std::string& d : io::foundationDialect() ? std::vector<std::string>{startTime}
                                                        : std::vector<std::string>{startTime, "constant", "0"})
        if (ydir.empty() && c.hasField("Ydefault", d)) ydir = d;
    for (const std::string& n : s.species) {
        if (c.hasField(n, startTime)) {
            Y.push_back(c.readField(n, startTime));
        } else {
            if (ydir.empty())
                throw std::runtime_error("specie " + n + ": no field file " + startTime + "/" + n +
                                         " and no Ydefault to take it from");
            io::FieldData d = c.readField("Ydefault", ydir);
            d.name = n;
            Y.push_back(std::move(d));
        }
        if (!Y.back().dimensions.dimensionless())
            throw std::runtime_error("specie " + n + ": the mass fraction field in " + startTime +
                                     " has the dimensions " + Y.back().dimensions.toString() + ", not [0 0 0 0 0 0 0]");
    }
    return Y;
}

// multiComponentMixture::correctMassFractions (at construction): every Y is
// divided by the sum of all of them, cells and boundary faces. The division
// is OpenFOAM's GeometricField operator/=, which fixedValue- and
// mixed-derived conditions (inletOutlet, ...) ignore: their face values stay
// as read, so a fixedValue fuel inlet next to a calculated inert specie
// keeps a sum above one there until the inert specie is next recomputed.
// Zone of each boundary face = zone of its owner cell. A named namespace-scope
// function: nvcc refuses extended device lambdas inside constructors.
void boundaryFaceZones(const FvMeshView& m, const int* zc, int* zf, label nb) {
    parallel_for(nb, VELA_LAMBDA(label b) { zf[b] = zc[m.owner[m.nInternalFaces + b]]; });
}

void FluidThermo::normaliseMassFractions() {
    if (Y_.empty()) return;
    const std::size_t nc = static_cast<std::size_t>(ctx_.nCells());
    const std::size_t nb = static_cast<std::size_t>(ctx_.nBoundaryFaces());
    std::vector<std::vector<scalar>> hc, hb;
    std::vector<scalar> tc(nc, scalar(0)), tb(nb, scalar(0));
    for (const auto& y : Y_) {
        hc.push_back(y->internal().toHost());
        hb.push_back(y->boundary().toHost());
        for (std::size_t c = 0; c < nc; ++c) tc[c] += hc.back()[c];
        for (std::size_t f = 0; f < nb; ++f) tb[f] += hb.back()[f];
    }
    // OpenFOAM stops when the sum is zero in a cell and, from v2106
    // (multiComponentMixture checks min(Yt), boundary included), on a
    // boundary face (an inlet that no specie enters).
    bool none = false;
    for (scalar t : tc) none = none || std::abs(t) < scalar(1e-150);
    std::string where = none ? "a cell" : "";
    if (io::esiSince(2106) || io::foundationDialect())
        for (label pi = 0; pi < Y_[0]->nPatches() && !none; ++pi) {
            const auto& pt = ctx_.patches()[static_cast<std::size_t>(pi)];
            if (pt.type == "empty" || Y_[0]->patchField(pi).coupled()) continue;
            const std::size_t s = static_cast<std::size_t>(Y_[0]->patchField(pi).boundaryStart());
            for (std::size_t f = s; f < s + static_cast<std::size_t>(Y_[0]->patchField(pi).size()); ++f)
                none = none || std::abs(tb[f]) < scalar(1e-150);
            if (none) where = "patch " + pt.name;
        }
    if (parallel::max(none ? scalar(1) : scalar(0)) > 0)
        throw std::runtime_error("thermo: the sum of the mass fractions is zero" +
                                 (where.empty() ? std::string(" on another processor") : " in " + where));
    // OpenFOAM 14 wants sums between 0.999 and 1.001, cells and boundary faces.
    if (io::foundation14Case()) {
        scalar lo = 1, hi = 1;
        for (scalar t : tc) lo = std::min(lo, t), hi = std::max(hi, t);
        for (label pi = 0; pi < Y_[0]->nPatches(); ++pi) {
            const auto& pf = Y_[0]->patchField(pi);
            if (ctx_.patches()[static_cast<std::size_t>(pi)].type == "empty" || pf.coupled()) continue;
            const std::size_t s = static_cast<std::size_t>(pf.boundaryStart());
            for (std::size_t f = s; f < s + static_cast<std::size_t>(pf.size()); ++f)
                lo = std::min(lo, tb[f]), hi = std::max(hi, tb[f]);
        }
        lo = parallel::min(lo);
        hi = parallel::max(hi);
        if (lo < scalar(0.999) || hi > scalar(1.001))
            throw std::runtime_error("thermo: the mass fractions of the start fields add up to " +
                                     std::to_string(lo < scalar(0.999) ? lo : hi) +
                                     " somewhere, cells and boundary faces; OpenFOAM 14 needs 0.999 to 1.001");
    }
    for (std::size_t i = 0; i < Y_.size(); ++i) {
        fv::volScalarField& y = *Y_[i];
        for (std::size_t c = 0; c < nc; ++c) hc[i][c] /= tc[c];
        for (label pi = 0; pi < y.nPatches(); ++pi) {
            const fv::PatchField<scalar>& pf = y.patchField(pi);
            bool keeps = pf.fixesValue();
            if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf))
                keeps = m->kind() != fv::MixedPatchField<scalar>::Kind::calculated &&
                        m->kind() != fv::MixedPatchField<scalar>::Kind::zeroGradient &&
                        m->kind() != fv::MixedPatchField<scalar>::Kind::fixedGradient;
            if (keeps) continue;
            const std::size_t s = static_cast<std::size_t>(pf.boundaryStart());
            for (std::size_t f = s; f < s + static_cast<std::size_t>(pf.size()); ++f) hb[i][f] /= tb[f];
        }
        y.internal().assign(hc[i]);
        y.boundary().assign(hb[i]);
        y.updateGhosts();
    }
}

FluidThermo::FluidThermo(const fv::FvContext& ctx, ThermoSettings settings, io::FieldData Tdata, fv::volScalarField& p,
                         std::vector<io::FieldData> Ydata, io::FieldData TuData)
    : settings_(std::move(settings)), ctx_(ctx), p_(p) {
    if (unburnt() && TuData.name.empty())
        io::refuse("thermophysicalProperties", "heheuPsiThermo is the thermo of XiFoam (premixed combustion) only");
    Tdata_ = std::move(Tdata);
    T_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, Tdata_));
    if (settings_.multiComponent()) {
        if (Ydata.size() != settings_.species.size())
            throw std::runtime_error("thermo: " + std::to_string(settings_.species.size()) + " species but " +
                                     std::to_string(Ydata.size()) + " mass fraction fields");
        Ydata_ = std::move(Ydata);
        std::vector<const scalar*> pc, pb;
        for (const io::FieldData& d : Ydata_) {
            Y_.push_back(std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, d)));
            pc.push_back(Y_.back()->internal().data());
            pb.push_back(Y_.back()->boundary().data());
        }
        // Only multiComponentMixture normalises: the premixed mixtures'
        // b and ft (heheuPsiThermo) are not mass fractions of species.
        if (settings_.premixed == notPremixed) normaliseMassFractions();
        YcPtr_.assign(pc);
        YbPtr_.assign(pb);
        speciesDev_.assign(settings_.speciesProps);
    } else if (settings_.zoneMixture) {
        if (static_cast<label>(settings_.zoneOfCell.size()) != ctx.nCells())
            io::refuse("thermophysicalProperties",
                       settings_.file + ": pureZoneMixture here (it needs the case's cellZones)");
        zonesDev_.assign(settings_.zoneProps);
        zoneKappaDev_.assign(settings_.zoneKappaTensor);
        zoneCell_.assign(settings_.zoneOfCell);
        // A boundary face takes its cell's zone (patchFaceMixture).
        zoneFace_ = Array<int>(ctx.nBoundaryFaces());
        const FvMeshView m = ctx.mesh().view();
        const int* zc = zoneCell_.data();
        int* zf = zoneFace_.data();
        boundaryFaceZones(m, zc, zf, ctx.nBoundaryFaces());
    } else {
        pureDev_.assign(std::vector<ThermoProperties>{settings_.props});
    }
    const label nc = ctx.nCells();
    psi_ = std::make_unique<fv::volScalarField>(ctx, "thermo:psi", scalar(0), "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "thermo:mu", scalar(0), "calculated");
    alpha_ = std::make_unique<fv::volScalarField>(ctx, "thermo:alpha", scalar(0), "calculated");
    if (!psiThermo()) rho_ = std::make_unique<fv::volScalarField>(ctx, "thermo:rho", scalar(0), "calculated");

    // Energy field: boundary conditions derived from T's.
    std::vector<fv::PatchFieldSpec<scalar>> specs(T_->nPatches());
    heKind_.assign(T_->nPatches(), heOther);
    for (label i = 0; i < T_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = T_->patchField(i);
        const int k = energyKind(pf);
        heKind_[i] = k;
        const std::size_t n = static_cast<std::size_t>(pf.size());
        auto& s = specs[i];
        switch (k) {
            case heFixed:
                s.type = "fixedValue";
                s.value.assign(n, scalar(0));
                break;
            case heGradient:
                s.type = "fixedGradient";
                s.gradient.assign(n, scalar(0));
                break;
            case heMixed:
                s.type = "mixed";
                s.refValue.assign(n, scalar(0));
                s.refGradient.assign(n, scalar(0));
                s.valueFraction.assign(n, scalar(1));
                break;
            default:
                // A jump cyclic temperature (fixedJump, uniformJump, fan):
                // energyJump, as OpenFOAM's heBoundaryTypes.
                {
                    const auto* jc = dynamic_cast<const fv::JumpCyclicPatchField*>(&pf);
                    s.type = jc ? (jc->ami() ? "energyJumpAMI" : "energyJump") : pf.type();
                }
                break;
        }
    }
    he_ = std::make_unique<fv::volScalarField>(ctx, energyName(settings_.props), std::vector<scalar>(nc, scalar(0)),
                                               specs);
    // OpenFOAM's mixedEnergy does not count as fixing the value.
    for (label i = 0; i < he_->nPatches(); ++i)
        if (heKind_[i] == heMixed)
            if (auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&he_->patchField(i))) mp->setNotFixing();
    initEnergy();
    if (unburnt()) {
        // heheuPsiThermo: Tu, and heu ("hau") with conditions derived from
        // Tu's as the energy's from T's.
        TuData_ = std::move(TuData);
        Tu_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, TuData_));
        std::vector<fv::PatchFieldSpec<scalar>> uspecs(Tu_->nPatches());
        heuKind_.assign(Tu_->nPatches(), heOther);
        for (label i = 0; i < Tu_->nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = Tu_->patchField(i);
            const int k = energyKind(pf);
            heuKind_[i] = k;
            const std::size_t n = static_cast<std::size_t>(pf.size());
            auto& us = uspecs[i];
            switch (k) {
                case heFixed:
                    us.type = "fixedValue";
                    us.value.assign(n, scalar(0));
                    break;
                case heGradient:
                    us.type = "fixedGradient";
                    us.gradient.assign(n, scalar(0));
                    break;
                case heMixed:
                    us.type = "mixed";
                    us.refValue.assign(n, scalar(0));
                    us.refGradient.assign(n, scalar(0));
                    us.valueFraction.assign(n, scalar(1));
                    break;
                default:
                    us.type = pf.type();
                    break;
            }
        }
        heu_ = std::make_unique<fv::volScalarField>(ctx, he_->name() + "u", std::vector<scalar>(nc, scalar(0)), uspecs);
        initUnburnt();
    }
    calculate(true);
    ctx_.registry().setThermoPatchCp(
        this, [this](label patchi, const std::string& what) { return patchProperty(patchi, what); });
}

FluidThermo::~FluidThermo() { ctx_.registry().clearThermoPatchCp(this); }

std::vector<double> FluidThermo::patchProperty(label patchi, const std::string& what) const {
    if (what != "Cp" && what != "gamma") throw std::logic_error("thermo patch property " + what);
    const bool gamma = what == "gamma";
    const fv::PatchField<scalar>& pf = T_->patchField(patchi);
    const label n = pf.size(), b0 = pf.boundaryStart();
    if (n == 0) return {};
    const MixtureView mv = mixtureView();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    Array<scalar> cp(static_cast<std::size_t>(n));
    scalar* c = cp.data();
    forThermoFaces(
        mv, b0, n, VELA_LAMBDA(label b, const ThermoProperties& tp) {
            c[b - b0] = gamma ? tp.gamma(pb[b], Tb[b]) : tp.Cp(pb[b], Tb[b]);
        });
    const std::vector<scalar> h = cp.toHost();
    return std::vector<double>(h.begin(), h.end());
}

void FluidThermo::cellW(label n, const label* cells, scalar* W) const {
    const MixtureView mv = mixtureView();
    parallel_for(n, VELA_LAMBDA(label i) { W[i] = mv.cell(cells[i]).W; });
}

void FluidThermo::specieHs(label k, label n, const scalar* p, const scalar* T, scalar* Hs) const {
    const ThermoProperties* sp = speciesDev_.data() + k;
    parallel_for(n, VELA_LAMBDA(label i) { Hs[i] = sp->Hs(p[i], T[i]); });
}

FluidThermo::MixtureView FluidThermo::mixtureView() const {
    MixtureView v;
    v.pure = settings_.props;
    if (!Y_.empty()) {
        v.species = speciesDev_.data();
        v.n = static_cast<int>(Y_.size());
        v.Yc = YcPtr_.data();
        v.Yb = YbPtr_.data();
        v.premixed = settings_.premixed;
        v.stoic = settings_.stoicRatio;
        v.wilke = settings_.wilke;
    } else if (settings_.zoneMixture) {
        v.zones = zonesDev_.data();
        v.zoneC = zoneCell_.data();
        v.zoneB = zoneFace_.data();
    } else {
        v.pureDev = pureDev_.data();
    }
    return v;
}

label FluidThermo::inertIndex() const {
    for (std::size_t i = 0; i < settings_.species.size(); ++i)
        if (settings_.species[i] == settings_.inertSpecie) return static_cast<label>(i);
    return -1;
}

void FluidThermo::initEnergy() {
    // he = HE(p, T) on cells and boundary faces; gradient patches take the
    // snGrad of these values (OpenFOAM heThermo::init and
    // heBoundaryCorrection).
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* Tc = T_->internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    scalar* hc = he_->internal().data();
    scalar* hb = he_->boundary().data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { hc[c] = tp.HE(pc[c], Tc[c]); });
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { hb[b] = tp.HE(pb[b], Tb[b]); });
    updateEnergyJumps();
    he_->updateGhosts();
    const FvMeshView m = ctx_.mesh().view();
    const label nInt = ctx_.nInternalFaces();
    for (label i = 0; i < he_->nPatches(); ++i) {
        if (heKind_[i] == heOther) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(he_->patchField(i));
        const label s0 = mp.start(), b0 = mp.boundaryStart();
        if (heKind_[i] == heFixed) {
            scalar* rv = mp.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = hb[b0 + k]; });
            continue;
        }
        // Gradient and mixed: refGrad = snGrad of the initial values. Mixed
        // starts with valueFraction 0 (OpenFOAM's mixedEnergy constructor,
        // every release) until its first update copies T's: an energy
        // evaluated before that keeps the initial face values, not T's
        // reference value (an inletOutlet T whose inletValue differs from
        // its value: T 0.2% off at the first step).
        scalar* rg = mp.refGrad().data();
        parallel_for(
            mp.size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                rg[k] = (hb[b0 + k] - hc[m.owner[f]]) * m.deltaCoeffs[f];
            });
        if (heKind_[i] == heMixed) {
            const auto& Tm = dynamic_cast<const fv::MixedPatchField<scalar>&>(T_->patchField(i));
            scalar* vfh = mp.valueFraction().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { vfh[k] = scalar(0); });
            scalar* rv = mp.refValue().data();
            const scalar* Trv = Tm.refValue().data();
            forThermoFaces(
                mv, b0, mp.size(),
                VELA_LAMBDA(label b, const ThermoProperties& tp) { rv[b - b0] = tp.HE(pb[b], Trv[b - b0]); });
        }
    }
    (void)nInt;
}

void FluidThermo::calculate(bool updateCellT) {
    if (ubU_) {
        ubU_->calculate(updateCellT);
        ubB_->calculate(updateCellT);
        mixUb();
        return;
    }
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* hc = he_->internal().data();
    scalar* Tc = T_->internal().data();
    scalar* psic = psi_->internal().data();
    scalar* muc = mu_->internal().data();
    scalar* alc = alpha_->internal().data();
    scalar* rhoc = rho_ ? rho_->internal().data() : nullptr;
    Array<int> failed(1);
    int* fail = failed.data();
    parallel_for(1, VELA_LAMBDA(label) { fail[0] = 0; });
    const bool cellT = updateCellT;
    // heheuPsiThermo: Tu from heu with the unburnt gas.
    const scalar* huc = heu_ ? heu_->internal().data() : nullptr;
    scalar* Tuc = Tu_ ? Tu_->internal().data() : nullptr;
    forThermoCells(
        mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) {
            const scalar p = pc[c];
            scalar T = Tc[c];
            if (cellT) {
                T = tp.THE(hc[c], p, T);
                if (T < 0) fail[0] = 1;
                Tc[c] = T;
            }
            psic[c] = tp.psi(p, T);
            if (rhoc) rhoc[c] = tp.rho(p, T);
            if (mv.wilke) {
                scalar mu, kappa;
                wilkeTransport(mv.species, mv.n, mv.Yc, c, p, T, mu, kappa);
                muc[c] = mu;
                alc[c] = kappa / tp.Cp(p, T);
            } else {
                muc[c] = tp.mu(p, T);
                alc[c] = tp.alphah(p, T);
            }
        });
    if (Tuc)
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar Tu = mv.reactantsCell(c).THE(huc[c], pc[c], Tuc[c]);
                if (Tu < 0) fail[0] = 1;
                Tuc[c] = Tu;
            });
    // Boundary faces: patches where T fixes the value give he; the others
    // take T from he.
    const scalar* pb = p_.boundary().data();
    scalar* hb = he_->boundary().data();
    scalar* Tb = T_->boundary().data();
    scalar* psib = psi_->boundary().data();
    scalar* mub = mu_->boundary().data();
    scalar* alb = alpha_->boundary().data();
    scalar* rhob = rho_ ? rho_->boundary().data() : nullptr;
    const scalar* hub = heu_ ? heu_->boundary().data() : nullptr;
    scalar* Tub = Tu_ ? Tu_->boundary().data() : nullptr;
    for (label i = 0; i < T_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = T_->patchField(i);
        // Empty patches hold no physical values (p is 0 there): inverting
        // the energy on them could fail on whatever T they hold.
        if (pf.size() == 0 || pf.isEmpty()) continue;
        const label b0 = pf.boundaryStart();
        const bool fixes = pf.fixesValue();
        forThermoFaces(
            mv, b0, pf.size(), VELA_LAMBDA(label b, const ThermoProperties& tp) {
                const scalar p = pb[b];
                scalar T = Tb[b];
                if (fixes) {
                    hb[b] = tp.HE(p, T);
                } else {
                    T = tp.THE(hb[b], p, T);
                    if (T < 0) fail[0] = 1;
                    Tb[b] = T;
                }
                psib[b] = tp.psi(p, T);
                if (rhob) rhob[b] = tp.rho(p, T);
                if (mv.wilke) {
                    scalar mu, kappa;
                    wilkeTransport(mv.species, mv.n, mv.Yb, b, p, T, mu, kappa);
                    mub[b] = mu;
                    alb[b] = kappa / tp.Cp(p, T);
                } else {
                    mub[b] = tp.mu(p, T);
                    alb[b] = tp.alphah(p, T);
                }
            });
        // heheuPsiThermo updates Tu only where T is not fixed.
        if (Tub && !fixes)
            parallel_for(
                pf.size(), VELA_LAMBDA(label k) {
                    const label b = b0 + k;
                    const scalar Tu = mv.reactantsFace(b).THE(hub[b], pb[b], Tub[b]);
                    if (Tu < 0) fail[0] = 1;
                    Tub[b] = Tu;
                });
    }
    (void)nb;
    if (failed.toHost()[0])
        throw std::runtime_error(
            "thermo: temperature iteration did not converge (negative temperature, NaN, or more than 100 Newton "
            "iterations); the energy field is unphysical");
    T_->updateGhosts();
    if (Tu_) Tu_->updateGhosts();
    if (io::foundationDialect() && he_->name() == "e" && (cellT || storedCpByCpvCells_.empty())) storeCpByCpv();
    if (cellT && io::foundationDialect()) {
        if (static_cast<label>(storedCpv_.size()) != nc) storedCpv_ = Array<scalar>(nc);
        scalar* o = storedCpv_.data();
        forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { o[c] = tp.Cpv(pc[c], Tc[c]); });
        if (multiComponent() || storeCpKappa_) storeCpKappa();
    }
}

void FluidThermo::storeCpByCpv() {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    if (storedCpByCpvCells_.size() != nc) storedCpByCpvCells_ = Array<scalar>(nc);
    if (storedCpByCpvBoundary_.size() != nb) storedCpByCpvBoundary_ = Array<scalar>(nb);
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    scalar* oc = storedCpByCpvCells_.data();
    scalar* ob = storedCpByCpvBoundary_.data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { oc[c] = tp.CpByCpv(pc[c], Tc[c]); });
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.CpByCpv(pb[b], Tb[b]); });
}

void FluidThermo::setStoreCpKappa(bool on) {
    storeCpKappa_ = on;
    if (on) storeCpKappa();
}

void FluidThermo::storeCpKappa() {
    // OpenFOAM 13 also keeps Cp_ and kappa_ (cells and boundary)
    // from correct(): later changes of the mass fractions, of p and
    // of the boundary T (a wall condition updated by the next
    // energy matrix) do not reach them.
    Cp(storedCpCells_, storedCpBoundary_);
    const label nc = ctx_.nCells();
    const label nb = ctx_.nBoundaryFaces();
    storedKappaCells_ = storedCpCells_.clone();
    storedKappaBoundary_ = storedCpBoundary_.clone();
    scalar* kc = storedKappaCells_.data();
    scalar* kb = storedKappaBoundary_.data();
    const scalar* ac = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { kc[c] = kc[c] * ac[c]; });
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { kb[b] = kb[b] * ab[b]; });
}

void FluidThermo::correct() { calculate(true); }

void FluidThermo::setUbMixture(FluidThermo& u, FluidThermo& b, const fv::volScalarField& bField) {
    if (!rho_) throw std::runtime_error("ubRhoThermo: the mixture thermo must store rho");
    ubU_ = &u;
    ubB_ = &b;
    ubb_ = &bField;
    mixUb();
}

namespace {
// Pointers of one side (cells or boundary faces) of the ub mixture; at
// namespace scope since CUDA lambdas cannot capture function-local types.
struct UbSide {
    const scalar *b, *ru, *rb, *su, *sb, *mu, *mb, *au, *ab;
    scalar *r, *s, *m, *a;
};
}  // namespace

void FluidThermo::mixUb() {
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const auto side = [&](bool cells) {
        const auto P = [&](const fv::volScalarField& f) { return cells ? f.internal().data() : f.boundary().data(); };
        const auto Q = [&](fv::volScalarField& f) { return cells ? f.internal().data() : f.boundary().data(); };
        return UbSide{
            P(*ubb_),      P(*ubU_->rhoField()), P(*ubB_->rhoField()), P(ubU_->psi()), P(ubB_->psi()), P(ubU_->mu()),
            P(ubB_->mu()), P(ubU_->alpha()),     P(ubB_->alpha()),     Q(*rho_),       Q(*psi_),       Q(*mu_),
            Q(*alpha_)};
    };
    if (!ubU_->rhoField() || !ubB_->rhoField())
        throw std::runtime_error("ubRhoThermo: the unburnt and burnt thermos must store rho");
    for (const bool cells : {true, false}) {
        const UbSide S = side(cells);
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                const scalar bi = S.b[i], ci = 1 - bi;
                S.r[i] = 1 / (bi / S.ru[i] + ci / S.rb[i]);
                S.s[i] = 1 / (bi / S.su[i] + ci / S.sb[i]);
                S.m[i] = bi * S.mu[i] + ci * S.mb[i];
                S.a[i] = bi * S.au[i] + ci * S.ab[i];
            });
    }
    rho_->updateGhosts();
    psi_->updateGhosts();
    mu_->updateGhosts();
    alpha_->updateGhosts();
    linalg::copy(T_->internal().span(), ubU_->T().internal().cspan());
    linalg::copy(T_->boundary().span(), ubU_->T().boundary().cspan());
    T_->updateGhosts();
}

void FluidThermo::initUnburnt() {
    // heu = reactants HE(p, Tu) on cells and boundary faces; gradient and
    // mixed patches take the snGrad of these values (heuBoundaryCorrection).
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = Tu_->internal().data();
    const scalar* Tb = Tu_->boundary().data();
    scalar* hc = heu_->internal().data();
    scalar* hb = heu_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { hc[c] = mv.reactantsCell(c).HE(pc[c], Tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { hb[b] = mv.reactantsFace(b).HE(pb[b], Tb[b]); });
    heu_->updateGhosts();
    const FvMeshView m = ctx_.mesh().view();
    for (label i = 0; i < heu_->nPatches(); ++i) {
        if (heuKind_[i] == heOther) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(heu_->patchField(i));
        const label s0 = mp.start(), b0 = mp.boundaryStart();
        if (heuKind_[i] == heFixed) {
            scalar* rv = mp.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = hb[b0 + k]; });
            continue;
        }
        scalar* rg = mp.refGrad().data();
        parallel_for(
            mp.size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                rg[k] = (hb[b0 + k] - hc[m.owner[f]]) * m.deltaCoeffs[f];
            });
        if (heuKind_[i] == heMixed) {
            // The value fraction and reference value follow Tu's at the
            // first update (mixedUnburntEnthalpy::updateCoeffs).
            const auto& Tm = dynamic_cast<const fv::MixedPatchField<scalar>&>(Tu_->patchField(i));
            mem::copyBackendToBackend(mp.valueFraction().data(), Tm.valueFraction().data(), mp.size() * sizeof(scalar));
            scalar* rv = mp.refValue().data();
            const scalar* Trv = Tm.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = mv.reactantsFace(b0 + k).HE(pb[b0 + k], Trv[k]); });
        }
    }
}

void FluidThermo::updateUnburntBoundaries() {
    // Tw.evaluate() of Tu, then fixedUnburntEnthalpy (heu(pw, Tw)),
    // gradientUnburntEnthalpy and mixedUnburntEnthalpy: Cp(pw, Tw) of the
    // face mixture times Tu's normal gradient, + deltaCoeffs*(heu(pw, Tw) -
    // heu(pw, Tw, faceCells)) with the face and cell reactants.
    Tu_->correctBoundaryConditions();
    const MixtureView mv = mixtureView();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = Tu_->boundary().data();
    scalar* hb = heu_->boundary().data();
    const FvMeshView m = ctx_.mesh().view();
    for (label i = 0; i < heu_->nPatches(); ++i) {
        const int kind = heuKind_[i];
        if (kind == heOther) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(heu_->patchField(i));
        if (mp.size() == 0) continue;
        const label b0 = mp.boundaryStart(), s0 = mp.start();
        if (kind == heFixed) {
            scalar* rv = mp.refValue().data();
            parallel_for(
                mp.size(), VELA_LAMBDA(label k) {
                    const scalar h = mv.reactantsFace(b0 + k).HE(pb[b0 + k], Tb[b0 + k]);
                    rv[k] = h;
                    hb[b0 + k] = h;
                });
            continue;
        }
        const auto& Tp = dynamic_cast<const fv::MixedPatchField<scalar>&>(Tu_->patchField(i));
        scalar* rg = mp.refGrad().data();
        const scalar* Trg = Tp.refGrad().data();
        parallel_for(
            mp.size(), VELA_LAMBDA(label k) {
                const label b = b0 + k, f = s0 + k;
                rg[k] = mv.face(b).Cp(pb[b], Tb[b]) * Trg[k] +
                        m.deltaCoeffs[f] *
                            (mv.reactantsFace(b).HE(pb[b], Tb[b]) - mv.reactantsCell(m.owner[f]).HE(pb[b], Tb[b]));
            });
        if (kind == heMixed) {
            mem::copyBackendToBackend(mp.valueFraction().data(), Tp.valueFraction().data(), mp.size() * sizeof(scalar));
            scalar* rv = mp.refValue().data();
            const scalar* Trv = Tp.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = mv.reactantsFace(b0 + k).HE(pb[b0 + k], Trv[k]); });
        }
    }
}

fv::volScalarField FluidThermo::rhou() const {
    fv::volScalarField r(ctx_, "rhou", scalar(0), "calculated");
    const MixtureView mv = mixtureView();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = Tu_->internal().data();
    const scalar* Tb = Tu_->boundary().data();
    scalar* oc = r.internal().data();
    scalar* ob = r.boundary().data();
    parallel_for(ctx_.nCells(), VELA_LAMBDA(label c) { oc[c] = pc[c] * mv.reactantsCell(c).psi(pc[c], Tc[c]); });
    parallel_for(
        ctx_.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = pb[b] * mv.reactantsFace(b).psi(pb[b], Tb[b]); });
    r.updateGhosts();
    return r;
}

fv::volScalarField FluidThermo::muu() const {
    fv::volScalarField r(ctx_, "muu", scalar(0), "calculated");
    const MixtureView mv = mixtureView();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = Tu_->internal().data();
    const scalar* Tb = Tu_->boundary().data();
    scalar* oc = r.internal().data();
    scalar* ob = r.boundary().data();
    parallel_for(ctx_.nCells(), VELA_LAMBDA(label c) { oc[c] = mv.reactantsCell(c).mu(pc[c], Tc[c]); });
    parallel_for(ctx_.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = mv.reactantsFace(b).mu(pb[b], Tb[b]); });
    r.updateGhosts();
    return r;
}

void FluidThermo::setUnburntToEnergy() {
    mem::copyBackendToBackend(heu_->internal().data(), he_->internal().data(), ctx_.nCells() * sizeof(scalar));
    mem::copyBackendToBackend(heu_->boundary().data(), he_->boundary().data(), ctx_.nBoundaryFaces() * sizeof(scalar));
    // == also sets the fixed-value coefficients.
    for (label i = 0; i < heu_->nPatches(); ++i) {
        if (heuKind_[i] != heFixed) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(heu_->patchField(i));
        if (mp.size() == 0) continue;
        mem::copyBackendToBackend(mp.refValue().data(), heu_->boundary().data() + mp.boundaryStart(),
                                  mp.size() * sizeof(scalar));
    }
    heu_->updateGhosts();
}

void FluidThermo::correctUnburnt() {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* huc = heu_->internal().data();
    const scalar* hub = heu_->boundary().data();
    scalar* Tuc = Tu_->internal().data();
    scalar* Tub = Tu_->boundary().data();
    Array<int> failed(1);
    int* fail = failed.data();
    parallel_for(1, VELA_LAMBDA(label) { fail[0] = 0; });
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar Tu = mv.reactantsCell(c).THE(huc[c], pc[c], Tuc[c]);
            if (Tu < 0) fail[0] = 1;
            Tuc[c] = Tu;
        });
    for (label i = 0; i < T_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = T_->patchField(i);
        if (pf.size() == 0 || pf.isEmpty() || pf.fixesValue()) continue;
        const label b0 = pf.boundaryStart();
        parallel_for(
            pf.size(), VELA_LAMBDA(label k) {
                const label b = b0 + k;
                const scalar Tu = mv.reactantsFace(b).THE(hub[b], pb[b], Tub[b]);
                if (Tu < 0) fail[0] = 1;
                Tub[b] = Tu;
            });
    }
    if (failed.toHost()[0])
        throw std::runtime_error("thermo: unburnt temperature iteration did not converge (negative temperature)");
    Tu_->updateGhosts();
}

io::FieldData FluidThermo::TuWriteData() const { return solvers::toFieldData(*Tu_, TuData_); }

void FluidThermo::setEnergyFrom(const fv::volScalarField& T) {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T.internal().data();
    const scalar* Tb = T.boundary().data();
    scalar* hc = he_->internal().data();
    scalar* hb = he_->boundary().data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { hc[c] = tp.HE(pc[c], Tc[c]); });
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { hb[b] = tp.HE(pb[b], Tb[b]); });
    he_->updateGhosts();
}

void FluidThermo::Cv(Array<scalar>& cells, Array<scalar>& boundary) const {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    cells.resize(nc);
    boundary.resize(nb);
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { oc[c] = tp.Cv(pc[c], Tc[c]); });
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.Cv(pb[b], Tb[b]); });
}

void FluidThermo::Cp(Array<scalar>& cells, Array<scalar>& boundary) const {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    cells.resize(nc);
    boundary.resize(nb);
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { oc[c] = tp.Cp(pc[c], Tc[c]); });
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.Cp(pb[b], Tb[b]); });
}

void FluidThermo::rho(fv::volScalarField& rho) const {
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    scalar* rc = rho.internal().data();
    scalar* rb = rho.boundary().data();
    if (rho_) {
        mem::copyBackendToBackend(rc, rho_->internal().data(), nc * sizeof(scalar));
        mem::copyBackendToBackend(rb, rho_->boundary().data(), nb * sizeof(scalar));
    } else {
        const scalar* pc = p_.internal().data();
        const scalar* pb = p_.boundary().data();
        const scalar* sc = psi_->internal().data();
        const scalar* sb = psi_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { rc[c] = pc[c] * sc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = pb[b] * sb[b]; });
    }
    rho.updateGhosts();
}

void FluidThermo::heAt(const Array<scalar>& pCells, const Array<scalar>& pBoundary, const Array<scalar>& TCells,
                       const Array<scalar>& TBoundary, Array<scalar>& heCells, Array<scalar>& heBoundary) const {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    heCells = Array<scalar>(ctx_.nCellsWithGhosts());
    heBoundary = Array<scalar>(nb);
    const scalar* pc = pCells.data();
    const scalar* pb = pBoundary.data();
    const scalar* Tc = TCells.data();
    const scalar* Tb = TBoundary.data();
    scalar* hc = heCells.data();
    scalar* hb = heBoundary.data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { hc[c] = tp.HE(pc[c], Tc[c]); });
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { hb[b] = tp.HE(pb[b], Tb[b]); });
}

void FluidThermo::rhoAt(const Array<scalar>& pCells, const Array<scalar>& pBoundary, Array<scalar>& rhoCells,
                        Array<scalar>& rhoBoundary) const {
    rhoAt(pCells, pBoundary, T_->internal(), T_->boundary(), rhoCells, rhoBoundary);
}

void FluidThermo::rhoAt(const Array<scalar>& pCells, const Array<scalar>& pBoundary, const Array<scalar>& TCells,
                        const Array<scalar>& TBoundary, Array<scalar>& rhoCells, Array<scalar>& rhoBoundary) const {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    rhoCells = Array<scalar>(ctx_.nCellsWithGhosts());
    rhoBoundary = Array<scalar>(nb);
    const scalar* pc = pCells.data();
    const scalar* pb = pBoundary.data();
    const scalar* Tc = TCells.data();
    const scalar* Tb = TBoundary.data();
    scalar* rc = rhoCells.data();
    scalar* rb = rhoBoundary.data();
    parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = 0; });
    const bool psiRho = !rho_;
    forThermoCells(
        mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) {
            rc[c] = psiRho ? tp.psi(pc[c], Tc[c]) * pc[c] : tp.rho(pc[c], Tc[c]);
        });
    for (label i = 0; i < T_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = T_->patchField(i);
        if (pf.size() == 0 || pf.isEmpty()) continue;
        const label b0 = pf.boundaryStart();
        forThermoFaces(
            mv, b0, pf.size(), VELA_LAMBDA(label b, const ThermoProperties& tp) {
                rb[b] = psiRho ? tp.psi(pb[b], Tb[b]) * pb[b] : tp.rho(pb[b], Tb[b]);
            });
    }
}

void FluidThermo::correctRho(const Array<scalar>& dCells, const Array<scalar>& dBoundary, scalar rhoMin,
                             scalar rhoMax) {
    if (ubU_) {
        // ubRhoThermo::correctRho(dp): here d is dp itself; each gas takes
        // rho += psi dp, then the mixture density.
        const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
        Array<scalar> uc(nc), ub(nb), bc(nc), bb(nb);
        const scalar* dc = dCells.data();
        const scalar* db = dBoundary.data();
        const scalar* puc = ubU_->psi().internal().data();
        const scalar* pub = ubU_->psi().boundary().data();
        const scalar* pbc = ubB_->psi().internal().data();
        const scalar* pbb = ubB_->psi().boundary().data();
        scalar* o1 = uc.data();
        scalar* o2 = ub.data();
        scalar* o3 = bc.data();
        scalar* o4 = bb.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                o1[c] = puc[c] * dc[c];
                o3[c] = pbc[c] * dc[c];
            });
        parallel_for(
            nb, VELA_LAMBDA(label f) {
                o2[f] = pub[f] * db[f];
                o4[f] = pbb[f] * db[f];
            });
        ubU_->correctRho(uc, ub, rhoMin, rhoMax);
        ubB_->correctRho(bc, bb, rhoMin, rhoMax);
        mixUb();
        return;
    }
    if (!rho_) return;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    scalar* rc = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar* dc = dCells.data();
    const scalar* db = dBoundary.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar r = rc[c] + dc[c];
            r = r > rhoMin ? r : rhoMin;
            rc[c] = r < rhoMax ? r : rhoMax;
        });
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            scalar r = rb[b] + db[b];
            r = r > rhoMin ? r : rhoMin;
            rb[b] = r < rhoMax ? r : rhoMax;
        });
}

// v1912 energyJump::updateCoeffs (owner patch): jump = he(p_b, T jump) with
// the face cells' composition. For an absolute energy scale this is the
// energy AT the jump temperature, not a difference (hConst: Cp (dT - Tstd)),
// as in v1912.
void FluidThermo::updateEnergyJumps() {
    const MixtureView mv = mixtureView();
    const scalar* pb = p_.boundary().data();
    const FvMeshView m = ctx_.mesh().view();
    for (label i = 0; i < he_->nPatches(); ++i) {
        auto* hj = dynamic_cast<fv::JumpCyclicPatchField*>(&he_->patchField(i));
        if (!hj || hj->kind() != fv::JumpCyclicPatchField::Kind::energyJump || !hj->owner() || hj->size() == 0)
            continue;
        const auto* tj = dynamic_cast<const fv::JumpCyclicPatchField*>(&T_->patchField(i));
        if (!tj) continue;
        const scalar* Tj = tj->jump().data();
        scalar* hjump = hj->energyJump().data();
        const label s0 = hj->start(), b0 = hj->boundaryStart();
        parallel_for(hj->size(), VELA_LAMBDA(label k) { hjump[k] = mv.cell(m.owner[s0 + k]).HE(pb[b0 + k], Tj[k]); });
        hj->refreshNeighbourJump();
    }
}

Array<scalar> FluidThermo::heFromBoundaryT() const {
    const label nb = ctx_.nBoundaryFaces();
    Array<scalar> out(nb);
    const MixtureView mv = mixtureView();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    scalar* o = out.data();
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { o[b] = tp.HE(pb[b], Tb[b]); });
    return out;
}

void FluidThermo::updateEnergyBoundaries() {
    // Tw.evaluate() of every energy patch, then the energy coefficients.
    T_->correctBoundaryConditions();
    updateEnergyJumps();
    const MixtureView mv = mixtureView();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    scalar* hb = he_->boundary().data();
    for (label i = 0; i < he_->nPatches(); ++i) {
        const int kind = heKind_[i];
        if (kind == heOther) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(he_->patchField(i));
        if (mp.size() == 0) continue;
        const label b0 = mp.boundaryStart();
        // OpenFOAM 13 mixedEnergyCalculatedTemperature (specieTransfer):
        // the temperature condition gives the energy's coefficients.
        if (const auto* st = dynamic_cast<const fv::SpecieTransferTemperature13PatchField*>(&T_->patchField(i))) {
            const std::size_t bytes = static_cast<std::size_t>(mp.size()) * sizeof(scalar);
            mem::copyBackendToBackend(mp.valueFraction().data(), st->heValueFraction().data(), bytes);
            mem::copyBackendToBackend(mp.refValue().data(), st->heRefValue().data(), bytes);
            mem::copyBackendToBackend(mp.refGrad().data(), st->heRefGrad().data(), bytes);
            continue;
        }
        if (kind == heFixed) {
            // operator==(he(pw, Tw)): coefficients and face values.
            scalar* rv = mp.refValue().data();
            forThermoFaces(
                mv, b0, mp.size(), VELA_LAMBDA(label b, const ThermoProperties& tp) {
                    const scalar h = tp.HE(pb[b], Tb[b]);
                    rv[b - b0] = h;
                    hb[b] = h;
                });
            continue;
        }
        const auto& Tp = dynamic_cast<const fv::MixedPatchField<scalar>&>(T_->patchField(i));
        // Cpv(pw, Tw) * dT/dn, with dT/dn = T's gradient (zeroGradient: 0)
        // or, for mixed, refGrad, + deltaCoeffs*(he(pw, Tw) - he(pw, Tw,
        // faceCells)): the same temperature with the face cells'
        // composition (zero for a pure mixture). OpenFOAM 13 evaluates the
        // face cells' energy at the cells' own pressure (BasicThermo::he(T,
        // cells) takes p of the cells), so an equation of state whose energy
        // depends on p (rhoConst, Boussinesq, ...) adds deltaCoeffs*(he(pw, Tw)
        // - he(pc, Tw)) even for a pure mixture; v1912 and v2412 pass pw.
        scalar* rg = mp.refGrad().data();
        const bool mixed = kind == heMixed;
        const scalar* Trg = Tp.refGrad().data();
        const FvMeshView m = ctx_.mesh().view();
        const label s0 = mp.start();
        const bool multi = mv.n > 0;
        // OpenFOAM 13: the face cells' energy at their own pressure.
        const scalar* pfc = io::foundationDialect() ? p_.internal().data() : nullptr;
        if (multi)
            parallel_for(
                mp.size(), VELA_LAMBDA(label k) {
                    const label b = b0 + k, f = s0 + k, c = m.owner[f];
                    const ThermoProperties tf = mv.face(b);
                    scalar g = tf.Cpv(pb[b], Tb[b]) * Trg[k];
                    g += m.deltaCoeffs[f] * (tf.HE(pb[b], Tb[b]) - mv.cell(c).HE(pfc ? pfc[c] : pb[b], Tb[b]));
                    rg[k] = g;
                });
        else if (pfc)
            forThermoFaces(
                mv, b0, mp.size(), VELA_LAMBDA(label b, const ThermoProperties& tf) {
                    const label k = b - b0, f = s0 + k;
                    rg[k] = tf.Cpv(pb[b], Tb[b]) * Trg[k] +
                            m.deltaCoeffs[f] * (tf.HE(pb[b], Tb[b]) - tf.HE(pfc[m.owner[f]], Tb[b]));
                });
        else
            forThermoFaces(
                mv, b0, mp.size(),
                VELA_LAMBDA(label b, const ThermoProperties& tf) { rg[b - b0] = tf.Cpv(pb[b], Tb[b]) * Trg[b - b0]; });
        if (mixed) {
            mem::copyBackendToBackend(mp.valueFraction().data(), Tp.valueFraction().data(), mp.size() * sizeof(scalar));
            scalar* rv = mp.refValue().data();
            const scalar* Trv = Tp.refValue().data();
            forThermoFaces(
                mv, b0, mp.size(),
                VELA_LAMBDA(label b, const ThermoProperties& tp) { rv[b - b0] = tp.HE(pb[b], Trv[b - b0]); });
        }
    }
}

fv::volScalarField FluidThermo::alphahe() const {
    fv::volScalarField a(ctx_, "alphahe", scalar(0), "calculated");
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    const scalar* ac = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    scalar* oc = a.internal().data();
    scalar* ob = a.boundary().data();
    if (!storedCpByCpvCells_.empty()) {
        const scalar* rc = storedCpByCpvCells_.data();
        const scalar* rb = storedCpByCpvBoundary_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * ac[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ab[b]; });
        a.updateGhosts();
        return a;
    }
    forThermoCells(
        mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { oc[c] = tp.CpByCpv(pc[c], Tc[c]) * ac[c]; });
    forThermoFaces(
        mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.CpByCpv(pb[b], Tb[b]) * ab[b]; });
    a.updateGhosts();
    return a;
}

fv::volScalarField FluidThermo::alphaEff(const fv::volScalarField& alphat) const {
    fv::volScalarField a(ctx_, "alphaEff", scalar(0), "calculated");
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    const scalar* ac = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    const scalar* tc = alphat.internal().data();
    const scalar* tb = alphat.boundary().data();
    scalar* oc = a.internal().data();
    scalar* ob = a.boundary().data();
    if (unscaledAlphat_ && !storedCpByCpvCells_.empty()) {
        const scalar* rc = storedCpByCpvCells_.data();
        const scalar* rb = storedCpByCpvBoundary_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * ac[c] + tc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ab[b] + tb[b]; });
    } else if (unscaledAlphat_) {
        forThermoCells(
            mv, nc,
            VELA_LAMBDA(label c, const ThermoProperties& tp) { oc[c] = tp.CpByCpv(pc[c], Tc[c]) * ac[c] + tc[c]; });
        forThermoFaces(
            mv, 0, nb,
            VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.CpByCpv(pb[b], Tb[b]) * ab[b] + tb[b]; });
    } else {
        forThermoCells(
            mv, nc,
            VELA_LAMBDA(label c, const ThermoProperties& tp) { oc[c] = tp.CpByCpv(pc[c], Tc[c]) * (ac[c] + tc[c]); });
        forThermoFaces(
            mv, 0, nb,
            VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.CpByCpv(pb[b], Tb[b]) * (ab[b] + tb[b]); });
    }
    a.updateGhosts();
    return a;
}

Array<scalar> FluidThermo::CpCells() const {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells();
    Array<scalar> out(nc);
    scalar* o = out.data();
    const scalar* pc = p_.internal().data();
    const scalar* Tc = T_->internal().data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { o[c] = tp.Cp(pc[c], Tc[c]); });
    return out;
}

Array<scalar> FluidThermo::CpByCpvCells() const {
    const MixtureView mv = mixtureView();
    const label nc = ctx_.nCells();
    Array<scalar> out(nc);
    scalar* o = out.data();
    const scalar* pc = p_.internal().data();
    const scalar* Tc = T_->internal().data();
    forThermoCells(mv, nc, VELA_LAMBDA(label c, const ThermoProperties& tp) { o[c] = tp.CpByCpv(pc[c], Tc[c]); });
    return out;
}

Array<scalar> FluidThermo::CpBoundary() const {
    const MixtureView mv = mixtureView();
    const label nb = ctx_.nBoundaryFaces();
    Array<scalar> out(nb);
    scalar* o = out.data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    forThermoFaces(mv, 0, nb, VELA_LAMBDA(label b, const ThermoProperties& tp) { o[b] = tp.Cp(pb[b], Tb[b]); });
    return out;
}

void FluidThermo::kappaInto(fv::volScalarField& k) const {
    if (!storedKappaCells_.empty() && !storedKappaBoundary_.empty()) {
        k.internal() = storedKappaCells_.clone();
        k.boundary() = storedKappaBoundary_.clone();
        return;
    }
    const MixtureView mv = mixtureView();
    scalar* o = k.internal().data();
    const scalar* pc = p_.internal().data();
    const scalar* Tc = T_->internal().data();
    forThermoCells(
        mv, ctx_.nCells(), VELA_LAMBDA(label c, const ThermoProperties& tp) { o[c] = tp.kappa(pc[c], Tc[c]); });
    scalar* ob = k.boundary().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    forThermoFaces(
        mv, 0, ctx_.nBoundaryFaces(),
        VELA_LAMBDA(label b, const ThermoProperties& tp) { ob[b] = tp.kappa(pb[b], Tb[b]); });
}

Array<scalar> FluidThermo::kappaEffBoundary(const fv::volScalarField* alphat) const {
    Array<scalar> out = CpBoundary();
    scalar* o = out.data();
    const scalar* a = alpha_->boundary().data();
    const scalar* at = alphat ? alphat->boundary().data() : nullptr;
    // One kernel per case (nvcc 12.6.3 stalls on null-pointer choices in loops).
    if (at)
        parallel_for(out.size(), VELA_LAMBDA(label b) { o[b] = o[b] * (a[b] + at[b]); });
    else
        parallel_for(out.size(), VELA_LAMBDA(label b) { o[b] = o[b] * a[b]; });
    return out;
}

void FluidThermo::storeOldTimes() {
    he_->storeOldTime();
    T_->storeOldTime();
    if (heu_) heu_->storeOldTime();
}

io::FieldData FluidThermo::TwriteData() const { return solvers::toFieldData(*T_, Tdata_); }

}  // namespace vela::thermo
