// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM Foundation (v11+) fvModels and fvConstraints in the OpenFOAM.com
// fvOptions form (io::foundationFvOptions): the model types with a v1912
// equivalent, and the zone generators of a `cellZone { type ...; }`
// selection.
#include "foundation_fv_models.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <regex>
#include <set>
#include <sstream>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace fs = std::filesystem;

namespace vela::io {

namespace {

std::string entryText(const Entry& e) {
    return e.isDict() ? e.keyword() + "\n{\n" + e.dict().toString() + "}\n"
                      : e.keyword() + " " + toString(e.stream()) + ";\n";
}

// Names used as $variables in the case's fvModels/fvConstraints files:
// entries that only hold a value for those are not copied (OpenFOAM never
// reads them as coefficients).
thread_local std::set<std::string> macroNames;

void collectMacroNames(const std::string& caseDir, const std::string& region) {
    macroNames.clear();
    static const std::regex var(R"(\$\{?([A-Za-z_][A-Za-z0-9_]*))");
    for (const char* f : {"fvModels", "fvConstraints"})
        for (const char* top : {"constant", "system"}) {
            fs::path p = fs::path(caseDir) / top;
            if (!region.empty()) p /= region;
            p /= f;
            std::ifstream in(p);
            if (!in) continue;
            std::stringstream ss;
            ss << in.rdbuf();
            const std::string text = ss.str();
            for (auto it = std::sregex_iterator(text.begin(), text.end(), var); it != std::sregex_iterator(); ++it)
                macroNames.insert((*it)[1].str());
        }
}

// The entries of `d` except those named in `skip` (all marked read).
std::string copyExcept(const Dictionary& d, std::initializer_list<const char*> skip) {
    std::string out;
    for (const Entry* e : d.entries()) {
        e->markUsed();
        bool s = macroNames.count(e->keyword()) > 0;
        for (const char* k : skip) s = s || e->keyword() == k;
        if (!s) out += entryText(*e);
    }
    return out;
}

// A geometric selection step (v2412 cellSetOption form) for one source.
std::string step(const std::string& name, const std::string& action, const std::string& source,
                 const std::string& body) {
    return name + "\n{\naction " + action + ";\nsource " + source + ";\n" + body + "}\n";
}

// The model's coefficients: <type>Coeffs when present, else the entry.
const Dictionary& coeffsOf(const Dictionary& o, const std::string& type) {
    // <type>Coeffs (OpenFOAM 13), or `<type> { }` first in OpenFOAM 14.
    const Dictionary& c = modelTypeDict(o, type);
    if (&c != &o) o.findEntry(o.findDict(type) == &c ? type : type + "Coeffs")->markUsed();
    return c;
}

}  // namespace

bool foundationZoneSelection(const Dictionary& z, std::string& text, std::string& why) {
    const std::string type = z.get<std::string>("type");
    std::string select = "inside";
    z.readIfPresent("select", select);
    if (const Entry* e = z.findEntry("moveUpdate")) e->markUsed();  // the solvers here do not move the mesh
    if (const Entry* e = z.findEntry("zoneType")) {
        if (toString(e->stream()) != "cell") {
            why = "a " + toString(e->stream()) + " zone is not a cell selection";
            return false;
        }
    }
    if (select != "inside" && select != "outside") {
        why = "select " + select + " (inside or outside)";
        return false;
    }
    std::string body;
    if (type == "containsPoints") {
        if (select == "outside") {
            why = "containsPoints with select outside";
            return false;
        }
        text = "selectionMode points;\npoints " + toString(z.lookupStream("points")) + ";\n";
        return true;
    }
    if (type == "lookup") {
        if (select == "outside") {
            why = "lookup with select outside";
            return false;
        }
        text = "selectionMode cellZone;\ncellZone " + z.get<std::string>("name") + ";\n";
        return true;
    }
    if (type == "box") {
        for (const char* k : {"box", "boxes", "min", "max"})
            if (const Entry* e = z.findEntry(k)) body += k + std::string(" ") + toString(e->stream()) + ";\n";
        body = step("zone", "use", "boxToCell", body);
    } else if (type == "sphere") {
        // Foundation's sphere includes the cells on its surface (<=).
        body = step("zone", "use", "sphereToCell",
                    "origin " + toString(z.lookupStream("centre")) + ";\nradius " + toString(z.lookupStream("radius")) +
                        ";\nclosed true;\n");
    } else if (type == "cylinder") {
        body = step("zone", "use", "cylinderToCell",
                    "point1 " + toString(z.lookupStream("point1")) + ";\npoint2 " + toString(z.lookupStream("point2")) +
                        ";\nradius " + toString(z.lookupStream("radius")) + ";\n");
    } else {
        why = "the " + type + " zone generator is not supported (box, sphere, cylinder, containsPoints, lookup)";
        return false;
    }
    if (select == "outside") body += "outside\n{\naction invert;\n}\n";
    for (const Entry* e : z.entries()) e->markUsed();
    text = "selectionMode geometric;\nselection\n{\n" + body + "}\n";
    return true;
}

bool translateFoundationModel(const std::string& n, const std::string& type, const Dictionary& o,
                              const std::string& caseDir, const std::string& region, FoundationOptions& r,
                              const std::function<std::string(const Dictionary&)>& selection) {
    collectMacroNames(caseDir, region);
    if (type == "clouds" || type == "filmCloudTransfer" || type == "filmVoFTransfer") {
        // The Lagrangian clouds of constant/cloudProperties, and the film
        // side of their film transfer: the solvers (reactingParcelFoam's
        // Foundation mode, a multicomponentFluid region; the film region,
        // also for filmVoFTransfer) own them.
        for (const Entry* e : o.entries()) e->markUsed();
        return true;
    }
    if (type == "buoyancyForce") {
        // eqn += g (kinematic) or rho g, as v1912's buoyancyForce.
        const Dictionary& c = coeffsOf(o, type);
        if (c.found("phase")) return false;
        const std::string U = c.getOrDefault<std::string>("U", "U");
        r.text += n + "\n{\ntype buoyancyForce;\nfields (" + U + ");\n}\n";
        return true;
    }
    if (type == "porosityForce") {
        // explicitPorositySource: the porosity model reads the same
        // coefficients (cellZone, type, <model>Coeffs or inline values).
        const Dictionary& c = coeffsOf(o, type);
        const Entry* z = c.findEntry("cellZone");
        if (!z) z = o.findEntry("cellZone");
        if (!z || z->isDict()) return false;
        z->markUsed();
        r.text += n + "\n{\ntype explicitPorositySource;\nexplicitPorositySourceCoeffs\n{\nselectionMode cellZone;\n" +
                  "cellZone " + toString(z->stream()) + ";\n" + copyExcept(c, {"cellZone", "libs"}) + "}\n}\n";
        return true;
    }
    if (type == "interRegionHeatTransfer" || type == "interRegionPorosityForce") {
        // OpenFOAM 13's inter-region models (cells of two regions that
        // overlap in space): the multi-region solver's own implementations,
        // with every coefficient in <vela type>Coeffs (the porosity model has
        // its own `type`).
        const std::string vt = type == "interRegionHeatTransfer" ? "foundationInterRegionHeatTransfer"
                                                                 : "foundationInterRegionPorosityForce";
        const Dictionary& c = coeffsOf(o, type);
        std::string body = copyExcept(o, {"type", "libs", (type + "Coeffs").c_str()});
        if (&c != &o) body += copyExcept(c, {"libs"});
        r.text += n + "\n{\ntype " + vt + ";\n" + vt + "Coeffs\n{\n" + body + "}\n}\n";
        return true;
    }
    if (type == "actuationDisk") {
        const Dictionary& c = coeffsOf(o, type);
        if (c.found("phase")) return false;
        const std::string U = c.getOrDefault<std::string>("U", "U");
        // Foundation weights the thrust with each cell's density (v1912: the
        // upstream cell's).
        r.text += n + "\n{\ntype actuationDiskSource;\n" + selection(o) + "fields (" + U + ");\ncellDensity true;\n" +
                  copyExcept(c, {"type", "libs", "U", "cellZone", "cellSet", "points", "selectionMode",
                                 "actuationDiskCoeffs"}) +
                  "}\n";
        return true;
    }
    if (type == "rotorDisk") {
        const Dictionary& c = coeffsOf(o, type);
        const std::string U = c.getOrDefault<std::string>("U", "U");
        r.text +=
            n + "\n{\ntype rotorDisk;\n" + selection(o) + "fields (" + U + ");\n" +
            copyExcept(c, {"type", "libs", "U", "cellZone", "cellSet", "points", "selectionMode", "rotorDiskCoeffs"}) +
            "}\n";
        return true;
    }
    if (type == "fixedTemperature") {
        const Dictionary& c = coeffsOf(o, type);
        if (c.found("phase")) return false;
        r.text += n + "\n{\ntype fixedTemperatureConstraint;\n" + selection(o) +
                  copyExcept(
                      // OpenFOAM 13's fvConstraints have no time window: timeStart
                      // and duration (v1912 fvOptions keywords) are never read.
                      c, {"type", "libs", "cellZone", "cellSet", "points", "selectionMode", "fixedTemperatureCoeffs",
                          "timeStart", "duration"}) +
                  "}\n";
        return true;
    }
    if (type == "massSource") {
        // OpenFOAM 13 massSource: a mass flow rate over a cell zone, with
        // the fields' values from their `sources` conditions.
        const Dictionary& c = coeffsOf(o, type);
        // (a phase: the Euler-Euler solvers apply it to that phase's fields)
        if (c.found("rho")) return false;
        r.text +=
            n + "\n{\ntype foundationMassSource;\n" + selection(o) +
            copyExcept(c, {"type", "libs", "cellZone", "cellSet", "points", "selectionMode", "massSourceCoeffs"}) +
            "}\n";
        return true;
    }
    if (type == "volumeSource") {
        // OpenFOAM 13 volumeSource: the incompressible massSource.
        const Dictionary& c = coeffsOf(o, type);
        if (c.found("phase")) return false;
        r.text +=
            n + "\n{\ntype foundationVolumeSource;\n" + selection(o) +
            copyExcept(c, {"type", "libs", "cellZone", "cellSet", "points", "selectionMode", "volumeSourceCoeffs"}) +
            "}\n";
        return true;
    }
    if (type == "volumeBlockage" || type == "volumeFractionSource") {
        // OpenFOAM 13 volumeBlockage: alpha.<volumePhase> blocks part of
        // each cell (superficial flux and velocity).
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundationVolumeBlockage;\n" + copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "isotropicDamping" || type == "verticalDamping" || type == "waveForcing") {
        // OpenFOAM 13 wave-library damping (relaxation zones).
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundation" + std::string(1, char(std::toupper(type[0]))) + type.substr(1) + ";\n" +
                  copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "OUForce") {
        // OpenFOAM 13 OUForce: random forcing of a periodic box.
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundationOUForce;\n" + copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "solidThermalEquilibrium") {
        // OpenFOAM 13: a solid in thermal equilibrium with the fluid.
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundationSolidThermalEquilibrium;\n" + copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "VoFTurbulenceDamping" || type == "compressible::VoFTurbulenceDamping") {
        // OpenFOAM 13 interface turbulence damping (incompressibleVoF,
        // compressibleVoF).
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundationVoFTurbulenceDamping;\n" + copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "phaseLimitStabilisation") {
        // v1912's <type>PhaseLimitStabilization; the stabilised fields are
        // the viscoelastic stresses (symmTensor).
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype symmTensorPhaseLimitStabilization;\n" +
                  copyExcept(c, {"type", "libs", "phaseLimitStabilisationCoeffs"}) + "}\n";
        return true;
    }
    if (type == "KochFriedlanderSintering") {
        // OpenFOAM 13 population balance sintering: the Euler solver's
        // fractal size groups read it (the option adds nothing itself).
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundationPopulationBalanceSource;\nmodel " + type + ";\n" +
                  copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "heatTransferLimitedPhaseChange" || type == "massDiffusionLimitedPhaseChange" ||
        type == "wallBoiling" || type == "reactionDrivenPhaseChange" || type == "phaseSurfaceBoiling" ||
        type == "wallCondensation" || type == "phaseSurfaceCondensation") {
        // OpenFOAM 13 multiphaseEuler phase change: the Euler solver reads
        // the model (foundationPhaseChange options add nothing themselves).
        const Dictionary& c = coeffsOf(o, type);
        r.text +=
            n + "\n{\ntype foundationPhaseChange;\nmodel " + type + ";\n" + copyExcept(c, {"type", "libs"}) + "}\n";
        return true;
    }
    if (type == "multiphaseEuler::cavitation") {
        // OpenFOAM 13 multiphaseEuler cavitation (its `model` is the
        // cavitation model): the Euler solver reads it.
        const Dictionary& c = coeffsOf(o, type);
        r.text += n + "\n{\ntype foundationPhaseChange;\nmodel cavitation;\ncavitationModel " +
                  c.get<std::string>("model") + ";\n" + copyExcept(c, {"type", "libs", "model"}) + "}\n";
        return true;
    }
    if (type == "fixedValue") {
        // One typed fixed-value constraint per field.
        const Dictionary& c = coeffsOf(o, type);
        const Dictionary* fv = c.findDict("fieldValues");
        if (!fv) return false;
        const std::string sel = selection(o);
        const std::string rest = copyExcept(
            c, {"type", "libs", "cellZone", "cellSet", "points", "selectionMode", "fieldValues", "fixedValueCoeffs",
                "timeStart", "duration"});  // no time window in OpenFOAM 13's fvConstraints
        for (const Entry* e : fv->entries()) {
            e->markUsed();
            if (!e->isStream() || e->stream().empty()) return false;
            const bool vec = e->stream()[0].isPunct('(');
            r.text += n + "_" + e->keyword() + "\n{\ntype " + (vec ? "vector" : "scalar") + "FixedValueConstraint;\n" +
                      sel + rest + "fieldValues\n{\n" + entryText(*e) + "}\n}\n";
        }
        return true;
    }
    return false;
}

// OpenFOAM Foundation (v10+) dynamicMeshDict: `mover { type motionSolver;
// motionSolver <solver>; <coefficients> }` is v1912's dynamicMotionSolverFvMesh
// with the same motion solver and coefficients; a refiner or meshToMesh
// topoChanger with such a mover stays (MeshMotion and the solver read it).
// Any other topoChanger or mover and the v1912 form are returned as read
// (the case check refuses what has no v1912 form).
namespace {
// The translated dictionary keeps the files that top-level sub-dictionaries
// were #included from (unread ones there are variable sets).
Dictionary keepIncludeSources(const Dictionary& from, Dictionary to) {
    for (const Entry* e : to.entries()) {
        if (!e->isDict()) continue;
        for (const Entry* o : from.entries())
            if (o->keyword() == e->keyword() && o->isDict() && o->dict().sourceName() != from.sourceName())
                const_cast<Entry*>(e)->dict().setSourceName(o->dict().sourceName());  // no lookup: stays unread
    }
    return to;
}

// OpenFOAM 14 movers name the motion solver as their type (`mover { type
// solidBody; solidBodyMotionFunction { type rotatingMotion; ... } }`, `type
// list;` with the solvers as sub-dictionaries): their OpenFOAM 13 form
// (`type motionSolver; motionSolver solidBody; solidBodyMotionFunction
// rotatingMotion; rotatingMotionCoeffs { ... }`, motionSolverList).
std::string of14MotionFunction(const Dictionary& f) {
    const std::string type = f.get<std::string>("type");
    std::string text = "solidBodyMotionFunction " + type + ";\n" + type + "Coeffs\n{\n";
    for (const Entry* e : f.entries()) {
        e->markUsed();
        if (e->keyword() == "type") continue;
        // multiMotion: each motion in the same form.
        if (type == "multiMotion" && e->isDict())
            text += e->keyword() + "\n{\n" + of14MotionFunction(e->dict()) + "}\n";
        else
            text += entryText(*e);
    }
    return text + "}\n";
}

std::string of14Solver(const Dictionary& m, bool top) {
    const std::string type = m.get<std::string>("type");
    std::string text = top ? "type motionSolver;\n" : "";
    if (type == "list") {
        text += "motionSolver motionSolverList;\nsolvers\n{\n";
        for (const Entry* e : m.entries())
            if (e->isDict()) text += e->keyword() + "\n{\n" + of14Solver(e->dict(), false) + "}\n";
        text += "}\n";
        for (const Entry* e : m.entries())
            if (!e->isDict() && e->keyword() != "type") text += entryText(*e);
        return text;
    }
    text += "motionSolver " + type + ";\n";
    for (const Entry* e : m.entries()) {
        if (e->keyword() == "type") continue;
        if (e->keyword() == "solidBodyMotionFunction" && e->isDict())
            text += of14MotionFunction(e->dict());
        else
            text += entryText(*e);
    }
    return text;
}

// Whether `mover` is in OpenFOAM 14's form.
bool of14Mover(const Dictionary& m) {
    std::string type;
    if (!m.readIfPresent("type", type)) return false;
    return type != "motionSolver" && type != "multiValveEngine" && type != "none";
}
}  // namespace

namespace {

// Entries a file's own expansions read while it was parsed (`rho 500; mass
// #calc "$rho*...";`), by their dictionary's keyword and their own: the
// translated form is parsed again from text, where the expansion is gone.
using UsedLeaves = std::set<std::pair<std::string, std::string>>;

void usedLeaves(const Dictionary& d, const std::string& parent, UsedLeaves& out) {
    for (const Entry* e : d.entries()) {
        if (e->isDict())
            usedLeaves(e->dict(), e->keyword(), out);
        else if (e->used())
            out.emplace(parent, e->keyword());
    }
}

void markLeaves(const Dictionary& d, const std::string& parent, const UsedLeaves& used) {
    for (const Entry* e : d.entries()) {
        if (e->isDict())
            markLeaves(e->dict(), e->keyword(), used);
        else if (used.count({parent, e->keyword()}))
            e->markUsed();
    }
}

Dictionary translateDynamicMeshDict(Dictionary d, const std::string& file, const ParseOptions& po);

}  // namespace

Dictionary readDynamicMeshDict(const std::string& file, const ParseOptions& po) {
    Dictionary d = readDictionary(file, po);
    if (!foundationDialect()) return d;
    UsedLeaves used;
    usedLeaves(d, "", used);
    Dictionary t = translateDynamicMeshDict(std::move(d), file, po);
    if (!used.empty()) markLeaves(t, "", used);
    return t;
}

namespace {

Dictionary translateDynamicMeshDict(Dictionary d, const std::string& file, const ParseOptions& po) {
    if (const Dictionary* m = d.findDict("mover"); m && of14Mover(*m)) {
        macroNames.clear();
        std::string text;
        for (const Entry* e : d.entries())
            text += e->keyword() == "mover" ? "mover\n{\n" + of14Solver(*m, true) + "}\n" : entryText(*e);
        d = keepIncludeSources(d, parseDictionary(text, file, po));
    }
    if (const Dictionary* topo = d.findDict("topoChanger")) {
        // `topoChanger { type refiner; mover none; ... }` without a mover is
        // v1912's dynamicRefineFvMesh with the same coefficients.
        std::string type, inner = "none";
        topo->readIfPresent("mover", inner);
        if (!topo->readIfPresent("type", type)) return d;
        // `topoChanger { type meshToMesh; }` (swaps to prepared meshes) is
        // kept with a motionSolver mover, as the refiner is.
        if (type == "meshToMesh" && !d.findDict("mover")) return d;
        if ((type != "refiner" || inner != "none") && type != "meshToMesh") return d;
        if (const Dictionary* mover = d.findDict("mover")) {
            // A mover too: its motion as below, the refiner's coefficients
            // kept in topoChanger (read by the solver).
            std::string mtype;
            mover->readIfPresent("type", mtype);
            if (mtype != "multiValveEngine" && (mtype != "motionSolver" || !mover->found("motionSolver"))) return d;
            macroNames.clear();
            std::string text = "dynamicFvMesh dynamicMotionSolverFvMesh;\n" +
                               std::string(mtype == "multiValveEngine" ? "motionSolver multiValveEngine;\n" : "") +
                               copyExcept(*mover, {"type", "libs"});
            for (const Entry* e : d.entries()) {
                if (e->keyword() != "mover") text += entryText(*e);
            }
            return keepIncludeSources(d, parseDictionary(text, file, po));
        }
        macroNames.clear();
        std::string text = "dynamicFvMesh dynamicRefineFvMesh;\ndynamicRefineFvMeshCoeffs\n{\n" +
                           copyExcept(*topo, {"type", "libs", "mover"}) + "}\n";
        for (const Entry* e : d.entries()) {
            if (e->keyword() != "topoChanger") text += entryText(*e);
        }
        return keepIncludeSources(d, parseDictionary(text, file, po));
    }
    const Dictionary* mover = d.findDict("mover");
    if (!mover) return d;
    std::string type;
    mover->readIfPresent("type", type);
    // multiValveEngine: OpenFOAM 13's engine mover, read as a motion solver
    // of that name (fv::MeshMotion).
    if (type != "multiValveEngine" && (type != "motionSolver" || !mover->found("motionSolver"))) return d;
    macroNames.clear();
    std::string text = "dynamicFvMesh dynamicMotionSolverFvMesh;\n" +
                       std::string(type == "multiValveEngine" ? "motionSolver multiValveEngine;\n" : "") +
                       copyExcept(*mover, {"type", "libs"});
    for (const Entry* e : d.entries()) {
        if (e->keyword() != "mover") text += entryText(*e);
    }
    return keepIncludeSources(d, parseDictionary(text, file, po));
}

}  // namespace

}  // namespace vela::io

namespace vela::io {

namespace {

// "a_dispersedIn_b" -> "(a in b)", "a_segregatedWith_b" and "a_b" ->
// "(a and b)" (OpenFOAM Foundation phase interface names); empty when the
// name is not an interface of two of `phases`.
std::string foundationInterface(const std::string& key, const std::vector<std::string>& phases) {
    const auto isPhase = [&](const std::string& n) { return std::find(phases.begin(), phases.end(), n) != phases.end(); };
    for (const auto& [sep, kind] : {std::pair<const char*, const char*>{"_dispersedIn_", "in"},
                                    {"_segregatedWith_", "and"}, {"_", "and"}}) {
        const std::string s = sep;
        for (std::size_t p = key.find(s); p != std::string::npos; p = key.find(s, p + 1)) {
            const std::string a = key.substr(0, p), b = key.substr(p + s.size());
            if (isPhase(a) && isPhase(b)) return "(" + a + " " + kind + " " + b + ")";
        }
    }
    return "";
}

// An OpenFOAM Foundation blending method in its v1912 form: `continuous
// { phase c; }` is v1912's `none` with that continuous phase, `segregated`
// keeps only the segregated models (v1912 has no such method).
std::string foundationBlending(const Dictionary& b, const std::string& src) {
    const std::string type = b.get<std::string>("type");
    if (type == "continuous") return "type none;\ncontinuousPhase " + b.get<std::string>("phase") + ";\n";
    if (type == "segregated") return "type segregated;\n";
    if (type != "linear" && type != "hyperbolic")
        refuse("blendingMethod", src + ": blending type " + type + " is not implemented (linear, hyperbolic, continuous, segregated)");
    macroNames.clear();
    return copyExcept(b, {});
}

// OpenFOAM 14's population balance layout, rewritten in OpenFOAM 13's: a
// phase's diameterModel { type populationBalance; populationBalance <pb>;
// nGroups <n>; } becomes a velocityGroup holding the next n size groups of
// <pb>, whose top-level dictionary gives the diameters of all its groups
// (sphericalDiameters: exponential, uniform or manual), the shape model, one
// coalescence model and one breakup model (OpenFOAM 13's breakupModels when
// it uses a daughter size distribution, else binaryBreakupModels).
Dictionary of14PopulationBalance(const Dictionary& pp, const std::string& file, const ParseOptions& po) {
    const auto phases = pp.get<std::vector<std::string>>("phases");
    struct Member {
        std::string phase, pb;
        long n;
    };
    std::vector<Member> members;
    std::vector<std::string> pbs;
    for (const std::string& ph : phases) {
        const Dictionary* d = pp.findDict(ph);
        const Dictionary* dm = d ? d->findDict("diameterModel") : nullptr;
        if (!dm || dm->get<std::string>("type") != "populationBalance") continue;
        Member m{ph, dm->get<std::string>("populationBalance"), dm->get<long>("nGroups")};
        if (m.n < 1) throw std::runtime_error(file + ": " + ph + ": nGroups must be positive");
        if (std::find(pbs.begin(), pbs.end(), m.pb) == pbs.end()) pbs.push_back(m.pb);
        members.push_back(m);
    }
    if (members.empty()) return pp;
    std::map<std::string, std::vector<double>> diameters;
    std::map<std::string, std::string> shapeName, shapeCoeffs;
    std::string coeffs = "populationBalanceCoeffs\n{\n";
    const auto num = [](double v) {
        char b[40];
        std::snprintf(b, sizeof b, "%.17g", v);
        return std::string(b);
    };
    for (const std::string& pb : pbs) {
        const Dictionary* x = pp.findDict(pb);
        if (!x) throw std::runtime_error(file + ": population balance " + pb + " not found");
        long n = 0;
        for (const Member& m : members)
            if (m.pb == pb) n += m.n;
        const Dictionary& sd = x->subDict("sphericalDiameters");
        const std::string st = sd.get<std::string>("type");
        std::vector<double> dv(static_cast<std::size_t>(n));
        if (st == "manual") {
            dv = sd.get<std::vector<double>>("values");
            if (static_cast<long>(dv.size()) != n)
                throw std::runtime_error(file + ": " + pb + "/sphericalDiameters: " + std::to_string(n) +
                                         " values are required");
        } else if (st == "exponential" || st == "uniform") {
            const double lo = sd.get<double>("min"), hi = sd.get<double>("max");
            const long q = st == "uniform" ? sd.getOrDefault<long>("q", 1) : 1;
            if (st == "uniform" && q != 0 && q != 1)
                refuse("populationBalance", file + ": " + pb + "/sphericalDiameters: uniform with q " +
                                                std::to_string(q) + " is not implemented yet (q 0 or 1)");
            for (long i = 0; i < n; ++i) {
                const double f = n > 1 ? static_cast<double>(i) / static_cast<double>(n - 1) : 0.0;
                double v;
                if (st == "exponential")
                    v = std::pow(hi / lo, f) * lo;
                else if (q == 0)
                    v = std::pow(lo, 1 - f) * std::pow(hi, f);
                else
                    v = (1 - f) * lo + f * hi;
                dv[static_cast<std::size_t>(i)] = v;
            }
        } else {
            refuse("populationBalance", file + ": " + pb + "/sphericalDiameters: type " + st +
                                            " is not implemented (exponential, uniform, manual)");
        }
        diameters[pb] = dv;
        // Shape: a word, or a dictionary whose coefficients each size group gets.
        if (const Dictionary* sh = x->findDict("shapeModel")) {
            shapeName[pb] = sh->get<std::string>("type");
            std::string c;
            for (const Entry* e : sh->entries())
                if (e->keyword() != "type") c += entryText(*e);
            shapeCoeffs[pb] = c;
        } else {
            shapeName[pb] = x->get<std::string>("shapeModel");
        }
        // One coalescence and one breakup model: a word or {type; coeffs}.
        const auto model = [&](const char* key, std::string& type, std::string& body) {
            if (const Dictionary* md = x->findDict(key)) {
                type = md->get<std::string>("type");
                for (const Entry* e : md->entries())
                    if (e->keyword() != "type") body += entryText(*e);
            } else {
                type = x->getOrDefault<std::string>(key, "none");
            }
        };
        std::string ct, cb, bt, bb;
        model("coalescenceModel", ct, cb);
        model("breakupModel", bt, bb);
        std::string coal = "coalescenceModels\n(\n", bin = "binaryBreakupModels\n(\n", brk = "breakupModels\n(\n";
        if (ct != "none" && ct != "noCoalescence") coal += ct + "\n{\n" + cb + "}\n";
        if (bt != "none" && bt != "noBreakup") {
            // OpenFOAM 14's daughterSizeDistribution breakup models (13's breakupModels).
            const bool dsd = bt == "Kusters" || bt == "Laakkonen" || bt == "exponential" || bt == "powerLaw";
            (dsd ? brk : bin) += bt + "\n{\n" + bb + "}\n";
        }
        coeffs += pb + "\n{\n" + coal + ");\n" + bin + ");\n" + brk + ");\n";
        for (const Entry* e : x->entries()) {
            const std::string& k = e->keyword();
            if (k != "sphericalDiameters" && k != "shapeModel" && k != "coalescenceModel" && k != "breakupModel")
                coeffs += entryText(*e);
        }
        coeffs += "}\n";
    }
    coeffs += "}\n";
    std::string text = "populationBalances (";
    for (const std::string& pb : pbs) text += " " + pb;
    text += " );\n";
    std::map<std::string, long> next;
    for (const Entry* e : pp.entries()) {
        const std::string& k = e->keyword();
        if (std::find(pbs.begin(), pbs.end(), k) != pbs.end()) continue;
        const auto mi = std::find_if(members.begin(), members.end(), [&](const Member& m) { return m.phase == k; });
        if (mi == members.end() || !e->isDict()) {
            text += entryText(*e);
            continue;
        }
        std::string body;
        for (const Entry* pe : e->dict().entries())
            if (pe->keyword() != "diameterModel") body += entryText(*pe);
        const long i0 = next[mi->pb];
        next[mi->pb] = i0 + mi->n;
        std::string groups;
        for (long i = i0; i < i0 + mi->n; ++i)
            groups +=
                "{ dSph " + num(diameters[mi->pb][static_cast<std::size_t>(i)]) + "; " + shapeCoeffs[mi->pb] + "}\n";
        body += "diameterModel velocityGroup;\nvelocityGroupCoeffs\n{\npopulationBalance " + mi->pb + ";\nshapeModel " +
                shapeName[mi->pb] + ";\nsizeGroups\n(\n" + groups + ");\n}\n";
        text += k + "\n{\n" + body + "}\n";
    }
    text += coeffs;
    return parseDictionary(text, file, po);
}

}  // namespace

Dictionary readFoundationPhaseProperties(const std::string& constantDir, const ParseOptions& po) {
    const std::string file = constantDir + "/phaseProperties";
    const Dictionary pp = foundationVersion() >= 14 ? of14PopulationBalance(readDictionary(file, po), file, po)
                                                    : readDictionary(file, po);
    if (!foundationDialect() || pp.found("type")) return pp;
    macroNames.clear();
    const auto phases = pp.get<std::vector<std::string>>("phases");
    for (const char* k : {"phaseTransfer"})
        if (pp.found(k))
            refuse("foundationDialect", file + ": " + k +
                                            " (OpenFOAM Foundation multiphaseEuler) is not supported yet in the "
                                            "Foundation layout");
    std::string text = "type basicMultiphaseSystem;\n";
    // Phases and the other entries VelaCFD reads as they are.
    text += copyExcept(pp, {"blending", "surfaceTension", "interfaceCompression"});
    // Named blending methods (default + those the model tables select).
    const Dictionary* named = pp.findDict("blending");
    if (named) pp.findEntry("blending")->markUsed();
    const auto namedBlending = [&](const std::string& name) -> std::string {
        const Dictionary* d = named ? named->findDict(name) : nullptr;
        if (!d) throw std::runtime_error(file + ": blending " + name + " not found");
        named->findEntry(name)->markUsed();
        return foundationBlending(*d, file + ": blending/" + name);
    };
    std::string blending = "blending\n{\n";
    if (named && named->findDict("default")) blending += "default\n{\n" + namedBlending("default") + "}\n";
    // OpenFOAM Foundation gives the aspect ratio inside the drag and lift
    // models (also the lift of a wallDamped one); v1912 has one aspectRatio
    // table.
    std::vector<std::pair<std::string, std::string>> aspect;
    std::function<std::string(const Dictionary&, const std::string&, const std::string&)> withoutAspectRatio =
        [&](const Dictionary& d, const std::string& pair, const std::string& src) {
            std::string out;
            for (const Entry* e : d.entries()) {
                e->markUsed();
                if (e->keyword() == "aspectRatio" && e->isDict()) {
                    const std::string a = e->dict().toString();
                    bool found = false;
                    for (const auto& [p, t] : aspect)
                        if (p == pair) {
                            found = true;
                            if (t != a)
                                refuse("foundationDialect", src + ": " + pair +
                                                                ": different aspect ratio models in its drag and lift");
                        }
                    if (!found) aspect.emplace_back(pair, a);
                } else if (e->keyword() == "lift" && e->isDict()) {
                    out += "lift\n{\n" + withoutAspectRatio(e->dict(), pair, src) + "}\n";
                } else {
                    out += entryText(*e);
                }
            }
            return out;
        };
    // One interface table in the v1912 list form.
    const auto table = [&](const Dictionary& d, const std::string& src, bool values) {
        std::string out = "(\n";
        for (const Entry* e : d.entries()) {
            if (e->keyword() == "blending") continue;
            e->markUsed();
            // a_b_displacedBy_c: the general model of the interface (a, b)
            // where a third phase c displaces them (drag only), written
            // "(a disp b) { displacingPhase c; ... }".
            const std::size_t dp = e->keyword().rfind("_displacedBy_");
            if (dp != std::string::npos) {
                const std::string c = e->keyword().substr(dp + 13);
                const std::string inner = foundationInterface(e->keyword().substr(0, dp), phases);
                const bool general = !inner.empty() && inner.find(" and ") != std::string::npos &&
                                     e->keyword().find("_segregatedWith_") == std::string::npos;
                if (std::find(phases.begin(), phases.end(), c) == phases.end() || !general || values ||
                    src.find(": drag") == std::string::npos || !e->isDict())
                    refuse("foundationDialect", src + ": " + e->keyword() +
                                                    ": displaced interfaces are supported for general drag models "
                                                    "only (a_b_displacedBy_c)");
                if (e->dict().getOrDefault<std::string>("type", "") == "none") continue;
                std::string ab = inner;
                ab.replace(ab.find(" and "), 5, " disp ");
                out += ab + "\n{\ndisplacingPhase " + c + ";\n" + withoutAspectRatio(e->dict(), inner, src) + "}\n";
                continue;
            }
            const std::string pair = foundationInterface(e->keyword(), phases);
            if (pair.empty())
                refuse("foundationDialect", src + ": " + e->keyword() +
                                                " is not a phase interface VelaCFD supports (a_dispersedIn_b, "
                                                "a_segregatedWith_b, a_b)");
            // A `none` model is no model.
            if (!values && e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "none") continue;
            if (values)
                out += pair + " " + toString(e->stream()) + "\n";
            else if (e->isDict())
                out += pair + "\n{\n" + withoutAspectRatio(e->dict(), pair, src) + "}\n";
            else
                refuse("foundationDialect", src + ": " + e->keyword() + " must be a dictionary");
        }
        return out + ");\n";
    };
    for (const char* k : {"surfaceTension", "interfaceCompression"})
        if (const Dictionary* d = pp.findDict(k)) {
            pp.findEntry(k)->markUsed();
            text += std::string(k) + "\n" + table(*d, file + ": " + k, std::string(k) == "interfaceCompression");
        }
    // constant/momentumTransfer and constant/heatTransfer: one dictionary of
    // interfaces per model, with a named or inline blending.
    static const char* models[] = {"drag", "virtualMass", "lift", "wallLubrication", "turbulentDispersion"};
    const auto modelBlending = [&](const std::string& model, const Dictionary& d, const std::string& src) {
        const Entry* e = d.findEntry("blending");
        if (!e) return;
        e->markUsed();
        blending += model + "\n{\n" +
                    (e->isDict() ? foundationBlending(e->dict(), src + "/blending") : namedBlending(d.get<std::string>("blending"))) +
                    "}\n";
    };
    const std::string mt = constantDir + "/momentumTransfer";
    if (fileExists(mt)) {
        const Dictionary m = readDictionary(mt, po);
        for (const Entry* e : m.entries()) {
            const bool known = std::find_if(std::begin(models), std::end(models), [&](const char* k) {
                                   return e->keyword() == k;
                               }) != std::end(models);
            if (!known || !e->isDict())
                refuse("foundationDialect", mt + ": " + e->keyword() + " is not supported yet (drag, virtualMass, lift, wallLubrication, turbulentDispersion)");
        }
        for (const char* k : models) {
            const Dictionary* d = m.findDict(k);
            text += std::string(k) + "\n" + (d ? table(*d, mt + ": " + k, false) : std::string("(\n);\n"));
            if (d) modelBlending(k, *d, mt + ": " + k);
        }
    } else {
        for (const char* k : models) text += std::string(k) + " ();\n";
    }
    const std::string ht = constantDir + "/heatTransfer";
    if (fileExists(ht)) {
        const Dictionary h = readDictionary(ht, po);
        // Two-resistance (sided) models, a_dispersedIn_b_inThe_c: the model
        // of phase c's side, v1912's heatTransfer.<c> tables.
        std::string plain;
        std::vector<std::pair<std::string, std::string>> sides;  // phase, table body
        // (the copies are what the solver reads; the file's entries count
        // as read)
        std::function<void(const Entry&)> markAll = [&](const Entry& x) {
            x.markUsed();
            if (x.isDict())
                for (const Entry* c : x.dict().entries()) markAll(*c);
        };
        for (const Entry* e : h.entries()) {
            if (e->keyword() == "blending") continue;
            markAll(*e);
            const std::string& key = e->keyword();
            const std::size_t at = key.rfind("_inThe_");
            const std::string side = at == std::string::npos ? std::string() : key.substr(at + 7);
            if (at == std::string::npos || std::find(phases.begin(), phases.end(), side) == phases.end()) {
                e->markUsed();
                plain += entryText(*e);
                continue;
            }
            std::string* body = nullptr;
            for (auto& [ph, b] : sides)
                if (ph == side) body = &b;
            if (!body) {
                sides.emplace_back(side, "");
                body = &sides.back().second;
            }
            e->markUsed();
            if (!e->isDict()) refuse("foundationDialect", ht + ": " + key + " must be a dictionary");
            *body += key.substr(0, at) + "\n{\n" + e->dict().toString() + "}\n";
        }
        if (h.findEntry("blending")) plain += entryText(*h.findEntry("blending"));
        const Dictionary hp = parseDictionary(plain, ht, po);
        text += "heatTransfer\n" + table(hp, ht, false);
        for (const auto& [ph, b] : sides) {
            const Dictionary hs = parseDictionary(b, ht, po);
            text += "heatTransfer." + ph + "\n" + table(hs, ht + " (" + ph + " side)", false);
        }
        modelBlending("heatTransfer", h, ht);
    } else {
        text += "heatTransfer ();\n";
    }
    if (!aspect.empty()) {
        text += "aspectRatio\n(\n";
        for (const auto& [p, t] : aspect) text += p + "\n{\n" + t + "}\n";
        text += ");\n";
    }
    text += "phaseTransfer ();\n";
    text += blending + "}\n";
    return parseDictionary(text, file, po);
}

}  // namespace vela::io
