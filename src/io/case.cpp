// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/case.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>

#include "foundation_fv_models.hpp"
#include "vela/core/case_local.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/mapped.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/create_zones.hpp"

namespace fs = std::filesystem;

namespace vela::io {

// How unread keywords of each case file are reported (vela/io/notices.hpp).
// Entries that tutorials commonly carry for fields or algorithms a run does
// not use are "quiet" (listed only with -notices all).
namespace {
using L = UnreadLevel;
const std::vector<UnreadRule> controlDictRules = {
    {"DebugSwitches", L::silent},
    {"DebugSwitches/**", L::silent},
    {"InfoSwitches", L::silent},
    {"InfoSwitches/**", L::silent},
    {"OptimisationSwitches", L::silent},
    {"OptimisationSwitches/**", L::silent},
    {"graphFormat", L::silent},
    // ESI profiling (timings and memory/cpu reports only).
    {"profiling", L::silent},
    {"profiling/**", L::silent},
    {"cacheTemporaryObjects", L::silent},
    // Entries tutorials carry that OpenFOAM (v1912 and v2412) never reads:
    // scalarTransport's old `write` switch and `enabled` in fvOptions
    // (fv::option reads `active`).
    {"functions/*/write", L::quiet},
    // fixedLocations is read by probes only; sets tutorials carry it too.
    {"functions/*/fixedLocations", L::quiet},
    {"functions/*/fvOptions/*/enabled", L::quiet},
    // fieldAverage's OpenFOAM 2.x switches (v1912 reads restartOnRestart /
    // restartOnOutput; injectorPipe still carries the old names).
    {"functions/*/resetOnStartUp", L::quiet},
    {"functions/*/resetOnOutput", L::quiet},
    // OpenFOAM 13 VoF reads it only to adjust the time step.
    {"maxAlphaCo", L::quiet},
};
const std::vector<UnreadRule> fvSchemesRules = {
    {"*Schemes", L::quiet},
    {"*Schemes/*", L::quiet},
    {"wallDist", L::quiet},
    // OpenFOAM 13 patch distance settings (waves tutorials).
    {"patchDist", L::quiet},
    {"fluxRequired", L::silent},
    {"fluxRequired/**", L::silent},
};
const std::vector<UnreadRule> fvSolutionRules = {
    {"solvers/*", L::quiet},
    {"relaxationFactors", L::quiet},
    {"relaxationFactors/**", L::quiet},
    // Variants kept for $-merging (rhoSimpleFoam injectorPipe:
    // relaxationFactors-SIMPLE / -PIMPLE).
    {"relaxationFactors-*", L::quiet},
    {"relaxationFactors-*/**", L::quiet},
    {"SIMPLE", L::quiet},
    {"PIMPLE", L::quiet},
    {"PISO", L::quiet},
    // potentialFoam's settings, kept in cases run by other solvers.
    {"potentialFlow", L::quiet},
    // chtMultiRegionSimpleFoam reads neither in a region's SIMPLE.
    {"SIMPLE/nCorrectors", L::quiet},
    {"SIMPLE/residualControl", L::quiet},
    {"SIMPLE/residualControl/*", L::quiet},
    // Read only when the pressure needs a reference level (no fixed-value
    // pressure patch), in OpenFOAM too.
    {"*/pRefCell", L::quiet},
    {"*/pRefPoint", L::quiet},
    {"*/pRefValue", L::quiet},
    {"cache", L::silent},
    {"cache/**", L::silent},
    // Alpha controls left in PIMPLE (OpenFOAM 2.x layout, kept by v2412
    // wave tutorials): OpenFOAM reads them from solvers/<alpha> only.
    {"PIMPLE/nAlphaCorr", L::quiet},
    {"PIMPLE/nAlphaSubCycles", L::quiet},
    {"PIMPLE/cAlpha", L::quiet},
    // Only the compressible solvers read it; v1912's incompressible ones
    // ignore it (pimpleFoam vortexShed keeps "transonic no").
    {"PIMPLE/transonic", L::quiet},
    // Region PIMPLE controls that the multi-region solvers do not read
    // (v2412 and OpenFOAM 13 read nOuterCorrectors from the top-level
    // fvSolution, solids no nCorrectors), kept by the tutorials; and a
    // frozen-flow region's flow controls.
    {"PIMPLE/nOuterCorrectors", L::quiet},
    {"PIMPLE/nCorrectors", L::quiet},
    {"PIMPLE/momentumPredictor", L::quiet},
    {"PIMPLE/nNonOrthogonalCorrectors", L::quiet},
};
const std::vector<UnreadRule> transportRules = {
    {"*Coeffs", L::quiet},
    {"*Coeffs/**", L::quiet},
    {"rho", L::quiet},
    {"rhoInf", L::quiet},
};
const std::vector<UnreadRule> turbulenceRules = {
    {"RAS", L::quiet},     {"LES", L::quiet},        {"LES/**", L::quiet},
    {"laminar", L::quiet}, {"laminar/**", L::quiet}, {"*/*Coeffs", L::quiet},
};
const std::vector<UnreadRule> fieldRules = {
    // Patterns from #includeEtc "caseDicts/setConstraintTypes" and entries
    // for patches the mesh does not have.
    {"boundaryField/*", L::quiet},
    // OpenFOAM writes "value" for every condition, needed or not.
    {"boundaryField/*/value", L::silent},
    {"boundaryField/*/phi", L::silent},
    {"boundaryField/*/rho", L::silent},
    // State OpenFOAM writes for mixed-type conditions whose coefficients it
    // recomputes on the first update (coupled and external wall
    // temperatures), and the v2412 coupled-temperature log settings.
    {"boundaryField/*/refValue", L::silent},
    {"boundaryField/*/refGradient", L::silent},
    {"boundaryField/*/valueFraction", L::silent},
    {"boundaryField/*/writeToFile", L::silent},
    {"boundaryField/*/writePrecision", L::silent},
    {"boundaryField/*/useUserTime", L::silent},
    {"boundaryField/*/updateHeader", L::silent},
    {"boundaryField/*/logInterval", L::silent},
    // Field names OpenFOAM writes for coupled temperatures (v1912/v2412
    // temperatureCoupledBase), used only by kappaMethods that need them.
    {"boundaryField/*/alphaAni", L::silent},
    {"boundaryField/*/alpha", L::silent},
    // fixedFluxPressure does not read p0 (tutorials keep it).
    {"boundaryField/*/p0", L::quiet},
    // prghTotalPressure reads p0, not p (the Euler CHT tutorials keep both).
    {"boundaryField/*/p", L::quiet},
    // Phase temperatures of VoF regions: OpenFOAM 13 builds their
    // conditions but takes the values from T.
    {"boundaryField/*/inletValue", L::quiet},
};
}  // namespace

// ---- controlDict -----------------------------------------------------------------

WriteOptions ControlDict::writeOptions() const {
    WriteOptions o;
    o.binary = writeFormat == "binary";
    o.precision = writePrecision;
    o.compress = writeCompression;
    // OpenFOAM Time::readDict (v2006 on): compression is disabled (with a
    // warning) for binary output.
    if (o.binary && !foundationDialect() && esiSince(2006)) o.compress = false;
    return o;
}

namespace {
std::string& functionsOverride();
std::string& functionsDictFile();
}  // namespace

namespace {
std::string& startTimeOverride();
// OpenFOAM Time::setControls: when no time directory has the start time's
// name at timePrecision (a restart from a time written with more digits,
// such as 1.361537399996853 at precision 12), the precision is raised to
// one that names an existing directory, so the run's later times are named
// with as many digits. The precisions are tried from maxPrecision
// (3 - log10(SMALL) = 18) down; ESI's loop stops once a lower precision
// gives the same name and so keeps the highest matching one, OpenFOAM 13's
// tries them all and keeps the lowest.
// (The v1912 binaries keep timePrecision and then fail to read the fields,
// so v1912 cases keep it too.)
void raiseStartTimePrecision(ControlDict& c, const std::string& caseDir) {
    if (!foundationDialect() && !v2412Dialect()) return;
    if (!startTimeOverride().empty()) return;
    const std::vector<TimeDir> times = listTimes(caseDir);
    if (times.empty()) return;
    double t = 0;
    if (c.startFrom == "startTime")
        t = c.startTime;
    else if (c.startFrom == "firstTime")
        t = times.front().value;
    else if (c.startFrom == "latestTime")
        t = times.back().value;
    else
        return;
    const auto exists = [&](const std::string& name) {
        for (const TimeDir& d : times)
            if (d.name == name) return true;
        return false;
    };
    std::string previous = timeName(t, c);
    if (exists(previous)) return;
    constexpr int maxPrecision = 18;
    const bool foundation = foundationDialect();
    int required = -1;
    for (int p = maxPrecision; p > c.timePrecision; --p) {
        std::string name = timeName(t, c.timeFormat, p);
        if (!foundation && name == previous) break;
        if (exists(name)) required = p;
        previous = std::move(name);
    }
    if (required > 0) c.timePrecision = required;
}
}  // namespace

ControlDict readControlDict(const std::string& caseDir) {
    ParseOptions po;
    po.caseDir = caseDir;
    ControlDict c;
    c.file = (fs::path(caseDir) / "system" / "controlDict").string();
    c.dict = readDictionary(c.file, po);
    if (!functionsDictFile().empty() || !functionsOverride().empty()) {
        // As OpenFOAM's postProcess: -dict replaces controlDict's functions
        // with the file's, -func/-funcs add theirs.
        Dictionary f;
        if (!functionsDictFile().empty()) {
            fs::path path(functionsDictFile());
            if (path.is_relative()) path = fs::path(caseDir) / path;
            Dictionary d = readDictionary(path.string(), po);
            if (const Dictionary* fd = d.findDict("functions")) f = *fd;
            f.setSourceName(functionsDictFile());
        }
        if (!functionsOverride().empty()) {
            Dictionary o = parseDictionary(functionsOverride(), "-func", po);
            if (functionsDictFile().empty())
                f = std::move(o);
            else
                f.merge(o, Dictionary::MergeMode::Overwrite);
            if (functionsDictFile().empty()) f.setSourceName("-func");
        }
        c.dict.set("functions", std::move(f), Dictionary::MergeMode::Overwrite);
    } else if (const std::string ff = (fs::path(caseDir) / "system" / "functions").string();
               (!c.dict.findEntry("functions") || foundationDialect()) && fileExists(ff)) {
        // OpenFOAM Foundation: function objects in system/functions; OpenFOAM
        // 13 ignores controlDict's functions when that file exists.
        {
            // Only OpenFOAM Foundation reads system/functions: its
            // #includeFunc calls are Foundation ones (dictionary arguments
            // such as cellZone={...} included), whatever the dialect flag says
            // this early.
            ParseOptions fpo = po;
            fpo.foundation = true;
            Dictionary f = readDictionary(ff, fpo);
            f.setSourceName(ff);
            c.dict.set("functions", std::move(f), Dictionary::MergeMode::Overwrite);
        }
    }
    const Dictionary& d = c.dict;
    d.readIfPresent("application", c.application);
    const bool hasStartFrom = d.readIfPresent("startFrom", c.startFrom);
    // OpenFOAM reads startTime only for "startFrom startTime" (and the
    // default startFrom is latestTime there). Some OpenFOAM 14 tutorials
    // (multiRegion/CHT/vacuumFurnace) write "startTime latestTime;" with no
    // startFrom: run them from the latest time, as OpenFOAM does.
    if (const Entry* st = d.findEntry("startTime");
        st && !st->isDict() && st->stream().size() == 1 && st->stream()[0].isWord()) {
        st->markUsed();
        if (!hasStartFrom) c.startFrom = "latestTime";
    } else {
        d.readIfPresent("startTime", c.startTime);
    }
    d.readIfPresent("stopAt", c.stopAt);
    d.readIfPresent("endTime", c.endTime);
    d.readIfPresent("deltaT", c.deltaT);
    d.readIfPresent("writeControl", c.writeControl);
    d.readIfPresent("writeInterval", c.writeInterval);
    d.readIfPresent("purgeWrite", c.purgeWrite);
    d.readIfPresent("writeFormat", c.writeFormat);
    d.readIfPresent("writePrecision", c.writePrecision);
    if (d.found("writeCompression")) {
        // "on"/"off" or the older "compressed"/"uncompressed"
        const TokenList& t = d.lookupStream("writeCompression");
        // (v2006 on knows only switches: the others are off, with a warning.)
        if (t.size() == 1 && t[0].isWord("compressed"))
            c.writeCompression = foundationDialect() || !esiSince(2006);
        else if (t.size() == 1 && t[0].isWord("uncompressed"))
            c.writeCompression = false;
        else
            c.writeCompression = d.get<bool>("writeCompression");
    }
    d.readIfPresent("timeFormat", c.timeFormat);
    d.readIfPresent("timePrecision", c.timePrecision);
    c.dictTimePrecision = c.timePrecision;
    d.readIfPresent("runTimeModifiable", c.runTimeModifiable);
    d.readIfPresent("adjustTimeStep", c.adjustTimeStep);
    d.readIfPresent("maxCo", c.maxCo);
    d.readIfPresent("maxDeltaT", c.maxDeltaT);
    notices().watch(c.dict, c.dict.sourceName(), controlDictRules);
    {
        static const std::vector<std::string> controls = {
            "timeStep", "runTime", "adjustableRunTime", "adjustable", "clockTime", "cpuTime", "none"};
        if (std::find(controls.begin(), controls.end(), c.writeControl) == controls.end()) {
            const std::string near = closestNames(c.writeControl, controls, 1);
            throw ParseError(caseDir + "/system/controlDict: unknown writeControl '" + c.writeControl + "'" +
                             (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                             "; it is timeStep, runTime, adjustableRunTime, clockTime, cpuTime or none");
        }
    }
    // OpenFOAM stops on this too: a time step count below 1 never writes.
    if (c.writeControl == "timeStep" && static_cast<long long>(c.writeInterval) < 1)
        throw ParseError(
            caseDir + "/system/controlDict: writeInterval " + d.lookupStream("writeInterval").front().toString() +
            " with writeControl timeStep: the interval is a number of time steps, so it must be 1 or more");
    if (c.writeFormat != "ascii" && c.writeFormat != "binary")
        throw ParseError(caseDir + "/system/controlDict: unknown writeFormat '" + c.writeFormat + "'");
    raiseStartTimePrecision(c, caseDir);
    return c;
}

std::string timeName(double t, const std::string& timeFormat, int timePrecision) {
    std::ostringstream os;
    if (timeFormat == "fixed")
        os.setf(std::ios::fixed, std::ios::floatfield);
    else if (timeFormat == "scientific")
        os.setf(std::ios::scientific, std::ios::floatfield);
    os.precision(timePrecision);
    // Avoid "-0" for times that round to zero.
    if (std::abs(t) < 1e-300) t = 0;
    os << t;
    return os.str();
}

std::string timeName(double t, const ControlDict& c) { return timeName(t, c.timeFormat, c.timePrecision); }

std::vector<TimeDir> listTimes(const std::string& caseDir) {
    std::vector<TimeDir> times;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(caseDir, ec)) {
        if (!e.is_directory(ec)) continue;
        const std::string name = e.path().filename().string();
        if (name.empty()) continue;
        double v = 0;
        const char* b = name.data();
        const char* end = name.data() + name.size();
        if (*b == '+') ++b;
        auto r = std::from_chars(b, end, v);
        if (r.ec == std::errc() && r.ptr == end) times.push_back({v, name});
    }
    std::sort(times.begin(), times.end(), [](const TimeDir& a, const TimeDir& b) { return a.value < b.value; });
    return times;
}

namespace {
struct BeginTime {
    double value = 0;
    bool set = false;
};
BeginTime& beginTimeState() {
    static thread_local BeginTime b;
    return b;
}
}  // namespace

void setFoundationBeginTime(double t) { beginTimeState() = {t, true}; }
void clearFoundationBeginTime() { beginTimeState() = {}; }
bool foundationBeginTime(double& t) {
    if (!beginTimeState().set) return false;
    t = beginTimeState().value;
    return true;
}

namespace {
std::string& startTimeOverride() {
    static thread_local std::string name;
    return name;
}
}  // namespace

void setStartTimeOverride(const std::string& name) { startTimeOverride() = name; }

namespace {
CaseLocal<bool> foundationFlagValue(false);  // per case (vela ensemble)
bool& foundationFlag() { return foundationFlagValue.get(); }
}  // namespace

void setFoundationDialect(bool on) {
    foundationFlag() = on;
    // OpenFOAM 13 computes face centres its own way (round-off).
    setFoundationGeometry(on);
    // ... and reads numbers with strtod (v1912: strtold).
    setStrtodScalars(on);
}
bool foundationDialect() { return foundationFlag(); }
bool foundationCnV1912() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_FOUNDATION_CN_V1912");
        return e && std::string(e) == "1";
    }();
    return on;
}
namespace {
CaseLocal<bool> foundationLegacyFlagValue(false);  // per case (vela ensemble)
bool& foundationLegacyFlag() { return foundationLegacyFlagValue.get(); }
}  // namespace
void setFoundationLegacy(bool on) {
    foundationLegacyFlag() = on;
    setFoundationGeometry(on);
    setStrtodScalars(on);
}
bool foundationLegacy() { return foundationLegacyFlag(); }

namespace {
CaseLocal<int> foundationVersionValueStore(0);  // per case (vela ensemble)
int& foundationVersionValue() { return foundationVersionValueStore.get(); }
}  // namespace
void setFoundationVersion(int v) { foundationVersionValue() = v; }
int foundationVersion() { return foundationVersionValue(); }
namespace {
CaseLocal<bool> keepOf14PatchFormsStore(false);  // per case (vela ensemble)
}  // namespace
void setKeepOf14PatchForms(bool on) { keepOf14PatchFormsStore.get() = on; }
bool keepOf14PatchForms() { return keepOf14PatchFormsStore.get(); }

namespace {
CaseLocal<bool> steadyCorrectorsFlagValue(false);  // per case (vela ensemble)
bool& steadyCorrectorsFlag() { return steadyCorrectorsFlagValue.get(); }
}  // namespace
void setFoundationSteadyCorrectors(bool on) { steadyCorrectorsFlag() = on; }
bool foundationSteadyCorrectors() { return steadyCorrectorsFlag() && foundationCompressibleForms(); }
namespace {
CaseLocal<bool> isothermalFlagValue(false);  // per case (vela ensemble)
bool& isothermalFlag() { return isothermalFlagValue.get(); }
}  // namespace
void setFoundationIsothermal(bool on) { isothermalFlag() = on; }
bool foundationIsothermal() { return isothermalFlag() && foundationDialect(); }
namespace {
CaseLocal<int> esiVersionFlagValue(0);  // per case (vela ensemble)
int& esiVersionFlag() { return esiVersionFlagValue.get(); }
}  // namespace
void setEsiVersion(int version) { esiVersionFlag() = version; }

namespace {
CaseLocal<bool> combinedWallFlagValue(true);  // per case (vela ensemble)
bool& combinedWallFlag() { return combinedWallFlagValue.get(); }
}  // namespace
void readOptimisationSwitches(const std::string& caseDir) {
    // controlDict OptimisationSwitches override etc/controlDict's
    // (useCombinedWallPatch 1 there).
    combinedWallFlag() = true;
    const std::string file = caseDir + "/system/controlDict";
    if (!fileExists(file)) return;
    try {
        ParseOptions po;
        po.caseDir = caseDir;
        const Dictionary d = readDictionary(file, po);
        if (const Dictionary* os = d.findDict("OptimisationSwitches"))
            if (os->found("useCombinedWallPatch")) combinedWallFlag() = os->get<label>("useCombinedWallPatch") != 0;
    } catch (const std::exception&) {
        // An unreadable controlDict is reported where the case is read.
    }
}
bool useCombinedWallPatch() { return combinedWallFlag(); }
int esiVersion() { return esiVersionFlag(); }

bool isFoundationCase(const std::string& caseDir) {
    std::string text;
    try {
        text = readFileContents(caseDir + "/system/controlDict");
    } catch (const std::exception&) {
        return false;
    }
    // The Foundation's banner, or its application layout: foamRun or
    // foamMultiRun with a `solver` (module) or `regionSolvers` entry.
    if (text.find("https://openfoam.org") != std::string::npos) return true;
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        // Only top-level entries: a nested `solver` (an ODE solver inside a
        // function object, say) says nothing about the dialect.
        if (line.empty() || line[0] == ' ' || line[0] == '\t') continue;
        std::istringstream ls(line);
        std::string key, value;
        ls >> key >> value;
        if (!value.empty() && value.back() == ';') value.pop_back();
        if (key == "application" && (value == "foamRun" || value == "foamMultiRun")) return true;
        if (key == "solver" && !value.empty()) return true;
        // foamMultiRun's region modules (no older version reads this).
        if (key == "regionSolvers") return true;
    }
    return false;
}
int esiBannerVersion(const std::string& caseDir) {
    std::string text;
    try {
        text = readFileContents(caseDir + "/system/controlDict");
    } catch (const std::exception&) {
        return 0;
    }
    // Only the banner comment before FoamFile.
    const std::size_t end = text.find("FoamFile");
    const std::size_t v = text.find("Version:");
    if (v == std::string::npos || (end != std::string::npos && v > end)) return 0;
    std::size_t i = v + 8;
    while (i < text.size() && text[i] == ' ') ++i;
    // "v2412" in the tutorials, "2412" in files that v2412's own utilities
    // (foamDictionary, ...) rewrote.
    if (i < text.size() && text[i] == 'v') ++i;
    int n = 0, digits = 0;
    for (; i < text.size() && std::isdigit(static_cast<unsigned char>(text[i])) && digits < 6; ++i, ++digits)
        n = 10 * n + (text[i] - '0');
    return digits == 4 ? n : 0;
}
std::string combustionPropertiesFile(const std::string& constantDir, const std::string& suffix) {
    const std::string old = constantDir + "/combustionProperties" + suffix;
    const std::string renamed = constantDir + "/reactionProperties" + suffix;
    if (foundationFlag() && foundation14Case()) {
        // OpenFOAM 14 does not read OpenFOAM 13's file ("Reaction model not
        // active: reactionProperties not found").
        if (fileExists(renamed)) return renamed;
        if (fileExists(old))
            notices().ignored(old, "combustionModel",
                              "OpenFOAM 14 reads the reaction model from reactionProperties" + suffix +
                                  " (reactionModel), which this case does not have: no reactions, as in OpenFOAM 14. "
                                  "Rename the file and its combustionModel entry to switch them on");
        return std::string();
    }
    if (fileExists(old)) return old;
    if (foundationFlag() && fileExists(renamed)) return renamed;
    return std::string();
}

std::string combustionModelName(const Dictionary& d, const std::string& fallback) {
    if (d.found("combustionModel")) return d.get<std::string>("combustionModel");
    if (foundationFlag() && d.found("reactionModel")) return d.get<std::string>("reactionModel");
    return fallback;
}

int foundationBannerVersion(const std::string& caseDir) {
    std::string text;
    try {
        text = readFileContents(caseDir + "/system/controlDict");
    } catch (const std::exception&) {
        return 0;
    }
    // Only the banner comment before FoamFile, and only the Foundation's.
    const std::size_t end = text.find("FoamFile");
    const std::size_t site = text.find("openfoam.org");
    const std::size_t v = text.find("Version:");
    if (site == std::string::npos || v == std::string::npos || (end != std::string::npos && (v > end || site > end)))
        return 0;
    std::size_t i = v + 8;
    while (i < text.size() && text[i] == ' ') ++i;
    int n = 0, digits = 0;
    for (; i < text.size() && std::isdigit(static_cast<unsigned char>(text[i])) && digits < 3; ++i, ++digits)
        n = 10 * n + (text[i] - '0');
    // "dev" and other non-numbers: 0.
    return digits >= 1 && digits <= 2 ? n : 0;
}
bool foundation14Case() {
    thread_local std::string dir;
    thread_local bool known = false, of14 = false;
    const std::string& now = notices().caseDir();
    if (!known || now != dir) {
        dir = now;
        of14 = foundationBannerVersion(now) >= 14;
        known = true;
    }
    return of14;
}

const Dictionary& modelTypeDict(const Dictionary& d, const std::string& type) {
    if (foundation14Case()) {
        const Entry* e = d.findEntry(type, false, false);
        if (!e) e = d.findEntry(type + "Coeffs", false, false);
        return e && e->isDict() ? e->dict() : d;
    }
    const Dictionary* c = d.findDict(type + "Coeffs");
    return c ? *c : d;
}
namespace {
CaseLocal<bool> v2412FlagValue(false);  // per case (vela ensemble)
bool& v2412Flag() { return v2412FlagValue.get(); }
}  // namespace
void setV2412Dialect(bool on) { v2412Flag() = on; }
namespace {
CaseLocal<bool> finalOnLastOuterValue(false);  // per case (vela ensemble)
}  // namespace
void setFinalOnLastPimpleIterOnly(bool on) { finalOnLastOuterValue.get() = on; }
bool finalOnLastPimpleIterOnly() { return finalOnLastOuterValue.get() && v2412Dialect(); }
bool v2412Dialect() { return v2412Flag() || (!foundationFlag() && esiVersionFlag() >= 2412); }
bool esiSince(int release) {
    if (foundationFlag()) return false;
    const int v = esiVersionFlag();
    if (v >= 2306) return v >= release;
    return v >= release || (v2412Flag() && release <= 2412);
}
namespace {
CaseLocal<bool> libraryOnlyFlagValue(false);  // per case (vela ensemble)
bool& libraryOnlyFlag() { return libraryOnlyFlagValue.get(); }
}  // namespace
void setFoundationLibraryOnly(bool on) { libraryOnlyFlag() = on; }
bool foundationLibraryOnly() { return libraryOnlyFlag(); }
int bannerVersion(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    for (int n = 0; n < 20 && std::getline(in, line); ++n) {
        const auto k = line.find("Version:");
        if (k == std::string::npos) continue;
        std::size_t i = k + 8;
        while (i < line.size() && line[i] == ' ') ++i;
        if (i + 5 > line.size() || line[i] != 'v') return 0;
        int v = 0;
        for (std::size_t j = i + 1; j < i + 5; ++j) {
            if (!std::isdigit(static_cast<unsigned char>(line[j]))) return 0;
            v = 10 * v + (line[j] - '0');
        }
        return v;
    }
    return 0;
}
bool foundationCompressibleForms() {
    static const bool v1912 = std::getenv("VELA_V1912_FORMS") != nullptr;
    return foundationFlag() && !v1912 && !libraryOnlyFlag();
}

bool foundationLibraryForms() {
    static const bool v1912 = std::getenv("VELA_V1912_FORMS") != nullptr;
    return (foundationFlag() || foundationLegacyFlag()) && !v1912;
}

namespace {
// cellZone all | cellZone <name> | cellSet <name> | points (...) -> selectionMode.
std::string foundationSelection(const Dictionary& d) {
    std::string out;
    if (d.found("selectionMode")) {
        // With the keyword the mode names (cellZone, cellSet, points), which
        // the copy of the other entries skips.
        out = "selectionMode " + toString(d.lookupStream("selectionMode")) + ";\n";
        for (const char* k : {"cellZone", "cellSet", "points"})
            if (d.found(k)) out += std::string(k) + " " + toString(d.lookupStream(k)) + ";\n";
        return out;
    }
    if (const Entry* ze = d.findEntry("cellZone"); ze && ze->isDict()) {
        // A zone generator (Foundation v12+).
        std::string why;
        if (!foundationZoneSelection(ze->dict(), out, why)) refuse("fvModels", ze->dict().path() + ": " + why);
        return out;
    }
    if (d.found("cellZone")) {
        const std::string z = d.get<std::string>("cellZone");
        return z == "all" ? "selectionMode all;\n" : "selectionMode cellZone;\ncellZone " + z + ";\n";
    }
    if (d.found("cellSet")) return "selectionMode cellSet;\ncellSet " + d.get<std::string>("cellSet") + ";\n";
    if (d.found("points")) return "selectionMode points;\npoints " + toString(d.lookupStream("points")) + ";\n";
    return "selectionMode all;\n";
}
// The entries of `d` except the selection and type ones, as text.
std::string foundationCopy(const Dictionary& d, std::initializer_list<const char*> skip) {
    std::string out;
    for (const Entry* e : d.entries()) {
        bool s = false;
        for (const char* k : skip) s = s || e->keyword() == k;
        if (s) {
            e->markUsed();
            continue;
        }
        e->markUsed();
        out += e->isDict() ? e->keyword() + "\n{\n" + e->dict().toString() + "}\n"
                           : e->keyword() + " " + toString(e->stream()) + ";\n";
    }
    return out;
}
}  // namespace

namespace {
// controlDict's cacheTemporaryObjects names: OpenFOAM keeps those
// temporaries (an fvModel's <model><field>Su) for function objects.
bool cachedTemporaryObject(const std::string& caseDir, const std::string& name) {
    fs::path p = fs::path(caseDir) / "system" / "controlDict";
    // (OpenFOAM 13 reads controlDict.orig when there is no controlDict)
    if (!fs::exists(p)) p += ".orig";
    if (!fs::exists(p)) return false;
    ParseOptions po;
    const Dictionary d = readDictionary(p.string(), po);
    const Entry* e = d.findEntry("cacheTemporaryObjects");
    if (!e || !e->isStream()) return false;
    for (const Token& t : e->stream())
        if (t.isStringOrWord() && t.text == name) return true;
    return false;
}

// True when the field file 0/<region>/<name> (or its .orig) is a
// volVectorField.
bool foundationVectorField(const std::string& caseDir, const std::string& region, const std::string& name) {
    fs::path dir = fs::path(caseDir) / "0";
    if (!region.empty()) dir /= region;
    for (const std::string& f : {name, name + ".orig"}) {
        std::ifstream in(dir / f);
        if (!in) continue;
        std::string head(4096, '\0');
        in.read(head.data(), static_cast<std::streamsize>(head.size()));
        head.resize(static_cast<std::size_t>(in.gcount()));
        return head.find("volVectorField") != std::string::npos;
    }
    return false;
}

// The solver of a foamMultiRun region (system/controlDict regionSolvers).
std::string regionSolverOf(const std::string& caseDir, const std::string& region, const ParseOptions& po) {
    const fs::path cd = fs::path(caseDir) / "system" / "controlDict";
    if (!fs::exists(cd)) return {};
    const Dictionary d = readDictionary(cd.string(), po);
    const Dictionary* rs = d.findDict("regionSolvers");
    return rs ? rs->getOrDefault<std::string>(region, "") : std::string{};
}
}  // namespace

FoundationOptions foundationFvOptions(const std::string& caseDir, const std::string& region) {
    FoundationOptions r;
    ParseOptions po;
    po.caseDir = caseDir;
    const std::initializer_list<const char*> sel = {"type", "libs", "selectionMode", "cellZone", "cellSet", "points"};
    bool zeroDimModel = false, zeroDimConstraint = false;
    for (const char* f : {"fvModels", "fvConstraints"}) {
        for (const char* top : {"constant", "system"}) {
            fs::path p = fs::path(caseDir) / top;
            if (!region.empty()) p /= region;
            p /= f;
            if (!fs::exists(p)) continue;
            // OpenFOAM 13/14 read fvModels from constant/ and fvConstraints
            // from system/ only (fvOptions is their fallback): a file in the
            // other directory is never read.
            if (std::string(f) == "fvModels" ? std::string(top) == "system" : std::string(top) == "constant") {
                io::notices().ignored(std::string(top) + (region.empty() ? "" : "/" + region) + "/" + f, f,
                                      std::string("OpenFOAM reads ") + f + " from " +
                                          (std::string(f) == "fvModels" ? "constant/" : "system/") + " only");
                continue;
            }
            r.source += (r.source.empty() ? "" : ", ") + std::string(top) + "/" + f;
            const Dictionary d = readDictionary(p.string(), po);
            for (const Entry* e : d.entries()) {
                if (!e->isDict() || e->keyword() == "FoamFile") continue;
                // The model's coefficients may sit in <type>Coeffs (OpenFOAM
                // 13) or `<type> { }` (OpenFOAM 14): translate them as if
                // written in the model's own dictionary.
                Dictionary flat(e->dict());
                {
                    const std::string t0 = flat.getOrDefault<std::string>("type", "");
                    const Dictionary& sub = modelTypeDict(e->dict(), t0);
                    // A sub-dictionary with its own `type` (the porosity
                    // model of porosityForce) is the translator's to read.
                    if (!t0.empty() && &sub != &e->dict() && !sub.found("type")) {
                        const Dictionary coeffs(sub);
                        flat.remove(e->dict().findDict(t0) == &sub ? t0 : t0 + "Coeffs");
                        flat.merge(coeffs, Dictionary::MergeMode::Overwrite);
                    }
                }
                const Dictionary& o = flat;
                // OpenFOAM 13/14 still select some models by their earlier
                // names (addBackwardCompatibleToRunTimeSelectionTable).
                static const std::map<std::string, std::string> earlierNames = {
                    {"actuationDiskSource", "actuationDisk"},
                    {"radialActuationDiskSource", "radialActuationDisk"},
                    {"explicitPorositySource", "porosityForce"},
                    {"interRegionExplicitPorositySource", "interRegionPorosityForce"},
                    {"effectivenessHeatExchangerSource", "effectivenessHeatExchanger"},
                    {"sixDoFAccelerationSource", "sixDoFAcceleration"},
                    {"accelerationSource", "acceleration"},
                    {"solidificationMeltingSource", "solidificationMelting"},
                    {"solidEquilibriumEnergySource", "solidThermalEquilibrium"},
                    {"rotorDiskSource", "rotorDisk"},
                    {"fixedTemperatureConstraint", "fixedTemperature"},
                    {"fixedValueConstraint", "fixedValue"}};
                const std::string type = [&] {
                    const std::string t = o.getOrDefault<std::string>("type", "");
                    const auto it = earlierNames.find(t);
                    return it == earlierNames.end() ? t : it->second;
                }();
                const std::string& n = e->keyword();
                if (type == "semiImplicitSource" && o.findDict("sources")) {
                    for (const Entry* fe : o.subDict("sources").entries()) {
                        if (!fe->isDict()) continue;
                        const Entry* ex = fe->dict().findEntry("explicit");
                        bool vec = ex && ex->isStream() && !ex->stream().empty() && ex->stream()[0].isPunct('(');
                        // A Function1 dictionary (OpenFOAM 13) does not show
                        // its rank: take it from the field file's class.
                        if (ex && ex->isDict()) vec = foundationVectorField(caseDir, region, fe->keyword());
                        r.text += n + "_" + fe->keyword() + "\n{\ntype " + (vec ? "vector" : "scalar") +
                                  "SemiImplicitSource;\n" + foundationSelection(o) +
                                  foundationCopy(o, {"type", "libs", "selectionMode", "cellZone", "cellSet", "points",
                                                     "sources"}) +
                                  (foundationDialect() ? "foundationSuSp true;\n" : "") +
                                  (foundationDialect() && cachedTemporaryObject(caseDir, n + fe->keyword() + "Su")
                                       ? "foundationSuName " + n + fe->keyword() + "Su;\n"
                                       : "") +
                                  "sources\n{\n" + fe->keyword() + "\n{\n" + fe->dict().toString() + "}\n}\n}\n";
                    }
                } else if (type == "meanVelocityForce" || type == "limitTemperature") {
                    r.text +=
                        n + "\n{\ntype " + type + ";\n" + foundationSelection(o) + foundationCopy(o, sel) +
                        (type == "meanVelocityForce" && !o.found("U") && !o.found("fields") ? "fields (U);\n" : "") +
                        "}\n";
                } else if (type == "limitMag" && o.getOrDefault<std::string>("field", "") == "U") {
                    r.text += n + "\n{\ntype limitVelocity;\n" + foundationSelection(o) +
                              foundationCopy(o, {"type", "libs", "select", "selectionMode", "cellZone", "cellSet",
                                                 "points", "field"}) +
                              "U U;\n}\n";
                } else if (type == "heatSource" && (o.found("q") != o.found("Q"))) {
                    // A heat source in the energy equation: q per volume or
                    // Q in total, on the region's energy field (h or e).
                    std::string energy = "h";
                    const fs::path pp = fs::path(caseDir) / "constant" / region / "physicalProperties";
                    if (fs::exists(pp)) {
                        const Dictionary pd = readDictionary(pp.string(), po);
                        if (const Dictionary* tt = pd.findDict("thermoType");
                            tt && tt->getOrDefault<std::string>("energy", "") == "sensibleInternalEnergy" &&
                            tt->getOrDefault<std::string>("type", "") != "heSolidThermo")
                            energy = "e";
                    }
                    const bool perVolume = o.found("q");
                    r.text += n + "\n{\ntype scalarSemiImplicitSource;\n" + foundationSelection(o) + "volumeMode " +
                              (perVolume ? "specific" : "absolute") + ";\nsources\n{\n" + energy + "\n{\nexplicit " +
                              toString(o.lookupStream(perVolume ? "q" : "Q")) + ";\nimplicit 0;\n}\n}\n}\n";
                } else if (type == "limitPressure") {
                    for (const auto& [from, to] : {std::pair<const char*, const char*>{"min", "pMin"},
                                                   {"max", "pMax"},
                                                   {"minFactor", "pMinFactor"},
                                                   {"maxFactor", "pMaxFactor"}})
                        if (o.found(from)) r.pressureControls.emplace_back(to, toString(o.lookupStream(from)));
                } else if (type == "bound") {
                    for (const char* k : {"type", "libs"})
                        if (o.found(k)) o.lookupStream(k);
                    r.bounds.emplace_back(o.get<std::string>("field"), o.get<double>("min"));
                } else if (type == "zeroDimensionalFixedPressure") {
                    // OpenFOAM 13: the fvModel (mass sources) and the
                    // fvConstraint (pressure, p, rho) act as one option.
                    for (const char* k : {"type", "libs"})
                        if (o.found(k)) o.lookupStream(k);
                    if (std::string(f) == "fvModels") {
                        zeroDimModel = true;
                    } else {
                        zeroDimConstraint = true;
                        r.text += n + "\n{\ntype foundationZeroDimensionalFixedPressure;\n" +
                                  foundationCopy(o, {"type", "libs"}) + "}\n";
                    }
                } else if (type == "VoFFilmTransfer" && !region.empty() &&
                           regionSolverOf(caseDir, region, po) == "compressibleVoF") {
                    // The VoF side of a film transfer (a foamMultiRun
                    // compressibleVoF region beside a film region).
                    r.vofFilmTransfer.emplace_back(n, p.string());
                } else if (type == "VoFClouds" && !region.empty() &&
                           regionSolverOf(caseDir, region, po) == "compressibleVoF") {
                    // Lagrangian clouds in a foamMultiRun compressibleVoF
                    // region (the region solver evolves them).
                    r.vofClouds.emplace_back(n, p.string());
                } else if (type == "compressible::VoFCavitation" || type == "VoFCavitation") {
                    r.vofCavitation.emplace_back(n, p.string());
                    r.vofCavitationTypes.push_back(type);
                } else if (type == "bXiIgnited" || type == "constantbXiIgnition" ||
                           type == "multiCycleConstantbXiIgnition") {
                    r.bXiIgnition.emplace_back(n, p.string());
                } else if (type == "solidElectricalConduction") {
                    // OpenFOAM 14: electric potential and Joule heating in a
                    // solid region (ChtMultiRegionSolver's region option).
                    r.text += n + "\n{\ntype foundationSolidElectricalConduction;\n" +
                              foundationCopy(o, {"type", "libs"}) + "}\n";
                } else if (type == "bXiKernelCorr") {
                    // OpenFOAM 14 XiFluid's ignition-kernel correction.
                    r.bXiKernelCorr.emplace_back(n, p.string());
                } else if (type == "viscousHeating" && o.found("phase")) {
                    // OpenFOAM 14: the viscous heating of one phase's energy
                    // (XiFluid's unburnt or burnt gas).
                    for (const char* k : {"type", "libs"})
                        if (o.found(k)) o.lookupStream(k);
                    r.phaseViscousHeating.emplace_back(n, o.get<std::string>("phase"));
                } else if (type == "phaseTurbulenceStabilisation") {
                    // OpenFOAM 13 multiphaseEuler: only its solver applies them.
                    for (const char* k : {"type", "libs"})
                        if (o.found(k)) o.lookupStream(k);
                    r.phaseTurbulenceStabilisation.emplace_back(o.get<std::string>("phase"),
                                                                o.get<double>("alphaInversion"));
                } else if (type == "parcelCloud" || type == "dynamicParcelCloud") {
                    // OpenFOAM 14's dynamicParcelCloud is OpenFOAM 13's
                    // parcelCloud (same equations without mass or number
                    // sources, which Cloud13 refuses).
                    for (const char* k : {"type", "libs", "executeControl", "writeControl"})
                        if (o.found(k)) o.lookupStream(k);
                    r.parcelClouds.push_back(n);
                } else if (type == "radiation" &&
                           fileExists((fs::path(caseDir) / "constant" / region / "radiationProperties").string())) {
                    // the applications run the radiation model of radiationProperties
                    r.radiation = true;
                } else if (!translateFoundationModel(n, type, o, caseDir, region, r, foundationSelection)) {
                    r.untranslated.push_back(n + " (" + type + ")");
                }
            }
        }
    }
    if (zeroDimModel != zeroDimConstraint)
        r.untranslated.push_back(std::string("zeroDimensionalFixedPressure (needs both its fvModel and its ") +
                                 "fvConstraint)");
    if (!r.text.empty()) r.text = "options\n{\n" + r.text + "}\n";
    return r;
}

namespace {
std::string& functionsOverride() {
    static thread_local std::string text;
    return text;
}
}  // namespace

void setFunctionsOverride(const std::string& entries) { functionsOverride() = entries; }

namespace {
std::string& functionsDictFile() {
    static thread_local std::string path;
    return path;
}
}  // namespace

void setFunctionsDictFile(const std::string& path) { functionsDictFile() = path; }

namespace {
std::shared_ptr<const CaseOverlay>& overlaySlot() {
    static thread_local std::shared_ptr<const CaseOverlay> o;
    return o;
}
}  // namespace

void setCaseOverlay(std::shared_ptr<const CaseOverlay> overlay) { overlaySlot() = std::move(overlay); }
const CaseOverlay* caseOverlay() { return overlaySlot().get(); }

namespace {
bool& requireStartTimeSlot() {
    static bool require = false;
    return require;
}
}  // namespace

void setRequireStartTime(bool require) { requireStartTimeSlot() = require; }

TimeDir startTimeDir(const std::string& caseDir, const ControlDict& c) {
    if (caseOverlay()) return caseOverlay()->time;
    const auto times = listTimes(caseDir);
    if (times.empty()) {
        // OpenFOAM starts at controlDict's startTime with no time directory
        // (cases whose motion or fields need nothing from it, e.g. a coded
        // motion solver in moveDynamicMesh).
        if (!startTimeOverride().empty()) throw ParseError(caseDir + ": no time directory " + startTimeOverride());
        return TimeDir{c.startTime, timeName(c.startTime, c)};
    }
    if (!startTimeOverride().empty()) {
        for (const auto& t : times)
            if (t.name == startTimeOverride()) return t;
        throw ParseError(caseDir + ": no time directory " + startTimeOverride());
    }
    if (c.startFrom == "firstTime") return times.front();
    if (c.startFrom == "latestTime") return times.back();
    if (c.startFrom != "startTime") {
        const std::string near = closestNames(c.startFrom, {"startTime", "firstTime", "latestTime"}, 1);
        throw ParseError(caseDir + "/system/controlDict: unknown startFrom '" + c.startFrom + "'" +
                         (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                         "; it is startTime, firstTime or latestTime");
    }
    // OpenFOAM's solvers read the fields of the start time itself and stop
    // when no directory has its name. VelaCFD starts from the closest
    // existing time instead, and says so.
    const TimeDir* best = &times.front();
    for (const auto& t : times)
        if (std::abs(t.value - c.startTime) < std::abs(best->value - c.startTime)) best = &t;
    if (std::abs(best->value - c.startTime) > 1e-12 * std::max(1.0, std::abs(c.startTime))) {
        if (requireStartTimeSlot())
            throw ParseError(caseDir + "/system/controlDict: startTime " + timeName(c.startTime, c) +
                             " has no time directory (the closest is " + best->name +
                             "); OpenFOAM stops here too, as it cannot find the start time's fields");
        notices().approximated(
            "system/controlDict", "startTime",
            "no time directory for startTime " + timeName(c.startTime, c) + ": using the closest time, " + best->name);
    }
    return *best;
}

// ---- fvSchemes / fvSolution ------------------------------------------------------------

const TokenList& schemeFor(const Dictionary& fvSchemes, const std::string& section, const std::string& term) {
    const Dictionary& s = fvSchemes.subDict(section);
    if (const Entry* e = s.findEntry(term); e && e->isStream()) return e->stream();
    // OpenFOAM Foundation: then the name without its group (phase) names,
    // div(alphaRhoPhi.air,U.air) -> div(alphaRhoPhi,U) (a '.' and the
    // letters and digits after it are dropped).
    if (foundationDialect() && term.find('.') != std::string::npos) {
        std::string f;
        bool group = false;
        for (const char c : term) {
            if (c == '.')
                group = true;
            else if (!group || !std::isalnum(static_cast<unsigned char>(c))) {
                group = false;
                f += c;
            }
        }
        if (const Entry* e = s.findEntry(f); e && e->isStream()) return e->stream();
    }
    if (const Entry* e = s.findEntry("default"); e && e->isStream()) {
        const TokenList& t = e->stream();
        if (!(t.size() == 1 && t[0].isWord("none"))) return t;
    }
    throw ParseError(fvSchemes.sourceName() + ": no " + section + " entry for '" + term + "' and no default");
}

namespace {

// OpenFOAM's solution::upgradeSolverDict: an old-style solver entry
// "<field> <solver> { <controls> }" (a word followed by a dictionary, not a
// sub-dictionary) is read as { solver <solver>; <controls> }. v1912 and
// v2412 both accept it; tutorials such as v2412's 3DBox reEval use it.
void upgradeSolverEntries(Dictionary& fvSolution, const std::string& source) {
    Dictionary* solvers = fvSolution.findDict("solvers");
    if (!solvers) return;
    std::vector<const Entry*> old;
    for (const Entry* e : solvers->entries())
        if (e->isStream()) old.push_back(e);
    for (const Entry* e : old) {
        const TokenList& t = e->stream();
        if (t.size() < 3 || !t[0].isWord() || !t[1].isPunct('{') || !t.back().isPunct('}')) continue;
        const TokenList inner(t.begin() + 2, t.end() - 1);
        Dictionary controls = parseDictionary(toString(inner), source);
        Dictionary d;
        d.set("solver", TokenList{t[0]});
        d.merge(controls, Dictionary::MergeMode::Overwrite);
        const std::string keyword = e->keyword();
        const bool pattern = e->isPattern();
        solvers->add(std::make_unique<Entry>(keyword, pattern, std::make_unique<Dictionary>(std::move(d))),
                     Dictionary::MergeMode::Overwrite);
    }
}

}  // namespace

const Dictionary& solverDict(const Dictionary& fvSolution, const std::string& field) {
    const Dictionary& solvers = fvSolution.subDict("solvers");
    const Entry* e = solvers.findEntry(field);
    if (!e) throw ParseError(fvSolution.sourceName() + ": no solver settings for '" + field + "' in solvers");
    if (!e->isDict()) throw ParseError(fvSolution.sourceName() + ": solvers/" + field + " is not a dictionary");
    return e->dict();
}

double relaxationFactor(const Dictionary& fvSolution, const std::string& kind, const std::string& name, double deflt) {
    const Dictionary* rf = fvSolution.findDict("relaxationFactors");
    if (!rf) return deflt;
    if (const Dictionary* sec = rf->findDict(kind)) {
        // get(name), not get(keyword): a regex keyword does not match itself.
        if (const Entry* e = sec->findEntry(name); e && e->isStream()) return sec->get<double>(name);
        if (sec->found("default", false)) return sec->get<double>("default");
        return deflt;
    }
    if (const Entry* e = rf->findEntry(name); e && e->isStream()) return rf->get<double>(name);
    return deflt;
}

// ---- constant/ -----------------------------------------------------------------------------

namespace {

std::string firstExisting(const std::string& caseDir, std::initializer_list<const char*> names,
                          const std::string& region = "") {
    for (const char* n : names) {
        const std::string p = (fs::path(caseDir) / "constant" / region / n).string();
        if (fileExists(p)) return p;
    }
    return {};
}

// A case with both the Foundation's file name and the older OpenFOAM's
// (a leftover after converting a case): each OpenFOAM reads only its own,
// so the case's dialect picks one, and a notice names the file not read.
std::string dialectFile(const std::string& caseDir, const char* foundationName, const char* esiName,
                        const std::string& region = "") {
    const std::string f = firstExisting(caseDir, {foundationName}, region);
    const std::string e = firstExisting(caseDir, {esiName}, region);
    if (f.empty() || e.empty()) return f.empty() ? e : f;
    const bool foundation = foundationDialect();
    const std::string& used = foundation ? f : e;
    const std::string& other = foundation ? e : f;
    notices().ignored(other, "",
                      std::string("this case is read as ") +
                          (foundation ? "an OpenFOAM Foundation" : "an ESI OpenFOAM") + " case, which reads " +
                          fs::path(used).filename().string() +
                          " and not this file; delete "
                          "the one that is left over");
    return used;
}

}  // namespace

namespace {

// OpenFOAM Foundation VoF settings in the v1912 layout:
// - div(phi,alpha) "Gauss interfaceCompression <scheme> <cAlpha>" is the
//   <scheme> flux plus v1912's compression flux with that cAlpha (the
//   compression flux interpolated with div(phirb,alpha) Gauss linear);
//   "noInterfaceCompression <scheme>" and a plain scheme are cAlpha 0.
// - the alpha solver entries nCorrectors and nSubCycles are v1912's
//   nAlphaCorr and nAlphaSubCycles (1 when absent, InterSolver), MULES { nIter extremaCoeff } its
//   nLimiterIter and extremaCoeff.
// keepMules (multiphaseEuler): the MULES sub-dictionary stays as well, for
// OpenFOAM 13's own steps (fv::mules::readFoundationControls).
void translateFoundationVoF(Dictionary& schemes, Dictionary& solution, bool keepMules, bool multiphaseVoF) {
    Dictionary* solvers = solution.findDict("solvers");
    if (!solvers) return;
    std::vector<Dictionary*> alpha;
    for (const Entry* e : solvers->entries())
        if (e->isDict() && e->keyword().rfind("alpha", 0) == 0) alpha.push_back(&const_cast<Entry*>(e)->dict());
    if (alpha.empty()) return;
    std::string cAlpha;
    if (Dictionary* div = schemes.findDict("divSchemes")) {
        for (const Entry* e : div->entries()) {
            if (!e->isStream() || e->keyword().rfind("div(phi,alpha", 0) != 0) continue;
            const TokenList& t = e->stream();
            if (t.size() < 3 || !t[1].isWord()) continue;
            const std::string kind = t[1].text;
            if (kind != "interfaceCompression" && kind != "noInterfaceCompression") continue;
            std::string scheme = "Gauss";
            std::size_t end = t.size();
            // OpenFOAM 13/14's interfaceCompression scheme looks up the
            // two-phase solver's nHatf, which incompressibleMultiphaseVoF
            // never registers: OpenFOAM stops on it, so VelaCFD does too.
            if (kind == "interfaceCompression" && multiphaseVoF)
                refuse("multiphaseInterfaceCompression",
                       schemes.sourceName() + ": divSchemes " + e->keyword() +
                           " uses interfaceCompression, which OpenFOAM 13/14 cannot run in "
                           "incompressibleMultiphaseVoF (the scheme needs the two-phase solver's nHatf)");
            if (kind == "interfaceCompression") {
                if (!t[end - 1].isNumber()) continue;
                cAlpha = t[end - 1].toString();
                --end;
            } else {
                cAlpha = "0";
            }
            for (std::size_t i = 2; i < end; ++i) scheme += " " + t[i].toString();
            if (kind == "interfaceCompression")
                notices().approximated(schemes.sourceName(), "divSchemes/" + e->keyword(),
                                       "interfaceCompression (OpenFOAM Foundation) runs as OpenFOAM v1912's "
                                       "compression flux: " +
                                           scheme + " with cAlpha " + cAlpha);
            div->setText(e->keyword(), scheme);
        }
        if (!cAlpha.empty() && !div->found("div(phirb,alpha)")) div->setText("div(phirb,alpha)", "Gauss linear");
    }
    for (Dictionary* d : alpha) {
        for (const auto& [from, to] :
             {std::pair<const char*, const char*>{"nCorrectors", "nAlphaCorr"}, {"nSubCycles", "nAlphaSubCycles"}}) {
            if (const Entry* e = d->findEntry(from); e && e->isStream() && !d->found(to)) {
                d->set(to, e->stream());
                d->remove(from);
            }
        }
        if (!cAlpha.empty() && !d->found("cAlpha")) d->setText("cAlpha", cAlpha);
        if (const Dictionary* m = d->findDict("MULES")) {
            const Dictionary mules = *m;
            if (!keepMules) d->remove("MULES");
            for (const Entry* e : mules.entries()) {
                if (!e->isStream()) continue;
                const std::string k = e->keyword() == "nIter" ? "nLimiterIter" : e->keyword();
                if (k == "tolerance" || k == "globalBounds") {
                    if (keepMules) continue;
                    notices().approximated(solution.sourceName(), "solvers/" + k,
                                           "MULES " + k +
                                               " (OpenFOAM Foundation) is not used: the limiter runs "
                                               "nLimiterIter iterations as OpenFOAM v1912's");
                    continue;
                }
                if (!d->found(k)) d->set(k, e->stream());
            }
        }
    }
}

}  // namespace

TransportProperties readTransportProperties(const std::string& caseDir) {
    TransportProperties tp;
    tp.file = dialectFile(caseDir, "physicalProperties", "transportProperties");
    if (tp.file.empty())
        throw ParseError(caseDir + "/constant: neither physicalProperties nor transportProperties found");
    ParseOptions po;
    po.caseDir = caseDir;
    tp.dict = readDictionary(tp.file, po);
    if (!tp.dict.readIfPresent("transportModel", tp.model)) tp.dict.readIfPresent("viscosityModel", tp.model);
    notices().watch(tp.dict, tp.file, transportRules);
    if (tp.model == "constant") tp.model = "Newtonian";
    if (const Entry* e = tp.dict.findEntry("nu"); e && e->isStream()) {
        // "nu 1e-05;", "nu [0 2 -1 0 0 0 0] 1e-05;" or "nu nu [..] 1e-05;"
        const TokenList& t = e->stream();
        bool found = false;
        for (auto it = t.rbegin(); it != t.rend(); ++it) {
            if (it->isNumber()) {
                tp.nu = it->number();
                found = true;
                break;
            }
            if (it->isPunct(']')) break;
        }
        if (!found) throw ParseError(tp.file + ": cannot read a value for nu");
        // OpenFOAM stops on dimensions that are not a kinematic viscosity's;
        // a negative value makes it fail with a floating point exception.
        TokenList dims;
        bool in = false;
        for (const Token& tok : t) {
            if (tok.isPunct('[')) in = true;
            if (in) dims.push_back(tok);
            if (in && tok.isPunct(']')) break;
        }
        if (!dims.empty()) {
            TokenStream ts(dims, tp.file + ": nu");
            const DimensionSet got = readDimensions(ts);
            DimensionSet want;
            want.exponents = {0, 2, -1, 0, 0, 0, 0};
            if (got != want)
                throw ParseError(tp.file + ": nu has dimensions " + got.toString() + ", but a kinematic viscosity is " +
                                 want.toString() +
                                 " (m^2/s): correct the dimensions, and the value if it was meant as a dynamic "
                                 "viscosity mu (nu = mu/rho) (OpenFOAM stops on this too)");
        }
        if (tp.nu < 0) {
            std::ostringstream v;
            v << tp.nu;
            throw ParseError(tp.file + ": nu is negative (" + v.str() +
                             "); a kinematic viscosity is positive, in m^2/s");
        }
    } else if (tp.model == "Newtonian") {
        throw ParseError(tp.file + ": nu not found");
    }
    return tp;
}

Dictionary readPhaseTransportProperties(const std::string& caseDir, const ParseOptions& po, std::string& file,
                                        bool phasesAsDicts) {
    const fs::path constant = fs::path(caseDir) / "constant";
    file = (constant / "transportProperties").string();
    const std::string phaseFile = (constant / "phaseProperties").string();
    if (fileExists(file) || !foundationDialect() || !fileExists(phaseFile)) {
        if (!fileExists(file)) throw ParseError(file + " not found");
        return readDictionary(file, po);
    }
    file = phaseFile;
    Dictionary tp = readDictionary(phaseFile, po);
    const auto phases = tp.get<std::vector<std::string>>("phases");
    std::string list;
    for (const std::string& ph : phases) {
        const std::string pf = (constant / ("physicalProperties." + ph)).string();
        if (!fileExists(pf)) throw ParseError(pf + " not found (OpenFOAM Foundation layout of phase " + ph + ")");
        Dictionary pd = readDictionary(pf, po);
        if (const Entry* e = pd.findEntry("viscosityModel"); e && e->isStream() && !pd.found("transportModel")) {
            std::string model = pd.get<std::string>("viscosityModel");
            if (model == "constant") model = "Newtonian";
            pd.remove("viscosityModel");
            pd.setText("transportModel", model);
        }
        if (phasesAsDicts)
            list += ph + "\n{\n" + pd.toString() + "}\n";
        else
            tp.set(ph, std::move(pd));
    }
    if (phasesAsDicts) tp.setText("phases", "(\n" + list + ")");
    return tp;
}

TurbulenceProperties readTurbulenceProperties(const std::string& caseDir, const std::string& region) {
    return readTurbulencePropertiesFile(dialectFile(caseDir, "momentumTransport", "turbulenceProperties", region),
                                        caseDir);
}

namespace {

// OpenFOAM Foundation: the turbulent heat flux model is in
// thermophysicalTransport next to momentumTransport. eddyDiffusivity (and
// unityLewisEddyDiffusivity, the same for one specie) is v1912's
// alphat = rho nut/Prt, with Prt defaulting to 0.85, or 1 when the file is
// absent (OpenFOAM 13's default unityLewisEddyDiffusivity; v1912: 1, read
// from the turbulence model's coefficients). Fourier/unityLewisFourier is the
// laminar kappa/Cp. Other models are refused. Applies to the Foundation
// layout only (momentumTransport or thermophysicalTransport present).
void foundationThermophysicalTransport(TurbulenceProperties& t) {
    // A phase's momentumTransport.<phase> pairs with thermophysicalTransport.<phase>.
    std::string group;
    {
        const std::string name = fs::path(t.file).filename().string();
        for (const char* base : {"momentumTransport", "turbulenceProperties"}) {
            const std::string b(base);
            if (name.rfind(b, 0) == 0 && name.size() > b.size() && name[b.size()] == '.') group = name.substr(b.size());
        }
    }
    const std::string file = (fs::path(t.file).parent_path() / ("thermophysicalTransport" + group)).string();
    const bool turbulent = t.simulationType == "RAS" || t.simulationType == "LES";
    // A case that still has v1912's turbulenceProperties (and no
    // thermophysicalTransport) keeps v1912's Prt.
    const bool foundationLayout =
        fs::path(t.file).filename().string().rfind("momentumTransport", 0) == 0 || fileExists(file);
    if (!foundationLayout) return;
    // Without the file OpenFOAM 13 selects unityLewisEddyDiffusivity with
    // its default Prt 1; a model given in the file reads its Prt.
    double prt = fileExists(file) ? 0.85 : 1.0;
    if (fileExists(file)) {
        ParseOptions po;
        Dictionary d = readDictionary(file, po);
        notices().watch(d, file);
        const std::string type = turbulent ? t.simulationType : std::string("laminar");
        std::string model = turbulent ? "eddyDiffusivity" : "Fourier";
        const Dictionary* sub = d.findDict(type);
        const Dictionary* own = sub;  // the model's own coefficients
        // OpenFOAM reads only the sub-dictionary of the momentum transport's
        // simulationType; the others stay unread.
        for (const char* other : {"laminar", "RAS", "LES"})
            if (type != other)
                if (const Entry* e = d.findEntry(other)) markAllUsed(*e);
        if (sub) {
            sub->readIfPresent("model", model);
            // The model's coefficients: <model>Coeffs, and from OpenFOAM 14
            // first a <model> sub-dictionary; else the RAS/LES dictionary.
            const Dictionary* coeffs = nullptr;
            const fs::path dir = fs::path(file).parent_path().parent_path();
            const bool of14 = foundationBannerVersion(dir.string()) >= 14 ||
                              foundationBannerVersion(dir.parent_path().string()) >= 14;
            if (of14) coeffs = sub->findDict(model);
            if (!coeffs) coeffs = sub->findDict(model + "Coeffs");
            own = coeffs ? coeffs : sub;
            // OpenFOAM 13's nonUnityLewisEddyDiffusivity reads Prt in its base
            // class, as unityLewisEddyDiffusivity.
            if (!of14 && model == "nonUnityLewisEddyDiffusivity")
                coeffs = sub->findDict("unityLewisEddyDiffusivityCoeffs");
            (coeffs ? coeffs : sub)->readIfPresent("Prt", prt);
        }
        const bool ok = turbulent ? (model == "eddyDiffusivity" || model == "unityLewisEddyDiffusivity" ||
                                     model == "nonUnityLewisEddyDiffusivity")
                                  : (model == "Fourier" || model == "unityLewisFourier");
        if (!ok)
            refuse("thermophysicalTransport", file + ": " + type + " model " + model +
                                                  " is not supported (eddyDiffusivity, unityLewisEddyDiffusivity, "
                                                  "nonUnityLewisEddyDiffusivity, Fourier, unityLewisFourier)");
        t.temperatureGradientHeatFlux =
            model == "eddyDiffusivity" || model == "nonUnityLewisEddyDiffusivity" || model == "Fourier";
        // The species diffuse with kappa/Cp + (Prt/Sct) alphat, and the heat
        // flux carries their enthalpies (OpenFOAM 13 reads Sct, no default).
        if (model == "nonUnityLewisEddyDiffusivity") {
            if (!own || !own->found("Sct")) throw ParseError(file + ": " + type + "/Sct: keyword not found");
            t.Sct = own->get<double>("Sct");
            if (!(t.Sct > 0)) throw ParseError(file + ": " + type + "/Sct must be positive");
        }
    }
    // OpenFOAM 13 takes Prt from thermophysicalTransport only: a Prt left in
    // the momentum transport model's coefficients (v1912's place) is not
    // read there.
    if (turbulent) {
        std::ostringstream os;
        os << std::setprecision(17) << prt;
        t.coeffs.setText("Prt", os.str());
    }
}

// OpenFOAM 13 (not 14, nor the ESI versions) looks a model's coefficients up
// under the C++ type of the class that is being constructed. A coefficient
// read by a base class is therefore looked up under the base's name: Ck and Ce
// of the eddy-viscosity LES models and every k-omega SST coefficient come from
// LESCoeffs/RASCoeffs or else the LES/RAS dictionary itself, and the same
// entry in <model>Coeffs has no effect. `coeffs`: the model's own dictionary,
// corrected here; `sub`: the RAS or LES dictionary.
const std::vector<const char*> sstCoefficients = {"alphaK1", "alphaK2", "alphaOmega1", "alphaOmega2", "gamma1",
                                                  "gamma2",  "beta1",   "beta2",       "betaStar",    "a1",
                                                  "b1",      "c1",      "F3"};
const std::vector<const char*> desCoefficients = {"sigmaNut", "kappa", "Cb1", "Cb2",  "Cw2",
                                                  "Cw3",      "Cv1",   "Cs",  "CDES", "ck"};

// Replaces `keys` in the model's own `coeffs` by what `from` has for them.
void takeBaseCoefficients(Dictionary& coeffs, const Dictionary& from, const std::vector<const char*>& keys,
                          const std::string& file, const std::string& where, const std::string& why) {
    for (const char* key : keys) {
        const Entry* mine = coeffs.findEntry(key);
        const Entry* theirs = from.findEntry(key);
        const bool same = mine && theirs && mine->line() == theirs->line();  // the same entry
        if (same) continue;
        if (mine) {
            notices().ignored(file, where + "/" + key, why);
            coeffs.remove(key);
        }
        if (theirs) {
            theirs->markUsed();
            coeffs.set(key, theirs->stream());
        }
    }
}

void foundation13BaseCoefficients(Dictionary& coeffs, const Dictionary& sub, const std::string& family,
                                  const std::string& model, const std::string& file) {
    struct Base {
        std::string type;  // the name in effect while the base class is built
        std::vector<const char*> keys;
    };
    static const std::vector<const char*> kEps = {"Cmu", "C1", "C2", "C3", "sigmak", "sigmaEps"};
    const auto is = [&](std::initializer_list<const char*> names) {
        return std::find(names.begin(), names.end(), model) != names.end();
    };
    std::vector<Base> bases;
    if (family == "LES" && is({"Smagorinsky", "dynamicKEqn", "dynamicLagrangian", "SmagorinskyZhang",
                               "SpalartAllmarasDES", "SpalartAllmarasDDES", "SpalartAllmarasIDDES"}))
        bases.push_back({"LES", {"Ck", "Ce"}});
    if (is({"kEqn", "WALE"})) bases.push_back({"LES", {"Ce"}});  // these read their own Ck
    if (is({"NicenoKEqn", "continuousGasKEqn"})) bases = {{"LES", {"Ce"}}, {"kEqn", {"Ck"}}};
    if (is({"SpalartAllmarasDDES", "SpalartAllmarasIDDES"})) bases.push_back({"SpalartAllmarasDES", desCoefficients});
    if (is({"kOmegaSST", "kOmegaSSTLM", "kOmegaSSTSAS", "kOmegaSSTSato", "kOmegaSSTDES"}))
        bases.push_back({family, sstCoefficients});
    if (is({"buoyantKEpsilon", "LaheyKEpsilon", "continuousGasKEpsilon"})) bases.push_back({"kEpsilon", kEps});
    if (is({"LRR", "SSG", "DeardorffDiffStress"})) bases.push_back({family, {"couplingFactor"}});
    for (const Base& b : bases) {
        const Dictionary* own = sub.findDict(b.type + "Coeffs");
        takeBaseCoefficients(
            coeffs, own ? *own : sub, b.keys, file, family + "/" + model + "Coeffs",
            "OpenFOAM 13 reads this coefficient from " + family + "/" + b.type + "Coeffs or " + family + " only");
    }
}

// OpenFOAM 14 passes the model's type on to its base classes, except where the
// base is another selectable model: its coefficients then come from that
// model's dictionary (<base>, <base>Coeffs or the RAS/LES dictionary itself).
void foundation14BaseCoefficients(Dictionary& coeffs, const Dictionary& sub, const std::string& family,
                                  const std::string& model, const std::string& file) {
    std::string base;
    std::vector<const char*> keys;
    if (model == "kOmegaSSTLM" || model == "kOmegaSSTSAS") {
        base = "kOmegaSST";
        keys = sstCoefficients;
    } else if (model == "SpalartAllmarasDDES" || model == "SpalartAllmarasIDDES") {
        base = "SpalartAllmarasDES";
        keys = desCoefficients;
        keys.insert(keys.end(), {"Ck", "Ce"});
    } else {
        return;
    }
    const Dictionary* own = sub.findDict(base);
    if (!own) own = sub.findDict(base + "Coeffs");
    takeBaseCoefficients(coeffs, own ? *own : sub, keys, file, family + "/" + model,
                         "OpenFOAM 14 reads this coefficient from " + family + "/" + base + " or " + family + " only");
}

}  // namespace

TurbulenceProperties readTurbulencePropertiesFile(const std::string& file, const std::string& caseDir) {
    TurbulenceProperties t;
    t.file = file;
    if (t.file.empty()) return t;  // laminar
    ParseOptions po;
    po.caseDir = caseDir;
    t.dict = readDictionary(t.file, po);
    notices().watch(t.dict, t.file, turbulenceRules);
    t.dict.readIfPresent("simulationType", t.simulationType);
    if (t.simulationType == "laminar") {
        if (const Dictionary* lam = t.dict.findDict("laminar")) {
            lam->readIfPresent("laminarModel", t.model) || lam->readIfPresent("model", t.model);
            // OpenFOAM laminarModel: coeffDict = optionalSubDict(<model>Coeffs)
            // (OpenFOAM 14: a <model> sub-dictionary first).
            const Dictionary* c14 =
                foundationDialect() && foundationBannerVersion(caseDir) >= 14 ? lam->findDict(t.model) : nullptr;
            if (c14)
                t.coeffs = *c14;
            else if (const Dictionary* c = lam->findDict(t.model + "Coeffs"))
                t.coeffs = *c;
            else
                t.coeffs = *lam;
        }
        if (foundationDialect()) foundationThermophysicalTransport(t);
        return t;
    }
    // compressibleInterFoam: a model per phase (turbulenceProperties.<phase>).
    if (t.simulationType == "twoPhaseTransport") return t;
    if (t.simulationType != "RAS" && t.simulationType != "LES")
        throw ParseError(t.file + ": unknown simulationType '" + t.simulationType + "'");
    const Dictionary& sub = t.dict.subDict(t.simulationType);
    // v1912 reads RASModel/LESModel only; "model" (newer releases) is the
    // fallback, so a file with both selects what v1912 selects.
    const char* key = t.simulationType == "RAS" ? "RASModel" : "LESModel";
    if (!sub.readIfPresent(key, t.model) && !sub.readIfPresent("model", t.model)) t.model = sub.get<std::string>(key);
    sub.readIfPresent("turbulence", t.turbulence);
    sub.readIfPresent("printCoeffs", t.printCoeffs);
    // OpenFOAM Foundation: the generalised-Newtonian laminar viscosity under
    // the RAS/LES model; only Newtonian (the plain nu) is supported.
    std::string viscosityModel = "Newtonian";
    sub.readIfPresent("viscosityModel", viscosityModel);
    if (viscosityModel != "Newtonian")
        refuse("momentumTransport", t.file + ": " + t.simulationType + "/viscosityModel " + viscosityModel +
                                        " (generalised Newtonian) is not supported; only Newtonian");
    // OpenFOAM 14 (dictionary::optionalTypeDict): a <model> sub-dictionary
    // first, then <model>Coeffs.
    const Dictionary* c14 =
        foundationDialect() && foundationBannerVersion(caseDir) >= 14 ? sub.findDict(t.model) : nullptr;
    // Without either, the coefficients are read from the RAS/LES dictionary
    // itself (optionalSubDict), in every OpenFOAM version.
    if (c14)
        t.coeffs = *c14;
    else if (const Dictionary* c = sub.findDict(t.model + "Coeffs"))
        t.coeffs = *c;
    else
        t.coeffs = sub;
    if (foundationDialect() && foundationBannerVersion(caseDir) == 13)
        foundation13BaseCoefficients(t.coeffs, sub, t.simulationType, t.model, t.file);
    if (foundationDialect() && foundationBannerVersion(caseDir) >= 14)
        foundation14BaseCoefficients(t.coeffs, sub, t.simulationType, t.model, t.file);
    // OpenFOAM v2606's fused incompressible models (libfusedTurbulenceModels):
    // kEpsilon and kOmegaSST with their loops fused. v2606 gives bit-identical
    // fields to the plain models (checked on pitzDaily_fused), so they run as
    // those, with the coefficients read from the fused model's dictionary.
    if (!foundationDialect() && t.simulationType == "RAS" &&
        (t.model == "incompressibleKOmegaSST" || t.model == "incompressibleKEpsilon"))
        t.model = t.model == "incompressibleKOmegaSST" ? "kOmegaSST" : "kEpsilon";
    if (foundationDialect()) foundationThermophysicalTransport(t);
    return t;
}

// ---- Case ------------------------------------------------------------------------------------

Case::Case(std::string caseDir, std::string region) : dir_(std::move(caseDir)), region_(std::move(region)) {
    dataDir_ = parallel::active() ? fileHandler::processorDir(dir_, parallel::myRank()) : dir_;
    parse_.caseDir = dir_;
    notices().setCaseDir(dir_);
    control_ = readControlDict(dir_);
    reloadSystem();
}

namespace {
// fvSchemes and fvSolution `select <name>;` (OpenFOAM v1912, v2412, 13):
// the named sub-dictionary is used in place of the file's top level.
// OpenFOAM 14 dropped the keyword (its solvers read the top level).
void selectSubDictionary(Dictionary& dict, const std::string& file) {
    const Entry* e = dict.findEntry("select");
    if (!e || e->isDict()) return;
    if (foundationVersion() >= 14) return;
    e->markUsed();
    const std::string name = dict.get<std::string>("select");
    const Dictionary* sub = dict.findDict(name);
    if (!sub) refuse("fvSchemes", file + ": select " + name + ": no sub-dictionary " + name);
    Dictionary chosen = *sub;
    // Its entries take the top level's paths (unread-keyword rules).
    chosen.setName(dict.name());
    dict = std::move(chosen);
}
}  // namespace

void Case::reloadSystem() {
    control_ = readControlDict(dir_);
    fs::path sys = fs::path(dir_) / "system";
    if (!region_.empty()) sys /= region_;
    const std::string schemes = (sys / "fvSchemes").string();
    const std::string solution = (sys / "fvSolution").string();
    fvSchemes_ = fileExists(schemes) ? readDictionary(schemes, parse_) : Dictionary();
    selectSubDictionary(fvSchemes_, schemes);
    // fvSchemes geometry (OpenFOAM v2006 and later: fvGeometryScheme)
    // changes the face and cell centres; only basic is OpenFOAM's
    // geometry. (v1912 and the Foundation releases have no such entry.)
    if (const Dictionary* g = fvSchemes_.findDict("geometry"); g && !foundationDialect() && esiVersion() >= 2006) {
        // OpenFOAM reads the section's other entries (minAspect, ...) only for
        // the methods Vela refuses, so they are not reported as unread.
        for (const Entry* e : g->entries()) e->markUsed();
        const std::string type = g->getOrDefault<std::string>("type", "basic");
        if (type != "basic") refuse("fvSchemes", "geometry type " + type + " (fvGeometryScheme)");
    }
    // OpenFOAM v2412's fusedGauss grad, div and laplacian schemes are Gauss
    // with the loops fused (libfusedFiniteVolume): the same discretisation.
    // fusedLeastSquares is leastSquares the same way.
    for (const char* section : {"gradSchemes", "divSchemes", "laplacianSchemes"}) {
        const Dictionary* d = fvSchemes_.findDict(section);
        if (!d) continue;
        for (const Entry* e : d->entries()) {
            if (!e->isStream()) continue;
            for (Token& t : const_cast<Entry*>(e)->stream())
                if (t.isWord("fusedGauss"))
                    t.text = "Gauss";
                else if (t.isWord("fusedLeastSquares"))
                    t.text = "leastSquares";
        }
    }
    fvSolution_ = fileExists(solution) ? readDictionary(solution, parse_) : Dictionary();
    selectSubDictionary(fvSolution_, solution);
    upgradeSolverEntries(fvSolution_, solution);
    // v2412 pimpleControl's finalOnLastPimpleIterOnly holds for every PIMPLE
    // solver (io::finalOnLastPimpleIterOnly).
    if (v2412Dialect() && !foundationDialect() && region_.empty())
        // (Looked up without marking: a solver that reads no PIMPLE, such as
        // rhoCentralDyMFoam, must not have its other entries reported unread.)
        if (const Entry* pe = fvSolution_.findEntry("PIMPLE", false, true, false); pe && pe->isDict())
            if (const Entry* fe = pe->dict().findEntry("finalOnLastPimpleIterOnly", false, true, false)) {
                pe->markUsed();
                fe->markUsed();
                setFinalOnLastPimpleIterOnly(pe->dict().get<bool>("finalOnLastPimpleIterOnly"));
            }
    // OpenFOAM Foundation's solver modules read PIMPLE for steady runs too;
    // the SIMPLE applications they map to read it as SIMPLE.
    if (foundationDialect() && !fvSolution_.findDict("SIMPLE")) {
        const Dictionary* pimple = fvSolution_.findDict("PIMPLE");
        const Dictionary* ddt = fvSchemes_.findDict("ddtSchemes");
        const Entry* def = ddt ? ddt->findEntry("default") : nullptr;
        if (pimple && def && def->isStream() && !def->stream().empty() && def->stream()[0].isWord("steadyState")) {
            fvSolution_.set("SIMPLE", Dictionary(*pimple));
            // v1912's SIMPLE applications correct the pressure once per
            // iteration: more correctors change the path to the steady
            // state, not the converged answer.
            for (const char* d : {"PIMPLE", "SIMPLE"})
                if (const Entry* n = fvSolution_.subDict(d).findEntry("nCorrectors")) n->markUsed();
            // The SIMPLE copy's residualControl is the one read (and reported).
            if (const Dictionary* rc = fvSolution_.subDict("PIMPLE").findDict("residualControl"))
                for (const Entry* e : rc->entries()) e->markUsed();
            // OpenFOAM 13 runs up to nOuterCorrectors SIMPLE-like outer
            // iterations inside every steady time step (until its
            // outerCorrectorResidualControl is met); the SIMPLE application
            // runs one per time step, so each written step differs.
            if (const Entry* n = fvSolution_.subDict("SIMPLE").findEntry("nOuterCorrectors");
                n && n->isStream() && toString(n->stream()) != "1") {
                for (const char* d : {"PIMPLE", "SIMPLE"})
                    if (const Entry* m = fvSolution_.subDict(d).findEntry("nOuterCorrectors")) m->markUsed();
                notices().approximated(solution, "PIMPLE/nOuterCorrectors",
                                       "a steady run does one outer iteration per time step (v1912 SIMPLE), not " +
                                           toString(n->stream()) +
                                           ": every time step before convergence differs from OpenFOAM 13");
            }
            if (const Entry* n = fvSolution_.subDict("SIMPLE").findEntry("nCorrectors");
                n && n->isStream() && toString(n->stream()) != "1" && !foundationSteadyCorrectors())
                notices().approximated(solution, "PIMPLE/nCorrectors",
                                       "a steady run corrects the pressure once per iteration (v1912 SIMPLE); "
                                       "the converged solution is the same");
        }
    }
    if (foundationDialect()) {
        // OpenFOAM 13's mesh-flux correction after stitching non-conformal
        // couples: VelaCFD runs those as cyclicAMI (approximated), so it has
        // nothing to correct.
        if (const Dictionary* a = fvSolution_.findDict("PIMPLE"))
            if (const Entry* e = a->findEntry("correctMeshPhi")) e->markUsed();
        // OpenFOAM Foundation's name for v1912's turbOnFinalIterOnly
        // (OpenFOAM 13 reads either).
        for (const char* algo : {"PIMPLE", "SIMPLE"}) {
            Dictionary* a = fvSolution_.findDict(algo);
            const Entry* tcf = a ? a->findEntry("transportCorrectionFinal") : nullptr;
            if (!tcf || !tcf->isStream() || a->found("turbOnFinalIterOnly")) continue;
            tcf->markUsed();
            a->set("turbOnFinalIterOnly", tcf->stream());
            // The copy is read only with a turbulence model (and SIMPLE has
            // no final iteration); OpenFOAM 13 reads it in any case.
            a->findEntry("turbOnFinalIterOnly")->markUsed();
        }
        // ... and for v1912's SIMPLErho.
        if (Dictionary* a = fvSolution_.findDict("PIMPLE")) {
            const Entry* sr = a->findEntry("simpleRho");
            if (sr && sr->isStream() && !a->found("SIMPLErho")) {
                sr->markUsed();
                a->set("SIMPLErho", sr->stream());
            }
        }
        // compressibleVoF, incompressibleDriftFlux and incompressibleVoF read the Foundation alpha
        // controls and interfaceCompression scheme themselves
        // (twoPhaseSolver's MULES and interfaceCompressionNew).
        std::string module = control_.dict.getOrDefault<std::string>("solver", "");
        // A region of foamMultiRun: its module in regionSolvers.
        if (const Dictionary* rs = control_.dict.findDict("regionSolvers"); rs && !region_.empty())
            module = rs->getOrDefault<std::string>(region_, module);
        // (VELA_V1912_FORMS keeps v1912's compression for incompressibleVoF.)
        if (module != "compressibleVoF" && module != "incompressibleDriftFlux" &&
            (module != "incompressibleVoF" || !foundationCompressibleForms()))
            translateFoundationVoF(fvSchemes_, fvSolution_, module == "multiphaseEuler",
                                   module == "incompressibleMultiphaseVoF");
        // Foundation solids solve the internal energy e, the v1912 solids
        // (as VelaCFD's) the enthalpy h: the same equation with a constant
        // density, so the e settings serve for h.
        if (Dictionary* solvers = fvSolution_.findDict("solvers")) {
            for (const char* suffix : {"", "Final"}) {
                const std::string h = std::string("h") + suffix, e = std::string("e") + suffix;
                // Asking for h only when there are e settings: the lookup
                // marks a matching entry ("(U|h|k|epsilon)") read.
                const Dictionary* ed = solvers->findDict(e);
                if (!ed || solvers->findDict(h)) continue;
                solvers->set(h, Dictionary(*ed));
            }
        }
        // The pressure work of an internal-energy equation: OpenFOAM
        // Foundation's div(phi, p/rho) ("div(phi,(p|rho))") for v1912's
        // div(phi/rho_f, p) ("div(phiv,p)").
        // A steady internal-energy equation (v1912 buoyantSimpleFoam,
        // rhoSimpleFoam) convects K + p/rho together ("div(phi,Ekp)"); the
        // Foundation writes the two terms apart. Interpolation by a scheme
        // that is linear in the field (linear, upwind, ...) gives the same
        // sum; a different scheme for each part is an approximation.
        bool steady = false;
        if (const Dictionary* ddt = fvSchemes_.findDict("ddtSchemes")) {
            if (const Entry* d = ddt->findEntry("default"); d && d->isStream())
                steady = !d->stream().empty() && d->stream()[0].isWord("steadyState");
        }
        Dictionary* div = fvSchemes_.findDict("divSchemes");
        // OpenFOAM 13's forms (foundationCompressibleForms) keep the two terms
        // apart in steady runs too.
        if (div && steady && !div->found("div(phi,Ekp)") && !foundationCompressibleForms()) {
            const Entry* k = div->findEntry("div(phi,K)");
            const Entry* pr = div->findEntry("div(phi,(p|rho))");
            if (k && pr && k->isStream() && pr->isStream()) {
                k->markUsed();
                pr->markUsed();
                div->set("div(phi,Ekp)", k->stream());
                if (toString(k->stream()) != toString(pr->stream()))
                    notices().approximated(schemes, "divSchemes/div(phi,(p|rho))",
                                           "a steady run convects K + p/rho together (v1912 div(phi,Ekp)) with "
                                           "the div(phi,K) scheme");
            }
        }
        if (div && !steady) {
            // With OpenFOAM 13's forms (foundationCompressibleForms) the
            // solvers convect p/rho itself with this entry; an enthalpy case
            // (-dpdt) leaves it unread, as OpenFOAM 13.
            const Entry* e = div->findEntry("div(phi,(p|rho))");
            if (e && foundationCompressibleForms()) e->markUsed();
            if (e && e->isStream() && !div->found("div(phiv,p)") && !foundationCompressibleForms()) {
                e->markUsed();
                div->set("div(phiv,p)", e->stream());
                notices().approximated(schemes, "divSchemes/div(phi,(p|rho))",
                                       "the pressure work is v1912's div(phi/rho_f, p) with this scheme "
                                       "(OpenFOAM Foundation: div(phi, p/rho))");
            }
        }
    }
    // ... and limit the pressure through an fvConstraint (limitPressure).
    if (foundationDialect() || foundationLegacy()) {
        const FoundationOptions fo = foundationFvOptions(dir_, region_);
        // The algorithm of the run: with both dictionaries (OpenFOAM 13
        // tutorials keep a SIMPLE one in transient cases) a steadyState
        // default ddt scheme picks SIMPLE.
        const bool hasSimple = fvSolution_.found("SIMPLE"), hasPimple = fvSolution_.found("PIMPLE");
        bool steady = hasSimple && !hasPimple;
        if (hasSimple && hasPimple) {
            const Dictionary* ddt = fvSchemes_.findDict("ddtSchemes");
            const Entry* d = ddt ? ddt->findEntry("default", false, false) : nullptr;
            steady = d && d->isStream() && !d->stream().empty() && d->stream()[0].isWord("steadyState");
        }
        const char* algo = steady ? "SIMPLE" : "PIMPLE";
        // OpenFOAM 13 reads only the dictionary of its algorithm.
        if (hasSimple && hasPimple) {
            const std::function<void(const Dictionary&)> touch = [&](const Dictionary& d) {
                for (const Entry* e : d.entries()) {
                    e->markUsed();
                    if (e->isDict()) touch(e->dict());
                }
            };
            touch(fvSolution_.subDict(steady ? "PIMPLE" : "SIMPLE"));
        }
        // OpenFOAM 13 takes pressure limits from fvConstraints only, and
        // stops on the old entries in the algorithm dictionary.
        if (const Dictionary* ad = fvSolution_.findDict(algo)) {
            for (const char* key : {"pMin", "pMax", "pMinFactor", "pMaxFactor", "rhoMin", "rhoMax"}) {
                if (!ad->found(key)) continue;
                throw std::runtime_error(solution + ": " + algo + "/" + key +
                                         ": an OpenFOAM 13 case gives pressure limits in system/fvConstraints, "
                                         "and OpenFOAM 13 stops on this entry; write limitp { type "
                                         "limitPressure; min ...; max ...; } there (or minFactor and maxFactor)");
            }
        }
        for (const auto& [k, v] : fo.pressureControls) fvSolution_.subDictOrAdd(algo).setText(k, v);
    }
    notices().watch(fvSchemes_, schemes, fvSchemesRules);
    notices().watch(fvSolution_, solution, fvSolutionRules);
}

const PolyMesh& Case::readMesh(bool validate) {
    if (const CaseOverlay* o = caseOverlay()) {
        mesh_ = o->mesh;
        extras_ = o->extras;
    } else {
        // OpenFOAM reads the mesh from its faces instance: the latest time
        // directory up to the start time that holds one, else constant.
        // A case without time directories (a mesh-only utility) reads
        // constant.
        std::string start;
        try {
            start = startTimeDir(dataDir_, control_).name;
        } catch (const std::exception&) {
        }
        meshDir_ = meshInstanceDir(dataDir_, region_, start);
        mesh_ = readPolyMesh(meshDir_, &extras_, validate);
        // OpenFOAM 13 generates the zones of constant/zonesGenerator when
        // it reads the mesh.
        if (foundationDialect()) {
            fs::path zg = fs::path(dataDir_) / "constant";
            if (!region_.empty()) zg /= region_;
            zg /= "zonesGenerator";
            // (a decomposed case: the case's constant directory)
            if (!fs::exists(zg) && dataDir_ != dir_) {
                zg = fs::path(dir_) / "constant";
                if (!region_.empty()) zg /= region_;
                zg /= "zonesGenerator";
            }
            if (fs::exists(zg)) {
                ParseOptions po;
                po.caseDir = dataDir_;
                // OpenFOAM generates them on the mesh it starts from: the
                // points of the start time when it holds moved points (a
                // moving-mesh restart), not constant/polyMesh's.
                std::vector<Vec3> faceInstancePoints;
                if (!start.empty()) {
                    fs::path sp = fs::path(dataDir_) / start;
                    if (!region_.empty()) sp /= region_;
                    sp = sp / "polyMesh" / "points";
                    if (fs::exists(sp) && fs::path(meshDir_) != sp.parent_path()) {
                        std::vector<Vec3> moved = readPoints(sp.string());
                        if (moved.size() == mesh_.points.size()) {
                            faceInstancePoints.swap(mesh_.points);
                            mesh_.points.swap(moved);
                        }
                    }
                }
                utilities::applyZoneGenerators(mesh_, extras_, readDictionary(zg.string(), po), dataDir_, zg.string());
                if (!faceInstancePoints.empty()) mesh_.points.swap(faceInstancePoints);
            }
        }
    }
    // Every sample point must lie in this mesh (decomposed cases: in some
    // processor's part of it).
    const std::string missing = resolveMappedPatches(mesh_, region_);
    if (!missing.empty())
        throw ParseError("patch " + missing + ": a sample point (face centre + offset) lies outside the mesh");
    patchSizes_.clear();
    for (const auto& p : mesh_.patches) patchSizes_.push_back(p.size);
    meshRead_ = true;
    return mesh_;
}

namespace {
std::string fieldPath(const std::string& dir, const std::string& region, const std::string& time,
                      const std::string& name) {
    fs::path p = fs::path(dir) / time;
    if (!region.empty()) p /= region;
    return (p / name).string();
}
}  // namespace

std::string restartFileName(const std::string& name) {
    if (!foundationDialect()) return name;
    if (name.rfind("ddt0(", 0) == 0 || name.rfind("ddtCorrDdt0(", 0) == 0) return "CrankNicolson:" + name;
    if (name == "meshPhiCN_0") return "CrankNicolson:meshPhi0";
    // twoPhaseSolver's alphaPhi.<phase1> (READ_IF_PRESENT, AUTO_WRITE): the
    // flux that v1912 keeps as alphaPhi0.<phase1>.
    if (name.rfind("alphaPhi0.", 0) == 0) return "alphaPhi." + name.substr(10);
    if (name == "V0") return "Vc0";
    if (name == "V00") return "Vc00";
    return name;
}

namespace {
// The file of a field: the restart name (restartFileName) when that file
// exists, else the name itself (restarts that earlier Vela versions wrote).
std::string fieldFile(const std::string& dir, const std::string& name) {
    const std::string r = restartFileName(name);
    if (r != name && fileExists(dir + "/" + r)) return dir + "/" + r;
    return dir + "/" + name;
}
}  // namespace

bool Case::hasField(const std::string& name, const std::string& time) const {
    if (const CaseOverlay* o = caseOverlay(); o && o->time.name == time)
        return fileExists(fieldFile(o->fieldDir, name));
    return fileExists(fieldFile(fs::path(fieldPath(dataDir_, region_, time, name)).parent_path().string(), name));
}

DimensionSet Case::readFieldDimensions(const std::string& name, const std::string& time) const {
    const CaseOverlay* o = caseOverlay();
    const std::string path =
        o && o->time.name == time
            ? fieldFile(o->fieldDir, name)
            : fieldFile(fs::path(fieldPath(dataDir_, region_, time, name)).parent_path().string(), name);
    return io::readField(path, &extras_.patches, nullptr, -1, parse_).dimensions;
}

FieldData Case::readField(const std::string& name, const std::string& time) const {
    if (!meshRead_) throw ParseError("Case::readField: read the mesh first");
    const CaseOverlay* o = caseOverlay();
    const std::string path =
        o && o->time.name == time
            ? fieldFile(o->fieldDir, name)
            : fieldFile(fs::path(fieldPath(dataDir_, region_, time, name)).parent_path().string(), name);
    FieldData f = io::readField(path, &extras_.patches, &patchSizes_, -1, parse_);
    // OpenFOAM names a field by its file (the IOobject), whatever the
    // header's `object` says (condensatingVessel's 0/U has `object U.air;`).
    if (name.find('/') == std::string::npos) f.name = name;
    // (A rebuilt solver's fields were checked when the run started.)
    if (!o) notices().watch(f.boundaryField, path, fieldRules);
    long long expected = -1;
    if (f.className.rfind("vol", 0) == 0)
        expected = mesh_.nCells;
    else if (f.className.rfind("surface", 0) == 0)
        expected = mesh_.nInternalFaces();
    else if (f.className.rfind("point", 0) == 0)
        expected = mesh_.nPoints();
    if (expected >= 0 && !f.internalUniform &&
        f.internal.size() != static_cast<std::size_t>(expected) * static_cast<std::size_t>(f.nComponents)) {
        throw ParseError(path + ": internalField has " +
                         std::to_string(f.internal.size() / static_cast<std::size_t>(f.nComponents)) +
                         " values, expected " + std::to_string(expected));
    }
    return f;
}

void Case::writeTime(double t, const std::vector<const FieldData*>& fields, long long timeIndex, double deltaT,
                     double deltaT0) const {
    writeTime(t, fields, control_.writeOptions(), timeIndex, deltaT, deltaT0);
}

void Case::writeSubFields(double t, const std::string& sub, const std::vector<const FieldData*>& fields) const {
    if (userScale_ != 1) t *= userScale_;
    const std::string tn = timeName(t, control_);
    fs::path dir = fs::path(dataDir_) / tn;
    if (!region_.empty()) dir /= region_;
    dir /= sub;
    std::error_code ec;
    fs::create_directories(dir, ec);
    if (ec) throw ParseError("cannot create directory " + dir.string() + ": " + ec.message());
    const WriteOptions opts = control_.writeOptions();
    for (const FieldData* f : fields) writeField((dir / f->name).string(), *f, tn + "/" + sub, opts);
}

void Case::writeTime(double t, const std::vector<const FieldData*>& fields, const WriteOptions& opts,
                     long long timeIndex, double deltaT, double deltaT0) const {
    if (userScale_ != 1) {
        t *= userScale_;
        deltaT = (deltaT > 0 ? deltaT : control_.deltaT / userScale_) * userScale_;
        if (deltaT0 > 0) deltaT0 *= userScale_;
    }
    const std::string tn = timeName(t, control_);
    fs::path dir = fs::path(dataDir_) / tn;
    if (!region_.empty()) dir /= region_;
    std::error_code ec;
    fs::create_directories(dir, ec);
    if (ec) throw ParseError("cannot create directory " + dir.string() + ": " + ec.message());
    for (const FieldData* f : fields) {
        const std::string fn = restartFileName(f->name);
        if (fn == f->name) {
            writeField((dir / f->name).string(), *f, tn, opts);
        } else {
            FieldData g = *f;
            g.name = fn;
            writeField((dir / fn).string(), g, tn, opts);
        }
    }

    // <time>/uniform/time: lets OpenFOAM and VelaCFD restart from this time.
    WriteOptions ascii = opts;
    ascii.binary = false;
    ascii.compress = false;
    ascii.precision = 0;
    std::string s = fileHeader("dictionary", tn + "/uniform", "time", ascii);
    if (!foundationDialect()) {
        // OpenFOAM v1912/v2412 Time::writeTimeDict: the value as a time
        // name of maxPrecision (3 - log10(SMALL) = 18) digits, the steps at
        // the write precision, a blank line after each entry.
        auto prec = [&](double x) {
            std::ostringstream os;
            os.precision(control_.writePrecision);
            os << x;
            return os.str();
        };
        const double dtv = deltaT > 0 ? deltaT : control_.deltaT;
        s += "value           " + timeName(t, control_.timeFormat, 18) + ";\n\n";
        s += "name            \"" + tn + "\";\n\n";
        s += "index           " + std::to_string(timeIndex) + ";\n\n";
        s += "deltaT          " + prec(dtv) + ";\n\n";
        s += "deltaT0         " + prec(deltaT0 > 0 ? deltaT0 : dtv) + ";\n";
        s += fileFooter();
        writeFileContents((fs::path(dataDir_) / tn / "uniform" / "time").string(), s, false);
        return;
    }
    // OpenFOAM 13/14 Time::writeTimeDict: beginTime first, the value as a
    // time name at maxPrecision (3 + digits10), a blank line after each entry.
    const bool foundation = foundationDialect();
    const char* sep = foundation ? ";\n\n" : ";\n";
    if (foundation) {
        std::string b;
        appendScalar(b, beginTimeState().set ? beginTimeState().value : startTimeDir(dataDir_, control_).value, 0);
        s += "beginTime       " + b + sep;
    }
    std::string v;
    if (foundation)
        v = timeName(t, control_.timeFormat, 3 + std::numeric_limits<double>::digits10);
    else
        appendScalar(v, t, 0);
    s += "value           " + v + sep;
    s += "name            \"" + tn + "\"" + sep;
    s += "index           " + std::to_string(timeIndex) + sep;
    std::string dt;
    appendScalar(dt, deltaT > 0 ? deltaT : control_.deltaT, 0);
    s += "deltaT          " + dt + sep;
    std::string dt0 = dt;
    if (deltaT0 > 0) {
        dt0.clear();
        appendScalar(dt0, deltaT0, 0);
    }
    s += "deltaT0         " + dt0 + ";\n";
    s += fileFooter();
    writeFileContents((fs::path(dataDir_) / tn / "uniform" / "time").string(), s, false);
}

void Case::purgeOldTimes() const {
    if (control_.purgeWrite <= 0) return;
    auto times = listTimes(dataDir_);
    std::vector<TimeDir> written;
    for (const auto& t : times)
        if (t.value > control_.startTime) written.push_back(t);
    const std::size_t keep = static_cast<std::size_t>(control_.purgeWrite);
    if (written.size() <= keep) return;
    for (std::size_t i = 0; i + keep < written.size(); ++i) {
        std::error_code ec;
        fs::remove_all(fs::path(dataDir_) / written[i].name, ec);
    }
}

void Case::writeParaViewStub() const {
    const fs::path d = fs::absolute(dir_).lexically_normal();
    std::string base = d.filename().string();
    if (base.empty()) base = d.parent_path().filename().string();
    const fs::path stub = fs::path(dir_) / (base + ".foam");
    std::error_code ec;
    if (fs::exists(stub, ec)) return;
    std::ofstream(stub.string()).flush();
}

}  // namespace vela::io
