// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamListTimes` and `vela foamListRegions`: OpenFOAM v1912's
// listing tools, as scripts use them ($(foamListTimes -latestTime),
// for region in $(foamListRegions solid)).
//
// foamListTimes selects like OpenFOAM's timeSelector with -constant and
// -withZero offered:
//  - the times are constant/ (when it exists) then every directory whose
//    name reads as a number, sorted by value;
//  - by default all are selected; -latestTime keeps only the last (never
//    constant/); -time <ranges> keeps the times in "a:b", ":b", "a:" ranges
//    and, for each single value, the nearest time; -latestTime adds the
//    last one to -time's;
//  - constant/ only with -constant; 0/ only with -withZero (always dropped
//    with -noZero), even when -latestTime or -time picked it;
//  - -processor lists processor0/'s times; -rm removes the selected time
//    directories (in every processor directory with -processor) instead
//    of listing them.
// foamListRegions prints the regions of constant/regionProperties, by
// region type in alphabetical order, or for the types given (an unknown
// type is reported on standard error).
#include "vela/utilities/foam_list.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <regex>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

struct Instant {
    double value;
    std::string name;
};

bool readNumber(const std::string& s, double& v) {
    if (s.empty()) return false;
    const char* b = s.data();
    const char* e = s.data() + s.size();
    if (*b == '+') ++b;
    auto r = std::from_chars(b, e, v);
    return r.ec == std::errc() && r.ptr == e;
}

std::vector<Instant> findTimes(const fs::path& dir) {
    std::vector<Instant> times;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_directory(ec)) continue;
        const std::string name = e.path().filename().string();
        double v = 0;
        if (readNumber(name, v)) times.push_back({v, name});
    }
    std::sort(times.begin(), times.end(), [](const Instant& a, const Instant& b) { return a.value < b.value; });
    if (fs::is_directory(dir / "constant", ec)) times.insert(times.begin(), Instant{0, "constant"});
    return times;
}

// OpenFOAM's timeSelector on `times`; `withZero` null when the tool does
// not offer -withZero (0/ then stays selected unless -noZero).
std::vector<Instant> select(const std::vector<Instant>& times, bool latest, const std::string* ranges, bool constant,
                            const bool* withZero, bool noZero) {
    if (times.empty()) return times;
    std::vector<bool> sel(times.size(), true);
    int constantIdx = -1, zeroIdx = -1, latestIdx = -1;
    for (std::size_t i = 0; i < times.size(); ++i) {
        if (times[i].name == "constant")
            constantIdx = static_cast<int>(i);
        else if (times[i].value == 0 && zeroIdx < 0)
            zeroIdx = static_cast<int>(i);
        if (constantIdx >= 0 && zeroIdx >= 0) break;
    }
    if (latest) {
        std::fill(sel.begin(), sel.end(), false);
        latestIdx = static_cast<int>(times.size()) - 1;
        if (latestIdx == constantIdx) latestIdx = -1;
    }
    if (ranges) {
        std::fill(sel.begin(), sel.end(), false);
        std::string r = *ranges;
        for (char& c : r)
            if (c == ',') c = ' ';
        std::size_t pos = 0;
        while (pos < r.size()) {
            while (pos < r.size() && std::isspace(static_cast<unsigned char>(r[pos]))) ++pos;
            std::size_t end = pos;
            while (end < r.size() && !std::isspace(static_cast<unsigned char>(r[end]))) ++end;
            if (end == pos) break;
            const std::string item = r.substr(pos, end - pos);
            pos = end;
            if (item == "none") continue;
            const auto colon = item.find(':');
            if (colon == std::string::npos) {
                double v = 0;
                if (!readNumber(item, v)) throw std::runtime_error("-time: cannot read '" + item + "'");
                int nearest = -1;
                double best = 1e300;
                for (std::size_t i = 0; i < times.size(); ++i) {
                    if (times[i].name == "constant") continue;
                    const double d = std::abs(times[i].value - v);
                    if (d < best) best = d, nearest = static_cast<int>(i);
                }
                if (nearest >= 0) sel[static_cast<std::size_t>(nearest)] = true;
            } else {
                const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                double lo = -1e300, hi = 1e300;
                if (!a.empty() && !readNumber(a, lo)) throw std::runtime_error("-time: cannot read '" + item + "'");
                if (!b.empty() && !readNumber(b, hi)) throw std::runtime_error("-time: cannot read '" + item + "'");
                for (std::size_t i = 0; i < times.size(); ++i)
                    if (times[i].name != "constant" && times[i].value >= lo && times[i].value <= hi) sel[i] = true;
            }
        }
    }
    if (latestIdx >= 0) sel[static_cast<std::size_t>(latestIdx)] = true;
    if (constantIdx >= 0) sel[static_cast<std::size_t>(constantIdx)] = constant;
    if (zeroIdx >= 0) {
        if (noZero)
            sel[static_cast<std::size_t>(zeroIdx)] = false;
        else if (withZero)
            sel[static_cast<std::size_t>(zeroIdx)] = *withZero;
    }
    std::vector<Instant> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (sel[i]) out.push_back(times[i]);
    return out;
}

bool isProcessorDir(const std::string& name) {
    if (name.rfind("processor", 0) != 0 || name.size() == 9) return false;
    return std::all_of(name.begin() + 9, name.end(),
                       [](char c) { return std::isdigit(static_cast<unsigned char>(c)); });
}

}  // namespace

int runFoamListTimes(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::optional<std::string> ranges;
        bool latest = false, constant = false, withZero = false, noZero = false, processor = false, rm = false,
             verbose = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamListTimes [-case <dir>] [-time <ranges>] [-latestTime] [-constant]\n"
                             "       [-withZero] [-noZero] [-processor] [-rm] [-verbose]\n"
                             "List the time directories of a case (or remove them with -rm), as OpenFOAM's\n"
                             "foamListTimes does.\n";
                return 0;
            } else if (s == "-case" && more) {
                caseDir = argv[++i];
            } else if (s == "-time" && more) {
                ranges = argv[++i];
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-constant") {
                constant = true;
            } else if (s == "-withZero") {
                withZero = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-processor") {
                processor = true;
            } else if (s == "-rm") {
                rm = true;
            } else if (s == "-verbose") {
                verbose = true;
            } else {
                io::refuse("foamListTimes", s + " is not supported");
            }
        }
        const fs::path root(caseDir);
        if (!fs::is_directory(root)) throw std::runtime_error("Case directory " + caseDir + " does not exist");
        std::vector<std::string> procDirs;
        if (processor) {
            std::error_code ec;
            for (const auto& e : fs::directory_iterator(root, ec))
                if (e.is_directory(ec) && isProcessorDir(e.path().filename().string()))
                    procDirs.push_back(e.path().filename().string());
            if (procDirs.empty()) throw std::runtime_error("No processor* directories found");
        }
        const std::vector<Instant> times = select(findTimes(processor ? root / "processor0" : root), latest,
                                                  ranges ? &*ranges : nullptr, constant, &withZero, noZero);
        if (!rm) {
            for (const Instant& t : times) std::cout << t.name << "\n";
            std::cout.flush();
            return 0;
        }
        const std::size_t n = times.size();
        if (verbose && (!processor || !procDirs.empty())) {
            if (processor)
                std::cerr << "Removing " << n << " times in " << procDirs.size() << " processor directories\n";
            else
                std::cerr << "Removing " << n << " time directories\n";
        }
        for (std::size_t k = n; k-- > 0;) {
            const std::string& name = times[k].name;
            if (verbose) std::cerr << "    rm " << name << " [" << (n - k) << '/' << n << "]\n";
            std::error_code ec;
            if (processor)
                for (const std::string& p : procDirs) fs::remove_all(root / p / name, ec);
            else
                fs::remove_all(root / name, ec);
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamListTimes):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

int runFoamListRegions(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::vector<std::string> types;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamListRegions [-case <dir>] [regionType ...]\n"
                             "List the regions of constant/regionProperties (of the given types), as\n"
                             "OpenFOAM's foamListRegions does.\n";
                return 0;
            } else if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("foamListRegions", s + " is not supported");
            } else {
                types.push_back(s);
            }
        }
        const fs::path file = fs::path(caseDir) / "constant" / "regionProperties";
        if (!io::fileExists(file.string())) throw std::runtime_error("Cannot find " + file.string());
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary(file.string(), po);
        // regions ( type (names...) type (names...) ... );
        std::map<std::string, std::vector<std::string>> byType;
        const io::TokenList& t = d.lookupStream("regions");
        std::size_t i = 0;
        auto expect = [&](char c) {
            if (i >= t.size() || !t[i].isPunct(c))
                throw std::runtime_error(file.string() + ": cannot read the regions list");
            ++i;
        };
        expect('(');
        while (i < t.size() && !t[i].isPunct(')')) {
            if (!t[i].isStringOrWord()) throw std::runtime_error(file.string() + ": cannot read the regions list");
            const std::string type = t[i++].text;
            expect('(');
            std::vector<std::string>& names = byType[type];
            names.clear();
            while (i < t.size() && !t[i].isPunct(')')) {
                if (!t[i].isStringOrWord()) throw std::runtime_error(file.string() + ": cannot read the regions list");
                names.push_back(t[i++].text);
            }
            expect(')');
        }
        expect(')');
        if (types.empty()) {
            for (const auto& [type, names] : byType)
                for (const std::string& n : names) std::cout << n << "\n";
        } else {
            std::vector<std::string> known;
            for (const std::string& ty : types) {
                if (byType.count(ty))
                    known.push_back(ty);
                else
                    std::cerr << "No region-type: " << ty << "\n";
            }
            for (const std::string& ty : known)
                for (const std::string& n : byType[ty]) std::cout << n << "\n";
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamListRegions):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

// ------------------------------------------------------------ patchSummary

namespace {

#include "patch_field_types.inc"

// The field classes patchSummary reads, in the order it prints them.
constexpr const char* kClasses[] = {
    "volScalarField",   "volVectorField",   "volSphericalTensorField",   "volSymmTensorField",   "volTensorField",
    "pointScalarField", "pointVectorField", "pointSphericalTensorField", "pointSymmTensorField", "pointTensorField"};
constexpr const char* kValueTypes[] = {"scalar", "vector", "sphericalTensor", "symmTensor", "tensor"};

int classIndex(const std::string& cls) {
    for (int i = 0; i < 10; ++i)
        if (cls == kClasses[i]) return i;
    return -1;
}

// Whether OpenFOAM constructs patch field type `t` for class `cls` with
// the libraries in `libs` loaded (else it reads it as "generic").
bool knownPatchFieldType(int cls, const std::string& t, unsigned libs) {
    const ClassTypes& ct = patchFieldTypes()[static_cast<std::size_t>(cls)];
    const std::string base(ct.base);
    std::size_t pos = 0;
    while (pos < base.size()) {
        std::size_t end = base.find(' ', pos);
        if (end == std::string::npos) end = base.size();
        if (base.compare(pos, end - pos, t) == 0 && end - pos == t.size()) return true;
        pos = end + 1;
    }
    for (const LibType& e : ct.extra)
        if (t == e.name) return (e.libs & libs) != 0;
    return false;
}

std::uint32_t hashString(const std::string& s) { return foamStringHash(s); }

}  // namespace

bool thermoToolsPatchType(const std::string& type) {
    static const std::set<std::string> thermoTools = {"compressible::alphatJayatillekeWallFunction",
                                                      "compressible::alphatWallFunction",
                                                      "compressible::thermalBaffle1D",
                                                      "compressible::thermalBaffle1D<hConstSolidThermoPhysics>",
                                                      "compressible::thermalBaffle1D<hPowerSolidThermoPhysics>",
                                                      "compressible::turbulentTemperatureCoupledBaffleMixed",
                                                      "compressible::turbulentTemperatureRadCoupledMixed",
                                                      "convectiveHeatTransfer",
                                                      "externalWallHeatFluxTemperature",
                                                      "fixedIncidentRadiation",
                                                      "humidityTemperatureCoupledMixed",
                                                      "lumpedMassWallTemperature",
                                                      "outletMachNumberPressure",
                                                      "outletMappedUniformInletHeatAddition",
                                                      "semiPermeableBaffleMassFraction",
                                                      "semiPermeableBaffleVelocity",
                                                      "sorptionWallFunction",
                                                      "totalFlowRateAdvectiveDiffusive",
                                                      "wallHeatTransfer"};
    return thermoTools.count(type) > 0;
}

bool anyLibraryPatchType(const std::string& cls, const std::string& type) {
    const int c = classIndex(cls);
    return c < 0 || knownPatchFieldType(c, type, ~0u);
}

LibraryPatchType libraryPatchType(const std::string& cls, const std::string& type,
                                  const std::vector<std::string>& libs) {
    const int c = classIndex(cls);
    if (c < 0) return LibraryPatchType::unknown;
    // lumpedPointMotion: its point patch field, and the libraries it links
    // (none of them defines patch fields).
    const auto isLumped = [](const std::string& l) {
        return l == "lumpedPointMotion" || l == "liblumpedPointMotion" || l == "liblumpedPointMotion.so";
    };
    if (std::any_of(libs.begin(), libs.end(), isLumped)) {
        if (cls.rfind("point", 0) == 0 && type == "lumpedPointDisplacement") return LibraryPatchType::library;
        std::vector<std::string> rest;
        for (const std::string& l : libs)
            if (!isLumped(l)) rest.push_back(l);
        return libraryPatchType(cls, type, rest);
    }
    // OpenFOAM v2412's decomposePar constructs more types than v1912's
    // tables (its own run-time tables, listed with generic patch fields
    // disallowed): they are handled as library types (their written forms
    // decoded, or refused).
    // OpenFOAM 13/14: uniformFixedValuePointPatchField is in libOpenFOAM
    // (written as value = f(t), then its Function1).
    if (io::foundationDialect() && cls.rfind("point", 0) == 0 && type == "uniformFixedValue")
        return LibraryPatchType::library;
    // Each from the ESI release whose linked libraries first hold it
    // (finiteVolume; point uniformFixedValue moved from fvMotionSolvers to
    // meshTools in v2206).
    if (!io::foundationDialect() && io::esiVersion() >= 2006) {
        static const std::map<std::string, int> volSince = {{"acousticWaveTransmissive", 2012},
                                                            {"electrostaticDeposition", 2112},
                                                            {"mappedMixed", 2012},
                                                            {"mappedMixedField", 2012},
                                                            {"prghPermeableAlphaTotalPressure", 2106},
                                                            {"turbulentDigitalFilterInlet", 2206},
                                                            {"uniformMixed", 2306},
                                                            {"permeableAlphaPressureInletOutletVelocity", 2412}};
        static const std::map<std::string, int> pointSince = {{"uniformFixedValue", 2206},
                                                              {"solidBodyMotionDisplacement", 2412}};
        const auto& since = cls.rfind("point", 0) == 0 ? pointSince : volSince;
        if (const auto it = since.find(type); it != since.end() && io::esiVersion() >= it->second)
            return LibraryPatchType::library;
    }
    // thermoTools (from v2206): its types are no longer in the turbulence
    // libraries.
    if (!io::foundationDialect() && io::esiVersion() >= 2206) {
        // v2412's thermoTools types: constructed only when a library that
        // is or links thermoTools is loaded; otherwise generic (v1912 had
        // them in the turbulence libraries that fieldFunctionObjects links).
        if (cls.rfind("point", 0) != 0 && thermoToolsPatchType(type)) {
            static const std::set<std::string> loaders = {"thermoTools",
                                                          "VoFphaseCompressibleTurbulenceModels",
                                                          "compressibleTwoPhaseMixtureTurbulenceModels",
                                                          "faOptions",
                                                          "helpTypes",
                                                          "mixing",
                                                          "pbePhaseModels",
                                                          "pbeTurbulenceModels",
                                                          "pdEulerianInterfacialModels",
                                                          "pdTurbulenceModels",
                                                          "populationBalance",
                                                          "quadratureApproximation",
                                                          "regionCoupling",
                                                          "thermalBaffleModels"};
            bool loaded = false;
            for (std::string lib : libs) {
                if (lib.rfind("lib", 0) == 0) lib = lib.substr(3);
                if (lib.size() > 3 && lib.compare(lib.size() - 3, 3, ".so") == 0) lib.resize(lib.size() - 3);
                loaded = loaded || loaders.count(lib) > 0;
            }
            if (loaded) return LibraryPatchType::library;
            const LibraryPatchType r = libraryPatchType(cls, "vela-no-such-type", libs);
            return r == LibraryPatchType::unknown ? r : LibraryPatchType::generic;
        }
        // atmosphericModels: its own types, and the turbulence libraries it
        // links; any other type it may bring (thermo, radiation) is unknown.
        const bool atm = std::any_of(libs.begin(), libs.end(), [](const std::string& l) {
            return l == "atmosphericModels" || l == "libatmosphericModels" || l == "libatmosphericModels.so";
        });
        if (atm && io::esiVersion() >= 2412) {
            static const std::set<std::string> atmTypes = {"atmAlphatkWallFunction",
                                                           "atmBoundaryLayerInletEpsilon",
                                                           "atmBoundaryLayerInletK",
                                                           "atmBoundaryLayerInletOmega",
                                                           "atmBoundaryLayerInletVelocity",
                                                           "atmEpsilonWallFunction",
                                                           "atmNutUWallFunction",
                                                           "atmNutWallFunction",
                                                           "atmNutkWallFunction",
                                                           "atmOmegaWallFunction",
                                                           "atmTurbulentHeatFluxTemperature"};
            if (cls.rfind("point", 0) != 0 && atmTypes.count(type)) return LibraryPatchType::library;
            std::vector<std::string> rest;
            for (const std::string& l : libs)
                if (l != "atmosphericModels" && l != "libatmosphericModels" && l != "libatmosphericModels.so")
                    rest.push_back(l);
            for (const char* l : {"turbulenceModels", "incompressibleTurbulenceModels", "compressibleTurbulenceModels"})
                rest.emplace_back(l);
            const LibraryPatchType r = libraryPatchType(cls, type, rest);
            return r == LibraryPatchType::generic ? LibraryPatchType::unknown : r;
        }
    }
    // OpenFOAM 13/14: atmosphericModels links (through fvModels) the
    // momentum and thermophysical transport libraries, whose patch types
    // decomposePar then constructs (others stay generic, as read). Any
    // other library is unknown.
    if (io::foundationDialect()) {
        const auto isAtm = [](const std::string& l) {
            return l == "atmosphericModels" || l == "libatmosphericModels" || l == "libatmosphericModels.so";
        };
        if (std::any_of(libs.begin(), libs.end(), isAtm)) {
            static const std::set<std::string> scalarTypes = {"atmBoundaryLayerInletEpsilon",
                                                              "atmBoundaryLayerInletK",
                                                              "compressible::alphatJayatillekeWallFunction",
                                                              "compressible::alphatWallFunction",
                                                              "compressible::thermalBaffle1D<eConstSolidThermoPhysics>",
                                                              "compressible::thermalBaffle1D<ePowerSolidThermoPhysics>",
                                                              "convectiveHeatTransfer",
                                                              "energyJump",
                                                              "epsilonWallFunction",
                                                              "externalCoupledTemperature",
                                                              "fWallFunction",
                                                              "fixedEnergy",
                                                              "fixedUnburntEnthalpy",
                                                              "gradientEnergy",
                                                              "gradientUnburntEnthalpy",
                                                              "kLowReWallFunction",
                                                              "kqRWallFunction",
                                                              "mixedEnergy",
                                                              "mixedUnburntEnthalpy",
                                                              "nutLowReWallFunction",
                                                              "nutURoughWallFunction",
                                                              "nutUSpaldingWallFunction",
                                                              "nutUWallFunction",
                                                              "nutkAtmRoughWallFunction",
                                                              "nutkRoughWallFunction",
                                                              "nutkWallFunction",
                                                              "omegaWallFunction",
                                                              "porousBafflePressure",
                                                              "totalFlowRateAdvectiveDiffusive",
                                                              "turbulentMixingLengthDissipationRateInlet",
                                                              "turbulentMixingLengthFrequencyInlet",
                                                              "v2WallFunction"};
            static const std::set<std::string> vectorTypes = {"atmBoundaryLayerInletVelocity", "fixedShearStress",
                                                              "kqRWallFunction"};
            const bool vol = cls.rfind("vol", 0) == 0;
            if (vol && (cls == "volScalarField"   ? scalarTypes
                        : cls == "volVectorField" ? vectorTypes
                                                  : std::set<std::string>{"kqRWallFunction"})
                           .count(type))
                return LibraryPatchType::library;
            std::vector<std::string> rest;
            for (const std::string& l : libs)
                if (!isAtm(l)) rest.push_back(l);
            return libraryPatchType(cls, type, rest);
        }
    }
    if (knownPatchFieldType(c, type, 0)) return LibraryPatchType::builtIn;
    // OpenFOAM 13's atmosphericModels: its own types, and the momentum and
    // thermophysical transport types it links.
    if (io::foundationDialect() && std::any_of(libs.begin(), libs.end(), [](const std::string& l) {
            return l == "atmosphericModels" || l == "libatmosphericModels" || l == "libatmosphericModels.so";
        })) {
        static const std::set<std::string> atmTypes = {"atmBoundaryLayerInletEpsilon", "atmBoundaryLayerInletK",
                                                       "atmBoundaryLayerInletVelocity", "nutkAtmRoughWallFunction"};
        if (cls.rfind("point", 0) != 0 && atmTypes.count(type)) return LibraryPatchType::library;
        std::vector<std::string> rest;
        for (const std::string& l : libs)
            if (l != "atmosphericModels" && l != "libatmosphericModels" && l != "libatmosphericModels.so")
                rest.push_back(l);
        for (const char* l : {"turbulenceModels", "incompressibleTurbulenceModels", "compressibleTurbulenceModels"})
            rest.emplace_back(l);
        const LibraryPatchType r = libraryPatchType(cls, type, rest);
        return r == LibraryPatchType::generic ? LibraryPatchType::unknown : r;
    }
    // Libraries defining no patch fields.
    static const std::set<std::string> none = {"fusedFiniteVolume",
                                               "fusedTurbulenceModels",
                                               "sampling",
                                               "forces",
                                               "utilityFunctionObjects",
                                               "solverFunctionObjects",
                                               "randomProcessesFunctionObjects",
                                               "meshTools",
                                               "finiteVolume",
                                               "sixDoFRigidBodyState",
                                               "lagrangian",
                                               "dynamicMesh"};
    unsigned bits = 0;
    bool unknownLib = false;
    for (std::string lib : libs) {
        if (lib.rfind("lib", 0) == 0) lib = lib.substr(3);
        if (lib.size() > 3 && lib.compare(lib.size() - 3, 3, ".so") == 0) lib.resize(lib.size() - 3);
        bool found = none.count(lib) > 0;
        for (std::size_t i = 0; i < std::size(kLibs); ++i)
            if (lib == kLibs[i]) bits |= 1u << i, found = true;
        for (const char* n : kNoBcLibs)
            if (lib == n) found = true;
        if (!found) unknownLib = true;
    }
    if (knownPatchFieldType(c, type, bits)) return LibraryPatchType::library;
    return unknownLib ? LibraryPatchType::unknown : LibraryPatchType::generic;
}

namespace {

// OpenFOAM's HashTable<labelList> of patch groups (polyBoundaryMesh::
// groupPatchIDs): 16 buckets, doubled once more than 0.8 full, new keys at
// the head of their bucket. Returns the groups in iteration order.
std::vector<std::pair<std::string, std::vector<int>>> groupPatchIDs(
    const std::vector<io::PatchInfo>& patches, const std::vector<std::vector<std::string>>& groups) {
    std::map<std::string, std::vector<int>> ids;
    std::vector<std::vector<std::string>> table(16);
    std::size_t size = 0;
    auto bucket = [&](const std::string& key) { return hashString(key) & (table.size() - 1); };
    for (std::size_t p = 0; p < patches.size(); ++p) {
        for (const std::string& g : groups[p]) {
            auto it = ids.find(g);
            if (it != ids.end()) {
                it->second.push_back(static_cast<int>(p));
                continue;
            }
            ids[g] = {static_cast<int>(p)};
            auto& chain = table[bucket(g)];
            chain.insert(chain.begin(), g);
            if (static_cast<double>(++size) / static_cast<double>(table.size()) > 0.8) {
                std::vector<std::vector<std::string>> old(table.size() * 2);
                old.swap(table);
                for (const auto& ch : old)
                    for (const std::string& key : ch) {
                        auto& to = table[bucket(key)];
                        to.insert(to.begin(), key);
                    }
            }
        }
    }
    for (const io::PatchInfo& p : patches) ids.erase(p.name);
    std::vector<std::pair<std::string, std::vector<int>>> out;
    for (const auto& ch : table)
        for (const std::string& key : ch)
            if (ids.count(key)) out.emplace_back(key, ids[key]);
    return out;
}

// Patch types that are OpenFOAM point constraints (pointPatch::
// constraintType), and the constraint a point patch field type implements.
std::string pointPatchConstraint(const std::string& patchType) {
    static const std::set<std::string> c = {"wedge",     "symmetryPlane",   "symmetry",
                                            "processor", "processorCyclic", "empty",
                                            "cyclic",    "cyclicSlip",      "nonuniformTransformCyclic",
                                            "cyclicAMI", "cyclicACMI"};
    return c.count(patchType) ? patchType : std::string();
}
std::string pointFieldConstraint(const std::string& t) {
    if (t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic") return "cyclic";
    if (t == "wedge" || t == "symmetryPlane" || t == "symmetry" || t == "processor" || t == "processorCyclic" ||
        t == "empty" || t == "cyclicAMI" || t == "cyclicACMI")
        return t;
    return "";
}

// The patch types a constraint patch field type can be constructed on (its
// constructor checks or casts the patch type); empty for other types.
std::set<std::string> constraintPatchTypes(const std::string& t) {
    static const std::set<std::string> cyclic = {"cyclic", "cyclicSlip", "nonuniformTransformCyclic"};
    static const std::set<std::string> ami = {"cyclicAMI", "cyclicPeriodicAMI"};
    if (t == "cyclic" || t == "fan" || t == "fixedJump" || t == "uniformJump") return cyclic;
    if (t == "cyclicAMI" || t == "fixedJumpAMI" || t == "uniformJumpAMI") return ami;
    if (t == "processor") return {"processor", "processorCyclic"};
    if (t == "empty" || t == "wedge" || t == "symmetry" || t == "symmetryPlane" || t == "cyclicSlip" ||
        t == "nonuniformTransformCyclic" || t == "cyclicACMI" || t == "cyclicPeriodicAMI" || t == "processorCyclic")
        return {t};
    return {};
}

struct SummaryField {
    int cls;
    std::string name;
    std::vector<std::string> types;  // per patch
};

}  // namespace

int runPatchSummary(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", region;
        std::optional<std::string> ranges;
        bool latest = false, constant = false, noZero = false, expand = false, parallel = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela patchSummary [-case <dir>] [-region <name>] [-time <ranges>] [-latestTime]\n"
                             "       [-constant] [-noZero] [-expand] [-parallel]\n"
                             "Print the boundary condition type of every field on every patch (patches with\n"
                             "the same types combined), as OpenFOAM's patchSummary does.\n";
                return 0;
            } else if (s == "-case" && more) {
                caseDir = argv[++i];
            } else if (s == "-region" && more) {
                region = argv[++i];
            } else if (s == "-time" && more) {
                ranges = argv[++i];
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-constant") {
                constant = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-expand") {
                expand = true;
            } else if (s == "-parallel") {
                parallel = true;
            } else {
                io::refuse("patchSummary", s + " is not supported");
            }
        }
        const fs::path root(caseDir);
        if (!fs::is_directory(root)) throw std::runtime_error("Case directory " + caseDir + " does not exist");
        // In parallel only the master's (processor0's) summary is printed.
        const fs::path base = parallel ? root / "processor0" : root;
        if (parallel && !fs::is_directory(base)) throw std::runtime_error("No processor0 directory in " + caseDir);

        // Libraries the case loads add patch field types.
        unsigned libs = 0;
        {
            io::ParseOptions po;
            po.caseDir = caseDir;
            io::Dictionary cd;
            try {
                cd = io::readDictionary((root / "system" / "controlDict").string(), po);
            } catch (const io::UnsupportedError&) {
                throw;
            } catch (const std::exception& e) {
                io::refuse("patchSummary", std::string("cannot read system/controlDict: ") + e.what());
            }
            if (cd.found("libs")) {
                for (const io::Token& t : cd.lookupStream("libs")) {
                    if (t.isPunct()) continue;
                    if (!t.isStringOrWord()) io::refuse("patchSummary", "cannot read the controlDict libs entry");
                    std::string lib = t.text;
                    if (lib.rfind("lib", 0) == 0) lib = lib.substr(3);
                    if (lib.size() > 3 && lib.compare(lib.size() - 3, 3, ".so") == 0) lib.resize(lib.size() - 3);
                    bool found = false;
                    for (std::size_t i = 0; i < std::size(kLibs); ++i)
                        if (lib == kLibs[i]) libs |= 1u << i, found = true;
                    for (const char* n : kNoBcLibs)
                        if (lib == n) found = true;
                    if (!found)
                        io::refuse("patchSummary",
                                   "the patch field types of library " + t.text + " (controlDict libs) are not known");
                }
            }
        }

        std::vector<Instant> times =
            select(findTimes(base), latest, ranges ? &*ranges : nullptr, constant, nullptr, noZero);
        std::cout << "Create time\n\n";
        if (times.empty()) {
            std::cout << "--> FOAM Warning : \n"
                         "    From function static Foam::instantList Foam::timeSelector::select0(Foam::Time&, const "
                         "Foam::argList&)\n"
                         "    in file db/Time/timeSelector.C at line 258\n"
                         "    No time specified or available, selecting 'constant'\n";
            times.push_back(Instant{0, "constant"});
        }
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        for (const Instant& t : times)
            if (t.name != "constant" && fs::exists(base / t.name / regionPath / "polyMesh"))
                io::refuse("patchSummary", "meshes that change with time (" + t.name + "/polyMesh) are not supported");
        std::cout << "Create mesh " << (region.empty() ? "" : region + " ") << "for time = " << times[0].name << "\n\n";
        // The fvMesh OpenFOAM creates reads the region's schemes and solution.
        for (const char* f : {"fvSchemes", "fvSolution"})
            if (!io::fileExists((root / "system" / regionPath / f).string()))
                throw std::runtime_error("cannot find file " + (root / "system" / regionPath / f).string());
        const std::vector<io::PatchInfo> patches =
            io::readBoundary((base / "constant" / regionPath / "polyMesh").string());
        // Patch groups as OpenFOAM's polyPatch has them: inGroups, plus the
        // type of constraint and wall patches.
        std::vector<std::vector<std::string>> groups(patches.size());
        for (std::size_t p = 0; p < patches.size(); ++p) {
            const io::PatchInfo& pi = patches[p];
            if (pi.dict.found("inGroups")) groups[p] = pi.dict.get<std::vector<std::string>>("inGroups");
            const bool auto_ = pi.type == "wall" || !pointPatchConstraint(pi.type).empty();
            if (auto_ && std::find(groups[p].begin(), groups[p].end(), pi.type) == groups[p].end())
                groups[p].push_back(pi.type);
        }
        // Patch types OpenFOAM does not know become genericPatch.
        std::vector<std::string> patchTypes;
        for (const io::PatchInfo& pi : patches) {
            static const std::set<std::string> known = {"cyclic",
                                                        "cyclicACMI",
                                                        "cyclicAMI",
                                                        "cyclicPeriodicAMI",
                                                        "cyclicSlip",
                                                        "empty",
                                                        "genericPatch",
                                                        "mappedPatch",
                                                        "mappedWall",
                                                        "mappedWallVariableThickness",
                                                        "nonuniformTransformCyclic",
                                                        "oldCyclic",
                                                        "patch",
                                                        "processor",
                                                        "processorCyclic",
                                                        "symmetry",
                                                        "symmetryPlane",
                                                        "wall",
                                                        "wedge"};
            const bool ok = known.count(pi.type) || (pi.type == "overset" && (libs & 1u));
            patchTypes.push_back(ok ? pi.type : "genericPatch");
        }
        std::vector<io::PatchInfo> lookupPatches = patches;
        for (std::size_t p = 0; p < patches.size(); ++p) lookupPatches[p].groups = groups[p];
        const auto groupIDs = groupPatchIDs(patches, groups);

        for (const Instant& t : times) {
            std::cout << "Time = " << t.name << "\n\n";
            const fs::path dir = base / t.name / regionPath;
            std::vector<std::string> names;
            std::error_code ec;
            // In directory order, as OpenFOAM's IOobjectList reads the
            // headers (and warns about files without one).
            for (const auto& e : fs::directory_iterator(dir, ec)) {
                std::string n = e.path().filename().string();
                if (!validFileName(n) || isBackup(n) || !e.is_regular_file(ec)) continue;
                if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0) n.resize(n.size() - 3);
                if (!checkHeader("patchSummary", dir / n, t.name + (region.empty() ? "" : "/" + region), n)) continue;
                names.push_back(n);
            }
            std::sort(names.begin(), names.end());
            names.erase(std::unique(names.begin(), names.end()), names.end());
            std::cout << "Valid fields:\n";
            std::vector<SummaryField> fields;
            for (const std::string& n : names) {
                const std::string path = (dir / n).string();
                const int cls = classIndex(fieldClass(path));
                if (cls < 0) continue;
                io::ParseOptions po;
                po.caseDir = base.string();
                const io::FieldData f = io::readField(path, &lookupPatches, nullptr, -1, po);
                SummaryField sf{cls, n, {}};
                for (std::size_t p = 0; p < patches.size(); ++p) {
                    const io::PatchFieldData& pd = f.patches[p];
                    const std::string& ptype = patchTypes[p];
                    std::string type = knownPatchFieldType(cls, pd.type, libs) ? pd.type : "generic";
                    const bool patchTypeMatches = pd.dict.getOrDefault<std::string>("patchType", "") == ptype;
                    if (!patchTypeMatches) {
                        if (cls < 5) {
                            if (knownPatchFieldType(cls, ptype, libs) && ptype != type)
                                io::refuse("patchSummary", path + ": patch " + pd.name + " of type " + ptype +
                                                               " has inconsistent condition " + pd.type +
                                                               " (OpenFOAM stops)");
                        } else if (pointFieldConstraint(type) != pointPatchConstraint(ptype)) {
                            if (!knownPatchFieldType(cls, ptype, libs))
                                io::refuse("patchSummary", path + ": patch " + pd.name + " of type " + ptype +
                                                               " has inconsistent condition " + pd.type +
                                                               " (OpenFOAM stops)");
                            type = ptype;
                        }
                    }
                    if (cls < 5 && type == "generic" && !pd.dict.found("value"))
                        io::refuse("patchSummary", path + ": patch " + pd.name + ": condition " + pd.type +
                                                       " is not known and has no value (OpenFOAM stops)");
                    if (cls < 5 && type != "generic") {
                        const std::set<std::string> on = constraintPatchTypes(type);
                        if (!on.empty() && !on.count(ptype))
                            io::refuse("patchSummary", path + ": patch " + pd.name + " of type " + ptype +
                                                           " cannot have condition " + type + " (OpenFOAM stops)");
                        if (type.find("WallFunction") != std::string::npos && ptype != "wall" && ptype != "mappedWall")
                            io::refuse("patchSummary", path + ": wall function " + type + " on patch " + pd.name +
                                                           " of type " + ptype + " (OpenFOAM stops)");
                    }
                    if (type == "turbulentDFSEMInlet" &&
                        !fs::is_directory(base / "constant" / regionPath / "boundaryData" / pd.name))
                        io::refuse("patchSummary", path + ": turbulentDFSEMInlet on patch " + pd.name +
                                                       " needs constant/boundaryData/" + pd.name + " (OpenFOAM stops)");
                    sf.types.push_back(type);
                }
                std::cout << "    " << kClasses[cls] << "\t" << n << "\n";
                fields.push_back(std::move(sf));
            }
            std::cout << "\n";
            std::stable_sort(fields.begin(), fields.end(),
                             [](const SummaryField& a, const SummaryField& b) { return a.cls < b.cls; });
            auto output = [&](std::size_t p) {
                for (const SummaryField& f : fields)
                    std::cout << "    " << kValueTypes[f.cls % 5] << "\t\t" << f.name << "\t\t" << f.types[p] << "\n";
            };
            auto header = [&](std::size_t p) { std::cout << patchTypes[p] << "\t: " << patches[p].name << "\n"; };
            if (expand) {
                for (std::size_t p = 0; p < patches.size(); ++p) {
                    header(p);
                    output(p);
                    std::cout << "\n";
                }
                continue;
            }
            std::vector<std::map<std::string, std::string>> fieldToTypes;
            std::vector<std::vector<int>> groupToPatches;
            for (std::size_t p = 0; p < patches.size(); ++p) {
                std::map<std::string, std::string> m;
                for (const SummaryField& f : fields) m.emplace(f.name, f.types[p]);
                auto it = std::find(fieldToTypes.begin(), fieldToTypes.end(), m);
                if (it == fieldToTypes.end()) {
                    fieldToTypes.push_back(std::move(m));
                    groupToPatches.push_back({static_cast<int>(p)});
                } else {
                    groupToPatches[static_cast<std::size_t>(it - fieldToTypes.begin())].push_back(static_cast<int>(p));
                }
            }
            for (const std::vector<int>& ids : groupToPatches) {
                if (ids.size() > 1) {
                    // polyBoundaryMesh::matchGroups
                    std::set<int> nonGroup(ids.begin(), ids.end());
                    std::vector<std::string> matched;
                    for (const auto& [g, members] : groupIDs) {
                        const std::set<int> gs(members.begin(), members.end());
                        std::set<int> rest = nonGroup;
                        std::size_t n = 0;
                        for (int m : gs) n += rest.erase(m);
                        if (n == gs.size()) {
                            matched.push_back(g);
                            nonGroup.swap(rest);
                        } else if (n == 0) {
                            nonGroup.swap(rest);
                        }
                    }
                    for (int p : nonGroup) header(static_cast<std::size_t>(p));
                    for (const std::string& g : matched) std::cout << "group\t: " << g << "\n";
                    output(static_cast<std::size_t>(ids[0]));
                    std::cout << "\n";
                } else {
                    header(static_cast<std::size_t>(ids[0]));
                    output(static_cast<std::size_t>(ids[0]));
                    std::cout << "\n";
                }
            }
        }
        std::cout << "End\n\n";
        if (parallel) std::cout << "Finalising parallel run\n";
        std::cout.flush();
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela patchSummary):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
