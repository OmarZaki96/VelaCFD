// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setExprFields`: OpenFOAM v1912's setExprFields in its dictionary
// form. For every selected time (all times including 0 unless -time,
// -latestTime or -noZero say otherwise) and every entry of the
// `expressions` list of system/setExprFieldsDict (or -dict), the
// expression is evaluated as a volume field (see vol_expr.cpp) and written
// to `field`:
//  - without a condition, the cell values and the patch values of
//    assignable patch types (calculated, inletOutlet, fixedFluxPressure; value-less
//    types write none) take the result; fixedValue, mixed and the other
//    types that ignore assignment keep their values;
//  - with a (logical) condition, only the cells where it holds are set and
//    the patches are written as read;
//  - `create yes` makes a new field: zero, calculated patches (constraint
//    patches keep their type), dimensionless unless `dimension` is given.
//    `dimension` also replaces an existing field's dimensions.
// Existing fields are written in the form OpenFOAM writes them back.
//
// Refused: the command-line form (-field/-expression/...), -region,
// correctResultBoundaryFields, stored/delayed variables and global scopes,
// coupled patches, polyMesh in time directories, controlDict libs, patch
// types whose assignment is not decoded, and expressions whose patch values
// OpenFOAM leaves uninitialised when they would be written.
#include "vela/utilities/set_expr_fields.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/geometry.hpp"
#include "vol_expr.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "setExprFields";

bool isCoupled(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "processor" ||
           t == "processorCyclic" || t == "cyclicPeriodicAMI" || t == "cyclicRepeatAMI" || t == "nonConformalCyclic";
}

// Patch types whose operator= takes the assigned values (and that write
// them as their value).
const std::set<std::string>& assignedTypes() {
    // inletOutlet: valueFraction*inletValue + (1 - valueFraction)*assigned
    // with the valueFraction 0 a read field has.
    static const std::set<std::string> s = {"calculated", "fixedFluxPressure", "fixedFluxExtrapolatedPressure",
                                            "inletOutlet", "uniformInletOutlet"};
    return s;
}

// Patch types derived from fixedValue, mixed, directionMixed or slip: their
// operator= does nothing.
const std::set<std::string>& keptTypes() {
    static const std::set<std::string> s = {"fixedValue",
                                            "uniformFixedValue",
                                            "outletInlet",
                                            "mixed",
                                            "directionMixed",
                                            "slip",
                                            "partialSlip",
                                            "fixedNormalSlip",
                                            "noSlip",
                                            "movingWallVelocity",
                                            "rotatingWallVelocity",
                                            "flowRateInletVelocity",
                                            "totalPressure",
                                            "uniformTotalPressure",
                                            "prghPressure",
                                            "prghTotalPressure",
                                            "totalTemperature",
                                            "fixedMean",
                                            "turbulentInlet",
                                            "advective",
                                            "waveTransmissive",
                                            "variableHeightFlowRateInletVelocity",
                                            "variableHeightFlowRate",
                                            "outletPhaseMeanVelocity",
                                            "freestreamVelocity",
                                            "freestreamPressure",
                                            "supersonicFreestream",
                                            "SRFVelocity",
                                            "interstitialInletVelocity",
                                            "mapped",
                                            "prghTotalHydrostaticPressure",
                                            "fanPressure"};
    return s;
}

// Value-less types that are fine either way.
bool writesNoValue(const io::PatchFieldData& pd) { return !pd.hasValue; }

std::string textOf(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() != 1 || !(t[0].isWord() || t[0].isString() || t[0].type == io::Token::Type::Verbatim))
        throw std::runtime_error(d.path() + ": " + key + " is not a string");
    return t[0].text;
}

bool switchOf(const io::Dictionary& d, const std::string& key, bool def) {
    if (!d.found(key)) return def;
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() == 1) {
        const std::string& v = t[0].text;
        if (v == "true" || v == "on" || v == "yes" || v == "y" || v == "t") return true;
        if (v == "false" || v == "off" || v == "no" || v == "n" || v == "f" || v == "none") return false;
        if (t[0].isNumber()) return t[0].number() != 0;
    }
    throw std::runtime_error(d.path() + ": " + key + " is not a switch");
}

const char* className(expr::Kind k) { return k == expr::Kind::vector ? "volVectorField" : "volScalarField"; }

struct Item {
    std::string name;
    io::Dictionary dict;
};

std::vector<Item> expressionItems(const io::Dictionary& top, const std::string& path, const io::ParseOptions& opts) {
    const io::TokenList& t = top.lookupStream("expressions");
    std::vector<Item> out;
    std::size_t i = 0;
    if (i < t.size() && t[i].isLabel()) ++i;
    if (i >= t.size() || !t[i].isPunct('('))
        throw std::runtime_error(path + ": expressions must be a list ( name { ... } ... )");
    for (++i; i < t.size() && !t[i].isPunct(')');) {
        if (!t[i].isWord() || i + 1 >= t.size() || !t[i + 1].isPunct('{')) {
            // Non-dictionary entries are skipped with a message.
            std::cout << "Ignore non-dictionary entry: " << t[i].toString() << "\n";
            while (i < t.size() && !t[i].isPunct(';') && !t[i].isPunct(')')) ++i;
            if (i < t.size() && t[i].isPunct(';')) ++i;
            continue;
        }
        Item it;
        it.name = t[i].text;
        std::string body;
        int depth = 0;
        for (i += 1; i < t.size(); ++i) {
            if (t[i].isPunct('{') && depth++ == 0) continue;
            if (t[i].isPunct('}') && --depth == 0) break;
            body += t[i].toString() + " ";
        }
        ++i;
        it.dict = io::parseDictionary(body, path, opts);
        it.dict.setName(it.name);
        out.push_back(std::move(it));
    }
    return out;
}

}  // namespace

int runSetExprFields(const std::vector<std::string>& argv) {
    std::string caseDir = ".", ranges, dictArg;
    bool dryRun = false, latest = false, noZero = false, haveTime = false, verbose = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictArg = argv[++i];
            } else if (s == "-dry-run") {
                dryRun = true;
            } else if (s == "-verbose") {
                verbose = true;
            } else if (s == "-no-variable-cache" || s == "-no-variable-caching") {
                // Variables are evaluated once per expression either way.
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-time" && i + 1 < argv.size()) {
                ranges = argv[++i];
                haveTime = true;
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-field" || s == "-expression" || s == "-condition" || s == "-dimension" ||
                       s == "-create" || s == "-keepPatches" || s == "-value-patches" || s == "-dummy-phi" ||
                       s == "-debug-parser") {
                io::refuse(kTool, s + " (the command-line form)");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setExprFields [-case <dir>] [-dict <file>] [-dry-run] [-time <ranges>]\n"
                             "                          [-latestTime] [-noZero]\n";
                return 0;
            } else {
                throw std::runtime_error("setExprFields: unknown argument " + s);
            }
        }
        (void)verbose;
        io::Case c(caseDir);
        const io::WriteOptions wo = c.control().writeOptions();
        const int precision = wo.precision > 0 ? wo.precision : 6;
        refuseControlDictLibs(caseDir, kTool, c.parseOptions());
        std::cout.precision(precision);

        const std::vector<io::TimeDir> all = io::listTimes(caseDir);
        std::vector<io::TimeDir> times;
        if (latest || haveTime) {
            if (haveTime) times = selectTimeRanges(all, ranges);
            if (latest && !all.empty() && std::none_of(times.begin(), times.end(), [&](const io::TimeDir& t) {
                    return t.name == all.back().name;
                }))
                times.push_back(all.back());
            std::sort(times.begin(), times.end(),
                      [](const io::TimeDir& a, const io::TimeDir& b) { return a.value < b.value; });
        } else {
            times = all;
        }
        if (noZero)
            times.erase(std::remove_if(times.begin(), times.end(), [](const io::TimeDir& t) { return t.value == 0; }),
                        times.end());
        if (times.empty()) throw std::runtime_error("setExprFields: No times selected.");
        for (const io::TimeDir& t : times)
            if (fs::exists(fs::path(caseDir) / t.name / "polyMesh"))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");

        std::cout << "Create time\n\nCreate mesh for time = " << times.front().name << "\n\n";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupled(p.type)) io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");
        const MeshGeometry geom = computeGeometry(mesh);
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        const std::size_t nC = static_cast<std::size_t>(mesh.nCells);
        // Boundary face centres, which pos() modifies in place (vol_expr.hpp).
        std::vector<std::vector<double>> faceCentres;
        for (const Patch& p : mesh.patches) {
            std::vector<double> v;
            if (p.type != "empty")
                for (label i = 0; i < p.size; ++i) {
                    const Vec3& c = geom.faceCentres[static_cast<std::size_t>(p.start + i)];
                    v.insert(v.end(), {c.x, c.y, c.z});
                }
            faceCentres.push_back(std::move(v));
        }

        const std::string dictPath = dictArg.empty() ? caseDir + "/system/setExprFieldsDict" : dictArg;
        const io::Dictionary top = io::readDictionary(dictPath, c.parseOptions());
        const std::vector<Item> items = expressionItems(top, dictPath, c.parseOptions());

        for (const io::TimeDir& t : times) {
            std::cout << "\nTime = " << t.name << "\n";
            for (const Item& item : items) {
                const io::Dictionary& d = item.dict;
                for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "aliases"})
                    if (d.found(k)) io::refuse(kTool, std::string(k) + " in " + item.name);
                const bool create = switchOf(d, "create", false);
                const bool keepPatches = switchOf(d, "keepPatches", false);
                if (create && keepPatches)
                    throw std::runtime_error(dictPath + ": Cannot specify both 'create' and 'keepPatches'");
                if (switchOf(d, "correctResultBoundaryFields", false)) io::refuse(kTool, "correctResultBoundaryFields");
                const std::string fieldName = textOf(d, "field");
                const std::string expression =
                    expr::expandExpression(textOf(d, "expression"), d, nullptr, precision, kTool);
                std::string condition;
                if (d.found("condition"))
                    condition = expr::expandExpression(textOf(d, "condition"), d, nullptr, precision, kTool);
                const bool useDimension = d.found("dimension");
                io::DimensionSet dims;
                if (useDimension) {
                    io::TokenStream ts(d.lookupStream("dimension"), dictPath + "/dimension");
                    for (const io::Token& tok : d.lookupStream("dimension"))
                        if (tok.isWord()) io::refuse(kTool, "unit names in dimension");
                    dims = io::readDimensions(ts);
                }

                const std::string path = caseDir + "/" + t.name + "/" + fieldName;
                std::string oldType;
                if (create) {
                    std::cout << "Set new field: " << fieldName;
                } else {
                    oldType = fs::exists(path) ? fieldClass(path) : "";
                    if (oldType.empty())
                        throw std::runtime_error("Field " + fieldName +
                                                 " is  IOobject. Seems that it does not exist. Use 'create'");
                    std::cout << "Modify field: " << fieldName << " (type " << oldType << ")";
                }
                std::cout << " time=" << t.name << "\nExpression:\n>>>>\n"
                          << expression << "\n<<<<\nCondition:\n>>>>\n"
                          << condition << "\n<<<<\n";
                if (keepPatches) std::cout << "Keeping patches unaltered\n";
                std::cout << "\n";

                expr::VolContext ctx;
                ctx.mesh = &mesh;
                ctx.geom = &geom;
                ctx.time = t.value;
                ctx.precision = precision;
                ctx.tool = kTool;
                ctx.faceCentres = &faceCentres;
                expr::VolDriver driver(ctx);
                driver.addVariables(expr::variableStrings(d, nullptr, precision, kTool));

                std::vector<double> cond;
                const bool haveCondition = !condition.empty() && condition != "true";
                if (haveCondition) {
                    const expr::VolValue cv = driver.parse(condition);
                    if (cv.kind != expr::Kind::logical)
                        throw std::runtime_error(" condition: " + condition +
                                                 " does not evaluate to a logical expression: " + className(cv.kind));
                    cond = cv.cells;
                }
                const expr::VolValue result = driver.parse(expression);
                const std::string resultType =
                    result.kind == expr::Kind::logical ? "volLogicalField" : className(result.kind);
                if (create && result.kind == expr::Kind::logical)
                    throw std::runtime_error("Expression evaluates to an unsupported type: volLogicalField");
                if (!create && resultType != oldType)
                    throw std::runtime_error("Inconsistent types: " + fieldName + " is  " + oldType +
                                             " but the expression evaluates to " + resultType);
                std::cout << "Dispatch ... " << resultType << "\nsetField(" << fieldName << "): " << resultType << "\n";
                const int nc = result.nc();

                io::FieldData f;
                std::vector<double> original;
                if (create) {
                    f.name = fieldName;
                    f.className = resultType;
                    f.nComponents = nc;
                    f.dimensions = dims;
                    f.internal.assign(nC * static_cast<std::size_t>(nc), 0.0);
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                        const Patch& mp = mesh.patches[p];
                        io::PatchFieldData pd;
                        pd.name = mp.name;
                        if (mp.type == "empty" || mp.type == "symmetryPlane" || mp.type == "symmetry" ||
                            mp.type == "wedge") {
                            pd.type = mp.type;
                        } else if (mp.type == "patch" || mp.type == "wall" || mp.type == "mappedPatch" ||
                                   mp.type == "mappedWall") {
                            pd.type = "calculated";
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value.assign(static_cast<std::size_t>(mp.size) * nc, 0.0);
                        } else {
                            io::refuse(kTool, "creating a field on patch " + mp.name + " of type " + mp.type);
                        }
                        pd.dict.setText("type", pd.type);
                        f.patches.push_back(std::move(pd));
                    }
                } else {
                    f = io::readField(path, &extras.patches, &sizes, mesh.nCells, c.parseOptions());
                    original = f.internalValues(nC);
                    f.internal = original;
                    rewritePatchesAsRead(f, original, nc, mesh, wo, path, kTool, fieldName);
                }
                f.internalUniform = false;

                std::size_t setCells = 0;
                if (!haveCondition) {
                    f.internal = result.cells;
                    setCells = nC;
                    for (std::size_t p = 0; p < f.patches.size(); ++p) {
                        io::PatchFieldData& pd = f.patches[p];
                        const Patch& mp = mesh.patches[p];
                        if (mp.type == "empty" || mp.size == 0) continue;
                        const bool assigned = create ? pd.type == "calculated" : assignedTypes().count(pd.type) > 0;
                        if (assigned) {
                            if (!result.known[p])
                                io::refuse(kTool, "patch " + mp.name +
                                                      ": the expression leaves its values uninitialised (vol())");
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value = result.patches[p];
                            if (pd.valueInPlace)
                                pd.dict.setText("value", entryText(pd.value, nc, nc == 1 ? "scalar" : "vector", wo));
                        } else if (!create && !keptTypes().count(pd.type) && !writesNoValue(pd)) {
                            io::refuse(kTool, "patch " + mp.name + " of type " + pd.type +
                                                  " (how OpenFOAM assigns it is not decoded)");
                        }
                    }
                } else {
                    for (std::size_t i = 0; i < nC; ++i)
                        if (0.5 < std::fabs(cond[i])) {
                            for (int k = 0; k < nc; ++k) f.internal[i * nc + k] = result.cells[i * nc + k];
                            ++setCells;
                        }
                }
                if (setCells == nC)
                    std::cout << "Set all ";
                else
                    std::cout << "Set " << setCells << " of ";
                std::cout << nC << " cells\n";
                if (useDimension) {
                    f.dimensions = dims;
                    std::cout << "Setting dimension to [";
                    for (std::size_t k = 0; k < dims.exponents.size(); ++k)
                        std::cout << (k ? " " : "") << dims.exponents[k];
                    std::cout << "]\n";
                }
                if (dryRun) {
                    std::cout << "(dry-run): Writing to " << fieldName << "\n";
                } else {
                    std::cout << "Writing to " << fieldName << "\n";
                    io::writeField(path, f, t.name, wo);
                }
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setExprFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
