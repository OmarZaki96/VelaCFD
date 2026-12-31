// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToEnsight`: OpenFOAM v1912's foamToEnsight, matched black-box:
//  - output in <case>/EnSight (-name), removed first: <case name>.case,
//    geometry (static mesh) and data/<index>/<field> + data/<index>/time.
//  - parts: internalMesh (cells by type: tetra4, pyramid5, penta6, hexa8,
//    nfaced), then the selected patches with faces, in patch order.
//  - fields: the vol fields of the last selected time present in every
//    selected time (filtered by -fields, "*_0" left out), written per time
//    scalar, vector, sphericalTensor (its value), symmTensor (xx yy zz xy
//    yz xz), tensor, names sorted; patch values as OpenFOAM holds them
//    after reading (generic patch fields keep their file value).
//  - values as 32-bit floats; the case file as ensightCase writes it.
#include "vela/utilities/foam_to_ensight.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../functionObjects/ensight_file.hpp"
#include "field_files.hpp"
#include "par_hooks.hpp"
#include "primitive_patch.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/decompose_par.hpp"

namespace vela::utilities {

namespace {
// The geometry file's description line: the release that wrote it.
std::string ensightWrittenBy(bool v2412) {
    int r = io::foundationDialect() ? 0 : io::esiVersion();
    if (r < 1912) r = v2412 ? 2412 : 1912;
    return "Written by OpenFOAM " + std::to_string(r);
}

namespace fs = std::filesystem;
namespace ens = functionObjects::ensight;

const char* kTool = "foamToEnsight";  // or foamToEnsightParts

long memKb() {
    std::ifstream in("/proc/self/status");
    std::string line;
    while (std::getline(in, line))
        if (line.rfind("VmRSS:", 0) == 0) return std::atol(line.c_str() + 6);
    return 0;
}

// ensight::VarName: characters EnSight does not accept removed, a leading
// digit prefixed with '_'.
std::string varName(const std::string& n) {
    static const std::string bad = "\"'/;{}!#%()*+,-.@[]^";
    std::string out;
    for (char c : n)
        if (!std::isspace(static_cast<unsigned char>(c)) && bad.find(c) == std::string::npos) out += c;
    if (out.empty()) io::refuse(kTool, "field name " + n + " is empty for EnSight (OpenFOAM stops)");
    if (std::isdigit(static_cast<unsigned char>(out[0]))) out.insert(out.begin(), '_');
    return out;
}

struct TypeInfo {
    const char* cls;
    const char* foamType;    // pTraits typeName (description line)
    const char* ensType;     // case file type
    std::vector<int> order;  // components written, in order
};

const std::vector<TypeInfo>& types() {
    static const std::vector<TypeInfo> t = {
        {"volScalarField", "scalar", "scalar", {0}},
        {"volVectorField", "vector", "vector", {0, 1, 2}},
        {"volSphericalTensorField", "sphericalTensor", "scalar", {0}},
        {"volSymmTensorField", "symmTensor", "tensor symm", {0, 3, 5, 1, 2, 4}},
        {"volTensorField", "tensor", "tensor asym", {0, 1, 2, 3, 4, 5, 6, 7, 8}},
    };
    return t;
}

bool isConstraint(const std::string& t) { return t == "symmetryPlane" || t == "symmetry" || t == "wedge"; }

// One region of an OpenFOAM v2412 foamToEnsight run: convert() writes its
// EnSight case and records what convert2412 logs.
struct Region2412 {
    fs::path outDir;                     // the region's EnSight case directory
    std::string caseName;                // <caseName>.case
    std::vector<long long> index;        // per selected time; -1: skipped
    std::vector<std::string> fieldLine;  // per time: " T p U"
    std::ostringstream notes;            // lines logged after the times
};

int convert(const std::vector<std::string>& argv, const bool partsMode, Region2412* sub = nullptr) {
    kTool = partsMode ? "foamToEnsightParts" : "foamToEnsight";
    std::string caseDir = ".", region, name = partsMode ? "Ensight" : "EnSight", fieldsArg, patchesArg;
    bool ascii = false, noBoundary = false, noInternal = false, noLagrangian = false, haveFields = false,
         havePatches = false, noMesh = false, optIndex = false;
    long width = 8;
    long long indexingNumber = 0;
    TimeOptions topt;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-region") {
                region = value();
            } else if (s == "-ascii") {
                ascii = true;
            } else if (!partsMode && (s == "-no-boundary" || s == "-noPatches")) {
                noBoundary = true;
            } else if (partsMode && (s == "-no-mesh" || s == "-noMesh")) {
                noMesh = true;
            } else if (partsMode && s == "-index") {
                const std::string v = value();
                char* end = nullptr;
                indexingNumber = std::strtoll(v.c_str(), &end, 10);
                if (v.empty() || *end) io::refuse(kTool, "-index " + v);
                optIndex = true;
            } else if (!partsMode && s == "-no-internal") {
                noInternal = true;
            } else if (s == "-no-lagrangian" || s == "-noLagrangian") {
                noLagrangian = true;
            } else if (s == "-fields") {
                fieldsArg = value();
                haveFields = true;
            } else if (!partsMode && s == "-patches") {
                patchesArg = value();
                havePatches = true;
            } else if (s == "-name") {
                name = value();
            } else if (s == "-width") {
                const std::string v = value();
                char* end = nullptr;
                width = std::strtol(v.c_str(), &end, 10);
                if (v.empty() || *end || width < 1 || width > 31) io::refuse(kTool, "-width " + v);
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-noFunctionObjects") {
            } else if (partsMode && (s == "-help" || s == "-h" || s == "--help")) {
                std::cout << "Usage: vela foamToEnsightParts [-case <dir>] [-region <name>] [-ascii] [-fields <list>]\n"
                             "                            [-no-mesh] [-no-lagrangian] [-index <start>]\n"
                             "                            [-name <subdir>] [-width <n>]\n"
                             "                            [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Write the mesh (one part per cellZone and patch) and volume fields as an\n"
                             "EnSight Gold case in <case>/Ensight.\n";
                return 0;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToEnsight [-case <dir>] [-region <name>] [-ascii] [-fields <list>]\n"
                             "                       [-patches <list>] [-no-boundary] [-no-internal]\n"
                             "                       [-no-lagrangian] [-name <subdir>] [-width <n>]\n"
                             "                       [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Write the mesh and volume fields as an EnSight Gold case in <case>/EnSight.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela " + kTool + " -help)");
            }
        }
        const std::vector<WordRe> fieldPats =
            haveFields ? parseWordRes(fieldsArg, "-fields", kTool) : std::vector<WordRe>{};
        const std::vector<WordRe> patchPats =
            havePatches ? parseWordRes(patchesArg, "-patches", kTool) : std::vector<WordRe>{};

        const long mem0 = memKb();
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        fs::path rootName = root;
        if (rootName.filename().empty()) rootName = rootName.parent_path();
        const std::string caseName = sub         ? sub->caseName
                                     : partsMode ? std::string("Ensight")
                                                 : rootName.filename().string();
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const bool libs = controlDictLibs(root, caseDir);
        const std::vector<std::string> libNames =
            libs ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        std::error_code ec;

        std::ostringstream log;
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &log);
        if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to constant/)");
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        for (const char* d : {"fvSchemes", "fvSolution"})
            if (!fs::exists(root / "system" / regionPath / d, ec) &&
                !fs::exists(root / "system" / regionPath / (std::string(d) + ".gz"), ec))
                io::refuse(kTool, "system/" + (region.empty() ? std::string() : region + "/") + d +
                                      " is missing (OpenFOAM needs it to create the mesh)");
        if (!noLagrangian)
            for (const io::TimeDir& t : times)
                if (fs::is_directory(root / t.name / regionPath / "lagrangian", ec))
                    io::refuse(kTool, "lagrangian clouds in " + t.name + " (use -no-lagrangian)");

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
        const std::vector<PPoint> meshPts = readMeshPointsDouble(io::polyMeshDir(caseDir, region));
        std::unique_ptr<MeshGeometry> geom;
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) {
            sizes.push_back(p.size);
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name + " (decomposed cases)");
        }

        // Parts. foamToEnsightParts: one cell part per non-empty cellZone, then
        // the remaining cells ("__internal__"), or "internalMesh" without
        // zones; every non-empty patch (empty-type ones too).
        std::vector<ens::PatchPart> parts;
        std::vector<std::unique_ptr<ens::Cells>> cellParts;
        std::vector<std::string> cellPartNames;
        if (partsMode) {
            std::vector<char> inZone(static_cast<std::size_t>(mesh.nCells), 0);
            for (const io::Zone& z : extras.cellZones) {
                if (z.labels.empty()) continue;
                for (label c : z.labels) inZone[static_cast<std::size_t>(c)] = 1;
                cellParts.push_back(std::make_unique<ens::Cells>(mesh, &z.labels));
                cellPartNames.push_back(z.name);
            }
            if (cellParts.empty()) {
                cellParts.push_back(std::make_unique<ens::Cells>(mesh));
                cellPartNames.push_back("internalMesh");
            } else {
                std::vector<label> rest;
                for (label c = 0; c < mesh.nCells; ++c)
                    if (!inZone[static_cast<std::size_t>(c)]) rest.push_back(c);
                if (!rest.empty()) {
                    cellParts.push_back(std::make_unique<ens::Cells>(mesh, &rest));
                    cellPartNames.push_back("__internal__");
                }
            }
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].size > 0) parts.emplace_back(mesh, static_cast<label>(q), true);
        }
        if (!partsMode && !noBoundary)
            for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                const Patch& p = mesh.patches[q];
                if (!patchPats.empty() && !matchesWordRes(patchPats, p.name, kTool)) continue;
                if (p.type == "empty" || p.size == 0) continue;
                parts.emplace_back(mesh, static_cast<label>(q));
            }
        std::unique_ptr<ens::Cells> cells;
        if (!partsMode && !noInternal) cells = std::make_unique<ens::Cells>(mesh);

        // Fields: those of the last time that every time has.
        const auto timeDir = [&](const io::TimeDir& t) { return root / t.name / regionPath; };
        std::vector<std::string> names;
        for (const std::string& n : foamReadDirFiles(timeDir(times.back()).string())) {
            const std::string cls = fieldClass((timeDir(times.back()) / n).string());
            const bool vol =
                cls.rfind("vol", 0) == 0 && io::fieldComponents(cls) > 0 && cls.find("::Internal") == std::string::npos;
            const bool internal = cls.find("::Internal") != std::string::npos;
            const bool point =
                cls.rfind("point", 0) == 0 && cls.size() > 10 && cls.compare(cls.size() - 5, 5, "Field") == 0;
            if (!vol && !internal && !(sub && point)) continue;
            if (!fieldPats.empty() && !matchesWordRes(fieldPats, n, kTool)) continue;
            if (n.size() > 2 && n.compare(n.size() - 2, 2, "_0") == 0) continue;
            bool everywhere = true;
            for (const io::TimeDir& t : times)
                everywhere = everywhere && (fs::exists(timeDir(t) / n, ec) || fs::exists(timeDir(t) / (n + ".gz"), ec));
            if (!everywhere) continue;
            if (internal) io::refuse(kTool, "dimensioned (::Internal) field " + n);
            if (point) io::refuse(kTool, "point field " + n + " (OpenFOAM v2412 writes it as point data)");
            names.push_back(n);
        }
        std::sort(names.begin(), names.end());

        // Read and check every field before writing anything.
        struct Out {
            std::string name;
            const TypeInfo* type;
            std::vector<double> cells;
            std::vector<std::vector<double>> patches;  // per part
        };
        std::vector<std::vector<Out>> perTime(times.size());
        // foamToEnsightParts' time indices: -index counts up from its start,
        // else 0 for "0" and the index entry of <t>/uniform/time (a time
        // without that file is skipped).
        std::vector<long long> timeIndex(times.size(), 0);
        std::vector<char> skipTime(times.size(), 0);
        if (partsMode)
            for (std::size_t ti = 0; ti < times.size(); ++ti) {
                if (optIndex) {
                    timeIndex[ti] = indexingNumber++;
                } else if (times[ti].name != "constant" && times[ti].name != "0") {
                    const fs::path tf = root / times[ti].name / "uniform" / "time";
                    if (!fs::exists(tf, ec)) {
                        if (fs::exists(tf.string() + ".gz", ec)) io::refuse(kTool, tf.string() + ".gz (compressed)");
                        skipTime[ti] = 1;
                        continue;
                    }
                    if (fieldClass(tf.string()) != "dictionary")
                        io::refuse(kTool, tf.string() + ": class is not dictionary");
                    io::ParseOptions po;
                    po.caseDir = caseDir;
                    const io::Dictionary d = io::readDictionary(tf.string(), po);
                    std::int64_t idx = 0;
                    if (!d.readIfPresent("index", idx))
                        io::refuse(kTool, tf.string() + " has no index entry (OpenFOAM stops)");
                    timeIndex[ti] = static_cast<long long>(idx);
                }
            }
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            if (skipTime[ti]) continue;
            for (const TypeInfo& ty : types()) {
                for (const std::string& n : names) {
                    const fs::path path = timeDir(times[ti]) / n;
                    if (fieldClass(path.string()) != ty.cls) continue;
                    if (std::string(ty.cls) == "volSphericalTensorField")
                        io::refuse(kTool, path.string() +
                                              ": volSphericalTensorField (the field reader takes "
                                              "sphericalTensor values as bare numbers)");
                    io::ParseOptions po;
                    po.caseDir = caseDir;
                    io::FieldData f;
                    try {
                        f = io::readField(path.string(), &extras.patches, &sizes, -1, po);
                    } catch (const io::UnsupportedError&) {
                        throw;
                    } catch (const std::exception& e) {
                        io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                    }
                    Out o;
                    o.name = n;
                    o.type = &ty;
                    o.cells = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                    // Constructor-time values (flowRateInletVelocity without a value).
                    evaluateUnsetPatchValues(f, o.cells, f.nComponents, mesh, wo, path.string(), kTool);
                    // controlDict libraries: types they define take their
                    // constructed values, types none defines read as generic.
                    std::vector<char> fileValue(f.patches.size(), 0);
                    if (!libNames.empty()) {
                        for (std::size_t q = 0; q < f.patches.size(); ++q) {
                            const LibraryPatchType how = libraryPatchType(f.className, f.patches[q].type, libNames);
                            if (how == LibraryPatchType::unknown)
                                io::refuse(kTool, path.string() + ": patch " + mesh.patches[q].name + ": " +
                                                      f.patches[q].type +
                                                      " with controlDict libs whose patch field types are not known");
                            fileValue[q] = how == LibraryPatchType::library || how == LibraryPatchType::generic;
                        }
                        decomposeLibraryForms(f, path.string(), mesh, wo, libNames, kTool);
                    }
                    for (const ens::PatchPart& part : parts) {
                        const auto q = static_cast<std::size_t>(part.patchIndex);
                        const Patch& mp = mesh.patches[q];
                        const std::string where = path.string() + ": patch " + mp.name;
                        const std::string& t = f.patches[q].type;
                        if (f.patches[q].dict.findEntry("patchType", false, false))
                            io::refuse(kTool, where + ": patchType entry");
                        std::vector<double> v;
                        if (isCoupledPatchType(mp.type)) {
                            if (!geom) geom = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                            if (t != mp.type ||
                                !cyclicPatchValues(mesh, *geom, extras.patches, q, f.nComponents, o.cells, v))
                                io::refuse(kTool, where + ": coupled patch type " + mp.type);
                        } else if (mp.type == "empty") {
                            // No values (emptyFvPatchField): no data part.
                        } else if (isConstraint(mp.type) || isConstraint(t)) {
                            if (t != mp.type)
                                io::refuse(kTool, where + ": field type " + t + " on a " + mp.type + " patch");
                            if (!transformConstraintValues(t, f.nComponents, mesh, meshPts, mp, o.cells, v)) {
                                if (f.nComponents != 1)
                                    io::refuse(kTool, where + ": " + t + " on a non-scalar field (transformed value)");
                                for (label i = 0; i < mp.size; ++i)
                                    v.push_back(o.cells[static_cast<std::size_t>(
                                        mesh.owner[static_cast<std::size_t>(mp.start + i)])]);
                            }
                        } else if (fileValue[q]) {
                            if (!f.patches[q].hasValue) io::refuse(kTool, where + ": " + t + " without a value");
                            v = f.patchValues(q, static_cast<std::size_t>(mp.size));
                        } else if (t == "fixedGradient") {
                            if (!geom) geom = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                            v = fixedGradientValues(
                                mesh, *geom, mp,
                                io::readPatchEntry(f.patches[q].dict, "gradient", f.nComponents, static_cast<std::size_t>(mp.size)),
                                f.nComponents, o.cells);
                        } else if (t == "slip") {
                            transformConstraintValues(t, f.nComponents, mesh, meshPts, mp, o.cells, v);
                        } else {
                            v = patchValueOnRead(f, q, mp, mesh.owner, o.cells, libs, wo, where, kTool, true);
                        }
                        o.patches.push_back(std::move(v));
                    }
                    perTime[ti].push_back(std::move(o));
                }
            }
        }

        // The output directory.
        fs::path outDir = fs::path(name);
        if (!outDir.is_absolute()) outDir = root / outDir;
        const bool binary = !ascii;
        char pad[64];
        auto padded = [&](std::size_t i) {
            std::snprintf(pad, sizeof pad, "%0*zu", static_cast<int>(width), i);
            return std::string(pad);
        };

        std::ostream& out = std::cout;
        if (partsMode) {
            out << "Initial memory " << mem0 << " kB\n";
            out << "Create time\n\n";
            printOptimisationSwitches(control, kTool);
            if (control.writeCompression && control.writeFormat == "binary") warnBinaryCompression(caseDir, out);
            out << log.str();
            out << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << times[0].name
                << "\n\n";
            if (fs::is_directory(outDir, ec))
                out << "Warning: re-using existing directory\n    \"" << outDir.string() << "\"\n";
            fs::create_directories(outDir / "data");
            out << "Converting " << times.size() << " time steps\n";
            {
                std::ofstream info(outDir / "partsInfo");
                info << "// summary of ensight parts\n\n";
                char b[512];
                const auto entry = [&](const char* key, const std::string& v) {
                    std::snprintf(b, sizeof b, "    %-16s%s;\n", key, v.c_str());
                    info << b;
                };
                int id = 1;
                for (std::size_t k = 0; k < cellParts.size(); ++k) {
                    const ens::Cells& c = *cellParts[k];
                    std::size_t n = c.polyCells.size();
                    for (int b4 = 0; b4 < 4; ++b4) n += c.cells[b4].size();
                    info << "ensightCells\n{\n";
                    entry("id", std::to_string(id++));
                    entry("name", "\"" + cellPartNames[k] + "\"");
                    entry("size", std::to_string(n));
                    info << "}\n";
                }
                for (const ens::PatchPart& part : parts) {
                    const Patch& mp = mesh.patches[static_cast<std::size_t>(part.patchIndex)];
                    info << "ensightFaces\n{\n";
                    entry("id", std::to_string(id++));
                    entry("name", "\"" + part.name + "\"");
                    entry("start", std::to_string(mp.start));
                    entry("size", std::to_string(mp.size));
                    info << "}\n";
                }
            }
            if (times.size() > 1) out << "Search for moving mesh ... none detected.\n";
            if (!noLagrangian) out << "Searching for lagrangian ... none detected.\n";
            out << "Startup in 0 s, " << memKb() << " kB\n\n";
            warnFilesWithoutHeader(kTool, timeDir(times.back()), times.back().name);

            const auto oneBased = [](std::vector<label> v) {
                for (label& x : v) ++x;
                return v;
            };
            std::map<std::string, std::string> variables;
            std::map<long long, double> timesUsed;
            bool geometry = false;
            for (std::size_t ti = 0; ti < times.size(); ++ti) {
                if (skipTime[ti]) {
                    out << "skip ... missing entry \"" << (root / times[ti].name / "uniform" / "time").string()
                        << "\"\n";
                    continue;
                }
                const std::string idx = padded(static_cast<std::size_t>(timeIndex[ti]));
                fs::create_directories(outDir / "data" / idx);
                {
                    std::ofstream ts(outDir / "data" / idx / "time");
                    char b[64];
                    std::snprintf(b, sizeof b, "%g", times[ti].value);
                    ts << "#  index  time\n" << idx << ' ' << b << "\n";
                }
                timesUsed[timeIndex[ti]] = times[ti].value;
                out << "Time [" << timeIndex[ti] << "] = " << times[ti].name << "\n";
                if (ti == 0 && !noMesh) {
                    geometry = true;
                    ens::File os(outDir / "geometry", binary);
                    if (binary) os.str("C Binary");
                    os.str("Ensight Geometry File");
                    os.str(ensightWrittenBy(false));
                    os.str("node id assign");
                    os.str("element id assign");
                    out << "Write geometry part (";
                    int partNo = 0;
                    const auto coordinates = [&](const std::vector<Vec3>& pts) {
                        os.str("coordinates");
                        os.integer(static_cast<long long>(pts.size()));
                        for (int d = 0; d < 3; ++d)
                            for (const Vec3& x : pts) os.value(static_cast<double>(d == 0 ? x.x : d == 1 ? x.y : x.z));
                    };
                    for (std::size_t k = 0; k < cellParts.size(); ++k) {
                        const ens::Cells& c = *cellParts[k];
                        out << ' ' << partNo;
                        os.str("part");
                        os.integer(++partNo);
                        os.str(cellPartNames[k]);
                        coordinates(c.points.empty() ? mesh.points : c.coords);
                        for (int b = 0; b < 4; ++b) {
                            if (c.cellPoints[b].empty()) continue;
                            os.str(ens::cellTypeName(b));
                            os.integer(static_cast<long long>(c.cellPoints[b].size()));
                            for (const std::vector<label>& v : c.cellPoints[b]) os.line(oneBased(v));
                        }
                        if (!c.polyFaces.empty()) {
                            os.str("nfaced");
                            os.integer(static_cast<long long>(c.polyFaces.size()));
                            for (const auto& faces : c.polyFaces) os.integer(static_cast<long long>(faces.size()));
                            for (const auto& faces : c.polyFaces)
                                for (const auto& fc : faces) os.integer(static_cast<long long>(fc.size()));
                            for (const auto& faces : c.polyFaces)
                                for (const auto& fc : faces) os.line(oneBased(fc));
                        }
                    }
                    for (const ens::PatchPart& part : parts) {
                        out << ' ' << partNo;
                        os.str("part");
                        os.integer(++partNo);
                        os.str(part.name);
                        coordinates(part.coords);
                        for (int b = 0; b < 3; ++b) {
                            if (part.facePoints[b].empty()) continue;
                            os.str(ens::faceTypeName(b));
                            os.integer(static_cast<long long>(part.facePoints[b].size()));
                            if (b == 2)
                                for (const auto& v : part.facePoints[b]) os.integer(static_cast<long long>(v.size()));
                            for (const auto& v : part.facePoints[b]) os.line(oneBased(v));
                        }
                    }
                    out << " )\n";
                }
                warnFilesWithoutHeader(kTool, timeDir(times[ti]), times[ti].name);
                out << "Write volume field (";
                for (const Out& o : perTime[ti]) {
                    const std::string vn = varName(o.name);
                    const int nc = io::fieldComponents(o.type->cls);
                    ens::File os(outDir / "data" / idx / vn, binary);
                    os.str(idx + "/" + vn + " <" + o.type->foamType + ">");
                    const auto block = [&](const char* key, const std::vector<double>& vals,
                                           const std::vector<label>& ids) {
                        if (ids.empty()) return;
                        os.str(key);
                        for (int c : o.type->order)
                            for (label i : ids) os.value(vals[static_cast<std::size_t>(i) * nc + c]);
                    };
                    int partNo = 0;
                    for (const auto& c : cellParts) {
                        os.str("part");
                        os.integer(++partNo);
                        for (int b = 0; b < 4; ++b) block(ens::cellTypeName(b), o.cells, c->cells[b]);
                        block("nfaced", o.cells, c->polyCells);
                    }
                    for (std::size_t k = 0; k < parts.size(); ++k) {
                        ++partNo;
                        if (o.patches[k].empty()) continue;
                        os.str("part");
                        os.integer(partNo);
                        for (int b = 0; b < 3; ++b) block(ens::faceTypeName(b), o.patches[k], parts[k].faces[b]);
                    }
                    variables[vn] = o.type->ensType;
                    out << ' ' << o.name;
                }
                out << " )\n";
                out << "Wrote in 0 s, " << memKb() << " kB\n";
            }
            // The case file (ensightCase::write).
            {
                std::ofstream os(outDir / (caseName + ".case"));
                os << "FORMAT\ntype: ensight gold\n";
                if (geometry) os << "\nGEOMETRY\nmodel:          geometry\n";
                char buf[512];
                if (!variables.empty()) {
                    os << "\nVARIABLE\n";
                    const std::string stars(static_cast<std::size_t>(width), '*');
                    for (const auto& [vn, ty] : variables) {
                        std::snprintf(buf, sizeof buf, "%s per element: 1  %-15s data/%s/%s\n", ty.c_str(), vn.c_str(),
                                      stars.c_str(), vn.c_str());
                        os << buf;
                    }
                }
                if (!timesUsed.empty()) {
                    const long long count = static_cast<long long>(timesUsed.size());
                    os << "\nTIME\ntime set:               1\nnumber of steps:        " << count << "\n";
                    const double first = timesUsed.begin()->second;
                    const double corr = first < 0 ? -first : 0;
                    if (corr > 0) out << "Correcting time values. Adding " << corr << "\n";
                    if (timesUsed.begin()->first == 0 && timesUsed.rbegin()->first == count - 1) {
                        os << "filename start number:  0\nfilename increment:     1\n";
                    } else {
                        os << "filename numbers:\n";
                        long long n = 0;
                        for (const auto& [i, v] : timesUsed) {
                            std::snprintf(buf, sizeof buf, " %-12lld", i);
                            os << buf;
                            if (++n % 6 == 0) os << "\n";
                        }
                        if (n) os << "\n";
                    }
                    os << "time values:\n";
                    long long n = 0;
                    for (const auto& [i, v] : timesUsed) {
                        std::snprintf(buf, sizeof buf, " %-12.5e", v + corr);
                        os << buf;
                        if (++n % 6 == 0) os << "\n";
                    }
                    if (n) os << "\n";
                    os << "# end\n";
                }
            }
            out << "\nEnd: 0 s, " << memKb() << " kB (peak)\n\n";
            return 0;
        }
        // OpenFOAM v2412 (one region of the run, logged by convert2412):
        // data/constant/geometry, one part per non-empty cellZone after the
        // unzoned cells, time indices from <t>/uniform/time.
        const bool v2412 = sub != nullptr;
        std::ostream nullOut(nullptr);
        std::ostream& log0 = v2412 ? nullOut : out;
        if (v2412) {
            outDir = sub->outDir;
        }
        std::vector<std::unique_ptr<ens::Cells>> zoneCells;
        std::vector<std::string> zoneNames;
        if (v2412 && cells && !extras.cellZones.empty()) {
            std::vector<char> inZone(static_cast<std::size_t>(mesh.nCells), 0);
            for (const io::Zone& z : extras.cellZones)
                for (label c : z.labels) inZone[static_cast<std::size_t>(c)] = 1;
            std::vector<label> rest;
            for (label c = 0; c < mesh.nCells; ++c)
                if (!inZone[static_cast<std::size_t>(c)]) rest.push_back(c);
            bool anyZone = false;
            for (const io::Zone& z : extras.cellZones) anyZone = anyZone || !z.labels.empty();
            if (anyZone) {
                if (!rest.empty()) {
                    zoneCells.push_back(std::make_unique<ens::Cells>(mesh, &rest));
                    zoneNames.push_back("internalMesh");
                }
                for (const io::Zone& z : extras.cellZones) {
                    if (z.labels.empty()) continue;
                    zoneCells.push_back(std::make_unique<ens::Cells>(mesh, &z.labels));
                    zoneNames.push_back(z.name);
                }
                cells.reset();
            }
        }
        // The cell parts written: the whole mesh, or the zones.
        std::vector<std::pair<const ens::Cells*, std::string>> cellPartList;
        if (cells) cellPartList.emplace_back(cells.get(), "internalMesh");
        for (std::size_t k = 0; k < zoneCells.size(); ++k) cellPartList.emplace_back(zoneCells[k].get(), zoneNames[k]);

        log0 << "Initial memory " << mem0 << " kB\n";
        log0 << "Create time\n\n";
        if (!v2412) printOptimisationSwitches(control, kTool);
        if (control.writeCompression && control.writeFormat == "binary") warnBinaryCompression(caseDir, log0);
        log0 << log.str();
        log0 << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << times[0].name
             << "\n\n";
        fs::remove_all(outDir, ec);
        fs::create_directories(outDir / "data");
        log0 << "Converting " << times.size() << " time steps\nEnsight case:\n   path: \"" << outDir.string()
             << "\"\n   name: " << caseName << ".case\n   format: " << (binary ? "binary" : "ascii")
             << "\n   values per element\n\n";
        if (times.size() > 1) log0 << "Search for moving mesh ... none detected.\n";
        if (!noLagrangian) log0 << "Searching for lagrangian ... none detected.\n";
        log0 << "Startup in 0 s, " << memKb() << " kB\n\n";
        warnFilesWithoutHeader(kTool, timeDir(times.back()), times.back().name);

        std::map<std::string, std::string> variables;  // ensight name -> type
        std::map<long long, double> timesUsed;         // data index -> time
        bool geometryWritten = false;
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            if (v2412 && sub->index[ti] < 0) continue;
            const long long index = v2412 ? sub->index[ti] : static_cast<long long>(ti);
            const std::string idx = padded(static_cast<std::size_t>(index));
            fs::create_directories(outDir / "data" / idx);
            {
                std::ofstream ts(outDir / "data" / idx / "time");
                char b[64];
                std::snprintf(b, sizeof b, "%g", times[ti].value);
                ts << "#  index  time\n" << idx << ' ' << b << "\n";
            }
            timesUsed[index] = times[ti].value;
            log0 << "Time [" << ti << "] = " << times[ti].name << "\n";
            if (!geometryWritten) {
                geometryWritten = true;
                const fs::path geoFile = v2412 ? outDir / "data" / "constant" / "geometry" : outDir / "geometry";
                fs::create_directories(geoFile.parent_path());
                ens::File os(geoFile, binary);
                if (binary) os.str("C Binary");
                os.str("Ensight Geometry File");
                os.str(ensightWrittenBy(v2412));
                os.str("node id assign");
                os.str("element id assign");
                int partNo = 1;
                const auto coordinates = [&](const std::vector<Vec3>& pts) {
                    os.str("coordinates");
                    os.integer(static_cast<long long>(pts.size()));
                    for (int d = 0; d < 3; ++d)
                        for (const Vec3& x : pts) os.value(static_cast<double>(d == 0 ? x.x : d == 1 ? x.y : x.z));
                };
                const auto oneBased = [](std::vector<label> v) {
                    for (label& x : v) ++x;
                    return v;
                };
                for (const auto& [cp, cpName] : cellPartList) {
                    os.str("part");
                    os.integer(partNo++);
                    os.str(cpName);
                    coordinates(cp->coords.empty() && cp->points.empty() ? mesh.points : cp->coords);
                    for (int b = 0; b < 4; ++b) {
                        if (cp->cellPoints[b].empty()) continue;
                        os.str(ens::cellTypeName(b));
                        os.integer(static_cast<long long>(cp->cellPoints[b].size()));
                        for (const std::vector<label>& v : cp->cellPoints[b]) os.line(oneBased(v));
                    }
                    if (!cp->polyFaces.empty()) {
                        os.str("nfaced");
                        os.integer(static_cast<long long>(cp->polyFaces.size()));
                        for (const auto& faces : cp->polyFaces) os.integer(static_cast<long long>(faces.size()));
                        for (const auto& faces : cp->polyFaces)
                            for (const auto& fc : faces) os.integer(static_cast<long long>(fc.size()));
                        for (const auto& faces : cp->polyFaces)
                            for (const auto& fc : faces) os.line(oneBased(fc));
                    }
                }
                for (const ens::PatchPart& part : parts) {
                    os.str("part");
                    os.integer(partNo++);
                    os.str(part.name);
                    coordinates(part.coords);
                    for (int b = 0; b < 3; ++b) {
                        if (part.facePoints[b].empty()) continue;
                        os.str(ens::faceTypeName(b));
                        os.integer(static_cast<long long>(part.facePoints[b].size()));
                        if (b == 2)
                            for (const auto& v : part.facePoints[b]) os.integer(static_cast<long long>(v.size()));
                        for (const auto& v : part.facePoints[b]) os.line(oneBased(v));
                    }
                }
            }
            warnFilesWithoutHeader(kTool, timeDir(times[ti]), times[ti].name);
            log0 << "Write volume field (";
            std::string written;
            for (const Out& o : perTime[ti]) {
                const std::string vn = varName(o.name);
                const int nc = io::fieldComponents(o.type->cls);
                ens::File os(outDir / "data" / idx / vn, binary);
                os.str(idx + "/" + vn + " <" + o.type->foamType + ">");
                int partNo = 1;
                const auto block = [&](const char* key, const std::vector<double>& vals,
                                       const std::vector<label>& ids) {
                    if (ids.empty()) return;
                    os.str(key);
                    for (int c : o.type->order)
                        for (label i : ids) os.value(vals[static_cast<std::size_t>(i) * nc + c]);
                };
                for (const auto& [cp, cpName] : cellPartList) {
                    os.str("part");
                    os.integer(partNo++);
                    for (int b = 0; b < 4; ++b) block(ens::cellTypeName(b), o.cells, cp->cells[b]);
                    block("nfaced", o.cells, cp->polyCells);
                }
                for (std::size_t k = 0; k < parts.size(); ++k) {
                    os.str("part");
                    os.integer(partNo++);
                    for (int b = 0; b < 3; ++b) block(ens::faceTypeName(b), o.patches[k], parts[k].faces[b]);
                }
                variables[vn] = o.type->ensType;
                written += ' ' + o.name;
            }
            log0 << written << " )\n";
            log0 << "Wrote in 0 s, " << memKb() << " kB\n\n";
            if (v2412) sub->fieldLine[ti] = written;
        }

        // The case file.
        {
            std::ofstream os(outDir / (caseName + ".case"));
            os << "FORMAT\ntype: ensight gold\n";
            os << (v2412 ? "\nGEOMETRY\nmodel:          data/constant/geometry\n"
                         : "\nGEOMETRY\nmodel:          geometry\n");
            char buf[512];
            if (!variables.empty()) {
                os << "\nVARIABLE\n";
                const std::string stars(static_cast<std::size_t>(width), '*');
                for (const auto& [vn, ty] : variables) {
                    std::snprintf(buf, sizeof buf, "%s per element: 1  %-15s data/%s/%s\n", ty.c_str(), vn.c_str(),
                                  stars.c_str(), vn.c_str());
                    os << buf;
                }
            }
            const long long count = static_cast<long long>(timesUsed.size());
            os << "\nTIME\ntime set:               1\nnumber of steps:        " << count << "\n";
            const double first = timesUsed.empty() ? 0.0 : timesUsed.begin()->second;
            double corr = first < 0 ? -first : 0;
            if (corr > 0) (v2412 ? sub->notes : out) << "Correcting time values. Adding " << corr << "\n";
            if (timesUsed.empty() || (timesUsed.begin()->first == 0 && timesUsed.rbegin()->first == count - 1)) {
                os << "filename start number:  0\nfilename increment:     1\n";
            } else {
                os << "filename numbers:\n";
                long long n = 0;
                for (const auto& [i, v] : timesUsed) {
                    std::snprintf(buf, sizeof buf, " %-12lld", i);
                    os << buf;
                    if (++n % 6 == 0) os << "\n";
                }
                if (n) os << "\n";
            }
            os << "time values:\n";
            std::size_t n = 0;
            for (const auto& [i, v] : timesUsed) {
                std::snprintf(buf, sizeof buf, " %-12.5e", v + corr);
                os << buf;
                if (++n % 6 == 0) os << "\n";
            }
            if (n) os << "\n";
            os << "# end\n";
        }
        log0 << "\nEnd: 0 s, " << memKb() << " kB (peak)\n\n";
        return 0;
    } catch (const std::exception& e) {
        if (sub) throw;
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

// OpenFOAM v2412's foamToEnsight: every selected region (-allRegions,
// -regions, -region; else the default region) gets its own EnSight case,
// <name>/<region>/<region>.case for a named region; the log lists the
// regions per time.
int convert2412(const std::vector<std::string>& argv) {
    std::string caseDir = ".", name = "EnSight", regionsArg, regionArg;
    bool allRegions = false, haveRegions = false, consecutive = false, noBoundary = false, noInternal = false,
         noLagrangian = false;
    long long indexingNumber = 0;
    TimeOptions topt;
    std::vector<std::string> pass;  // passed on to each region's convert()
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-allRegions") {
                allRegions = true;
            } else if (s == "-regions") {
                regionsArg = value();
                haveRegions = true;
            } else if (s == "-region") {
                regionArg = value();
            } else if (s == "-index") {
                const std::string v = value();
                char* end = nullptr;
                indexingNumber = std::strtoll(v.c_str(), &end, 10);
                if (v.empty() || *end) io::refuse(kTool, "-index " + v);
                consecutive = true;
            } else {
                pass.push_back(s);
                const bool takesValue =
                    s == "-case" || s == "-name" || s == "-time" || s == "-fields" || s == "-patches" || s == "-width";
                if (s == "-no-boundary" || s == "-noPatches") noBoundary = true;
                if (s == "-no-internal") noInternal = true;
                if (s == "-no-lagrangian" || s == "-noLagrangian") noLagrangian = true;
                if (s == "-latestTime") topt.latest = true;
                if (s == "-noZero") topt.noZero = true;
                if (takesValue) {
                    const std::string v = value();
                    pass.push_back(v);
                    if (s == "-case") caseDir = v;
                    if (s == "-name") name = v;
                    if (s == "-time") {
                        topt.ranges = v;
                        topt.time = true;
                    }
                }
            }
        }
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        fs::path rootName = root;
        if (rootName.filename().empty()) rootName = rootName.parent_path();

        std::ostringstream timeLog;
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &timeLog);
        if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to constant/)");

        // Regions (getAllRegionOptions).
        std::vector<std::string> regions;
        std::string regionNote;
        if (allRegions) {
            regions = regionPropertiesNames(caseDir, kTool);
            if (!regions.empty()) regionNote = "Using all regions: ";
        } else if (haveRegions) {
            const std::vector<WordRe> pats = parseWordRes(regionsArg, "-regions", kTool);
            bool literal = pats.size() == 1;
            for (const WordRe& w : pats) literal = literal && !w.regex;
            if (literal) {
                regions.push_back(pats.front().text);
            } else if (!pats.empty()) {
                for (const std::string& r : regionPropertiesNames(caseDir, kTool))
                    if (matchesWordRes(pats, r, kTool)) regions.push_back(r);
                if (regions.empty()) io::refuse(kTool, "-regions " + regionsArg + " matches no region");
                regionNote = "Using regions: ";
            }
        } else if (!regionArg.empty()) {
            regions.push_back(regionArg);
        }
        if (regions.empty()) regions.push_back("region0");

        // Time indices (getTimeIndex.H): -index counts up, "0" is 0, other
        // times the index of <t>/uniform/time (skipped without it).
        std::vector<long long> index(times.size(), 0);
        std::vector<std::string> skipNote(times.size());
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            if (consecutive) {
                index[ti] = indexingNumber++;
            } else if (times[ti].name != "0") {
                const fs::path tf = root / times[ti].name / "uniform" / "time";
                std::error_code ec;
                if (!fs::exists(tf, ec)) {
                    if (fs::exists(tf.string() + ".gz", ec)) io::refuse(kTool, tf.string() + ".gz (compressed)");
                    index[ti] = -1;
                    skipNote[ti] = "skip ... missing file: \"" + times[ti].name + "/uniform/time\"\n";
                    continue;
                }
                io::ParseOptions po;
                po.caseDir = caseDir;
                const io::Dictionary d = io::readDictionary(tf.string(), po);
                std::int64_t idx = 0;
                if (!d.readIfPresent("index", idx)) io::refuse(kTool, tf.string() + " has no index entry");
                index[ti] = static_cast<long long>(idx);
            }
        }

        fs::path outBase = fs::path(name);
        if (!outBase.is_absolute()) outBase = root / outBase;
        const long mem0 = memKb();
        std::vector<std::unique_ptr<Region2412>> subs;
        for (const std::string& r : regions) {
            auto sub = std::make_unique<Region2412>();
            sub->index = index;
            sub->fieldLine.assign(times.size(), std::string());
            std::vector<std::string> args = pass;
            if (r == "region0") {
                sub->outDir = outBase;
                sub->caseName = rootName.filename().string();
            } else {
                sub->outDir = outBase / (r == "data" ? std::string("data-region") : r);
                sub->caseName = r;
                args.push_back("-region");
                args.push_back(r);
            }
            const int rc = convert(args, false, sub.get());
            if (rc != 0) return rc;
            subs.push_back(std::move(sub));
        }

        std::ostream& out = std::cout;
        out << "internal: " << (noInternal ? "false" : "true")
            << "\ncellZones: true\nboundary: " << (noBoundary ? "false" : "true") << "\nfaceZones: false\n";
        out << "Create time\n\n";
        if (!regionNote.empty()) {
            out << regionNote << '(';
            for (std::size_t k = 0; k < regions.size(); ++k) out << (k ? " " : "") << regions[k];
            out << ")\n";
        }
        out << timeLog.str();
        out << "Initial memory " << mem0 << " kB\n";
        for (const std::string& r : regions)
            out << "Create mesh" << (regions.size() > 1 ? " " + r : std::string()) << " for time = " << times[0].name
                << "\n";
        out << "\nConverting " << times.size() << " time steps\n";
        if (times.size() > 1) out << "Search for moving mesh ... none detected.\n";
        if (!noLagrangian) out << "Search for lagrangian ... none detected.\n";
        out << "Startup in 0 s, " << memKb() << " kB\n\n";
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            if (index[ti] < 0) {
                out << skipNote[ti];
                continue;
            }
            out << "Time [" << index[ti] << "] = " << times[ti].name << "\n";
            for (std::size_t k = 0; k < regions.size(); ++k) {
                if (regions.size() > 1) out << "region=" << regions[k] << "\n";
                if (!noBoundary || !noInternal)
                    out << "    volume field (" << subs[k]->fieldLine[ti] << " )\n    point  field ( )\n";
            }
            out << "Wrote in 0 s, " << memKb() << " kB\n\n";
        }
        for (const auto& sub : subs) out << sub->notes.str();
        out << "\nEnd: 0 s, " << memKb() << " kB (peak)\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace

int runFoamToEnsight(const std::vector<std::string>& args) {
    kTool = "foamToEnsight";
    // The dialect is known once the case's controlDict is read.
    std::string caseDir = ".";
    for (std::size_t i = 0; i + 1 < args.size(); ++i)
        if (args[i] == "-case") caseDir = args[i + 1];
    try {
        (void)io::readControlDict(caseDir);
    } catch (const std::exception&) {
        return convert(args, false);
    }
    if (io::esiSince(2106)) return convert2412(args);  // (ensightCase data/constant: since v2106)
    return convert(args, false);
}

int runFoamToEnsightParts(const std::vector<std::string>& args) { return convert(args, true); }

}  // namespace vela::utilities
