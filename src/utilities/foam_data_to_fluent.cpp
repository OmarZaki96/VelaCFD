// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamDataToFluent`: OpenFOAM v1912's foamDataToFluent, matched
// black-box. For every selected time (0 included),
// <case>/fluentInterface/<caseName><time>.dat gets a header, the counts
// "(33 (cells faces points))" (faces: all mesh faces plus the non-empty
// patch faces again) and, for the volScalarFields then volVectorFields
// (sorted) that system/foamDataToFluentDict gives a positive unit number,
// "(300 (unit zone ncomp 0 0 first last)(" blocks: the cells (zone 1), then
// each patch (zone patch+10) as OpenFOAM holds it after reading. Scalar
// empty patches repeat their face cells' values; the numbering of scalar
// patches restarts after the cells for every non-empty patch (v1912's
// shadowed counter), vector patches count on. Values at writePrecision.
#include "vela/utilities/foam_data_to_fluent.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "par_hooks.hpp"
#include "primitive_patch.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "foamDataToFluent";

bool isConstraint(const std::string& t) { return t == "symmetryPlane" || t == "symmetry" || t == "wedge"; }

}  // namespace

int runFoamDataToFluent(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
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
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamDataToFluent [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Write the fields listed in system/foamDataToFluentDict as Fluent data files in\n"
                             "<case>/fluentInterface, as OpenFOAM's foamDataToFluent does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela foamDataToFluent -help)");
            }
        }
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        fs::path rootName = root;
        if (rootName.filename().empty()) rootName = rootName.parent_path();
        const std::string caseName = rootName.filename().string();
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const int prec = control.writePrecision;
        const bool libs = controlDictLibs(root, caseDir);
        const std::vector<std::string> libNames =
            libs ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        // select0 moves the time to the first selected one before the mesh is made.
        std::string startName = "constant";
        if (!times.empty())
            startName = times[0].name;
        else if (!io::listTimes(caseDir).empty())
            startName = io::startTimeDir(caseDir, control).name;

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
        const std::vector<PPoint> meshPts = readMeshPointsDouble(io::polyMeshDir(caseDir, region));
        std::unique_ptr<MeshGeometry> geom;
        std::vector<label> sizes;
        long long nFaces = mesh.nFaces();
        for (const Patch& p : mesh.patches) {
            sizes.push_back(p.size);
            if (p.type != "empty") nFaces += p.size;
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name + " (decomposed cases)");
        }
        const fs::path dictPath = root / "system" / regionPath / "foamDataToFluentDict";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const auto timeDir = [&](const io::TimeDir& t) { return root / t.name / regionPath; };
        const auto num = [&](double v) {
            char b[64];
            std::snprintf(b, sizeof b, "%.*g", prec, v);
            return std::string(b);
        };

        // Read and check everything before writing.
        struct Out {
            std::string name;
            int nc;
            long long unit;
            std::vector<double> cells;
            std::vector<std::vector<double>> patches;
        };
        std::vector<std::vector<Out>> perTime(times.size());
        if (!times.empty() && !fs::exists(dictPath, ec)) throw std::runtime_error("cannot find " + dictPath.string());
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            const io::Dictionary dict = io::readDictionary(dictPath.string(), po);
            for (const char* cls : {"volScalarField", "volVectorField"}) {
                std::vector<std::string> names;
                for (const std::string& n : foamReadDirFiles(timeDir(times[ti]).string()))
                    if (fieldClass((timeDir(times[ti]) / n).string()) == cls) names.push_back(n);
                std::sort(names.begin(), names.end());
                for (const std::string& n : names) {
                    if (!dict.findEntry(n, false, false)) continue;
                    long long unit = 0;
                    {
                        std::int64_t u = 0;
                        if (!dict.readIfPresent(n, u))
                            io::refuse(kTool, dictPath.string() + ": entry " + n + " is not a label");
                        unit = static_cast<long long>(u);
                    }
                    if (unit <= 0) continue;
                    const fs::path path = timeDir(times[ti]) / n;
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
                    o.nc = f.nComponents;
                    o.unit = unit;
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
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                        const Patch& mp = mesh.patches[q];
                        const std::string where = path.string() + ": patch " + mp.name;
                        const std::string& t = f.patches[q].type;
                        if (f.patches[q].dict.findEntry("patchType", false, false))
                            io::refuse(kTool, where + ": patchType entry");
                        std::vector<double> v;
                        if (isCoupledPatchType(mp.type)) {
                            if (!geom) geom = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                            if (t != mp.type || !cyclicPatchValues(mesh, *geom, extras.patches, q, o.nc, o.cells, v))
                                io::refuse(kTool, where + ": coupled patch type " + mp.type);
                        } else if (mp.type == "empty") {
                            if (o.nc == 1)
                                for (label i = 0; i < mp.size; ++i)
                                    v.push_back(o.cells[static_cast<std::size_t>(
                                        mesh.owner[static_cast<std::size_t>(mp.start + i)])]);
                        } else if (isConstraint(mp.type) || isConstraint(t)) {
                            if (t != mp.type)
                                io::refuse(kTool, where + ": field type " + t + " on a " + mp.type + " patch");
                            if (!transformConstraintValues(t, o.nc, mesh, meshPts, mp, o.cells, v)) {
                                if (o.nc != 1)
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
                            v = fixedGradientValues(mesh, *geom, mp,
                                                    io::readPatchEntry(f.patches[q].dict, "gradient", o.nc,
                                                                       static_cast<std::size_t>(mp.size)),
                                                    o.nc, o.cells);
                        } else if (t == "slip") {
                            transformConstraintValues(t, o.nc, mesh, meshPts, mp, o.cells, v);
                        } else {
                            v = patchValueOnRead(f, q, mp, mesh.owner, o.cells, libs, wo, where, kTool, true);
                        }
                        o.patches.push_back(std::move(v));
                    }
                    perTime[ti].push_back(std::move(o));
                }
            }
        }

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << tlog.str();
        out << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << startName
            << "\n\n";
        fs::create_directories(root / "fluentInterface");
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            out << "Time = " << times[ti].name << "\n";
            warnFilesWithoutHeader(kTool, root / times[ti].name / regionPath, times[ti].name);
            std::ostringstream os;
            os << "(0 \"FOAM to Fluent data File\")\n\n";
            os << "(33 (" << mesh.nCells << " " << nFaces << " " << mesh.points.size() << "))\n";
            for (const Out& o : perTime[ti]) {
                out << "    Converting field " << o.name << "\n";
                const auto values = [&](const std::vector<double>& v) {
                    const std::size_t n = v.size() / static_cast<std::size_t>(o.nc);
                    for (std::size_t i = 0; i < n; ++i) {
                        if (o.nc == 1) {
                            os << num(v[i]) << "\n";
                        } else {
                            for (int d = 0; d < 3; ++d) os << num(v[i * 3 + static_cast<std::size_t>(d)]) << " ";
                            os << "\n";
                        }
                    }
                };
                os << "(300 (" << o.unit << " 1 " << o.nc << " 0 0 1 " << mesh.nCells << ")(\n";
                values(o.cells);
                os << "))\n";
                long long written = mesh.nCells;
                for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                    const long long n = static_cast<long long>(o.patches[q].size()) / o.nc;
                    long long first = written;
                    if (o.nc == 1 && mesh.patches[q].type != "empty") first = mesh.nCells;
                    os << "(300 (" << o.unit << " " << q + 10 << " " << o.nc << " 0 0 " << first + 1 << " " << first + n
                       << ")(\n";
                    if (o.nc != 1 || mesh.patches[q].type == "empty") written += n;
                    values(o.patches[q]);
                    os << "))\n";
                }
            }
            out << "\n";
            const fs::path file = root / "fluentInterface" / (caseName + times[ti].name + ".dat");
            std::ofstream f(file, std::ios::binary);
            if (!f) throw std::runtime_error("cannot write " + file.string());
            f << os.str();
        }
        out << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
