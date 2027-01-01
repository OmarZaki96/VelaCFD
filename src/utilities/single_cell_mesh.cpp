// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela singleCellMesh`: OpenFOAM's singleCellMesh utility. The mesh keeps
// only its boundary faces, all owned by one cell, and goes to region
// "singleCell" (constant/singleCell/polyMesh, with the maps
// patchFaceAgglomeration, patchFaceMap, reverseFaceMap, pointMap and
// reversePointMap). Points are numbered by first use over the boundary faces
// in patch order; every face keeps its vertex order. cellZones are kept
// empty, face and point zones renumbered (internal faces dropped).
//
// Each selected time's volume fields are mapped onto the single cell: the
// cell value is the average of the cells, the patch fields are kept as
// OpenFOAM writes them back after reading. As in OpenFOAM, a field keeps the
// values of the first time it was read at (the later copies are not
// registered) and is written again at every later time.

#include "vela/utilities/single_cell_mesh.hpp"

#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "par_hooks.hpp"
#include "primitive_patch.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "singleCellMesh";

// labelList body as OpenFOAM writes it (between header and footer).
void labelListBody(std::string& s, const std::vector<label>& v, const io::WriteOptions& wo) {
    const std::size_t n = v.size();
    if (wo.binary) {
        s += "\n" + std::to_string(n) + "\n";
        if (n) {
            s += "(";
            s.append(reinterpret_cast<const char*>(v.data()), n * sizeof(label));
            s += ")";
        }
        return;
    }
    bool uniform = n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
    if (uniform) {
        s += std::to_string(n) + "{" + std::to_string(v[0]) + "}";
    } else if (n <= 10) {
        s += std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) {
            if (i) s += " ";
            s += std::to_string(v[i]);
        }
        s += ")";
    } else {
        s += "\n" + std::to_string(n) + "\n(\n";
        for (label x : v) s += std::to_string(x) + "\n";
        s += ")\n";
    }
}

void writeLabelList(const fs::path& path, const char* name, const std::vector<label>& v, const std::string& loc,
                    const io::WriteOptions& wo, const std::string& note = "") {
    std::string s = foamFileHeader("labelList", loc, name, wo);
    if (!note.empty()) {
        const std::size_t c = s.find("    location ");
        s.insert(c, "    note        \"" + note + "\";\n");
    }
    labelListBody(s, v, wo);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, wo.compress);
}

void writeLabelListList(const fs::path& path, const char* name, const std::vector<std::vector<label>>& v,
                        const std::string& loc, const io::WriteOptions& wo) {
    std::string s = foamFileHeader("labelListList", loc, name, wo);
    const std::size_t n = v.size();
    if (n <= 1) {
        s += std::to_string(n) + "(";
        for (const auto& l : v) labelListBody(s, l, wo);
        s += ")";
    } else {
        s += "\n" + std::to_string(n) + "\n(\n";
        for (const auto& l : v) {
            labelListBody(s, l, wo);
            s += "\n";
        }
        s += ")\n";
    }
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, wo.compress);
}

}  // namespace

int runSingleCellMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    TimeOptions topt;
    bool withConstant = false;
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
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela singleCellMesh [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "                           [-constant]\n"
                             "Write the mesh with all internal faces removed to region singleCell and map the\n"
                             "volume fields onto it, as OpenFOAM's singleCellMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela singleCellMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        if (withConstant && fs::is_directory(root / "constant", ec)) times.insert(times.begin(), {0.0, "constant"});
        if (!tlog.str().empty()) io::refuse(kTool, "a -time range OpenFOAM cannot parse");
        if (times.empty()) io::refuse(kTool, "no time selected (OpenFOAM then falls back to constant)");

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type) && p.type != "cyclic")
                io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");

        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << times[0].name << "\n\n";
        std::cout << "Creating singleCell mesh\n\n";

        // The single-cell mesh.
        PolyMesh out;
        out.nCells = 1;
        std::vector<label> reversePointMap(static_cast<std::size_t>(mesh.nPoints()), -1);
        std::vector<label> reverseFaceMap(static_cast<std::size_t>(mesh.nFaces()), -1);
        std::vector<label> pointMap;
        std::vector<std::vector<label>> patchFaceMap(mesh.patches.size());
        out.faceOffsets.push_back(0);
        label coarse = 0;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& mp = mesh.patches[p];
            Patch np = mp;
            np.start = coarse;
            for (label i = 0; i < mp.size; ++i) {
                const label f = mp.start + i;
                patchFaceMap[p].push_back(i);
                reverseFaceMap[static_cast<std::size_t>(f)] = coarse++;
                const label* fv = mesh.face(f);
                const label n = mesh.faceSize(f);
                std::set<label> seen(fv, fv + n);
                if (static_cast<label>(seen.size()) != n)
                    io::refuse(kTool, "face " + std::to_string(f) + " uses a point twice");
                for (label k = 0; k < n; ++k) {
                    label& r = reversePointMap[static_cast<std::size_t>(fv[k])];
                    if (r == -1) {
                        r = static_cast<label>(pointMap.size());
                        pointMap.push_back(fv[k]);
                    }
                    out.faceVertices.push_back(r);
                }
                out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
                out.owner.push_back(0);
            }
            out.patches.push_back(np);
        }
        for (label pt : pointMap) out.points.push_back(mesh.points[static_cast<std::size_t>(pt)]);
        io::MeshExtras ox = extras;
        for (io::Zone& z : ox.cellZones) z.labels.clear();
        for (io::Zone& z : ox.faceZones) {
            io::Zone nz = z;
            nz.labels.clear();
            nz.flipMap.clear();
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                const label nf = reverseFaceMap[static_cast<std::size_t>(z.labels[i])];
                if (nf == -1) continue;
                nz.labels.push_back(nf);
                nz.flipMap.push_back(i < z.flipMap.size() && z.flipMap[i]);
            }
            z = nz;
        }
        for (io::Zone& z : ox.pointZones) {
            std::vector<label> l;
            for (label pt : z.labels)
                if (reversePointMap[static_cast<std::size_t>(pt)] != -1)
                    l.push_back(reversePointMap[static_cast<std::size_t>(pt)]);
            z.labels = l;
        }

        // Fields: read everything before writing anything.
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        io::ParseOptions po;
        po.caseDir = caseDir;
        std::map<std::string, io::FieldData> registry;
        std::vector<std::string> registryOrder;
        std::string log;
        std::vector<std::vector<std::string>> namesAt;
        static const char* classes[] = {"volScalarField", "volVectorField", "volSphericalTensorField",
                                        "volSymmTensorField", "volTensorField"};
        for (const io::TimeDir& t : times) {
            log += "\nTime = " + t.name + "\n";
            const fs::path tdir = root / t.name;
            {
                // IOobjectList's header warnings, in the log's order.
                std::ostringstream warn;
                std::streambuf* old = std::cout.rdbuf(warn.rdbuf());
                warnFilesWithoutHeader(kTool, tdir, t.name);
                std::cout.rdbuf(old);
                log += warn.str();
            }
            // ReadFields: names of each class in sorted order.
            std::map<std::string, std::string> clsOf;
            for (const std::string& n : foamReadDirFiles(tdir.string())) clsOf[n] = fieldClass((tdir / n).string());
            for (const char* cls : classes) {
                bool first = true;
                for (const auto& [name, fcls] : clsOf) {
                    if (fcls != cls) continue;
                    const std::string path = (tdir / name).string();
                    if (std::string(cls) == "volSphericalTensorField")
                        io::refuse(kTool, path + ": volSphericalTensorField fields are not supported yet");
                    log += first ? std::string("Reading ") + cls + ": " + name : " " + name;
                    first = false;
                    io::FieldData f;
                    try {
                        f = io::readField(path, &extras.patches, &sizes, -1, po);
                    } catch (const io::UnsupportedError&) {
                        throw;
                    } catch (const std::exception& e) {
                        io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                    }
                    const int nc = f.nComponents;
                    const std::vector<double> cells = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                    // Constructor-time values (flowRateInletVelocity, cyclicAMI
                    // without a value), then the controlDict libraries' patch
                    // types in their own written form (the identity mapper
                    // keeps them as constructed).
                    evaluateUnsetPatchValues(f, cells, nc, mesh, wo, path, kTool);
                    std::vector<char> libForm(f.patches.size(), 0);
                    if (!libNames.empty()) {
                        for (std::size_t p = 0; p < f.patches.size(); ++p) {
                            const LibraryPatchType how = libraryPatchType(f.className, f.patches[p].type, libNames);
                            if (how == LibraryPatchType::unknown)
                                io::refuse(kTool, path + ": patch " + mesh.patches[p].name + ": " + f.patches[p].type +
                                                      " with controlDict libs whose patch field types are not known");
                            libForm[p] = how == LibraryPatchType::library;
                        }
                        decomposeLibraryForms(f, path, mesh, wo, libNames, kTool);
                    }
                    for (std::size_t p = 0; p < f.patches.size(); ++p) {
                        io::PatchFieldData& pd = f.patches[p];
                        const Patch& mp = mesh.patches[p];
                        std::vector<double> pi;
                        for (label i = 0; i < mp.size; ++i) {
                            const label c = mesh.owner[static_cast<std::size_t>(mp.start + i)];
                            for (int k = 0; k < nc; ++k) pi.push_back(cells[static_cast<std::size_t>(c * nc + k)]);
                        }
                        try {
                            if (!libForm[p]) {
                                writtenForm(pd, pi, nc, mp.size, true, wo, path + ": patch " + mp.name, kTool, f.name);
                                spaceIfGeneric(pd, f.className, libNames, wo);
                            }
                        } catch (const io::UnsupportedError&) {
                            throw;
                        } catch (const std::exception& e) {
                            io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                        }
                        if (noValuePatchTypes().count(pd.type)) pd.hasValue = false;
                        if (mp.size == 0) {
                            const char* empty = wo.binary ? "nonuniform 0" : "nonuniform 0()";
                            std::vector<std::string> keys;
                            for (const io::Entry* e : pd.dict.entries())
                                if (e->isStream() && !e->stream().empty() &&
                                    (e->stream()[0].isWord("uniform") || e->stream()[0].isWord("nonuniform")))
                                    keys.push_back(e->keyword());
                            for (const std::string& k : keys) pd.dict.setText(k, empty);
                            if (pd.hasValue) {
                                pd.valueInPlace = true;
                                pd.value.clear();
                                pd.dict.setText("value", empty);
                            }
                        }
                    }
                    // gAverage: the sum in cell order, divided by the count.
                    std::vector<double> mean(static_cast<std::size_t>(nc), 0.0);
                    for (label c = 0; c < mesh.nCells; ++c)
                        for (int k = 0; k < nc; ++k)
                            mean[static_cast<std::size_t>(k)] += cells[static_cast<std::size_t>(c * nc + k)];
                    for (double& m : mean) m = mean.empty() ? 0 : m / static_cast<double>(mesh.nCells);
                    f.internalUniform = true;
                    f.internal = mean;
                    f.extra = io::Dictionary();
                    f.name = name;
                    if (!registry.count(name)) {
                        registry.emplace(name, std::move(f));
                        registryOrder.push_back(name);
                    }
                }
                if (!first) log += "\n";
            }
            log += "Writing mesh to time " + t.name + "\n";
            namesAt.push_back(registryOrder);
        }

        // Write.
        const fs::path pmOut = root / "constant" / "singleCell" / "polyMesh";
        const std::string loc = "constant/singleCell/polyMesh";
        fs::create_directories(pmOut, ec);
        io::WriteOptions mo = wo;
        mo.pointsMinPrecision = 0;
        io::writePolyMesh(out, pmOut.string(), mo, &ox, loc);
        if (!wo.binary) {
            // The mesh writer has no uniform lists: one owner, no neighbour.
            const std::string note = "nPoints:" + std::to_string(out.nPoints()) +
                                     "  nCells:1  nFaces:" + std::to_string(out.nFaces()) + "  nInternalFaces:0";
            writeLabelList(pmOut / "owner", "owner", out.owner, loc, wo, note);
            writeLabelList(pmOut / "neighbour", "neighbour", {}, loc, wo, note);
        }
        if (ox.cellZones.empty())
            io::writeZones({}, (pmOut / "cellZones").string(), "regIOobject", "cellLabels", mo, loc);
        if (ox.faceZones.empty())
            io::writeZones({}, (pmOut / "faceZones").string(), "regIOobject", "faceLabels", mo, loc);
        if (ox.pointZones.empty())
            io::writeZones({}, (pmOut / "pointZones").string(), "regIOobject", "pointLabels", mo, loc);
        writeLabelListList(pmOut / "patchFaceAgglomeration", "patchFaceAgglomeration", {}, loc, wo);
        writeLabelListList(pmOut / "patchFaceMap", "patchFaceMap", patchFaceMap, loc, wo);
        writeLabelList(pmOut / "reverseFaceMap", "reverseFaceMap", reverseFaceMap, loc, wo);
        writeLabelList(pmOut / "pointMap", "pointMap", pointMap, loc, wo);
        writeLabelList(pmOut / "reversePointMap", "reversePointMap", reversePointMap, loc, wo);
        for (const char* d : {"fvSolution", "fvSchemes"}) {
            const fs::path link = root / "system" / "singleCell" / d;
            if (fs::exists(link, ec)) continue;
            fs::create_directories(link.parent_path(), ec);
            fs::create_symlink(fs::path("..") / d, link, ec);
        }
        // Fields per time: every field read so far, with its first values.
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            const std::string fl = times[ti].name + "/singleCell";
            for (const std::string& name : namesAt[ti])
                io::writeField((root / times[ti].name / "singleCell" / name).string(), registry.at(name), fl, wo);
        }
        std::cout << log << "End\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
