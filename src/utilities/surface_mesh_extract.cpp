// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceMeshExtract <output>`: OpenFOAM v1912's surfaceMeshExtract,
// matched black-box:
//  - patches: all (empty ones too) by default; with -patches and/or
//    -excludePatches the non-empty ones a literal of -patches names, or a
//    regex of -patches matches and no -excludePatches pattern does (without
//    -patches: those no -excludePatches pattern matches); then the faceZones
//    of -faceZones, in zone order;
//  - surface zones numbered in the iteration order of OpenFOAM's
//    HashTable(1024) of the patch names, then the faceZone names; faces in
//    patch order then zone order, stably sorted by surface zone; points in
//    order of first use by those faces;
//  - every selected time is converted; with more than one, the file name
//    gets "_<time>" and only the first time is written (static mesh).
#include "vela/utilities/surface_mesh_extract.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "meshed_surface_io.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "surfaceMeshExtract";

// flatOutput(wordRes): N(a "re")
std::string flat(const std::vector<WordRe>& v) {
    std::string s = std::to_string(v.size()) + "(";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) s += ' ';
        s += v[i].regex ? "\"" + v[i].text + "\"" : v[i].text;
    }
    return s + ")";
}

std::string gName(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%g", v);
    return b;
}

}  // namespace

int runSurfaceMeshExtract(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, patchesArg, excludeArg, zonesArg;
    bool havePatches = false, haveExclude = false, haveZones = false, excludeProc = false;
    TimeOptions topt;
    std::vector<std::string> args;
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
            } else if (s == "-patches") {
                patchesArg = value();
                havePatches = true;
            } else if (s == "-excludePatches") {
                excludeArg = value();
                haveExclude = true;
            } else if (s == "-faceZones") {
                zonesArg = value();
                haveZones = true;
            } else if (s == "-excludeProcPatches") {
                excludeProc = true;
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceMeshExtract [-case <dir>] [-region <name>] [-patches <list>]\n"
                             "                           [-excludePatches <list>] [-faceZones <list>]\n"
                             "                           [-excludeProcPatches] [-time <ranges>] [-latestTime]\n"
                             "                           [-noZero] <output.obj|output.stl>\n"
                             "Write boundary patches and faceZones as a surface, as OpenFOAM's\n"
                             "surfaceMeshExtract does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 1) throw std::runtime_error("expected <output> (vela surfaceMeshExtract -help)");
        const std::string userOut = args[0];
        const std::vector<WordRe> include =
            havePatches ? parseWordRes(patchesArg, "-patches", kTool) : std::vector<WordRe>{};
        const std::vector<WordRe> exclude =
            haveExclude ? parseWordRes(excludeArg, "-excludePatches", kTool) : std::vector<WordRe>{};
        const std::vector<WordRe> zonePats =
            haveZones ? parseWordRes(zonesArg, "-faceZones", kTool) : std::vector<WordRe>{};

        const std::string base = fs::path(userOut).filename().string();
        const std::size_t dot = userOut.rfind('.');
        if (base.find('.') == std::string::npos || dot == std::string::npos || dot + 1 == userOut.size())
            throw std::runtime_error("Missing extension on output name " + userOut);
        const std::string ext = userOut.substr(dot + 1);
        if (ext != "obj" && ext != "stl")
            io::refuse(kTool, "output format ." + ext + " (only .obj and ASCII .stl are written)");

        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        topt.withZero = true;  // timeSelector::select0
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to constant/)");
        double startValue = 0;
        std::string startName = "constant";
        if (!io::listTimes(caseDir).empty()) {
            const io::TimeDir st = io::startTimeDir(caseDir, control);
            startValue = st.value;
            startName = st.name;
        }

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name + " (decomposed cases)");

        std::ostream& out = std::cout;
        out << "Create time\n\nExtracting surface from boundaryMesh ...\n\n";
        if (!excludeProc) out << "Including all processor patches.\n\n";
        if (havePatches) out << "Including patches " << flat(include) << "\n\n";
        if (haveExclude) out << "Excluding patches " << flat(exclude) << "\n\n";
        if (!zonePats.empty()) out << "Including faceZones " << flat(zonePats) << "\n\n";
        out << "Reading mesh from time " << gName(startValue) << "\n";
        out << "Create polyMesh " << (region.empty() ? std::string() : region + " ") << "for time = " << startName
            << "\n\n";
        out << tlog.str();

        // Patches.
        std::vector<label> patchIds;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            const Patch& p = mesh.patches[q];
            if (!havePatches && !haveExclude) {
                patchIds.push_back(static_cast<label>(q));
                continue;
            }
            if (p.type == "empty") continue;
            bool accept = false;
            if (!include.empty()) {
                bool literal = false, rx = false;
                for (const WordRe& w : include) {
                    if (!w.regex && w.text == p.name) literal = true;
                    if (w.regex && matchesWordRes({w}, p.name, kTool)) rx = true;
                }
                accept = literal || (rx && !matchesWordRes(exclude, p.name, kTool));
            } else {
                accept = !matchesWordRes(exclude, p.name, kTool);
            }
            if (accept) patchIds.push_back(static_cast<label>(q));
        }
        // faceZones (zone order).
        std::vector<label> zoneIds;
        for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
            if (!zonePats.empty() && matchesWordRes(zonePats, extras.faceZones[z].name, kTool)) {
                zoneIds.push_back(static_cast<label>(z));
                if (static_cast<std::size_t>(z) >= mesh.patches.size())
                    io::refuse(kTool, "faceZone " + extras.faceZones[z].name +
                                          " (its index is past the number of patches: OpenFOAM writes out of bounds)");
                for (const Patch& p : mesh.patches)
                    if (p.name == extras.faceZones[z].name)
                        io::refuse(kTool, "faceZone " + p.name + " named like a patch");
            }

        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            out << "Time [" << ti << "] = " << times[ti].name;
            std::string outName = userOut;
            if (times.size() > 1) {
                if (ti > 0) {
                    out << "  ... no mesh change.\n";
                    continue;
                }
                outName = userOut.substr(0, dot) + "_" + gName(times[ti].value) + "." + ext;
            }
            out << "\n";
            if (!zoneIds.empty()) {
                // ZoneMesh::names(wordRes): a wordList, inline up to 10 names.
                out << "Additionally extracting faceZones ";
                if (zoneIds.size() <= 10) {
                    out << zoneIds.size() << "(";
                    for (std::size_t k = 0; k < zoneIds.size(); ++k)
                        out << (k ? " " : "") << extras.faceZones[static_cast<std::size_t>(zoneIds[k])].name;
                    out << ")\n";
                } else {
                    out << "\n" << zoneIds.size() << "\n(\n";
                    for (label z : zoneIds) out << extras.faceZones[static_cast<std::size_t>(z)].name << "\n";
                    out << ")\n";
                }
            }

            // Compact zone numbering: HashTable(1024) iteration orders.
            FoamHashOrder patchSize(1024), zoneSize(1024);
            for (label q : patchIds) patchSize.insert(mesh.patches[static_cast<std::size_t>(q)].name);
            for (label z : zoneIds) zoneSize.insert(extras.faceZones[static_cast<std::size_t>(z)].name);
            FoamHashOrder compact(1024);
            std::map<std::string, int> compactId;
            for (const std::string& k : patchSize.keys())
                if (compact.insert(k)) compactId[k] = static_cast<int>(compactId.size());
            for (const std::string& k : zoneSize.keys())
                if (compact.insert(k)) compactId[k] = static_cast<int>(compactId.size());

            std::vector<label> faceLabels;
            std::vector<int> zoneOf;
            for (label q : patchIds) {
                const Patch& p = mesh.patches[static_cast<std::size_t>(q)];
                for (label i = 0; i < p.size; ++i) {
                    faceLabels.push_back(p.start + i);
                    zoneOf.push_back(compactId[p.name]);
                }
            }
            for (label z : zoneIds) {
                const io::Zone& fz = extras.faceZones[static_cast<std::size_t>(z)];
                for (label f : fz.labels) {
                    faceLabels.push_back(f);
                    zoneOf.push_back(compactId[fz.name]);
                }
            }
            // Local points in order of first use.
            std::vector<int> local(mesh.points.size(), -1);
            msurf::MeshedSurface surf;
            std::vector<std::vector<int>> faces;
            for (label f : faceLabels) {
                std::vector<int> lf;
                for (label i = 0; i < mesh.faceSize(f); ++i) {
                    const std::size_t g = static_cast<std::size_t>(mesh.face(f)[i]);
                    if (local[g] < 0) {
                        local[g] = static_cast<int>(surf.points.size());
                        const Vec3& x = mesh.points[g];
                        surf.points.push_back(
                            {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
                    }
                    lf.push_back(local[g]);
                }
                faces.push_back(std::move(lf));
            }
            surf.zoneNames.resize(compactId.size());
            for (const auto& [n, id] : compactId) surf.zoneNames[static_cast<std::size_t>(id)] = n;
            for (const std::string& k : compact.keys()) out << "surfZone " << compactId[k] << " : " << k << "\n";
            std::vector<std::size_t> order(faces.size());
            for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return zoneOf[a] < zoneOf[b]; });
            for (std::size_t i : order) {
                surf.faces.push_back(faces[i]);
                surf.zone.push_back(zoneOf[i]);
            }
            const fs::path outPath = fs::path(outName).is_absolute() ? fs::path(outName) : root / outName;
            out << "Writing merged surface to \"" << outPath.lexically_normal().string() << "\"\n";
            if (ext == "obj")
                msurf::writeMeshedObj(outPath.string(), surf, control.writePrecision);
            else
                msurf::writeMeshedStlAscii(outPath.string(), surf, control.writePrecision);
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
