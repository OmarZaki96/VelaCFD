// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela renumberMesh`: renumbers the cells to reduce the bandwidth, as
// OpenFOAM's renumberMesh does with its default CuthillMcKee method:
//  - cells: breadth-first from the first cell of fewest neighbours (among
//    the cells not yet numbered), each cell's neighbours in index order;
//  - internal faces in upper-triangular order of the new cells, turned
//    round where the new owner would be the higher cell; boundary faces and
//    points keep their order;
//  - zones and sets renumbered (zones sorted, face zone flips follow turned
//    faces; sets in the order of their old labels);
//  - the start time's volume, surface and point fields mapped (surface
//    values are not negated on turned faces) and written back as OpenFOAM
//    writes them; the mesh at writePrecision, snappyHexMesh's cellLevel
//    renumbered with the cells.

#include "vela/utilities/renumber_mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <deque>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "par_hooks.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "renumberMesh";

// OpenFOAM's getBand: per cell the largest neighbour-owner difference of the
// faces it is the neighbour of; band = their max, profile = their sum,
// sumSqrIntersect = sum over cells of the squared number of bands crossing.
struct Band {
    label band = 0;
    double profile = 0, sumSqrIntersect = 0;
};
Band getBand(label nCells, const std::vector<label>& owner, const std::vector<label>& neighbour, bool intersect) {
    std::vector<label> cb(static_cast<std::size_t>(nCells), 0);
    for (std::size_t f = 0; f < neighbour.size(); ++f) {
        const label d = neighbour[f] - owner[f];
        cb[static_cast<std::size_t>(neighbour[f])] = std::max(cb[static_cast<std::size_t>(neighbour[f])], d);
    }
    Band b;
    for (label v : cb) {
        b.band = std::max(b.band, v);
        b.profile += 1.0 * v;
    }
    if (intersect) {
        std::vector<double> n(static_cast<std::size_t>(nCells), 0.0);
        for (label c = 0; c < nCells; ++c)
            for (label k = c - cb[static_cast<std::size_t>(c)]; k <= c; ++k) n[static_cast<std::size_t>(k)] += 1.0;
        for (double v : n) b.sumSqrIntersect += v * v;
    }
    return b;
}

std::string gNum(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return buf;
}

void printBand(const char* title, const Band& b, label nCells, bool frontWidth, int precision, bool esi2412 = false) {
    std::cout << title << (esi2412 ? "\n" : " :\n") << "    band           : " << b.band << "\n"
              << "    profile        : " << gNum(b.profile, precision) << "\n";
    if (frontWidth)
        std::cout << "    rms frontwidth : "
                  << gNum(std::sqrt(b.sumSqrIntersect / static_cast<double>(nCells)), precision) << "\n";
    std::cout << "\n";
}

bool backupName(const std::string& name) {
    if (!name.empty() && name.back() == '~') return true;
    for (const char* ext : {".bak", ".BAK", ".old", ".save"})
        if (name.size() > std::strlen(ext) && name.compare(name.size() - std::strlen(ext), std::string::npos, ext) == 0)
            return true;
    return false;
}

}  // namespace

int runRenumberMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    bool overwrite = false, frontWidth = false, latestTime = false, withConstant = false;
    // OpenFOAM 13: overwrite by default (-noOverwrite), -noFields.
    const bool of13 = io::foundationDialect();
    // OpenFOAM v2412: its own log (method line, "Reading fields", timings),
    // -no-fields, and Cuthill-McKee queueing neighbours by their degree.
    const bool esi2412 = !of13 && io::esiVersion() >= 2412;
    const auto wall0 = std::chrono::steady_clock::now();
    const std::clock_t cpu0 = std::clock();
    double tReadMesh = 0, tReadFields = 0, tRenumber = 0, tWrite = 0;
    auto lap = [last = std::chrono::steady_clock::now()]() mutable {
        const auto now = std::chrono::steady_clock::now();
        const double d = std::chrono::duration<double>(now - last).count();
        last = now;
        return d;
    };
    bool noOverwrite = false, deprecatedOverwrite = false, noFields = false, noZero = false;
    if (of13) overwrite = true;
    std::string timeArg;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
                deprecatedOverwrite = of13;
            } else if (s == "-noOverwrite" && of13) {
                noOverwrite = true;
            } else if ((s == "-noFields" && of13) || (s == "-no-fields" && esi2412)) {
                noFields = true;
            } else if (s == "-renumber-method" && esi2412 && i + 1 < argv.size()) {
                if (argv[++i] != "CuthillMcKee") io::refuse(kTool, "-renumber-method " + argv[i]);
            } else if (s == "-frontWidth") {
                frontWidth = true;
            } else if (s == "-latestTime") {
                latestTime = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-noZero") {
                // Accepted; v1912 renumberMesh's time choice does not use it.
                noZero = true;
            } else if (s == "-time" && i + 1 < argv.size()) {
                timeArg = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela renumberMesh [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "       [-frontWidth] [-time <t>] [-latestTime] [-constant] [-noZero]\n"
                             "       [-noOverwrite] [-noFields]   (OpenFOAM 13 cases)\n"
                             "Renumber the cells to reduce the bandwidth (CuthillMcKee), as OpenFOAM's\n"
                             "renumberMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela renumberMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        // The method: only the default (CuthillMcKee, not reversed). As in
        // OpenFOAM, system/renumberMeshDict is read only with -dict.
        {
            fs::path dp(dictPath);
            if (dp.is_relative()) dp = root / dp;
            std::error_code ec;
            if (fs::is_directory(dp, ec)) dp /= "renumberMeshDict";
            if (!dictPath.empty()) {
                io::ParseOptions po;
                po.caseDir = caseDir;
                const io::Dictionary d = io::readDictionary(dp.string(), po);
                const std::string method = d.getOrDefault<std::string>("method", "CuthillMcKee");
                if (method != "CuthillMcKee") io::refuse(kTool, "method " + method);
                for (const char* k : {"sortCoupledFaceCells", "writeMaps", "orderPoints", "renumberPerZone"})
                    if (d.getOrDefault<bool>(k, false)) io::refuse(kTool, std::string(k) + " true");
                if (d.getOrDefault<label>("blockSize", 0) > 0) io::refuse(kTool, "blockSize > 0");
                if (!d.found("writeMaps") && !esi2412)
                    throw std::runtime_error(dp.string() + ": keyword writeMaps is undefined (OpenFOAM stops too)");
                if (esi2412 && !d.found("method"))
                    throw std::runtime_error(dp.string() + ": keyword method is undefined (OpenFOAM stops too)");
                if (const io::Dictionary* c = d.findDict("CuthillMcKeeCoeffs"))
                    if (c->getOrDefault<bool>("reverse", false)) io::refuse(kTool, "CuthillMcKee reverse true");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        // OpenFOAM's addTimeOptions/checkTimeOptions (not controlDict
        // startFrom): the times are constant then the time directories;
        // the first time directory unless -constant (constant then, or when
        // there is none), -time (the closest time directory) or -latestTime.
        double startValue = 0;
        std::string startName = "constant";
        bool select0Warning = false;
        if (of13) {
            // timeSelector::select0: every time directory (0/ too, unless
            // -noZero; constant/ only with -constant), -latestTime the last;
            // none: constant/ with a warning. The mesh is read at the first.
            if (!timeArg.empty()) io::refuse(kTool, "-time on an OpenFOAM 13 case");
            if (noOverwrite) overwrite = false;
            const auto times = io::listTimes(caseDir);
            std::vector<std::pair<double, std::string>> sel;
            if (withConstant) sel.emplace_back(0.0, "constant");
            for (std::size_t k = 0; k < times.size(); ++k) {
                if (latestTime && k + 1 != times.size()) continue;
                if (noZero && times[k].value == 0) continue;
                sel.emplace_back(times[k].value, times[k].name);
            }
            if (latestTime && withConstant && times.empty()) sel.clear();
            if (sel.empty()) {
                select0Warning = true;
                sel.emplace_back(0.0, "constant");
            }
            startValue = sel[0].first;
            startName = sel[0].second;
        } else {
            const auto times = io::listTimes(caseDir);
            std::size_t pick = withConstant || times.empty() ? 0 : 1;  // index in [constant, times...]
            if (!timeArg.empty()) {
                char* end = nullptr;
                const double t = std::strtod(timeArg.c_str(), &end);
                if (end == timeArg.c_str() || *end) throw std::runtime_error("-time " + timeArg + " is not a number");
                if (times.empty()) io::refuse(kTool, "-time without time directories (OpenFOAM crashes)");
                double best = 1e300;
                for (std::size_t k = 0; k < times.size(); ++k)
                    if (std::abs(times[k].value - t) < best) {
                        best = std::abs(times[k].value - t);
                        pick = k + 1;
                    }
            }
            if (latestTime) pick = times.size();
            if (pick > 0) {
                startValue = times[pick - 1].value;
                startName = times[pick - 1].name;
            }
        }
        if (of13)
            for (const char* f : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory", "sets",
                                  "cellProcAddressing", "faceProcAddressing", "pointProcAddressing"}) {
                // (OpenFOAM 13 hexRef8Data: the levels follow their cells
                // and points, written with the mesh; supported in place.)
                const bool levels = std::strcmp(f, "cellLevel") == 0 || std::strcmp(f, "pointLevel") == 0 ||
                                    std::strcmp(f, "level0Edge") == 0;
                if (levels && overwrite) continue;
                if (fs::exists(fs::path(io::polyMeshDir(caseDir, region)) / f) ||
                    fs::exists(fs::path(io::polyMeshDir(caseDir, region)) / (std::string(f) + ".gz")))
                    io::refuse(kTool, std::string(f) + " in the mesh of an OpenFOAM 13 case");
            }
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / regionPath / "polyMesh" / "points", ec) ||
                fs::exists(e.path() / regionPath / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }

        std::cout << "Create time\n\n";
        if (of13) {
            if (select0Warning)
                std::cout << "--> FOAM Warning : \n    From function static Foam::instantList "
                             "Foam::timeSelector::select0(Foam::Time&, const Foam::argList&)\n    in file "
                             "db/Time/timeSelector.C at line 269\n    No time specified or available, "
                             "selecting 'constant'\n";
            std::cout << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << startName
                      << "\n\n";
            if (deprecatedOverwrite)
                std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";
        } else {
            printOptimisationSwitches(control, kTool);
            std::cout << "Create mesh for time = " << startName << "\n\n";
        }
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic") io::refuse(kTool, "processor patch " + p.name);
        const label nCells = mesh.nCells;
        const label nI = mesh.nInternalFaces();
        tReadMesh = lap();
        if (esi2412) {
            std::cout << "Mesh " << (region.empty() ? std::string("region0") : region) << " size: " << nCells << "\n";
            printBand("Before renumbering", getBand(nCells, mesh.owner, mesh.neighbour, frontWidth), nCells, frontWidth,
                      control.writePrecision, true);
            if (!dictPath.empty()) std::cout << "Renumber according to renumberMeshDict\n\n";
            std::cout << "Using renumber-method: CuthillMcKee" << (dictPath.empty() ? " [default]" : "") << "\n";
        } else {
            std::cout << "Mesh size: " << nCells << "\n";
            printBand("Before renumbering", getBand(nCells, mesh.owner, mesh.neighbour, frontWidth), nCells, frontWidth,
                      control.writePrecision);
            std::cout << (dictPath.empty() ? "Using default renumberMethod.\n\n"
                                           : "Renumber according to renumberMeshDict\n\n");
            std::cout << "Selecting renumberMethod CuthillMcKee\n\n";
        }

        // Cuthill-McKee (bandCompression) over the cell-cell graph of
        // decompositionMethod::calcCellCells: internal faces in face order,
        // then cyclic faces, duplicates and self-connections dropped. Each
        // visited cell queues its unvisited neighbours in that order.
        std::vector<std::vector<label>> nbr(static_cast<std::size_t>(nCells));
        for (label f = 0; f < nI; ++f) {
            nbr[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(
                mesh.neighbour[static_cast<std::size_t>(f)]);
            nbr[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(
                mesh.owner[static_cast<std::size_t>(f)]);
        }
        for (const Patch& p : mesh.patches) {
            if (p.type != "cyclic" && p.type != "cyclicSlip") continue;
            const Patch* q = nullptr;
            for (const Patch& r : mesh.patches)
                if (r.name == p.coupling.neighbourPatch) q = &r;
            if (!q || q->size != p.size)
                io::refuse(kTool, "cyclic patch " + p.name + " without a matching neighbour patch");
            for (label i = 0; i < p.size; ++i)
                nbr[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(p.start + i)])].push_back(
                    mesh.owner[static_cast<std::size_t>(q->start + i)]);
        }
        for (label c = 0; c < nCells; ++c) {
            auto& v = nbr[static_cast<std::size_t>(c)];
            std::vector<label> kept;
            for (label n : v)
                if (n != c && std::find(kept.begin(), kept.end(), n) == kept.end()) kept.push_back(n);
            v.swap(kept);
        }
        std::vector<label> order;  // new -> old
        order.reserve(static_cast<std::size_t>(nCells));
        std::vector<char> visited(static_cast<std::size_t>(nCells), 0);
        std::deque<label> queue;
        while (static_cast<label>(order.size()) < nCells) {
            label start = -1;
            for (label c = 0; c < nCells; ++c)
                if (!visited[static_cast<std::size_t>(c)] &&
                    (start < 0 ||
                     nbr[static_cast<std::size_t>(c)].size() < nbr[static_cast<std::size_t>(start)].size()))
                    start = c;
            queue.push_back(start);
            while (!queue.empty()) {
                const label c = queue.front();
                queue.pop_front();
                if (visited[static_cast<std::size_t>(c)]) continue;
                visited[static_cast<std::size_t>(c)] = 1;
                order.push_back(c);
                if (esi2412) {
                    // (v2412 bandCompression: the unvisited neighbours in
                    // ascending degree, stable; v1912 ignores its sort.)
                    std::vector<label> un;
                    for (label n : nbr[static_cast<std::size_t>(c)])
                        if (!visited[static_cast<std::size_t>(n)]) un.push_back(n);
                    std::stable_sort(un.begin(), un.end(), [&](label a, label b) {
                        return nbr[static_cast<std::size_t>(a)].size() < nbr[static_cast<std::size_t>(b)].size();
                    });
                    for (label n : un) queue.push_back(n);
                    continue;
                }
                for (label n : nbr[static_cast<std::size_t>(c)])
                    if (!visited[static_cast<std::size_t>(n)]) queue.push_back(n);
            }
        }
        tRenumber = lap();
        std::vector<label> newCell(static_cast<std::size_t>(nCells));
        for (label i = 0; i < nCells; ++i) newCell[static_cast<std::size_t>(order[static_cast<std::size_t>(i)])] = i;

        // Faces.
        struct IF {
            label owner, neighbour, old;
            bool flipped;
        };
        std::vector<IF> internal;
        internal.reserve(static_cast<std::size_t>(nI));
        for (label f = 0; f < nI; ++f) {
            label o = newCell[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            label n = newCell[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            const bool flip = o > n;
            if (flip) std::swap(o, n);
            internal.push_back({o, n, f, flip});
        }
        std::sort(internal.begin(), internal.end(), [](const IF& a, const IF& b) {
            return std::tie(a.owner, a.neighbour) < std::tie(b.owner, b.neighbour);
        });
        std::vector<label> newFace(static_cast<std::size_t>(mesh.nFaces()));
        std::vector<char> faceFlipped(static_cast<std::size_t>(mesh.nFaces()), 0);
        PolyMesh out;
        out.nCells = nCells;
        out.points = mesh.points;
        out.patches = mesh.patches;
        out.faceOffsets.push_back(0);
        for (const IF& x : internal) {
            const label* v = mesh.face(x.old);
            const label n = mesh.faceSize(x.old);
            out.faceVertices.push_back(v[0]);
            if (x.flipped)
                for (label k = n - 1; k > 0; --k) out.faceVertices.push_back(v[k]);
            else
                for (label k = 1; k < n; ++k) out.faceVertices.push_back(v[k]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            newFace[static_cast<std::size_t>(x.old)] = out.nFaces();
            faceFlipped[static_cast<std::size_t>(x.old)] = x.flipped ? 1 : 0;
            out.owner.push_back(x.owner);
            out.neighbour.push_back(x.neighbour);
        }
        for (label f = nI; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            out.faceVertices.insert(out.faceVertices.end(), v, v + mesh.faceSize(f));
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            newFace[static_cast<std::size_t>(f)] = out.nFaces();
            out.owner.push_back(newCell[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])]);
        }

        // Zones.
        io::MeshExtras ox = extras;
        ox.topoChangeNote = of13;  // (OpenFOAM 13 writes the topology change note)
        for (io::Zone& z : ox.cellZones) {
            for (label& c : z.labels) c = newCell[static_cast<std::size_t>(c)];
            std::sort(z.labels.begin(), z.labels.end());
        }
        for (io::Zone& z : ox.faceZones) {
            std::vector<std::pair<label, bool>> m;
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                const auto f = static_cast<std::size_t>(z.labels[i]);
                const bool fl = i < z.flipMap.size() && z.flipMap[i];
                m.emplace_back(newFace[f], fl != (faceFlipped[f] != 0));
            }
            std::sort(m.begin(), m.end());
            z.labels.clear();
            z.flipMap.clear();
            for (const auto& [f, fl] : m) {
                z.labels.push_back(f);
                z.flipMap.push_back(fl);
            }
        }

        // Fields of the start time: all read before anything is written.
        const std::string outTime = overwrite ? startName : io::timeName(startValue + control.deltaT, control);
        const fs::path tdir = root / startName / regionPath;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        if (fs::is_directory(tdir, ec)) warnFilesWithoutHeader(kTool, tdir, startName);
        // OpenFOAM's ReadFields log: per class (vol, surface, point; scalar to
        // tensor) "Reading <class>: a b" with the names sorted, then the
        // sets of polyMesh/sets, then a blank line. OpenFOAM 13: "Reading
        // geometric fields", one "Reading <class> <name>" line per field in
        // IOobjectList order (the first read warns of patch-group clashes),
        // then a blank line; -noFields reads none.
        if (of13) {
            if (!noFields) {
                std::cout << "Reading geometric fields\n\n";
                if (fs::is_directory(tdir, ec)) {
                    const std::vector<std::string> objects = foamHeadedFiles(tdir);
                    std::map<std::string, std::string> files;
                    for (const auto& [name, cls] : fieldsIn(tdir, true))
                        if (!backupName(name)) files[name] = cls;
                    bool first = true;
                    for (const char* g : {"vol", "surface", "point"})
                        for (const char* t : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"}) {
                            const std::string cls = std::string(g) + t + "Field";
                            for (const std::string& n : foamClassFieldOrder(objects, files, cls)) {
                                std::cout << "Reading " << cls << " " << n << "\n";
                                if (first) patchGroupWarnings(extras.patches);
                                first = false;
                            }
                        }
                }
            }
            std::cout << "\n";
        } else if (esi2412) {
            // v2412 readFields: per class (vol, surface, point; scalar to
            // tensor) "    <class>: a b" with the names sorted; sets are read
            // without naming them.
            if (!noFields) {
                std::cout << "\nReading fields\n";
                if (fs::is_directory(tdir, ec)) {
                    for (const auto& e : fs::directory_iterator(tdir, ec)) {
                        if (!e.is_regular_file(ec)) continue;
                        const std::string c = fieldClass(e.path().string());
                        if (c.size() > 10 && c.compare(c.size() - 10, 10, "::Internal") == 0)
                            io::refuse(kTool, "internal field " + e.path().filename().string() + " (" + c + ")");
                    }
                    std::map<std::string, std::vector<std::string>> byClass;
                    for (const auto& [name, cls] : fieldsIn(tdir, true))
                        if (!backupName(name)) byClass[cls].push_back(name);
                    for (const char* g : {"vol", "surface", "point"})
                        for (const char* t : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"}) {
                            const std::string cls = std::string(g) + t + "Field";
                            const auto it = byClass.find(cls);
                            if (it == byClass.end()) continue;
                            std::cout << "    " << cls << ":";
                            for (const std::string& n : it->second) std::cout << " " << n;
                            std::cout << "\n";
                        }
                }
            }
            std::cout << "\n";
        } else {
            auto group = [](const std::vector<std::pair<std::string, std::string>>& items,
                            const std::vector<std::string>& classes) {
                for (const std::string& c : classes) {
                    std::string line;
                    for (const auto& [name, cls] : items)
                        if (cls == c) line += " " + name;
                    if (!line.empty()) std::cout << "Reading " << c << ":" << line << "\n";
                }
            };
            std::vector<std::pair<std::string, std::string>> items;
            if (fs::is_directory(tdir, ec))
                for (const auto& [name, cls] : fieldsIn(tdir, true))
                    if (!backupName(name)) items.emplace_back(name, cls);
            std::vector<std::string> classes;
            for (const char* g : {"vol", "surface", "point"})
                for (const char* t : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"})
                    classes.push_back(std::string(g) + t + "Field");
            group(items, classes);
            items.clear();
            const fs::path sd = fs::path(pmDir) / "sets";
            if (fs::is_directory(sd, ec))
                for (const auto& e : fs::directory_iterator(sd, ec)) {
                    if (!e.is_regular_file()) continue;
                    std::string name = e.path().filename().string();
                    if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                    items.emplace_back(name, fieldClass((sd / name).string()));
                }
            std::sort(items.begin(), items.end());
            group(items, {"cellSet", "faceSet", "pointSet"});
            std::cout << "\n";
        }
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        if (fs::is_directory(tdir, ec) && !noFields) {
            std::vector<label> sizes;
            for (const Patch& p : mesh.patches) sizes.push_back(p.size);
            io::ParseOptions po;
            po.caseDir = caseDir;
            for (const auto& [name, cls] : fieldsIn(tdir, true)) {
                if (backupName(name)) continue;
                const FieldKind kind = kindOf(cls);
                if (kind == FieldKind::other) continue;
                const std::string path = (tdir / name).string();
                if (cls.find("SphericalTensor") != std::string::npos)
                    io::refuse(kTool, path + ": " + cls + " fields are not supported yet");
                io::FieldData f;
                try {
                    f = kind == FieldKind::point ? io::readField(path, &extras.patches, nullptr, mesh.nPoints(), po)
                                                 : io::readField(path, &extras.patches, &sizes, -1, po);
                } catch (const io::UnsupportedError&) {
                    throw;
                } catch (const std::exception& e) {
                    io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                }
                const int nc = f.nComponents;
                if (kind == FieldKind::point) {
                    pointPatchWrittenForms(f, cls, mesh, libNames, startValue, wo, path, kTool);
                } else {
                    std::vector<double> cells;
                    std::vector<char> libForm(f.patches.size(), 0);
                    if (kind == FieldKind::vol) {
                        cells = f.internalValues(static_cast<std::size_t>(nCells));
                        // Constructor-time values (flowRateInletVelocity without
                        // a value), then the controlDict libraries' patch types
                        // in their own written form.
                        evaluateUnsetPatchValues(f, cells, nc, mesh, wo, path, kTool);
                        // (v2412 constructs more types itself: always.)
                        if (!libNames.empty() || esi2412) {
                            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                                const LibraryPatchType how = libraryPatchType(f.className, f.patches[p].type, libNames);
                                if (how == LibraryPatchType::unknown)
                                    io::refuse(kTool,
                                               path + ": patch " + mesh.patches[p].name + ": " + f.patches[p].type +
                                                   " with controlDict libs whose patch field types are not known");
                                libForm[p] = how == LibraryPatchType::library;
                            }
                            decomposeLibraryForms(f, path, mesh, wo, libNames, kTool);
                            // genericPatchField (v2412) writes its other
                            // entries with every token separated by a space.
                            if (esi2412)
                                for (io::PatchFieldData& pd : f.patches)
                                    if (libraryPatchType(f.className, pd.type, libNames) == LibraryPatchType::generic)
                                        spaceGenericEntries(pd, wo);
                        }
                    }
                    for (std::size_t p = 0; p < f.patches.size(); ++p) {
                        io::PatchFieldData& pd = f.patches[p];
                        const Patch& mp = mesh.patches[p];
                        if (kind == FieldKind::surface) {
                            io::Dictionary od;
                            od.setText("type", pd.type);
                            if (const io::Entry* v = pd.dict.findEntry("value", false, false))
                                od.set("value", v->stream());
                            pd.dict = std::move(od);
                            if (!pd.hasValue && mp.size > 0)
                                io::refuse(kTool,
                                           path + ": patch " + mp.name + ": surface field patch without a value");
                            pd.hasValue = true;
                        } else {
                            std::vector<double> pi;
                            for (label i = 0; i < mp.size; ++i) {
                                const label c = mesh.owner[static_cast<std::size_t>(mp.start + i)];
                                for (int k = 0; k < nc; ++k) pi.push_back(cells[static_cast<std::size_t>(c * nc + k)]);
                            }
                            bool owner = true;
                            if (const io::Entry* e = extras.patches[p].dict.findEntry("neighbourPatch", false, false))
                                if (e->isStream() && !e->stream().empty())
                                    for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                                        if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
                            try {
                                if (!libForm[p])
                                    writtenForm(pd, pi, nc, mp.size, owner, wo, path + ": patch " + mp.name, kTool,
                                                f.name);
                            } catch (const io::UnsupportedError&) {
                                throw;
                            } catch (const std::exception& e) {
                                io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                            }
                            if (pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type)) pd.hasValue = false;
                        }
                        if (mp.size == 0) {
                            const std::string empty = emptyListText(nc == 1   ? "scalar"
                                                                    : nc == 3 ? "vector"
                                                                    : nc == 6 ? "symmTensor"
                                                                              : "tensor",
                                                                    wo.binary);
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
                    // The internal values in the new order.
                    if (!f.internalUniform) {
                        const std::vector<double> old = f.internal;
                        if (kind == FieldKind::vol) {
                            for (label c = 0; c < nCells; ++c)
                                for (int k = 0; k < nc; ++k)
                                    f.internal[static_cast<std::size_t>(newCell[static_cast<std::size_t>(c)] * nc +
                                                                        k)] = old[static_cast<std::size_t>(c * nc + k)];
                        } else {
                            if (old.size() != static_cast<std::size_t>(nI * nc))
                                throw std::runtime_error(path +
                                                         ": internalField size is not the number of internal faces");
                            for (label fo = 0; fo < nI; ++fo)
                                for (int k = 0; k < nc; ++k)
                                    f.internal[static_cast<std::size_t>(newFace[static_cast<std::size_t>(fo)] * nc +
                                                                        k)] =
                                        old[static_cast<std::size_t>(fo * nc + k)];
                        }
                    }
                }
                f.extra = io::Dictionary();
                f.name = name;
                fields.emplace_back(name, std::move(f));
            }
        }

        // Write.
        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            outDir = root / outTime / regionPath / "polyMesh";
            location = (fs::path(outTime) / regionPath / "polyMesh").string();
        }
        tReadFields = lap();
        printBand("After renumbering", getBand(nCells, out.owner, out.neighbour, frontWidth), nCells, frontWidth,
                  control.writePrecision, esi2412);
        std::cout << "Writing mesh to \"" << (overwrite ? std::string("constant") : outTime) << "\"\n";
        // hexRef8Data: read from the mesh's new instance (so only with
        // -overwrite), each present file logged; cellLevel follows its cells,
        // the rest is unchanged. Sizes that do not fit: nothing written.
        if (overwrite) {
            std::vector<label> cellLevel, pointLevel;
            std::optional<double> level0Edge;
            bool sizesFit = true;
            for (const char* n : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"}) {
                const fs::path f = fs::path(pmDir) / n;
                if (!fs::exists(f, ec) && !fs::exists(f.string() + ".gz", ec)) continue;
                const std::string cls = fieldClass(f.string());
                const std::string want = std::strcmp(n, "level0Edge") == 0          ? "uniformDimensionedScalarField"
                                         : std::strcmp(n, "refinementHistory") == 0 ? "refinementHistory"
                                                                                    : "labelList";
                if (cls != want) continue;
                if (!of13) std::cout << "Reading hexRef8 data : " << n << "\n";
                if (std::strcmp(n, "refinementHistory") == 0) io::refuse(kTool, "a refinementHistory file");
                if (std::strcmp(n, "level0Edge") == 0) {
                    level0Edge = io::readDictionary(f.string()).get<double>("value");
                    continue;
                }
                std::vector<label> v = io::readSetLabels(f.string());
                if (std::strcmp(n, "cellLevel") == 0) {
                    sizesFit = sizesFit && static_cast<label>(v.size()) == nCells;
                    cellLevel = std::move(v);
                } else {
                    sizesFit = sizesFit && static_cast<label>(v.size()) == mesh.nPoints();
                    pointLevel = std::move(v);
                }
            }
            if (sizesFit && !cellLevel.empty()) {
                std::vector<label> lv(cellLevel.size());
                for (label c = 0; c < nCells; ++c)
                    lv[static_cast<std::size_t>(newCell[static_cast<std::size_t>(c)])] =
                        cellLevel[static_cast<std::size_t>(c)];
                std::string text = io::fileHeader("labelList", location, "cellLevel", wo);
                const std::size_t at = text.size();
                io::appendLabelList(text, lv.data(), lv.size(), wo);
                // (OpenFOAM 13 and v2412 write a long list after a blank line.)
                if (of13 || esi2412) io::foundationListGap(text, at, wo.binary);
                text += io::fileFooter();
                io::writeFileContents((fs::path(pmDir) / "cellLevel").string(), text, wo.compress);
                // OpenFOAM 13 (hexRef8Data) writes all three back: points keep
                // their order, so pointLevel and level0Edge only change form.
                if ((of13 || esi2412) && !pointLevel.empty()) {
                    std::string pl = io::fileHeader("labelList", location, "pointLevel", wo);
                    const std::size_t pat = pl.size();
                    io::appendLabelList(pl, pointLevel.data(), pointLevel.size(), wo);
                    io::foundationListGap(pl, pat, wo.binary);
                    pl += io::fileFooter();
                    io::writeFileContents((fs::path(pmDir) / "pointLevel").string(), pl, wo.compress);
                }
                if ((of13 || esi2412) && level0Edge) {
                    std::ostringstream ls;
                    ls << io::fileHeader("uniformDimensionedScalarField", location, "level0Edge", wo);
                    ls.precision(control.writePrecision);
                    ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << *level0Edge << ";\n\n"
                       << io::fileFooter();
                    io::writeFileContents((fs::path(pmDir) / "level0Edge").string(), ls.str(), wo.compress);
                }
            }
        }
        io::WriteOptions mo = wo;
        mo.pointsMinPrecision = 0;
        io::writePolyMesh(out, outDir.string(), mo, &ox, location);
        if (ox.cellZones.empty() && !of13)
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
        if (ox.faceZones.empty() && !of13)
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
        if (ox.pointZones.empty() && !of13)
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        const std::string fieldLocation = region.empty() ? outTime : (fs::path(outTime) / regionPath).string();
        for (const auto& [name, f] : fields)
            io::writeField((root / outTime / regionPath / name).string(), f, fieldLocation, wo);

        // Sets, renumbered in the order of their old labels.
        const fs::path setsDir = fs::path(pmDir) / "sets";
        if (fs::is_directory(setsDir, ec)) {
            std::vector<std::pair<std::string, std::string>> sets;
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                const std::string cls = fieldClass((setsDir / name).string());
                if (cls == "cellSet" || cls == "faceSet" || cls == "pointSet") sets.emplace_back(name, cls);
            }
            std::sort(sets.begin(), sets.end());
            for (const auto& [name, cls] : sets) {
                std::vector<label> labels = io::readSetLabels((setsDir / name).string());
                std::sort(labels.begin(), labels.end());
                labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
                for (label& l : labels) {
                    if (cls == "cellSet")
                        l = newCell[static_cast<std::size_t>(l)];
                    else if (cls == "faceSet")
                        l = newFace[static_cast<std::size_t>(l)];
                }
                const fs::path d = outDir / "sets";
                fs::create_directories(d, ec);
                io::WriteOptions so = wo;
                so.binary = false;
                std::string text = io::fileHeader(cls.c_str(), location + "/sets", name, wo);
                io::appendLabelList(text, labels.data(), labels.size(), so);
                text += io::fileFooter();
                io::writeFileContents((d / name).string(), text, wo.compress);
            }
        }
        if (esi2412) {
            // The timings (they differ from run to run), then
            // Time::printExecutionTime.
            tWrite = lap();
            auto t = [&](double v) { return gNum(v, control.writePrecision); };
            const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
            const double cpu = double(std::clock() - cpu0) / CLOCKS_PER_SEC;
            std::cout << "\nTimings:\n    read mesh   : " << t(tReadMesh) << "\n    read fields : " << t(tReadFields)
                      << "\n    decompose   : 0\n    cell-cells  : 0\n    renumber    : " << t(tRenumber)
                      << "\n    write       : " << t(tWrite) << "\nTotalTime = " << t(wall) << " s\n\n"
                      << "ExecutionTime = " << std::round(cpu * 100) / 100 << " s  ClockTime = " << std::llround(wall)
                      << " s\n\nEnd\n\n";
            return 0;
        }
        // (OpenFOAM 13 renumbers sets by default: a blank line first.)
        std::cout << (of13 ? "\nEnd\n\n" : "End\n\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela renumberMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
