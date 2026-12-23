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
//  - the start time's volume, surface and point fields mapped (oriented
//    surface values negated on turned faces) and written back as OpenFOAM
//    writes them; the mesh at writePrecision, snappyHexMesh's cellLevel
//    renumbered with the cells;
//  - also methods random and manual, writeMaps, and -parallel (each
//    processor mesh on its own; processor addressing renumbered).

#include "vela/utilities/renumber_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "par_hooks.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/parallel/comm.hpp"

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

void printBand(const char* title, const Band& b, label nCells, bool frontWidth, int precision) {
    std::cout << title << " :\n"
              << "    band           : " << b.band << "\n"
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
    bool overwrite = false, frontWidth = false, latestTime = false, withConstant = false, parallelRun = false;
    // -processorCase (internal, vela redistributePar): one processor
    // directory renumbered on its own (processor patches kept as they are).
    bool processorCase = false;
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
            } else if (s == "-parallel") {
                parallelRun = true;
            } else if (s == "-processorCase") {
                processorCase = true;
            } else if (s == "-frontWidth") {
                frontWidth = true;
            } else if (s == "-latestTime") {
                latestTime = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-noZero") {
                // Accepted; renumberMesh's time choice does not use it.
            } else if (s == "-time" && i + 1 < argv.size()) {
                timeArg = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela renumberMesh [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "       [-frontWidth] [-time <t>] [-latestTime] [-constant] [-noZero] [-parallel]\n"
                             "Renumber the cells to reduce the bandwidth (CuthillMcKee), as OpenFOAM's\n"
                             "renumberMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela renumberMesh -help)");
            }
        }
        // -parallel (mpirun -np <n>): each process renumbers its own
        // processor mesh (processor faces are not part of the graph), the
        // settings coming from the case's system/.
        const std::string controlCase = caseDir;
        if (parallelRun) {
            int argc0 = 0;
            char** argv0 = nullptr;
            if (!parallel::init(argc0, argv0, true))
                throw std::runtime_error("-parallel: this VelaCFD was built without MPI (VELA_ENABLE_MPI)");
            const int rank = parallel::myRank();
            caseDir = io::fileHandler::processorDir(controlCase, rank);
            if (io::fileHandler::hasCollated(controlCase)) io::refuse(kTool, "-parallel with collated processor data");
            if (!fs::is_directory(caseDir)) throw std::runtime_error("no " + caseDir);
            if (rank != 0) {
                static std::ostream* null = new std::ostream(nullptr);
                std::cout.rdbuf(null->rdbuf());
            }
        }
        auto sumAll = [&](double v) {
            return parallelRun ? static_cast<double>(parallel::sum(static_cast<scalar>(v))) : v;
        };
        auto maxAll = [&](label v) {
            return parallelRun ? static_cast<label>(parallel::max(static_cast<scalar>(v))) : v;
        };
        auto sumLabels = [&](label v) {
            return parallelRun ? static_cast<label>(parallel::sum(static_cast<long long>(v))) : v;
        };
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        // The method: CuthillMcKee (the default, not reversed) or random. As
        // in OpenFOAM, system/renumberMeshDict is read only with -dict.
        std::string method = "CuthillMcKee";
        std::string manualFile;  // manual: the new-to-old cell list (labelIOList in constant)
        bool writeMaps = false;
        {
            fs::path dp(dictPath);
            if (dp.is_relative()) dp = fs::path(controlCase) / dp;
            std::error_code ec;
            if (fs::is_directory(dp, ec)) dp /= "renumberMeshDict";
            if (!dictPath.empty()) {
                io::ParseOptions po;
                po.caseDir = caseDir;
                const io::Dictionary d = io::readDictionary(dp.string(), po);
                method = d.getOrDefault<std::string>("method", "CuthillMcKee");
                if (method != "CuthillMcKee" && method != "random" && method != "manual")
                    io::refuse(kTool, "method " + method);
                if (method == "manual") {
                    const io::Dictionary* c = d.findDict("manualCoeffs");
                    if (!c) throw std::runtime_error(dp.string() + ": manualCoeffs is undefined");
                    manualFile = c->get<std::string>("dataFile");
                }
                for (const char* k : {"sortCoupledFaceCells", "orderPoints", "renumberPerZone"})
                    if (d.getOrDefault<bool>(k, false)) io::refuse(kTool, std::string(k) + " true");
                if (d.getOrDefault<label>("blockSize", 0) > 0) io::refuse(kTool, "blockSize > 0");
                if (!d.found("writeMaps"))
                    throw std::runtime_error(dp.string() + ": keyword writeMaps is undefined (OpenFOAM stops too)");
                writeMaps = d.get<bool>("writeMaps");
                if (const io::Dictionary* c = d.findDict("CuthillMcKeeCoeffs"))
                    if (c->getOrDefault<bool>("reverse", false)) io::refuse(kTool, "CuthillMcKee reverse true");
            }
        }
        const io::ControlDict control = io::readControlDict(controlCase);
        io::WriteOptions wo = control.writeOptions();
        // OpenFOAM's addTimeOptions/checkTimeOptions (not controlDict
        // startFrom): the times are constant then the time directories;
        // the first time directory unless -constant (constant then, or when
        // there is none), -time (the closest time directory) or -latestTime.
        double startValue = 0;
        std::string startName = "constant";
        {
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
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processorCyclic" || (p.type == "processor" && !parallelRun && !processorCase))
                io::refuse(kTool, "processor patch " + p.name);
        const label nCells = mesh.nCells;
        const label nI = mesh.nInternalFaces();
        const label nTotalCells = sumLabels(nCells);
        // getBand per processor; band reduced with max, the sums with sum.
        auto bandAll = [&](Band b) {
            b.band = maxAll(b.band);
            b.profile = sumAll(b.profile);
            b.sumSqrIntersect = sumAll(b.sumSqrIntersect);
            return b;
        };
        std::cout << "Mesh size: " << nTotalCells << "\n";
        printBand("Before renumbering", bandAll(getBand(nCells, mesh.owner, mesh.neighbour, frontWidth)), nTotalCells,
                  frontWidth, control.writePrecision);
        std::cout << (dictPath.empty() ? "Using default renumberMethod.\n\n"
                                       : "Renumber according to renumberMeshDict\n\n");
        if (writeMaps) std::cout << "Writing renumber maps (new to old) to polyMesh.\n\n";
        std::cout << "Selecting renumberMethod " << method << "\n\n";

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
        if (method == "random") {
            // randomRenumber: Random(0), ten sweeps of swaps with a random
            // position (Random::position<label>(0, n - 1)).
            lagrangian::CloudRandom rnd(0);
            order.resize(static_cast<std::size_t>(nCells));
            for (label i = 0; i < nCells; ++i) order[static_cast<std::size_t>(i)] = i;
            for (int iter = 0; iter < 10; ++iter)
                for (label i = 0; i < nCells; ++i) {
                    label j = static_cast<label>(rnd.sample01() * static_cast<double>(nCells));
                    j = std::min(j, nCells - 1);
                    std::swap(order[static_cast<std::size_t>(i)], order[static_cast<std::size_t>(j)]);
                }
        }
        if (method == "manual") {
            // manualRenumber: the list read from the mesh's instance, checked
            // one-to-one.
            const std::vector<label> m = io::readSetLabels(
                ((region.empty() ? fs::path(pmDir).parent_path() : fs::path(pmDir).parent_path().parent_path()) /
                 manualFile)
                    .string());
            if (static_cast<label>(m.size()) != nCells)
                throw std::runtime_error("Size of renumber list does not correspond to the number of points.  Size: " +
                                         std::to_string(m.size()) + " Number of points: " + std::to_string(nCells));
            std::vector<char> seen(static_cast<std::size_t>(nCells), 0);
            for (const label c : m) {
                if (c < 0 || c >= nCells || seen[static_cast<std::size_t>(c)])
                    throw std::runtime_error("Renumbering is not one-to-one (manual renumbering data " + manualFile +
                                             ")");
                seen[static_cast<std::size_t>(c)] = 1;
            }
            order = m;
        }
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
                for (label n : nbr[static_cast<std::size_t>(c)])
                    if (!visited[static_cast<std::size_t>(n)]) queue.push_back(n);
            }
        }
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
        // sets of polyMesh/sets, then a blank line.
        {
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
        const std::vector<std::string> libNames = controlDictLibs(fs::path(controlCase), caseDir)
                                                      ? controlDictLibNames(fs::path(controlCase), caseDir)
                                                      : std::vector<std::string>{};
        if (fs::is_directory(tdir, ec)) {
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
                        if (!libNames.empty()) {
                            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                                const LibraryPatchType how = libraryPatchType(f.className, f.patches[p].type, libNames);
                                if (how == LibraryPatchType::unknown)
                                    io::refuse(kTool,
                                               path + ": patch " + mesh.patches[p].name + ": " + f.patches[p].type +
                                                   " with controlDict libs whose patch field types are not known");
                                libForm[p] = how == LibraryPatchType::library;
                            }
                            decomposeLibraryForms(f, path, mesh, wo, libNames, kTool);
                        }
                    }
                    for (std::size_t p = 0; p < f.patches.size(); ++p) {
                        io::PatchFieldData& pd = f.patches[p];
                        const Patch& mp = mesh.patches[p];
                        if (mp.type == "processor") {
                            // Processor faces keep their order: the patch
                            // as read (its value is not re-evaluated).
                            if (!pd.hasValue)
                                io::refuse(kTool, path + ": processor patch " + mp.name + " without a value");
                            io::Dictionary od;
                            od.setText("type", pd.type);
                            if (const io::Entry* v = pd.dict.findEntry("value", false, false))
                                od.set("value", v->stream());
                            pd.dict = std::move(od);
                        } else if (kind == FieldKind::surface) {
                            io::Dictionary od;
                            od.setText("type", pd.type);
                            if (const io::Entry* v = pd.dict.findEntry("value", false, false))
                                od.set("value", v->stream());
                            if (pd.type == "empty" && !od.found("value")) od.setText("value", "nonuniform 0()");
                            pd.dict = std::move(od);
                            if (!pd.hasValue && mp.size > 0 && pd.type != "empty")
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
                            // Oriented fields change sign on turned faces
                            // (as v1912 maps them). -processorCase
                            // (redistributePar's cell order): fluxes too,
                            // flagged or not (VelaCFD's solvers write phi
                            // without the flag).
                            const auto& ex = f.dimensions.exponents;
                            const bool flux = f.className == "surfaceScalarField" && ex[3] == 0 && ex[4] == 0 &&
                                              ex[2] == -1 && ((ex[0] == 0 && ex[1] == 3) || (ex[0] == 1 && ex[1] == 0));
                            const bool oriented =
                                f.extra.findEntry("oriented", false, false) != nullptr || (processorCase && flux);
                            for (label fo = 0; fo < nI; ++fo) {
                                const double sgn = oriented && faceFlipped[static_cast<std::size_t>(fo)] ? -1.0 : 1.0;
                                for (int k = 0; k < nc; ++k)
                                    f.internal[static_cast<std::size_t>(newFace[static_cast<std::size_t>(fo)] * nc +
                                                                        k)] =
                                        sgn * old[static_cast<std::size_t>(fo * nc + k)];
                            }
                        }
                    }
                }
                {
                    io::Dictionary keep;
                    if (const io::Entry* e = f.extra.findEntry("oriented", false, false); e && e->isStream())
                        keep.set("oriented", e->stream());
                    f.extra = std::move(keep);
                }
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
        // The processor decomposition maps (when present with the mesh's
        // sizes on every processor): cells and faces follow the
        // renumbering, turned faces negated; points keep their order.
        struct ProcMap {
            const char* name;
            std::vector<label> v;
            bool ok = false;
        };
        std::vector<ProcMap> procMaps = {{"cellProcAddressing", {}},
                                         {"faceProcAddressing", {}},
                                         {"pointProcAddressing", {}},
                                         {"boundaryProcAddressing", {}}};
        for (ProcMap& m : procMaps) {
            const fs::path f = fs::path(pmDir) / m.name;
            if (!fs::exists(f, ec) && !fs::exists(f.string() + ".gz", ec)) continue;
            m.v = io::readSetLabels(f.string());
            const std::string nm = m.name;
            const label want = nm == "cellProcAddressing"    ? nCells
                               : nm == "faceProcAddressing"  ? mesh.nFaces()
                               : nm == "pointProcAddressing" ? mesh.nPoints()
                                                             : static_cast<label>(m.v.size());
            bool ok = static_cast<label>(m.v.size()) == want;
            if (parallelRun) ok = !parallel::any(!ok);
            m.ok = ok;
            if (nm == "boundaryProcAddressing") continue;
            if (!ok) {
                std::cout << "Not writing inconsistent processor "
                          << (nm[0] == 'c'   ? "cell"
                              : nm[0] == 'f' ? "face"
                                             : "point")
                          << " decomposition map " << f.string() << "\n";
                continue;
            }
            std::cout << "Renumbering processor "
                      << (nm[0] == 'c'   ? "cell"
                          : nm[0] == 'f' ? "face"
                                         : "point")
                      << " decomposition map " << nm << "\n";
            if (nm == "cellProcAddressing") {
                std::vector<label> nv(m.v.size());
                for (label c = 0; c < nCells; ++c)
                    nv[static_cast<std::size_t>(newCell[static_cast<std::size_t>(c)])] =
                        m.v[static_cast<std::size_t>(c)];
                m.v.swap(nv);
            } else if (nm == "faceProcAddressing") {
                std::vector<label> nv(m.v.size());
                for (label f2 = 0; f2 < mesh.nFaces(); ++f2) {
                    label v = m.v[static_cast<std::size_t>(f2)];
                    if (faceFlipped[static_cast<std::size_t>(f2)]) v = -v;
                    nv[static_cast<std::size_t>(newFace[static_cast<std::size_t>(f2)])] = v;
                }
                m.v.swap(nv);
            }
        }
        printBand("After renumbering", bandAll(getBand(nCells, out.owner, out.neighbour, frontWidth)), nTotalCells,
                  frontWidth, control.writePrecision);
        std::cout << "Writing mesh to \"" << (overwrite ? std::string("constant") : outTime) << "\"\n";
        // hexRef8Data: read from the mesh's new instance (so only with
        // -overwrite), each present file logged; cellLevel follows its cells,
        // the rest is unchanged. Sizes that do not fit: nothing written.
        if (overwrite) {
            std::vector<label> cellLevel;
            bool sizesFit = true;
            for (const char* n : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"}) {
                const fs::path f = fs::path(pmDir) / n;
                if (!fs::exists(f, ec) && !fs::exists(f.string() + ".gz", ec)) continue;
                const std::string cls = fieldClass(f.string());
                const std::string want = std::strcmp(n, "level0Edge") == 0          ? "uniformDimensionedScalarField"
                                         : std::strcmp(n, "refinementHistory") == 0 ? "refinementHistory"
                                                                                    : "labelList";
                if (cls != want) continue;
                std::cout << "Reading hexRef8 data : " << n << "\n";
                if (std::strcmp(n, "refinementHistory") == 0) io::refuse(kTool, "a refinementHistory file");
                if (std::strcmp(n, "level0Edge") == 0) continue;
                std::vector<label> v = io::readSetLabels(f.string());
                if (std::strcmp(n, "cellLevel") == 0) {
                    sizesFit = sizesFit && static_cast<label>(v.size()) == nCells;
                    cellLevel = std::move(v);
                } else {
                    sizesFit = sizesFit && static_cast<label>(v.size()) == mesh.nPoints();
                }
            }
            if (sizesFit && !cellLevel.empty()) {
                std::vector<label> lv(cellLevel.size());
                for (label c = 0; c < nCells; ++c)
                    lv[static_cast<std::size_t>(newCell[static_cast<std::size_t>(c)])] =
                        cellLevel[static_cast<std::size_t>(c)];
                std::string text = io::fileHeader("labelList", location, "cellLevel", wo);
                io::appendLabelList(text, lv.data(), lv.size(), wo);
                text += io::fileFooter();
                io::writeFileContents((fs::path(pmDir) / "cellLevel").string(), text, wo.compress);
            }
        }
        io::WriteOptions mo = wo;
        mo.pointsMinPrecision = 0;
        // processorMeshes::removeFiles: the decomposition maps of the mesh's
        // instance go; the consistent ones are written again.
        for (const char* n : {"pointProcAddressing", "faceProcAddressing", "cellProcAddressing",
                              "boundaryProcAddressing", "procAddressing"}) {
            fs::remove(outDir / n, ec);
            fs::remove(outDir / (std::string(n) + ".gz"), ec);
        }
        io::writePolyMesh(out, outDir.string(), mo, &ox, location);
        auto writeLabels = [&](const char* name, const std::vector<label>& v) {
            std::string text = io::fileHeader("labelList", location, name, mo);
            io::appendLabelList(text, v.data(), v.size(), mo);
            text += io::fileFooter();
            io::writeFileContents((outDir / name).string(), text, mo.compress);
        };
        for (const ProcMap& m : procMaps)
            if (m.ok) writeLabels(m.name, m.v);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        const std::string fieldLocation = (fs::path(outTime) / regionPath).string();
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
        if (writeMaps) {
            // origCellID and cellID (volScalarFields, zeroGradient walls,
            // constraint types on constraint patches, processor patches
            // holding 0), then the new-to-old maps.
            for (const char* name : {"origCellID", "cellID"}) {
                io::FieldData f;
                f.className = "volScalarField";
                f.name = name;
                f.nComponents = 1;
                f.internalUniform = false;
                f.internal.resize(static_cast<std::size_t>(nCells));
                for (label c = 0; c < nCells; ++c)
                    f.internal[static_cast<std::size_t>(c)] =
                        std::strcmp(name, "cellID") == 0 ? c : order[static_cast<std::size_t>(c)];
                for (const Patch& p : mesh.patches) {
                    io::PatchFieldData pd;
                    pd.name = p.name;
                    const bool constraint = p.type == "empty" || p.type == "symmetry" || p.type == "symmetryPlane" ||
                                            p.type == "wedge" || p.type == "cyclic" || p.type == "cyclicSlip" ||
                                            p.type == "processor";
                    pd.type = constraint ? p.type : "zeroGradient";
                    pd.dict.setText("type", pd.type);
                    if (p.type == "processor" || p.type == "cyclic" || p.type == "cyclicSlip") {
                        pd.hasValue = true;
                        pd.valueUniform = true;
                        pd.value = {0.0};
                    }
                    f.patches.push_back(std::move(pd));
                }
                io::writeField((root / outTime / regionPath / name).string(), f,
                               (fs::path(outTime) / regionPath).string(), wo);
            }
            std::cout << "\nWritten current cellID and origCellID as volScalarField for use in postprocessing.\n\n";
            std::vector<label> faceMap(static_cast<std::size_t>(mesh.nFaces())),
                pointMap(static_cast<std::size_t>(mesh.nPoints()));
            for (label f2 = 0; f2 < mesh.nFaces(); ++f2)
                faceMap[static_cast<std::size_t>(newFace[static_cast<std::size_t>(f2)])] = f2;
            for (label q = 0; q < mesh.nPoints(); ++q) pointMap[static_cast<std::size_t>(q)] = q;
            writeLabels("cellMap", order);
            writeLabels("faceMap", faceMap);
            writeLabels("pointMap", pointMap);
        }
        std::cout << "End\n\n";
        if (parallelRun) std::cout << "Finalising parallel run\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela renumberMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
