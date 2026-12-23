// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRblockMesh`: OpenFOAM v1912's PDRblockMesh. One rectilinear block
// from system/PDRblockMeshDict: per direction, control `points` (times
// `scale`), `nCells` per segment and expansion `ratios` (negative = the
// inverse; geometric spacing x0 + d (1 - g^i)/(1 - g^n), g = r^(1/(n-1))).
// Points are numbered i fastest, then j, then k; internal faces cell by
// cell (x-max, y-max, z-max face); boundary faces per patch in its sorted
// shape faces (0/1 x-min/max: k then j, 2/3 y: i then k, 4/5 z: i then j).
// Shape faces no patch names go to `defaultPatch` (defaultFaces, empty).
#include "vela/utilities/pdr_block_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "PDRblockMesh";

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

// Info output at the controlDict's writePrecision.
struct Out {
    int precision = 6;
    // v2412's flatOutput: (a b ...), without the size.
    bool esi24 = false;
    std::string num(double v) const {
        std::ostringstream os;
        os.precision(precision);
        os << v;
        return os.str();
    }
    // flatOutput: N(a b ...), N{a} when all N > 1 entries are equal.
    template <class T>
    std::string flat(const std::vector<T>& v) const {
        auto str = [&](const T& x) {
            if constexpr (std::is_floating_point_v<T>)
                return num(x);
            else
                return std::to_string(x);
        };
        bool uniform = v.size() > 1 && !esi24;
        for (std::size_t i = 1; uniform && i < v.size(); ++i) uniform = v[i] == v[0];
        if (uniform) return std::to_string(v.size()) + "{" + str(v[0]) + "}";
        std::string s = (esi24 ? std::string() : std::to_string(v.size())) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + str(v[i]);
        return s + ")";
    }
};

// (`expand`: v2412's top-level expansion type, uniform | ratio | relative.)
std::vector<double> gridControl(const io::Dictionary& dict, int cmpt, double scale, const Out& out, bool verbose = true,
                                const std::string& expand = "ratio") {
    static const char* const names[] = {"x", "y", "z"};
    const std::string where = std::string(names[cmpt]) + " direction";
    if (verbose) std::cout << "Reading grid control for " << names[cmpt] << " direction\n";
    std::vector<double> knots = dict.get<std::vector<double>>("points");
    if (knots.size() < 2) fatal("Must define at least two control points: in " + where);
    if (scale > 0)
        for (double& k : knots) k *= scale;
    for (std::size_t i = 1; i < knots.size(); ++i)
        if (knots[i] <= knots[0])
            fatal("Points in " + std::string(names[cmpt]) + " direction do not increase monotonically\n" +
                  out.flat(knots));
    if (verbose) std::cout << "    points : " << out.flat(knots) << "\n";
    const std::vector<label> divisions = dict.get<std::vector<label>>("nCells");
    label total = 0;
    for (label n : divisions) {
        total += n;
        if (n < 1) fatal("Negative or zero divisions: in " + where);
    }
    const std::size_t nSegments = knots.size() - 1;
    if (divisions.size() != nSegments) fatal("Mismatch in number of divisions and number of points: in " + where);
    if (verbose) std::cout << "    nCells : " << out.flat(divisions) << "\n";
    std::vector<double> ratios;
    if (dict.found("ratios")) ratios = dict.get<std::vector<double>>("ratios");
    for (double& r : ratios)
        if (r < 0) r = 1.0 / (-r);
    if (!ratios.empty() && ratios.size() != nSegments)
        fatal("Mismatch in number of expansion ratios and divisions: in " + where);
    if (out.esi24) {
        // v2412: no ratios = uniform spacing (said unless asked for);
        // `relative` ratios are per cell, the geometric one r^(n-1).
        if (ratios.empty()) {
            ratios.assign(nSegments, 1.0);
            if (verbose && expand != "uniform") std::cout << "Warning: no 'ratios', use uniform spacing\n";
        } else if (expand == "uniform") {
            ratios.assign(nSegments, 1.0);
        } else if (expand == "relative") {
            if (verbose) std::cout << "  relative : " << out.flat(ratios) << "\n";
            for (std::size_t s = 0; s < nSegments; ++s)
                ratios[s] = divisions[s] > 1 ? std::pow(ratios[s], double(divisions[s] - 1)) : 1.0;
            if (verbose) std::cout << "    ratios : " << out.flat(ratios) << "\n";
        } else if (verbose) {
            std::cout << "    ratios : " << out.flat(ratios) << "\n";
        }
    } else if (ratios.empty()) {
        ratios.assign(nSegments, 1.0);
        if (verbose) std::cout << "Warning: 'ratios' not specified, using constant spacing\n";
    } else if (verbose) {
        std::cout << "    ratios : " << out.flat(ratios) << "\n";
    }
    std::vector<double> grid(static_cast<std::size_t>(total) + 1);
    std::size_t start = 0;
    for (std::size_t s = 0; s < nSegments; ++s) {
        const label n = divisions[s];
        const double r = ratios[s];
        double* p = grid.data() + start;
        start += static_cast<std::size_t>(n);
        p[0] = knots[s];
        p[n] = knots[s + 1];
        const double dist = p[n] - p[0];
        if (std::abs(r - 1) <= 1.0e-300) {  // equal(r, 1): within VSMALL
            for (label i = 1; i < n; ++i) p[i] = p[0] + (dist * i) / n;
        } else {
            const double g = n > 1 ? std::pow(r, 1.0 / (n - 1)) : 0.0;
            for (label i = 1; i < n; ++i) p[i] = p[0] + dist * (1.0 - std::pow(g, i)) / (1.0 - std::pow(g, n));
        }
    }
    return grid;
}

struct BoundaryEntry {
    std::string name, type;
    std::vector<int> faces;
    label size = 0;
};

// v2412's `expansion` (uniform | ratio | relative; default ratio).
std::string expansionType(const io::Dictionary& dict, const Out& out) {
    if (!out.esi24) return "ratio";
    const std::string e = dict.getOrDefault<std::string>("expansion", "ratio");
    if (e != "uniform" && e != "ratio" && e != "relative") fatal("expansion " + e + " (uniform, ratio or relative)");
    return e;
}

}  // namespace

std::array<std::vector<double>, 3> readPDRblockGrid(const io::Dictionary& dict, int precision) {
    Out out;
    out.precision = precision;
    out.esi24 = !io::foundationDialect() && io::esiVersion() >= 2412;
    const double scale = dict.getOrDefault<double>("scale", -1.0);
    std::array<std::vector<double>, 3> grid;
    for (int c = 0; c < 3; ++c)
        grid[static_cast<std::size_t>(c)] = gridControl(dict.subDict(c == 0   ? "x"
                                                                     : c == 1 ? "y"
                                                                              : "z"),
                                                        c, scale, out, false, expansionType(dict, out));
    return grid;
}

int runPDRblockMesh(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", dictPath, timeName;
        bool noClean = false, noOuter = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-time" && i + 1 < argv.size()) {
                timeName = argv[++i];
            } else if (s == "-noClean") {
                noClean = true;
            } else if (s == "-no-outer") {
                noOuter = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela PDRblockMesh [-case <dir>] [-dict <file>] [-noClean] [-no-outer] [-time <time>]\n"
                       "Create a rectilinear polyMesh from system/PDRblockMeshDict, as OpenFOAM's\n"
                       "PDRblockMesh does.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        Out out;
        out.precision = wo.precision > 0 ? wo.precision : 6;
        const bool esi24 = !io::foundationDialect() && io::esiVersion() >= 2412;
        out.esi24 = esi24;
        if (noOuter && !esi24) io::refuse(kTool, "-no-outer (an OpenFOAM v2412 option)");
        std::string instance = "constant";
        bool useTime = false;
        if (!timeName.empty() && timeName != "constant") {
            char* end = nullptr;
            std::strtod(timeName.c_str(), &end);
            if (end == timeName.c_str() || *end)
                fatal("Bad input value: " + timeName + "Should be a scalar or 'constant'");
            instance = timeName;
            useTime = true;
        }
        std::string shownDict;
        if (dictPath.empty()) {
            dictPath = (fs::path(caseDir) / "system" / "PDRblockMeshDict").string();
            shownDict = "system/PDRblockMeshDict";
        } else {
            shownDict = dictPath;
            if (fs::path(dictPath).is_relative()) dictPath = (fs::path(caseDir) / dictPath).string();
        }
        std::cout << "Create time\n\nCreating PDRblockMesh from \"" << shownDict << "\"\n";
        io::ParseOptions popts;
        const io::Dictionary dict = io::readDictionary(dictPath, popts);

        const double scale = dict.getOrDefault<double>("scale", -1.0);
        std::array<std::vector<double>, 3> grid;
        for (int c = 0; c < 3; ++c)
            grid[static_cast<std::size_t>(c)] = gridControl(dict.subDict(c == 0   ? "x"
                                                                         : c == 1 ? "y"
                                                                                  : "z"),
                                                            c, scale, out, true, expansionType(dict, out));
        const label ni = static_cast<label>(grid[0].size()) - 1, nj = static_cast<label>(grid[1].size()) - 1,
                    nk = static_cast<label>(grid[2].size()) - 1;
        auto nBoundaryFaces = [&](int shapeFace) -> label {
            switch (shapeFace / 2) {
                case 0:
                    return nj * nk;
                case 1:
                    return ni * nk;
                default:
                    return ni * nj;
            }
        };

        // Boundary entries.
        std::cout << "Reading boundary entries\n";
        std::vector<BoundaryEntry> patches;
        std::set<int> handled;
        if (dict.found("boundary")) {
            const io::TokenList& t = dict.lookupStream("boundary");
            std::size_t i = 0;
            auto where = [&] { return dictPath + "/boundary"; };
            if (i < t.size() && t[i].isLabel()) ++i;
            if (i >= t.size() || !t[i].isPunct('(')) fatal(where() + ": expected a list of patch entries");
            for (++i; i < t.size() && !t[i].isPunct(')');) {
                if (!t[i].isStringOrWord()) fatal(where() + ": expected a patch name");
                BoundaryEntry b;
                b.name = t[i++].text;
                if (i >= t.size() || !t[i].isPunct('{'))
                    fatal("Entry " + b.name + " in boundary section is not a valid dictionary.");
                std::string body;
                int depth = 1;
                for (++i; i < t.size(); ++i) {
                    if (t[i].isPunct('{')) ++depth;
                    if (t[i].isPunct('}') && --depth == 0) break;
                    body += t[i].toString() + " ";
                }
                ++i;
                const io::Dictionary pd = io::parseDictionary(body, where() + "/" + b.name);
                b.type = pd.get<std::string>("type");
                const std::vector<label> faceLabels = pd.get<std::vector<label>>("faces");
                std::set<int> faces(faceLabels.begin(), faceLabels.end());
                if (faces.size() != faceLabels.size())
                    std::cout << "Warning: Patch: " << b.name << ": Ignoring duplicate face ids\n";
                label invalid = 0;
                for (auto it = faces.begin(); it != faces.end();)
                    if (*it < 0 || *it > 5) {
                        it = faces.erase(it);
                        ++invalid;
                    } else {
                        ++it;
                    }
                if (invalid)
                    std::cout << "Warning: Patch: " << b.name << ": Ignoring " << invalid
                              << " faces with invalid identifiers\n";
                label dup = 0;
                for (auto it = faces.begin(); it != faces.end();)
                    if (handled.count(*it)) {
                        it = faces.erase(it);
                        ++dup;
                    } else {
                        ++it;
                    }
                if (dup)
                    std::cout << "Warning: Patch: " << b.name << ": Ignoring " << dup
                              << " faces, which were already handled\n";
                handled.insert(faces.begin(), faces.end());
                b.faces.assign(faces.begin(), faces.end());
                for (int f : b.faces) b.size += nBoundaryFaces(f);
                patches.push_back(std::move(b));
            }
        }
        {
            BoundaryEntry b;
            for (int f = 0; f < 6; ++f)
                if (!handled.count(f)) b.faces.push_back(f);
            if (!b.faces.empty()) {
                b.name = "defaultFaces";
                b.type = "empty";
                for (int f : b.faces) b.size += nBoundaryFaces(f);
                if (const io::Dictionary* d = dict.findDict("defaultPatch")) {
                    b.name = d->getOrDefault<std::string>("name", b.name);
                    b.type = d->getOrDefault<std::string>("type", b.type);
                }
                patches.push_back(std::move(b));
            }
        }
        for (std::size_t p = 0; p < patches.size(); ++p)
            std::cout << "    patch: " << p << " (size: " << patches[p].size << " type: " << patches[p].type
                      << ") name: " << patches[p].name << " faces: " << out.flat(patches[p].faces) << "\n";
        // v2412's outer region (none | extend | box | sphere): reported; an
        // active one is meshed by blockMesh generation (not ported) unless
        // -no-outer.
        if (esi24) {
            std::string outerType = "none";
            const io::Dictionary* od = dict.findDict("outer");
            if (od) outerType = od->getOrDefault<std::string>("type", "none");
            if (outerType != "none" && outerType != "extend" && outerType != "box" && outerType != "sphere")
                fatal("outer: unknown type " + outerType + " (none, extend, box or sphere)");
            if (outerType == "none") {
                std::cout << "No outer region\n";
            } else {
                if (!noOuter)
                    io::refuse(kTool, "an active outer region (type " + outerType +
                                          "; v2412 meshes it by blockMesh generation)");
                // getLazyPair: one value or a pair.
                auto pair = [&](const char* key) {
                    const io::TokenList& t = od->lookupStream(key);
                    std::vector<double> v;
                    for (const auto& tk : t)
                        if (tk.isNumber()) v.push_back(tk.number());
                    if (v.size() == 1) v.push_back(v[0]);
                    if (v.size() != 2) fatal(std::string("outer: ") + key + " must be one value or a pair");
                    return v;
                };
                const std::vector<double> sizes = pair("size"), cells = pair("nCells");
                std::cout << "Has outer region: " << outerType
                          << "\n onGround : " << (od->getOrDefault<bool>("onGround", false) ? "true" : "false")
                          << "\n    sizes : (" << out.num(sizes[0]) << " " << out.num(sizes[1]) << ")\n   nCells : ("
                          << static_cast<long>(cells[0]) << " " << static_cast<long>(cells[1]) << ")\n";
            }
        }

        if (useTime) std::cout << "Writing polyMesh to " << instance << "\n\n";
        const fs::path outDir = fs::path(caseDir) / instance / "polyMesh";
        if (!noClean && fs::exists(outDir)) {
            std::cout << "Deleting polyMesh directory \"" << (fs::path(instance) / "polyMesh").string() << "\"\n";
            fs::remove_all(outDir);
        }
        std::cout << "\nCreating polyMesh from PDRblockMesh\n";
        if (esi24)
            std::cout << (noOuter ? "Outer region disabled, using ijk generation\n"
                                  : "Outer region is inactive, using ijk generation\n");

        PolyMesh mesh;
        auto pointLabel = [&](label i, label j, label k) { return i + (ni + 1) * (j + (nj + 1) * k); };
        auto cellLabel = [&](label i, label j, label k) { return i + ni * (j + nj * k); };
        mesh.points.reserve(static_cast<std::size_t>((ni + 1) * (nj + 1) * (nk + 1)));
        for (label k = 0; k <= nk; ++k)
            for (label j = 0; j <= nj; ++j)
                for (label i = 0; i <= ni; ++i)
                    mesh.points.push_back(Vec3{static_cast<scalar>(grid[0][static_cast<std::size_t>(i)]),
                                               static_cast<scalar>(grid[1][static_cast<std::size_t>(j)]),
                                               static_cast<scalar>(grid[2][static_cast<std::size_t>(k)])});
        mesh.nCells = ni * nj * nk;
        mesh.faceOffsets.assign(1, 0);
        auto addFace = [&](std::array<label, 4> f, label own) {
            for (label p : f) mesh.faceVertices.push_back(p);
            mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
            mesh.owner.push_back(own);
        };
        for (label k = 0; k < nk; ++k)
            for (label j = 0; j < nj; ++j)
                for (label i = 0; i < ni; ++i) {
                    const label c = cellLabel(i, j, k);
                    if (i < ni - 1) {
                        addFace({pointLabel(i + 1, j, k), pointLabel(i + 1, j + 1, k), pointLabel(i + 1, j + 1, k + 1),
                                 pointLabel(i + 1, j, k + 1)},
                                c);
                        mesh.neighbour.push_back(cellLabel(i + 1, j, k));
                    }
                    if (j < nj - 1) {
                        addFace({pointLabel(i, j + 1, k), pointLabel(i, j + 1, k + 1), pointLabel(i + 1, j + 1, k + 1),
                                 pointLabel(i + 1, j + 1, k)},
                                c);
                        mesh.neighbour.push_back(cellLabel(i, j + 1, k));
                    }
                    if (k < nk - 1) {
                        addFace({pointLabel(i, j, k + 1), pointLabel(i + 1, j, k + 1), pointLabel(i + 1, j + 1, k + 1),
                                 pointLabel(i, j + 1, k + 1)},
                                c);
                        mesh.neighbour.push_back(cellLabel(i, j, k + 1));
                    }
                }
        auto addBoundary = [&](int shapeFace) {
            switch (shapeFace) {
                case 0:
                    for (label k = 0; k < nk; ++k)
                        for (label j = 0; j < nj; ++j)
                            addFace({pointLabel(0, j, k), pointLabel(0, j, k + 1), pointLabel(0, j + 1, k + 1),
                                     pointLabel(0, j + 1, k)},
                                    cellLabel(0, j, k));
                    break;
                case 1:
                    for (label k = 0; k < nk; ++k)
                        for (label j = 0; j < nj; ++j)
                            addFace({pointLabel(ni, j, k), pointLabel(ni, j + 1, k), pointLabel(ni, j + 1, k + 1),
                                     pointLabel(ni, j, k + 1)},
                                    cellLabel(ni - 1, j, k));
                    break;
                case 2:
                    for (label i = 0; i < ni; ++i)
                        for (label k = 0; k < nk; ++k)
                            addFace({pointLabel(i, 0, k), pointLabel(i + 1, 0, k), pointLabel(i + 1, 0, k + 1),
                                     pointLabel(i, 0, k + 1)},
                                    cellLabel(i, 0, k));
                    break;
                case 3:
                    for (label i = 0; i < ni; ++i)
                        for (label k = 0; k < nk; ++k)
                            addFace({pointLabel(i, nj, k), pointLabel(i, nj, k + 1), pointLabel(i + 1, nj, k + 1),
                                     pointLabel(i + 1, nj, k)},
                                    cellLabel(i, nj - 1, k));
                    break;
                case 4:
                    for (label i = 0; i < ni; ++i)
                        for (label j = 0; j < nj; ++j)
                            addFace({pointLabel(i, j, 0), pointLabel(i, j + 1, 0), pointLabel(i + 1, j + 1, 0),
                                     pointLabel(i + 1, j, 0)},
                                    cellLabel(i, j, 0));
                    break;
                default:
                    for (label i = 0; i < ni; ++i)
                        for (label j = 0; j < nj; ++j)
                            addFace({pointLabel(i, j, nk), pointLabel(i + 1, j, nk), pointLabel(i + 1, j + 1, nk),
                                     pointLabel(i, j + 1, nk)},
                                    cellLabel(i, j, nk - 1));
                    break;
            }
        };
        io::MeshExtras extras;
        for (const BoundaryEntry& b : patches) {
            Patch p;
            p.name = b.name;
            p.type = b.type;
            p.start = mesh.nFaces();
            for (int f : b.faces) addBoundary(f);
            p.size = mesh.nFaces() - p.start;
            mesh.patches.push_back(p);
            io::Dictionary pd;
            pd.setText("type", b.type);
            extras.patches.push_back(patchEntry(b.name, pd, kTool));
        }

        std::cout << "\nWriting polyMesh with 0 cellZones\n";
        {
            std::error_code ec;
            for (const char* f : {"points", "faces", "owner", "neighbour", "cells", "boundary", "pointZones",
                                  "faceZones", "cellZones", "meshModifiers", "parallelData", "sets"})
                for (const std::string& suffix : {std::string(), std::string(".gz")})
                    fs::remove_all(outDir / (std::string(f) + suffix), ec);
        }
        fs::create_directories(outDir);
        io::writePolyMesh(mesh, outDir.string(), wo, &extras, instance + "/polyMesh");

        // boundBox of the points (the control points need only exceed the
        // first one, so the last is not always the largest).
        std::array<double, 3> lo, hi;
        for (std::size_t c = 0; c < 3; ++c) {
            lo[c] = *std::min_element(grid[c].begin(), grid[c].end());
            hi[c] = *std::max_element(grid[c].begin(), grid[c].end());
        }
        std::cout << "----------------\nMesh Information\n----------------\n"
                  << "  boundingBox: (" << out.num(lo[0]) << " " << out.num(lo[1]) << " " << out.num(lo[2]) << ") ("
                  << out.num(hi[0]) << " " << out.num(hi[1]) << " " << out.num(hi[2]) << ")\n"
                  << "  nPoints: " << mesh.nPoints() << "\n  nCells: " << mesh.nCells << "\n  nFaces: " << mesh.nFaces()
                  << "\n  nInternalFaces: " << mesh.nInternalFaces()
                  << "\n----------------\nPatches\n----------------\n";
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            std::cout << "  patch " << p << " (start: " << mesh.patches[p].start << " size: " << mesh.patches[p].size
                      << ") name: " << mesh.patches[p].name << "\n";
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela PDRblockMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
