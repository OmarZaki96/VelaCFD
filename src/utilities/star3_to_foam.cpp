// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela star3ToFoam <prefix>`: OpenFOAM 13's star3ToFoam, a pro-STAR v3 mesh
// (<prefix>.vrt, .cel, .bnd, each possibly gzipped) to constant/polyMesh.
//  - .vrt: fixed columns, a 15-character vertex label then three
//    16-character coordinates (atoi/atof), the rest of the line skipped;
//    -scale multiplies the points (unless within 1 +- 1e-15).
//  - .cel: label, 8 vertices, region, type. An 8-vertex cell is a tet,
//    pyramid, tet-wedge, prism, wedge or hex by its repeated vertices
//    (starMesh::addRegularCell, in that order of tests).
//  - .bnd: label, 4 vertices (a triangle when the last two are equal),
//    region, configuration, type word. Each STAR region (in order of first
//    appearance) is a patch named <type><region>: SYMP symmetry, WALL wall,
//    anything else patch.
//  - every boundary face is matched to the first cell face (points in face
//    order, their cells in increasing order, the cell's faces in model
//    order) holding at least three of its points and all of them, and is
//    replaced by that cell face;
//  - points closer than 1/100 of the shortest edge of a cell are merged
//    (each merge set to its lowest label), then unused points are dropped;
//  - the mesh is OpenFOAM's polyMesh from shapes (shape_mesh.hpp) with the
//    default patch "defaultFaces" of type empty, points at precision
//    max(10, writePrecision).
// Refused (not ported): SAMM cells and other multi-line cells, cell type 0,
// wedge and tet-wedge cells, cells whose faces collapse (the polyMesh path),
// couples (<prefix>.cpl), CYCL patches, an existing boundary file.
#include "vela/utilities/star3_to_foam.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "star3ToFoam";

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(std::string(kTool) + ": " + msg); }

std::string readInput(const std::string& path) {
    if (!io::fileExists(path)) fail("cannot read file " + path);
    return io::readFileContents(path);
}

// Fixed-width fields of the vertex file (starMesh::readVtxLabel/Cmpt):
// `width` characters, fewer at the end of the file.
struct FixedReader {
    const std::string& s;
    std::size_t pos = 0;
    bool ok = true;
    std::string take(std::size_t width) {
        if (pos >= s.size()) {
            ok = false;
            return {};
        }
        std::string out = s.substr(pos, width);
        if (pos + width > s.size()) ok = false;
        pos = std::min(s.size(), pos + width);
        return out;
    }
    void toNl() {
        while (pos < s.size() && s[pos] != '\n') ++pos;
        if (pos < s.size())
            ++pos;
        else
            ok = false;
    }
};

std::vector<std::vector<label>> facesOf(const CellShape& c) { return shapeFaces(c); }

double dist(const Vec3& a, const Vec3& b) {
    const double dx = static_cast<double>(a.x) - b.x, dy = static_cast<double>(a.y) - b.y,
                 dz = static_cast<double>(a.z) - b.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

}  // namespace

int runStar3ToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", prefix;
    double scale = 1.0;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-scale" && i + 1 < argv.size()) {
                char* end = nullptr;
                scale = std::strtod(argv[++i].c_str(), &end);
                if (*end) fail("bad -scale value " + argv[i]);
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela star3ToFoam [-case <dir>] [-scale <factor>] <pro-STAR prefix>\n"
                             "Convert a pro-STAR (v3) mesh to OpenFOAM, as OpenFOAM 13's star3ToFoam does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else if (prefix.empty()) {
                prefix = s;
            } else {
                fail("unexpected argument " + s);
            }
        }
        if (prefix.empty()) fail("missing the pro-STAR prefix");
        io::setFoundationDialect(true);
        const io::ControlDict control = io::readControlDict(caseDir);
        std::cout << "Create time\n\n";

        // ---- points ---------------------------------------------------------
        std::vector<Vec3> points;
        std::vector<label> starPointLookup;
        {
            const std::string text = readInput(prefix + ".vrt");
            std::vector<long> labels;
            std::vector<std::array<double, 3>> xyz;
            FixedReader r{text};
            while (true) {
                const std::string l = r.take(15);
                if (!r.ok) break;
                std::array<double, 3> x{};
                for (double& c : x) c = std::atof(r.take(16).c_str());
                r.toNl();
                labels.push_back(std::atol(l.c_str()));
                xyz.push_back(x);
            }
            if (labels.empty()) fail("no points in file " + prefix + ".vrt");
            // (the first pass counts a final line cut short; the second
            // reads every counted line)
            std::cout << "Number of points = " << labels.size() << "\n\n";
            const long maxLabel = *std::max_element(labels.begin(), labels.end());
            if (maxLabel < 0) fail("negative vertex labels");
            starPointLookup.assign(static_cast<std::size_t>(maxLabel) + 1, -1);
            const bool scaled = scale > 1.0 + 1e-15 || scale < 1.0 - 1e-15;
            for (std::size_t p = 0; p < labels.size(); ++p) {
                if (labels[p] < 0) fail("negative vertex label");
                double x[3] = {xyz[p][0], xyz[p][1], xyz[p][2]};
                if (scaled)
                    for (double& c : x) c *= scale;
                points.push_back(Vec3{static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])});
                starPointLookup[static_cast<std::size_t>(labels[p])] = static_cast<label>(p);
            }
        }
        auto pointOf = [&](long star) -> label {
            if (star < 0 || static_cast<std::size_t>(star) >= starPointLookup.size()) return -1;
            return starPointLookup[static_cast<std::size_t>(star)];
        };

        // ---- cells ----------------------------------------------------------
        std::vector<CellShape> shapes;
        {
            std::istringstream in(readInput(prefix + ".cel"));
            long line = 0;
            while (in >> line) {
                long v[8], region = 0, type = 0;
                for (long& x : v) in >> x;
                in >> region >> type;
                if (!in) fail("truncated line in " + prefix + ".cel");
                if (type == 0) io::refuse(kTool, "cells of type 0 (OpenFOAM 13 misreads the cell file after one)");
                if (type == -1) io::refuse(kTool, "SAMM cells");
                std::string rest;
                std::getline(in, rest);
                label l[8];
                for (int i = 0; i < 8; ++i) {
                    l[i] = v[i] != 0 ? pointOf(v[i]) : -1;
                    if (l[i] < 0)
                        fail("cell " + std::to_string(line) + " has an invalid vertex " + std::to_string(v[i]));
                }
                CellShape c;
                if (l[2] == l[3] && l[4] == l[5] && l[5] == l[6] && l[6] == l[7]) {
                    c.model = CellModel::tet;
                    c.v = {l[0], l[1], l[2], l[4]};
                } else if (l[4] == l[5] && l[5] == l[6] && l[6] == l[7]) {
                    c.model = CellModel::pyr;
                    c.v = {l[0], l[1], l[2], l[3], l[4]};
                } else if (l[2] == l[3] && l[4] == l[5] && l[6] == l[7]) {
                    io::refuse(kTool, "tet-wedge cells");
                } else if (l[2] == l[3] && l[6] == l[7]) {
                    c.model = CellModel::prism;
                    c.v = {l[0], l[1], l[2], l[4], l[5], l[6]};
                } else if (l[4] == l[7]) {
                    io::refuse(kTool, "wedge cells");
                } else {
                    c.model = CellModel::hex;
                    c.v.assign(l, l + 8);
                }
                shapes.push_back(std::move(c));
            }
            if (shapes.empty()) fail("no cells in file " + prefix + ".cel");
            std::cout << "Number of cells = " << shapes.size() << "\n\n";
        }

        // ---- boundary -------------------------------------------------------
        std::vector<std::string> names, types;
        std::vector<std::vector<std::vector<label>>> boundary;
        {
            std::istringstream in(readInput(prefix + ".bnd"));
            std::vector<label> patchOfRegion(1000, -1);
            long idx = 0;
            while (in >> idx) {
                long v[4], region = 0, config = 0;
                std::string type;
                for (long& x : v) in >> x;
                in >> region >> config >> type;
                if (!in) fail("truncated line in " + prefix + ".bnd");
                if (region < 0 || region >= 1000) fail("STAR region " + std::to_string(region) + " out of range");
                label& p = patchOfRegion[static_cast<std::size_t>(region)];
                if (p < 0) {
                    p = static_cast<label>(names.size());
                    names.push_back(type + std::to_string(region));
                    types.push_back(type);
                    boundary.emplace_back();
                    std::cout << "Star region " << region << " with type " << type << " is now Foam patch " << p
                              << "\n";
                }
                std::vector<label> f(4);
                for (int i = 0; i < 4; ++i) {
                    f[i] = pointOf(v[i]);
                    if (f[i] < 0)
                        fail("boundary file not consistent with vertex file (vertex " + std::to_string(v[i]) + ")");
                }
                if (f[2] == f[3]) f.pop_back();
                boundary[static_cast<std::size_t>(p)].push_back(std::move(f));
            }
            std::cout << "\nSetting size of boundary to " << names.size() << "\n\n";
            if (names.empty()) io::refuse(kTool, "a boundary file without faces");
            for (std::size_t p = 0; p < names.size(); ++p) {
                const std::string t = types[p];
                if (t == "CYCL") io::refuse(kTool, "CYCL (merged cyclic) patches");
                types[p] = t == "SYMP" ? "symmetry" : t == "WALL" ? "wall" : "patch";
                std::cout << "Foam patch " << p << " is of type " << types[p] << " with name " << names[p] << "\n";
            }
        }
        const std::string outDir = io::polyMeshDir(caseDir);
        if (io::fileExists((fs::path(outDir) / "boundary").string()))
            io::refuse(kTool, "an existing constant/polyMesh/boundary (OpenFOAM keeps its patch types)");
        std::cout << "\nDefault patch type set to empty\n";

        // ---- fixCollapsedEdges: cells whose faces repeat a point ------------
        std::vector<std::vector<std::vector<label>>> cellFaces(shapes.size());
        for (std::size_t c = 0; c < shapes.size(); ++c) {
            cellFaces[c] = facesOf(shapes[c]);
            for (const auto& f : cellFaces[c]) {
                std::vector<label> s = f;
                std::sort(s.begin(), s.end());
                if (std::adjacent_find(s.begin(), s.end()) != s.end())
                    io::refuse(kTool, "cells with collapsed faces (OpenFOAM's polyMesh path)");
            }
        }
        if (io::fileExists(prefix + ".cpl")) io::refuse(kTool, "couples (" + prefix + ".cpl)");
        std::cout << "\nNo couple matches defined.\n";

        // ---- markBoundaryFaces ---------------------------------------------
        std::vector<std::vector<label>> pointCells(points.size());
        for (std::size_t c = 0; c < shapes.size(); ++c)
            for (const auto& f : cellFaces[c])
                for (label p : f) {
                    auto& pc = pointCells[static_cast<std::size_t>(p)];
                    if (std::find(pc.begin(), pc.end(), static_cast<label>(c)) == pc.end())
                        pc.push_back(static_cast<label>(c));
                }
        auto starEqual = [](const std::vector<label>& bf, const std::vector<label>& cf) {
            int nEqual = 0;
            for (label x : cf)
                if (std::find(bf.begin(), bf.end(), x) != bf.end()) ++nEqual;
            if (nEqual < 3) return false;
            for (label x : bf)
                if (std::find(cf.begin(), cf.end(), x) == cf.end()) return false;
            return true;
        };
        std::vector<std::vector<std::pair<label, label>>> boundaryCellFace(boundary.size());
        for (std::size_t p = 0; p < boundary.size(); ++p)
            for (const auto& bf : boundary[p]) {
                bool found = false;
                for (label pt : bf) {
                    for (label c : pointCells[static_cast<std::size_t>(pt)]) {
                        const auto& faces = cellFaces[static_cast<std::size_t>(c)];
                        for (std::size_t k = 0; k < faces.size() && !found; ++k)
                            if (starEqual(bf, faces[k])) {
                                found = true;
                                boundaryCellFace[p].emplace_back(c, static_cast<label>(k));
                            }
                        if (found) break;
                    }
                    if (found) break;
                }
                if (!found) fail("a boundary face of patch " + names[p] + " does not have a neighbour cell");
            }

        // ---- mergeCoupleFacePoints -----------------------------------------
        std::cout << "\nCreating merge sets\n";
        {
            const std::size_t nPoints = points.size();
            std::vector<label> renumber(nPoints, -1);
            const std::size_t mergeIncrement = nPoints / 10;
            std::vector<label> mergeSetID(mergeIncrement, -1);
            label nMergeSets = 0;
            for (std::size_t c = 0; c < cellFaces.size(); ++c) {
                const auto& faces = cellFaces[c];
                double tol = std::numeric_limits<double>::max();
                std::vector<label> cellPoints;
                for (const auto& f : faces) {
                    for (std::size_t e = 0; e < f.size(); ++e)
                        tol = std::min(tol, dist(points[static_cast<std::size_t>(f[e])],
                                                 points[static_cast<std::size_t>(f[(e + 1) % f.size()])]));
                    cellPoints.insert(cellPoints.end(), f.begin(), f.end());
                }
                tol /= 100.0;
                for (std::size_t i = 0; i + 1 < cellPoints.size(); ++i)
                    for (std::size_t j = i; j < cellPoints.size(); ++j) {
                        const label a = cellPoints[i], b = cellPoints[j];
                        if (a == b) continue;
                        if (!(dist(points[static_cast<std::size_t>(a)], points[static_cast<std::size_t>(b)]) < tol))
                            continue;
                        const label sa = renumber[static_cast<std::size_t>(a)],
                                    sb = renumber[static_cast<std::size_t>(b)];
                        if (sa == -1 && sb == -1) {
                            renumber[static_cast<std::size_t>(a)] = renumber[static_cast<std::size_t>(b)] = nMergeSets;
                            mergeSetID[static_cast<std::size_t>(nMergeSets)] = std::min(a, b);
                            ++nMergeSets;
                            if (static_cast<std::size_t>(nMergeSets) >= mergeSetID.size()) {
                                std::cout << "Resizing mergeSetID\n";
                                mergeSetID.resize(mergeSetID.size() + mergeIncrement);
                            }
                        } else if (sa == -1) {
                            renumber[static_cast<std::size_t>(a)] = sb;
                            mergeSetID[static_cast<std::size_t>(sb)] =
                                std::min(a, mergeSetID[static_cast<std::size_t>(sb)]);
                        } else if (sb == -1) {
                            renumber[static_cast<std::size_t>(b)] = sa;
                            mergeSetID[static_cast<std::size_t>(sa)] =
                                std::min(b, mergeSetID[static_cast<std::size_t>(sa)]);
                        } else if (sa != sb) {
                            const label lo = std::min(sa, sb), hi = std::max(sa, sb);
                            for (label& r : renumber)
                                if (r == hi) r = lo;
                            mergeSetID[static_cast<std::size_t>(lo)] = std::min(
                                mergeSetID[static_cast<std::size_t>(lo)], mergeSetID[static_cast<std::size_t>(hi)]);
                        }
                    }
            }
            std::cout << "Finished creating merge sets.  Number of merge sets: " << nMergeSets << ".\n";
            for (std::size_t p = 0; p < nPoints; ++p)
                renumber[p] =
                    renumber[p] < 0 ? static_cast<label>(p) : mergeSetID[static_cast<std::size_t>(renumber[p])];
            for (auto& faces : cellFaces)
                for (auto& f : faces)
                    for (label& x : f) x = renumber[static_cast<std::size_t>(x)];
            for (auto& s : shapes)
                for (label& x : s.v) x = renumber[static_cast<std::size_t>(x)];
            // Points no cell face uses are dropped.
            std::vector<label> used(nPoints, 0);
            for (const auto& faces : cellFaces)
                for (const auto& f : faces)
                    for (label x : f) ++used[static_cast<std::size_t>(x)];
            for (const auto& s : shapes)
                for (label x : s.v)
                    if (!used[static_cast<std::size_t>(x)]) fail("error in point merging");
            label nUsed = 0;
            for (std::size_t p = 0; p < nPoints; ++p) {
                if (used[p] > 0) {
                    used[p] = nUsed;
                    points[static_cast<std::size_t>(nUsed)] = points[p];
                    ++nUsed;
                } else {
                    used[p] = -1;
                }
            }
            std::cout << "Total number of points: " << nPoints << "\nNumber of used points: " << nUsed << "\n";
            points.resize(static_cast<std::size_t>(nUsed));
            std::cout << "Renumbering all faces\n";
            for (auto& faces : cellFaces)
                for (auto& f : faces)
                    for (label& x : f) x = used[static_cast<std::size_t>(x)];
            std::cout << "Renumbering all cell shapes\n";
            for (auto& s : shapes)
                for (label& x : s.v) x = used[static_cast<std::size_t>(x)];
            std::cout << "Renumbering STAR point lookup\n";
        }

        // ---- purgeCellShapes: a shape face no longer among the cell faces -
        for (std::size_t c = 0; c < shapes.size(); ++c)
            for (const auto& f : facesOf(shapes[c])) {
                bool found = false;
                for (const auto& g : cellFaces[c]) found = found || sameFace(f, g);
                if (!found) io::refuse(kTool, "cells purged by point merging (OpenFOAM's polyMesh path)");
            }

        // ---- collectBoundaryFaces -------------------------------------------
        std::cout << "Collecting boundary faces\n";
        std::vector<ShapePatch> patches(boundary.size());
        for (std::size_t p = 0; p < boundary.size(); ++p) {
            patches[p].name = names[p];
            patches[p].type = types[p];
            for (const auto& [c, k] : boundaryCellFace[p])
                patches[p].faces.push_back(cellFaces[static_cast<std::size_t>(c)][static_cast<std::size_t>(k)]);
        }
        std::cout << "Finished collecting boundary faces\n";

        std::cout << "Writing mesh\nThis is a shapeMesh.\nDefault patch type set to empty\nClearing extra storage\n";
        io::MeshExtras extras;
        const PolyMesh mesh = shapeMesh(points, shapes, patches, "defaultFaces", "empty", &extras);
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision);
        std::cout << "Writing polyMesh\n";
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &extras, "constant/polyMesh");
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela star3ToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
