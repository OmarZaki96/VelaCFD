// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela kivaToFoam`: converts a KIVA-3/KIVA-3V grid (otape17) as OpenFOAM
// v1912's kivaToFoam does.
//
// The file: a title line, "ncells npoints nregs", per point "i x y z fv
// [idface]" (cm; idface in KIVA-3V only), per point "i1 i3 i4 i8 f bcl bcf
// bcb idreg", then "mtable" (must not be 0) and per point "i im jm km".
// Every point with f > 0 starts a hexahedron (i, i1, i3(i1), i3, i8,
// i1(i8), i3(i1(i8)), i3(i8)); its six faces are boundary faces when their
// bc flag is not 4 (0 is an error; left/front/bottom from the point
// itself, right/back/top from its neighbours). bc 1 = piston, or
// valve<idface> (KIVA-3V); 2 = liner, cylinderHead when a point has fv 6,
// symmetryPlane when all its points have |y| < SMALL; 3 = axis; 5 = wedge
// (region 1), 6 = wedge (region 2); 7..10 = inflow, outflow, presin,
// presout. A bc with several regions names them <name>1, <name>2, ... Liner faces above the lowest cylinder-head point
// go to the cylinder head, cylinder-head faces below -zHeadMin go back to the liner. A wedge with one face pair per
// cell is opened to +/-2.5 degrees. Points no cell uses are dropped; faces in no patch go to defaultFaces (empty).
//
// Refused: degenerate cells (collocated points; v1912 collapses them with
// its shape matchers), wedge faces not one pair per cell (v1912 makes an
// oldCyclic patch), an existing boundary file (v1912 keeps its types).
#include "vela/utilities/kiva_to_foam.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

using Face = std::vector<label>;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("kivaToFoam: " + msg); }

constexpr double kSmall = 1e-15;  // OpenFOAM's SMALL (double)

enum Bc { PISTON, VALVE, LINER, CYLINDERHEAD, AXIS, WEDGE, INFLOW, OUTFLOW, PRESIN, PRESOUT, SYMMETRYPLANE, CYCLIC };
const char* kNames[] = {"piston", "valve",   "liner",  "cylinderHead", "axis",          "wedge",
                        "inflow", "outflow", "presin", "presout",      "symmetryPlane", "cyclic"};
const char* kTypes[] = {"wall",  "wall",  "wall",  "wall",  "symmetry", "wedge",
                        "patch", "patch", "patch", "patch", "symmetry", "cyclic"};

template <class T>
T readValue(std::istream& in, const char* what) {
    T v{};
    if (!(in >> v)) fail(std::string("cannot read ") + what);
    return v;
}

}  // namespace

int runKivaToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", file = "otape17";
    bool kiva3v = true;
    double zHeadMin = -1e300;  // -GREAT
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool hasValue = i + 1 < argv.size();
            if (s == "-case" && hasValue) {
                caseDir = argv[++i];
            } else if (s == "-file" && hasValue) {
                file = argv[++i];
            } else if (s == "-version" && hasValue) {
                const std::string v = argv[++i];
                if (v == "kiva3")
                    kiva3v = false;
                else if (v == "kiva3v")
                    kiva3v = true;
                else
                    fail("KIVA file version " + v + " not supported");
            } else if (s == "-zHeadMin" && hasValue) {
                char* end = nullptr;
                zHeadMin = std::strtod(argv[++i].c_str(), &end);
                if (*end) fail("bad -zHeadMin value " + argv[i]);
            } else if (s == "-help" || s == "--help") {
                std::cout << "Usage: vela kivaToFoam [-case dir] [-file name] [-version kiva3|kiva3v] [-zHeadMin z]\n"
                             "Convert a KIVA3v grid into constant/polyMesh, as OpenFOAM's kivaToFoam does.\n";
                return 0;
            } else {
                io::refuse("kivaToFoam", "argument " + s);
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        // OpenFOAM opens the file relative to the case directory.
        const fs::path path = fs::path(file).is_absolute() ? fs::path(file) : fs::path(caseDir) / file;
        std::ifstream in(path);
        if (!in.good()) fail("cannot open file " + file);
        std::cout << "Reading kiva grid from file \"" << file << "\"\n";
        std::string title;
        std::getline(in, title);
        if (title.size() >= 119)
            io::refuse("kivaToFoam", "a title line of 119 characters or more (v1912 stops reading)");
        const label nCells = readValue<label>(in, "the cell count");
        const label nPoints = readValue<label>(in, "the point count");
        readValue<label>(in, "the region count");
        (void)nCells;
        if (nPoints <= 0) fail("no points");
        const auto np = static_cast<std::size_t>(nPoints);
        std::vector<Vec3> points(np);
        std::vector<label> idface(np, 0), fv(np), i1(np), i3(np), i8(np), idreg(np), f(np), bcl(np), bcf(np), bcb(np);
        for (std::size_t i = 0; i < np; ++i) {
            readValue<label>(in, "a point number");
            Vec3 p;
            p.x = readValue<double>(in, "a point");
            p.y = readValue<double>(in, "a point");
            p.z = readValue<double>(in, "a point");
            const double ffv = readValue<double>(in, "fv");
            if (kiva3v) idface[i] = readValue<label>(in, "idface");
            points[i] = Vec3(p.x * 0.01, p.y * 0.01, p.z * 0.01);
            fv[i] = static_cast<label>(ffv);
        }
        for (std::size_t i = 0; i < np; ++i) {
            const label a = readValue<label>(in, "i1"), b = readValue<label>(in, "i3");
            readValue<label>(in, "i4");
            const label c = readValue<label>(in, "i8");
            const double ff = readValue<double>(in, "f"), fl = readValue<double>(in, "bcl"),
                         fF = readValue<double>(in, "bcf"), fb = readValue<double>(in, "bcb");
            idreg[i] = readValue<label>(in, "idreg");
            i1[i] = a - 1;
            i3[i] = b - 1;
            i8[i] = c - 1;
            f[i] = static_cast<label>(ff);
            bcl[i] = static_cast<label>(fl);
            bcf[i] = static_cast<label>(fF);
            bcb[i] = static_cast<label>(fb);
        }
        const label mTable = readValue<label>(in, "mtable");
        if (mTable == 0) fail("mTable == 0. This is not supported. kivaToFoam needs complete neighbour information");
        for (std::size_t i = 0; i < np; ++i)
            for (int k = 0; k < 4; ++k) readValue<label>(in, "the neighbour table");
        std::cout << "Finished reading KIVA file\n";

        auto at = [&](const std::vector<label>& t, label i) {
            if (i < 0 || i >= nPoints) fail("point neighbour out of range");
            return t[static_cast<std::size_t>(i)];
        };
        std::vector<CellShape> shapes;
        std::vector<label> cellZoning;
        for (label i = 0; i < nPoints; ++i) {
            if (f[static_cast<std::size_t>(i)] <= 0) continue;
            CellShape c;
            c.model = CellModel::hex;
            c.v = {i,         at(i1, i),         at(i3, at(i1, i)),         at(i3, i),
                   at(i8, i), at(i1, at(i8, i)), at(i3, at(i1, at(i8, i))), at(i3, at(i8, i))};
            for (label v : c.v)
                if (v < 0 || v >= nPoints) fail("cell point out of range");
            static const int edges[12][2] = {{0, 1}, {3, 2}, {7, 6}, {4, 5}, {0, 3}, {1, 2},
                                             {5, 6}, {4, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
            for (const auto& e : edges) {
                const Vec3 d = points[static_cast<std::size_t>(c.v[static_cast<std::size_t>(e[1])])] -
                               points[static_cast<std::size_t>(c.v[static_cast<std::size_t>(e[0])])];
                if (std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z) < kSmall)
                    io::refuse("kivaToFoam", "degenerate cells with collocated points (v1912 collapses them)");
            }
            shapes.push_back(std::move(c));
            cellZoning.push_back(idreg[static_cast<std::size_t>(i)]);
        }

        // Boundary faces.
        static const int bcIDs[11] = {-1, 0, 2, 4, -1, 5, -1, 6, 7, 8, 9};
        std::vector<std::vector<std::vector<Face>>> pFaces(12);
        auto check = [&](label bci, const Face& q, label cell) {
            if (bci == 4) return;  // 4: no face (v1912 skips it before checkPatch)
            if (bci == 0 || bci < 0 || bci > 10 || (bcIDs[bci] < 0 && bci != 6))
                fail("bc not defined for active cell = " + std::to_string(cell));
            label bcIndex = bcIDs[bci];
            label region = 0;
            auto qs = [&](int k) { return static_cast<std::size_t>(q[static_cast<std::size_t>(k)]); };
            if (bci == 1 && kiva3v) {
                region = std::max(std::max(idface[qs(0)], idface[qs(1)]), std::max(idface[qs(2)], idface[qs(3)]));
                if (region > 0) {
                    bcIndex = VALVE;
                    --region;
                }
            }
            if (bci == 2) {
                if (fv[qs(0)] == 6 || fv[qs(1)] == 6 || fv[qs(2)] == 6 || fv[qs(3)] == 6) bcIndex = CYLINDERHEAD;
                if (std::abs(points[qs(0)].y) < kSmall && std::abs(points[qs(1)].y) < kSmall &&
                    std::abs(points[qs(2)].y) < kSmall && std::abs(points[qs(3)].y) < kSmall)
                    bcIndex = SYMMETRYPLANE;
            }
            if (bci == 6) {
                bcIndex = WEDGE;
                region = 1;
            }
            if (region < 0) fail("negative valve region");
            auto& lists = pFaces[static_cast<std::size_t>(bcIndex)];
            if (static_cast<std::size_t>(region) >= lists.size()) lists.resize(static_cast<std::size_t>(region) + 1);
            lists[static_cast<std::size_t>(region)].push_back(q);
        };
        for (label i = 0; i < nPoints; ++i) {
            if (f[static_cast<std::size_t>(i)] <= 0) continue;
            const auto I = static_cast<std::size_t>(i);
            check(bcl[I], {at(i3, i), i, at(i8, i), at(i3, at(i8, i))}, i);
            check(at(bcl, at(i1, i)), {at(i1, i), at(i3, at(i1, i)), at(i8, at(i3, at(i1, i))), at(i8, at(i1, i))}, i);
            check(bcf[I], {i, at(i1, i), at(i8, at(i1, i)), at(i8, i)}, i);
            check(at(bcf, at(i3, i)), {at(i3, i), at(i8, at(i3, i)), at(i8, at(i1, at(i3, i))), at(i1, at(i3, i))}, i);
            check(bcb[I], {i, at(i3, i), at(i1, at(i3, i)), at(i1, i)}, i);
            check(at(bcb, at(i8, i)), {at(i8, i), at(i1, at(i8, i)), at(i3, at(i1, at(i8, i))), at(i3, at(i8, i))}, i);
        }

        auto minZ = [&](const Face& q) {
            double m = std::numeric_limits<double>::max();
            for (label v : q) m = std::min<double>(m, points[static_cast<std::size_t>(v)].z);
            return m;
        };
        auto& liner = pFaces[LINER];
        auto& head = pFaces[CYLINDERHEAD];
        if (!liner.empty() && !liner[0].empty() && !head.empty() && !head[0].empty()) {
            double minz = 1e300;  // GREAT
            for (const Face& q : head[0]) minz = std::min(minz, minZ(q));
            minz += kSmall;
            std::vector<Face> newLiner;
            for (const Face& q : liner[0]) {
                if (minZ(q) > minz)
                    head[0].push_back(q);
                else
                    newLiner.push_back(q);
            }
            if (newLiner.size() != liner[0].size()) {
                std::cout << "Transferred " << liner[0].size() - newLiner.size()
                          << " faces from liner region to cylinder head\n";
                liner[0] = std::move(newLiner);
            }
            std::vector<Face> newHead;
            for (const Face& q : head[0]) {
                if (minZ(q) < zHeadMin)
                    liner[0].push_back(q);
                else
                    newHead.push_back(q);
            }
            if (newHead.size() != head[0].size()) {
                std::cout << "Transferred faces from cylinder-head region to linder\n";
                head[0] = std::move(newHead);
            }
        }
        auto& wedge = pFaces[WEDGE];
        if (!wedge.empty() && !wedge[0].empty()) {
            if (wedge.size() < 2 || wedge[0].size() != shapes.size())
                io::refuse("kivaToFoam",
                           "wedge faces that are not one front/back pair per cell (v1912 makes an "
                           "oldCyclic patch)");
            const double tanTheta = std::tan(2.5 * M_PI / 180.0);
            for (std::size_t k = 0; k < wedge[0].size() && k < wedge[1].size(); ++k)
                for (int d = 0; d < 4; ++d) {
                    Vec3& pf = points[static_cast<std::size_t>(wedge[0][k][static_cast<std::size_t>(d)])];
                    pf.y = -tanTheta * pf.x;
                    Vec3& pb = points[static_cast<std::size_t>(wedge[1][k][static_cast<std::size_t>(d)])];
                    pb.y = tanTheta * pb.x;
                }
        }

        // Drop unused points.
        std::vector<label> pointLabels(np, -1);
        for (const CellShape& c : shapes)
            for (label v : c.v) pointLabels[static_cast<std::size_t>(v)] = 1;
        std::vector<Vec3> used;
        for (std::size_t i = 0; i < np; ++i)
            if (pointLabels[i] != -1) {
                pointLabels[i] = static_cast<label>(used.size());
                used.push_back(points[i]);
            }
        for (CellShape& c : shapes)
            for (label& v : c.v) v = pointLabels[static_cast<std::size_t>(v)];
        std::vector<ShapePatch> patches;
        for (std::size_t bci = 0; bci < pFaces.size(); ++bci)
            for (std::size_t r = 0; r < pFaces[bci].size(); ++r) {
                if (pFaces[bci][r].empty()) continue;
                ShapePatch sp;
                sp.name = kNames[bci];
                if (pFaces[bci].size() > 1) sp.name += std::to_string(r + 1);
                sp.type = kTypes[bci];
                for (Face q : pFaces[bci][r]) {
                    for (label& v : q) v = pointLabels[static_cast<std::size_t>(v)];
                    sp.faces.push_back(std::move(q));
                }
                patches.push_back(std::move(sp));
            }

        const std::string outDir = io::polyMeshDir(caseDir);
        if (fs::exists(fs::path(outDir) / "boundary"))
            io::refuse("kivaToFoam",
                       "an existing constant/polyMesh/boundary (v1912 keeps its patch types; remove the "
                       "old mesh first)");
        std::cout << "\nDefault patch type set to empty\n";
        io::MeshExtras extras;
        const PolyMesh mesh = shapeMesh(used, shapes, patches, "defaultFaces", "empty", &extras);
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        std::cout << "Writing polyMesh\n";
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &extras, "constant/polyMesh");

        // v1912 writes the cell zoning to constant/region0/cellZoning, which
        // only works when that directory exists.
        const fs::path czDir = fs::path(caseDir) / "constant" / "region0";
        std::cout << "Writing cell zoning info to file: \"" << (czDir / "cellZoning").string() << "\"\n";
        if (fs::is_directory(czDir)) {
            std::string s;
            const std::size_t n = cellZoning.size();
            bool uniform = n > 1;
            for (std::size_t k = 1; k < n && uniform; ++k) uniform = cellZoning[k] == cellZoning[0];
            if (uniform) {
                s = std::to_string(n) + "{" + std::to_string(cellZoning[0]) + "}";
            } else if (n <= 10) {
                s = std::to_string(n) + "(";
                for (std::size_t k = 0; k < n; ++k) s += (k ? " " : "") + std::to_string(cellZoning[k]);
                s += ")";
            } else {
                s = "\n" + std::to_string(n) + "\n(\n";
                for (label z : cellZoning) s += std::to_string(z) + "\n";
                s += ")\n";
            }
            s += "\n";
            std::ofstream os(czDir / "cellZoning", std::ios::binary);
            os << s;
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela kivaToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
