// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela slopeMesh` (OpenFOAM v1912 avalanche module). The mesh is a block of
// cellCountX x cellCountY x 1 hexahedra over [minX,maxX] x [minY,maxY] x
// [0,h] in slope coordinates, mapped point by point through the elevation
// model. The numbering is the utility's own, kept as written:
//   - points: x index outermost, then y, then z (2 layers);
//   - faces: the internal x-planes, then the internal y-planes, then the
//     boundary planes minX, maxX, minY, maxY, slope (z = 0) and maxZ;
//   - cell (i, j) = i*cellCountY + j; a face's owner is the first cell that
//     lists it, its neighbour the second.
// The internal faces are therefore not sorted by owner (the y-planes start
// again at cell 0); OpenFOAM accepts such a mesh, and so does the
// finite-area layer that faSavageHutterFoam solves on.
//
// Elevation model SimpleSlope: a straight slope at angle alpha for x < a, a
// circular-arc-like transition to angle alpha2 between a and b (the slope
// angle varies linearly with x), and a straight run-out at alpha2 beyond b.

#include "vela/utilities/slope_mesh.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "slopeMesh";

// OpenFOAM's Info << scalar (6 significant digits).
std::string num(double v) {
    char b[64];
    std::snprintf(b, sizeof(b), "%.6g", v);
    return b;
}

// SimpleSlope: global x and z of slope coordinate x.
struct SimpleSlope {
    double alpha = 0, beta = 0, a = 0, b = 0, ab = 0;

    // Operation order of the module (degToRad = deg*pi/180).
    static double degToRad(double d) { return d * M_PI / 180.0; }

    double globalX(double x) const {
        if (x < a) return std::cos(alpha) * x;
        if (x < b)
            return std::cos(alpha) * a -
                   ab / (alpha - beta) * std::sin(alpha * (a + ab - x) / ab - beta * (a - x) / ab) +
                   ab / (alpha - beta) * std::sin(alpha);
        return std::cos(alpha) * a - ab / (alpha - beta) * std::sin(alpha * (a + ab - b) / ab - beta * (a - b) / ab) +
               ab / (alpha - beta) * std::sin(alpha) + std::cos(beta) * (x - b);
    }
    double globalZ(double x) const {
        if (x < a) return -std::sin(alpha) * x;
        if (x < b)
            return -std::sin(alpha) * a -
                   ab / (alpha - beta) * std::cos(alpha * (a + ab - x) / ab - beta * (a - x) / ab) +
                   ab / (alpha - beta) * std::cos(alpha);
        return -std::sin(alpha) * a - ab / (alpha - beta) * std::cos(alpha * (a + ab - b) / ab - beta * (a - b) / ab) +
               ab / (alpha - beta) * std::cos(alpha) - std::sin(beta) * (x - b);
    }
    Vec3 X(double x, double y, double z) const {
        return Vec3{static_cast<scalar>(globalX(x)), static_cast<scalar>(y), static_cast<scalar>(globalZ(x) + z)};
    }
};

}  // namespace

int runSlopeMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case") {
                if (i + 1 >= argv.size()) throw std::runtime_error("-case needs a value");
                caseDir = argv[++i];
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela slopeMesh [-case <dir>]\n"
                             "Create the slope mesh of constant/slopeMeshDict (OpenFOAM's avalanche module).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela slopeMesh -help)");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);

        const std::string dictPath = (fs::path(caseDir) / "constant" / "slopeMeshDict").string();
        if (!fs::exists(dictPath)) throw std::runtime_error("Cannot open mesh description file " + dictPath);
        io::ParseOptions po;
        po.caseDir = caseDir;
        static io::Dictionary dict;
        dict = io::readDictionary(dictPath, po);
        io::notices().watch(dict, dictPath);

        const std::string model = dict.get<std::string>("elevationModel");
        std::cout << "Selecting elevation model " << model << "\n";
        if (model != "SimpleSlope") io::refuse(kTool, "elevationModel " + model + " (SimpleSlope only)");
        SimpleSlope slope;
        {
            const io::Entry* ce = dict.findEntry("SimpleSlopeCoeffs");
            if (!ce || !ce->isDict()) throw std::runtime_error("slopeMeshDict: SimpleSlopeCoeffs not found");
            const io::Dictionary& c = ce->dict();
            slope.alpha = SimpleSlope::degToRad(c.getOrDefault<double>("alpha", 35.));
            slope.beta = SimpleSlope::degToRad(c.getOrDefault<double>("alpha2", 15.));
            slope.a = c.getOrDefault<double>("a", 17.5);
            slope.b = c.getOrDefault<double>("b", 21.5);
            slope.ab = slope.b - slope.a;
        }
        std::cout << "Creating simple slope, transfer between " << num(slope.globalZ(slope.a)) << " and "
                  << num(slope.globalZ(slope.b)) << "\n";

        const label nx = dict.get<label>("cellCountX");
        const label ny = dict.get<label>("cellCountY");
        const label nz = 1;
        const double minX = dict.get<double>("minX"), maxX = dict.get<double>("maxX");
        const double minY = dict.get<double>("minY"), maxY = dict.get<double>("maxY");
        const double meshH = dict.get<double>("h");
        if (nx < 1 || ny < 1) throw std::runtime_error("slopeMeshDict: cellCountX and cellCountY must be positive");
        const double dx = (maxX - minX) / nx;
        const double dy = (maxY - minY) / ny;
        const double dz = meshH / nz;
        const label nCells = nx * ny;
        const label nPoints = (nz + 1) * (nx + 1) * (ny + 1);
        const label nFaces = nCells * 2 + nx * (ny + 1) + ny * (nx + 1);
        std::cout << "creating Mesh with " << num(static_cast<double>(nCells)) << " cells, "
                  << num(static_cast<double>(nFaces)) << " faces and " << num(static_cast<double>(nPoints))
                  << " points\n";
        std::cout << "x = [" << num(minX) << ";" << num(maxX) << "] (" << nx << ")\n"
                  << "y = [" << num(minY) << ";" << num(maxY) << "] (" << ny << ")\n"
                  << "cellsize = " << num(dx) << "m x " << num(dy) << "m\n";

        PolyMesh mesh;
        mesh.nCells = nCells;
        mesh.points.reserve(static_cast<std::size_t>(nPoints));
        auto pt = [&](label i, label j, label k) { return (i * (ny + 1) + j) * (nz + 1) + k; };
        for (label i = 0; i <= nx; ++i)
            for (label j = 0; j <= ny; ++j)
                for (label k = 0; k <= nz; ++k) mesh.points.push_back(slope.X(minX + dx * i, minY + dy * j, dz * k));

        // Faces, with the cells that list them (cell faces in the order
        // x-, x+, y-, y+, z-, z+ give the owner/neighbour assignment).
        std::vector<std::array<label, 4>> faces;
        faces.reserve(static_cast<std::size_t>(nFaces));
        std::vector<label> xPlane(static_cast<std::size_t>((nx + 1) * ny));  // [i*ny + j]
        std::vector<label> yPlane(static_cast<std::size_t>((ny + 1) * nx));  // [j*nx + i]
        std::vector<label> zPlane(static_cast<std::size_t>(2 * nx * ny));    // [k*nx*ny + i*ny + j]
        auto add = [&](std::array<label, 4> f) {
            faces.push_back(f);
            return static_cast<label>(faces.size()) - 1;
        };
        auto rev = [](std::array<label, 4> f) { return std::array<label, 4>{f[0], f[3], f[2], f[1]}; };
        for (label i = 1; i < nx; ++i)
            for (label j = 0; j < ny; ++j)
                xPlane[static_cast<std::size_t>(i * ny + j)] =
                    add({pt(i, j, 0), pt(i, j + 1, 0), pt(i, j + 1, 1), pt(i, j, 1)});
        for (label j = 1; j < ny; ++j)
            for (label i = 0; i < nx; ++i)
                yPlane[static_cast<std::size_t>(j * nx + i)] =
                    add({pt(i, j, 0), pt(i, j, 1), pt(i + 1, j, 1), pt(i + 1, j, 0)});
        const label nInternal = static_cast<label>(faces.size());
        for (int l = 0; l < 2; ++l) {
            const label i = l ? nx : 0;
            for (label j = 0; j < ny; ++j) {
                std::array<label, 4> f{pt(i, j, 0), pt(i, j, 1), pt(i, j + 1, 1), pt(i, j + 1, 0)};
                xPlane[static_cast<std::size_t>(i * ny + j)] = add(i == nx ? rev(f) : f);
            }
        }
        for (int l = 0; l < 2; ++l) {
            const label j = l ? ny : 0;
            for (label i = 0; i < nx; ++i) {
                std::array<label, 4> f{pt(i, j, 0), pt(i + 1, j, 0), pt(i + 1, j, 1), pt(i, j, 1)};
                yPlane[static_cast<std::size_t>(j * nx + i)] = add(j == ny ? rev(f) : f);
            }
        }
        for (int l = 0; l < 2; ++l) {
            const label k = l ? nz : 0;
            for (label i = 0; i < nx; ++i)
                for (label j = 0; j < ny; ++j) {
                    std::array<label, 4> f{pt(i, j, k), pt(i, j + 1, k), pt(i + 1, j + 1, k), pt(i + 1, j, k)};
                    zPlane[static_cast<std::size_t>(k * nx * ny + i * ny + j)] = add(k == nz ? rev(f) : f);
                }
        }
        // owner = first cell listing the face, neighbour = second.
        mesh.owner.assign(faces.size(), -1);
        mesh.neighbour.assign(static_cast<std::size_t>(nInternal), -1);
        for (label i = 0; i < nx; ++i)
            for (label j = 0; j < ny; ++j) {
                const label c = i * ny + j;
                const label cf[6] = {xPlane[static_cast<std::size_t>(i * ny + j)],
                                     xPlane[static_cast<std::size_t>((i + 1) * ny + j)],
                                     yPlane[static_cast<std::size_t>(j * nx + i)],
                                     yPlane[static_cast<std::size_t>((j + 1) * nx + i)],
                                     zPlane[static_cast<std::size_t>(i * ny + j)],
                                     zPlane[static_cast<std::size_t>(nx * ny + i * ny + j)]};
                for (label f : cf) {
                    if (mesh.owner[static_cast<std::size_t>(f)] == -1)
                        mesh.owner[static_cast<std::size_t>(f)] = c;
                    else
                        mesh.neighbour[static_cast<std::size_t>(f)] = c;
                }
            }
        mesh.faceOffsets.reserve(faces.size() + 1);
        mesh.faceOffsets.push_back(0);
        for (const auto& f : faces) {
            mesh.faceVertices.insert(mesh.faceVertices.end(), f.begin(), f.end());
            mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
        }
        const char* names[6] = {"minX", "maxX", "minY", "maxY", "slope", "maxZ"};
        const label sizes[6] = {ny * nz, ny * nz, nx * nz, nx * nz, nx * ny, nx * ny};
        label start = nInternal;
        for (int p = 0; p < 6; ++p) {
            Patch patch;
            patch.name = names[p];
            patch.type = "patch";
            patch.start = start;
            patch.size = sizes[p];
            start += sizes[p];
            mesh.patches.push_back(patch);
        }

        std::cout << "\nWriting polyMesh\n";
        const fs::path meshDir = fs::path(caseDir) / "constant" / "polyMesh";
        std::error_code ec;
        // polyMesh::removeFiles: the old mesh files and zones go.
        for (const char* f :
             {"points", "faces", "owner", "neighbour", "boundary", "cellZones", "faceZones", "pointZones", "points.gz",
              "faces.gz", "owner.gz", "neighbour.gz", "boundary.gz", "cellZones.gz", "faceZones.gz", "pointZones.gz"})
            fs::remove(meshDir / f, ec);
        fs::create_directories(meshDir, ec);
        // At the case writePrecision (no 10-digit minimum, unlike blockMesh).
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        io::writePolyMesh(mesh, meshDir.string(), wo);
        std::cout << "\nEnd\n";
        io::notices().printSummary(std::cout);
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
