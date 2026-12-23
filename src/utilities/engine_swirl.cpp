// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela engineSwirl`: OpenFOAM v1912's engineSwirl. Reads swirlAxis,
// swirlCenter, swirlRPMRatio, swirlProfile, bore and rpm from
// constant/engineGeometry and sets U, at the controlDict start time, to a
// Bessel-function swirl profile about the axis in every cell whose centre
// lies within the bore radius: with a = swirlProfile and R = bore/2,
// omega = (1/8) Vphi bore a / (2 J1(a)/a - J0(a)), Vphi = swirlRPMRatio rpm
// pi/30, the tangential speed at radius r is omega J1(a r/R). Other cells
// keep their value. U is written back with its patches as read.
//
// Refused: -region, coupled patches, unit names in dimensions (OpenFOAM
// scales the value by their multiplier) and controlDict libs.
#include "vela/utilities/engine_swirl.hpp"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/geometry.hpp"

#if defined(_WIN32)
extern "C" double _j0(double);  // hidden by <math.h> in strict C++ modes
extern "C" double _j1(double);
#endif

namespace {
// The C library's Bessel functions (OpenFOAM calls ::j0 and ::j1); Windows
// names them _j0 and _j1.
double besselJ0(double x) {
#if defined(_WIN32)
    return ::_j0(x);
#else
    return ::j0(x);
#endif
}
double besselJ1(double x) {
#if defined(_WIN32)
    return ::_j1(x);
#else
    return ::j1(x);
#endif
}
}  // namespace

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "engineSwirl";

bool isCoupled(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "processor" ||
           t == "processorCyclic" || t == "cyclicPeriodicAMI" || t == "cyclicRepeatAMI" || t == "nonConformalCyclic";
}

// A dimensioned scalar entry: [name] [dimensions] value. `expected` (7
// exponents, or empty for any) must match given dimensions.
double dimensionedEntry(const io::Dictionary& dict, const std::string& key, const std::vector<double>& expected) {
    if (!dict.found(key)) throw std::runtime_error(dict.path() + ": Entry '" + key + "' not found");
    io::TokenStream ts(dict.lookupStream(key), dict.path() + "/" + key);
    if (!ts.eof() && ts.peek().isWord()) ts.next();
    if (!ts.eof() && ts.peek().isPunct('[')) {
        // Named units carry a multiplier; only exponent lists are taken.
        const io::TokenList& t = dict.lookupStream(key);
        for (const io::Token& tok : t)
            if (tok.isWord() && &tok != &t.front()) io::refuse(kTool, key + ": unit names in dimensions");
        const io::DimensionSet d = io::readDimensions(ts);
        if (!expected.empty())
            for (std::size_t i = 0; i < expected.size(); ++i)
                if (d.exponents[i] != expected[i])
                    throw std::runtime_error(dict.path() + "/" + key +
                                             ": The dimensions provided do not match the expected dimensions");
    }
    double v = 0;
    io::readValue(ts, v);
    ts.expectEnd();
    return v;
}

Vec3 vectorEntry(const io::Dictionary& dict, const std::string& key) {
    if (!dict.found(key)) throw std::runtime_error(dict.path() + ": Entry '" + key + "' not found");
    io::TokenStream ts(dict.lookupStream(key), dict.path() + "/" + key);
    Vec3 v;
    io::readValue(ts, v);
    ts.expectEnd();
    return v;
}

double dotp(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

// Vector::normalise: divide by the magnitude, zero below ROOTVSMALL.
Vec3 normalised(const Vec3& v) {
    const double s = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    if (s < 1e-150) return Vec3{0, 0, 0};
    return Vec3(v.x / s, v.y / s, v.z / s);
}

}  // namespace

int runEngineSwirl(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela engineSwirl [-case <dir>]\n";
                return 0;
            } else {
                throw std::runtime_error("engineSwirl: unknown argument " + s);
            }
        }

        io::Case c(caseDir);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        refuseControlDictLibs(caseDir, kTool, c.parseOptions());
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupled(p.type)) io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");

        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\nReading combustion properties\n\n";
        const io::Dictionary geo = io::readDictionary(caseDir + "/constant/engineGeometry", c.parseOptions());
        const Vec3 swirlAxis = vectorEntry(geo, "swirlAxis");
        const Vec3 swirlCenter = vectorEntry(geo, "swirlCenter");
        const double swirlRPMRatio = dimensionedEntry(geo, "swirlRPMRatio", {});
        const double swirlProfile = dimensionedEntry(geo, "swirlProfile", {});
        const double bore = dimensionedEntry(geo, "bore", {0, 1, 0, 0, 0, 0, 0});
        const double rpm = dimensionedEntry(geo, "rpm", {0, 0, -1, 0, 0, 0, 0});

        std::cout << "Reading field U\n\n";
        const std::string path = caseDir + "/" + start.name + "/U";
        if (!fs::exists(path)) throw std::runtime_error("engineSwirl: cannot find " + path);
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        io::FieldData U = io::readField(path, &extras.patches, &sizes, mesh.nCells, c.parseOptions());
        if (U.className != "volVectorField") throw std::runtime_error("engineSwirl: U is not a volVectorField");

        // The swirl frame (as v1912's createFields.H builds it).
        Vec3 zT = swirlAxis;
        Vec3 yT{0, zT.z, -zT.y};
        Vec3 xT{zT.y * zT.y + zT.z * zT.z, -zT.x * zT.y, -zT.x * zT.z};
        if (std::sqrt(yT.x * yT.x + yT.y * yT.y + yT.z * yT.z) < 1e-15) {
            yT = Vec3{zT.y, -zT.x, 0};
            xT = Vec3{-zT.x * zT.z, -zT.y * zT.z, zT.x * zT.x + zT.y * zT.y};
        }
        xT = normalised(xT);
        yT = normalised(yT);
        zT = normalised(zT);

        const double Vphi = (swirlRPMRatio * rpm) * (M_PI / 30.0);
        const double b1 = besselJ1(swirlProfile);
        const double b2 = 2.0 * b1 / swirlProfile - besselJ0(swirlProfile);
        const double omega = 0.125 * (((Vphi * bore) * swirlProfile) / b2);
        const double cylinderRadius = 0.5 * bore;

        const MeshGeometry geom = computeGeometry(mesh);
        const std::size_t nC = static_cast<std::size_t>(mesh.nCells);
        const std::vector<double> original = U.internalValues(nC);
        std::vector<double> internal = original;
        double Umax = 0;
        for (std::size_t i = 0; i < nC; ++i) {
            const Vec3& C = geom.cellCentres[i];
            const Vec3 cc{C.x - swirlCenter.x, C.y - swirlCenter.y, C.z - swirlCenter.z};
            const double cx = dotp(cc, xT), cy = dotp(cc, yT);
            double r = std::pow(cx * cx + cy * cy, 0.5);
            if (r <= cylinderRadius) {
                const double b = besselJ1((swirlProfile * r) / cylinderRadius);
                const double vEff = omega * b;
                r = std::max(r, 1e-15);
                const double a = (vEff / r) * cy;
                const double m = -(vEff / r) * cx;
                const double u[3] = {a * xT.x + m * yT.x, a * xT.y + m * yT.y, a * xT.z + m * yT.z};
                for (int k = 0; k < 3; ++k) internal[i * 3 + k] = u[k];
                Umax = std::max(Umax, std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]));
            }
        }
        {  // Time sets the Info precision to writePrecision.
            const int prec = c.control().writeOptions().precision;
            std::cout.precision(prec > 0 ? prec : 6);
        }
        std::cout << "Umax = " << Umax << "\n";
        U.internal = std::move(internal);
        U.internalUniform = false;

        const io::WriteOptions wo = c.control().writeOptions();
        rewritePatchesAsRead(U, original, 3, mesh, wo, path, kTool, "U");
        io::writeField(path, U, start.name, wo);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela engineSwirl):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
