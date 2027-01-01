// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela applyBoundaryLayer`: OpenFOAM v1912's applyBoundaryLayer without
// -writeTurbulenceFields. At the controlDict start time it reads U,
// computes the wall distance y (fvSchemes wallDist, meshWave with
// correctWalls), takes the boundary-layer thickness from -ybl or as -Cbl
// times the mean of y over the cells, and scales U by (y/ybl)^(1/7) in
// every cell with y <= ybl. U is written back in OpenFOAM's written form
// (patch values as constructing the field left them).
//
// Refused: -writeTurbulenceFields (it builds the case's turbulence model to
// blend nut, k, epsilon, omega and nuTilda), -region, other wall-distance
// methods, coupled patches other than cyclic, and patch types from
// controlDict libraries.
#include "vela/utilities/apply_boundary_layer.hpp"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "applyBoundaryLayer";

bool isCoupled(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "processor" ||
           t == "processorCyclic" || t == "cyclicPeriodicAMI" || t == "cyclicRepeatAMI" || t == "nonConformalCyclic";
}

double number(const std::string& opt, const std::string& v) {
    char* end = nullptr;
    const double d = std::strtod(v.c_str(), &end);
    if (v.empty() || *end) throw std::runtime_error("applyBoundaryLayer: bad value for " + opt + ": " + v);
    return d;
}

}  // namespace

int runApplyBoundaryLayer(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool haveYbl = false, haveCbl = false;
    double yblArg = 0, cbl = 0;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-ybl" && i + 1 < argv.size()) {
                yblArg = number(s, argv[++i]);
                haveYbl = true;
            } else if (s == "-Cbl" && i + 1 < argv.size()) {
                cbl = number(s, argv[++i]);
                haveCbl = true;
            } else if (s == "-writeTurbulenceFields" || s == "-write-nut") {
                io::refuse(kTool, s + " (blends the turbulence model's nut, k, epsilon, omega and nuTilda)");
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela applyBoundaryLayer [-case <dir>] (-ybl <thickness> | -Cbl <factor>)\n";
                return 0;
            } else {
                throw std::runtime_error("applyBoundaryLayer: unknown argument " + s);
            }
        }
        if (!haveYbl && !haveCbl)
            throw std::runtime_error(
                "applyBoundaryLayer: Neither option 'ybl' or 'Cbl' have been provided to calculate the "
                "boundary-layer thickness.");
        if (haveYbl && haveCbl)
            throw std::runtime_error(
                "applyBoundaryLayer: Both 'ybl' and 'Cbl' have been provided to calculate the "
                "boundary-layer thickness.");

        io::Case c(caseDir);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        refuseControlDictLibs(caseDir, kTool, c.parseOptions());
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        bool anyCyclic = false;
        for (const Patch& p : mesh.patches) {
            // The wall distance waves through cyclic patches.
            if (p.type == "cyclic") {
                anyCyclic = true;
                continue;
            }
            if (isCoupled(p.type)) io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");
        }

        // wallDist: meshWave (the default) with correctWalls.
        bool correctWalls = true;
        bool exact = false;      // exactDistance (since v2306)
        bool selecting = false;  // patchDistMethod::New's log line
        {
            const io::Dictionary schemes = io::readDictionary(caseDir + "/system/fvSchemes", c.parseOptions());
            if (const io::Dictionary* wd = schemes.findDict("wallDist")) {
                const std::string method = wd->getOrDefault<std::string>("method", "meshWave");
                exact = method == "exactDistance" && io::esiSince(2306);
#ifdef VELA_SINGLE_PRECISION
                if (exact) io::refuse(kTool, "wallDist method exactDistance in single-precision builds");
#endif
                if (method != "meshWave" && !exact) io::refuse(kTool, "wallDist method " + method);
                correctWalls = wd->getOrDefault<bool>("correctWalls", true);
                selecting = wd->found("method");
            }
        }

        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\nReading field U\n\n";
        const std::string path = caseDir + "/" + start.name + "/U";
        if (!fs::exists(path)) throw std::runtime_error("applyBoundaryLayer: cannot find " + path);
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        io::FieldData U = io::readField(path, &extras.patches, &sizes, mesh.nCells, c.parseOptions());
        if (U.className != "volVectorField") throw std::runtime_error("applyBoundaryLayer: U is not a volVectorField");

        std::cout << "Calculating wall distance field\n";
        const MeshGeometry geom = computeGeometry(mesh);
        std::unique_ptr<Couplings> cpl;
        if (anyCyclic && !exact) cpl = std::make_unique<Couplings>(buildCouplings(mesh, geom));
        models::WallDistance wd;
        if (exact) {
            // (exactDistance: the nearest point of the triangulated walls.)
            std::cout << "Selecting patchDistMethod exactDistance\nTriangulating local patch faces\n\n"
                         "Redistributing surface\n\n";
#ifndef VELA_SINGLE_PRECISION
            wd = models::exactWallDistance(mesh, geom.cellCentres);
#endif
        } else {
            if (selecting) std::cout << "Selecting patchDistMethod meshWave\n";
            wd = models::meshWaveWallDistance(mesh, geom, correctWalls, cpl.get());
        }
        const std::size_t nC = static_cast<std::size_t>(mesh.nCells);
        double ybl = yblArg;
        if (haveCbl) {
            double sum = 0;
            for (std::size_t i = 0; i < nC; ++i) sum += wd.cells[i];
            ybl = (nC ? sum / static_cast<double>(nC) : 0.0) * cbl;
        }
        {  // Time sets the Info precision to writePrecision.
            const int prec = c.control().writeOptions().precision;
            std::cout.precision(prec > 0 ? prec : 6);
        }
        std::cout << "\nCreating boundary-layer for U of thickness " << ybl << " m\n\nCreating mask field\n";
        std::cout << "Setting boundary layer velocity\n\n";
        const std::vector<double> original = U.internalValues(nC);
        std::vector<double> internal = original;
        for (std::size_t i = 0; i < nC; ++i) {
            if (wd.cells[i] <= ybl) {
                const double f = std::pow(wd.cells[i] / ybl, 1.0 / 7.0);
                for (int k = 0; k < 3; ++k) internal[i * 3 + k] *= f;
            }
        }
        U.internal = std::move(internal);
        U.internalUniform = false;
        // The field writes only its own entries (other top-level entries of
        // the file, such as macros, are dropped).
        U.extra = io::Dictionary();

        const io::WriteOptions wo = c.control().writeOptions();
        rewritePatchesAsRead(U, original, 3, mesh, wo, path, kTool, "U");
        std::cout << "Writing U\n\n";
        io::writeField(path, U, start.name, wo);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela applyBoundaryLayer):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
