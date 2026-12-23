// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela cumulativeDisplacement`: OpenFOAM v1912's cumulativeDisplacement
// (adjoint shape optimisation post-processing), matched black-box:
//  - points0 = constant/polyMesh/points; per selected time (select0) the
//    mesh points of that time (the latest time up to it with
//    polyMesh/points, else constant/);
//  - unit point normals of the mesh at the first selected time: per point
//    the sum of fvPatch::nf() = Sf/(|Sf| + VSMALL) of its faces on every
//    patch that is neither coupled nor empty (patches in order, faces in
//    ascending order), divided by (|sum| + VSMALL);
//  - writes <t>/displacement = points - points0 and
//    <t>/normalDisplacement = (points - points0) & normal on the points of
//    every patch, 0 elsewhere (point fields, dimensionless, patches
//    "calculated" or their constraint type).
// Coupled patches (syncTools would sum the normals across them),
// topology changes and decomposed cases are refused.
#include "vela/utilities/cumulative_displacement.hpp"

#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "cumulativeDisplacement";
constexpr double kVSmall = 1.0e-300;

}  // namespace

int runCumulativeDisplacement(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    TimeOptions topt;
    const auto cpu0 = std::clock();
    const auto wall0 = std::chrono::steady_clock::now();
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
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela cumulativeDisplacement [-case <dir>] [-region <name>] [-time <ranges>]\n"
                             "                               [-latestTime] [-noZero]\n"
                             "Write each time's point displacement from the constant/ mesh (and its part along\n"
                             "the initial boundary normals), as OpenFOAM's cumulativeDisplacement does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const fs::path sub = region.empty() ? fs::path("polyMesh") : fs::path(region) / "polyMesh";
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        std::error_code ec;
        const std::vector<io::TimeDir> all = io::listTimes(caseDir);
        for (const io::TimeDir& t : all) {
            const fs::path d = root / t.name / sub;
            if (!fs::exists(d, ec)) continue;
            for (const char* f : {"faces", "owner", "neighbour", "boundary"})
                if (fs::exists(d / f, ec) || fs::exists(d / (std::string(f) + ".gz"), ec))
                    io::refuse(kTool, "a topology change in time directory " + t.name + " (" + f + ")");
        }
        std::ostringstream tlog;
        topt.withZero = true;  // timeSelector::select0
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to constant/)");
        // The points file in effect at time t (pointsInstance).
        const auto pointsAt = [&](const io::TimeDir& t) {
            for (auto it = all.rbegin(); it != all.rend(); ++it) {
                if (it->value > t.value) continue;
                const fs::path p = root / it->name / sub / "points";
                if (fs::exists(p, ec)) return p.string();
                if (fs::exists(p.string() + ".gz", ec)) return p.string() + ".gz";
            }
            return (root / "constant" / sub / "points").string();
        };

        PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region));
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "nonConformalCyclic" ||
                p.type == "cyclicPeriodicAMI")
                io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");
        const std::vector<Vec3> points0 = mesh.points;

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        if (control.writeCompression && control.writeFormat == "binary") warnBinaryCompression(caseDir, out);
        out << tlog.str();
        out << "Create mesh" << (region.empty() ? std::string() : " " + region) << " for time = " << times[0].name
            << "\n\n";

        // Unit point normals of the mesh at the first selected time.
        mesh.points = io::readPoints(pointsAt(times[0]));
        if (mesh.points.size() != points0.size()) throw std::runtime_error("points files differ in size");
        const std::size_t nPoints = mesh.points.size();
        std::vector<double> normal(nPoints * 3, 0.0);
        {
            const MeshGeometry g = computeGeometry(mesh);
            for (const Patch& p : mesh.patches) {
                if (p.type == "empty") continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const Vec3& sf = g.faceAreas[static_cast<std::size_t>(f)];
                    const double sx = sf.x, sy = sf.y, sz = sf.z;
                    const double m = std::sqrt(sx * sx + sy * sy + sz * sz) + kVSmall;
                    const double n[3] = {sx / m, sy / m, sz / m};
                    // Each point of the face once (PrimitivePatch pointFaces).
                    const label* v = mesh.face(f);
                    const label nv = mesh.faceSize(f);
                    for (label k = 0; k < nv; ++k) {
                        bool seen = false;
                        for (label j = 0; j < k && !seen; ++j) seen = v[j] == v[k];
                        if (seen) continue;
                        double* q = &normal[static_cast<std::size_t>(v[k]) * 3];
                        for (int c = 0; c < 3; ++c) q[c] += n[c];
                    }
                }
            }
            for (std::size_t pt = 0; pt < nPoints; ++pt) {
                double* q = &normal[pt * 3];
                const double m = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]) + kVSmall;
                for (int c = 0; c < 3; ++c) q[c] /= m;
            }
        }
        // Points on any patch (patch meshPoints), all patches.
        std::vector<char> onPatch(nPoints, 0);
        for (const Patch& p : mesh.patches)
            for (label f = p.start; f < p.start + p.size; ++f)
                for (label k = 0; k < mesh.faceSize(f); ++k) onPatch[static_cast<std::size_t>(mesh.face(f)[k])] = 1;

        for (const io::TimeDir& t : times) {
            out << "Time = " << t.name << "\n";
            const std::vector<Vec3> pts = io::readPoints(pointsAt(t));
            if (pts.size() != nPoints) throw std::runtime_error("points files differ in size");
            out << "Calculating cumulative mesh movement for time " << t.name << "\n";
            std::vector<double> disp(nPoints * 3), nd(nPoints, 0.0);
            for (std::size_t pt = 0; pt < nPoints; ++pt) {
                const double d[3] = {static_cast<double>(pts[pt].x) - static_cast<double>(points0[pt].x),
                                     static_cast<double>(pts[pt].y) - static_cast<double>(points0[pt].y),
                                     static_cast<double>(pts[pt].z) - static_cast<double>(points0[pt].z)};
                for (int c = 0; c < 3; ++c) disp[pt * 3 + c] = d[c];
                if (onPatch[pt]) {
                    const double* q = &normal[pt * 3];
                    nd[pt] = d[0] * q[0] + d[1] * q[1] + d[2] * q[2];
                }
            }
            const fs::path dir = region.empty() ? root / t.name : root / t.name / region;
            const std::string location = region.empty() ? t.name : t.name + "/" + region;
            fs::create_directories(dir);
            const auto boundary = [&]() {
                std::string s = "boundaryField\n{\n";
                for (const Patch& p : mesh.patches) {
                    const bool constraint =
                        p.type == "empty" || p.type == "symmetryPlane" || p.type == "symmetry" || p.type == "wedge";
                    s += "    " + p.name + "\n    {\n        type            " +
                         (constraint ? p.type : std::string("calculated")) + ";\n    }\n";
                }
                return s + "}\n";
            };
            const auto write = [&](const char* cls, const char* name, const std::vector<double>& v, int nc,
                                   const char* type) {
                std::string s = geometricFieldHeader(cls, location, name, "[0 0 0 0 0 0 0]", wo);
                s += "internalField   " + geometricValueText(v, nc, type, wo) + "\n";
                s += boundary();
                s += io::fileFooter();
                io::writeFileContents((dir / name).string(), s, wo.compress);
            };
            write("pointScalarField", "normalDisplacement", nd, 1, "scalar");
            write("pointVectorField", "displacement", disp, 3, "vector");
        }
        // Time::printExecutionTime (timings differ from run to run).
        const double cpu = double(std::clock() - cpu0) / CLOCKS_PER_SEC;
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
        out << "ExecutionTime = " << std::round(cpu * 100) / 100 << " s  ClockTime = " << std::llround(wall)
            << " s\n\n";
        out << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
