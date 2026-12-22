// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Function objects of OpenFOAM v1912's interface tracking (finite-area)
// library: pointHistory (the position of one mesh point over time) and
// writeFreeSurface (the free-surface control points as legacy VTK).
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

// OpenFOAM's Ostream at precision 12 (the history file's precision).
std::string g12(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.12g", x == 0 ? 0.0 : x);
    return buf;
}

}  // namespace

PointHistory::PointHistory(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::active()) io::refuse("functionObjects", dict.path() + ": pointHistory in a decomposed run");
    if (dict.found("historyPointID"))
        io::refuse("functionObjects", dict.path() + ": pointHistory historyPointID (refHistoryPoint is supported)");
    const std::vector<double> r = dict.get<std::vector<double>>("refHistoryPoint");
    if (r.size() != 3) throw std::runtime_error(dict.path() + "/refHistoryPoint: a vector");
    const Vec3 ref{static_cast<scalar>(r[0]), static_cast<scalar>(r[1]), static_cast<scalar>(r[2])};
    fileName_ = dict.getOrDefault<std::string>("fileName", "history");
    // The nearest mesh point (the first of equally near ones).
    const PolyMesh& mesh = host.polyMesh();
    scalar best = -1;
    for (label i = 0; i < mesh.nPoints(); ++i) {
        const scalar d = magSqr(mesh.points[i] - ref);
        if (best < 0 || d < best) best = d, point_ = i;
    }
    if (point_ < 0) throw std::runtime_error(dict.path() + ": the mesh has no points");
    const Vec3& p = mesh.points[point_];
    std::ostream& log = host.log();
    log << "History point ID: " << point_ << "\nHistory point coordinates: (" << host.num(p.x) << " "
        << host.num(p.y) << " " << host.num(p.z) << ")\nReference point coordinates: (" << host.num(ref.x) << " "
        << host.num(ref.y) << " " << host.num(ref.z) << ")\n";
    const std::string dir = host.caseRef().dir() + "/history/" + host.startTimeName();
    std::filesystem::create_directories(dir);
    path_ = dir + "/" + fileName_;
    std::ofstream f(path_);
    if (!f) throw std::runtime_error(dict.path() + ": cannot write " + path_);
    f << "# Time\tX\tY\tZ\n";
    writeRow(f, host.time());
}

void PointHistory::writeRow(std::ostream& f, double t) const {
    const Vec3& p = host_.polyMesh().points[point_];
    f << g12(t) << '\t' << g12(p.x) << '\t' << g12(p.y) << '\t' << g12(p.z) << '\n';
}

void PointHistory::execute() {
    std::ofstream f(path_, std::ios::app);
    writeRow(f, host_.time());
}

WriteFreeSurface::WriteFreeSurface(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (!host.interfaceTrackingMesh())
        io::refuse("functionObjects", dict.path() + ": writeFreeSurface needs an interfaceTrackingFvMesh");
    if (parallel::active()) io::refuse("functionObjects", dict.path() + ": writeFreeSurface in a decomposed run");
}

void WriteFreeSurface::execute() {}

void WriteFreeSurface::write() {
    const std::vector<Vec3> cp = host_.freeSurfaceControlPoints();
    namespace fs = std::filesystem;
    const std::string dir = host_.caseRef().dataDir() + "/" + host_.timeName();
    fs::create_directories(dir);
    const std::string path = dir + "/freeSurfaceControlPoints.vtk";
    std::ofstream f(path);
    if (!f) throw std::runtime_error("writeFreeSurface: cannot write " + path);
    f << "# vtk DataFile Version 2.0\n\"" << fs::absolute(path).lexically_normal().string()
      << "\"\nASCII\nDATASET POLYDATA\nPOINTS " << cp.size() << " float\n";
    for (const Vec3& v : cp) f << host_.num(v.x) << ' ' << host_.num(v.y) << ' ' << host_.num(v.z) << '\n';
    f << "VERTICES " << cp.size() << ' ' << 2 * cp.size() << '\n';
    for (std::size_t i = 0; i < cp.size(); ++i) f << "1 " << i << '\n';
}

}  // namespace vela::functionObjects
