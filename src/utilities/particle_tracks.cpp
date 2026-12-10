// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela particleTracks`: OpenFOAM v1912's particleTracks. For the cloud
// named in constant/particleTrackProperties (cloud, sampleFrequency,
// maxPositions, setFormat vtk), every selected time's parcels are read as a
// passiveParticleCloud (<time>/lagrangian/<cloud>/coordinates, origId,
// origProcId; no directory = no parcels); a parcel's position is its
// barycentric coordinates applied to its tet (cell centre, base point and
// the face triangle), as particle::position() computes it. Parcels are
// numbered globally by origin processor then origId; every
// sampleFrequency-th one gets a track, to which each time appends its
// position (up to maxPositions). The tracks go to VTK/particleTracks.vtk in
// the legacy VTK polydata layout of OpenFOAM's vtkSetWriter (points written
// as float at writePrecision). Binary or pre-v1706 clouds, other set
// formats and cases where OpenFOAM would index past its track list are
// refused.
#include "vela/utilities/particle_tracks.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

#ifndef VELA_SINGLE_PRECISION
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/mesh/geometry.hpp"
#endif

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runParticleTracks(const std::vector<std::string>& /*argv*/) {
    std::cerr
        << "--> VelaCFD FATAL ERROR (vela particleTracks):\nunsupported [particleTracks]: single-precision builds "
           "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "particleTracks";

struct Parcel {
    Vec3 position;
    label origId = 0, origProc = 0;
};

bool asciiFile(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::string head(4096, '\0');
    in.read(head.data(), static_cast<std::streamsize>(head.size()));
    head.resize(static_cast<std::size_t>(in.gcount()));
    const auto pos = head.find("format");
    if (pos == std::string::npos) return true;
    return head.compare(head.find_first_not_of(" \t", pos + 6), 6, "binary") != 0;
}

std::vector<Parcel> readCloud(const fs::path& dir, const lagrangian::TrackMeshView& view) {
    std::vector<Parcel> out;
    std::error_code ec;
    if (!fs::exists(dir / "coordinates", ec)) {
        if (fs::exists(dir / "positions", ec))
            io::refuse(kTool, dir.string() + ": a cloud in the pre-v1706 positions format (no coordinates file)");
        return out;
    }
    for (const char* f : {"coordinates", "origId", "origProcId"}) {
        if (!fs::exists(dir / f, ec)) io::refuse(kTool, (dir / f).string() + " is missing");
        if (!asciiFile(dir / f)) io::refuse(kTool, "binary cloud files (" + (dir / f).string() + ")");
    }
    const auto tok = lagrangian::cloudListTokens((dir / "coordinates").string());
    const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
    const auto co = lagrangian::readCloudNumbers((dir / "coordinates").string(), n, 7);
    const auto oid = lagrangian::readCloudNumbers((dir / "origId").string(), n, 1);
    const auto opid = lagrangian::readCloudNumbers((dir / "origProcId").string(), n, 1);
    out.resize(n);
    for (std::size_t k = 0; k < n; ++k) {
        lagrangian::TrackState s;
        s.y = lagrangian::Bary{co[7 * k], co[7 * k + 1], co[7 * k + 2], co[7 * k + 3]};
        s.cell = static_cast<label>(co[7 * k + 4]);
        s.tetFace = static_cast<label>(co[7 * k + 5]);
        s.tetPt = static_cast<label>(co[7 * k + 6]);
        if (s.cell < 0 || s.tetFace < 0 || s.tetFace >= view.nFaces)
            throw std::runtime_error((dir / "coordinates").string() + ": parcel " + std::to_string(k) +
                                     " is not in the mesh");
        out[k].position = lagrangian::position(view, s);
        out[k].origId = static_cast<label>(oid[k]);
        out[k].origProc = static_cast<label>(opid[k]);
        if (out[k].origProc < 0 || out[k].origId < 0)
            io::refuse(kTool, "parcels without an origin (origId or origProcId below 0)");
    }
    return out;
}

}  // namespace

int runParticleTracks(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    TimeOptions topt;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela particleTracks [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Write the tracks of a cloud's parcels over the times to VTK/particleTracks.vtk\n"
                             "(constant/particleTrackProperties), as OpenFOAM's particleTracks does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela particleTracks -help)");
            }
        }
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        fs::path rootName = root;
        if (rootName.filename().empty()) rootName = rootName.parent_path();
        const io::ControlDict control = io::readControlDict(caseDir);
        const int prec = control.writePrecision;
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        std::string startName = "constant";
        if (!times.empty())
            startName = times[0].name;
        else if (!io::listTimes(caseDir).empty())
            startName = io::startTimeDir(caseDir, control).name;

        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir));
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name + " (decomposed cases)");
        const MeshGeometry geo = computeGeometry(mesh);
        const lagrangian::TrackMesh tm(mesh, geo);
        const lagrangian::TrackMeshView view = tm.hostView();

        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary props = io::readDictionary((root / "constant" / "particleTrackProperties").string(), po);
        const std::string cloud = props.get<std::string>("cloud");
        const label sampleFrequency = props.get<label>("sampleFrequency");
        const label maxPositions = props.get<label>("maxPositions");
        const std::string setFormat = props.getOrDefault<std::string>("setFormat", "vtk");
        if (setFormat != "vtk") io::refuse(kTool, "setFormat " + setFormat + " (only vtk)");
        if (sampleFrequency <= 0) io::refuse(kTool, "sampleFrequency below 1 (OpenFOAM divides by it)");

        std::ostream& out = std::cout;
        out << "Create time\n\n" << tlog.str() << "Create mesh for time = " << startName << "\n\n";
        out << "Scanning times to determine track data for cloud " << cloud << "\n\n";
        std::vector<std::vector<Parcel> > clouds;
        std::vector<label> maxIds(1, -1);
        for (const io::TimeDir& t : times) {
            out << "Time = " << t.name << "\n    Reading particle positions\n";
            clouds.push_back(readCloud(root / t.name / "lagrangian" / cloud, view));
            out << "    Read " << clouds.back().size() << " particles\n";
            for (const Parcel& p : clouds.back()) {
                if (p.origProc >= static_cast<label>(maxIds.size()))
                    maxIds.resize(static_cast<std::size_t>(p.origProc) + 1, -1);
                maxIds[static_cast<std::size_t>(p.origProc)] =
                    std::max(maxIds[static_cast<std::size_t>(p.origProc)], p.origId);
            }
        }
        out << "Detected particles originating from " << maxIds.size() << " processors.\n\n";
        out << "\nParticle statistics:\n";
        std::vector<label> startIds(maxIds.size(), 0);
        for (std::size_t p = 0; p < maxIds.size(); ++p) {
            out << "    Found " << maxIds[p] + 1 << " particles originating from processor " << p << "\n";
            if (p + 1 < maxIds.size()) startIds[p + 1] += startIds[p] + maxIds[p] + 1;
        }
        out << "\n\n";
        const label nParticle = startIds.back() + maxIds.back() + 1;
        const label nTracks = nParticle / sampleFrequency;
        if (nTracks == 0) io::refuse(kTool, "no tracks to write (OpenFOAM fails on an empty track list)");
        out << "\nGenerating " << nTracks << " particle tracks for cloud " << cloud << "\n\n";
        std::vector<std::vector<Vec3> > tracks(static_cast<std::size_t>(nTracks));
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            out << "Time = " << times[ti].name << "\n    Reading particle positions\n    Constructing tracks\n\n";
            for (const Parcel& p : clouds[ti]) {
                const label globalId = startIds[static_cast<std::size_t>(p.origProc)] + p.origId;
                if (globalId % sampleFrequency != 0) continue;
                const label trackId = globalId / sampleFrequency;
                if (trackId >= nTracks)
                    io::refuse(kTool, "a parcel past the last track (OpenFOAM writes past its track list)");
                auto& tr = tracks[static_cast<std::size_t>(trackId)];
                if (static_cast<label>(tr.size()) < maxPositions) tr.push_back(p.position);
            }
        }

        const fs::path vtkDir = rootName / "VTK";
        fs::create_directories(vtkDir);
        const fs::path vtkFile = vtkDir / "particleTracks.vtk";
        out << "\nWriting particle tracks in " << setFormat << " format to \"" << vtkFile.string() << "\"\n\n";
        std::ostringstream os;
        os.precision(prec);
        std::size_t nPoints = 0;
        for (const auto& tr : tracks) nPoints += tr.size();
        os << "# vtk DataFile Version 2.0\ntrack0\nASCII\nDATASET POLYDATA\nPOINTS " << nPoints << " double\n";
        for (const auto& tr : tracks)
            for (const Vec3& p : tr)
                os << static_cast<double>(static_cast<float>(p.x)) << ' '
                   << static_cast<double>(static_cast<float>(p.y)) << ' '
                   << static_cast<double>(static_cast<float>(p.z)) << '\n';
        os << "LINES " << tracks.size() << ' ' << nPoints + tracks.size() << '\n';
        std::size_t g = 0;
        for (const auto& tr : tracks) {
            os << tr.size();
            for (std::size_t i = 0; i < tr.size(); ++i) os << ' ' << g++;
            os << '\n';
        }
        os << "POINT_DATA " << nPoints << "\n FIELD attributes 0\n";
        std::ofstream f(vtkFile, std::ios::binary);
        f << os.str();
        if (!f) throw std::runtime_error("cannot write " + vtkFile.string());
        out << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela particleTracks):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
