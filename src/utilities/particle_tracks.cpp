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
//
// `vela steadyParticleTracks` (steadyParticleTracks): per selected time,
// the parcels of the cloud in constant/particleTrackDict (cloud, fields)
// are joined into tracks by (origProcId, origId) in order of first
// appearance, each track sorted by age (stable), and written to
// VTK/<time>/particleTracks.vtk with the listed label, scalar and vector
// fields (processed by type, at writePrecision).
#include "vela/utilities/particle_tracks.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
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

// From field_files.hpp (not included: its FieldKind clashes with ours).
void printOptimisationSwitches(const io::ControlDict& control, const char* tool);

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runParticleTracks(const std::vector<std::string>& /*argv*/) {
    std::cerr
        << "--> VelaCFD FATAL ERROR (vela particleTracks):\nunsupported [particleTracks]: single-precision builds "
           "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
int runSteadyParticleTracks(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela steadyParticleTracks):\nunsupported [steadyParticleTracks]: "
                 "single-precision builds (VELA_SINGLE_PRECISION)\n";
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
    // OpenFOAM 13 writes the barycentric coordinates as positions (class
    // IOPosition).
    std::string coord = "coordinates";
    if (!fs::exists(dir / "coordinates", ec)) {
        if (!fs::exists(dir / "positions", ec)) return out;
        if (!lagrangian::positionsAreBarycentric((dir / "positions").string()))
            io::refuse(kTool, dir.string() + ": a cloud in the pre-v1706 positions format (no coordinates file)");
        coord = "positions";
    }
    for (const char* f : {coord.c_str(), "origId", "origProcId"}) {
        if (!fs::exists(dir / f, ec)) io::refuse(kTool, (dir / f).string() + " is missing");
        if (!asciiFile(dir / f)) io::refuse(kTool, "binary cloud files (" + (dir / f).string() + ")");
    }
    const auto tok = lagrangian::cloudListTokens((dir / coord).string());
    const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
    const auto co = lagrangian::readCloudNumbers((dir / coord).string(), n, 7);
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

// The class of a cloud field file (FoamFile header), "" when unreadable.
std::string fieldClass(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::string head(4096, '\0');
    in.read(head.data(), static_cast<std::streamsize>(head.size()));
    head.resize(static_cast<std::size_t>(in.gcount()));
    const auto ff = head.find("FoamFile");
    if (ff == std::string::npos) return "";
    const auto pos = head.find("class", ff);
    if (pos == std::string::npos) return "";
    const auto b = head.find_first_not_of(" \t", pos + 5);
    const auto e = head.find_first_of(" \t;\n", b);
    return head.substr(b, e - b);
}

// IOField<Type>::typeName and component counts, in processFields order.
struct FieldKind {
    const char* cls;
    int nComp;
};
constexpr FieldKind kKinds[] = {{"labelField", 1},           {"scalarField", 1},     {"vectorField", 3},
                                {"sphericalTensorField", 1}, {"symmTensorField", 6}, {"tensorField", 9}};

}  // namespace

int runSteadyParticleTracks(const std::vector<std::string>& argv) {
    const char* tool = "steadyParticleTracks";
    std::string caseDir = ".", dictOpt;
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
            } else if (s == "-dict") {
                dictOpt = value();
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela steadyParticleTracks [-case <dir>] [-dict <file>] [-time <ranges>] "
                             "[-latestTime] [-noZero]\n"
                             "Write each time's parcel samples, joined into tracks by origin and sorted by age,\n"
                             "to VTK/<time>/particleTracks.vtk (constant/particleTrackDict), as OpenFOAM's\n"
                             "steadyParticleTracks does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(tool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela steadyParticleTracks -help)");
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
                io::refuse(tool, "a mesh in time directory " + t.name + " (moving meshes)");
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
                io::refuse(tool, "processor patch " + p.name + " (decomposed cases)");
        const MeshGeometry geo = computeGeometry(mesh);
        const lagrangian::TrackMesh tm(mesh, geo);
        const lagrangian::TrackMeshView view = tm.hostView();

        io::ParseOptions po;
        po.caseDir = caseDir;
        // OpenFOAM 13: system/steadyParticleTracksDict with cloudName;
        // v1912: constant/particleTrackDict with cloud.
        const bool of13 = io::foundationDialect();
        const fs::path dictPath = !dictOpt.empty()
                                      ? (fs::path(dictOpt).is_absolute() ? fs::path(dictOpt) : root / dictOpt)
                                  : of13 ? root / "system" / "steadyParticleTracksDict"
                                         : root / "constant" / "particleTrackDict";
        const io::Dictionary props = io::readDictionary(dictPath.string(), po);
        const std::string cloud = props.get<std::string>(of13 ? "cloudName" : "cloud");
        const std::vector<std::string> userFields = props.get<std::vector<std::string> >("fields");

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << tlog.str() << "Create mesh for time = " << startName << "\n\n";
        const fs::path vtkPath = rootName / "VTK";
        fs::create_directories(vtkPath);
        for (const io::TimeDir& t : times) {
            out << "Time = " << t.name << "\n";
            const fs::path vtkTimePath = vtkPath / t.name;
            fs::create_directories(vtkTimePath);
            out << "    Reading particle positions\n";
            const fs::path cloudDir = root / t.name / "lagrangian" / cloud;
            const std::vector<Parcel> parcels = readCloud(cloudDir, view);
            out << "\n    Read " << parcels.size() << " particles\n";
            // Tracks by (origProc, origId), numbered by first appearance.
            std::map<std::pair<label, label>, label> trackOf;
            std::vector<label> particleToTrack(parcels.size());
            for (std::size_t i = 0; i < parcels.size(); ++i) {
                const auto key = std::make_pair(parcels[i].origProc, parcels[i].origId);
                const auto it = trackOf.find(key);
                if (it != trackOf.end()) {
                    particleToTrack[i] = it->second;
                } else {
                    const label n = static_cast<label>(trackOf.size());
                    trackOf.emplace(key, n);
                    particleToTrack[i] = n;
                }
            }
            const std::size_t nTracks = trackOf.size();
            if (nTracks == 0) {
                out << "\n    No track data\n\n";
                continue;
            }
            out << "\n    Generating " << nTracks << " tracks\n";
            // The cloud's field files by class.
            std::map<std::string, std::string> classOf;
            for (const auto& e : fs::directory_iterator(cloudDir, ec))
                if (e.is_regular_file()) classOf[e.path().filename().string()] = fieldClass(e.path());
            auto readField = [&](const std::string& name, int width) {
                if (!asciiFile(cloudDir / name)) io::refuse(tool, "binary cloud files (" + name + ")");
                const auto tok = lagrangian::cloudListTokens((cloudDir / name).string());
                const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
                if (n != parcels.size())
                    throw std::runtime_error("field " + name + " has " + std::to_string(n) + " values for " +
                                             std::to_string(parcels.size()) + " particles");
                return lagrangian::readCloudNumbers((cloudDir / name).string(), n, width);
            };
            if (classOf.count("age") == 0 || classOf["age"] != "scalarField")
                io::refuse(tool, "a cloud without a scalar age field (OpenFOAM aborts)");
            const std::vector<double> age = readField("age", 1);
            // Samples per track, sorted by age (stable).
            std::vector<std::vector<label> > particleMap(nTracks);
            for (std::size_t i = 0; i < parcels.size(); ++i)
                particleMap[static_cast<std::size_t>(particleToTrack[i])].push_back(static_cast<label>(i));
            for (auto& ids : particleMap)
                std::stable_sort(ids.begin(), ids.end(), [&](label a, label b) {
                    return age[static_cast<std::size_t>(a)] < age[static_cast<std::size_t>(b)];
                });
            const fs::path vtkFile = vtkTimePath / "particleTracks.vtk";
            out << "\n    Writing particle tracks to \"" << vtkFile.string() << "\"\n";
            std::ostringstream os;
            os.precision(prec);
            const std::size_t nPoints = parcels.size();
            os << "# vtk DataFile Version 2.0\nparticleTracks\nASCII\nDATASET POLYDATA\nPOINTS " << nPoints
               << " float\n";
            out << "\n    Writing points\n";
            for (const auto& ids : particleMap)
                for (label id : ids) {
                    const Vec3& p = parcels[static_cast<std::size_t>(id)].position;
                    os << static_cast<double>(p.x) << ' ' << static_cast<double>(p.y) << ' ' << static_cast<double>(p.z)
                       << '\n';
                }
            out << "\n    Writing track lines\n";
            os << "\nLINES " << nTracks << ' ' << nPoints + nTracks << '\n';
            label g = 0;
            for (const auto& ids : particleMap) {
                os << ids.size() << '\n';
                for (std::size_t j = 0; j < ids.size(); ++j) {
                    os << ' ' << g++;
                    if ((j + 1) % 10 == 0 && j != 0) os << '\n';
                }
                os << '\n';
            }
            // validateFields: user fields of any known class.
            label nFields = 0;
            for (const std::string& f : userFields) {
                bool ok = false;
                if (classOf.count(f))
                    for (const FieldKind& k : kKinds) ok = ok || classOf[f] == k.cls;
                if (ok)
                    ++nFields;
                else
                    out << "\n*** Warning: user specified field '" << f << "' unavailable\n";
            }
            os << "POINT_DATA " << nPoints << "\nFIELD attributes " << nFields << '\n';
            out << "\n    Processing fields\n\n";
            for (const FieldKind& k : kKinds) {
                std::vector<std::string> names;
                for (const std::string& f : userFields)
                    if (classOf.count(f) && classOf[f] == k.cls) names.push_back(f);
                if (names.empty()) continue;
                if (std::string(k.cls) == "sphericalTensorField" || std::string(k.cls) == "symmTensorField" ||
                    std::string(k.cls) == "tensorField")
                    io::refuse(tool, std::string("tensor cloud fields (") + names[0] + ")");
                std::vector<std::vector<double> > values;
                for (const std::string& f : names) {
                    out << "        reading field " << f << "\n";
                    values.push_back(readField(f, k.nComp));
                }
                const std::size_t step = static_cast<std::size_t>(std::max(8 / k.nComp, 1));
                const bool isLabel = std::string(k.cls) == "labelField";
                for (std::size_t fi = 0; fi < names.size(); ++fi) {
                    out << "        writing field " << names[fi] << "\n";
                    os << '\n' << names[fi] << ' ' << k.nComp << ' ' << values[fi].size() / k.nComp << " float\n";
                    for (const auto& ids : particleMap) {
                        for (std::size_t i = 0; i < ids.size(); ++i) {
                            const std::size_t base = static_cast<std::size_t>(ids[i]) * k.nComp;
                            for (int c = 0; c < k.nComp; ++c) {
                                if (c) os << ' ';
                                const double v = values[fi][base + static_cast<std::size_t>(c)];
                                if (isLabel)
                                    os << static_cast<long long>(v);
                                else
                                    os << v;
                            }
                            os << ((i + 1) % step == 0 || i + 1 == ids.size() ? '\n' : ' ');
                        }
                    }
                }
            }
            std::ofstream f(vtkFile, std::ios::binary);
            f << os.str();
            if (!f) throw std::runtime_error("cannot write " + vtkFile.string());
            out << "\n";
        }
        out << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela steadyParticleTracks):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

namespace {}  // namespace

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
        // OpenFOAM 13: system/particleTracksDict (cloudName, setFormat
        // required); v1912: constant/particleTrackProperties.
        const bool of13 = io::foundationDialect();
        const io::Dictionary props =
            of13 ? io::readDictionary((root / "system" / "particleTracksDict").string(), po)
                 : io::readDictionary((root / "constant" / "particleTrackProperties").string(), po);
        const std::string cloud = props.get<std::string>(of13 ? "cloudName" : "cloud");
        const label sampleFrequency = props.get<label>("sampleFrequency");
        const label maxPositions = props.get<label>("maxPositions");
        const std::string setFormat =
            of13 ? props.get<std::string>("setFormat") : props.getOrDefault<std::string>("setFormat", "vtk");
        if (of13 ? setFormat != "raw" : setFormat != "vtk")
            io::refuse(kTool, "setFormat " + setFormat + (of13 ? " (raw is implemented)" : " (only vtk)"));
        if (sampleFrequency <= 0) io::refuse(kTool, "sampleFrequency below 1 (OpenFOAM divides by it)");

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << tlog.str() << "Create mesh for time = " << startName << "\n\n";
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
        if (of13) {
            // OpenFOAM 13's raw set writer: a header of right-aligned
            // column names, the points of each track, two blank lines between
            // tracks (empty tracks write nothing).
            const fs::path file = vtkDir / "tracks.xy";
            out << "\nWriting particle tracks in " << setFormat << " format to \"" << vtkDir.string() << "\"\n\n";
            const int cw = prec + 7;
            std::ostringstream os;
            os << "# " << std::setw(cw - 2) << "x" << ' ' << std::setw(cw) << "y" << ' ' << std::setw(cw) << "z"
               << "\n";
            os << std::setprecision(prec);
            bool first = true;
            for (const auto& tr : tracks) {
                if (tr.empty()) continue;
                if (!first) os << "\n\n\n";
                for (std::size_t i = 0; i < tr.size(); ++i) {
                    if (i) os << "\n";
                    os << std::setw(cw) << static_cast<double>(tr[i].x) << ' ' << std::setw(cw)
                       << static_cast<double>(tr[i].y) << ' ' << std::setw(cw) << static_cast<double>(tr[i].z);
                }
                first = false;
            }
            if (!first) os << "\n";
            std::ofstream f(file, std::ios::binary);
            f << os.str();
            if (!f) throw std::runtime_error("cannot write " + file.string());
            out << "End\n\n";
            return 0;
        }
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
