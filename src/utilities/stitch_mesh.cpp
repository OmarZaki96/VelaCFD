// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela stitchMesh`: OpenFOAM v1912's stitchMesh: perfectly aligned
// patches (perfectInterface; `-perfect`, or `match perfect;` entries of
// system/stitchMeshDict) and sliding-interface matches (integral, the
// command-line default, and partial; sliding_interface.cpp does the
// coupling). Patch values of faces a partial match leaves in the master or
// slave patch are mapped from the face they were cut from (other
// nonuniform patch entries there are refused).
//  - each perfect action adds the face zone <master><slave>CutFaceZone (master
//    faces, no flips), matches every slave point to a master point and
//    every master face centre to a slave face centre (matchPoints, within
//    1e-3 of the shortest master patch edge), removes the slave faces and
//    points, renumbers the other faces on slave points, and makes the
//    master faces internal (owner = lower cell; reversed faces flip their
//    zone flip). Faces keep their other zones; the emptied patches stay.
//  - the mesh, its zones, polyMesh/meshModifiers (the last action's
//    perfectInterface), the volume fields of the start time (the two
//    patches now empty) and meshPhi (movePoints after each change: swept
//    volumes from the inflated points) are written at start + deltaT (or over the original with -overwrite),
//    ASCII values at max(10, writePrecision) digits.

#include "vela/utilities/stitch_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "sliding_interface.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runStitchMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela stitchMesh):\nunsupported [stitchMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "stitchMesh";

struct Action {
    std::string key, match, master, slave;
};

double dist2(const PPoint& a, const PPoint& b) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return x * x + y * y + z * z;
}

// matchPoints: for every point of `from` the nearest point of `to` within
// tol (refused when two candidates are within tol: OpenFOAM then picks by
// its sorted-distance scan).
std::vector<label> matchPoints(const std::vector<PPoint>& from, const std::vector<PPoint>& to, double tol,
                               const char* what) {
    std::vector<label> out(from.size(), -1);
    for (std::size_t i = 0; i < from.size(); ++i) {
        label best = -1;
        int nIn = 0;
        double bestD = std::numeric_limits<double>::max();
        for (std::size_t j = 0; j < to.size(); ++j) {
            const double d = dist2(from[i], to[j]);
            if (d <= tol * tol) {
                ++nIn;
                if (d < bestD) {
                    bestD = d;
                    best = static_cast<label>(j);
                }
            }
        }
        if (best < 0)
            throw std::runtime_error(std::string(what) + " of patch sides do not match to within tolerance " +
                                     std::to_string(tol));
        if (nIn > 1) io::refuse(kTool, std::string("several ") + what + " within the matching tolerance");
        out[i] = best;
    }
    return out;
}

PPoint faceCentre(const std::vector<label>& f, const std::vector<PPoint>& p) { return faceCentreOf(f, p); }

// triangle::sweptVol and face::sweptVol (centre-point fan), op for op.
double triSweptVol(const PPoint& a, const PPoint& b, const PPoint& c, const PPoint& ta, const PPoint& tb,
                   const PPoint& tc) {
    auto sub = [](const PPoint& x, const PPoint& y) { return PPoint{x[0] - y[0], x[1] - y[1], x[2] - y[2]}; };
    auto cross = [](const PPoint& x, const PPoint& y) {
        return PPoint{x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
    };
    auto dot = [](const PPoint& x, const PPoint& y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
    return (1.0 / 12.0) *
           (dot(sub(ta, a), cross(sub(b, a), sub(c, a))) + dot(sub(tb, b), cross(sub(c, b), sub(ta, b))) +
            dot(sub(c, tc), cross(sub(tb, tc), sub(ta, tc))) + dot(sub(ta, a), cross(sub(b, a), sub(c, a))) +
            dot(sub(b, tb), cross(sub(ta, tb), sub(tc, tb))) + dot(sub(c, tc), cross(sub(b, tc), sub(ta, tc))));
}

double faceSweptVol(const std::vector<label>& f, const std::vector<PPoint>& o, const std::vector<PPoint>& n) {
    const PPoint co = faceCentreOf(f, o), cn = faceCentreOf(f, n);
    double sv = 0;
    const std::size_t np = f.size();
    auto P = [&](const std::vector<PPoint>& x, std::size_t i) -> const PPoint& {
        return x[static_cast<std::size_t>(f[i])];
    };
    for (std::size_t i = 0; i + 1 < np; ++i) sv += triSweptVol(co, P(o, i), P(o, i + 1), cn, P(n, i), P(n, i + 1));
    sv += triSweptVol(co, P(o, np - 1), P(o, 0), cn, P(n, np - 1), P(n, 0));
    return sv;
}

}  // namespace

int runStitchMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, tolDict;
    bool noOverwrite = false;
    bool overwrite = false, intermediate = false, integral = false, partial = false, perfect = false;
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-toleranceDict" && i + 1 < argv.size()) {
                tolDict = argv[++i];
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-intermediate") {
                intermediate = true;
            } else if (s == "-integral") {
                integral = true;
            } else if (s == "-partial") {
                partial = true;
            } else if (s == "-perfect") {
                perfect = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela stitchMesh [-case <dir>] [-overwrite] [-noOverwrite] [-intermediate] [-dict "
                             "<file>]\n"
                             "                       [-toleranceDict <file>] [-perfect | -integral | -partial]\n"
                             "                       [<masterPatch> <slavePatch>]\n"
                             "Couple patch pairs into internal faces, as OpenFOAM's stitchMesh does\n"
                             "(perfectInterface or slidingInterface, integral or partial).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        const bool useArgs = !args.empty();
        if (useArgs && args.size() != 2)
            throw std::runtime_error("Expected 2 arguments (master and slave patch), found " +
                                     std::to_string(args.size()));
        if (useArgs && !dictPath.empty())
            throw std::runtime_error("Cannot specify both dictionary and command-line arguments");
        if (!useArgs && (integral || partial || perfect))
            throw std::runtime_error("Only specify -integral, -partial or -perfect with command-line arguments");
        if (integral + partial + perfect > 1)
            throw std::runtime_error("Can only specify one of -integral | -partial | -perfect.");

        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        // OpenFOAM v2412: the sliding interface's face zones are <merge>Side0Zone
        // and Side1Zone; meshPhi, meshModifiers and uniform/time in v2412's layout.
        const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
        const char* masterZoneSuffix = esi2412 ? "Side0Zone" : "MasterZone";
        const char* slaveZoneSuffix = esi2412 ? "Side1Zone" : "SlaveZone";
        io::WriteOptions wo = control.writeOptions();
        // IOstream::defaultPrecision(max(10u, ...)) for everything written.
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        wo.pointsMinPrecision = 0;
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << start.name << "\n\n";
        std::string inst = "constant";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces")) inst = t.name;
        const std::string pmDir = (root / inst / "polyMesh").string();
        if (!fs::exists(fs::path(pmDir) / "points")) io::refuse(kTool, "points in another instance than the faces");
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, p.type + " patch " + p.name);
        if (!extras.pointZones.empty()) io::refuse(kTool, "point zones");
        // The written point zones file (empty unless a sliding interface adds one).

        auto findPatch = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == n) return static_cast<label>(p);
            return -1;
        };
        auto checkPatch = [&](const std::string& n) {
            const label p = findPatch(n);
            if (p < 0) {
                std::cout << "No patch " << n << " in mesh\nKnown patches: " << mesh.patches.size() << "(";
                for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                    std::cout << (q ? " " : "") << mesh.patches[q].name;
                std::cout << ")\n";
                return false;
            }
            if (mesh.patches[static_cast<std::size_t>(p)].size == 0) {
                std::cout << "Patch " << n << " has zero size\n";
                return false;
            }
            return true;
        };

        std::vector<Action> actions;
        if (useArgs) {
            std::cout << "    " << args[0] << " / " << args[1] << "\n";
            if (!checkPatch(args[0]) || !checkPatch(args[1])) throw std::runtime_error("Cannot continue");
            actions.push_back({"stitchMesh", perfect ? "perfect" : partial ? "partial" : "integral", args[0], args[1]});
        } else {
            const fs::path dp = dictPath.empty() ? root / "system" / "stitchMeshDict" : root / dictPath;
            const io::Dictionary d = io::readDictionary(dp.string());
            std::cout << "Reading stitchMeshDict with " << d.size() << " entries\n";
            std::set<std::string> requested;
            for (const io::Entry* e : d.entries()) {
                if (!e->isDict()) {
                    std::cout << "Ignoring non-dictionary entry: " << e->keyword() << "\n";
                    continue;
                }
                const io::Dictionary& a = e->dict();
                std::string match = "partial";
                if (a.found("match")) {
                    match = a.get<std::string>("match");
                    if (match != "perfect" && match != "integral" && match != "partial") {
                        std::cout << "Error: unknown match type - " << match
                                  << " should be one of 2(integral partial)\n";
                        continue;
                    }
                }
                const std::string m = a.get<std::string>("master"), s = a.get<std::string>("slave");
                std::cout << "    " << m << " / " << s << "\n";
                if (!requested.insert(m).second) {
                    std::cout << "Error: patch specified multiple times - " << m << "\n";
                    continue;
                }
                if (!requested.insert(s).second) {
                    std::cout << "Error: patch specified multiple times - " << s << "\n";
                    requested.erase(m);
                    continue;
                }
                if (!checkPatch(m) || !checkPatch(s)) {
                    requested.erase(m);
                    requested.erase(s);
                    continue;
                }
                actions.push_back({e->keyword(), match, m, s});
            }
        }
        std::cout << "\n" << actions.size() << " validated actions\n";
        if (actions.empty()) {
            std::cout << "\nStopping\n\n";
            return 1;
        }
        // Sliding interface tolerances (-toleranceDict, read from constant/).
        SlidingTolerances slideTol;
        if (!tolDict.empty()) {
            const io::Dictionary td = io::readDictionary((root / "constant" / tolDict).string());
            auto rd = [&](const char* k, double& v) {
                if (td.found(k)) v = td.get<double>(k);
            };
            auto rl = [&](const char* k, label& v) {
                if (td.found(k)) v = td.get<label>(k);
            };
            rd("pointMergeTol", slideTol.pointMergeTol);
            rd("edgeMergeTol", slideTol.edgeMergeTol);
            rl("nFacesPerSlaveEdge", slideTol.nFacesPerSlaveEdge);
            rl("edgeFaceEscapeLimit", slideTol.edgeFaceEscapeLimit);
            rd("integralAdjTol", slideTol.integralAdjTol);
            rd("edgeMasterCatchFraction", slideTol.edgeMasterCatchFraction);
            rd("edgeCoPlanarTol", slideTol.edgeCoPlanarTol);
            rd("edgeEndCutoffTol", slideTol.edgeEndCutoffTol);
        }

        // Volume fields of the start time.
        const fs::path tdir = root / start.name;
        std::vector<std::pair<std::string, io::FieldData> > fields;
        std::cout << "Reading all current volfields\n";
        {
            std::error_code ec;
            std::map<std::string, std::string> all;
            if (fs::is_directory(tdir, ec)) all = fieldsIn(tdir);
            std::vector<label> sizes;
            for (const Patch& p : mesh.patches) sizes.push_back(p.size);
            for (const char* cls : {"volScalarField", "volVectorField", "volSphericalTensorField", "volSymmTensorField",
                                    "volTensorField"})
                for (const auto& [name, c] : all)
                    if (c == cls) {
                        if (c == "volSphericalTensorField") io::refuse(kTool, (tdir / name).string() + ": " + c);
                        std::cout << "Reading " << cls << ": " << name << "\n";
                        const std::string path = (tdir / name).string();
                        io::FieldData f = io::readField(path, &extras.patches, &sizes, mesh.nCells);
                        const int nc = f.nComponents;
                        const std::vector<double> cells = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                            const Patch& op = mesh.patches[p];
                            std::vector<double> pi;
                            for (label i = 0; i < op.size; ++i) {
                                const label cc = mesh.owner[static_cast<std::size_t>(op.start + i)];
                                for (int k = 0; k < nc; ++k) pi.push_back(cells[static_cast<std::size_t>(cc * nc + k)]);
                            }
                            writtenForm(f.patches[p], pi, nc, op.size, true, wo, path + ": patch " + op.name, kTool,
                                        name);
                        }
                        fields.emplace_back(name, std::move(f));
                    }
        }

        // Per-face zone and flip.
        auto zoneArrays = [&](std::vector<label>& zoneOf, std::vector<bool>& flip) {
            zoneOf.assign(static_cast<std::size_t>(mesh.nFaces()), -1);
            flip.assign(static_cast<std::size_t>(mesh.nFaces()), false);
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
                const io::Zone& zn = extras.faceZones[z];
                for (std::size_t i = 0; i < zn.labels.size(); ++i) {
                    const auto f = static_cast<std::size_t>(zn.labels[i]);
                    if (zoneOf[f] >= 0) io::refuse(kTool, "a face in two face zones");
                    zoneOf[f] = static_cast<label>(z);
                    flip[f] = i < zn.flipMap.size() && zn.flipMap[i];
                }
            }
        };

        std::string modifierText;
        std::size_t actioni = 0;
        std::vector<label> lastFaceMap;  // of the last sliding action: new face -> old (master) face
        std::vector<Patch> lastOldPatches;
        // fvMesh::movePoints after every action: meshPhi = swept volumes of the
        // faces from polyMesh's old motion points to the final points. Those
        // are stored once per time index (the inflated points: an added point
        // at its polyAddPoint master point), or, on the first motion of the
        // start time index, the moved points themselves; later topology
        // changes map them along (added points from their master point).
        bool haveOldPoints = false;
        std::size_t motionTimeIndex = 0, timeIndex = 0;
        std::vector<PPoint> oldMotion;
        std::vector<double> sweptVols;
        // pointMap: per new point its old point (added: the master point);
        // inflated: the new points before the move.
        auto movePoints = [&](const std::vector<label>& pointMap, const std::vector<PPoint>& inflated) {
            if (haveOldPoints) {
                std::vector<PPoint> m(pts.size());
                for (std::size_t i = 0; i < pts.size(); ++i) m[i] = oldMotion[static_cast<std::size_t>(pointMap[i])];
                oldMotion = std::move(m);
            }
            if (motionTimeIndex != timeIndex) {
                oldMotion = inflated;
                motionTimeIndex = timeIndex;
                haveOldPoints = true;
            } else if (!haveOldPoints) {
                oldMotion = pts;
                haveOldPoints = true;
            }
            sweptVols.assign(static_cast<std::size_t>(mesh.nFaces()), 0.0);
            for (label f = 0; f < mesh.nFaces(); ++f)
                sweptVols[static_cast<std::size_t>(f)] =
                    faceSweptVol(std::vector<label>(mesh.face(f), mesh.face(f) + mesh.faceSize(f)), oldMotion, pts);
        };
        // Point zones follow polyTopoChange: surviving points, new labels, sorted.
        auto remapPointZones = [&](const std::vector<label>& pointMap, std::size_t nOld) {
            std::vector<label> oldToNew(nOld, -1);
            for (std::size_t n = 0; n < pointMap.size(); ++n)
                oldToNew[static_cast<std::size_t>(pointMap[n])] = static_cast<label>(n);
            for (io::Zone& z : extras.pointZones) {
                std::vector<label> nl;
                for (label p : z.labels)
                    if (oldToNew[static_cast<std::size_t>(p)] >= 0) nl.push_back(oldToNew[static_cast<std::size_t>(p)]);
                std::stable_sort(nl.begin(), nl.end());
                z.labels = std::move(nl);
            }
        };
        auto slideAction = [&](const Action& a, const std::string& cutZone) {
            const bool integ = a.match == "integral";
            std::cout << "\n========================================\n";
            if (integ)
                std::cout << "Coupling INTEGRALLY matching of patches " << a.master << " / " << a.slave << "\n\n"
                          << "Resulting (internal) faces in faceZone " << cutZone << "\n\n"
                          << "The overall area covered by both patches should be identical!\n"
                          << "If this is not the case use partial\n\n";
            else
                std::cout << "Coupling PARTIALLY overlapping patches " << a.master << " / " << a.slave << "\n"
                          << "Resulting internal faces in faceZone " << cutZone << "\n"
                          << "Uncovered faces remain in their patch\n\n";
            const std::string merge = a.master + a.slave;
            const label mp = findPatch(a.master), sp = findPatch(a.slave);
            const Patch P = mesh.patches[static_cast<std::size_t>(mp)];
            const Patch S = mesh.patches[static_cast<std::size_t>(sp)];
            std::vector<label> zoneOf;
            std::vector<bool> zflip;
            zoneArrays(zoneOf, zflip);
            for (label i = 0; i < P.size; ++i)
                if (zoneOf[static_cast<std::size_t>(P.start + i)] >= 0)
                    io::refuse(kTool, "master faces in a face zone");
            for (label i = 0; i < S.size; ++i)
                if (zoneOf[static_cast<std::size_t>(S.start + i)] >= 0) io::refuse(kTool, "slave faces in a face zone");
            auto newZone = [&](auto& zones, const std::string& name, const char* type, const char* what) {
                for (std::size_t z = 0; z < zones.size(); ++z)
                    if (zones[z].name == name) io::refuse(kTool, std::string("an existing ") + what + " " + name);
                const label zi = static_cast<label>(zones.size());
                zones.push_back({name, type, {}, {}});
                std::cout << what << " " << name << " (new at index " << zi << ")\n";
                return zi;
            };
            const label cpz = newZone(extras.pointZones, merge + "CutPointZone", "pointZone", "pointZone");
            const label mz = newZone(extras.faceZones, merge + masterZoneSuffix, "faceZone", "faceZone");
            const label sz = newZone(extras.faceZones, merge + slaveZoneSuffix, "faceZone", "faceZone");
            const label cz = newZone(extras.faceZones, cutZone, "faceZone", "faceZone");
            for (label i = 0; i < P.size; ++i) zoneOf[static_cast<std::size_t>(P.start + i)] = mz;
            for (label i = 0; i < S.size; ++i) zoneOf[static_cast<std::size_t>(S.start + i)] = sz;
            std::cout << "Sliding interface parameters:\n"
                      << "pointMergeTol            : " << slideTol.pointMergeTol << "\n"
                      << "edgeMergeTol             : " << slideTol.edgeMergeTol << "\n"
                      << "nFacesPerSlaveEdge       : " << slideTol.nFacesPerSlaveEdge << "\n"
                      << "edgeFaceEscapeLimit      : " << slideTol.edgeFaceEscapeLimit << "\n"
                      << "integralAdjTol           : " << slideTol.integralAdjTol << "\n"
                      << "edgeMasterCatchFraction  : " << slideTol.edgeMasterCatchFraction << "\n"
                      << "edgeCoPlanarTol          : " << slideTol.edgeCoPlanarTol << "\n"
                      << "edgeEndCutoffTol         : " << slideTol.edgeEndCutoffTol << "\n";
            SlidingCouple c;
            c.mesh = &mesh;
            c.points = &pts;
            for (label i = 0; i < P.size; ++i) c.masterFaces.push_back(P.start + i);
            for (label i = 0; i < S.size; ++i) c.slaveFaces.push_back(S.start + i);
            c.masterPatch = mp;
            c.slavePatch = sp;
            c.masterZone = mz;
            c.slaveZone = sz;
            c.cutFaceZone = cz;
            c.integral = integ;
            c.binary = wo.binary;
            c.tol = slideTol;
            c.name = "couple" + std::to_string(actioni);
            c.masterZoneName = merge + masterZoneSuffix;
            c.slaveZoneName = merge + slaveZoneSuffix;
            c.cutPointZoneName = merge + "CutPointZone";
            c.cutFaceZoneName = cutZone;
            c.masterPatchName = a.master;
            c.slavePatchName = a.slave;
            c.faceZone = zoneOf;
            c.faceZoneFlip = zflip;
            coupleSlidingInterface(c, kTool);
            PolyMesh base;
            base.nCells = mesh.nCells;
            for (const PPoint& p : pts) base.points.push_back(Vec3{p[0], p[1], p[2]});
            for (const PPoint& p : c.addedPoints) base.points.push_back(Vec3{p[0], p[1], p[2]});
            base.patches = mesh.patches;
            const std::size_t nOldPoints = pts.size();
            TopoResult r =
                changeMesh(base, c.faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), c.pointRemoved);
            lastFaceMap = r.faceMap;
            lastOldPatches = mesh.patches;
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
                std::vector<std::pair<label, bool> > m;
                for (std::size_t f = 0; f < c.faces.size(); ++f)
                    if (c.faceZone[f] == static_cast<label>(z) && r.reverseFaceMap[f] >= 0)
                        m.emplace_back(r.reverseFaceMap[f], c.faceZoneFlip[f]);
                std::sort(m.begin(), m.end());
                io::Zone& zn = extras.faceZones[z];
                zn.labels.clear();
                zn.flipMap.clear();
                for (const auto& [f, fl] : m) {
                    zn.labels.push_back(f);
                    zn.flipMap.push_back(fl);
                }
            }
            for (std::size_t i = 0; i < c.addedPoints.size(); ++i)
                extras.pointZones[static_cast<std::size_t>(cpz)].labels.push_back(static_cast<label>(nOldPoints + i));
            remapPointZones(r.pointMap, base.points.size());
            const std::vector<PPoint> oldPts = pts;
            std::vector<PPoint> npts;
            for (label op : r.pointMap) {
                const auto o = static_cast<std::size_t>(op);
                npts.push_back(o < nOldPoints ? pts[o] : c.addedPoints[o - nOldPoints]);
            }
            pts = std::move(npts);
            mesh = std::move(r.mesh);
            std::vector<PPoint> inflated(pts.size());
            std::vector<label> pmap(pts.size());
            for (std::size_t i = 0; i < r.pointMap.size(); ++i) {
                auto o = static_cast<std::size_t>(r.pointMap[i]);
                if (o >= nOldPoints) o = static_cast<std::size_t>(c.addedMasterPoints[o - nOldPoints]);
                pmap[i] = static_cast<label>(o);
                inflated[i] = oldPts[o];
            }
            movePoints(pmap, inflated);
            modifierText = c.modifierDict;
        };
        for (const Action& a : actions) {
            const std::string cutZone = a.master + a.slave + "CutFaceZone";
            if (!overwrite && (intermediate || actioni + 1 == actions.size())) ++timeIndex;
            if (a.match != "perfect") {
                slideAction(a, cutZone);
            } else {
                std::cout << "\n========================================\n"
                          << "Coupling PERFECTLY aligned patches " << a.master << " / " << a.slave << "\n\n"
                          << "Resulting (internal) faces in faceZone " << cutZone << "\n\n"
                          << "The patch vertices and face centres must align within a tolerance relative to the "
                             "minimum edge length on the patch\n\n";
                const label mp = findPatch(a.master), sp = findPatch(a.slave);
                const Patch P = mesh.patches[static_cast<std::size_t>(mp)];
                const Patch S = mesh.patches[static_cast<std::size_t>(sp)];
                // Zones as polyTopoChange sees the other faces (the master faces,
                // also in the new cut zone, are re-zoned below).
                std::vector<label> zoneOf;
                std::vector<bool> zflip;
                zoneArrays(zoneOf, zflip);
                // The cut zone: master faces, no flips.
                label zi = -1;
                for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
                    if (extras.faceZones[z].name == cutZone) zi = static_cast<label>(z);
                if (zi < 0) {
                    zi = static_cast<label>(extras.faceZones.size());
                    extras.faceZones.push_back({cutZone, "faceZone", {}, {}});
                    std::cout << "faceZone " << cutZone << " (new at index " << zi << ")\n";
                } else {
                    std::cout << "faceZone " << cutZone << " (existing at index " << zi << ")\n";
                    io::refuse(kTool, "an existing face zone " + cutZone);
                }
                std::vector<bool> mfFlips(static_cast<std::size_t>(P.size), false);
                auto faceVec = [&](label f) {
                    return std::vector<label>(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                };
                std::vector<std::vector<label> > f0, f1;
                for (label i = 0; i < P.size; ++i) f0.push_back(faceVec(P.start + i));
                for (label i = 0; i < S.size; ++i) f1.push_back(faceVec(S.start + i));
                const PrimitivePatch pp0(f0), pp1(f1);
                double minLen = 1e15;
                for (const auto& e : pp0.edges)
                    minLen = std::min(
                        minLen, std::sqrt(dist2(
                                    pts[static_cast<std::size_t>(pp0.meshPoints[static_cast<std::size_t>(e[0])])],
                                    pts[static_cast<std::size_t>(pp0.meshPoints[static_cast<std::size_t>(e[1])])])));
                const double typDim = 1e-3 * minLen;
                std::vector<PPoint> lp0, lp1;
                for (label p : pp0.meshPoints) lp0.push_back(pts[static_cast<std::size_t>(p)]);
                for (label p : pp1.meshPoints) lp1.push_back(pts[static_cast<std::size_t>(p)]);
                const std::vector<label> from1To0 = matchPoints(lp1, lp0, typDim, "Points");
                std::vector<label> renumber(pts.size());
                for (std::size_t i = 0; i < pts.size(); ++i) renumber[i] = static_cast<label>(i);
                for (std::size_t i = 0; i < lp1.size(); ++i)
                    renumber[static_cast<std::size_t>(pp1.meshPoints[i])] =
                        pp0.meshPoints[static_cast<std::size_t>(from1To0[i])];
                std::vector<PPoint> c0, c1;
                for (const auto& f : f0) c0.push_back(faceCentre(f, pts));
                for (const auto& f : f1) c1.push_back(faceCentre(f, pts));
                const std::vector<label> from0To1 = matchPoints(c0, c1, typDim, "Face centres");

                std::vector<TopoFace> tf(static_cast<std::size_t>(mesh.nFaces()));
                std::vector<label> patchOf(static_cast<std::size_t>(mesh.nFaces()), -1);
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    for (label i = 0; i < mesh.patches[p].size; ++i)
                        patchOf[static_cast<std::size_t>(mesh.patches[p].start + i)] = static_cast<label>(p);
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    TopoFace& t = tf[static_cast<std::size_t>(f)];
                    t.v = faceVec(f);
                    t.own = mesh.owner[static_cast<std::size_t>(f)];
                    t.nei = f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
                    t.patch = patchOf[static_cast<std::size_t>(f)];
                    t.master = f;
                }
                std::vector<char> pointRemoved(pts.size(), 0);
                for (label p : pp1.meshPoints)
                    if (renumber[static_cast<std::size_t>(p)] != p) pointRemoved[static_cast<std::size_t>(p)] = 1;
                // Faces on moved slave points (not the slave faces).
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    if (f >= S.start && f < S.start + S.size) continue;
                    bool onSlave = false;
                    for (label v : tf[static_cast<std::size_t>(f)].v)
                        if (pointRemoved[static_cast<std::size_t>(v)]) onSlave = true;
                    if (!onSlave) continue;
                    if (f >= P.start && f < P.start + P.size)
                        io::refuse(kTool, "master face " + std::to_string(f) +
                                              " uses points of both the master and the slave patch");
                    for (label& v : tf[static_cast<std::size_t>(f)].v) v = renumber[static_cast<std::size_t>(v)];
                }
                for (label i = 0; i < S.size; ++i) {
                    tf[static_cast<std::size_t>(S.start + i)].removed = true;
                    zoneOf[static_cast<std::size_t>(S.start + i)] = -1;
                }
                for (label i = 0; i < P.size; ++i) {
                    const label f = P.start + i;
                    TopoFace& t = tf[static_cast<std::size_t>(f)];
                    for (label& v : t.v) v = renumber[static_cast<std::size_t>(v)];
                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                    const label nbr =
                        mesh.owner[static_cast<std::size_t>(S.start + from0To1[static_cast<std::size_t>(i)])];
                    const bool mfFlip = mfFlips[static_cast<std::size_t>(i)];
                    t.patch = -1;
                    zoneOf[static_cast<std::size_t>(f)] = zi;
                    if (own < nbr) {
                        t.own = own;
                        t.nei = nbr;
                        zflip[static_cast<std::size_t>(f)] = mfFlip;
                    } else {
                        std::reverse(t.v.begin() + 1, t.v.end());
                        t.own = nbr;
                        t.nei = own;
                        zflip[static_cast<std::size_t>(f)] = !mfFlip;
                    }
                }
                PolyMesh base;
                base.nCells = mesh.nCells;
                for (const PPoint& p : pts) base.points.push_back(Vec3{p[0], p[1], p[2]});
                base.patches = mesh.patches;
                TopoResult r =
                    changeMesh(base, tf, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), pointRemoved);
                for (auto& zn : extras.faceZones) {
                    const std::size_t z = static_cast<std::size_t>(&zn - extras.faceZones.data());
                    zn.labels.clear();
                    zn.flipMap.clear();
                    for (label nf = 0; nf < r.mesh.nFaces(); ++nf) {
                        const auto of = static_cast<std::size_t>(r.faceMap[static_cast<std::size_t>(nf)]);
                        if (zoneOf[of] == static_cast<label>(z)) {
                            zn.labels.push_back(nf);
                            zn.flipMap.push_back(zflip[of]);
                        }
                    }
                }
                remapPointZones(r.pointMap, pts.size());
                std::vector<PPoint> npts;
                for (std::size_t i = 0; i < pts.size(); ++i)
                    if (!pointRemoved[i]) npts.push_back(pts[i]);
                pts = std::move(npts);
                mesh = std::move(r.mesh);
                movePoints(r.pointMap, pts);
                modifierText = "couple" + std::to_string(actioni) + "\n{\n    type            perfectInterface;\n" +
                               "    active          true;\n    faceZoneName    " + cutZone + ";\n" +
                               "    masterPatchName " + a.master + ";\n    slavePatchName  " + a.slave + ";\n}\n";
            }
            const label mp = findPatch(a.master), sp = findPatch(a.slave);
            // Patches keeping faces (partial): the patch fields map their
            // values from the (master) face each new face comes from.
            for (auto& [name, f] : fields)
                for (label p : {mp, sp}) {
                    const Patch& np = mesh.patches[static_cast<std::size_t>(p)];
                    if (np.size == 0) continue;
                    const Patch& op = lastOldPatches[static_cast<std::size_t>(p)];
                    io::PatchFieldData& pd = f.patches[static_cast<std::size_t>(p)];
                    if (pd.valueInPlace) {
                        const io::Entry* e = pd.dict.findEntry("value", false, false);
                        if (e && !e->isDict() && !e->stream().empty() && e->stream()[0].isWord("nonuniform"))
                            io::refuse(kTool, name + ": patch " + pd.name + ": nonuniform entry value");
                    }
                    // Per-face entries other than value (mixed refValue,
                    // valueFraction, ...) map like the value (autoMap).
                    const std::string& fieldName = name;
                    auto mapList = [&](const std::vector<double>& src, std::size_t nc) {
                        std::vector<double> v;
                        for (label i = 0; i < np.size; ++i) {
                            const label of = lastFaceMap[static_cast<std::size_t>(np.start + i)] - op.start;
                            if (of < 0 || of >= op.size)
                                io::refuse(kTool, fieldName + ": patch " + pd.name + ": unmapped face");
                            for (std::size_t k = 0; k < nc; ++k)
                                v.push_back(src[static_cast<std::size_t>(of) * nc + k]);
                        }
                        return v;
                    };
                    for (const ListEntry& le : listEntries(pd.dict, kTool)) {
                        const std::vector<double> src =
                            io::readPatchEntry(pd.dict, le.key, le.nc, static_cast<std::size_t>(op.size));
                        pd.dict.setText(
                            le.key, dictFieldText(mapList(src, static_cast<std::size_t>(le.nc)), le.nc, le.type, wo));
                    }
                    if (!pd.hasValue || pd.valueUniform) continue;
                    pd.value = mapList(pd.value, static_cast<std::size_t>(f.nComponents));
                }
            // The emptied patches: their per-face field entries go.
            for (auto& [name, f] : fields)
                for (label p : {mp, sp}) {
                    if (mesh.patches[static_cast<std::size_t>(p)].size != 0) continue;
                    io::PatchFieldData& pd = f.patches[static_cast<std::size_t>(p)];
                    const io::Dictionary src = pd.dict;
                    for (const io::Entry* e : src.entries()) {
                        if (e->isDict()) continue;
                        const io::TokenList& t = e->stream();
                        if (t.empty() || !(t[0].isWord("nonuniform") || t[0].isWord("uniform"))) continue;
                        if (e->keyword() != "value") {
                            // Real (finiteVolume) types write every field
                            // entry as an empty list; generic ones keep
                            // uniform entries (not ported).
                            if (!finiteVolumeTypes().count(pd.type))
                                io::refuse(kTool, name + ": patch " + pd.name + ": entry " + e->keyword());
                            pd.dict.setText(e->keyword(), wo.binary ? "nonuniform 0" : "nonuniform 0()");
                            continue;
                        }
                        pd.dict.setText("value", wo.binary ? "nonuniform 0" : "nonuniform 0()");
                        pd.value.clear();
                        pd.valueUniform = false;
                        if (wo.binary) pd.valueInPlace = true;
                    }
                }
            ++actioni;
            if (intermediate && actioni != actions.size()) io::refuse(kTool, "-intermediate with more than one action");
        }

        // ---- write -----------------------------------------------------------
        const std::string timeName = overwrite ? start.name : io::timeName(start.value + control.deltaT, control);
        const std::string meshInst = overwrite ? inst : timeName;
        std::cout << "\nWriting polyMesh to time " << timeName << "\n";
        const fs::path outDir = root / meshInst / "polyMesh";
        const std::string location = meshInst + "/polyMesh";
        fs::create_directories(outDir);
        io::writePolyMesh(mesh, outDir.string(), wo, &extras, location);
        if (extras.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (extras.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        {
            std::string s = io::fileHeader("polyTopoChanger", location, "meshModifiers", wo);
            s += "1\n(\n" + modifierText + (esi2412 ? ")" : ")\n\n") + io::fileFooter();
            io::writeFileContents((outDir / "meshModifiers").string(), s, false);
        }
        const fs::path fdir = root / timeName;
        fs::create_directories(fdir);
        for (const auto& [name, fld] : fields) io::writeField((fdir / name).string(), fld, timeName, wo);
        // meshPhi: swept volumes / deltaT of the last motion.
        {
            const double rDeltaT = 1.0 / control.deltaT;
            auto valueText = [&](label start, label n) {
                std::vector<double> v;
                for (label i = 0; i < n; ++i) v.push_back(sweptVols[static_cast<std::size_t>(start + i)] * rDeltaT);
                bool same = n > 0;
                for (double x : v) same = same && x == v[0];
                if (same) {
                    std::ostringstream os;
                    os.precision(wo.precision);
                    os << "uniform " << v[0] << ";\n";
                    return os.str();
                }
                if (n == 0 && esi2412) return std::string("nonuniform List<scalar> 0();\n");
                if (n == 0) return std::string(wo.binary ? "nonuniform 0;\n" : "nonuniform 0();\n");
                // (v2412 writes a short ASCII list on the entry's line)
                if (esi2412 && !wo.binary && n <= 10) {
                    std::string r = "nonuniform List<scalar> ";
                    io::appendScalarList(r, v.data(), v.size(), 1, wo);
                    while (!r.empty() && r.back() == '\n') r.pop_back();
                    return r + ";\n";
                }
                std::string r = "nonuniform List<scalar> \n";
                io::appendScalarList(r, v.data(), v.size(), 1, wo);
                if (wo.binary) {
                    while (!r.empty() && r.back() == '\n') r.pop_back();
                } else if (r.back() != '\n') {
                    r += '\n';
                }
                return r + ";\n";
            };
            // (v2412: the arch line always, one blank line after the
            // dimensions, none before the footer)
            std::string s = esi2412 ? io::fileHeader("surfaceScalarField", timeName, "meshPhi", wo)
                                    : foamFileHeader("surfaceScalarField", timeName, "meshPhi", wo);
            s += esi2412 ? "dimensions      [0 3 -1 0 0 0 0];\n\ninternalField   "
                         : "dimensions      [0 3 -1 0 0 0 0];\n\n\ninternalField   ";
            const std::string internal = valueText(0, mesh.nInternalFaces());
            s += internal;
            s += "\nboundaryField\n{\n";
            for (const Patch& p : mesh.patches) {
                const bool empty = p.type == "empty";
                s += "    " + p.name + "\n    {\n        type            " + (empty ? "empty" : "calculated") +
                     ";\n        value           ";
                if (empty)
                    s += wo.binary ? "nonuniform 0;\n" : "nonuniform 0();\n";
                else
                    s += valueText(p.start, p.size);
                s += "    }\n";
            }
            s += (esi2412 ? "}\n" : "}\n\n\n") + io::fileFooter();
            io::writeFileContents((fdir / "meshPhi").string(), s, false);
        }
        // runTime.write(): <time>/uniform/time when the advanced time is a
        // write time.
        if (!overwrite) {
            long long startIndex = 0;
            const fs::path ut = root / start.name / "uniform" / "time";
            if (fs::exists(ut)) {
                const io::Dictionary td = io::readDictionary(ut.string());
                if (td.found("index")) startIndex = td.get<label>("index");
            }
            const long long index = startIndex + 1;
            bool writeTime = control.stopAt == "writeNow";
            if (control.writeControl == "timeStep") {
                writeTime = writeTime || index % static_cast<long long>(control.writeInterval) == 0;
            } else if (control.writeControl == "runTime" || control.writeControl == "adjustableRunTime") {
                const double value = start.value + control.deltaT;
                writeTime = writeTime || static_cast<label>(((value - start.value) + 0.5 * control.deltaT) /
                                                            control.writeInterval) > 0;
            } else {
                io::refuse(kTool, "writeControl " + control.writeControl);
            }
            if (writeTime) {
                io::WriteOptions ascii = wo;
                ascii.binary = false;
                ascii.compress = false;
                std::ostringstream v, dt;
                v.precision(15);
                v << start.value + control.deltaT;
                dt.precision(wo.precision);
                dt << control.deltaT;
                std::string t = io::fileHeader("dictionary", timeName + "/uniform", "time", ascii);
                t += "value           " + v.str() + ";\n\nname            \"" + timeName + "\";\n\nindex           " +
                     std::to_string(index) + ";\n\ndeltaT          " + dt.str() + ";\n\ndeltaT0         " + dt.str() +
                     (esi2412 ? ";\n" : ";\n\n\n") + io::fileFooter();
                fs::create_directories(fdir / "uniform");
                io::writeFileContents((fdir / "uniform" / "time").string(), t, false);
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela stitchMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
