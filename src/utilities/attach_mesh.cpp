// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela attachMesh`: OpenFOAM v1912's attachMesh. Runs the polyMesh's
// meshModifiers (attachPolyTopoChanger::attach) at start + deltaT (or the
// start time with -overwrite). Only attachDetach modifiers on a detached
// interface (splitMesh output) are supported:
//  - removed points: slave face i (reversed) is matched to master patch face
//    i vertex by vertex; a differing slave point maps to the master point
//    (first match wins). The pairing is by patch position, so when the two
//    patches are not in the same face order the mapping is garbage and
//    OpenFOAM aborts ("Created illegal face ... when filtering removed
//    points"); VelaCFD stops the same way.
//  - master faces become internal again (owner = lower cell; a reversed face
//    flips its zone flip), with the zone flip taken from the zone's flipMap
//    at the PATCH position; slave faces are removed; the other faces on
//    slave points are renumbered.
//  - empty patches are removed, checkMesh(false) reports identical
//    duplicate faces, and the mesh goes to the new time (meshModifiers is
//    not rewritten). Without a triggered modifier the mesh (empty patches
//    removed) is rewritten in its own instance.

#include "vela/utilities/attach_mesh.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "face_face_check.hpp"
#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runAttachMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela attachMesh):\nunsupported [attachMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "attachMesh";

struct Modifier {
    std::string name, type, zone, master, slave;
    std::vector<double> triggerTimes;
    bool manualTrigger = false, active = true;
};

// The entries of a polyTopoChanger file: N ( name { ... } ... ).
std::vector<Modifier> readModifiers(const std::string& path) {
    const std::string text = io::readFileContents(path);
    const std::size_t h = text.find("FoamFile");
    std::size_t pos = 0;
    if (h != std::string::npos) {
        const std::size_t open = text.find('{', h), close = text.find('}', h);
        if (open == std::string::npos || close == std::string::npos) throw std::runtime_error(path + ": bad header");
        const std::string header = text.substr(open, close - open);
        if (header.find("binary") != std::string::npos)
            throw std::runtime_error("Reading \"" + path +
                                     "\": Imbalanced brackets (v1912 cannot read the binary triggerTimes "
                                     "that it wrote)");
        pos = close + 1;
    }
    auto skipSpace = [&] {
        for (;;) {
            while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos]))) ++pos;
            if (text.compare(pos, 2, "//") == 0) {
                while (pos < text.size() && text[pos] != '\n') ++pos;
            } else if (text.compare(pos, 2, "/*") == 0) {
                const std::size_t e = text.find("*/", pos + 2);
                pos = e == std::string::npos ? text.size() : e + 2;
            } else {
                return;
            }
        }
    };
    auto word = [&] {
        skipSpace();
        const std::size_t s = pos;
        while (pos < text.size() && !std::isspace(static_cast<unsigned char>(text[pos])) && text[pos] != '(' &&
               text[pos] != '{' && text[pos] != ')')
            ++pos;
        return text.substr(s, pos - s);
    };
    std::vector<Modifier> out;
    const std::string n = word();
    skipSpace();
    if (n.empty() || pos >= text.size() || text[pos] != '(') throw std::runtime_error(path + ": expected a list");
    ++pos;
    for (;;) {
        skipSpace();
        if (pos >= text.size()) throw std::runtime_error(path + ": unterminated list");
        if (text[pos] == ')') break;
        Modifier m;
        m.name = word();
        skipSpace();
        if (pos >= text.size() || text[pos] != '{') throw std::runtime_error(path + ": expected a dictionary");
        const std::size_t s = pos + 1;
        int depth = 0;
        for (; pos < text.size(); ++pos) {
            if (text[pos] == '{') ++depth;
            if (text[pos] == '}' && --depth == 0) break;
        }
        if (pos >= text.size()) throw std::runtime_error(path + ": unterminated dictionary");
        const io::Dictionary d = io::parseDictionary(text.substr(s, pos - s), path);
        ++pos;
        m.type = d.get<std::string>("type");
        if (m.type != "attachDetach") io::refuse(kTool, "mesh modifier type " + m.type);
        m.zone = d.get<std::string>("faceZoneName");
        m.master = d.get<std::string>("masterPatchName");
        m.slave = d.get<std::string>("slavePatchName");
        m.triggerTimes = d.get<std::vector<double> >("triggerTimes");
        m.manualTrigger = d.get<bool>("manualTrigger");
        m.active = d.getOrDefault<bool>("active", true);
        out.push_back(m);
    }
    if (std::to_string(out.size()) != n) throw std::runtime_error(path + ": list size mismatch");
    return out;
}

std::string faceText(const std::vector<label>& f) {
    std::string s = std::to_string(f.size()) + "(";
    for (std::size_t i = 0; i < f.size(); ++i) s += (i ? " " : "") + std::to_string(f[i]);
    return s + ")";
}

}  // namespace

int runAttachMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela attachMesh [-case <dir>] [-overwrite]\n"
                             "Attach a topologically detached mesh using the polyMesh's meshModifiers, as\n"
                             "OpenFOAM's attachMesh does.\n";
                return 0;
            } else {
                if (!s.empty() && s[0] == '-') io::refuse(kTool, "option " + s);
                throw std::runtime_error("Wrong number of arguments, expected 0 found 1");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const StartTime s0 = startTimeOf(control, caseDir);
        const io::TimeDir start{s0.value, s0.name};
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << start.name << "\n\n";

        // findInstance: the latest time <= start that holds polyMesh/faces.
        std::string inst = "constant";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces")) inst = t.name;
        const std::string pmDir = (root / inst / "polyMesh").string();
        if (!fs::exists(fs::path(pmDir) / "points")) io::refuse(kTool, "points in another instance than the faces");
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, p.type + " patch " + p.name);
        if (!extras.pointZones.empty()) io::refuse(kTool, "point zones");

        const double newTime = overwrite ? start.value : start.value + control.deltaT;
        const std::string newName = overwrite ? start.name : io::timeName(newTime, control);
        std::cout << "Time = " << newName << "\nAttaching sliding interface\n";

        std::vector<Modifier> mods;
        if (fs::exists(fs::path(pmDir) / "meshModifiers"))
            mods = readModifiers((fs::path(pmDir) / "meshModifiers").string());
        if (mods.size() > 1) io::refuse(kTool, "more than one mesh modifier");

        auto findPatch = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == n) return static_cast<label>(p);
            return -1;
        };

        // The faces as polyTopoChange holds them, and their zone (-1: none).
        std::vector<TopoFace> tf(static_cast<std::size_t>(mesh.nFaces()));
        std::vector<label> faceZoneOf(static_cast<std::size_t>(mesh.nFaces()), -1);
        std::vector<bool> faceFlip(static_cast<std::size_t>(mesh.nFaces()), false);
        for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
            const io::Zone& zn = extras.faceZones[z];
            for (std::size_t i = 0; i < zn.labels.size(); ++i) {
                const auto f = static_cast<std::size_t>(zn.labels[i]);
                if (faceZoneOf[f] >= 0) io::refuse(kTool, "a face in two face zones");
                faceZoneOf[f] = static_cast<label>(z);
                faceFlip[f] = i < zn.flipMap.size() && zn.flipMap[i];
            }
        }
        for (label f = 0; f < mesh.nFaces(); ++f) {
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            t.v.assign(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            t.own = mesh.owner[static_cast<std::size_t>(f)];
            t.nei = f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
            t.master = f;
        }
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label f = mesh.patches[p].start; f < mesh.patches[p].start + mesh.patches[p].size; ++f)
                tf[static_cast<std::size_t>(f)].patch = static_cast<label>(p);
        std::vector<char> pointRemoved(pts.size(), 0);

        bool changed = false;
        for (const Modifier& m : mods) {
            if (!m.active || m.manualTrigger) continue;
            if (m.triggerTimes.empty() || !(newTime >= m.triggerTimes[0])) continue;
            changed = true;
            const label mp = findPatch(m.master), sp = findPatch(m.slave);
            label zi = -1;
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
                if (extras.faceZones[z].name == m.zone) zi = static_cast<label>(z);
            if (mp < 0 || sp < 0 || zi < 0)
                throw std::runtime_error(
                    "Not all zones and patches needed in the definition have been found.  "
                    "Please check your mesh definition.");
            const Patch& P = mesh.patches[static_cast<std::size_t>(mp)];
            const Patch& S = mesh.patches[static_cast<std::size_t>(sp)];
            const io::Zone& Z = extras.faceZones[static_cast<std::size_t>(zi)];
            if (P.size == 0 && S.size == 0) io::refuse(kTool, "an attached interface (attachMesh would detach it)");
            if (P.size != S.size || P.size != static_cast<label>(Z.labels.size()))
                throw std::runtime_error(
                    "Problem with sizes in mesh modifier. The face zone, master and slave "
                    "patch should have the same size for object " +
                    m.name + ".");

            // pointMatchMap: slave face i reversed against master face i.
            std::map<label, label> removedMap;
            for (label i = 0; i < P.size; ++i) {
                const label* mf = mesh.face(P.start + i);
                const label* sf = mesh.face(S.start + i);
                const label n = mesh.faceSize(P.start + i);
                if (mesh.faceSize(S.start + i) != n)
                    io::refuse(kTool, "master and slave faces of different sizes at the same patch position");
                for (label j = 0; j < n; ++j) {
                    const label s = j == 0 ? sf[0] : sf[n - j];
                    if (mf[j] != s) removedMap.emplace(s, mf[j]);
                }
            }
            for (const auto& [s, mPt] : removedMap) pointRemoved[static_cast<std::size_t>(s)] = 1;
            std::set<label> slavePoints;
            for (label f = S.start; f < S.start + S.size; ++f) {
                tf[static_cast<std::size_t>(f)].removed = true;
                slavePoints.insert(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            }
            std::vector<bool> modified(static_cast<std::size_t>(mesh.nFaces()), false);
            for (label i = 0; i < P.size; ++i) {
                const label f = P.start + i;
                const label mc = mesh.owner[static_cast<std::size_t>(f)];
                const label sc = mesh.owner[static_cast<std::size_t>(S.start + i)];
                const bool mfFlip =
                    static_cast<std::size_t>(i) < Z.flipMap.size() && Z.flipMap[static_cast<std::size_t>(i)];
                TopoFace& t = tf[static_cast<std::size_t>(f)];
                t.patch = -1;
                if (mc < sc) {
                    t.own = mc;
                    t.nei = sc;
                    faceFlip[static_cast<std::size_t>(f)] = mfFlip;
                } else {
                    std::reverse(t.v.begin() + 1, t.v.end());
                    t.own = sc;
                    t.nei = mc;
                    faceFlip[static_cast<std::size_t>(f)] = !mfFlip;
                }
                faceZoneOf[static_cast<std::size_t>(f)] = zi;
                modified[static_cast<std::size_t>(f)] = true;
            }
            // Slave faces lose their zone (removed faces).
            for (label f = 0; f < mesh.nFaces(); ++f) {
                TopoFace& t = tf[static_cast<std::size_t>(f)];
                if (t.removed || modified[static_cast<std::size_t>(f)]) continue;
                bool onSlave = false;
                for (label v : t.v)
                    if (slavePoints.count(v)) onSlave = true;
                if (!onSlave) continue;
                for (label& v : t.v) {
                    const auto it = removedMap.find(v);
                    if (it != removedMap.end()) v = it->second;
                }
            }
        }

        // polyTopoChange::compact: removed points are filtered out of the
        // faces; a face left with fewer than three points is fatal.
        std::vector<label> newPoint(pts.size(), -1);
        {
            label k = 0;
            for (std::size_t p = 0; p < pts.size(); ++p)
                if (!pointRemoved[p]) newPoint[p] = k++;
        }
        for (std::size_t f = 0; f < tf.size(); ++f) {
            TopoFace& t = tf[f];
            std::vector<label> kept, shown;
            for (label v : t.v)
                if (!pointRemoved[static_cast<std::size_t>(v)]) {
                    kept.push_back(v);
                    shown.push_back(newPoint[static_cast<std::size_t>(v)]);
                }
            if (!t.removed && kept.size() < 3)
                throw std::runtime_error("Created illegal face " + faceText(shown) +
                                         " at position:" + std::to_string(f) + " when filtering removed points");
            t.v = kept;
        }

        PolyMesh base;
        base.nCells = mesh.nCells;
        for (const PPoint& p : pts) base.points.push_back(Vec3{p[0], p[1], p[2]});
        base.patches = mesh.patches;
        TopoResult r = changeMesh(base, tf, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), pointRemoved);

        // removeEmptyPatches.
        io::MeshExtras ox;
        std::vector<Patch> keptPatches;
        for (std::size_t p = 0; p < r.mesh.patches.size(); ++p)
            if (r.mesh.patches[p].size > 0) {
                keptPatches.push_back(r.mesh.patches[p]);
                ox.patches.push_back(extras.patches[p]);
            }
        r.mesh.patches = keptPatches;
        ox.cellZones = extras.cellZones;
        for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
            io::Zone nz{extras.faceZones[z].name, "faceZone", {}, {}};
            for (label nf = 0; nf < r.mesh.nFaces(); ++nf) {
                const auto of = static_cast<std::size_t>(r.faceMap[static_cast<std::size_t>(nf)]);
                if (faceZoneOf[of] == static_cast<label>(z)) {
                    nz.labels.push_back(nf);
                    nz.flipMap.push_back(faceFlip[of]);
                }
            }
            ox.faceZones.push_back(nz);
        }

        // attachPolyTopoChanger::attach runs checkMesh(false).
        std::cout << checkFaceFacesLog(r.mesh);
        std::cout << "End\n\n";

        // A mesh read from constant is rewritten there; a mesh from a time
        // directory goes to the new time (or over itself with -overwrite),
        // whether or not a modifier fired.
        const std::string outInst = overwrite || inst == "constant" ? inst : newName;
        (void)changed;
        const fs::path outDir = root / outInst / "polyMesh";
        const std::string location = outInst + "/polyMesh";
        fs::create_directories(outDir);
        io::writePolyMesh(r.mesh, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela attachMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
