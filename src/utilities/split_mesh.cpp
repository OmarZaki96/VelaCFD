// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitMesh <faceSet> <master> <slave>`: OpenFOAM v1912's splitMesh.
// The internal faces of the faceSet become boundary faces of the (empty)
// master patch, and a copy of each, on the other side, of the slave patch:
//  - the set's faces in labelHashSet order (identity hash, capacity
//    max(128, 2^k >= 2n), buckets ascending, newest first) form the
//    faceZone membraneFaces; its flips come from regionSide: a walk over the
//    set from the owner side of its first face, across edges that are not
//    fence edges (open edges of the set inside the mesh), around each edge
//    through the cells until it meets another set face;
//  - attachDetach::detachInterface: every point of the zone gets a new
//    point (appended in the zone patch's local point order) except the
//    points of open zone edges whose faces are all internal; each zone face
//    stays as a master face (on its master cell's other side) and gets an
//    added slave face on the new points; the faces of the master cells, and
//    every face of the cells next to them, are moved to the new points;
//  - polyTopoChange orders the faces, zero-sized patches are removed, the
//    zone keeps its faces (no flips) and polyMesh/meshModifiers records the
//    modifier. The mesh goes to start + deltaT, or over the original with
//    -overwrite (whose polyMesh/sets are then removed).
// Existing zones, coupled patches and cases where a zone face would be
// moved again as a face of a neighbour cell are refused.
#include "vela/utilities/split_mesh.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "primitive_patch.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runSplitMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela splitMesh):\nunsupported [splitMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "splitMesh";

// The mesh addressing regionSide needs (primitiveMesh edges, faceEdges in
// face-vertex order, edgeFaces ascending).
struct Topo {
    const PolyMesh& m;
    std::vector<std::array<label, 2> > edges;
    std::vector<std::vector<label> > faceEdges, edgeFaces;
    std::map<std::pair<label, label>, label> edgeOf;

    explicit Topo(const PolyMesh& mesh) : m(mesh) {
        faceEdges.resize(static_cast<std::size_t>(m.nFaces()));
        for (label f = 0; f < m.nFaces(); ++f) {
            const label* v = m.face(f);
            const label n = m.faceSize(f);
            for (label i = 0; i < n; ++i) {
                const label a = v[i], b = v[(i + 1) % n];
                const auto key = std::make_pair(std::min(a, b), std::max(a, b));
                auto [it, added] = edgeOf.emplace(key, static_cast<label>(edges.size()));
                if (added) {
                    edges.push_back({a, b});
                    edgeFaces.emplace_back();
                }
                faceEdges[static_cast<std::size_t>(f)].push_back(it->second);
                edgeFaces[static_cast<std::size_t>(it->second)].push_back(f);
            }
        }
    }
    bool internal(label f) const { return f < m.nInternalFaces(); }
    bool faceOnCell(label c, label f) const {
        return m.owner[static_cast<std::size_t>(f)] == c ||
               (internal(f) && m.neighbour[static_cast<std::size_t>(f)] == c);
    }
    // regionSide::otherFace (meshTools::getEdgeFaces).
    label otherFace(label c, label f, label e) const {
        label f0 = -1, f1 = -1;
        for (label g : edgeFaces[static_cast<std::size_t>(e)]) {
            if (!faceOnCell(c, g)) continue;
            if (f0 == -1) {
                f0 = g;
            } else {
                f1 = g;
                break;
            }
        }
        if (f0 == -1 || f1 == -1)
            throw std::runtime_error("Can not find faces using an edge on cell " + std::to_string(c));
        return f0 == f ? f1 : f0;
    }
    label otherCell(label c, label f) const {
        if (!internal(f)) throw std::runtime_error("Face " + std::to_string(f) + " is not internal");
        const label o = m.owner[static_cast<std::size_t>(f)];
        return o == c ? m.neighbour[static_cast<std::size_t>(f)] : o;
    }
};

// regionSide::visitConnectedFaces (recursive, as OpenFOAM).
void visitConnectedFaces(const Topo& t, const std::set<label>& region, const std::set<label>& fence, label cell,
                         label face, std::set<label>& visited, std::set<label>& sideOwner) {
    if (visited.count(face)) return;
    visited.insert(face);
    if (cell == t.m.owner[static_cast<std::size_t>(face)]) sideOwner.insert(face);
    for (label e : t.faceEdges[static_cast<std::size_t>(face)]) {
        if (fence.count(e)) continue;
        label otherF = t.otherFace(cell, face, e);
        if (!t.internal(otherF)) continue;
        label otherC = cell;
        while (!region.count(otherF)) {
            visited.insert(otherF);
            otherC = t.otherCell(otherC, otherF);
            otherF = t.otherFace(otherC, otherF, e);
        }
        visitConnectedFaces(t, region, fence, otherC, otherF, visited, sideOwner);
    }
}

std::string num(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

}  // namespace

int runSplitMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool overwrite = false;
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela splitMesh [-case <dir>] [-overwrite] <faceSet> <master> <slave>\n"
                             "Make the internal faces of a faceSet external: master and slave patch faces on the\n"
                             "two sides, as OpenFOAM's splitMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 3)
            throw std::runtime_error("Wrong number of arguments, expected 3 found " + std::to_string(args.size()));
        const std::string setName = args[0], masterName = args[1], slaveName = args[2];
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const std::string startName = io::timeName(control.startTime, control);
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / "polyMesh", ec)) io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\nCreate polyMesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const auto* zl : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
            if (!zl->empty()) io::refuse(kTool, "a mesh with zones (OpenFOAM cannot add the membrane zone)");
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, p.type + " patch " + p.name);
        const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);

        // The faceSet, in labelHashSet order.
        const std::vector<label> setLabels = io::readSetLabels((fs::path(pmDir) / "sets" / setName).string());
        std::size_t cap = 128;
        while (cap < 2 * setLabels.size()) cap *= 2;
        std::vector<std::vector<label> > buckets(cap);
        std::set<label> region;
        for (label f : setLabels) {
            if (f < 0) throw std::runtime_error("negative face label in faceSet " + setName);
            if (!region.insert(f).second) continue;
            auto& b = buckets[static_cast<std::size_t>(f) & (cap - 1)];
            b.insert(b.begin(), f);
        }
        std::vector<label> faces;
        for (const auto& b : buckets) faces.insert(faces.end(), b.begin(), b.end());
        std::cout << "Read " << faces.size() << " faces to split\n\n";
        for (label f : faces)
            if (f >= mesh.nInternalFaces())
                throw std::runtime_error("Face " + std::to_string(f) + " in faceSet " + setName +
                                         " is not an internal face.");
        if (faces.empty()) io::refuse(kTool, "an empty faceSet (OpenFOAM reads past its face list)");
        auto findPatch = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == n) return static_cast<label>(p);
            return -1;
        };
        for (const std::string& n : {masterName, slaveName}) {
            const label p = findPatch(n);
            if (p < 0) throw std::runtime_error("Cannot find patch " + n + "\nIt should be present but of zero size");
            if (mesh.patches[static_cast<std::size_t>(p)].size)
                throw std::runtime_error("Patch " + n + " is present but non-zero size");
        }
        const label masterPatch = findPatch(masterName), slavePatch = findPatch(slaveName);
        if (masterPatch == slavePatch) io::refuse(kTool, "the same patch as master and slave");

        const Topo topo(mesh);
        // Fence edges: open edges of the set's patch.
        std::vector<std::vector<label> > setFaces;
        for (label f : faces) setFaces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        std::set<label> fence;
        {
            const PrimitivePatch fp(setFaces);
            for (std::size_t e = 0; e < fp.edges.size(); ++e)
                if (fp.edgeFaces[e].size() == 1) {
                    const label a = fp.meshPoints[static_cast<std::size_t>(fp.edges[e][0])];
                    const label b = fp.meshPoints[static_cast<std::size_t>(fp.edges[e][1])];
                    fence.insert(topo.edgeOf.at({std::min(a, b), std::max(a, b)}));
                }
        }
        std::set<label> visited, sideOwner;
        visitConnectedFaces(topo, region, fence, mesh.owner[static_cast<std::size_t>(faces[0])], faces[0], visited,
                            sideOwner);
        // regionSide::walkAllPointConnectedFaces logs every region point that
        // is not on a fence edge, in faceSet hash order, face vertex order,
        // edge start (lower label) then end. The walk itself only feeds
        // insidePointFaces, which splitMesh never reads.
        {
            std::set<label> seenPoint;
            for (label e : fence) {
                seenPoint.insert(topo.edges[static_cast<std::size_t>(e)][0]);
                seenPoint.insert(topo.edges[static_cast<std::size_t>(e)][1]);
            }
            for (label f : faces) {
                const label* v = mesh.face(f);
                const label n = mesh.faceSize(f);
                for (label i = 0; i < n; ++i) {
                    const label a = v[i], b = v[(i + 1) % n];
                    for (label pt : {std::min(a, b), std::max(a, b)})
                        if (seenPoint.insert(pt).second)
                            std::cout << "Determining visibility from point " << pt << "\n";
                }
            }
        }
        std::vector<bool> zoneFlip(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) zoneFlip[i] = !sideOwner.count(faces[i]);

        std::cout << "Adding point and face zones\n\nConstructed topologyModifier:\n\n";
        const std::string trigger = num(control.startTime, 6);
        const std::string modifier =
            "Splitter\n{\n    type            attachDetach;\n    faceZoneName    membraneFaces;\n"
            "    masterPatchName " +
            masterName + ";\n" + "    slavePatchName  " + slaveName + ";\n" + "    triggerTimes    1(" + trigger +
            ");\n    manualTrigger   false;\n" + "    active          true;\n}\n";
        std::cout << modifier;

        // attachDetach::detachInterface.
        std::vector<std::vector<label> > zonePatchFaces(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) {
            zonePatchFaces[i] = setFaces[i];
            if (zoneFlip[i]) std::reverse(zonePatchFaces[i].begin() + 1, zonePatchFaces[i].end());
        }
        const PrimitivePatch layer(zonePatchFaces);
        const std::vector<label>& mp = layer.meshPoints;
        const label nOldPoints = static_cast<label>(pts.size());
        std::vector<label> addedPoints(mp.size(), -1);
        for (std::size_t e = static_cast<std::size_t>(layer.nInternalEdges); e < layer.edges.size(); ++e) {
            const label a = mp[static_cast<std::size_t>(layer.edges[e][0])];
            const label b = mp[static_cast<std::size_t>(layer.edges[e][1])];
            const label me = topo.edgeOf.at({std::min(a, b), std::max(a, b)});
            bool allInternal = true;
            for (label g : topo.edgeFaces[static_cast<std::size_t>(me)])
                if (!topo.internal(g)) allInternal = false;
            if (allInternal) {
                addedPoints[static_cast<std::size_t>(layer.edges[e][0])] = a;
                addedPoints[static_cast<std::size_t>(layer.edges[e][1])] = b;
            }
        }
        std::vector<PPoint> newPts = pts;
        for (std::size_t i = 0; i < mp.size(); ++i)
            if (addedPoints[i] < 0) {
                addedPoints[i] = static_cast<label>(newPts.size());
                newPts.push_back(pts[static_cast<std::size_t>(mp[i])]);
            }

        // The faces as polyTopoChange holds them.
        auto patchOf = [&](label f) -> label {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (f >= mesh.patches[p].start && f < mesh.patches[p].start + mesh.patches[p].size)
                    return static_cast<label>(p);
            return -1;
        };
        std::vector<TopoFace> tf(static_cast<std::size_t>(mesh.nFaces()));
        for (label f = 0; f < mesh.nFaces(); ++f) {
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            t.v.assign(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            t.own = mesh.owner[static_cast<std::size_t>(f)];
            t.nei = topo.internal(f) ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
            t.patch = topo.internal(f) ? -1 : patchOf(f);
            t.master = f;
        }
        std::vector<label> masterCells(faces.size());
        std::set<label> zoneFaces(faces.begin(), faces.end());
        std::vector<TopoFace> added;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const label f = faces[i];
            const auto& lf = layer.localFaces[i];
            std::vector<label> nf{addedPoints[static_cast<std::size_t>(lf[0])]};  // reverseFace
            for (std::size_t k = lf.size() - 1; k > 0; --k) nf.push_back(addedPoints[static_cast<std::size_t>(lf[k])]);
            const label own = mesh.owner[static_cast<std::size_t>(f)],
                        nei = mesh.neighbour[static_cast<std::size_t>(f)];
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            TopoFace a;
            a.v = nf;
            a.nei = -1;
            a.patch = slavePatch;
            a.master = f;
            if (zoneFlip[i]) {
                std::reverse(t.v.begin() + 1, t.v.end());
                t.own = nei;
                a.own = own;
                masterCells[i] = own;
            } else {
                a.own = nei;
                masterCells[i] = nei;
            }
            t.nei = -1;
            t.patch = masterPatch;
            added.push_back(std::move(a));
        }
        // Faces of the master cells (not in the zone), then all faces of the
        // other cells on their faces.
        std::vector<std::vector<label> > cells(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < mesh.nFaces(); ++f)
            cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < mesh.nInternalFaces(); ++f)
            cells[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        std::set<label> mcSet(masterCells.begin(), masterCells.end());
        std::set<label> masterCellFaces;
        for (label c : masterCells)
            for (label f : cells[static_cast<std::size_t>(c)])
                if (!zoneFaces.count(f)) masterCellFaces.insert(f);
        {
            const std::vector<label> mcf(masterCellFaces.begin(), masterCellFaces.end());
            for (label f : mcf) {
                const label o = mesh.owner[static_cast<std::size_t>(f)];
                if (!mcSet.count(o))
                    masterCellFaces.insert(cells[static_cast<std::size_t>(o)].begin(),
                                           cells[static_cast<std::size_t>(o)].end());
                if (topo.internal(f)) {
                    const label n = mesh.neighbour[static_cast<std::size_t>(f)];
                    if (!mcSet.count(n))
                        masterCellFaces.insert(cells[static_cast<std::size_t>(n)].begin(),
                                               cells[static_cast<std::size_t>(n)].end());
                }
            }
        }
        std::set<label> reattached;
        std::map<label, label> layerMap;
        for (std::size_t i = 0; i < mp.size(); ++i) layerMap[mp[i]] = addedPoints[i];
        for (label f : masterCellFaces) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            bool changed = false;
            std::vector<label> nf(v, v + n);
            for (label& p : nf) {
                const auto it = layerMap.find(p);
                if (it != layerMap.end()) {
                    changed = true;
                    p = it->second;
                }
            }
            if (!changed) continue;
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            if (zoneFaces.count(f)) {
                // A zone face reached through a corner cell: the second
                // polyModifyFace replaces the detach, so the face goes back to
                // an internal face (original owner/neighbour, out of the
                // zone) while its added slave face stays: OpenFOAM's
                // "identical duplicate faces (baffle faces)".
                t.own = mesh.owner[static_cast<std::size_t>(f)];
                t.nei = mesh.neighbour[static_cast<std::size_t>(f)];
                t.patch = -1;
                reattached.insert(f);
            }
            t.v = nf;
        }
        for (TopoFace& a : added) tf.push_back(std::move(a));

        PolyMesh base;
        base.nCells = mesh.nCells;
        for (const PPoint& p : newPts) base.points.push_back(Vec3{p[0], p[1], p[2]});
        base.patches = mesh.patches;
        TopoResult r = changeMesh(base, tf, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0),
                                  std::vector<char>(newPts.size(), 0));
        (void)nOldPoints;
        if (!reattached.empty()) {
            // attachPolyTopoChanger::attach runs checkMesh(false): its
            // checkFaceFaces always reports identical duplicate faces.
            std::map<std::vector<label>, label> byPoints;
            for (label f = 0; f < r.mesh.nFaces(); ++f) {
                std::vector<label> k(r.mesh.face(f), r.mesh.face(f) + r.mesh.faceSize(f));
                std::sort(k.begin(), k.end());
                ++byPoints[k];
            }
            label nBaffle = 0;
            for (const auto& [k, n] : byPoints) nBaffle += n * (n - 1) / 2;
            if (nBaffle) std::cout << "    Number of identical duplicate faces (baffle faces): " << nBaffle << "\n";
        }
        // Zero-sized patches are removed.
        io::MeshExtras ox;
        std::vector<Patch> keptPatches;
        for (std::size_t p = 0; p < r.mesh.patches.size(); ++p)
            if (r.mesh.patches[p].size > 0) {
                keptPatches.push_back(r.mesh.patches[p]);
                ox.patches.push_back(extras.patches[p]);
            }
        r.mesh.patches = keptPatches;
        // The membrane zone: its faces in new numbering, no flips.
        io::Zone z{"membraneFaces", "faceZone", {}, {}};
        for (label f : faces)
            if (!reattached.count(f)) z.labels.push_back(r.reverseFaceMap[static_cast<std::size_t>(f)]);
        std::sort(z.labels.begin(), z.labels.end());
        z.flipMap.assign(z.labels.size(), false);
        ox.faceZones.push_back(z);

        const std::string outTime = overwrite ? startName : io::timeName(control.startTime + control.deltaT, control);
        std::cout << "Writing mesh to " << outTime << "\n\nEnd\n\n";
        const fs::path outDir = overwrite ? fs::path(pmDir) : root / outTime / "polyMesh";
        const std::string location = overwrite ? "constant/polyMesh" : outTime + "/polyMesh";
        io::writePolyMesh(r.mesh, outDir.string(), wo, &ox, location);
        io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        {
            io::WriteOptions mo = wo;
            // polyTopoChanger::update sets instance() = the current time
            // name, so with -overwrite the file goes to <start>/polyMesh.
            const fs::path modDir = root / outTime / "polyMesh";
            fs::create_directories(modDir);
            std::string text = io::fileHeader("polyTopoChanger", outTime + "/polyMesh", "meshModifiers", mo);
            // The file's triggerTimes scalarField follows the write format:
            // binary = "\n1\n(<8 raw bytes>)", ascii at writePrecision.
            std::string trig;
            if (wo.binary) {
                const double t = control.startTime;
                trig = "\n1\n(" + std::string(reinterpret_cast<const char*>(&t), sizeof t) + ")";
            } else {
                trig = "1(" + num(control.startTime, wo.precision > 0 ? wo.precision : 6) + ")";
            }
            std::string fileMod = modifier;
            const std::string key = "    triggerTimes    1(" + trigger + ")";
            fileMod.replace(fileMod.find(key), key.size(), "    triggerTimes    " + trig);
            text += "1\n(\n" + fileMod + ")\n\n" + io::fileFooter();
            io::writeFileContents((modDir / "meshModifiers").string(), text, false);
        }
        fs::remove_all(outDir / "sets", ec);  // topoSet::removeFiles
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela splitMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
