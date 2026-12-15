// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela orientFaceZone <zone> <outsidePoint>`: OpenFOAM v1912's
// orientFaceZone, matched black-box and step for step:
//  - the zone's faces form a PrimitivePatch (OpenFOAM's edge numbering);
//    edges with more than two zone faces are protected (never crossed).
//  - from the first unvisited face (zone order): it keeps its orientation
//    when its unit normal points towards the outside point (n.(x - c) >= 0)
//    and is flipped otherwise; the orientation then spreads edge -> faces ->
//    edges in OpenFOAM's PatchEdgeFaceWave order, a face sharing an edge in
//    the same direction as its neighbour being flipped against it.
//  - faces whose flip changes are counted; when some do, the faceZones
//    file is rewritten (controlDict write format).
// Zones with faces on coupled patches are refused (OpenFOAM syncs them
// across the coupling).
#include "vela/utilities/orient_face_zone.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;

constexpr const char* kTool = "orientFaceZone";

enum Status : int { UNVISITED = 0, FLIP = 1, NOFLIP = 2 };

Status flipped(Status s) { return s == FLIP ? NOFLIP : s == NOFLIP ? FLIP : s; }

// Info prints at the controlDict writePrecision.
int gPrecision = 6;

std::string g6(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.*g", gPrecision, v);
    return b;
}

std::string vec6(const PPoint& v) { return "(" + g6(v[0]) + " " + g6(v[1]) + " " + g6(v[2]) + ")"; }

// +1 when edge (a b) runs a->b in face f, -1 when b->a, 0 if not an edge.
int edgeDirection(const std::vector<label>& f, label a, label b) {
    const std::size_t n = f.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (f[i] != a) continue;
        if (f[(i + 1) % n] == b) return 1;
        if (f[(i + n - 1) % n] == b) return -1;
        return 0;
    }
    return 0;
}

PPoint parsePoint(const std::string& s) {
    io::TokenList t = io::tokenize(s, "outsidePoint");
    if (t.size() != 5 || !t[0].isPunct('(') || !t[4].isPunct(')') || !t[1].isNumber() || !t[2].isNumber() ||
        !t[3].isNumber())
        throw std::runtime_error("cannot read '" + s + "' as a point (x y z)");
    return {t[1].number(), t[2].number(), t[3].number()};
}

}  // namespace

int runOrientFaceZone(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    std::vector<std::string> pos;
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
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela orientFaceZone [-case <dir>] [-region <name>] <faceZone> '(x y z)'\n"
                             "Orient a faceZone (its flipMap) so that the point is on its outside.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                pos.push_back(s);
            }
        }
        if (pos.size() != 2)
            throw std::runtime_error("expected a faceZone name and a point (vela orientFaceZone -help)");
        const std::string zoneName = pos[0];
        const PPoint outside = parsePoint(pos[1]);

        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        gPrecision = control.writePrecision;
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty())
            start = io::startTimeDir(caseDir, control);
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving or changed meshes)");

        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const std::vector<PPoint> points = readMeshPointsDouble(pmDir);

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << "Create polyMesh " << (region.empty() ? std::string() : region + " ") << "for time = " << start.name
            << "\n\n";
        out << "Orienting faceZone " << zoneName << " such that " << vec6(outside) << " is outside\n\n";

        io::Zone* zone = nullptr;
        for (io::Zone& z : extras.faceZones)
            if (z.name == zoneName) zone = &z;
        if (!zone) io::refuse(kTool, "no faceZone " + zoneName + " (OpenFOAM stops)");
        const std::vector<label>& faceLabels = zone->labels;
        const label nInt = mesh.nInternalFaces();
        for (label f : faceLabels) {
            if (f < 0 || f >= mesh.nFaces()) io::refuse(kTool, "faceZone " + zoneName + " has a face out of range");
            if (f >= nInt)
                for (const Patch& p : mesh.patches)
                    if (f >= p.start && f < p.start + p.size &&
                        (isCoupledPatchType(p.type) || p.type == "nonuniformTransformCyclic"))
                        io::refuse(kTool, "faceZone " + zoneName + " has faces on coupled patch " + p.name);
        }
        std::vector<std::vector<label>> faces;
        faces.reserve(faceLabels.size());
        for (label f : faceLabels) faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        const PrimitivePatch patch(faces);
        std::vector<PPoint> lp(patch.nPoints());
        for (std::size_t i = 0; i < lp.size(); ++i) lp[i] = points[static_cast<std::size_t>(patch.meshPoints[i])];
        const std::size_t nF = faces.size(), nE = patch.edges.size();

        std::vector<Status> faceInfo(nF, UNVISITED), edgeInfo(nE, UNVISITED);
        out << "Protected from visiting 0 slaves of coupled faces\n\n";
        label nProtected = 0;
        for (std::size_t e = 0; e < nE; ++e)
            if (patch.edgeFaces[e].size() > 2) {
                edgeInfo[e] = NOFLIP;
                ++nProtected;
            }
        out << "Protected from visiting " << nProtected << " non-manifold edges\n\n";

        auto faceDir = [&](std::size_t f, std::size_t e) {
            return edgeDirection(patch.localFaces[f], patch.edges[e][0], patch.edges[e][1]);
        };
        std::vector<label> seedEdges;  // accumulated over seeds, as in OpenFOAM
        std::vector<Status> seedInfos;
        for (;;) {
            std::size_t seed = nF;
            for (std::size_t f = 0; f < nF; ++f)
                if (faceInfo[f] == UNVISITED) {
                    seed = f;
                    break;
                }
            if (seed == nF) break;
            out << "Seeding from processor 0 face " << seed << "\n";
            const PPoint c = faceCentreOf(patch.localFaces[seed], lp);
            const PPoint fn = faceUnitNormal(patch.localFaces[seed], lp);
            const PPoint d{outside[0] - c[0], outside[1] - c[1], outside[2] - c[2]};
            const double dot = fn[0] * d[0] + fn[1] * d[1] + fn[2] * d[2];
            faceInfo[seed] = NOFLIP;
            if (dot < 0) {
                faceInfo[seed] = FLIP;
                out << "Face " << seed << " at " << vec6(c) << " with normal " << vec6(fn) << " needs to be flipped.\n";
            } else {
                const double magd = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                out << "Face " << seed << " at " << vec6(c) << " with normal " << vec6(fn)
                    << " points in positive direction (cos = " << g6(dot / magd) << ")\n";
            }
            for (label e : patch.faceEdges[seed]) {
                if (edgeInfo[static_cast<std::size_t>(e)] != UNVISITED) continue;
                Status s = faceInfo[seed];
                if (faceDir(seed, static_cast<std::size_t>(e)) < 0) s = flipped(s);
                edgeInfo[static_cast<std::size_t>(e)] = s;
                seedEdges.push_back(e);
                seedInfos.push_back(s);
            }
            if (seedEdges.empty()) break;
            // PatchEdgeFaceWave: set the seed edges, then edge -> face ->
            // edge sweeps.
            std::vector<char> changedEdge(nE, 0), changedFace(nF, 0);
            std::vector<label> changedEdges, changedFaces;
            for (std::size_t i = 0; i < seedEdges.size(); ++i) {
                const auto e = static_cast<std::size_t>(seedEdges[i]);
                edgeInfo[e] = seedInfos[i];
                if (!changedEdge[e]) {
                    changedEdge[e] = 1;
                    changedEdges.push_back(seedEdges[i]);
                }
            }
            for (std::size_t iter = 0; iter < nE; ++iter) {
                changedFaces.clear();
                std::fill(changedFace.begin(), changedFace.end(), 0);
                for (label e : changedEdges) {
                    const Status ei = edgeInfo[static_cast<std::size_t>(e)];
                    for (label f : patch.edgeFaces[static_cast<std::size_t>(e)]) {
                        Status& fi = faceInfo[static_cast<std::size_t>(f)];
                        if (fi == ei || fi != UNVISITED) continue;
                        fi = faceDir(static_cast<std::size_t>(f), static_cast<std::size_t>(e)) > 0 ? flipped(ei) : ei;
                        if (!changedFace[static_cast<std::size_t>(f)]) {
                            changedFace[static_cast<std::size_t>(f)] = 1;
                            changedFaces.push_back(f);
                        }
                    }
                }
                if (changedFaces.empty()) break;
                changedEdges.clear();
                std::fill(changedEdge.begin(), changedEdge.end(), 0);
                for (label f : changedFaces) {
                    const Status fi = faceInfo[static_cast<std::size_t>(f)];
                    for (label e : patch.faceEdges[static_cast<std::size_t>(f)]) {
                        Status& ei = edgeInfo[static_cast<std::size_t>(e)];
                        if (ei == fi || ei != UNVISITED) continue;
                        ei = faceDir(static_cast<std::size_t>(f), static_cast<std::size_t>(e)) < 0 ? flipped(fi) : fi;
                        if (!changedEdge[static_cast<std::size_t>(e)]) {
                            changedEdge[static_cast<std::size_t>(e)] = 1;
                            changedEdges.push_back(e);
                        }
                    }
                }
                if (changedEdges.empty()) break;
            }
        }

        std::vector<bool> newFlip(nF, false);
        label nChanged = 0;
        for (std::size_t f = 0; f < nF; ++f) {
            if (faceInfo[f] == UNVISITED)
                io::refuse(kTool, "face " + std::to_string(f) + " of the zone is never reached (OpenFOAM aborts)");
            newFlip[f] = faceInfo[f] == FLIP;
            const bool old = f < zone->flipMap.size() ? static_cast<bool>(zone->flipMap[f]) : false;
            if (old != newFlip[f]) ++nChanged;
        }
        if (nChanged > 0) {
            out << "Flipping " << nChanged << " out of " << nF << " faces.\n\n";
            zone->flipMap = newFlip;
            const std::string location =
                (region.empty() ? std::string("constant/polyMesh") : "constant/" + region + "/polyMesh");
            io::writeZones(extras.faceZones, (fs::path(pmDir) / "faceZones").string(), "regIOobject", "faceLabels", wo,
                           location);
            openfoamArchLine((fs::path(pmDir) / "faceZones").string(), wo);
        }
        out << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
