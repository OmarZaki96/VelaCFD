// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela zipUpMesh`: OpenFOAM v1912's zipUpMesh (polyMeshZipUpCells), which
// closes cells whose faces disagree on hanging vertices. Per cycle, over the
// faces as they were at the start of the cycle, cell by cell:
//  - the cell's edges (faces in cell order: owned faces ascending, then
//    neighbour faces ascending; each face's edges in order, first
//    appearance kept) used by only one of its faces are "single" edges (an
//    edge used neither once nor twice makes the cell a problem cell);
//  - single edges are chained (a chain end with more than two single edges
//    at its point is blocked), one pass over the edges per chain unless the
//    chain closes, in which case its head is dropped and another pass runs;
//  - a chain of more than two points is ordered by its projection on the
//    line from its first to its last point; every face around the ordered
//    chain's first point (listed twice: a v1912 slip lists the start
//    point's faces for the end too, so each one counts twice in the
//    changed-face total) that has the chain's end points as an edge gets
//    the chain's inner points, unless it already has them all;
//  - problem cells or duplicate points end with an error.
// Cycles repeat until one changes no face. When more than one cycle ran, the
// mesh (points, faces, owner, neighbour, boundary, zones) is written to
// <startTime>/polyMesh.
#include "vela/utilities/zip_up_mesh.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <list>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

constexpr const char* kTool = "zipUpMesh";

using Edge = std::pair<label, label>;
bool sameEdge(const Edge& a, const Edge& b) {
    return (a.first == b.first && a.second == b.second) || (a.first == b.second && a.second == b.first);
}
std::vector<Edge> faceEdges(const std::vector<label>& f) {
    std::vector<Edge> e(f.size());
    for (std::size_t i = 0; i < f.size(); ++i) e[i] = {f[i], f[(i + 1) % f.size()]};
    return e;
}

// One cycle; returns the changed-face count.
label zipCycle(std::vector<std::vector<label>>& faces, const std::vector<Vec3>& points, const std::vector<label>& owner,
               const std::vector<label>& neighbour, label nCells, std::vector<label>& problems) {
    const std::vector<std::vector<label>> oldFaces = faces;
    std::vector<std::vector<label>> cells(static_cast<std::size_t>(nCells));
    for (std::size_t f = 0; f < owner.size(); ++f)
        cells[static_cast<std::size_t>(owner[f])].push_back(static_cast<label>(f));
    for (std::size_t f = 0; f < neighbour.size(); ++f)
        cells[static_cast<std::size_t>(neighbour[f])].push_back(static_cast<label>(f));
    std::vector<std::vector<label>> pFaces(points.size());
    for (std::size_t f = 0; f < oldFaces.size(); ++f)
        for (label p : oldFaces[f]) pFaces[static_cast<std::size_t>(p)].push_back(static_cast<label>(f));
    label nChanged = 0;
    auto addProblem = [&](label c) {
        if (std::find(problems.begin(), problems.end(), c) == problems.end()) problems.push_back(c);
    };

    for (label celli = 0; celli < nCells; ++celli) {
        const auto& curFaces = cells[static_cast<std::size_t>(celli)];
        std::vector<Edge> cellEdges;
        std::vector<label> cellPoints;
        for (label fi : curFaces) {
            for (const Edge& e : faceEdges(oldFaces[static_cast<std::size_t>(fi)])) {
                bool found = false;
                for (const Edge& c : cellEdges)
                    if (sameEdge(c, e)) {
                        found = true;
                        break;
                    }
                if (!found) cellEdges.push_back(e);
            }
            for (label p : oldFaces[static_cast<std::size_t>(fi)])
                if (std::find(cellPoints.begin(), cellPoints.end(), p) == cellPoints.end()) cellPoints.push_back(p);
        }
        std::vector<int> edgeUsage(cellEdges.size(), 0);
        for (label fi : curFaces)
            for (const Edge& e : faceEdges(oldFaces[static_cast<std::size_t>(fi)]))
                for (std::size_t k = 0; k < cellEdges.size(); ++k)
                    if (sameEdge(cellEdges[k], e)) {
                        ++edgeUsage[k];
                        break;
                    }
        std::vector<Edge> single;
        for (std::size_t k = 0; k < cellEdges.size(); ++k) {
            if (edgeUsage[k] == 1) {
                single.push_back(cellEdges[k]);
            } else if (edgeUsage[k] != 2) {
                std::cout << "--> FOAM Warning : \n    edge (" << cellEdges[k].first << ' ' << cellEdges[k].second
                          << ") in cell " << celli << " used " << edgeUsage[k] << " times. \n";
                addProblem(celli);
            }
        }
        if (single.empty()) continue;
        std::vector<int> pointUsage(cellPoints.size(), 0);
        for (const Edge& e : single)
            for (std::size_t p = 0; p < cellPoints.size(); ++p)
                if (cellPoints[p] == e.first || cellPoints[p] == e.second) ++pointUsage[p];
        // Whether the point is used by more than two single edges (the
        // start/end tests of the source: start matched first).
        auto blocked = [&](label start, label end, bool& head, bool& tail) {
            for (std::size_t p = 0; p < cellPoints.size(); ++p) {
                if (cellPoints[p] == start) {
                    if (pointUsage[p] > 2) head = true;
                } else if (cellPoints[p] == end) {
                    if (pointUsage[p] > 2) tail = true;
                }
            }
        };
        std::vector<char> used(single.size(), 0);
        for (std::size_t k = 0; k < single.size(); ++k) {
            bool h = false, t = false;
            blocked(single[k].first, single[k].second, h, t);
            if (h && t) used[k] = 1;
        }
        std::vector<std::vector<label>> toInsert;
        for (std::size_t k = 0; k < single.size(); ++k) {
            std::list<label> chain;
            bool blockHead = false, blockTail = false;
            if (!used[k]) {
                used[k] = 1;
                chain.push_front(single[k].first);
                chain.push_back(single[k].second);
                blocked(single[k].first, single[k].second, blockHead, blockTail);
                bool stop = false;
                do {
                    stop = false;
                    for (std::size_t a = 0; a < single.size(); ++a) {
                        if (used[a]) continue;
                        const label s0 = single[a].first, s1 = single[a].second;
                        if (!blockHead) {
                            if (chain.front() == s0) {
                                chain.push_front(s1);
                                used[a] = 1;
                            } else if (chain.front() == s1) {
                                chain.push_front(s0);
                                used[a] = 1;
                            }
                        }
                        if (!blockTail && !used[a]) {
                            if (chain.back() == s0) {
                                chain.push_back(s1);
                                used[a] = 1;
                            } else if (chain.back() == s1) {
                                chain.push_back(s0);
                                used[a] = 1;
                            }
                        }
                        blocked(chain.front(), chain.back(), blockHead, blockTail);
                        if (chain.front() == chain.back()) {
                            chain.pop_front();
                            blockHead = blockTail = true;
                            stop = true;
                        }
                        if (stop) break;
                    }
                } while (stop);
            }
            if (chain.size() > 2) toInsert.emplace_back(chain.begin(), chain.end());
        }
        for (const auto& un : toInsert) {
            const std::size_t n = un.size();
            const Vec3& sp = points[static_cast<std::size_t>(un[0])];
            const Vec3& lp = points[static_cast<std::size_t>(un.back())];
            const Vec3 dir{lp.x - sp.x, lp.y - sp.y, lp.z - sp.z};
            std::vector<double> dist(n, 0.0);
            for (std::size_t i = 1; i < n; ++i) {
                const Vec3& q = points[static_cast<std::size_t>(un[i])];
                dist[i] = (q.x - sp.x) * dir.x + (q.y - sp.y) * dir.y + (q.z - sp.z) * dir.z;
            }
            std::vector<label> ordered(n, -1);
            std::vector<char> taken(n, 0);
            for (std::size_t o = 0; o < n; ++o) {
                std::size_t next = n;
                double minDist = 1e15;  // GREAT
                for (std::size_t i = 0; i < n; ++i)
                    if (!taken[i] && dist[i] < minDist) {
                        minDist = dist[i];
                        next = i;
                    }
                if (next == n) throw std::runtime_error("zipUpMesh: chain points too far apart to order");
                ordered[o] = un[next];
                taken[next] = 1;
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = i + 1; j < n; ++j)
                    if (ordered[i] == ordered[j]) {
                        std::cout << "--> FOAM Warning : \n    Duplicate point found in edge to insert. \n";
                        addProblem(celli);
                    }
            const Edge testEdge{ordered[0], ordered.back()};
            std::vector<label> sharing = pFaces[static_cast<std::size_t>(testEdge.first)];
            const std::vector<label> again = sharing;
            sharing.insert(sharing.end(), again.begin(), again.end());
            for (label fi : sharing) {
                bool changes = false;
                for (const Edge& e : faceEdges(oldFaces[static_cast<std::size_t>(fi)]))
                    if (sameEdge(e, testEdge)) {
                        changes = true;
                        break;
                    }
                if (!changes) continue;
                ++nChanged;
                std::vector<label>& nf = faces[static_cast<std::size_t>(fi)];
                bool all = true;
                for (label p : ordered) all = all && std::find(nf.begin(), nf.end(), p) != nf.end();
                if (all) continue;
                std::vector<label> out;
                bool added = false;
                for (const Edge& e : faceEdges(nf)) {
                    if (sameEdge(e, testEdge)) {
                        added = true;
                        if (e.first == testEdge.first)
                            for (std::size_t i = 0; i + 1 < n; ++i) out.push_back(ordered[i]);
                        else
                            for (std::size_t i = n - 1; i > 0; --i) out.push_back(ordered[i]);
                    } else {
                        out.push_back(e.first);
                    }
                }
                if (added) nf = out;
                for (std::size_t i = 0; i < nf.size(); ++i)
                    for (std::size_t j = i + 1; j < nf.size(); ++j)
                        if (nf[i] == nf[j]) {
                            std::cout << "--> FOAM Warning : \n    Duplicate point found in the new face. \n";
                            addProblem(celli);
                        }
                if (!added) std::cout << "This edge modifies an already modified edge.  Point insertions skipped.\n";
            }
        }
    }
    return nChanged;
}

}  // namespace

int runZipUpMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela zipUpMesh [-case <dir>] [-region <name>]\n"
                             "Close cells with hanging vertices by inserting them into the faces that\n"
                             "lack them, as OpenFOAM's zipUpMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela zipUpMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // the mesh is written at writePrecision
        const StartTime start = startTimeOf(control, caseDir);
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / regionPath / "polyMesh" / "faces", ec) ||
                fs::exists(root / td.name / regionPath / "polyMesh" / "faces.gz", ec))
                io::refuse(kTool, "a mesh in a time directory (" + td.name + "/polyMesh)");
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh " << (region.empty() ? "" : region + " ") << "for time = " << start.name
                  << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        std::vector<std::vector<label>> faces(static_cast<std::size_t>(mesh.nFaces()));
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            faces[static_cast<std::size_t>(f)].assign(v, v + mesh.faceSize(f));
        }
        label nCycles = 0, nChanged = 0;
        do {
            std::vector<label> problems;
            nChanged = zipCycle(faces, mesh.points, mesh.owner, mesh.neighbour, mesh.nCells, problems);
            if (!problems.empty()) {
                std::sort(problems.begin(), problems.end());
                std::string list;
                for (label c : problems) list += (list.empty() ? "" : " ") + std::to_string(c);
                throw std::runtime_error("Found " + std::to_string(problems.size()) + " problem cells.\nCells: " +
                                         std::to_string(problems.size()) + "(" + list + ")");
            }
            std::cout << "Cycle " << ++nCycles << " changed " << nChanged << " faces.\n";
            if (nCycles > 100) io::refuse(kTool, "more than 100 zip-up cycles (OpenFOAM does not stop)");
        } while (nChanged > 0);
        if (nCycles != 1) {
            mesh.faceOffsets.assign(1, 0);
            mesh.faceVertices.clear();
            for (const auto& f : faces) {
                mesh.faceVertices.insert(mesh.faceVertices.end(), f.begin(), f.end());
                mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
            }
            const fs::path outDir = root / start.name / regionPath / "polyMesh";
            const std::string location = (fs::path(start.name) / regionPath / "polyMesh").string();
            std::cout << "Writing zipped-up polyMesh to \"" << start.name << "\"\n";
            io::writePolyMesh(mesh, outDir.string(), wo, &extras, location);
            if (extras.cellZones.empty())
                io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (extras.faceZones.empty())
                io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (extras.pointZones.empty())
                io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela zipUpMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
