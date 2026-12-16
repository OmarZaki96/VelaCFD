// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela selectCells`: OpenFOAM v1912's selectCells (system/selectCellsDict).
// Cells are classified against a closed surface as cellClassification does:
//  - a face is cut when one of its edges meets the surface (findLineAny in
//    triSurfaceSearch's octree) or a surface edge pierces it (the face's
//    centre-fan triangles); the owner and neighbour of a cut face are cut;
//  - the cells holding the outsidePoints are outside, and outside spreads
//    across faces to every cell that is not cut; the rest is inside;
// writing cellSets inside, outside and cutCells; then the wanted kinds are
// kept (nearDistance > 0 drops cells with a point that close to the
// surface), and fillHangingCells / fillRegionEdges / fillRegionPoints /
// the outside flood repeat until nothing changes; the kept cells are
// written as the cellSet "selected". Sets are written in OpenFOAM's hash
// order.
// Refused: locations on a cell face, surface edges meeting a mesh face at
// a face (or centre-fan) edge or ending on it, to round-off, mesh points at nearDistance from the
// surface (to round-off), constant/motionProperties (2-D correction),
// coupled patches.
#include "vela/utilities/select_cells.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef VELA_SINGLE_PRECISION
#include "field_files.hpp"
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "mesh_edges.hpp"
#include "primitive_patch.hpp"
#include "surface_cell_classification.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#endif
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runSelectCells(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela selectCells):\nunsupported [selectCells]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace {

constexpr const char* kTool = "selectCells";
using namespace cellclass;
constexpr int MESH = INSIDE, NONMESH = OUTSIDE;

}  // namespace

int runSelectCells(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela selectCells [-case <dir>]\n"
                             "Select cells in relation to a surface (system/selectCellsDict), as OpenFOAM's\n"
                             "selectCells does.\n";
                return 0;
            } else {
                io::refuse(kTool, "option " + s);
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::ostream& os = std::cout;
        os.precision(6);
        os << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        os << "Create polyMesh for time = " << start.name << "\n\n";
        std::string inst = "constant";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces")) inst = t.name;
        const std::string pmDir = (root / inst / "polyMesh").string();
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, p.type + " patch " + p.name);
        if (fs::exists(root / "constant" / "motionProperties"))
            io::refuse(kTool, "constant/motionProperties (2-D motion correction)");

        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "selectCellsDict").string(), po);
        const std::string surfName = dict.get<std::string>("surface");
        const std::vector<Vec3> outsidePts = dict.get<std::vector<Vec3> >("outsidePoints");
        const bool useSurface = dict.get<bool>("useSurface");
        const bool selectCut = dict.get<bool>("selectCut");
        const bool selectInside = dict.get<bool>("selectInside");
        const bool selectOutside = dict.get<bool>("selectOutside");
        const double nearDist = dict.get<double>("nearDistance");
        if (useSurface) {
            os << "Cells to be used for meshing (0=false, 1=true):\n"
               << "    cells cut by surface            : " << selectCut << "\n"
               << "    cells inside of surface         : " << selectInside << "\n"
               << "    cells outside of surface        : " << selectOutside << "\n"
               << "    cells with points further than  : " << nearDist << "\n\n";
        } else {
            os << "Cells to be used for meshing (0=false, 1=true):\n"
               << "    cells reachable from outsidePoints:" << selectOutside << "\n\n";
        }

        const label nC = mesh.nCells, nF = mesh.nFaces(), nIF = mesh.nInternalFaces(), nP = mesh.nPoints();
        const MeshEdges me = meshEdges(mesh);
        auto P = [&](label p) { return mesh.points[static_cast<std::size_t>(p)]; };
        // edgeStats::minLen
        {
            label nX = 0, nY = 0, nZ = 0;
            double minX = 1e15, maxX = -1e15, minY = 1e15, maxY = -1e15, minZ = 1e15, maxZ = -1e15;
            double minO = 1e15, maxO = -1e15;
            const double tol = 1e-3;
            for (const auto& e : me.edges) {
                Vec3 v = P(e[1]) - P(e[0]);
                const double m = mag(v);
                v = Vec3{v.x / m, v.y / m, v.z / m};
                if (std::fabs(v.x) > 1 - tol) {
                    minX = std::min(minX, m);
                    maxX = std::max(maxX, m);
                    ++nX;
                } else if (std::fabs(v.y) > 1 - tol) {
                    minY = std::min(minY, m);
                    maxY = std::max(maxY, m);
                    ++nY;
                } else if (std::fabs(v.z) > 1 - tol) {
                    minZ = std::min(minZ, m);
                    maxZ = std::max(maxZ, m);
                    ++nZ;
                } else {
                    minO = std::min(minO, m);
                    maxO = std::max(maxO, m);
                }
            }
            Vec3 lo{1e150, 1e150, 1e150}, hi{-1e150, -1e150, -1e150};
            for (const Vec3& p : mesh.points) {
                lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            }
            const label nE = static_cast<label>(me.edges.size());
            os << "Mesh bounding box:" << vecText6(lo) << ' ' << vecText6(hi) << "\n\n"
               << "Mesh edge statistics:\n"
               << "    x aligned :  number:" << nX << "\tminLen:" << minX << "\tmaxLen:" << maxX << "\n"
               << "    y aligned :  number:" << nY << "\tminLen:" << minY << "\tmaxLen:" << maxY << "\n"
               << "    z aligned :  number:" << nZ << "\tminLen:" << minZ << "\tmaxLen:" << maxZ << "\n"
               << "    other     :  number:" << nE - nX - nY - nZ << "\tminLen:" << minO << "\tmaxLen:" << maxO
               << "\n\n";
        }

        const ClassifierMesh cm(mesh);
        const auto& cellFaces = cm.cellFaces;
        const auto& pointCells = cm.pointCells;
        auto findCell = [&](const Vec3& near) { return cm.findCell(near, kTool); };
        for (const Vec3& p : outsidePts)
            if (findCell(p) == -1) throw std::runtime_error("outsidePoint " + vecText6(p) + " is not inside any cell");

        std::vector<int> cellType(static_cast<std::size_t>(nC), MESH);
        const fs::path setsDir = root / inst / "polyMesh" / "sets";
        const std::string setsLoc = inst + "/polyMesh/sets";
        auto writeSet = [&](const std::string& name, const std::string& msg, int type) {
            std::vector<label> cells;
            for (label c = 0; c < nC; ++c)
                if (cellType[static_cast<std::size_t>(c)] == type) cells.push_back(c);
            os << "Writing \"" << msg << "\" (" << cells.size() << ") to cellSet \"" << setsLoc << '/' << name
               << "\"\n\n";
            fs::create_directories(setsDir);
            writeCellSet(setsDir, name, labelHashSetOrder(cells, nC / 10), wo, setsLoc);
        };
        auto flood = [&](std::vector<int>& info, const std::vector<label>& seedFaces, int type) {
            cm.flood(info, seedFaces, type);
        };

        if (useSurface) {
            const fs::path sp = fs::path(surfName).is_absolute() ? fs::path(surfName) : fs::current_path() / surfName;
            const TriSurfaceData surf = readTriSurface(sp.string(), kTool);
            writeTriSurfaceStats(surf, os);
            std::vector<Vec3> tp;
            for (const auto& p : surf.points) tp.push_back(Vec3{p[0], p[1], p[2]});
            auto triP = [&](std::size_t t, int k) {
                return tp[static_cast<std::size_t>(surf.faces[t][static_cast<std::size_t>(k)])];
            };
            cellType = classifyCells(cm, surf, outsidePts, kTool);
            writeSet("inside", "inside cells", INSIDE);
            writeSet("outside", "outside cells", OUTSIDE);
            writeSet("cutCells", "cells cut by surface", CUT);
            for (int& t : cellType) {
                if (t == CUT)
                    t = selectCut ? MESH : NONMESH;
                else if (t == INSIDE)
                    t = selectInside ? MESH : NONMESH;
                else if (t == OUTSIDE)
                    t = selectOutside ? MESH : NONMESH;
                else
                    throw std::runtime_error("Multiple mesh regions in original mesh");
            }
            if (nearDist > 0) {
                os << "Removing cells with points closer than " << nearDist << " to the surface ...\n\n";
                label nRemoved = 0;
                const double d2 = nearDist * nearDist;
                for (label p = 0; p < nP; ++p) {
                    bool hit = false;
                    for (std::size_t t = 0; t < surf.faces.size() && !hit; ++t) {
                        int nt, nl;
                        const Vec3 q = trigeom::triNearest(triP(t, 0), triP(t, 1), triP(t, 2), P(p), nt, nl);
                        const double dd = magSqr(q - P(p));
                        if (std::fabs(dd - d2) <= 1e-9 * d2)
                            io::refuse(kTool, "a mesh point at nearDistance from the surface (to round-off)");
                        if (dd < d2) hit = true;
                    }
                    if (!hit) continue;
                    for (label c : pointCells[static_cast<std::size_t>(p)])
                        if (cellType[static_cast<std::size_t>(c)] != NONMESH) {
                            cellType[static_cast<std::size_t>(c)] = NONMESH;
                            ++nRemoved;
                        }
                }
                os << "Removed " << nRemoved << " cells since too close to surface\n\n";
            }
        }

        // classifyPoints
        enum { UNSET = 0, PMESH = 1, PNONMESH = 2, MIXED = 3 };
        auto classify = [&]() {
            std::vector<int> side(static_cast<std::size_t>(nP), UNSET);
            for (label p = 0; p < nP; ++p) {
                int& s = side[static_cast<std::size_t>(p)];
                for (label c : pointCells[static_cast<std::size_t>(p)]) {
                    if (cellType[static_cast<std::size_t>(c)] == MESH) {
                        if (s == UNSET)
                            s = PMESH;
                        else if (s == PNONMESH) {
                            s = MIXED;
                            break;
                        }
                    } else {
                        if (s == UNSET)
                            s = PNONMESH;
                        else if (s == PMESH) {
                            s = MIXED;
                            break;
                        }
                    }
                }
            }
            return side;
        };
        // getMeshOutside
        auto meshOutside = [&](std::vector<std::vector<label> >& faces, std::vector<label>& owners) {
            faces.clear();
            owners.clear();
            auto fv = [&](label f) { return std::vector<label>(mesh.face(f), mesh.face(f) + mesh.faceSize(f)); };
            for (label f = 0; f < nIF; ++f) {
                const label o = mesh.owner[static_cast<std::size_t>(f)],
                            n = mesh.neighbour[static_cast<std::size_t>(f)];
                const int ot = cellType[static_cast<std::size_t>(o)], nt = cellType[static_cast<std::size_t>(n)];
                if (ot == MESH && nt != MESH) {
                    faces.push_back(fv(f));
                    owners.push_back(o);
                } else if (ot != MESH && nt == MESH) {
                    faces.push_back(fv(f));
                    owners.push_back(n);
                }
            }
            for (label f = nIF; f < nF; ++f)
                if (cellType[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] == MESH) {
                    faces.push_back(fv(f));
                    owners.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                }
        };
        label nHanging, nRegionEdges, nRegionPoints, nOutside;
        do {
            os << "Removing cells which after subsetting would have all points on outside ...\n\n";
            nHanging = 0;
            for (label iter = 0; iter < nC; ++iter) {
                label nChanged = 0;
                const std::vector<int> side = classify();
                for (label p = 0; p < nP; ++p) {
                    if (side[static_cast<std::size_t>(p)] != MIXED) continue;
                    for (label c : pointCells[static_cast<std::size_t>(p)]) {
                        if (cellType[static_cast<std::size_t>(c)] != MESH) continue;
                        bool allMixed = true;
                        for (label f : cellFaces[static_cast<std::size_t>(c)])
                            for (label i = 0; i < mesh.faceSize(f) && allMixed; ++i)
                                if (side[static_cast<std::size_t>(mesh.face(f)[i])] != MIXED) allMixed = false;
                        if (allMixed) {
                            cellType[static_cast<std::size_t>(c)] = NONMESH;
                            ++nChanged;
                        }
                    }
                }
                nHanging += nChanged;
                os << "removeHangingCells : changed " << nChanged << " hanging cells\n";
                if (nChanged == 0) break;
            }
            os << "Removing edges connecting cells unconnected by faces ...\n\n";
            nRegionEdges = 0;
            for (label iter = 0; iter < nC; ++iter) {
                std::vector<std::vector<label> > of;
                std::vector<label> oo;
                meshOutside(of, oo);
                label nChanged = 0;
                if (!of.empty()) {
                    const PrimitivePatch fp(of);
                    for (const auto& ef : fp.edgeFaces) {
                        if (ef.size() <= 2) continue;
                        for (label pf : ef) {
                            const label oc = oo[static_cast<std::size_t>(pf)];
                            if (cellType[static_cast<std::size_t>(oc)] == MESH) {
                                cellType[static_cast<std::size_t>(oc)] = NONMESH;
                                ++nChanged;
                                break;
                            }
                        }
                    }
                }
                nRegionEdges += nChanged;
                os << "fillRegionEdges : changed " << nChanged << " cells using multiply connected edges\n";
                if (nChanged == 0) break;
            }
            os << "Removing points connecting cells unconnected by faces ...\n\n";
            nRegionPoints = 0;
            for (label iter = 0; iter < nC; ++iter) {
                std::vector<std::vector<label> > of;
                std::vector<label> oo;
                meshOutside(of, oo);
                label nChanged = 0;
                if (!of.empty()) {
                    const PrimitivePatch fp(of);
                    const std::size_t np = fp.meshPoints.size();
                    std::vector<std::vector<label> > pointFaces(np);
                    for (std::size_t f = 0; f < fp.localFaces.size(); ++f)
                        for (label v : fp.localFaces[f])
                            pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
                    std::vector<label> nonManifold;
                    for (std::size_t p = 0; p < np; ++p) {
                        const auto& pFaces = pointFaces[p];
                        std::vector<char> had(pFaces.size(), 0);
                        const label startEdge = fp.pointEdges[p][0];
                        std::function<void(label, label)> visit = [&](label face, label edge) {
                            const std::size_t idx = static_cast<std::size_t>(
                                std::find(pFaces.begin(), pFaces.end(), face) - pFaces.begin());
                            if (had[idx]) return;
                            had[idx] = 1;
                            label nextEdge = -1;
                            for (label e : fp.faceEdges[static_cast<std::size_t>(face)]) {
                                const auto& ed = fp.edges[static_cast<std::size_t>(e)];
                                if (e != edge && (ed[0] == static_cast<label>(p) || ed[1] == static_cast<label>(p))) {
                                    nextEdge = e;
                                    break;
                                }
                            }
                            if (nextEdge < 0) throw std::runtime_error("internal: no edge out of a face at a point");
                            for (label f2 : fp.edgeFaces[static_cast<std::size_t>(nextEdge)])
                                if (f2 != face) visit(f2, nextEdge);
                        };
                        for (label f0 : fp.edgeFaces[static_cast<std::size_t>(startEdge)]) visit(f0, startEdge);
                        if (std::find(had.begin(), had.end(), 0) != had.end()) nonManifold.push_back(fp.meshPoints[p]);
                    }
                    std::vector<label> meshToLocal(static_cast<std::size_t>(nP), -1);
                    for (std::size_t p = 0; p < np; ++p)
                        meshToLocal[static_cast<std::size_t>(fp.meshPoints[p])] = static_cast<label>(p);
                    for (label mp : labelHashSetOrder(nonManifold, 128)) {
                        for (label pf :
                             pointFaces[static_cast<std::size_t>(meshToLocal[static_cast<std::size_t>(mp)])]) {
                            const label oc = oo[static_cast<std::size_t>(pf)];
                            if (cellType[static_cast<std::size_t>(oc)] == MESH) {
                                cellType[static_cast<std::size_t>(oc)] = NONMESH;
                                ++nChanged;
                                break;
                            }
                        }
                    }
                }
                nRegionPoints += nChanged;
                os << "fillRegionPoints : changed " << nChanged << " cells using multiply connected points\n";
                if (nChanged == 0) break;
            }
            nOutside = 0;
            if (selectOutside) {
                std::vector<label> seeds;
                std::set<label> seedSet;
                for (const Vec3& p : outsidePts) {
                    const label c = findCell(p);
                    if (c != -1 && cellType[static_cast<std::size_t>(c)] == MESH) {
                        os << "Marking cell " << c << " containing outside point " << vecText6(p) << " with type "
                           << cellType[static_cast<std::size_t>(c)] << " ...\n";
                        for (label f : cellFaces[static_cast<std::size_t>(c)])
                            if (seedSet.insert(f).second) seeds.push_back(f);
                    }
                }
                std::vector<int> w(static_cast<std::size_t>(nC), NOTSET);
                flood(w, seeds, MESH);
                for (label c = 0; c < nC; ++c)
                    if (cellType[static_cast<std::size_t>(c)] == MESH && w[static_cast<std::size_t>(c)] != MESH) {
                        cellType[static_cast<std::size_t>(c)] = NONMESH;
                        ++nOutside;
                    }
            }
        } while (nHanging != 0 || nRegionEdges != 0 || nRegionPoints != 0 || nOutside != 0);
        writeSet("selected", "cells selected for meshing", MESH);
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela selectCells):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
