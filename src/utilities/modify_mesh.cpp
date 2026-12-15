// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela modifyMesh`: OpenFOAM v1912's modifyMesh (system/modifyMeshDict).
// The dictionary's pairs (location, new position) are looked up as v1912
// does and logged the same way:
//  - points to move: the nearest boundary point (boundary points in order
//    of first use), refused by OpenFOAM when the next nearest is within
//    twice the distance;
//  - edges to split / to collapse: the boundary edge (PrimitivePatch
//    numbering) nearest to the location among those whose foot lies inside
//    the edge, as a mesh edge (primitiveMesh numbering); the next nearest
//    must be at least twice as far;
//  - faces to triangulate: the nearest boundary face among those whose
//    nearest point is inside one of its centre-fan triangles;
//  - cells to split: the cell holding the location, rejected when a cell
//    point is within twice the distance to the cell centre.
// Any failed lookup or repeated element only logs the problem; otherwise
// cellSplitter turns each cell into pyramids around the new point (one cell
// per face, the first keeping the old label, new faces through every cell
// edge) and the mesh is written to the next time (or over itself with
// -overwrite). With no entries at all the mesh is rewritten unchanged.
// edgesToCollapse collapses each edge as edgeCollapser does (its end point
// to its start's old location, the start first moved to the new position,
// so the new position is lost when the collapse keeps the start).
// Boundary cutting (boundaryCutter) moves points, adds a point per split
// edge and a centre point per triangulated face, and splits or extends the
// faces around them.
// Refused: collapses OpenFOAM warns about,
// locations on a cell face (OpenFOAM's octree picks the cell), meshes with
// zones or coupled patches, -dict.
#include "vela/utilities/modify_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef VELA_SINGLE_PRECISION
#include "edge_collapse.hpp"
#include "field_files.hpp"
#include "foam_tri_geometry.hpp"
#include "mesh_edges.hpp"
#include "primitive_patch.hpp"
#include "topo_change.hpp"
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
int runModifyMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela modifyMesh):\nunsupported [modifyMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace {

constexpr const char* kTool = "modifyMesh";
constexpr double kGreat = 1e15;

using Pair = std::array<Vec3, 2>;

std::string vecText(const Vec3& v) {
    std::ostringstream o;
    o.precision(6);
    o << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
    return o.str();
}

// "(a b c) ..." pairs of a list entry: ((x y z) (x y z)) items.
std::vector<Pair> readPairs(const io::Dictionary& d, const std::string& key) { return d.get<std::vector<Pair> >(key); }

// line::nearestDist with hit only for a foot strictly inside the edge.
bool edgeFoot(const Vec3& a, const Vec3& b, const Vec3& p, double& dist) {
    const Vec3 v = b - a;
    const Vec3 w = p - a;
    const double c1 = dot(v, w);
    if (c1 <= 0) return false;
    const double c2 = dot(v, v);
    if (c2 <= c1) return false;
    const Vec3 pb = a + (c1 / c2) * v;
    dist = mag(p - pb);
    return true;
}

Vec3 toVec(const PPoint& p) { return Vec3{p[0], p[1], p[2]}; }

// face::nearestPoint: hit when the nearest of the centre-fan triangles
// (direct for triangles) has its nearest point inside.
bool faceNearest(const std::vector<label>& f, const std::vector<PPoint>& pts, const Vec3& p, double& dist) {
    int nt = 0, nl = 0;
    if (f.size() == 3) {
        const Vec3 q =
            trigeom::triNearest(toVec(pts[static_cast<std::size_t>(f[0])]), toVec(pts[static_cast<std::size_t>(f[1])]),
                                toVec(pts[static_cast<std::size_t>(f[2])]), p, nt, nl);
        dist = mag(q - p);
        return nt == 0;
    }
    const Vec3 ctr = toVec(faceCentreOf(f, pts));
    double best = kGreat;
    bool hit = false;
    for (std::size_t i = 0; i < f.size(); ++i) {
        const Vec3 a = toVec(pts[static_cast<std::size_t>(f[i])]);
        const Vec3 b = toVec(pts[static_cast<std::size_t>(f[(i + 1) % f.size()])]);
        const Vec3 q = trigeom::triNearest(a, b, ctr, p, nt, nl);
        const double d = mag(q - p);
        if (std::fabs(d) < std::fabs(best)) {
            best = d;
            hit = nt == 0;
        }
    }
    dist = best;
    return hit;
}

// boundaryCutter::setRefinement (no diagonal splits) on the face list of a
// polyTopoChange: moved points, one added point per cut edge (in Map
// order), a centre point per triangulated face; faces next to cut edges
// split (splitFace) or extended with the edge points.
void boundaryCut(const PolyMesh& mesh, PolyMesh& ext, std::vector<TopoFace>& faces, const std::vector<label>& moved,
                 const std::vector<Vec3>& movedPos, std::size_t nMoveEntries, const std::vector<label>& cutEdges,
                 const std::vector<Vec3>& cutPos, std::size_t nCutEntries, const std::vector<label>& triFaces,
                 const std::vector<Vec3>& triPos, std::size_t nTriEntries, std::ostream& os) {
    const label nP = mesh.nPoints(), nIF = mesh.nInternalFaces();
    const MeshEdges me = meshEdges(mesh);
    std::map<label, Vec3> pointToPos;
    for (std::size_t i = 0; i < moved.size(); ++i) pointToPos[moved[i]] = movedPos[i];
    for (label p : labelHashSetOrder(moved, static_cast<label>(nMoveEntries)))
        ext.points[static_cast<std::size_t>(p)] = pointToPos.at(p);
    std::map<label, std::vector<label> > edgeToAdded;
    const std::vector<label> edgeOrder = labelHashSetOrder(cutEdges, static_cast<label>(nCutEntries));
    for (label e : edgeOrder) {
        const std::size_t i =
            static_cast<std::size_t>(std::find(cutEdges.begin(), cutEdges.end(), e) - cutEdges.begin());
        edgeToAdded[e].push_back(ext.nPoints());
        ext.points.push_back(cutPos[i]);
    }
    const std::vector<label> addedEdgeOrder = labelHashSetOrder(edgeOrder, static_cast<label>(nCutEntries));
    const std::vector<label> faceOrder = labelHashSetOrder(triFaces, static_cast<label>(nTriEntries));
    std::map<label, label> faceAdded;
    for (label f : faceOrder) {
        const std::size_t i =
            static_cast<std::size_t>(std::find(triFaces.begin(), triFaces.end(), f) - triFaces.begin());
        if (f < nIF)
            throw std::runtime_error("Face " + std::to_string(f) + " is not an external face. Cannot split it");
        faceAdded[f] = ext.nPoints();
        ext.points.push_back(triPos[i]);
    }
    auto faceOf = [&](label f) {
        std::vector<label> v(static_cast<std::size_t>(mesh.faceSize(f)));
        for (label i = 0; i < mesh.faceSize(f); ++i) v[static_cast<std::size_t>(i)] = mesh.face(f)[i];
        return v;
    };
    auto addEdgeCuts = [&](label f) {
        const std::vector<label> fv = faceOf(f);
        std::vector<label> out;
        for (std::size_t fp = 0; fp < fv.size(); ++fp) {
            out.push_back(fv[fp]);
            const label e = me.faceEdges[static_cast<std::size_t>(f)][fp];
            const auto it = edgeToAdded.find(e);
            if (it == edgeToAdded.end()) continue;
            if (me.edges[static_cast<std::size_t>(e)][0] == fv[fp])
                out.insert(out.end(), it->second.begin(), it->second.end());
            else
                out.insert(out.end(), it->second.rbegin(), it->second.rend());
        }
        return out;
    };
    auto addFace = [&](label f, const std::vector<label>& v, bool& modified) {
        if (!modified) {
            faces[static_cast<std::size_t>(f)].v = v;
            modified = true;
        } else {
            TopoFace t;
            t.v = v;
            t.own = mesh.owner[static_cast<std::size_t>(f)];
            t.patch = faces[static_cast<std::size_t>(f)].patch;
            t.master = -1;
            faces.push_back(t);
        }
    };
    std::vector<char> upToDate(static_cast<std::size_t>(mesh.nFaces()), 0);
    for (label f : labelHashSetOrder(faceOrder, static_cast<label>(nTriEntries))) {
        const label added = faceAdded.at(f);
        const std::vector<label> nf = addEdgeCuts(f);
        bool modified = false;
        for (std::size_t fp = 0; fp < nf.size(); ++fp) addFace(f, {nf[fp], nf[(fp + 1) % nf.size()], added}, modified);
        upToDate[static_cast<std::size_t>(f)] = 1;
    }
    std::vector<std::vector<label> > edgeFaces(me.edges.size());
    for (label f = 0; f < mesh.nFaces(); ++f)
        for (label e : me.faceEdges[static_cast<std::size_t>(f)]) edgeFaces[static_cast<std::size_t>(e)].push_back(f);
    auto splitFace = [&](label f) {
        const std::vector<label> fv = faceOf(f);
        label nSplitEdges = 0, nModPoints = 0;
        for (std::size_t fp = 0; fp < fv.size(); ++fp) {
            if (pointToPos.count(fv[fp])) ++nModPoints;
            if (edgeToAdded.count(me.faceEdges[static_cast<std::size_t>(f)][fp])) ++nSplitEdges;
        }
        if (nSplitEdges == 0 && nModPoints == 0) throw std::runtime_error("internal: face without cuts");
        if (nSplitEdges + nModPoints == 1) {
            os << "--> FOAM Warning : Face " << f << " has only one edge cut \n";
            return false;
        }
        const std::vector<label> ext2 = addEdgeCuts(f);
        std::size_t startFp = ext2.size();
        for (std::size_t fp = 0; fp < ext2.size() && startFp == ext2.size(); ++fp)
            if (ext2[fp] >= nP) startFp = fp;
        for (std::size_t fp = 0; fp < ext2.size() && startFp == ext2.size(); ++fp)
            if (pointToPos.count(ext2[fp])) startFp = fp;
        if (startFp == ext2.size()) throw std::runtime_error("internal: splitFace without a start");
        bool modified = false;
        std::vector<label> nf;
        std::size_t fp = startFp;
        for (std::size_t i = 0; i < ext2.size(); ++i) {
            const label p = ext2[fp];
            nf.push_back(p);
            if (nf.size() > 2 && (p >= nP || pointToPos.count(p))) {
                addFace(f, nf, modified);
                nf.clear();
                nf.push_back(ext2[startFp]);
                nf.push_back(ext2[fp]);
            }
            fp = (fp + 1) % ext2.size();
        }
        if (nf.size() > 2) addFace(f, nf, modified);
        return true;
    };
    for (label e : addedEdgeOrder)
        for (label f : edgeFaces[static_cast<std::size_t>(e)])
            if (!upToDate[static_cast<std::size_t>(f)] && f >= nIF && splitFace(f))
                upToDate[static_cast<std::size_t>(f)] = 1;
    for (label e : addedEdgeOrder)
        for (label f : edgeFaces[static_cast<std::size_t>(e)])
            if (!upToDate[static_cast<std::size_t>(f)]) {
                faces[static_cast<std::size_t>(f)].v = addEdgeCuts(f);
                upToDate[static_cast<std::size_t>(f)] = 1;
            }
}

}  // namespace

int runModifyMesh(const std::vector<std::string>& argv) {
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
                std::cout << "Usage: vela modifyMesh [-case <dir>] [-overwrite]\n"
                             "Split cells into pyramids around given points (system/modifyMeshDict), as\n"
                             "OpenFOAM's modifyMesh does.\n";
                return 0;
            } else {
                io::refuse(kTool, "option " + s);
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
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
        if (!fs::exists(fs::path(pmDir) / "points")) io::refuse(kTool, "points in another instance than the faces");
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, p.type + " patch " + p.name);
        for (const auto* zs : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
            if (!zs->empty()) io::refuse(kTool, "meshes with zones");

        os << "Reading modifyMeshDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "modifyMeshDict").string(), po);
        const std::vector<Pair> pointsToMove = readPairs(dict, "pointsToMove");
        const std::vector<Pair> edgesToSplit = readPairs(dict, "edgesToSplit");
        const std::vector<Pair> facesToTriangulate = readPairs(dict, "facesToTriangulate");
        const bool cutBoundary = !pointsToMove.empty() || !edgesToSplit.empty() || !facesToTriangulate.empty();
        const std::vector<Pair> edgesToCollapse = readPairs(dict, "edgesToCollapse");
        const bool collapseEdge = !edgesToCollapse.empty();
        const std::vector<Pair> cellsToPyramidise = readPairs(dict, "cellsToSplit");
        const bool cellsToSplit = !cellsToPyramidise.empty();
        os << "Read from modifyMeshDict\n"
           << "  Boundary cutting module:\n"
           << "    points to move      :" << pointsToMove.size() << "\n"
           << "    edges to split      :" << edgesToSplit.size() << "\n"
           << "    faces to triangulate:" << facesToTriangulate.size() << "\n"
           << "  Cell splitting module:\n"
           << "    cells to split      :" << cellsToPyramidise.size() << "\n"
           << "  Edge collapsing module:\n"
           << "    edges to collapse   :" << edgesToCollapse.size() << "\n\n";
        if ((cutBoundary && collapseEdge) || (cutBoundary && cellsToSplit) || (collapseEdge && cellsToSplit))
            throw std::runtime_error(
                "Used more than one mesh modifying module (boundary cutting, cell splitting, edge collapsing)\n"
                "Please do them in separate passes.");

        const label nIF = mesh.nInternalFaces(), nF = mesh.nFaces();
        auto faceOf = [&](label f) {
            std::vector<label> v(static_cast<std::size_t>(mesh.faceSize(f)));
            for (label i = 0; i < mesh.faceSize(f); ++i) v[static_cast<std::size_t>(i)] = mesh.face(f)[i];
            return v;
        };
        std::vector<std::vector<label> > bFaces;
        for (label f = nIF; f < nF; ++f) bFaces.push_back(faceOf(f));
        const PrimitivePatch pp(bFaces);
        auto P = [&](label p) { return toVec(pts[static_cast<std::size_t>(p)]); };

        MeshEdges medges;
        bool haveEdges = false;
        auto meshEdgeOf = [&](label a, label b) {
            if (!haveEdges) {
                medges = meshEdges(mesh);
                haveEdges = true;
            }
            const auto& fe = medges.faceEdges;
            (void)fe;
            const label lo = std::min(a, b), hi = std::max(a, b);
            for (std::size_t e = 0; e < medges.edges.size(); ++e)
                if (medges.edges[e][0] == lo && medges.edges[e][1] == hi) return static_cast<label>(e);
            throw std::runtime_error("internal: no mesh edge");
        };
        auto edgeLine = [&](label e) {
            return '(' + vecText(P(medges.edges[static_cast<std::size_t>(e)][0])) + ' ' +
                   vecText(P(medges.edges[static_cast<std::size_t>(e)][1])) + ')';
        };

        auto findPoint = [&](const Vec3& near) -> label {
            double minD = kGreat, almostD = kGreat;
            label minI = -1, almostI = -1;
            for (label p : pp.meshPoints) {
                const double d = magSqr(near - P(p));
                if (d < minD) {
                    almostD = minD;
                    almostI = minI;
                    minD = d;
                    minI = p;
                } else if (d < almostD) {
                    almostD = d;
                    almostI = p;
                }
            }
            if (minI < 0 || almostI < 0) io::refuse(kTool, "a mesh with fewer than two boundary points");
            os << "Found to point " << vecText(near) << "\n    nearest point      : " << minI << " distance "
               << std::sqrt(minD) << " at " << vecText(P(minI)) << "\n    next nearest point : " << almostI
               << " distance " << std::sqrt(almostD) << " at " << vecText(P(almostI)) << "\n";
            if (almostD < 4 * minD) {
                os << "Next nearest too close to nearest. Aborting\n";
                return -1;
            }
            return minI;
        };
        auto findEdge = [&](const Vec3& near) -> label {
            double minD = kGreat, almostD = kGreat;
            label minI = -1, almostI = -1;
            for (const auto& e : pp.edges) {
                double d;
                const label a = pp.meshPoints[static_cast<std::size_t>(e[0])];
                const label b = pp.meshPoints[static_cast<std::size_t>(e[1])];
                if (!edgeFoot(P(a), P(b), near, d)) continue;
                if (d < minD) {
                    almostD = minD;
                    almostI = minI;
                    minD = d;
                    minI = meshEdgeOf(a, b);
                } else if (d < almostD) {
                    almostD = d;
                    almostI = meshEdgeOf(a, b);
                }
            }
            if (minI == -1) {
                os << "Did not find edge close to point " << vecText(near) << "\n";
                return -1;
            }
            if (almostI == -1)
                io::refuse(kTool, "a location near only one boundary edge (OpenFOAM reads past its edges)");
            os << "Found to point " << vecText(near) << "\n    nearest edge      : " << minI << " distance " << minD
               << " endpoints " << edgeLine(minI) << "\n    next nearest edge : " << almostI << " distance " << almostD
               << " endpoints " << edgeLine(almostI) << "\n\n";
            if (almostD < 2 * minD) {
                os << "Next nearest too close to nearest. Aborting\n";
                return -1;
            }
            return minI;
        };
        std::vector<PPoint> faceCentres;
        auto faceCentre = [&](label f) {
            PPoint c, a;
            meshFaceCentreArea(faceOf(f), pts, c, a);
            return toVec(c);
        };
        (void)faceCentres;
        auto findFace = [&](const Vec3& near) -> label {
            double minD = kGreat, almostD = kGreat;
            label minI = -1, almostI = -1;
            for (std::size_t i = 0; i < bFaces.size(); ++i) {
                double d;
                if (!faceNearest(bFaces[i], pts, near, d)) continue;
                if (d < minD) {
                    almostD = minD;
                    almostI = minI;
                    minD = d;
                    minI = static_cast<label>(i) + nIF;
                } else if (d < almostD) {
                    almostD = d;
                    almostI = static_cast<label>(i) + nIF;
                }
            }
            if (minI == -1) {
                os << "Did not find face close to point " << vecText(near) << "\n";
                return -1;
            }
            if (almostI == -1)
                io::refuse(kTool, "a location over only one boundary face (OpenFOAM reads past its faces)");
            os << "Found to point " << vecText(near) << "\n    nearest face      : " << minI << " distance " << minD
               << " to face centre " << vecText(faceCentre(minI)) << "\n    next nearest face : " << almostI
               << " distance " << almostD << " to face centre " << vecText(faceCentre(almostI)) << "\n\n";
            if (almostD < 2 * minD) {
                os << "Next nearest too close to nearest. Aborting\n";
                return -1;
            }
            return minI;
        };

        // Cells: faces (owned, then neighboured, ascending) and points.
        std::vector<std::vector<label> > cellFaces(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < nF; ++f)
            cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < nIF; ++f)
            cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        bool haveGeo = false;
        MeshGeometry geo;
        auto findCell = [&](const Vec3& near) -> label {
            if (!haveGeo) {
                geo = computeGeometry(mesh);
                haveGeo = true;
            }
            // The cell whose faces all have the location strictly on their
            // inner side; a location on or near a face is refused.
            label found = -1;
            for (label c = 0; c < mesh.nCells; ++c) {
                bool inside = true, close = false;
                for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                    PPoint fc, fa;
                    meshFaceCentreArea(faceOf(f), pts, fc, fa);
                    Vec3 n = toVec(fa);
                    if (mesh.owner[static_cast<std::size_t>(f)] != c) n = -1.0 * n;
                    const double s = dot(near - toVec(fc), n);
                    const double scale = mag(n) * std::sqrt(mag(n));
                    if (std::fabs(s) <= 1e-8 * scale) close = true;
                    if (s > 0) inside = false;
                }
                if (close && inside) io::refuse(kTool, "a cell location on a cell face (" + vecText(near) + ")");
                if (inside) {
                    if (found >= 0) io::refuse(kTool, "a cell location inside two cells (" + vecText(near) + ")");
                    found = c;
                }
            }
            if (found < 0) return -1;
            const Vec3 cc = geo.cellCentres[static_cast<std::size_t>(found)];
            const double distToCc = magSqr(near - cc);
            std::set<label> cps;
            for (label f : cellFaces[static_cast<std::size_t>(found)])
                for (label i = 0; i < mesh.faceSize(f); ++i) cps.insert(mesh.face(f)[i]);
            label minI = -1;
            double minD = kGreat;
            for (label p : cps) {
                const double d = magSqr(near - P(p));
                if (d < minD) {
                    minD = d;
                    minI = p;
                }
            }
            os << "Found to point " << vecText(near) << "\n    nearest cell       : " << found << " distance "
               << std::sqrt(distToCc) << " to cell centre " << vecText(cc) << "\n    nearest mesh point : " << minI
               << " distance " << std::sqrt(minD) << " to " << vecText(P(minI)) << "\n\n";
            if (minD < 4 * distToCc) {
                os << "Mesh point too close to nearest cell centre. Aborting\n";
                return -1;
            }
            return found;
        };

        bool validInputs = true;
        os << "\nLooking up points to move ...\n\n";
        std::vector<label> movedPoints;
        std::vector<Vec3> movedPos;
        for (const Pair& pr : pointsToMove) {
            const label p = findPoint(pr[0]);
            if (p == -1 || std::find(movedPoints.begin(), movedPoints.end(), p) != movedPoints.end()) {
                os << "Could not insert mesh point " << p << " for input point " << vecText(pr[0])
                   << "\nPerhaps the point is already marked for moving?\n";
                validInputs = false;
            } else {
                movedPoints.push_back(p);
                movedPos.push_back(pr[1]);
            }
        }
        os << "\nLooking up edges to split ...\n\n";
        std::vector<label> cutEdges;
        std::vector<Vec3> cutPos;
        for (const Pair& pr : edgesToSplit) {
            const label e = findEdge(pr[0]);
            if (e == -1 || std::find(cutEdges.begin(), cutEdges.end(), e) != cutEdges.end()) {
                os << "Could not insert mesh edge " << e << " for input point " << vecText(pr[0])
                   << "\nPerhaps the edge is already marked for cutting?\n";
                validInputs = false;
            } else {
                cutEdges.push_back(e);
                cutPos.push_back(pr[1]);
            }
        }
        os << "\nLooking up faces to triangulate ...\n\n";
        std::vector<label> triFaces;
        std::vector<Vec3> triPos;
        for (const Pair& pr : facesToTriangulate) {
            const label f = findFace(pr[0]);
            if (f == -1 || std::find(triFaces.begin(), triFaces.end(), f) != triFaces.end()) {
                os << "Could not insert mesh face " << f << " for input point " << vecText(pr[0])
                   << "\nPerhaps the face is already marked for splitting?\n";
                validInputs = false;
            } else {
                triFaces.push_back(f);
                triPos.push_back(pr[1]);
            }
        }
        os << "\nLooking up cells to convert to pyramids around cell centre ...\n\n";
        std::vector<label> splitCells;
        std::map<label, Vec3> cellToPyr;
        for (const Pair& pr : cellsToPyramidise) {
            const label c = findCell(pr[0]);
            if (c == -1 || cellToPyr.count(c)) {
                os << "Could not insert mesh cell " << c << " for input point " << vecText(pr[0])
                   << "\nPerhaps the cell is already marked for splitting?\n";
                validInputs = false;
            } else {
                cellToPyr[c] = pr[1];
                splitCells.push_back(c);
            }
        }
        os << "\nLooking up edges to collapse ...\n\n";
        std::vector<label> collapseEdges;
        for (const Pair& pr : edgesToCollapse) {
            const label e = findEdge(pr[0]);
            if (e == -1 || std::find(collapseEdges.begin(), collapseEdges.end(), e) != collapseEdges.end()) {
                os << "Could not insert mesh edge " << e << " for input point " << vecText(pr[0])
                   << "\nPerhaps the edge is already marked for collaping?\n";
                validInputs = false;
            } else {
                collapseEdges.push_back(e);
            }
        }

        if (!validInputs) {
            os << "\nThere was a problem in one of the inputs in the dictionary. Not modifying mesh.\n";
            os << "\nEnd\n\n";
            return 0;
        }

        // ---- topology change --------------------------------------------------
        std::vector<TopoFace> faces(static_cast<std::size_t>(nF));
        std::vector<label> patchOf(static_cast<std::size_t>(nF), -1);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label i = 0; i < mesh.patches[p].size; ++i)
                patchOf[static_cast<std::size_t>(mesh.patches[p].start + i)] = static_cast<label>(p);
        for (label f = 0; f < nF; ++f) {
            TopoFace& t = faces[static_cast<std::size_t>(f)];
            t.v = faceOf(f);
            t.own = mesh.owner[static_cast<std::size_t>(f)];
            t.nei = f < nIF ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
            t.patch = patchOf[static_cast<std::size_t>(f)];
            t.master = f;
        }
        PolyMesh ext = mesh;
        TopoResult r;
        if (!collapseEdges.empty()) {
            os << "\nAll input edges located. Modifying mesh.\n";
            if (!haveEdges) {
                medges = meshEdges(mesh);
                haveEdges = true;
            }
            std::vector<char> collapse(medges.edges.size(), 0);
            std::map<label, Vec3> loc;
            std::map<label, Vec3> target;
            for (std::size_t i = 0; i < edgesToCollapse.size(); ++i)
                if (!target.count(collapseEdges[i])) target[collapseEdges[i]] = edgesToCollapse[i][1];
            // Map<point> iteration order.
            for (label e : labelHashSetOrder(collapseEdges, static_cast<label>(edgesToCollapse.size()))) {
                const auto& ed = medges.edges[static_cast<std::size_t>(e)];
                collapse[static_cast<std::size_t>(e)] = 1;
                loc[ed[1]] = mesh.points[static_cast<std::size_t>(ed[0])];
                ext.points[static_cast<std::size_t>(ed[0])] = target.at(e);
            }
            r.mesh = collapseGivenEdges(ext, loc, collapse, 0, kTool);
        } else if (!cellToPyr.empty()) {
            os << "\nAll input cells located. Modifying mesh.\n";
            // Map<point> iteration order (HashTable sized for the entries).
            const std::vector<label> order =
                labelHashSetOrder(splitCells, static_cast<label>(cellsToPyramidise.size()));
            std::map<label, label> midPoint;
            for (label c : order) {
                midPoint[c] = ext.nPoints();
                ext.points.push_back(cellToPyr.at(c));
            }
            std::map<label, std::vector<label> > cellToCells;
            for (label c : order) {
                const auto& cf = cellFaces[static_cast<std::size_t>(c)];
                std::vector<label> nc(cf.size());
                nc[0] = c;
                for (std::size_t i = 1; i < cf.size(); ++i) nc[i] = ext.nCells++;
                cellToCells[c] = nc;
            }
            if (!haveEdges) {
                medges = meshEdges(mesh);
                haveEdges = true;
            }
            const std::vector<std::vector<label> > cEdges = cellEdges(mesh, medges);
            // edgeFaces ascending.
            std::vector<std::vector<label> > edgeFaces(medges.edges.size());
            for (label f = 0; f < nF; ++f)
                for (label e : medges.faceEdges[static_cast<std::size_t>(f)])
                    edgeFaces[static_cast<std::size_t>(e)].push_back(f);
            auto posIn = [](const std::vector<label>& v, label x) {
                return static_cast<std::size_t>(std::find(v.begin(), v.end(), x) - v.begin());
            };
            for (label c : order) {
                const label mid = midPoint.at(c);
                const auto& cf = cellFaces[static_cast<std::size_t>(c)];
                const auto& newCells = cellToCells.at(c);
                for (label edgeI : cEdges[static_cast<std::size_t>(c)]) {
                    const auto& e = medges.edges[static_cast<std::size_t>(edgeI)];
                    label face0 = -1, face1 = -1;
                    for (label f : edgeFaces[static_cast<std::size_t>(edgeI)]) {
                        if (std::find(cf.begin(), cf.end(), f) == cf.end()) continue;
                        if (face0 == -1) {
                            face0 = f;
                        } else {
                            face1 = f;
                            break;
                        }
                    }
                    if (face0 < 0 || face1 < 0) throw std::runtime_error("internal: edge without two cell faces");
                    const label cell0 = newCells[posIn(cf, face0)], cell1 = newCells[posIn(cf, face1)];
                    const label fRef = cell0 < cell1 ? face0 : face1;
                    const std::vector<label> fv = faceOf(fRef);
                    const std::size_t idx = posIn(fv, e[0]);
                    const bool inOrder = fv[(idx + 1) % fv.size()] == e[1];
                    TopoFace t;
                    if (inOrder == (mesh.owner[static_cast<std::size_t>(fRef)] == c))
                        t.v = {e[1], e[0], mid};
                    else
                        t.v = {e[0], e[1], mid};
                    t.own = std::min(cell0, cell1);
                    t.nei = std::max(cell0, cell1);
                    t.master = face0;
                    faces.push_back(t);
                }
            }
            auto newOwner = [&](label f) {
                const label old = mesh.owner[static_cast<std::size_t>(f)];
                const auto it = cellToCells.find(old);
                if (it == cellToCells.end()) return old;
                return it->second[posIn(cellFaces[static_cast<std::size_t>(old)], f)];
            };
            auto newNeighbour = [&](label f) {
                const label old = mesh.neighbour[static_cast<std::size_t>(f)];
                const auto it = cellToCells.find(old);
                if (it == cellToCells.end()) return old;
                return it->second[posIn(cellFaces[static_cast<std::size_t>(old)], f)];
            };
            std::vector<char> touched(static_cast<std::size_t>(nF), 0);
            for (label c : order)
                for (label f : cellFaces[static_cast<std::size_t>(c)]) touched[static_cast<std::size_t>(f)] = 1;
            for (label f = 0; f < nF; ++f) {
                if (!touched[static_cast<std::size_t>(f)]) continue;
                TopoFace& t = faces[static_cast<std::size_t>(f)];
                if (f < nIF) {
                    const label o = newOwner(f), n = newNeighbour(f);
                    if (o < n) {
                        t.own = o;
                        t.nei = n;
                    } else {
                        // face::reverseFace: first point kept, rest reversed.
                        std::reverse(t.v.begin() + 1, t.v.end());
                        t.own = n;
                        t.nei = o;
                    }
                } else {
                    t.own = newOwner(f);
                }
            }
        } else {
            os << "\nAll input points located. Modifying mesh.\n";
            boundaryCut(mesh, ext, faces, movedPoints, movedPos, pointsToMove.size(), cutEdges, cutPos,
                        edgesToSplit.size(), triFaces, triPos, facesToTriangulate.size(), os);
        }
        if (collapseEdges.empty()) {
            const std::vector<char> cellRemoved(static_cast<std::size_t>(ext.nCells), 0);
            const std::vector<char> pointRemoved(ext.points.size(), 0);
            r = changeMesh(ext, faces, cellRemoved, pointRemoved);
        }

        const std::string timeName = overwrite ? start.name : io::timeName(start.value + control.deltaT, control);
        const std::string meshInst = overwrite ? inst : timeName;
        const fs::path outDir = root / meshInst / "polyMesh";
        const std::string location = meshInst + "/polyMesh";
        os << "Writing modified mesh to time " << timeName << "\n";
        fs::create_directories(outDir);
        io::MeshExtras ox = extras;
        io::writePolyMesh(r.mesh, outDir.string(), wo, &ox, location);
        io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        std::error_code ec;
        fs::remove_all(outDir / "sets", ec);
        os << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela modifyMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
