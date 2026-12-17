// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela snappyRefineMesh`: OpenFOAM v1912's snappyRefineMesh. While the
// shortest mesh edge is longer than minEdgeLen, the cells are classified
// against a closed surface (cut, inside, outside: cellSets written each
// round), the cut cells (widened by the splitLevel rule) are refined the
// way multiDirRefinement does it (hexahedra by hexRef8, other cells by the
// hexCellLooper/meshCutter, one direction after the other), and the
// refinement level of every cell is kept. The mesh and refinementLevel
// are written to the start time at the end.
//
// Refused: nCutLayers > 0 (mesh subsetting), curvature selection
// (curvatureDistance > 0 once the edges are short enough), selectHanging,
// writeMesh, 2-D motion (constant/motionProperties), geometricCut for
// non-hexahedra, coupled patches, zones, and loops that OpenFOAM only
// fits in further iterations.
#include "vela/utilities/snappy_refine_mesh.hpp"

#include <iostream>
#include <string>
#include <vector>

#ifndef VELA_SINGLE_PRECISION
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

#include "field_files.hpp"
#include "hex_refinement_faces.hpp"
#include "mesh_cutter.hpp"
#include "mesh_edges.hpp"
#include "surface_cell_classification.hpp"
#include "topo_change.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/hex_refinement.hpp"
#endif
#include "vela/io/notices.hpp"

namespace vela::utilities {

#ifdef VELA_SINGLE_PRECISION
int runSnappyRefineMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela snappyRefineMesh):\nunsupported [snappyRefineMesh]: single-precision "
                 "builds (VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "snappyRefineMesh";

// The iteration order of an OpenFOAM labelHashSet: power-of-two buckets
// (at least 8), key & (size-1), newest first in a bucket; doubled when
// more than 0.8 full, which reverses each bucket's run.
class HashOrder {
public:
    explicit HashOrder(label requested) {
        std::size_t c = 8;
        while (c < static_cast<std::size_t>(std::max<label>(requested, 0))) c *= 2;
        buckets_.resize(c);
    }
    bool insert(label k) {
        if (!seen_.insert(k).second) return false;
        auto& b = buckets_[static_cast<std::size_t>(k) & (buckets_.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen_.size()) / static_cast<double>(buckets_.size()) > 0.8) {
            std::vector<std::vector<label> > nb(2 * buckets_.size());
            for (const auto& ob : buckets_)
                for (label x : ob) {
                    auto& t = nb[static_cast<std::size_t>(x) & (nb.size() - 1)];
                    t.insert(t.begin(), x);
                }
            buckets_ = std::move(nb);
        }
        return true;
    }
    bool found(label k) const { return seen_.count(k) > 0; }
    std::size_t size() const { return seen_.size(); }
    std::vector<label> order() const {
        std::vector<label> out;
        out.reserve(seen_.size());
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    std::vector<std::vector<label> > buckets_;
    std::unordered_set<label> seen_;
};

std::string vecText(const Vec3& v, int precision) {
    std::ostringstream o;
    o.precision(precision);
    o << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
    return o.str();
}

// getEdgeStats: bounding box, edge counts per axis; the shortest edge.
double edgeStats(const PolyMesh& m, int precision) {
    const MeshEdges me = meshEdges(m);
    constexpr double great = 1e15, edgeTol = 1e-3;
    long n[3] = {0, 0, 0};
    double mn[4] = {great, great, great, great}, mx[4] = {-great, -great, -great, -great};
    for (const auto& e : me.edges) {
        const Vec3& p0 = m.points[static_cast<std::size_t>(e[0])];
        const Vec3& p1 = m.points[static_cast<std::size_t>(e[1])];
        double d[3] = {static_cast<double>(p1.x) - p0.x, static_cast<double>(p1.y) - p0.y,
                       static_cast<double>(p1.z) - p0.z};
        const double mag = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        for (double& c : d) c /= mag;
        int k = 3;
        for (int a = 0; a < 3; ++a)
            if (std::abs(d[a]) > 1 - edgeTol) {
                k = a;
                break;
            }
        if (k < 3) ++n[k];
        mn[k] = std::min(mn[k], mag);
        mx[k] = std::max(mx[k], mag);
    }
    Vec3 lo{1e150, 1e150, 1e150}, hi{-1e150, -1e150, -1e150};
    for (const Vec3& p : m.points) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    std::ostringstream os;
    os.precision(precision);
    const long nOther = static_cast<long>(me.edges.size()) - n[0] - n[1] - n[2];
    os << "Mesh bounding box:" << vecText(lo, precision) << ' ' << vecText(hi, precision) << "\n\n"
       << "Mesh edge statistics:\n";
    const char* names[3] = {"x", "y", "z"};
    for (int a = 0; a < 3; ++a)
        os << "    " << names[a] << " aligned :  number:" << n[a] << "\tminLen:" << mn[a] << "\tmaxLen:" << mx[a]
           << "\n";
    os << "    other     :  number:" << nOther << "\tminLen:" << mn[3] << "\tmaxLen:" << mx[3] << "\n\n";
    std::cout << os.str();
    return std::min({mn[0], mn[1], mn[2], mn[3]});
}

// cellCells: per cell its neighbours in internal-face order.
std::vector<std::vector<label> > cellCells(const PolyMesh& m) {
    std::vector<std::vector<label> > cc(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const label o = m.owner[static_cast<std::size_t>(f)], n = m.neighbour[static_cast<std::size_t>(f)];
        cc[static_cast<std::size_t>(o)].push_back(n);
        cc[static_cast<std::size_t>(n)].push_back(o);
    }
    return cc;
}

// cellShape model hex: six quadrilaterals on eight points, twelve edges.
bool isHex(const PolyMesh& m, const std::vector<std::vector<label> >& cellFaces, label c) {
    const auto& cf = cellFaces[static_cast<std::size_t>(c)];
    if (cf.size() != 6) return false;
    std::vector<label> pts;
    std::vector<std::uint64_t> edges;
    for (label f : cf) {
        if (m.faceSize(f) != 4) return false;
        for (label i = 0; i < 4; ++i) {
            pts.push_back(m.face(f)[i]);
            edges.push_back(edgeKey(m.face(f)[i], m.face(f)[(i + 1) % 4]));
        }
    }
    std::sort(pts.begin(), pts.end());
    std::sort(edges.begin(), edges.end());
    return std::unique(pts.begin(), pts.end()) - pts.begin() == 8 &&
           std::unique(edges.begin(), edges.end()) - edges.begin() == 12;
}

// multiDirRefinement::refineHex8 (all levels 0): `mesh` is replaced by the
// refined mesh; `origin` (per cell, the cell it comes from) is mapped.
void refineHexes(PolyMesh& mesh, const std::vector<label>& hexCells, std::vector<label>& origin) {
    auto hex = std::make_unique<HexRefinement>(mesh, true);
    hex->setOneShot(true);
    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
    for (label c : hexCells) flags[static_cast<std::size_t>(c)] = 1;
    hex->consistentRefinement(flags);
    std::size_t nFlag = 0;
    for (char f : flags) nFlag += f ? 1 : 0;
    if (nFlag != hexCells.size()) throw std::runtime_error("Resulting mesh would not satisfy 2:1 ratio");
    std::vector<label> refine = hexCells;
    std::sort(refine.begin(), refine.end());
    HexRefinementMap map;
    {
        const MeshGeometry g = computeGeometry(hex->mesh());
        map = hex->refine(refine, g.cellCentres, g.faceCentres);
    }
    PolyMesh out = hex->takeMesh();
    hex.reset();
    orderHexRefinementFaces(mesh, std::vector<label>(static_cast<std::size_t>(mesh.nPoints()), 0),
                            std::vector<label>(static_cast<std::size_t>(mesh.nCells), 0), refine, out);
    for (label c = 0; c < mesh.nCells; ++c)
        if (map.cellMap[static_cast<std::size_t>(c)] != c)
            throw std::logic_error("snappyRefineMesh: hexRef8 renumbered an old cell");
    std::vector<label> o(static_cast<std::size_t>(out.nCells));
    for (label c = 0; c < out.nCells; ++c)
        o[static_cast<std::size_t>(c)] = origin[static_cast<std::size_t>(map.cellMap[static_cast<std::size_t>(c)])];
    origin = std::move(o);
    mesh = std::move(out);
}

// One refinementIterator round in direction `dir` over `cells` (in this
// order): the cells' loops (hexCellLooper) and meshCutter. Returns, per
// listed cell, the cell split off it.
std::vector<label> cutPass(PolyMesh& mesh, const std::vector<label>& cells, const Vec3& dir,
                           std::vector<label>& origin) {
    cutter::CutResult cut;
    try {
        cut = cutter::cutCells(mesh, computeGeometry(mesh).cellCentres, cells, dir);
    } catch (const std::runtime_error& e) {
        io::refuse(kTool, std::string("a refinement OpenFOAM finishes in further iterations (") + e.what() + ")");
    }
    const label nC = mesh.nCells;
    std::vector<label> child(static_cast<std::size_t>(nC), -1);
    for (std::size_t i = 0; i < cut.addedCellMaster.size(); ++i)
        child[static_cast<std::size_t>(cut.addedCellMaster[i])] = nC + static_cast<label>(i);
    std::vector<label> added;
    for (label c : cells) {
        if (child[static_cast<std::size_t>(c)] < 0)
            io::refuse(kTool, "cell " + std::to_string(c) +
                                  " without a cutting loop (OpenFOAM tries it again in a further iteration)");
        added.push_back(child[static_cast<std::size_t>(c)]);
    }
    PolyMesh ext = mesh;
    for (const Vec3& q : cut.newPoints) ext.points.push_back(q);
    ext.nCells = nC + static_cast<label>(cut.addedCellMaster.size());
    std::vector<TopoFace> tf(cut.faces.size());
    for (std::size_t i = 0; i < cut.faces.size(); ++i) {
        const auto& cf = cut.faces[i];
        tf[i].v = cf.v;
        tf[i].own = cf.own;
        tf[i].nei = cf.nei;
        tf[i].patch = cf.patch;
        tf[i].master = cf.master;
    }
    TopoResult r = changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                              std::vector<char>(ext.points.size(), 0));
    for (label c = 0; c < r.mesh.nCells; ++c) {
        const label o = r.cellMap[static_cast<std::size_t>(c)];
        if (c < nC && o != c) throw std::logic_error("snappyRefineMesh: the cut renumbered an old cell");
    }
    origin.resize(static_cast<std::size_t>(r.mesh.nCells));
    for (std::size_t i = 0; i < cut.addedCellMaster.size(); ++i)
        origin[static_cast<std::size_t>(nC) + i] = origin[static_cast<std::size_t>(cut.addedCellMaster[i])];
    mesh = std::move(r.mesh);
    return added;
}

struct RefineSettings {
    bool hexPath = false;  // useHexTopology with three directions
    bool geometric = false;
    std::vector<Vec3> dirs;  // looper directions, in OpenFOAM's order
    Vec3 normal, tan1, tan2;
};

// doRefinement: multiDirRefinement of `refCells` (in this order), then the
// refinement level of every cell that came from a refined cell is one up.
void doRefinement(PolyMesh& mesh, const RefineSettings& rs, const std::vector<label>& refCells,
                  std::vector<label>& refLevel, int precision) {
    const label nOld = mesh.nCells;
    std::vector<label> origin(static_cast<std::size_t>(nOld));
    for (label c = 0; c < nOld; ++c) origin[static_cast<std::size_t>(c)] = c;
    std::vector<label> cellLabels = refCells;
    if (rs.hexPath) {
        std::vector<std::vector<label> > cellFaces(static_cast<std::size_t>(nOld));
        for (label f = 0; f < mesh.nFaces(); ++f)
            cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < mesh.nInternalFaces(); ++f)
            cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        // splitOffHex: the hexahedra go to hexRef8, the rest stay in order.
        std::vector<label> hexCells, rest;
        for (label c : cellLabels) (isHex(mesh, cellFaces, c) ? hexCells : rest).push_back(c);
        cellLabels = std::move(rest);
        if (!hexCells.empty()) refineHexes(mesh, hexCells, origin);
    }
    if (!cellLabels.empty()) {
        std::cout << "Global Coordinate system:\n     normal : " << vecText(rs.normal, precision)
                  << "\n     tan1   : " << vecText(rs.tan1, precision)
                  << "\n     tan2   : " << vecText(rs.tan2, precision) << "\n\n";
        if (rs.geometric) io::refuse(kTool, "geometricCut true for cells that are not hexahedra");
        for (const Vec3& d : rs.dirs) {
            const std::vector<label> added = cutPass(mesh, cellLabels, d, origin);
            // The split map (sized twice the cells) in its parents' hash
            // order gives the order the added cells are appended in.
            std::vector<label> childOf(static_cast<std::size_t>(mesh.nCells), -1);
            for (std::size_t i = 0; i < cellLabels.size(); ++i)
                childOf[static_cast<std::size_t>(cellLabels[i])] = added[i];
            HashOrder h(2 * static_cast<label>(cellLabels.size()));
            for (label c : cellLabels) h.insert(c);
            for (label c : h.order()) cellLabels.push_back(childOf[static_cast<std::size_t>(c)]);
        }
    }
    std::vector<char> refined(static_cast<std::size_t>(nOld), 0);
    for (label c : refCells) refined[static_cast<std::size_t>(c)] = 1;
    std::vector<label> level(static_cast<std::size_t>(mesh.nCells));
    for (label c = 0; c < mesh.nCells; ++c) {
        const label o = origin[static_cast<std::size_t>(c)];
        level[static_cast<std::size_t>(c)] =
            refLevel[static_cast<std::size_t>(o)] + refined[static_cast<std::size_t>(o)];
    }
    refLevel = std::move(level);
}

}  // namespace

int runSnappyRefineMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela snappyRefineMesh [-case <dir>]\n"
                             "Refine cells near to a surface (system/snappyRefineMeshDict), as OpenFOAM's\n"
                             "snappyRefineMesh does.\n";
                return 0;
            } else {
                io::refuse(kTool, "option " + s);
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const int prec = control.writePrecision;
        const StartTime start = startTimeOf(control, caseDir);
        std::ostream& os = std::cout;
        os.precision(prec);
        os << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        os << "Create polyMesh for time = " << start.name << "\n\n";
        std::string inst = "constant";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces")) inst = t.name;
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh((root / inst / "polyMesh").string(), &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type) || p.type == "wedge") io::refuse(kTool, p.type + " patch " + p.name);
        for (const auto* zs : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
            for (const io::Zone& z : *zs)
                if (!z.labels.empty()) io::refuse(kTool, "zone " + z.name + " (zones are not mapped yet)");

        // addPatch: an empty patch oldInternalFaces at index 0.
        {
            label found = -1;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == "oldInternalFaces") found = static_cast<label>(p);
            if (found < 0) {
                Patch np;
                np.name = "oldInternalFaces";
                np.type = "empty";
                np.start = mesh.nInternalFaces();
                np.size = 0;
                mesh.patches.insert(mesh.patches.begin(), np);
                io::PatchInfo pi;
                pi.name = np.name;
                pi.type = np.type;
                extras.patches.insert(extras.patches.begin(), pi);
                os << "Created patch oldInternalFaces at 0\n";
            } else {
                os << "Reusing patch oldInternalFaces at " << found << "\n";
            }
        }
        os << "Checking for motionProperties\n\n";
        if (fs::exists(root / "constant" / "motionProperties"))
            io::refuse(kTool, "constant/motionProperties (2-D motion correction)");

        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "snappyRefineMeshDict").string(), po);
        const std::string surfName = dict.get<std::string>("surface");
        const label nCutLayers = dict.get<label>("nCutLayers");
        const label cellLimit = dict.get<label>("cellLimit");
        const bool selectCut = dict.get<bool>("selectCut");
        const bool selectInside = dict.get<bool>("selectInside");
        const bool selectOutside = dict.get<bool>("selectOutside");
        const bool selectHanging = dict.get<bool>("selectHanging");
        const double minEdgeLen = dict.get<double>("minEdgeLen");
        const double maxEdgeLen = dict.get<double>("maxEdgeLen");
        (void)dict.get<double>("curvature");
        const double curvDist = dict.get<double>("curvatureDistance");
        const std::vector<Vec3> outsidePts = dict.get<std::vector<Vec3> >("outsidePoints");
        const label refinementLimit = dict.get<label>("splitLevel");
        const bool writeMesh = dict.get<bool>("writeMesh");
        os << "Cells to be used for meshing (0=false, 1=true):\n"
           << "    cells cut by surface            : " << selectCut << "\n"
           << "    cells inside of surface         : " << selectInside << "\n"
           << "    cells outside of surface        : " << selectOutside << "\n"
           << "    hanging cells                   : " << selectHanging << "\n\n";
        if (nCutLayers > 0) io::refuse(kTool, "nCutLayers > 0 (mesh subsetting)");
        if (selectHanging) io::refuse(kTool, "selectHanging true");
        if (writeMesh) io::refuse(kTool, "writeMesh true");

        // multiDirRefinement settings (read when refining).
        RefineSettings rs;
        {
            const auto words = dict.get<std::vector<std::string> >("directions");
            rs.hexPath = dict.get<bool>("useHexTopology") && words.size() == 3;
            rs.geometric = dict.get<bool>("geometricCut");
            const std::string cs = dict.get<std::string>("coordinateSystem");
            if (cs != "global") io::refuse(kTool, "coordinateSystem " + cs);
            const io::Dictionary* gc = dict.findDict("globalCoeffs");
            if (!gc) throw std::runtime_error("snappyRefineMeshDict: globalCoeffs not found");
            const auto t1 = gc->get<std::array<double, 3> >("tan1");
            const auto t2 = gc->get<std::array<double, 3> >("tan2");
            rs.tan1 = Vec3{t1[0], t1[1], t1[2]};
            rs.tan2 = Vec3{t2[0], t2[1], t2[2]};
            Vec3 n = cross(rs.tan1, rs.tan2);
            const double mn = std::sqrt(magSqr(n));
            rs.normal = mn < 1e-150 ? Vec3{} : n / mn;
            bool hasT1 = false, hasT2 = false, hasN = false;
            for (const std::string& w : words) {
                bool* flag = w == "tan1" ? &hasT1 : (w == "tan2" ? &hasT2 : (w == "normal" ? &hasN : nullptr));
                if (!flag) io::refuse(kTool, "direction " + w);
                if (*flag) io::refuse(kTool, "direction " + w + " listed twice");
                *flag = true;
            }
            if (hasN) rs.dirs.push_back(rs.normal);
            if (hasT1) rs.dirs.push_back(rs.tan1);
            if (hasT2) rs.dirs.push_back(rs.tan2);
        }

        const fs::path sp = fs::path(surfName).is_absolute() ? fs::path(surfName) : fs::current_path() / surfName;
        const TriSurfaceData surf = readTriSurface(sp.string(), kTool);
        {
            const ClassifierMesh cm(mesh);
            for (const Vec3& p : outsidePts)
                if (cm.findCell(p, kTool) == -1)
                    throw std::runtime_error("outsidePoint " + vecText(p, prec) + " is not inside any cell");
        }

        // The refinement level, read if present.
        const fs::path levelPath = root / start.name / "region0" / "refinementLevel";
        std::vector<label> refLevel(static_cast<std::size_t>(mesh.nCells), 0);
        if (fs::exists(levelPath) || fs::exists(levelPath.string() + ".gz")) {
            refLevel = io::readSetLabels(levelPath.string());
            if (static_cast<label>(refLevel.size()) != mesh.nCells)
                io::refuse(kTool, levelPath.string() + ": not sized to the cells");
        }
        {
            const label maxLevel = refLevel.empty() ? 0 : *std::max_element(refLevel.begin(), refLevel.end());
            if (maxLevel > 0)
                os << "Read existing refinement level from file \"" << absolutePath(levelPath) << "\"\n"
                   << "   min level : " << *std::min_element(refLevel.begin(), refLevel.end()) << "\n"
                   << "   max level : " << maxLevel << "\n\n";
            else
                os << "Created zero refinement level in file \"" << absolutePath(levelPath) << "\"\n\n";
        }

        bool refinedAny = false;
        double meshMinEdgeLen = edgeStats(mesh, prec);
        while (meshMinEdgeLen > minEdgeLen) {
            const label nC = mesh.nCells;
            std::vector<int> type;
            {
                const ClassifierMesh cm(mesh);
                type = classifyCells(cm, surf, outsidePts, kTool);
            }
            HashOrder inside(nC / 10), outside(nC / 10), cutCells(nC / 10), selected(nC / 10);
            for (label c = 0; c < nC; ++c) {
                const int t = type[static_cast<std::size_t>(c)];
                if (t == cellclass::CUT)
                    cutCells.insert(c);
                else if (t == cellclass::INSIDE)
                    inside.insert(c);
                else if (t == cellclass::OUTSIDE)
                    outside.insert(c);
            }
            if (selectCut)
                for (label c : cutCells.order()) selected.insert(c);
            if (selectInside)
                for (label c : inside.order()) selected.insert(c);
            if (selectOutside)
                for (label c : outside.order()) selected.insert(c);
            os << "Determined cell status:\n"
               << "    inside  :" << inside.size() << "\n"
               << "    outside :" << outside.size() << "\n"
               << "    cutCells:" << cutCells.size() << "\n"
               << "    selected:" << selected.size() << "\n\n";
            const fs::path setsDir = root / inst / "polyMesh" / "sets";
            auto writeSet = [&](const HashOrder& h, const std::string& name, const std::string& msg) {
                os << "Writing \"" << msg << "\" (" << h.size() << ") to cellSet \"" << inst << "/polyMesh/sets/"
                   << name << "\"\n";
                fs::create_directories(setsDir);
                writeCellSet(setsDir, name, h.order(), wo, inst + "/polyMesh/sets");
            };
            writeSet(inside, "inside", "inside cells");
            writeSet(outside, "outside", "outside cells");
            writeSet(cutCells, "cutCells", "cut cells");
            writeSet(selected, "selected", "selected cells");
            os << "    Selected cutCells with " << cutCells.size() << " cells\n";

            if (curvDist > 0 && meshMinEdgeLen < maxEdgeLen)
                io::refuse(kTool, "curvature selection (curvatureDistance > 0)");

            // limitRefinementLevel, until nothing is added.
            const auto cc = cellCells(mesh);
            for (label c = 0; c < nC; ++c)
                for (label nb : cc[static_cast<std::size_t>(c)])
                    if (refLevel[static_cast<std::size_t>(c)] - refLevel[static_cast<std::size_t>(nb)] >=
                        refinementLimit)
                        throw std::runtime_error("Level difference between neighbouring cells " + std::to_string(c) +
                                                 " and " + std::to_string(nb) + " greater than or equal to " +
                                                 std::to_string(refinementLimit));
            for (;;) {
                HashOrder add(static_cast<label>(cutCells.size()));
                for (label c : cutCells.order())
                    for (label nb : cc[static_cast<std::size_t>(c)])
                        if (!cutCells.found(nb) &&
                            refLevel[static_cast<std::size_t>(c)] + 1 - refLevel[static_cast<std::size_t>(nb)] >=
                                refinementLimit)
                            add.insert(nb);
                if (add.size() == 0) {
                    os << "Added no additional cells to satisfy 1:" << refinementLimit << " refinement level\n";
                    break;
                }
                os << "Added an additional " << add.size() << " cells to satisfy 1:" << refinementLimit
                   << " refinement level\n";
                for (label c : add.order()) cutCells.insert(c);
            }
            os << "    Current cells           : " << nC << "\n"
               << "    Selected for refinement :" << cutCells.size() << "\n\n";
            if (cutCells.size() == 0) {
                os << "Stopping refining since 0 cells selected to be refined ...\n\n";
                break;
            }
            if (static_cast<double>(nC) + 8.0 * static_cast<double>(cutCells.size()) > static_cast<double>(cellLimit)) {
                os << "Stopping refining since cell limit reached ...\n"
                   << "Would refine from " << nC << " to " << nC + 8 * static_cast<label>(cutCells.size())
                   << " cells.\n\n";
                break;
            }
            doRefinement(mesh, rs, cutCells.order(), refLevel, prec);
            os << "    After refinement:" << mesh.nCells << "\n\n";
            inst = start.name;
            refinedAny = true;
            meshMinEdgeLen = edgeStats(mesh, prec);
        }

        os << "Writing refined mesh to time " << start.name << "\n\n";
        io::WriteOptions mo = wo;
        mo.precision = std::max(10, prec);
        const fs::path outDir = root / inst / "polyMesh";
        const std::string location = inst + "/polyMesh";
        // (A mesh that was not changed is not written again.)
        if (refinedAny) {
            io::writePolyMesh(mesh, outDir.string(), mo, &extras, location);
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        }
        {
            fs::create_directories(levelPath.parent_path());
            std::string text = io::fileHeader("labelList", start.name + "/region0", "refinementLevel", mo);
            if (!mo.binary && refLevel.size() > 1 &&
                std::all_of(refLevel.begin(), refLevel.end(), [&](label x) { return x == refLevel[0]; }))
                text += std::to_string(refLevel.size()) + "{" + std::to_string(refLevel[0]) + "}\n";  // uniform list
            else
                io::appendLabelList(text, refLevel.data(), refLevel.size(), mo);
            text += io::fileFooter();
            io::writeFileContents(levelPath.string(), text, mo.compress);
        }
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela snappyRefineMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
