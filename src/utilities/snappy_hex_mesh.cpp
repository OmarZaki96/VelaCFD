// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela snappyHexMesh`: OpenFOAM v1912's snappyHexMesh, first stage:
// castellation driven by refinement regions (refinementRegions with
// searchable box/sphere/cylinder shapes, modes inside and outside) on a
// hexahedral background mesh, as in the compartmentFire tutorial:
//  - shell refinement iterations: cells whose centre is in a shell of a
//    higher level are refined, extended by hexRef8::consistentSlowRefinement
//    (an emulation of its FaceCellWave, nCellsBetweenLevels buffer layers);
//    refinement numbers the mesh as OpenFOAM's polyTopoChange does (the
//    HexRefinement engine);
//  - dangling-cell refinement (hexes with 5 or 6 refined faces);
//  - existing zones are carried through (a new face keeps the zone and
//    flip of the face it was split from), faceZones get the
//    <zone>/<zone>_slave patches, which are removed again with every other
//    patch that has no faces;
//  - the final mesh check (motionSmoother::checkMesh with
//    meshQualityControls) writes the faceSet wrongFaces;
//  - writes cellLevel, pointLevel, level0Edge and surfaceIndex.
// The log follows OpenFOAM's (cpu times aside).
// Refused for now: refinementSurfaces, features, snapping and layer
// addition, directional shells,
// triSurface geometry, meshes already refined, coupled patches, meshes
// with disconnected parts, faceZones other than internal ones.
#include "vela/utilities/snappy_hex_mesh.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#ifndef VELA_SINGLE_PRECISION
#include "foam_constants.hpp"
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#endif
#include "../functionObjects/vtk_xml.hpp"
#include "hex_refinement_faces.hpp"
#include "mesh_cutter.hpp"
#include "mesh_quality.hpp"
#include "primitive_patch.hpp"
#include "topo_change.hpp"
#include "tracking13.hpp"
#include "tri_surface_io.hpp"
#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/geometry_kernels.hpp"
#include "vela/mesh/hex_refinement.hpp"
#include "vela/solvers/laplacian_motion.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

#ifdef VELA_SINGLE_PRECISION

// snappyHexMesh reproduces OpenFOAM's double-precision geometry (surface
// searches, snapping, quality checks) bit for bit; with a float scalar it
// could only approximate it, so single-precision builds refuse it.
int runSnappyHexMesh(const std::vector<std::string>&) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMesh):\n"
              << "snappyHexMesh is not supported in single-precision builds (VELA_SINGLE_PRECISION); "
                 "use a double-precision build\n";
    return 2;
}

// The same exact geometry (insideCells uses it).
std::vector<char> triSurfaceCalcInside(const TriSurfaceData&, const std::vector<Vec3>&, const char* tool) {
    io::refuse(tool, "inside/outside tests of a surface in single-precision builds (VELA_SINGLE_PRECISION)");
}

#else

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "snappyHexMesh";

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

// Info output at the controlDict's writePrecision.
struct Out {
    int precision = 6;
    std::string num(double v) const {
        std::ostringstream os;
        os.precision(precision);
        os << v;
        return os.str();
    }
    std::string vec(const Vec3& v) const { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; }
};

class CpuTimer {
public:
    // OpenFOAM's cpuTimeIncrement: seconds since the last call.
    std::string increment() {
        const auto now = std::chrono::steady_clock::now();
        const double s = std::chrono::duration<double>(now - last_).count();
        last_ = now;
        std::ostringstream os;
        os << std::setprecision(2) << s;
        return os.str();
    }
    std::string elapsed() const {
        std::ostringstream os;
        os << std::setprecision(3) << std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
        return os.str();
    }

private:
    std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now(), last_ = start_;
};

// ------------------------------------------------------------ geometry

struct Shape;
bool triSurfaceInside(const Shape& s, const Vec3& p);

struct Shape {
    std::string name, type;  // box, sphere, cylinder, triSurface
    std::string ioName;      // geometry keyword (searchableSurface IOobject name)
    Vec3 a{}, b{};           // box min/max, sphere origin, cylinder point1/point2
    double radius = 0;
    // triSurfaceMesh: triangles, their regions and the region names.
    std::vector<Vec3> tp;
    std::vector<std::array<label, 3> > tf;
    std::vector<label> treg;
    std::vector<std::string> regionNames;
    std::vector<std::string> regionUserNames;  // geometry regions { r { name n; } } ("" if unset)
    // searchableSurfaceCollection: scaled, translated copies of earlier
    // geometries (rotations other than the identity are refused).
    std::vector<Shape> sub;
    std::vector<Vec3> subScale, subOrigin;
    std::vector<label> subOffset;  // indexOffset_ (one more than sub)
    bool mergeSubRegions = false;
    double tol = 10 * fk::small();  // intersection tolerance (indexedOctree perturbTol)
    // triSurfaceSearch::tree() (nearest queries: its visiting order breaks
    // ties between equally near triangles).
    mutable octree::Tree tree;
    mutable bool treeBuilt = false;
    // triSurfaceRegionSearch::treeByRegion: one octree per region over
    // that region's triangles (in triangle order).
    mutable std::vector<octree::Tree> regionTrees;
    mutable std::vector<std::vector<label> > regionTris;
    mutable bool regionTreesBuilt = false;
    std::vector<label> levelField;  // refinementSurfaces::setMinLevelFields (-1: uncached)
    // Inside/outside of closed triangulated surfaces: unit face normals,
    // the faces of each edge and the edges of each point.
    bool closed = false;  // closedTriSurfaceMesh
    mutable bool sideBuilt = false;
    mutable bool sideClosed = false;  // every edge has two faces
    mutable std::vector<Vec3> faceNormals;
    mutable std::vector<std::array<label, 2> > edges;
    mutable std::vector<std::vector<label> > edgeFaces, pointEdges;
    mutable std::vector<std::array<label, 3> > faceEdges;
    label nRegions() const {
        return type == "triSurface" || type == "collection" ? static_cast<label>(regionNames.size()) : 1;
    }
    // searchableSurface::size()
    label size() const {
        if (type == "triSurface") return static_cast<label>(tf.size());
        if (type == "box") return 6;
        if (type == "collection") return subOffset.empty() ? 0 : subOffset.back();
        return 1;
    }
    // searchable*::getVolumeType
    bool inside(const Vec3& p) const {
        if (type == "box") {
            const double pv[3] = {p.x, p.y, p.z}, lo[3] = {a.x, a.y, a.z}, hi[3] = {b.x, b.y, b.z};
            for (int d = 0; d < 3; ++d)
                if (pv[d] < lo[d] || pv[d] > hi[d]) return false;
            return true;
        }
        if (type == "sphere") {
            const Vec3 d = p - a;
            return d.x * d.x + d.y * d.y + d.z * d.z <= radius * radius;
        }
        if (type == "triSurface") return triSurfaceInside(*this, p);
        if (type == "collection") fatal("Volume type not supported for collection.");
        // cylinder
        const Vec3 dir = b - a;
        const double magDir = std::sqrt(dir.x * dir.x + dir.y * dir.y + dir.z * dir.z);
        const Vec3 unitDir{dir.x / magDir, dir.y / magDir, dir.z / magDir};
        Vec3 v = p - a;
        const double parallel = v.x * unitDir.x + v.y * unitDir.y + v.z * unitDir.z;
        if (parallel < 0 || parallel > magDir) return false;
        v = Vec3{v.x - parallel * unitDir.x, v.y - parallel * unitDir.y, v.z - parallel * unitDir.z};
        return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z) <= radius;
    }
};

// A hit of a line with a surface (index: the triangle, 0 for analytic
// surfaces).
struct LineHit {
    bool hit = false;
    Vec3 p{};
    label index = 0;
};

Vec3 crossV(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
double dotV(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

using trigeom::triIntersect;
using trigeom::triNearest;
using trigeom::triOverlapsBox;
using trigeom::triOverlapsBox13;

// line::nearestDist(p): nearest point of segment a-b to p.
Vec3 lineNearest(const Vec3& a, const Vec3& b, const Vec3& p) {
    const Vec3 v = b - a;
    const Vec3 w = p - a;
    const double c1 = dotV(v, w);
    if (c1 <= 0) return a;
    const double c2 = dotV(v, v);
    if (c2 <= c1) return b;
    return a + (c1 / c2) * v;
}

// Cyclic (and cyclicSlip) pairs of a mesh: (first patch, second patch),
// face k of one coupled to face k of the other.
std::vector<std::pair<label, label> > cyclicPairs(const PolyMesh& m) {
    std::vector<std::pair<label, label> > out;
    for (std::size_t a = 0; a < m.patches.size(); ++a) {
        const Patch& pa = m.patches[a];
        if (pa.type != "cyclic" && pa.type != "cyclicSlip") continue;
        for (std::size_t b = a + 1; b < m.patches.size(); ++b)
            if (m.patches[b].name == pa.coupling.neighbourPatch)
                out.emplace_back(static_cast<label>(a), static_cast<label>(b));
    }
    return out;
}

// syncTools::syncFaceList(orEqOp) over the cyclic pairs: a flag set on
// either face of a coupled pair is set on both.
void syncCoupledFaceFlags(const PolyMesh& m, std::vector<char>& flag) {
    for (const auto& [a, b] : cyclicPairs(m)) {
        const Patch& pa = m.patches[static_cast<std::size_t>(a)];
        const Patch& pb = m.patches[static_cast<std::size_t>(b)];
        for (label i = 0; i < pa.size && i < pb.size; ++i) {
            char& x = flag[static_cast<std::size_t>(pa.start + i)];
            char& y = flag[static_cast<std::size_t>(pb.start + i)];
            const char v = static_cast<char>(x || y);
            x = v;
            y = v;
        }
    }
}

// syncTools::syncFaceList(maxEqOp) over the cyclic pairs.
void syncCoupledFaceMax(const PolyMesh& m, std::vector<label>& v) {
    for (const auto& [a, b] : cyclicPairs(m)) {
        const Patch& pa = m.patches[static_cast<std::size_t>(a)];
        const Patch& pb = m.patches[static_cast<std::size_t>(b)];
        for (label i = 0; i < pa.size && i < pb.size; ++i) {
            label& x = v[static_cast<std::size_t>(pa.start + i)];
            label& y = v[static_cast<std::size_t>(pb.start + i)];
            x = y = std::max(x, y);
        }
    }
}

// Per face its coupled partner face (face k of one cyclic half <-> face k
// of the other), -1 elsewhere. syncTools::swapBoundaryCellList reads the
// partner's owner.
std::vector<label> coupledFacePartners(const PolyMesh& m) {
    std::vector<label> partner(static_cast<std::size_t>(m.nFaces()), -1);
    for (const auto& [a, b] : cyclicPairs(m)) {
        const Patch& pa = m.patches[static_cast<std::size_t>(a)];
        const Patch& pb = m.patches[static_cast<std::size_t>(b)];
        for (label i = 0; i < pa.size && i < pb.size; ++i) {
            partner[static_cast<std::size_t>(pa.start + i)] = pb.start + i;
            partner[static_cast<std::size_t>(pb.start + i)] = pa.start + i;
        }
    }
    return partner;
}

// syncTools::syncPointList(maxEqOp) over the cyclic pairs: coupled points
// (vertex k of a face <-> vertex (n-k)%n of its partner) share the maximum.
void syncCoupledPointMax(const PolyMesh& m, std::vector<label>& v) {
    const auto pairs = cyclicPairs(m);
    if (pairs.empty()) return;
    std::vector<label> parent(static_cast<std::size_t>(m.nPoints()));
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](label x) {
        while (parent[static_cast<std::size_t>(x)] != x) x = parent[static_cast<std::size_t>(x)];
        return x;
    };
    std::vector<label> touched;
    for (const auto& [a, b] : pairs) {
        const Patch& pa = m.patches[static_cast<std::size_t>(a)];
        const Patch& pb = m.patches[static_cast<std::size_t>(b)];
        for (label i = 0; i < pa.size && i < pb.size; ++i) {
            const label n = m.faceSize(pa.start + i);
            if (m.faceSize(pb.start + i) != n) continue;
            const label* va = m.face(pa.start + i);
            const label* vb = m.face(pb.start + i);
            for (label k = 0; k < n; ++k) {
                const label x = find(va[k]), y = find(vb[(n - k) % n]);
                touched.push_back(va[k]);
                touched.push_back(vb[(n - k) % n]);
                if (x != y) parent[static_cast<std::size_t>(std::max(x, y))] = std::min(x, y);
            }
        }
    }
    std::unordered_map<label, label> best;
    for (label p : touched) {
        const label r = find(p);
        auto it = best.find(r);
        if (it == best.end())
            best.emplace(r, v[static_cast<std::size_t>(p)]);
        else
            it->second = std::max(it->second, v[static_cast<std::size_t>(p)]);
    }
    for (label p : touched) v[static_cast<std::size_t>(p)] = best[find(p)];
}

// globalMeshData point coupling over the rotational cyclic pairs (serial):
// coupled points (vertex k of a face <-> vertex (n-k)%n of its partner)
// form pairs whose master is the point on the first cyclic half (lowest
// coupled-patch point index). The slave's values reach the master through
// the pair's forward transform (the global transform of the pair, fixed
// at the last topology change) and go back through its transpose
// (globalMeshData::syncData: combine on the master, copy back).
struct PointCoupling {
    struct Pair {
        label master, slave;
        int t;  // transform index
    };
    std::vector<Pair> pairs;
    std::vector<std::array<double, 9> > T;  // slave -> master (forwardT of the first half)
    std::vector<label> partner;             // per mesh point: coupled point, -1
    std::vector<char> slave;                // per mesh point: slave of a pair
    // Coupled mesh edges: key(edge) -> key(partner edge); the edges of the
    // second halves are the slaves.
    std::unordered_map<std::uint64_t, std::uint64_t> edgePartner;
    std::unordered_map<std::uint64_t, char> edgeIsSlave;
    // PointEdgeWave::handleCyclicPatches: per cyclic patch (index order)
    // its points in patch-local order and its own forwardT (receiving the
    // partner's info).
    struct WavePatch {
        std::vector<label> points;
        std::array<double, 9> T;
    };
    std::vector<WavePatch> wave;
    bool empty() const { return pairs.empty(); }
    bool isMasterPoint(label q) const { return !slave[static_cast<std::size_t>(q)]; }
    static std::uint64_t key(label a, label b) {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
    }
    bool isSlaveEdge(label a, label b) const {
        const auto it = edgeIsSlave.find(key(a, b));
        return it != edgeIsSlave.end() && it->second;
    }

    static Vec3 mul(const std::array<double, 9>& t, const Vec3& v) {
        return Vec3{t[0] * v.x + t[1] * v.y + t[2] * v.z, t[3] * v.x + t[4] * v.y + t[5] * v.z,
                    t[6] * v.x + t[7] * v.y + t[8] * v.z};
    }
    static Vec3 mulT(const std::array<double, 9>& t, const Vec3& v) {
        return Vec3{t[0] * v.x + t[3] * v.y + t[6] * v.z, t[1] * v.x + t[4] * v.y + t[7] * v.z,
                    t[2] * v.x + t[5] * v.y + t[8] * v.z};
    }
    Vec3 toMaster(const Pair& p, const Vec3& v) const { return mul(T[static_cast<std::size_t>(p.t)], v); }
    Vec3 toSlave(const Pair& p, const Vec3& v) const { return mulT(T[static_cast<std::size_t>(p.t)], v); }

    // syncTools::syncPointList on a mesh point field (scalars, labels).
    template <class V, class Op>
    void sync(std::vector<V>& v, Op op) const {
        for (const Pair& p : pairs) {
            V e = v[static_cast<std::size_t>(p.master)];
            op(e, v[static_cast<std::size_t>(p.slave)]);
            v[static_cast<std::size_t>(p.master)] = e;
            v[static_cast<std::size_t>(p.slave)] = e;
        }
    }
    // The same for vectors (rotated across the pair).
    template <class Op>
    void syncVec(std::vector<Vec3>& v, Op op) const {
        for (const Pair& p : pairs) {
            Vec3 e = v[static_cast<std::size_t>(p.master)];
            op(e, toMaster(p, v[static_cast<std::size_t>(p.slave)]));
            v[static_cast<std::size_t>(p.master)] = e;
            v[static_cast<std::size_t>(p.slave)] = toSlave(p, e);
        }
    }
    // syncTools::syncPointList(mesh, meshPoints, values, cop, nullValue):
    // patch-local values (pointMap: mesh point -> local index, -1).
    template <class V, class Op>
    void syncPatch(const std::vector<label>& pointMap, std::vector<V>& v, Op op, const V& nullValue) const {
        for (const Pair& p : pairs) {
            const label a = pointMap[static_cast<std::size_t>(p.master)];
            const label b = pointMap[static_cast<std::size_t>(p.slave)];
            if (a < 0 && b < 0) continue;
            V e = a < 0 ? nullValue : v[static_cast<std::size_t>(a)];
            op(e, b < 0 ? nullValue : v[static_cast<std::size_t>(b)]);
            if (a >= 0) v[static_cast<std::size_t>(a)] = e;
            if (b >= 0) v[static_cast<std::size_t>(b)] = e;
        }
    }
    template <class Op>
    void syncPatchVec(const std::vector<label>& pointMap, std::vector<Vec3>& v, Op op, const Vec3& nullValue) const {
        for (const Pair& p : pairs) {
            const label a = pointMap[static_cast<std::size_t>(p.master)];
            const label b = pointMap[static_cast<std::size_t>(p.slave)];
            if (a < 0 && b < 0) continue;
            Vec3 e = a < 0 ? nullValue : v[static_cast<std::size_t>(a)];
            op(e, toMaster(p, b < 0 ? nullValue : v[static_cast<std::size_t>(b)]));
            if (a >= 0) v[static_cast<std::size_t>(a)] = e;
            if (b >= 0) v[static_cast<std::size_t>(b)] = toSlave(p, e);
        }
    }
    // meshRefinement::getMasterPoints: per patch point whether it has the
    // lowest patch-local index of its coupled set.
    std::vector<char> patchMasters(const std::vector<label>& meshPoints, const std::vector<label>& pointMap) const {
        std::vector<char> m(meshPoints.size(), 1);
        for (const Pair& p : pairs) {
            const label a = pointMap[static_cast<std::size_t>(p.master)];
            const label b = pointMap[static_cast<std::size_t>(p.slave)];
            if (a >= 0 && b >= 0) m[static_cast<std::size_t>(std::max(a, b))] = 0;
        }
        return m;
    }
};

// Builds the coupling of the cyclic pairs; fwd(pair index) gives the
// forward transform of the pair's first half. Refuses points coupled more
// than once (points on several cyclics or on both halves).
template <class Fwd>
PointCoupling buildPointCoupling(const PolyMesh& m, Fwd fwd, const char* tool) {
    PointCoupling pc;
    pc.partner.assign(static_cast<std::size_t>(m.nPoints()), -1);
    pc.slave.assign(static_cast<std::size_t>(m.nPoints()), 0);
    const auto cps = cyclicPairs(m);
    for (std::size_t k = 0; k < cps.size(); ++k) {
        const auto [a, b] = cps[k];
        const Patch& pa = m.patches[static_cast<std::size_t>(a)];
        const Patch& pb = m.patches[static_cast<std::size_t>(b)];
        if (pa.size == 0) continue;
        pc.T.push_back(fwd(static_cast<std::size_t>(a)));
        const int t = static_cast<int>(pc.T.size()) - 1;
        // The master's coupled-patch order: first use over the first half.
        for (label i = 0; i < pa.size && i < pb.size; ++i) {
            const label n = m.faceSize(pa.start + i);
            if (m.faceSize(pb.start + i) != n) io::refuse(tool, "cyclic faces that do not match");
            const label* va = m.face(pa.start + i);
            const label* vb = m.face(pb.start + i);
            for (label j = 0; j < n; ++j) {
                const label x = va[j], y = vb[(n - j) % n];
                label& px = pc.partner[static_cast<std::size_t>(x)];
                label& py = pc.partner[static_cast<std::size_t>(y)];
                if (px == y && py == x) continue;
                if (px != -1 || py != -1 || x == y)
                    io::refuse(tool, "points coupled across more than one cyclic face pair");
                px = y;
                py = x;
                pc.slave[static_cast<std::size_t>(y)] = 1;
                pc.pairs.push_back({x, y, t});
            }
            for (label j = 0; j < n; ++j) {
                const std::uint64_t ka = PointCoupling::key(va[j], va[(j + 1) % n]);
                const std::uint64_t kb = PointCoupling::key(vb[(n - j) % n], vb[(2 * n - j - 1) % n]);
                pc.edgePartner[ka] = kb;
                pc.edgePartner[kb] = ka;
                pc.edgeIsSlave[ka] = 0;
                pc.edgeIsSlave[kb] = 1;
            }
        }
    }
    return pc;
}

void buildSurfaceTree(const Shape& sh);
bool& of13Mode();

// treeDataPrimitivePatch::findIntersection for triangle ti on start-end.
// OpenFOAM 13 caches the triangle bounding boxes (treeDataTriSurface with
// cacheBb) and so first rejects segments whose ends lie beyond the same
// side of the triangle's box (treeBoundBox::posBits), which drops segments
// running along the plane of a box side.
bool triSegment(const Shape& s, label ti, const Vec3& start, const Vec3& end, Vec3& pt) {
    const auto& f = s.tf[static_cast<std::size_t>(ti)];
    if (of13Mode()) {
        const Vec3& a = s.tp[static_cast<std::size_t>(f[0])];
        const Vec3& b = s.tp[static_cast<std::size_t>(f[1])];
        const Vec3& c = s.tp[static_cast<std::size_t>(f[2])];
        const Vec3 lo{std::min(std::min(a.x, b.x), c.x), std::min(std::min(a.y, b.y), c.y),
                      std::min(std::min(a.z, b.z), c.z)};
        const Vec3 hi{std::max(std::max(a.x, b.x), c.x), std::max(std::max(a.y, b.y), c.y),
                      std::max(std::max(a.z, b.z), c.z)};
        auto posBits = [&](const Vec3& q) {
            unsigned bits = 0;
            if (q.x < lo.x)
                bits |= 1u;
            else if (q.x > hi.x)
                bits |= 2u;
            if (q.y < lo.y)
                bits |= 4u;
            else if (q.y > hi.y)
                bits |= 8u;
            if (q.z < lo.z)
                bits |= 16u;
            else if (q.z > hi.z)
                bits |= 32u;
            return bits;
        };
        if ((posBits(start) & posBits(end)) != 0) return false;
    }
    double t;
    return triIntersect(s.tp[static_cast<std::size_t>(f[0])], s.tp[static_cast<std::size_t>(f[1])],
                        s.tp[static_cast<std::size_t>(f[2])], start, end - start, s.tol, pt, t) &&
           t <= 1;
}

// triSurfaceMesh::findLine / findLineAny through triSurfaceSearch's octree
// (leaves walked along the segment; findLine keeps the last of equally
// near hits within a leaf, findLineAny the first hit of the first leaf).
LineHit triLine(const Shape& s, const Vec3& start, const Vec3& end, bool findAny = false) {
    LineHit best;
    buildSurfaceTree(s);
    Vec3 hp;
    const label idx = s.tree.findLine(
        findAny, start, end, s.tol,
        [&](label ti, const Vec3& st, const Vec3& en, Vec3& pt) { return triSegment(s, ti, st, en, pt); }, hp);
    if (idx >= 0) {
        best.hit = true;
        best.p = hp;
        best.index = idx;
    }
    return best;
}

// searchableSphere::findLineAll(start, end, near, far).
void sphereLineAll(const Shape& s, const Vec3& start, const Vec3& end, LineHit& near, LineHit& far) {
    near = LineHit{};
    far = LineHit{};
    Vec3 dir = end - start;
    const double magSqrDir = dir.x * dir.x + dir.y * dir.y + dir.z * dir.z;
    if (magSqrDir > fk::rootVSmall()) {
        const Vec3 toCentre = s.a - start;
        const double magSqrToCentre = toCentre.x * toCentre.x + toCentre.y * toCentre.y + toCentre.z * toCentre.z;
        const double m = std::sqrt(magSqrDir);
        dir = Vec3{dir.x / m, dir.y / m, dir.z / m};
        const double v = toCentre.x * dir.x + toCentre.y * dir.y + toCentre.z * dir.z;
        const double disc = s.radius * s.radius - (magSqrToCentre - v * v);
        if (disc >= 0) {
            const double d = std::sqrt(disc);
            const double nearParam = v - d;
            if (nearParam >= 0 && nearParam * nearParam <= magSqrDir) {
                near.hit = true;
                near.p = Vec3{start.x + nearParam * dir.x, start.y + nearParam * dir.y, start.z + nearParam * dir.z};
            }
            const double farParam = v + d;
            if (farParam >= 0 && farParam * farParam <= magSqrDir) {
                far.hit = true;
                far.p = Vec3{start.x + farParam * dir.x, start.y + farParam * dir.y, start.z + farParam * dir.z};
            }
        }
    }
}

// searchableCylinder: axis point1 (a) to point2 (b).
struct CylAxis {
    double magDir;
    Vec3 unitDir;
};
CylAxis cylAxis(const Shape& s) {
    const Vec3 d = s.b - s.a;
    const double m = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
    return {m, d / m};
}

// searchableCylinder::findLineAll(start, end, near, far) (v1912, including
// its `tNear <= 1` test on the second end cap).
void cylinderLineAll(const Shape& s, const Vec3& start, const Vec3& end, LineHit& near, LineHit& far) {
    near = LineHit{};
    far = LineHit{};
    const double VGREAT = fk::vGreat(), VSMALL = fk::vSmall(), ROOTVSMALL = fk::rootVSmall();
    const CylAxis ax = cylAxis(s);
    const double magDir = ax.magDir;
    const Vec3 unitDir = ax.unitDir;
    auto dot = [](const Vec3& x, const Vec3& y) { return x.x * y.x + x.y * y.y + x.z * y.z; };
    auto cross = [](const Vec3& x, const Vec3& y) {
        return Vec3{x.y * y.z - x.z * y.y, x.z * y.x - x.x * y.z, x.x * y.y - x.y * y.x};
    };
    const Vec3 point1Start = start - s.a, point2Start = start - s.b, point1End = end - s.a;
    const double s1 = dot(point1Start, unitDir), s2 = dot(point1End, unitDir);
    if ((s1 < 0 && s2 < 0) || (s1 > magDir && s2 > magDir)) return;
    Vec3 V = end - start;
    const double magV = std::sqrt(dot(V, V));
    if (magV < ROOTVSMALL) return;
    V = V / magV;
    auto radius2 = [&](const Vec3& pt) {
        const Vec3 x = cross(pt - s.a, unitDir);
        return dot(x, x);
    };
    double tPoint1, tPoint2, tNear = VGREAT, tFar = VGREAT;
    {
        const double sv = dot(V, unitDir);
        if (std::abs(sv) > VSMALL) {
            tPoint1 = -s1 / sv;
            tPoint2 = -dot(point2Start, unitDir) / sv;
            if (tPoint2 < tPoint1) std::swap(tPoint1, tPoint2);
            if (tPoint1 > magV || tPoint2 < 0) return;
            if (tPoint1 >= 0 && tPoint1 <= magV && radius2(start + tPoint1 * V) <= s.radius * s.radius) tNear = tPoint1;
            if (tPoint2 >= 0 && tPoint2 <= magV && radius2(start + tPoint2 * V) <= s.radius * s.radius) {
                if (tNear <= 1)
                    tFar = tPoint2;
                else
                    tNear = tPoint2;
            }
        } else {
            tPoint1 = -VGREAT;
            tPoint2 = VGREAT;
        }
    }
    const Vec3 x = cross(point1Start, unitDir), y = cross(V, unitDir);
    const double d = s.radius * s.radius;
    const double a = dot(y, y), b = 2 * dot(x, y), c = dot(x, x) - d;
    const double disc = b * b - 4 * a * c;
    auto insertSorted = [&](double t) {
        if (t < tNear) {
            tFar = tNear;
            tNear = t;
        } else if (t < tFar) {
            tFar = t;
        }
    };
    if (disc < 0) return;
    if (disc < ROOTVSMALL) {
        if (std::abs(a) > ROOTVSMALL) {
            const double t1 = -b / (2 * a);
            if (t1 >= 0 && t1 <= magV && t1 >= tPoint1 && t1 <= tPoint2)
                insertSorted(t1);
            else
                return;
        } else if (c > 0) {
            return;
        }
    } else {
        if (std::abs(a) > ROOTVSMALL) {
            const double sqrtDisc = std::sqrt(disc);
            double t1 = (-b - sqrtDisc) / (2 * a), t2 = (-b + sqrtDisc) / (2 * a);
            if (t2 < t1) std::swap(t1, t2);
            if (t1 >= 0 && t1 <= magV && t1 >= tPoint1 && t1 <= tPoint2) insertSorted(t1);
            if (t2 >= 0 && t2 <= magV && t2 >= tPoint1 && t2 <= tPoint2) insertSorted(t2);
        } else if (c > 0) {
            return;
        }
    }
    if (tNear >= 0 && tNear <= magV) {
        near.hit = true;
        near.p = start + tNear * V;
        if (tFar <= magV) {
            far.hit = true;
            far.p = start + tFar * V;
        }
    } else if (tFar >= 0 && tFar <= magV) {
        near.hit = true;
        near.p = start + tFar * V;
    }
}

// searchableBox::findLine: clip to the box (treeBoundBox::intersects) from
// the outside end; index = face (2*dir, +1 for max) of the first matching
// coordinate.
LineHit boxFindLine(const Shape& s, const Vec3& start, const Vec3& end) {
    const octree::Box bb{s.a, s.b};
    LineHit h;
    Vec3 pt = start;
    int faces = 0;
    bool found = false;
    if (bb.posBits(start) == 0) {
        if (bb.posBits(end) != 0) found = bb.clip(end, start - end, end, start, pt, faces);
    } else {
        found = bb.clip(start, end - start, start, end, pt, faces);
    }
    if (!found) return h;
    h.hit = true;
    h.p = pt;
    h.index = -1;
    const double pv[3] = {pt.x, pt.y, pt.z}, lo[3] = {s.a.x, s.a.y, s.a.z}, hi[3] = {s.b.x, s.b.y, s.b.z};
    for (int dir = 0; dir < 3; ++dir) {
        if (pv[dir] == lo[dir]) {
            h.index = 2 * dir;
            break;
        }
        if (pv[dir] == hi[dir]) {
            h.index = 2 * dir + 1;
            break;
        }
    }
    if (h.index == -1) fatal("searchableBox: line hit not on a face of the box");
    return h;
}

// searchableBox::findLineAll: repeated findLine from just past the last hit
// (ROOTSMALL*dir + ROOTVSMALL), stopping on a miss or the same face.
std::vector<LineHit> boxLineAll(const Shape& s, const Vec3& start, const Vec3& end) {
    std::vector<LineHit> hits;
    const Vec3 dirVec = end - start;
    const double magSqrDir = dirVec.x * dirVec.x + dirVec.y * dirVec.y + dirVec.z * dirVec.z;
    const double ROOTSMALL = fk::rootSmall(), ROOTVSMALL = fk::rootVSmall();
    const Vec3 smallVec = ROOTSMALL * dirVec + Vec3{ROOTVSMALL, ROOTVSMALL, ROOTVSMALL};
    LineHit inter = boxFindLine(s, start, end);
    if (!inter.hit) return hits;
    hits.push_back(inter);
    Vec3 pt = inter.p + smallVec;
    while (((pt.x - start.x) * dirVec.x + (pt.y - start.y) * dirVec.y + (pt.z - start.z) * dirVec.z) <= magSqrDir) {
        const LineHit h = boxFindLine(s, pt, end);
        if (!h.hit || h.index == hits.back().index) break;
        hits.push_back(h);
        pt = h.p + smallVec;
    }
    return hits;
}

LineHit lineAny(const Shape& s, const Vec3& start, const Vec3& end);

// searchableSurfaceCollection: local = cmptDivide(localPosition(p), scale),
// global = globalPosition(cmptMultiply(q, scale)) (identity rotation).
Vec3 collToLocal(const Shape& s, std::size_t m, const Vec3& p) {
    const Vec3 d = p - s.subOrigin[m];
    return {d.x / s.subScale[m].x, d.y / s.subScale[m].y, d.z / s.subScale[m].z};
}
Vec3 collToGlobal(const Shape& s, std::size_t m, const Vec3& q) {
    return Vec3{q.x * s.subScale[m].x, q.y * s.subScale[m].y, q.z * s.subScale[m].z} + s.subOrigin[m];
}
// The member a collection element index belongs to (findLower(indexOffset_, index+1)).
std::size_t collMember(const Shape& s, label index) {
    std::size_t m = 0;
    while (m + 1 < s.sub.size() && s.subOffset[m + 1] <= index) ++m;
    return m;
}
// searchableSurfaceCollection::findLine: each member in turn against the
// segment shortened to the nearest hit so far (findLineAny and
// findLineAll use it too).
LineHit collectionLine(const Shape& s, const Vec3& start, const Vec3& end) {
    LineHit info;
    Vec3 nearest = end;
    for (std::size_t m = 0; m < s.sub.size(); ++m) {
        const LineHit h = lineAny(s.sub[m], collToLocal(s, m, start), collToLocal(s, m, nearest));
        if (!h.hit) continue;
        nearest = collToGlobal(s, m, h.p);
        info.hit = true;
        info.p = nearest;
        info.index = h.index + s.subOffset[m];
    }
    return info;
}

// findLineAny (also findLine for a sphere): the near hit, else the far one;
// for a triangulated surface its nearest hit.
LineHit lineAny(const Shape& s, const Vec3& start, const Vec3& end) {
    if (s.type == "triSurface") return triLine(s, start, end);
    if (s.type == "collection") return collectionLine(s, start, end);
    if (s.type == "box") return boxFindLine(s, start, end);
    LineHit near, far;
    if (s.type == "cylinder")
        cylinderLineAll(s, start, end, near, far);
    else
        sphereLineAll(s, start, end, near, far);
    return near.hit ? near : far;
}

// searchableSurface::findLineAny: a triangulated surface's first octree hit.
LineHit lineFirst(const Shape& s, const Vec3& start, const Vec3& end) {
    if (s.type == "triSurface") return triLine(s, start, end, true);
    return lineAny(s, start, end);
}

bool buildSideAddressing(const Shape& s);
bool surfaceSideInside(const Shape& s, const Vec3& p, label t);
LineHit nearestOnShape(const Shape& sh, const Vec3& sample, double distSqr);

// findLineAll: every hit along start-end in order. Triangulated surfaces:
// triSurfaceSearch::checkUniqueHit drops a hit that classifies onto a
// vertex of a triangle already hit, or onto an edge whose other triangle
// was hit with the same normal sign along the line.
std::vector<LineHit> lineAll(const Shape& s, const Vec3& start, const Vec3& end) {
    std::vector<LineHit> out;
    if (s.type == "box") return boxLineAll(s, start, end);
    if (s.type == "collection") {
        const LineHit h = collectionLine(s, start, end);
        if (h.hit) out.push_back(h);
        return out;
    }
    if (s.type != "triSurface") {
        LineHit near, far;
        if (s.type == "cylinder")
            cylinderLineAll(s, start, end, near, far);
        else
            sphereLineAll(s, start, end, near, far);
        if (near.hit) out.push_back(near);
        if (far.hit) out.push_back(far);
        return out;
    }
    // triSurfaceSearch::findLineAll: repeated octree findLine with the
    // triangles found so far masked out.
    buildSurfaceTree(s);
    std::vector<LineHit> hits;
    std::vector<label> mask;
    for (;;) {
        Vec3 hp;
        const label idx = s.tree.findLine(
            false, start, end, s.tol,
            [&](label ti, const Vec3& st, const Vec3& en, Vec3& pt) {
                for (label m : mask)
                    if (m == ti) return false;
                return triSegment(s, ti, st, en, pt);
            },
            hp);
        if (idx < 0) break;
        LineHit lh;
        lh.hit = true;
        lh.p = hp;
        lh.index = idx;
        hits.push_back(lh);
        mask.push_back(idx);
    }
    if (hits.size() < 2) return hits;
    buildSideAddressing(s);
    Vec3 lineVec = end - start;
    {
        const double m = std::sqrt(dotV(lineVec, lineVec));
        lineVec = m < fk::rootVSmall() ? Vec3{0, 0, 0} : lineVec / m;
    }
    auto alreadyHit = [&](label f) {
        for (const LineHit& o : out)
            if (o.index == f) return true;
        return false;
    };
    for (const LineHit& h : hits) {
        const std::size_t ti = static_cast<std::size_t>(h.index);
        const auto& f = s.tf[ti];
        int nearType, nearLabel;
        triNearest(s.tp[static_cast<std::size_t>(f[0])], s.tp[static_cast<std::size_t>(f[1])],
                   s.tp[static_cast<std::size_t>(f[2])], h.p, nearType, nearLabel);
        bool unique = true;
        if (nearType == 1) {
            const label v = f[static_cast<std::size_t>(nearLabel)];
            for (label e : s.pointEdges[static_cast<std::size_t>(v)])
                for (label of : s.edgeFaces[static_cast<std::size_t>(e)])
                    if (of != h.index && alreadyHit(of)) unique = false;
        } else if (nearType == 2) {
            const label e = s.faceEdges[ti][static_cast<std::size_t>(nearLabel)];
            for (label of : s.edgeFaces[static_cast<std::size_t>(e)]) {
                if (of == h.index || !alreadyHit(of)) continue;
                const bool cur = dotV(s.faceNormals[ti], lineVec) >= 0;
                const bool old = dotV(s.faceNormals[static_cast<std::size_t>(of)], lineVec) >= 0;
                if (cur == old) unique = false;
            }
        }
        if (unique) out.push_back(h);
    }
    return out;
}

// searchableSurface::getNormal: triangle unit normal, or the normalised
// direction from the sphere centre.
Vec3 hitNormal(const Shape& sh, const LineHit& h) {
    if (sh.type == "collection") {
        // getNormal on the member with the GLOBAL hit point (v1912), then
        // globalVector (identity rotation).
        const std::size_t m = collMember(sh, h.index);
        LineHit local = h;
        local.index = h.index - sh.subOffset[m];
        return hitNormal(sh.sub[m], local);
    }
    if (sh.type == "triSurface") {
        const auto& f = sh.tf[static_cast<std::size_t>(h.index)];
        const Vec3& a = sh.tp[static_cast<std::size_t>(f[0])];
        const Vec3 c = crossV(sh.tp[static_cast<std::size_t>(f[1])] - a, sh.tp[static_cast<std::size_t>(f[2])] - a);
        const Vec3 n{0.5 * c.x, 0.5 * c.y, 0.5 * c.z};
        const double m = std::sqrt(dotV(n, n));
        return m < fk::rootVSmall() ? Vec3{} : Vec3{n.x / m, n.y / m, n.z / m};
    }
    if (sh.type == "box") {
        // treeBoundBox::faceNormals
        static const Vec3 kFaceNormals[6] = {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
        return kFaceNormals[h.index];
    }
    if (sh.type == "cylinder") {
        // searchableCylinder::getNormal
        const auto [magDir, unitDir] = cylAxis(sh);
        Vec3 v = h.p - sh.a;
        const double parallel = dotV(v, unitDir);
        v = v - parallel * unitDir;
        const double magVv = std::sqrt(dotV(v, v));
        const double r = sh.radius;
        if (parallel <= 0) return (magVv - r) < std::abs(parallel) ? -1.0 * unitDir : v / magVv;
        if (parallel <= 0.5 * magDir) return (magVv >= r || (r - magVv) < parallel) ? v / magVv : -1.0 * unitDir;
        if (parallel <= magDir) return (magVv >= r || (r - magVv) < (magDir - parallel)) ? v / magVv : unitDir;
        return (magVv - r) < (parallel - magDir) ? unitDir : v / magVv;
    }
    const Vec3 n = h.p - sh.a;
    const double m = std::sqrt(dotV(n, n));
    return m > fk::vSmall() ? Vec3{n.x / m, n.y / m, n.z / m} : Vec3{};
}

// searchableSurface::getRegion of a hit.
label hitRegion(const Shape& sh, const LineHit& h) {
    if (sh.type == "triSurface") return sh.treg[static_cast<std::size_t>(h.index)];
    if (sh.type == "collection") {
        const std::size_t m = collMember(sh, h.index);
        if (sh.mergeSubRegions) return static_cast<label>(m);
        label off = 0;
        for (std::size_t k = 0; k < m; ++k) off += sh.sub[k].nRegions();
        LineHit local = h;
        local.index = h.index - sh.subOffset[m];
        return off + hitRegion(sh.sub[m], local);
    }
    return 0;
}

Vec3 readVec(const io::Dictionary& d, const char* key) {
    const std::vector<double> v = d.get<std::vector<double> >(key);
    if (v.size() != 3) fatal(std::string("expected a vector for ") + key + " in " + d.path());
    return {v[0], v[1], v[2]};
}

// volumeType for gapMode.
enum GapMode : int { GAP_UNKNOWN = 0, GAP_MIXED = 1, GAP_INSIDE = 2, GAP_OUTSIDE = 3 };
using GapInfo = std::array<label, 3>;  // (nGapCells minLevel maxLevel)

struct Shell {
    label geom = -1;
    bool inside = true;
    bool distance = false;      // mode distance: levels by distance to the surface
    label level = 0;            // the highest level
    std::vector<double> dists;  // distance mode: increasing distances,
    std::vector<label> levels;  // with non-increasing levels
    GapInfo gap{0, 0, 0};       // gapLevel (region 0)
    int gapMode = GAP_MIXED;
    // levelIncrement (minLevel maxLevel (nx ny nz)): directional refinement
    // of cells of level minLevel..maxLevel (none: labelMax, labelMin).
    label dirMin = std::numeric_limits<label>::max(), dirMax = std::numeric_limits<label>::min();
    std::array<label, 3> dirIncrement{0, 0, 0};
    // OpenFOAM 13 insideSpan/outsideSpan: the cells within spanDistance of
    // the surface take the level that puts cellsAcrossSpan cells across the
    // surface's closeness (per local surface point) at the nearest point.
    bool span = false;
    double spanDistance = 0, cellsAcrossSpan = 0;
    std::vector<double> closeness;
    std::vector<label> localPoint;  // surface point -> local point (first use in the faces)
};

// A region of a refinementSurfaces entry (analytic surfaces: one).
struct RefRegion {
    std::string name;  // the patch name
    label minLevel = 0, maxLevel = 0;
    std::string patchType = "wall";
    io::Dictionary patchInfo;  // refinementSurfaces patchInfo (empty: type wall)
    label patch = -1;
    label slavePatch = -1;    // zoned surfaces: the "_slave" patch
    GapInfo gap{0, 0, 0};     // extendedGapLevel
    int gapMode = GAP_MIXED;  // extendedGapMode
    label blockLevel = std::numeric_limits<label>::max();
    bool addBufferLayers = true;  // v2412 castellatedBufferLayer meshes
};

// volumeType("gapMode", dict, MIXED).
int readGapMode(const io::Dictionary& d) {
    if (!d.found("gapMode")) return GAP_MIXED;
    const std::string m = d.get<std::string>("gapMode");
    if (m == "unknown") return GAP_UNKNOWN;
    if (m == "mixed") return GAP_MIXED;
    if (m == "inside") return GAP_INSIDE;
    if (m == "outside") return GAP_OUTSIDE;
    fatal(m + " is not in enumeration: 4 ( unknown mixed inside outside )");
}

// surfaceZonesInfo: a named surface (faceZone given) and how its cells
// are found.
enum class ZoneInside { None, Inside, Outside, InsidePoint };

struct RefSurface {
    label geom = -1;
    std::string name;
    label firstRegion = 0;  // global index of its first region
    std::vector<RefRegion> regions;
    std::string faceZone, cellZone;  // faceZone empty: unnamed surface
    ZoneInside zoneInside = ZoneInside::None;
    Vec3 insidePoint{};
    std::vector<Vec3> insidePoints;  // v2412 insidePoints (else insidePoint alone)
    std::string faceType = "internal";
    bool closed = true;                      // OpenFOAM 13: inside/outside on an open surface is ignored
    label cellZoneID = -1, faceZoneID = -1;  // in st.extras
};

// ------------------------------------------------------------ lists

// UList::writeList in ASCII: N{v} when uniform, N(a b ..) up to 10
// entries, else one entry per line.
// Iteration order of an OpenFOAM labelHashSet built with the given size and
// filled in `inserted` order: identity hash, power-of-two capacity (at least
// 8), new entries at the head of their bucket, doubled once size/capacity
// exceeds 0.8 (rehashing walks the old buckets head first). `foundation`:
// OpenFOAM 13's canonical size (any power of two, no minimum of 8).
std::vector<label> labelHashSetOrder(const std::vector<label>& inserted, label requested, bool foundation = false) {
    auto canonical = [foundation](label n) -> std::size_t {
        if (n < 1) return 0;
        std::size_t c = foundation ? 1 : 8;
        while (c < static_cast<std::size_t>(n)) c *= 2;
        return c;
    };
    std::size_t cap = canonical(requested);
    std::vector<std::vector<label> > table(cap);  // each bucket head first
    std::size_t size = 0;
    auto rehash = [&](std::size_t newCap) {
        std::vector<std::vector<label> > nt(newCap);
        for (const auto& bucket : table)
            for (label k : bucket) {
                auto& b = nt[static_cast<std::size_t>(k) & (newCap - 1)];
                b.insert(b.begin(), k);
            }
        table.swap(nt);
        cap = newCap;
    };
    for (label k : inserted) {
        if (cap == 0) rehash(canonical(2));
        auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
        b.insert(b.begin(), k);
        ++size;
        if (static_cast<double>(size) / static_cast<double>(cap) > 0.8) rehash(canonical(static_cast<label>(2 * cap)));
    }
    std::vector<label> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}

std::string labelListText(const std::vector<label>& v) {
    const std::size_t n = v.size();
    if (n > 1 && std::all_of(v.begin(), v.end(), [&](label x) { return x == v[0]; }))
        return std::to_string(n) + "{" + std::to_string(v[0]) + "}";
    std::string s;
    if (n <= 10) {
        s = std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) s += (i ? " " : "") + std::to_string(v[i]);
        return s + ")";
    }
    s = "\n" + std::to_string(n) + "\n(\n";
    for (label x : v) s += std::to_string(x) + "\n";
    return s + ")\n";
}

// IOobject::writeHeader: the arch line comes after the class.
std::string ofHeader(const std::string& cls, const std::string& location, const std::string& object,
                     const io::WriteOptions& wo) {
    std::string s = io::fileHeader(cls, location, object, wo);
    // v1912 writes arch after the class; v2412 keeps fileHeader's order.
    if (io::v2412Dialect()) return s;
    if (const std::size_t a = s.find("    arch "); a != std::string::npos) {
        const std::string archLine = s.substr(a, s.find('\n', a) + 1 - a);
        s.erase(a, archLine.size());
        const std::size_t c = s.find("    class ");
        if (c != std::string::npos) s.insert(s.find('\n', c) + 1, archLine);
    }
    return s;
}

void writeLabelList(const fs::path& path, const std::string& cls, const std::string& location,
                    const std::string& object, const std::vector<label>& v, const io::WriteOptions& wo) {
    std::string s = ofHeader(cls, location, object, wo);
    if (wo.binary) {
        s += "\n";
        io::appendLabelList(s, v.data(), v.size(), wo);
        while (!s.empty() && s.back() == '\n') s.pop_back();  // ")" right before the footer
    } else
        s += labelListText(v);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, wo.compress);
}

// ------------------------------------------------------------ the mesh state

struct State {
    PolyMesh mesh;
    io::MeshExtras extras;
    // Zone membership (-1: none) and faceZone flips.
    std::vector<label> cellZone, faceZone, pointZone;
    std::vector<char> faceFlip;
    // OpenFOAM 13: further faceZones of a face (zone, flip), beyond
    // faceZone (its first zone). Empty unless some face is in two zones.
    std::vector<std::vector<std::pair<label, char> > > faceZoneExtra;
};

// multi (OpenFOAM 13): a face in several faceZones keeps its first zone in
// faceZone and the others in faceZoneExtra; else the last zone wins.
void zonesToLists(State& s, bool multi = false) {
    const PolyMesh& m = s.mesh;
    s.cellZone.assign(static_cast<std::size_t>(m.nCells), -1);
    s.faceZone.assign(static_cast<std::size_t>(m.nFaces()), -1);
    s.faceFlip.assign(static_cast<std::size_t>(m.nFaces()), 0);
    s.faceZoneExtra.clear();
    s.pointZone.assign(static_cast<std::size_t>(m.nPoints()), -1);
    for (std::size_t z = 0; z < s.extras.cellZones.size(); ++z)
        for (label c : s.extras.cellZones[z].labels) s.cellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
    for (std::size_t z = 0; z < s.extras.faceZones.size(); ++z) {
        const io::Zone& zn = s.extras.faceZones[z];
        for (std::size_t i = 0; i < zn.labels.size(); ++i) {
            const std::size_t f = static_cast<std::size_t>(zn.labels[i]);
            const char flip = i < zn.flipMap.size() && zn.flipMap[i];
            if (multi && s.faceZone[f] != -1) {
                if (s.faceZoneExtra.empty()) s.faceZoneExtra.resize(static_cast<std::size_t>(m.nFaces()));
                s.faceZoneExtra[f].emplace_back(static_cast<label>(z), flip);
                continue;
            }
            s.faceZone[f] = static_cast<label>(z);
            s.faceFlip[f] = flip;
        }
    }
    for (std::size_t z = 0; z < s.extras.pointZones.size(); ++z)
        for (label p : s.extras.pointZones[z].labels) s.pointZone[static_cast<std::size_t>(p)] = static_cast<label>(z);
}

// Zones from the membership lists, labels ascending (polyTopoChange order).
void listsToZones(State& s) {
    for (auto& z : s.extras.cellZones) z.labels.clear();
    for (auto& z : s.extras.faceZones) {
        z.labels.clear();
        z.flipMap.clear();
    }
    for (auto& z : s.extras.pointZones) z.labels.clear();
    for (std::size_t c = 0; c < s.cellZone.size(); ++c)
        if (s.cellZone[c] >= 0)
            s.extras.cellZones[static_cast<std::size_t>(s.cellZone[c])].labels.push_back(static_cast<label>(c));
    for (std::size_t f = 0; f < s.faceZone.size(); ++f) {
        if (s.faceZone[f] >= 0) {
            auto& z = s.extras.faceZones[static_cast<std::size_t>(s.faceZone[f])];
            z.labels.push_back(static_cast<label>(f));
            z.flipMap.push_back(s.faceFlip[f] != 0);
        }
        if (f < s.faceZoneExtra.size())
            for (const auto& [zi, flip] : s.faceZoneExtra[f]) {
                auto& z = s.extras.faceZones[static_cast<std::size_t>(zi)];
                z.labels.push_back(static_cast<label>(f));
                z.flipMap.push_back(flip != 0);
            }
    }
    for (std::size_t p = 0; p < s.pointZone.size(); ++p)
        if (s.pointZone[p] >= 0)
            s.extras.pointZones[static_cast<std::size_t>(s.pointZone[p])].labels.push_back(static_cast<label>(p));
}

// ------------------------------------------------------------ hexRef8::consistentSlowRefinement

struct RefData {
    label refCount = -1, count = -1;
    bool valid() const { return count != -1; }
    bool isRefined() const { return count >= refCount; }
    bool operator==(const RefData& o) const { return count == o.count && refCount == o.refCount; }
};

std::vector<label> consistentSlowRefinement(const PolyMesh& m, const std::vector<std::vector<label> >& cells,
                                            const std::vector<label>& cellLevel, label maxFaceDiff,
                                            const std::vector<label>& cellsToRefine,
                                            const std::vector<label>& facesToCheck, label maxPointDiff,
                                            const std::vector<label>& pointsToCheck) {
    const label nInt = m.nInternalFaces();
    std::vector<RefData> cellInfo(static_cast<std::size_t>(m.nCells)), faceInfo(static_cast<std::size_t>(m.nFaces()));
    for (label c = 0; c < m.nCells; ++c) {
        const label l = cellLevel[static_cast<std::size_t>(c)];
        cellInfo[static_cast<std::size_t>(c)] = {maxFaceDiff * (l + 1), maxFaceDiff * l};
    }
    for (label c : cellsToRefine)
        cellInfo[static_cast<std::size_t>(c)].count = cellInfo[static_cast<std::size_t>(c)].refCount;
    auto own = [&](label f) { return m.owner[static_cast<std::size_t>(f)]; };
    auto nei = [&](label f) { return m.neighbour[static_cast<std::size_t>(f)]; };

    std::vector<label> seedFaces;
    std::vector<RefData> seedInfo;
    for (label f : facesToCheck) {
        const RefData& o = cellInfo[static_cast<std::size_t>(own(f))];
        label faceCount;
        if (f < nInt && cellInfo[static_cast<std::size_t>(nei(f))].count > o.count)
            faceCount = cellInfo[static_cast<std::size_t>(nei(f))].count + maxFaceDiff;
        else
            faceCount = o.count + maxFaceDiff;
        const RefData d{faceCount + maxFaceDiff, faceCount};
        seedFaces.push_back(f);
        seedInfo.push_back(d);
        faceInfo[static_cast<std::size_t>(f)] = d;
    }
    for (label f = 0; f < nInt; ++f) {
        if (faceInfo[static_cast<std::size_t>(f)].valid()) continue;
        const RefData& o = cellInfo[static_cast<std::size_t>(own(f))];
        const RefData& n = cellInfo[static_cast<std::size_t>(nei(f))];
        if (o.count > n.count) {
            faceInfo[static_cast<std::size_t>(f)] = o;
            seedFaces.push_back(f);
            seedInfo.push_back(o);
        } else if (o.count < n.count) {
            faceInfo[static_cast<std::size_t>(f)] = n;
            seedFaces.push_back(f);
            seedInfo.push_back(n);
        }
    }
    for (label f = nInt; f < m.nFaces(); ++f) {
        if (faceInfo[static_cast<std::size_t>(f)].valid()) continue;
        seedFaces.push_back(f);
        seedInfo.push_back(cellInfo[static_cast<std::size_t>(own(f))]);
    }

    // FaceCellWave
    std::vector<char> changedFace(static_cast<std::size_t>(m.nFaces()), 0),
        changedCell(static_cast<std::size_t>(m.nCells), 0);
    std::vector<label> changedFaces, changedCells;
    auto updateCell = [&](label c, const RefData& nb) {
        RefData& ci = cellInfo[static_cast<std::size_t>(c)];
        bool changed = false;
        if (nb.isRefined() && !ci.isRefined() && nb.refCount > ci.refCount) {
            ci.count = ci.refCount;
            changed = true;
        } else {
            const label transported =
                nb.isRefined() ? std::max<label>(0, nb.count - 2) : std::max<label>(0, nb.count - 1);
            if (ci.count < transported) {
                ci.count = transported;
                changed = true;
            }
        }
        if (changed && !changedCell[static_cast<std::size_t>(c)]) {
            changedCell[static_cast<std::size_t>(c)] = 1;
            changedCells.push_back(c);
        }
    };
    auto updateFace = [&](label f, const RefData& nb) {
        RefData& fi = faceInfo[static_cast<std::size_t>(f)];
        if (fi.valid() && fi.count >= nb.count) return;
        fi = nb;
        if (!changedFace[static_cast<std::size_t>(f)]) {
            changedFace[static_cast<std::size_t>(f)] = 1;
            changedFaces.push_back(f);
        }
    };
    auto iterate = [&]() {
        for (;;) {
            for (label f : changedFaces) {
                const RefData info = faceInfo[static_cast<std::size_t>(f)];
                if (!(cellInfo[static_cast<std::size_t>(own(f))] == info)) updateCell(own(f), info);
                if (f < nInt && !(cellInfo[static_cast<std::size_t>(nei(f))] == info)) updateCell(nei(f), info);
                changedFace[static_cast<std::size_t>(f)] = 0;
            }
            changedFaces.clear();
            if (changedCells.empty()) break;
            for (label c : changedCells) {
                const RefData info = cellInfo[static_cast<std::size_t>(c)];
                for (label f : cells[static_cast<std::size_t>(c)])
                    if (!(faceInfo[static_cast<std::size_t>(f)] == info)) updateFace(f, info);
                changedCell[static_cast<std::size_t>(c)] = 0;
            }
            changedCells.clear();
            if (changedFaces.empty()) break;
        }
    };
    std::vector<std::vector<label> > pointCells;
    if (maxPointDiff != -1 && !pointsToCheck.empty()) {
        pointCells.resize(static_cast<std::size_t>(m.nPoints()));
        for (label c = 0; c < m.nCells; ++c) {
            std::set<label> pts;
            for (label f : cells[static_cast<std::size_t>(c)])
                for (label i = 0; i < m.faceSize(f); ++i) pts.insert(m.face(f)[i]);
            for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
        }
    }
    for (;;) {
        for (std::size_t i = 0; i < seedFaces.size(); ++i) {
            faceInfo[static_cast<std::size_t>(seedFaces[i])] = seedInfo[i];
            changedFace[static_cast<std::size_t>(seedFaces[i])] = 1;
            changedFaces.push_back(seedFaces[i]);
        }
        seedFaces.clear();
        seedInfo.clear();
        iterate();
        if (maxPointDiff == -1 || pointsToCheck.empty()) break;
        std::vector<label> maxPointCount(static_cast<std::size_t>(m.nPoints()), 0);
        for (label p = 0; p < m.nPoints(); ++p)
            for (label c : pointCells[static_cast<std::size_t>(p)])
                maxPointCount[static_cast<std::size_t>(p)] =
                    std::max(maxPointCount[static_cast<std::size_t>(p)], cellInfo[static_cast<std::size_t>(c)].count);
        std::map<label, RefData> changedInfo;
        for (label p : pointsToCheck)
            for (label c : pointCells[static_cast<std::size_t>(p)]) {
                RefData& ci = cellInfo[static_cast<std::size_t>(c)];
                if (!ci.isRefined() &&
                    maxPointCount[static_cast<std::size_t>(p)] > ci.count + maxFaceDiff * maxPointDiff) {
                    ci.count = ci.refCount;
                    for (label f : cells[static_cast<std::size_t>(c)]) {
                        RefData fd;
                        fd = ci;  // updateFace on an invalid face copies
                        if (fd.count > faceInfo[static_cast<std::size_t>(f)].count) changedInfo[f] = fd;
                    }
                }
            }
        if (changedInfo.empty()) break;
        for (const auto& [f, d] : changedInfo) {
            seedFaces.push_back(f);
            seedInfo.push_back(d);
        }
    }
    std::vector<label> out;
    for (label c = 0; c < m.nCells; ++c)
        if (cellInfo[static_cast<std::size_t>(c)].isRefined()) out.push_back(c);
    return out;
}

// ------------------------------------------------------------ hexRef8::consistentSlowRefinement2
// Used for nCellsBetweenLevels > 2: a FaceCellWave carrying (origin,
// originLevel) and the wanted level from the distance to the origin.

struct DistData {
    double level0Size = -1;
    Vec3 origin{};
    label originLevel = 0;
    bool valid() const { return level0Size != -1; }
    bool operator==(const DistData& o) const {
        return level0Size == o.level0Size && origin.x == o.origin.x && origin.y == o.origin.y &&
               origin.z == o.origin.z && originLevel == o.originLevel;
    }
    label wantedLevel(const Vec3& pt) const {
        const double distSqr = magSqr(pt - origin);
        // 32-bit label: the shift count is taken modulo 32 like x86 shl.
        double levelSize = level0Size / static_cast<double>(1u << (static_cast<unsigned>(originLevel) & 31u));
        double r = 0;
        for (label level = originLevel; level >= 0; --level) {
            r += levelSize;
            if (r * r > distSqr) return level;
            levelSize *= 2;
        }
        return 0;
    }
    bool update(const Vec3& pos, const DistData& nb, double tol) {
        if (!valid()) {
            *this = nb;
            return true;
        }
        const label myLevel = wantedLevel(pos), nbLevel = nb.wantedLevel(pos);
        if (nbLevel > myLevel) {
            *this = nb;
            return true;
        }
        if (nbLevel == myLevel) {
            const double myD = magSqr(pos - origin), nbD = magSqr(pos - nb.origin);
            const double diff = myD - nbD;
            if (diff < 0) return false;
            if (diff < fk::small() || (myD > fk::small() && diff / myD < tol)) return false;
            *this = nb;
            return true;
        }
        return false;
    }
};

// FaceCellWave (no coupled patches): seeds copied in, then faceToCell /
// cellToFace sweeps in list order until either sweep changes nothing.
// updCell(cell, face, nbrInfo, info) / updFace(face, cell, nbrInfo, info)
// return whether to propagate; eq(info, nbrInfo) skips the update.
template <class T, class UC, class UF, class EQ>
label faceCellWave(const PolyMesh& m, const std::vector<std::vector<label> >& cells, const std::vector<label>& seeds,
                   const std::vector<T>& seedInfo, std::vector<T>& faceInfo, std::vector<T>& cellInfo, label maxIter,
                   UC updCell, UF updFace, EQ eq) {
    const label nInt = m.nInternalFaces();
    std::vector<char> changedFace(static_cast<std::size_t>(m.nFaces()), 0),
        changedCell(static_cast<std::size_t>(m.nCells), 0);
    std::vector<label> changedFaces, changedCells;
    for (std::size_t i = 0; i < seeds.size(); ++i) {
        faceInfo[static_cast<std::size_t>(seeds[i])] = seedInfo[i];
        changedFace[static_cast<std::size_t>(seeds[i])] = 1;
        changedFaces.push_back(seeds[i]);
    }
    label iter = 0;
    for (; iter < maxIter; ++iter) {
        for (label f : changedFaces) {
            const T& info = faceInfo[static_cast<std::size_t>(f)];
            const label o = m.owner[static_cast<std::size_t>(f)];
            if (!eq(cellInfo[static_cast<std::size_t>(o)], info) &&
                updCell(o, f, info, cellInfo[static_cast<std::size_t>(o)]) &&
                !changedCell[static_cast<std::size_t>(o)]) {
                changedCell[static_cast<std::size_t>(o)] = 1;
                changedCells.push_back(o);
            }
            if (f < nInt) {
                const label n = m.neighbour[static_cast<std::size_t>(f)];
                if (!eq(cellInfo[static_cast<std::size_t>(n)], info) &&
                    updCell(n, f, info, cellInfo[static_cast<std::size_t>(n)]) &&
                    !changedCell[static_cast<std::size_t>(n)]) {
                    changedCell[static_cast<std::size_t>(n)] = 1;
                    changedCells.push_back(n);
                }
            }
            changedFace[static_cast<std::size_t>(f)] = 0;
        }
        changedFaces.clear();
        const std::size_t nC = changedCells.size();
        if (nC == 0) break;
        for (label c : changedCells) {
            const T& info = cellInfo[static_cast<std::size_t>(c)];
            for (label f : cells[static_cast<std::size_t>(c)]) {
                if (!eq(faceInfo[static_cast<std::size_t>(f)], info) &&
                    updFace(f, c, info, faceInfo[static_cast<std::size_t>(f)]) &&
                    !changedFace[static_cast<std::size_t>(f)]) {
                    changedFace[static_cast<std::size_t>(f)] = 1;
                    changedFaces.push_back(f);
                }
            }
            changedCell[static_cast<std::size_t>(c)] = 0;
        }
        changedCells.clear();
        if (changedFaces.empty()) break;
    }
    return iter;
}

std::vector<label> consistentSlowRefinement2(const PolyMesh& m, const std::vector<std::vector<label> >& cells,
                                             const std::vector<label>& cellLevel, double level0Edge, label maxFaceDiff,
                                             const std::vector<label>& cellsToRefine,
                                             const std::vector<label>& facesToCheck, const std::vector<Vec3>& cc,
                                             const std::vector<Vec3>& fc) {
    const label nInt = m.nInternalFaces();
    const double level0Size = 2 * maxFaceDiff * level0Edge;
    constexpr double tol = 0.01;  // FaceCellWave::propagationTol
    auto own = [&](label f) { return m.owner[static_cast<std::size_t>(f)]; };
    auto nei = [&](label f) { return m.neighbour[static_cast<std::size_t>(f)]; };
    std::vector<DistData> cellInfo(static_cast<std::size_t>(m.nCells)), faceInfo(static_cast<std::size_t>(m.nFaces()));
    for (label c : cellsToRefine)
        cellInfo[static_cast<std::size_t>(c)] = {level0Size, cc[static_cast<std::size_t>(c)],
                                                 cellLevel[static_cast<std::size_t>(c)] + 1};
    for (label c = 0; c < m.nCells; ++c)
        if (!cellInfo[static_cast<std::size_t>(c)].valid())
            cellInfo[static_cast<std::size_t>(c)] = {level0Size, cc[static_cast<std::size_t>(c)],
                                                     cellLevel[static_cast<std::size_t>(c)]};
    auto lev = [&](label c) { return cellInfo[static_cast<std::size_t>(c)].originLevel; };
    auto ccOf = [&](label c) { return cc[static_cast<std::size_t>(c)]; };
    std::vector<label> seedFaces;
    std::vector<DistData> seedInfo;
    for (label f : facesToCheck) {
        DistData& fi = faceInfo[static_cast<std::size_t>(f)];
        const Vec3& pos = fc[static_cast<std::size_t>(f)];
        const label o = own(f);
        if (f >= nInt) {
            fi.update(pos, {level0Size, 2.0 * pos - ccOf(o), lev(o) + 1}, tol);
        } else {
            const label n = nei(f);
            const label add = lev(o) == lev(n) ? 1 : 0;
            fi.update(pos, {level0Size, ccOf(n), lev(n) + add}, tol);
            fi.update(pos, {level0Size, ccOf(o), lev(o) + add}, tol);
        }
        seedFaces.push_back(f);
        seedInfo.push_back(fi);
    }
    for (label f = 0; f < nInt; ++f) {
        DistData& fi = faceInfo[static_cast<std::size_t>(f)];
        if (fi.valid()) continue;
        const label o = own(f), n = nei(f);
        const Vec3& pos = fc[static_cast<std::size_t>(f)];
        if (lev(o) > lev(n)) {
            fi.update(pos, {level0Size, ccOf(o), lev(o)}, tol);
        } else if (lev(n) > lev(o)) {
            fi.update(pos, {level0Size, ccOf(n), lev(n)}, tol);
        } else {
            continue;
        }
        seedFaces.push_back(f);
        seedInfo.push_back(fi);
    }

    // FaceCellWave
    std::vector<char> changedFace(static_cast<std::size_t>(m.nFaces()), 0),
        changedCell(static_cast<std::size_t>(m.nCells), 0);
    std::vector<label> changedFaces, changedCells;
    for (std::size_t i = 0; i < seedFaces.size(); ++i) {
        faceInfo[static_cast<std::size_t>(seedFaces[i])] = seedInfo[i];
        if (!changedFace[static_cast<std::size_t>(seedFaces[i])]) {
            changedFace[static_cast<std::size_t>(seedFaces[i])] = 1;
            changedFaces.push_back(seedFaces[i]);
        }
    }
    auto updateCell = [&](label c, const DistData& nb) {
        if (cellInfo[static_cast<std::size_t>(c)].update(ccOf(c), nb, tol) &&
            !changedCell[static_cast<std::size_t>(c)]) {
            changedCell[static_cast<std::size_t>(c)] = 1;
            changedCells.push_back(c);
        }
    };
    for (;;) {
        for (label f : changedFaces) {
            const DistData info = faceInfo[static_cast<std::size_t>(f)];
            if (!(cellInfo[static_cast<std::size_t>(own(f))] == info)) updateCell(own(f), info);
            if (f < nInt && !(cellInfo[static_cast<std::size_t>(nei(f))] == info)) updateCell(nei(f), info);
            changedFace[static_cast<std::size_t>(f)] = 0;
        }
        changedFaces.clear();
        if (changedCells.empty()) break;
        for (label c : changedCells) {
            const DistData info = cellInfo[static_cast<std::size_t>(c)];
            for (label f : cells[static_cast<std::size_t>(c)]) {
                if (faceInfo[static_cast<std::size_t>(f)] == info) continue;
                if (faceInfo[static_cast<std::size_t>(f)].update(fc[static_cast<std::size_t>(f)], info, tol) &&
                    !changedFace[static_cast<std::size_t>(f)]) {
                    changedFace[static_cast<std::size_t>(f)] = 1;
                    changedFaces.push_back(f);
                }
            }
            changedCell[static_cast<std::size_t>(c)] = 0;
        }
        changedCells.clear();
        if (changedFaces.empty()) break;
    }

    for (label c : cellsToRefine) {
        cellInfo[static_cast<std::size_t>(c)].originLevel = 30;  // sizeof(label)*8-2
        cellInfo[static_cast<std::size_t>(c)].origin = ccOf(c);
    }
    std::vector<char> refine(static_cast<std::size_t>(m.nCells), 0);
    for (label c = 0; c < m.nCells; ++c)
        if (cellInfo[static_cast<std::size_t>(c)].wantedLevel(ccOf(c)) > cellLevel[static_cast<std::size_t>(c)] + 1)
            refine[static_cast<std::size_t>(c)] = 1;
    for (;;) {  // faceConsistentRefinement(maxSet)
        label nChanged = 0;
        for (label f = 0; f < nInt; ++f) {
            const label o = own(f), n = nei(f);
            const label ol = cellLevel[static_cast<std::size_t>(o)] + refine[static_cast<std::size_t>(o)];
            const label nl = cellLevel[static_cast<std::size_t>(n)] + refine[static_cast<std::size_t>(n)];
            if (ol > nl + 1) {
                refine[static_cast<std::size_t>(n)] = 1;
                ++nChanged;
            } else if (nl > ol + 1) {
                refine[static_cast<std::size_t>(o)] = 1;
                ++nChanged;
            }
        }
        if (nChanged == 0) break;
    }
    std::vector<label> out;
    for (label c = 0; c < m.nCells; ++c)
        if (refine[static_cast<std::size_t>(c)]) out.push_back(c);
    return out;
}

// ------------------------------------------------------------ helpers

// regionSplit: regions numbered by their lowest cell; `blocked` faces (one
// flag per face, empty: none) are not crossed.
std::vector<label> cellRegions(const PolyMesh& m, label& nRegions, const std::vector<char>& blocked = {}) {
    std::vector<std::vector<label> > nbrs(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        if (!blocked.empty() && blocked[static_cast<std::size_t>(f)]) continue;
        nbrs[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(
            m.neighbour[static_cast<std::size_t>(f)]);
        nbrs[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(
            m.owner[static_cast<std::size_t>(f)]);
    }
    // regionSplit: cyclic faces connect their owners (unless blocked).
    for (const auto& [a, b] : cyclicPairs(m)) {
        const Patch& pa = m.patches[static_cast<std::size_t>(a)];
        const Patch& pb = m.patches[static_cast<std::size_t>(b)];
        for (label i = 0; i < pa.size && i < pb.size; ++i) {
            const label fa = pa.start + i, fb = pb.start + i;
            if (!blocked.empty() && (blocked[static_cast<std::size_t>(fa)] || blocked[static_cast<std::size_t>(fb)]))
                continue;
            const label ca = m.owner[static_cast<std::size_t>(fa)], cb = m.owner[static_cast<std::size_t>(fb)];
            nbrs[static_cast<std::size_t>(ca)].push_back(cb);
            nbrs[static_cast<std::size_t>(cb)].push_back(ca);
        }
    }
    std::vector<label> region(static_cast<std::size_t>(m.nCells), -1);
    nRegions = 0;
    std::vector<label> stack;
    for (label c = 0; c < m.nCells; ++c) {
        if (region[static_cast<std::size_t>(c)] >= 0) continue;
        region[static_cast<std::size_t>(c)] = nRegions;
        stack.push_back(c);
        while (!stack.empty()) {
            const label x = stack.back();
            stack.pop_back();
            for (label y : nbrs[static_cast<std::size_t>(x)])
                if (region[static_cast<std::size_t>(y)] < 0) {
                    region[static_cast<std::size_t>(y)] = nRegions;
                    stack.push_back(y);
                }
        }
        ++nRegions;
    }
    return region;
}

// ------------------------------------------------------------ topology changes

std::vector<TopoFace> topoFaces(const PolyMesh& m) {
    std::vector<TopoFace> faces(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) {
        TopoFace& t = faces[static_cast<std::size_t>(f)];
        t.v.assign(m.face(f), m.face(f) + m.faceSize(f));
        t.own = m.owner[static_cast<std::size_t>(f)];
        t.master = f;
    }
    for (label f = 0; f < m.nInternalFaces(); ++f)
        faces[static_cast<std::size_t>(f)].nei = m.neighbour[static_cast<std::size_t>(f)];
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi)
        for (label i = 0; i < m.patches[pi].size; ++i)
            faces[static_cast<std::size_t>(m.patches[pi].start + i)].patch = static_cast<label>(pi);
    return faces;
}

// face::reverseFace: the first point kept, the rest reversed.
std::vector<label> reverseFace(std::vector<label> v) {
    if (v.size() > 1) std::reverse(v.begin() + 1, v.end());
    return v;
}

// Boundary points whose cells fall apart into several face-connected
// groups (localPointRegion's non-manifold points).
label nonManifoldPoints(const PolyMesh& m, const std::vector<std::vector<label> >& cells) {
    const label nInt = m.nInternalFaces();
    std::vector<char> onBoundary(static_cast<std::size_t>(m.nPoints()), 0);
    for (label f = nInt; f < m.nFaces(); ++f)
        for (label i = 0; i < m.faceSize(f); ++i) onBoundary[static_cast<std::size_t>(m.face(f)[i])] = 1;
    std::vector<std::vector<label> > pointCells(static_cast<std::size_t>(m.nPoints()));
    std::vector<std::vector<label> > pointIntFaces(static_cast<std::size_t>(m.nPoints()));
    for (label c = 0; c < m.nCells; ++c) {
        std::set<label> pts;
        for (label f : cells[static_cast<std::size_t>(c)])
            for (label i = 0; i < m.faceSize(f); ++i)
                if (onBoundary[static_cast<std::size_t>(m.face(f)[i])]) pts.insert(m.face(f)[i]);
        for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
    }
    for (label f = 0; f < nInt; ++f)
        for (label i = 0; i < m.faceSize(f); ++i)
            if (onBoundary[static_cast<std::size_t>(m.face(f)[i])])
                pointIntFaces[static_cast<std::size_t>(m.face(f)[i])].push_back(f);
    label n = 0;
    for (label p = 0; p < m.nPoints(); ++p) {
        const auto& pc = pointCells[static_cast<std::size_t>(p)];
        if (pc.size() <= 1) continue;
        std::map<label, label> parent;
        for (label c : pc) parent[c] = c;
        std::function<label(label)> find = [&](label x) { return parent[x] == x ? x : parent[x] = find(parent[x]); };
        for (label f : pointIntFaces[static_cast<std::size_t>(p)])
            parent[find(m.owner[static_cast<std::size_t>(f)])] = find(m.neighbour[static_cast<std::size_t>(f)]);
        std::set<label> roots;
        for (label c : pc) roots.insert(find(c));
        if (roots.size() > 1) ++n;
    }
    return n;
}

// Pairs of boundary faces with the same points (baffles).
// localPointRegion::findDuplicateFacePairs: boundary faces on the same
// points, by the lower face.
std::vector<std::pair<label, label> > duplicateFaces(const PolyMesh& m) {
    std::vector<std::pair<label, label> > out;
    if (of13Mode()) {
        // OpenFOAM 13 localPointRegion::findDuplicateFaces: isDuplicate
        // does not compare the sizes, so a boundary face whose points run
        // backwards through a later boundary face sharing its first point
        // (e.g. a triangle along a quad) also pairs with it.
        const label nInt = m.nInternalFaces(), nF = m.nFaces();
        std::vector<std::vector<label> > pointFaces(static_cast<std::size_t>(m.nPoints()));
        for (label f = nInt; f < nF; ++f)
            for (label k = 0; k < m.faceSize(f); ++k) {
                auto& pf = pointFaces[static_cast<std::size_t>(m.face(f)[k])];
                if (pf.empty() || pf.back() != f) pf.push_back(f);
            }
        auto isDuplicate = [&](label f0, label f1, bool forward) {
            const label n0 = m.faceSize(f0), n1 = m.faceSize(f1);
            const label* v0 = m.face(f0);
            const label* v1 = m.face(f1);
            label fp1 = -1;
            for (label k = 0; k < n1 && fp1 == -1; ++k)
                if (v1[k] == v0[0]) fp1 = k;
            if (fp1 == -1) return false;
            for (label fp0 = 0; fp0 < n0; ++fp0) {
                if (v0[fp0] != v1[fp1]) return false;
                fp1 = forward ? (fp1 + 1) % n1 : (fp1 + n1 - 1) % n1;
            }
            return true;
        };
        std::vector<label> dup(static_cast<std::size_t>(nF - nInt), -1);
        for (label b = nInt; b < nF; ++b)
            for (label o : pointFaces[static_cast<std::size_t>(m.face(b)[0])]) {
                if (o <= b) continue;
                if (isDuplicate(b, o, true)) io::refuse(kTool, "boundary faces with the same points in the same order");
                if (isDuplicate(b, o, false)) {
                    if (dup[static_cast<std::size_t>(b - nInt)] != -1 || dup[static_cast<std::size_t>(o - nInt)] != -1)
                        io::refuse(kTool, "three or more boundary faces on the same points");
                    dup[static_cast<std::size_t>(b - nInt)] = o;
                    dup[static_cast<std::size_t>(o - nInt)] = b;
                }
            }
        for (label b = nInt; b < nF; ++b) {
            const label o = dup[static_cast<std::size_t>(b - nInt)];
            if (o > b) out.emplace_back(b, o);
        }
        return out;
    }
    std::map<std::vector<label>, label> seen;
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
        std::vector<label> k(m.face(f), m.face(f) + m.faceSize(f));
        std::sort(k.begin(), k.end());
        const auto it = seen.find(k);
        if (it != seen.end())
            out.emplace_back(it->second, f);
        else
            seen[k] = f;
    }
    std::sort(out.begin(), out.end());
    return out;
}

label duplicateFacePairs(const PolyMesh& m) {
    std::map<std::vector<label>, label> seen;
    label n = 0;
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
        std::vector<label> k(m.face(f), m.face(f) + m.faceSize(f));
        std::sort(k.begin(), k.end());
        if (seen.count(k))
            ++n;
        else
            seen[k] = f;
    }
    return n;
}

// removePoints::countPointUsage: points on exactly two (nearly) aligned
// edges, or on none.
label straightEdgePoints(const PolyMesh& m, double minCos, std::vector<char>* flags = nullptr) {
    std::set<std::pair<label, label> > edgeSet;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (a > b) std::swap(a, b);
            edgeSet.insert({a, b});
        }
    }
    std::vector<std::vector<label> > pointNbrs(static_cast<std::size_t>(m.nPoints()));
    for (const auto& [a, b] : edgeSet) {
        pointNbrs[static_cast<std::size_t>(a)].push_back(b);
        pointNbrs[static_cast<std::size_t>(b)].push_back(a);
    }
    std::vector<char> canDelete(static_cast<std::size_t>(m.nPoints()), 0);
    for (label p = 0; p < m.nPoints(); ++p) {
        const auto& nb = pointNbrs[static_cast<std::size_t>(p)];
        if (nb.empty()) {
            canDelete[static_cast<std::size_t>(p)] = 1;
        } else if (nb.size() == 2) {
            const Vec3 c = m.points[static_cast<std::size_t>(p)];
            Vec3 e0 = c - m.points[static_cast<std::size_t>(nb[0])], e1 = m.points[static_cast<std::size_t>(nb[1])] - c;
            const double m0 = std::sqrt(e0.x * e0.x + e0.y * e0.y + e0.z * e0.z),
                         m1 = std::sqrt(e1.x * e1.x + e1.y * e1.y + e1.z * e1.z);
            if (m0 > fk::rootVSmall() && m1 > fk::rootVSmall() &&
                (e0.x * e1.x + e0.y * e1.y + e0.z * e1.z) / (m0 * m1) > minCos)
                canDelete[static_cast<std::size_t>(p)] = 1;
        }
    }
    for (label f = 0; f < m.nFaces(); ++f) {
        label nCollapse = 0;
        for (label i = 0; i < m.faceSize(f); ++i) nCollapse += canDelete[static_cast<std::size_t>(m.face(f)[i])];
        if (m.faceSize(f) - nCollapse < 3)
            for (label i = 0; i < m.faceSize(f) && nCollapse > 0; ++i)
                if (canDelete[static_cast<std::size_t>(m.face(f)[i])]) {
                    canDelete[static_cast<std::size_t>(m.face(f)[i])] = 0;
                    --nCollapse;
                }
    }
    {
        // syncPointList(andEqOp) over the cyclic pairs.
        std::vector<label> keep(canDelete.size());
        for (std::size_t p = 0; p < keep.size(); ++p) keep[p] = canDelete[p] ? 0 : 1;
        syncCoupledPointMax(m, keep);
        for (std::size_t p = 0; p < keep.size(); ++p) canDelete[p] = static_cast<char>(keep[p] == 0);
    }
    const label n = static_cast<label>(std::count(canDelete.begin(), canDelete.end(), 1));
    if (flags) *flags = std::move(canDelete);
    return n;
}

std::uint64_t edgeKey64(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint32_t>(b);
}

using cutter::foamEdgeNumbers;

// The outside loop of a set of faces (indirectPrimitivePatch::edgeLoops and
// combineFaces::getOutsideFace): the boundary edges walked from the start of
// the first boundary edge (first face, first such edge) in that face's
// direction. Returns false when the faces do not form one manifold loop.
bool outsideFace(const PolyMesh& m, const std::vector<label>& setFaces, std::vector<label>& loop) {
    std::map<std::pair<label, label>, int> count;  // undirected edge -> number of faces
    for (label f : setFaces) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (a > b) std::swap(a, b);
            ++count[{a, b}];
        }
    }
    std::map<label, std::vector<label> > next;  // boundary edges in face direction
    std::size_t nBoundary = 0;
    label start = -1, second = -1;
    for (label f : setFaces) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            const label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (count[{std::min(a, b), std::max(a, b)}] != 1) continue;
            next[a].push_back(b);
            ++nBoundary;
            if (start < 0) {
                start = a;
                second = b;
            }
        }
    }
    if (start < 0) return false;
    for (const auto& [p, nb] : next)
        if (nb.size() != 1) return false;  // non-manifold point
    loop.assign(1, start);
    label cur = second;
    while (cur != start) {
        if (loop.size() > nBoundary) return false;
        loop.push_back(cur);
        const auto it = next.find(cur);
        if (it == next.end()) return false;
        cur = it->second[0];
    }
    return loop.size() == nBoundary;  // one loop only
}

// combineFaces::convexFace.
bool convexFace(double minConcaveCos, const std::vector<Vec3>& pts, const std::vector<label>& f, const Vec3& areaNorm) {
    auto sub = [](const Vec3& a, const Vec3& b) { return Vec3{a.x - b.x, a.y - b.y, a.z - b.z}; };
    auto mag = [](const Vec3& a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); };
    auto dot = [](const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; };
    auto cross = [](const Vec3& a, const Vec3& b) {
        return Vec3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    };
    const double kSmall = fk::small(), kVSmall = fk::vSmall();
    const std::size_t n = f.size();
    Vec3 ePrev = sub(pts[static_cast<std::size_t>(f[0])], pts[static_cast<std::size_t>(f[n - 1])]);
    double magEPrev = mag(ePrev);
    ePrev = Vec3{ePrev.x / (magEPrev + kVSmall), ePrev.y / (magEPrev + kVSmall), ePrev.z / (magEPrev + kVSmall)};
    for (std::size_t i = 0; i < n; ++i) {
        Vec3 e10 = sub(pts[static_cast<std::size_t>(f[(i + 1) % n])], pts[static_cast<std::size_t>(f[i])]);
        const double magE10 = mag(e10);
        e10 = Vec3{e10.x / (magE10 + kVSmall), e10.y / (magE10 + kVSmall), e10.z / (magE10 + kVSmall)};
        if (magEPrev > kSmall && magE10 > kSmall) {
            if (dot(cross(ePrev, e10), areaNorm) < 0 && dot(ePrev, e10) < minConcaveCos) return false;
        }
        ePrev = e10;
        magEPrev = magE10;
    }
    return true;
}

// OpenFOAM 13 builds its search trees in the deterministic extend(1e-4)
// box (v1912: a random one).
bool& of13Mode() {
    static bool on = false;
    return on;
}
octree::Box treeDomain(const std::vector<Vec3>& pts) {
    return of13Mode() ? octree::searchDomain13(pts) : octree::searchDomain(pts);
}

// ------------------------------------------------------------ snapping helpers

// face::centre (OpenFOAM's face class; differs in rounding from the
// primitiveMesh face centres).
Vec3 ofFaceCentre(const std::vector<Vec3>& p, const label* f, label n) {
    if (n == 3) {
        const Vec3 s =
            p[static_cast<std::size_t>(f[0])] + p[static_cast<std::size_t>(f[1])] + p[static_cast<std::size_t>(f[2])];
        return (1.0 / 3.0) * s;
    }
    Vec3 c{0, 0, 0};
    for (label i = 0; i < n; ++i) c += p[static_cast<std::size_t>(f[i])];
    c /= static_cast<double>(n);
    if (foundationGeometry()) {
        // OpenFOAM 13 face::areaAndCentre: triangle areas projected on the
        // face normal as weights.
        Vec3 sumA{0, 0, 0};
        for (label i = 0; i < n; ++i) {
            const Vec3& a = p[static_cast<std::size_t>(f[i])];
            const Vec3& next = p[static_cast<std::size_t>(f[(i + 1) % n])];
            sumA += crossV(next - a, c - a);
        }
        const double magA = std::sqrt(dotV(sumA, sumA));
        const Vec3 hat = magA > 0 ? sumA / magA : Vec3{0, 0, 0};
        double sumAn = 0;
        Vec3 sumAnc{0, 0, 0};
        for (label i = 0; i < n; ++i) {
            const Vec3& a = p[static_cast<std::size_t>(f[i])];
            const Vec3& next = p[static_cast<std::size_t>(f[(i + 1) % n])];
            const double an = dotV(crossV(next - a, c - a), hat);
            sumAn += an;
            sumAnc += an * (a + next + c);
        }
        return sumAn > fk::vSmall() ? (1.0 / 3.0) * sumAnc / sumAn : c;
    }
    double sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (label i = 0; i < n; ++i) {
        const Vec3& a = p[static_cast<std::size_t>(f[i])];
        const Vec3& next = p[static_cast<std::size_t>(f[(i + 1) % n])];
        const Vec3 ttc = a + next + c;
        const Vec3 cr = crossV(a - c, next - c);
        const double ta = std::sqrt(dotV(cr, cr));
        sumA += ta;
        sumAc += ta * ttc;
    }
    if (sumA > fk::vSmall()) return sumAc / (3.0 * sumA);
    return c;
}

// face::areaNormal.
Vec3 ofFaceAreaNormal(const std::vector<Vec3>& p, const label* f, label n) {
    auto tri = [](const Vec3& a, const Vec3& b, const Vec3& c) { return 0.5 * crossV(b - a, c - a); };
    if (n == 3)
        return tri(p[static_cast<std::size_t>(f[0])], p[static_cast<std::size_t>(f[1])],
                   p[static_cast<std::size_t>(f[2])]);
    Vec3 c{0, 0, 0};
    for (label i = 0; i < n; ++i) c += p[static_cast<std::size_t>(f[i])];
    c /= static_cast<double>(n);
    Vec3 s{0, 0, 0};
    if (foundationGeometry()) {
        // OpenFOAM 13 face::area: halved after summing.
        for (label i = 0; i < n; ++i) {
            const Vec3& a = p[static_cast<std::size_t>(f[i])];
            s += crossV(p[static_cast<std::size_t>(f[(i + 1) % n])] - a, c - a);
        }
        return 0.5 * s;
    }
    for (label i = 0; i < n; ++i)
        s += tri(p[static_cast<std::size_t>(f[i])], p[static_cast<std::size_t>(f[(i + 1) % n])], c);
    return s;
}

// vector::normalise / normalised (zero below ROOTVSMALL).
Vec3 ofNormalised(const Vec3& v) {
    const double s = std::sqrt(dotV(v, v));
    return s < fk::rootVSmall() ? Vec3{0, 0, 0} : v / s;
}

double magV(const Vec3& v) { return std::sqrt(dotV(v, v)); }

// An indirectPrimitivePatch: faces, mesh points in order of first use,
// point -> faces (ascending local face).
struct SnapPatch {
    std::vector<label> faces;
    std::vector<label> meshPoints;
    std::vector<std::vector<label> > pointFaces;
    std::vector<label> pointMap;  // mesh point -> local point (-1)
};

SnapPatch makeSnapPatch(const PolyMesh& m, const std::vector<label>& faces) {
    SnapPatch pp;
    pp.faces = faces;
    pp.pointMap.assign(static_cast<std::size_t>(m.nPoints()), -1);
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const label f = faces[i];
        for (label k = 0; k < m.faceSize(f); ++k) {
            const label p = m.face(f)[k];
            label& lp = pp.pointMap[static_cast<std::size_t>(p)];
            if (lp == -1) {
                lp = static_cast<label>(pp.meshPoints.size());
                pp.meshPoints.push_back(p);
                pp.pointFaces.emplace_back();
            }
            auto& pf = pp.pointFaces[static_cast<std::size_t>(lp)];
            if (pf.empty() || pf.back() != static_cast<label>(i)) pf.push_back(static_cast<label>(i));
        }
    }
    return pp;
}

// PrimitivePatch edge numbering (internal edges face by face, ordered by
// their lowest neighbouring face, then boundary edges in face order); per
// local point the other ends of its edges in ascending edge order.
std::vector<std::pair<label, label> > patchEdgesOrdered(const PolyMesh& m, const SnapPatch& pp) {
    const std::size_t nF = pp.faces.size();
    std::vector<std::vector<label> > lf(nF);
    for (std::size_t f = 0; f < nF; ++f) {
        const label mf = pp.faces[f];
        for (label k = 0; k < m.faceSize(mf); ++k)
            lf[f].push_back(pp.pointMap[static_cast<std::size_t>(m.face(mf)[k])]);
    }
    auto edgeOf = [&](std::size_t f, std::size_t i) {
        const auto& F = lf[f];
        return std::make_pair(F[i], F[(i + 1) % F.size()]);
    };
    auto sameEdge = [](std::pair<label, label> a, std::pair<label, label> b) {
        return (a.first == b.first && a.second == b.second) || (a.first == b.second && a.second == b.first);
    };
    std::vector<std::vector<label> > faceEdges(nF);
    for (std::size_t f = 0; f < nF; ++f) faceEdges[f].assign(lf[f].size(), -1);
    std::vector<std::pair<label, label> > edges;
    for (std::size_t f = 0; f < nF; ++f) {
        const std::size_t nE = lf[f].size();
        std::vector<std::vector<label> > neiFaces(nE), edgeOfNei(nE);
        label nNbr = 0;
        for (std::size_t e = 0; e < nE; ++e) {
            if (faceEdges[f][e] >= 0) continue;
            bool found = false;
            const auto ed = edgeOf(f, e);
            for (label nf : pp.pointFaces[static_cast<std::size_t>(ed.first)]) {
                if (nf <= static_cast<label>(f)) continue;
                for (std::size_t ne = 0; ne < lf[static_cast<std::size_t>(nf)].size(); ++ne)
                    if (sameEdge(edgeOf(static_cast<std::size_t>(nf), ne), ed)) {
                        found = true;
                        neiFaces[e].push_back(nf);
                        edgeOfNei[e].push_back(static_cast<label>(ne));
                    }
            }
            if (found) ++nNbr;
        }
        for (label k = 0; k < nNbr; ++k) {
            label next = -1, minNei = static_cast<label>(nF);
            for (std::size_t e = 0; e < nE; ++e)
                if (!neiFaces[e].empty() && neiFaces[e][0] < minNei) {
                    next = static_cast<label>(e);
                    minNei = neiFaces[e][0];
                }
            const std::size_t ne = static_cast<std::size_t>(next);
            const label id = static_cast<label>(edges.size());
            edges.push_back(edgeOf(f, ne));
            faceEdges[f][ne] = id;
            for (std::size_t c = 0; c < neiFaces[ne].size(); ++c)
                faceEdges[static_cast<std::size_t>(neiFaces[ne][c])][static_cast<std::size_t>(edgeOfNei[ne][c])] = id;
            neiFaces[ne].clear();
            edgeOfNei[ne].clear();
        }
    }
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t e = 0; e < faceEdges[f].size(); ++e)
            if (faceEdges[f][e] < 0) {
                faceEdges[f][e] = static_cast<label>(edges.size());
                edges.push_back(edgeOf(f, e));
            }
    return edges;
}
std::vector<std::vector<label> > patchPointEdgeNbrs(const PolyMesh& m, const SnapPatch& pp) {
    const std::vector<std::pair<label, label> > edges = patchEdgesOrdered(m, pp);
    std::vector<std::vector<label> > nbrs(pp.meshPoints.size());
    for (const auto& [a, b] : edges) {
        nbrs[static_cast<std::size_t>(a)].push_back(b);
        nbrs[static_cast<std::size_t>(b)].push_back(a);
    }
    return nbrs;
}

// PrimitivePatch::pointNormals: normalised sum of the unit face normals.
std::vector<Vec3> patchPointNormals(const PolyMesh& m, const SnapPatch& pp) {
    std::vector<Vec3> fn(pp.faces.size());
    for (std::size_t i = 0; i < pp.faces.size(); ++i)
        fn[i] = ofNormalised(ofFaceAreaNormal(m.points, m.face(pp.faces[i]), m.faceSize(pp.faces[i])));
    std::vector<Vec3> n(pp.meshPoints.size(), Vec3{0, 0, 0});
    for (std::size_t p = 0; p < n.size(); ++p) {
        for (label f : pp.pointFaces[p]) n[p] += fn[static_cast<std::size_t>(f)];
        n[p] = ofNormalised(n[p]);
    }
    return n;
}

// basicSymmetryPointPatchField::evaluate on one value:
// (v + (I - 2 n n) & v)/2.
Vec3 slipProject(const Vec3& v, const Vec3& n) {
    const double xx = 1 - 2.0 * (n.x * n.x), xy = -(2.0 * (n.x * n.y)), xz = -(2.0 * (n.x * n.z));
    const double yx = -(2.0 * (n.y * n.x)), yy = 1 - 2.0 * (n.y * n.y), yz = -(2.0 * (n.y * n.z));
    const double zx = -(2.0 * (n.z * n.x)), zy = -(2.0 * (n.z * n.y)), zz = 1 - 2.0 * (n.z * n.z);
    const Vec3 t{xx * v.x + xy * v.y + xz * v.z, yx * v.x + yy * v.y + yz * v.z, zx * v.x + zy * v.y + zz * v.z};
    return Vec3{(v.x + t.x) / 2.0, (v.y + t.y) / 2.0, (v.z + t.z) / 2.0};
}

// displacementPointSmoothingMotionSolver::solve with the laplacian
// pointSmoother and every face moved: per iteration the geometry at
// p0 + disp (polyMeshGeometry), every boundary point to the average of its
// boundary face centres, every other point to the average of its cell
// centres, then the displacement conditions (bc); then relax (no factors)
// and the conditions again.
void laplacianPointSmoothing(const PolyMesh& mesh, const std::vector<Vec3>& p0, std::vector<Vec3>& disp, label nIter,
                             const std::function<void(std::vector<Vec3>&)>& bc) {
    const label nPt = mesh.nPoints(), nFc = mesh.nFaces(), nIFc = mesh.nInternalFaces();
    const auto cellsF = quality::cellFaces(mesh);
    std::vector<std::vector<label> > pointCells(static_cast<std::size_t>(nPt));
    for (label c = 0; c < mesh.nCells; ++c) {
        std::set<label> pts;
        for (label f : cellsF[static_cast<std::size_t>(c)])
            for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
        for (label q : pts) pointCells[static_cast<std::size_t>(q)].push_back(c);
    }
    std::vector<Vec3> pts(static_cast<std::size_t>(nPt));
    std::vector<Vec3> fc(static_cast<std::size_t>(nFc)), fa(static_cast<std::size_t>(nFc));
    std::vector<Vec3> cc(static_cast<std::size_t>(mesh.nCells));
    std::vector<label> counts(static_cast<std::size_t>(nPt));
    for (label it = 0; it < nIter; ++it) {
        for (label q = 0; q < nPt; ++q)
            pts[static_cast<std::size_t>(q)] = p0[static_cast<std::size_t>(q)] + disp[static_cast<std::size_t>(q)];
        // polyMeshGeometry::correct
        for (label f = 0; f < nFc; ++f)
            geom::faceCentreAndArea(mesh.face(f), mesh.faceSize(f), pts.data(), false, fc[static_cast<std::size_t>(f)],
                                    fa[static_cast<std::size_t>(f)]);
        for (label c = 0; c < mesh.nCells; ++c) {
            const auto& cf = cellsF[static_cast<std::size_t>(c)];
            Vec3 cEst{0, 0, 0};
            Vec3 bbMin{1e300, 1e300, 1e300}, bbMax{-1e300, -1e300, -1e300};
            for (label f : cf) {
                const Vec3& x = fc[static_cast<std::size_t>(f)];
                cEst += x;
                bbMin = Vec3{std::min(bbMin.x, x.x), std::min(bbMin.y, x.y), std::min(bbMin.z, x.z)};
                bbMax = Vec3{std::max(bbMax.x, x.x), std::max(bbMax.y, x.y), std::max(bbMax.z, x.z)};
            }
            cEst /= double(cf.size());
            double vol = 0;
            Vec3 sumC{0, 0, 0};
            for (label f : cf) {
                const Vec3& x = fc[static_cast<std::size_t>(f)];
                double pyr3Vol = dotV(fa[static_cast<std::size_t>(f)], x - cEst);
                if (mesh.owner[static_cast<std::size_t>(f)] != c) pyr3Vol = -pyr3Vol;
                vol += pyr3Vol;
                const Vec3 pCtr = (3.0 / 4.0) * x + (1.0 / 4.0) * cEst;
                sumC += pyr3Vol * pCtr;
            }
            Vec3 res = cEst;
            if (std::abs(vol) > fk::vSmall()) {
                const Vec3 x = sumC / vol;
                if (x.x >= bbMin.x && x.y >= bbMin.y && x.z >= bbMin.z && x.x <= bbMax.x && x.y <= bbMax.y &&
                    x.z <= bbMax.z)
                    res = x;
            }
            cc[static_cast<std::size_t>(c)] = res;
        }
        // laplacianPointSmoother::calculate
        std::fill(disp.begin(), disp.end(), Vec3{0, 0, 0});
        std::fill(counts.begin(), counts.end(), 0);
        for (label f = nIFc; f < nFc; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const std::size_t q = static_cast<std::size_t>(mesh.face(f)[k]);
                disp[q] += fc[static_cast<std::size_t>(f)] - p0[q];
                ++counts[q];
            }
        for (label f = 0; f < nIFc; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const std::size_t q = static_cast<std::size_t>(mesh.face(f)[k]);
                if (counts[q] != 0) continue;
                for (label c : pointCells[q]) {
                    disp[q] += cc[static_cast<std::size_t>(c)] - p0[q];
                    ++counts[q];
                }
            }
        for (label q = 0; q < nPt; ++q)
            if (counts[static_cast<std::size_t>(q)] != 0)
                disp[static_cast<std::size_t>(q)] /= double(counts[static_cast<std::size_t>(q)]);
        bc(disp);
    }
    // relax (no factors), constrain.
    std::vector<Vec3> relaxed(static_cast<std::size_t>(nPt));
    for (label q = 0; q < nPt; ++q)
        relaxed[static_cast<std::size_t>(q)] = p0[static_cast<std::size_t>(q)] + disp[static_cast<std::size_t>(q)];
    for (label q = 0; q < nPt; ++q)
        disp[static_cast<std::size_t>(q)] = relaxed[static_cast<std::size_t>(q)] - p0[static_cast<std::size_t>(q)];
    bc(disp);
}

// v2412 surfaceWriters::vtkWriter (legacy-free XML PolyData, binary) of
// some mesh faces: <name>.vtp with local points in order of first use.
void writeFacesVtp(const fs::path& name, const PolyMesh& mesh, const std::vector<label>& faces) {
    std::vector<label> map(static_cast<std::size_t>(mesh.nPoints()), -1);
    std::vector<float> pts;
    std::vector<std::int32_t> conn, offs;
    for (label f : faces) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        for (label k = 0; k < n; ++k) {
            label& m = map[static_cast<std::size_t>(v[k])];
            if (m < 0) {
                m = static_cast<label>(pts.size() / 3);
                const Vec3& x = mesh.points[static_cast<std::size_t>(v[k])];
                pts.push_back(static_cast<float>(x.x));
                pts.push_back(static_cast<float>(x.y));
                pts.push_back(static_cast<float>(x.z));
            }
            conn.push_back(static_cast<std::int32_t>(m));
        }
        offs.push_back(static_cast<std::int32_t>(conn.size()));
    }
    const fs::path file = name.string() + ".vtp";
    fs::create_directories(file.parent_path());
    std::ofstream os(file, std::ios::binary);
    if (!os) fatal("cannot write " + file.string());
    os << "<?xml version='1.0'?>\n<!-- " << name.filename().string() << " -->\n"
       << "<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
       << "  <PolyData>\n    <Piece NumberOfPoints='" << pts.size() / 3 << "' NumberOfPolys='" << faces.size()
       << "'>\n      <Points>\n        <DataArray type='Float32' Name='Points' NumberOfComponents='3' "
          "format='binary'>\n";
    functionObjects::vtkxml::writeData(os, pts, false, 6);
    // (OpenFOAM's connectivity byte count is four times too large.)
    os << "        </DataArray>\n      </Points>\n      <Polys>\n"
       << "        <DataArray type='Int32' Name='connectivity' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, conn, false, 6, 4);
    os << "        </DataArray>\n        <DataArray type='Int32' Name='offsets' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, offs, false, 6);
    os << "        </DataArray>\n      </Polys>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

// v2412 holeToFace::calcClosure (one domain, no coupled patches): the
// faces that separate the location zones (zoneCells: per zone the cells of
// its points, -1 for a point outside the mesh) when every other cell is a
// candidate hole cell and blockedFaces (ascending) the walls, eroded; per
// closure face the index into blockedFaces of the wall face it was reached
// from by a PatchEdgeFaceWave over the closure faces (-1 if none).
struct HoleClosure {
    std::vector<label> faces;      // ascending
    std::vector<label> toBlocked;  // per closure face
};
HoleClosure holeClosure(const PolyMesh& mesh, const std::vector<std::vector<label> >& cellsF,
                        const std::vector<std::vector<label> >& zoneCells, const std::vector<label>& blockedFaces,
                        bool erode) {
    const label nF = mesh.nFaces(), nInt = mesh.nInternalFaces(), nC = mesh.nCells;
    if (zoneCells.size() < 2) fatal("single region only");
    if (zoneCells.size() > 31) fatal("only support < 32 locations in mesh.");
    std::vector<char> isSurfaceFace(static_cast<std::size_t>(nF), 0);
    for (label f : blockedFaces) isSurfaceFace[static_cast<std::size_t>(f)] = 1;
    auto owner = [&](label f) { return mesh.owner[static_cast<std::size_t>(f)]; };
    auto nbr = [&](label f) { return mesh.neighbour[static_cast<std::size_t>(f)]; };
    // calculateDistance: FaceCellWave<topoDistanceData> = a breadth-first
    // walk (+1 per face crossed into a cell's other faces).
    auto distance = [&](const std::vector<label>& seeds, const std::vector<char>& blockedCell,
                        const std::vector<char>& blockedFace, std::vector<label>& cellDist,
                        std::vector<label>& faceDist) {
        std::vector<label> fd(static_cast<std::size_t>(nF), -1), cd(static_cast<std::size_t>(nC), -1);
        for (label c = 0; c < nC; ++c)
            if (blockedCell[static_cast<std::size_t>(c)]) cd[static_cast<std::size_t>(c)] = 0;
        for (label f = 0; f < nF; ++f)
            if (blockedFace[static_cast<std::size_t>(f)]) fd[static_cast<std::size_t>(f)] = 0;
        std::vector<label> front;
        for (label f : seeds) {
            fd[static_cast<std::size_t>(f)] = 0;
            front.push_back(f);
        }
        while (!front.empty()) {
            std::vector<label> cells;
            for (label f : front) {
                const label d = fd[static_cast<std::size_t>(f)];
                for (label c : {owner(f), f < nInt ? nbr(f) : label(-1)}) {
                    if (c < 0 || cd[static_cast<std::size_t>(c)] != -1) continue;
                    cd[static_cast<std::size_t>(c)] = d;
                    cells.push_back(c);
                }
            }
            front.clear();
            for (label c : cells)
                for (label f : cellsF[static_cast<std::size_t>(c)])
                    if (fd[static_cast<std::size_t>(f)] == -1) {
                        fd[static_cast<std::size_t>(f)] = cd[static_cast<std::size_t>(c)] + 1;
                        front.push_back(f);
                    }
        }
        for (label c = 0; c < nC; ++c)
            if (!blockedCell[static_cast<std::size_t>(c)] && cd[static_cast<std::size_t>(c)] != -1)
                cellDist[static_cast<std::size_t>(c)] = cd[static_cast<std::size_t>(c)];
        for (label f = 0; f < nF; ++f)
            if (!blockedFace[static_cast<std::size_t>(f)] && fd[static_cast<std::size_t>(f)] != -1)
                faceDist[static_cast<std::size_t>(f)] = fd[static_cast<std::size_t>(f)];
    };
    // findClosure
    std::vector<char> isHoleCell(static_cast<std::size_t>(nC), 1);
    for (const auto& zc : zoneCells)
        for (label c : zc)
            if (c != -1) isHoleCell[static_cast<std::size_t>(c)] = 0;
    std::vector<char> notHoleCell(static_cast<std::size_t>(nC));
    for (label c = 0; c < nC; ++c) notHoleCell[static_cast<std::size_t>(c)] = !isHoleCell[static_cast<std::size_t>(c)];
    std::vector<label> surfaceCellDist(static_cast<std::size_t>(nC), -1),
        surfaceFaceDist(static_cast<std::size_t>(nF), -1);
    distance(blockedFaces, notHoleCell, std::vector<char>(static_cast<std::size_t>(nF), 0), surfaceCellDist,
             surfaceFaceDist);
    std::vector<unsigned> locationFaces(static_cast<std::size_t>(nF), 0u);
    for (std::size_t z = 0; z < zoneCells.size(); ++z) {
        std::vector<label> cellDist(static_cast<std::size_t>(nC), -1), faceDist(static_cast<std::size_t>(nF), -1);
        std::vector<char> isSeed(static_cast<std::size_t>(nF), 0);
        for (label c : zoneCells[z]) {
            if (c == -1) continue;
            cellDist[static_cast<std::size_t>(c)] = 0;
            for (label f : cellsF[static_cast<std::size_t>(c)]) {
                isSeed[static_cast<std::size_t>(f)] = 1;
                faceDist[static_cast<std::size_t>(f)] = 0;
            }
        }
        std::vector<label> seeds;
        for (label f = 0; f < nF; ++f)
            if (isSeed[static_cast<std::size_t>(f)]) seeds.push_back(f);
        distance(seeds, isHoleCell, isSurfaceFace, cellDist, faceDist);
        const unsigned mask = 1u << z;
        for (label f = 0; f < nF; ++f)
            if (faceDist[static_cast<std::size_t>(f)] >= 0) locationFaces[static_cast<std::size_t>(f)] |= mask;
    }
    auto frontFaces = [&]() {
        std::vector<label> fr;
        for (label f = 0; f < nInt; ++f) {
            if (isSurfaceFace[static_cast<std::size_t>(f)]) continue;
            if (isHoleCell[static_cast<std::size_t>(owner(f))] == isHoleCell[static_cast<std::size_t>(nbr(f))])
                continue;
            const unsigned m = locationFaces[static_cast<std::size_t>(f)];
            if (m == 0u) fatal("holeToFace: face " + std::to_string(f) + " not any front");
            if (__builtin_popcount(m) == 1) fr.push_back(f);
        }
        return fr;  // uncoupled boundary faces see their own cell: never a front
    };
    std::vector<label> isFront = frontFaces();
    label surfaceDist = -1;
    for (label d : surfaceCellDist) surfaceDist = std::max(surfaceDist, d);
    while (surfaceDist >= 0) {
        label nChanged = 0;
        for (label f : isFront) {
            const label own = owner(f);
            auto take = [&](label c) {
                isHoleCell[static_cast<std::size_t>(c)] = 0;
                ++nChanged;
                const unsigned m = locationFaces[static_cast<std::size_t>(f)];
                for (label fi : cellsF[static_cast<std::size_t>(c)]) locationFaces[static_cast<std::size_t>(fi)] |= m;
            };
            if (isHoleCell[static_cast<std::size_t>(own)]) {
                if (surfaceCellDist[static_cast<std::size_t>(own)] >= surfaceDist) take(own);
            } else if (f < nInt) {
                const label nei = nbr(f);
                if (isHoleCell[static_cast<std::size_t>(nei)] &&
                    surfaceCellDist[static_cast<std::size_t>(nei)] >= surfaceDist)
                    take(nei);
            }
        }
        if (nChanged == 0)
            --surfaceDist;
        else
            isFront = frontFaces();
    }
    std::vector<char> isClosing(static_cast<std::size_t>(nF), 0);
    for (label f = 0; f < nF; ++f)
        if (__builtin_popcount(locationFaces[static_cast<std::size_t>(f)]) >= 2 &&
            surfaceFaceDist[static_cast<std::size_t>(f)] != 0)
            isClosing[static_cast<std::size_t>(f)] = 1;
    if (erode) {
        // erodeSet
        std::vector<char> isSetCell(static_cast<std::size_t>(nC), 0);
        for (label f = 0; f < nF; ++f)
            if (isClosing[static_cast<std::size_t>(f)]) {
                isSetCell[static_cast<std::size_t>(owner(f))] = 1;
                if (f < nInt) isSetCell[static_cast<std::size_t>(nbr(f))] = 1;
            }
        std::vector<char> eroded = isClosing;
        for (label c = 0; c < nC; ++c) {
            if (!isSetCell[static_cast<std::size_t>(c)]) continue;
            const auto& cf = cellsF[static_cast<std::size_t>(c)];
            label nBlocked = 0, nSurf = 0;
            for (label f : cf) {
                if (eroded[static_cast<std::size_t>(f)])
                    ++nBlocked;
                else if (isSurfaceFace[static_cast<std::size_t>(f)])
                    ++nSurf;
            }
            if (nSurf + nBlocked == static_cast<label>(cf.size()))
                for (label f : cf) eroded[static_cast<std::size_t>(f)] = 0;
        }
        for (label c = 0; c < nC; ++c) {
            if (!isSetCell[static_cast<std::size_t>(c)]) continue;
            const auto& cf = cellsF[static_cast<std::size_t>(c)];
            label nBlocked = 0;
            for (label f : cf)
                if (eroded[static_cast<std::size_t>(f)]) ++nBlocked;
            if (nBlocked >= static_cast<label>(cf.size()) - 2)
                for (label f : cf) eroded[static_cast<std::size_t>(f)] = !eroded[static_cast<std::size_t>(f)];
        }
        isClosing = std::move(eroded);
    }
    HoleClosure hc;
    for (label f = 0; f < nF; ++f)
        if (isClosing[static_cast<std::size_t>(f)]) hc.faces.push_back(f);
    if (hc.faces.empty()) return hc;
    // calcClosure: per closure face the nearest wall face over the closure
    // patch (PatchEdgeFaceWave<edgeTopoDistanceData>, seeded on the edges
    // shared with wall faces by their first wall face).
    std::vector<std::vector<label> > fl(hc.faces.size());
    for (std::size_t i = 0; i < hc.faces.size(); ++i)
        fl[i].assign(mesh.face(hc.faces[i]), mesh.face(hc.faces[i]) + mesh.faceSize(hc.faces[i]));
    const PrimitivePatch pp(fl);
    std::map<std::pair<label, label>, label> edgeMap;
    for (std::size_t i = 0; i < blockedFaces.size(); ++i) {
        const label f = blockedFaces[i];
        const label n = mesh.faceSize(f);
        for (label k = 0; k < n; ++k) {
            label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % n];
            if (a > b) std::swap(a, b);
            edgeMap.emplace(std::make_pair(a, b), static_cast<label>(i));
        }
    }
    std::vector<label> edgeData(pp.edges.size(), -1), faceData(hc.faces.size(), -1);
    std::vector<char> edgeValid(pp.edges.size(), 0), faceValid(hc.faces.size(), 0);
    std::vector<label> changedEdges, changedFaces;
    for (std::size_t e = 0; e < pp.edges.size(); ++e) {
        label a = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])],
              b = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])];
        if (a > b) std::swap(a, b);
        const auto it = edgeMap.find({a, b});
        if (it == edgeMap.end()) continue;
        edgeData[e] = it->second;
        edgeValid[e] = 1;
        changedEdges.push_back(static_cast<label>(e));
    }
    while (!changedEdges.empty()) {
        // edgeToFace
        for (label e : changedEdges)
            for (label fi : pp.edgeFaces[static_cast<std::size_t>(e)])
                if (!faceValid[static_cast<std::size_t>(fi)]) {
                    faceValid[static_cast<std::size_t>(fi)] = 1;
                    faceData[static_cast<std::size_t>(fi)] = edgeData[static_cast<std::size_t>(e)];
                    changedFaces.push_back(fi);
                }
        changedEdges.clear();
        // faceToEdge
        for (label fi : changedFaces)
            for (label e : pp.faceEdges[static_cast<std::size_t>(fi)])
                if (!edgeValid[static_cast<std::size_t>(e)]) {
                    edgeValid[static_cast<std::size_t>(e)] = 1;
                    edgeData[static_cast<std::size_t>(e)] = faceData[static_cast<std::size_t>(fi)];
                    changedEdges.push_back(e);
                }
        changedFaces.clear();
    }
    hc.toBlocked = faceData;
    return hc;
}

// Edge, face and point addressing of a triangulated surface for the side
// test; false when the surface is not closed (an edge without exactly two
// faces).
bool buildSideAddressing(const Shape& s) {
    if (!s.sideBuilt) {
        s.sideBuilt = true;
        const std::size_t nT = s.tf.size();
        s.faceNormals.resize(nT);
        s.faceEdges.resize(nT);
        std::map<std::pair<label, label>, label> edgeIndex;
        for (std::size_t t = 0; t < nT; ++t) {
            const auto& f = s.tf[t];
            const Vec3 &a = s.tp[static_cast<std::size_t>(f[0])], &b = s.tp[static_cast<std::size_t>(f[1])],
                       &c = s.tp[static_cast<std::size_t>(f[2])];
            const Vec3 n = 0.5 * crossV(b - a, c - a);
            const double m = magV(n);
            s.faceNormals[t] = m < fk::rootVSmall() ? Vec3{0, 0, 0} : n / m;
            for (int i = 0; i < 3; ++i) {
                const label p0 = f[static_cast<std::size_t>(i)], p1 = f[static_cast<std::size_t>((i + 1) % 3)];
                const auto key = std::make_pair(std::min(p0, p1), std::max(p0, p1));
                auto it = edgeIndex.find(key);
                if (it == edgeIndex.end()) {
                    it = edgeIndex.emplace(key, static_cast<label>(s.edges.size())).first;
                    s.edges.push_back({key.first, key.second});
                    s.edgeFaces.emplace_back();
                }
                s.edgeFaces[static_cast<std::size_t>(it->second)].push_back(static_cast<label>(t));
                s.faceEdges[t][static_cast<std::size_t>(i)] = it->second;
            }
        }
        s.pointEdges.assign(s.tp.size(), {});
        for (std::size_t e = 0; e < s.edges.size(); ++e)
            for (label q : s.edges[e]) s.pointEdges[static_cast<std::size_t>(q)].push_back(static_cast<label>(e));
        s.sideClosed = true;
        for (const auto& ef : s.edgeFaces)
            if (ef.size() != 2) s.sideClosed = false;
    }
    return s.sideClosed;
}

// orientedSurface::orient(s, outsidePt, true): every connected part made
// consistent with its lowest face (walk across two-face edges), then,
// part by part from the face nearest outsidePt, flipped so that outsidePt
// is not inside. Returns whether any triangle was flipped.
bool orientShell(Shape& s, const Vec3& outsidePt) {
    buildSideAddressing(s);
    const std::size_t nT = s.tf.size();
    enum { Unvisited = 0, NoFlip = 1, Flip = 2 };
    auto walk = [&](std::vector<int>& state, label start) {
        std::vector<label> faces{start};
        while (!faces.empty()) {
            std::vector<label> next;
            for (label f : faces)
                for (label e : s.faceEdges[static_cast<std::size_t>(f)]) {
                    const auto& ef = s.edgeFaces[static_cast<std::size_t>(e)];
                    if (ef.size() != 2) continue;
                    const label f0 = ef[0], f1 = ef[1];
                    const auto& ed = s.edges[static_cast<std::size_t>(e)];
                    auto dir = [&](label t) {
                        const auto& v = s.tf[static_cast<std::size_t>(t)];
                        for (int i = 0; i < 3; ++i)
                            if (v[static_cast<std::size_t>(i)] == ed[0])
                                return v[static_cast<std::size_t>((i + 1) % 3)] == ed[1];
                        return false;
                    };
                    const bool consistent = dir(f0) != dir(f1);
                    int& s0 = state[static_cast<std::size_t>(f0)];
                    int& s1 = state[static_cast<std::size_t>(f1)];
                    if (s0 == Unvisited && s1 != Unvisited) {
                        s0 = consistent ? s1 : (s1 == Flip ? NoFlip : Flip);
                        next.push_back(f0);
                    } else if (s0 != Unvisited && s1 == Unvisited) {
                        s1 = consistent ? s0 : (s0 == Flip ? NoFlip : Flip);
                        next.push_back(f1);
                    }
                }
            faces.swap(next);
        }
    };
    auto flipAll = [&](const std::vector<int>& state) {
        bool any = false;
        for (std::size_t t = 0; t < nT; ++t)
            if (state[t] == Flip) {
                std::swap(s.tf[t][0], s.tf[t][1]);
                any = true;
            }
        if (any) {
            s.sideBuilt = false;
            s.faceNormals.clear();
            s.faceEdges.clear();
            s.edges.clear();
            s.edgeFaces.clear();
            s.pointEdges.clear();
            buildSideAddressing(s);
        }
        return any;
    };
    std::vector<int> state(nT, Unvisited);
    for (std::size_t t = 0; t < nT; ++t)
        if (state[t] == Unvisited) {
            state[t] = NoFlip;
            walk(state, static_cast<label>(t));
        }
    const bool topoFlipped = flipAll(state);
    state.assign(nT, Unvisited);
    for (;;) {
        double minDist = 1e300;  // GREAT
        label minT = -1;
        for (std::size_t t = 0; t < nT; ++t) {
            if (state[t] != Unvisited) continue;
            const auto& f = s.tf[t];
            const double d = magV(triNearest(s.tp[static_cast<std::size_t>(f[0])], s.tp[static_cast<std::size_t>(f[1])],
                                             s.tp[static_cast<std::size_t>(f[2])], outsidePt) -
                                  outsidePt);
            if (d < minDist) {
                minDist = d;
                minT = static_cast<label>(t);
            }
        }
        if (minT == -1) break;
        state[static_cast<std::size_t>(minT)] = surfaceSideInside(s, outsidePt, minT) ? Flip : NoFlip;
        walk(state, minT);
    }
    return flipAll(state) || topoFlipped;
}

// triSurfaceTools::surfaceSide on the nearest triangle (an indexedOctree's
// cached node types agree with it for closed surfaces).
bool triSurfaceInside(const Shape& s, const Vec3& p) {
    buildSideAddressing(s);
    // Nearest triangle through the surface octree (unlimited distance).
    const LineHit nh = nearestOnShape(s, p, 1e300);
    if (!nh.hit) return false;
    const label bestT = nh.index;
    if (bestT < 0) return false;
    return surfaceSideInside(s, p, bestT);
}

// triSurfaceTools::surfaceSide(s, p, t) == INSIDE (UNKNOWN counts as not
// inside).
bool surfaceSideInside(const Shape& s, const Vec3& p, label bestT) {
    const std::size_t t = static_cast<std::size_t>(bestT);
    int bestType = 0, bestLabel = 0;
    const auto& tri = s.tf[t];
    const Vec3 bestP = triNearest(s.tp[static_cast<std::size_t>(tri[0])], s.tp[static_cast<std::size_t>(tri[1])],
                                  s.tp[static_cast<std::size_t>(tri[2])], p, bestType, bestLabel);
    auto edgeSide = [&](label e, const Vec3& nearest) {
        const auto& ef = s.edgeFaces[static_cast<std::size_t>(e)];
        if (ef.size() != 2) return false;  // UNKNOWN
        const Vec3 n =
            0.5 * (s.faceNormals[static_cast<std::size_t>(ef[0])] + s.faceNormals[static_cast<std::size_t>(ef[1])]);
        return !(dotV(p - nearest, n) > 0);
    };
    if (bestType == 0) return !(dotV(p - bestP, s.faceNormals[t]) > 0);
    if (bestType == 2) return edgeSide(s.faceEdges[t][static_cast<std::size_t>(bestLabel)], bestP);
    // Nearest to a vertex: the edge from it whose unit-length point is
    // nearest decides.
    const label pi = s.tf[t][static_cast<std::size_t>(bestLabel)];
    const Vec3& base = s.tp[static_cast<std::size_t>(pi)];
    label minE = -1;
    double minD = 1e300;
    for (label e : s.pointEdges[static_cast<std::size_t>(pi)]) {
        const auto& ed = s.edges[static_cast<std::size_t>(e)];
        const label other = ed[0] == pi ? ed[1] : ed[0];
        Vec3 ev = s.tp[static_cast<std::size_t>(other)] - base;
        const double m = magV(ev);
        if (m > fk::vSmall()) {
            ev = ev / m;
            const Vec3 d = p - (base + ev);
            const double dd = dotV(d, d);
            if (dd < minD) {
                minD = dd;
                minE = e;
            }
        }
    }
    if (minE < 0) return false;
    return edgeSide(minE, base);
}

void buildSurfaceTree(const Shape& sh) {
    if (sh.treeBuilt) return;
    sh.treeBuilt = true;
    std::vector<char> used(sh.tp.size(), 0);
    for (const auto& f : sh.tf)
        for (label v : f) used[static_cast<std::size_t>(v)] = 1;
    std::vector<Vec3> pts;
    for (std::size_t i = 0; i < sh.tp.size(); ++i)
        if (used[i]) pts.push_back(sh.tp[i]);
    if (sh.tf.empty()) return;
    sh.tree.build(
        treeDomain(pts), static_cast<label>(sh.tf.size()),
        [&](label t, const octree::Box& b) {
            const auto& f = sh.tf[static_cast<std::size_t>(t)];
            return (of13Mode() ? triOverlapsBox13 : triOverlapsBox)(sh.tp[static_cast<std::size_t>(f[0])],
                                                                    sh.tp[static_cast<std::size_t>(f[1])],
                                                                    sh.tp[static_cast<std::size_t>(f[2])], b);
        },
        10);
}

// triSurfaceRegionSearch::findNearest over all regions of a triangulated
// surface (searchableSurfacesQueries::findNearest with regionIndices):
// each region's octree within the original distance, a later region only
// when strictly nearer. The hit index is the triangle's index WITHIN its
// region (v1912 then takes normals of that global triangle).
// (only >= 0: that region alone, as with regionIndices (only).)
LineHit nearestOnShapeRegions(const Shape& sh, const Vec3& sample, double distSqr, label only = -1) {
    // searchableSurface::findNearest(..., regionIndices, ...) of analytic
    // surfaces ignores the regions.
    if (sh.type != "triSurface") return nearestOnShape(sh, sample, distSqr);
    if (!sh.regionTreesBuilt) {
        sh.regionTreesBuilt = true;
        const std::size_t nR = static_cast<std::size_t>(sh.nRegions());
        sh.regionTris.assign(nR, {});
        for (std::size_t t = 0; t < sh.tf.size(); ++t)
            sh.regionTris[static_cast<std::size_t>(sh.treg[t])].push_back(static_cast<label>(t));
        sh.regionTrees.resize(nR);
        for (std::size_t r = 0; r < nR; ++r) {
            const auto& tris = sh.regionTris[r];
            if (tris.empty()) continue;
            std::vector<char> used(sh.tp.size(), 0);
            for (label t : tris)
                for (label v : sh.tf[static_cast<std::size_t>(t)]) used[static_cast<std::size_t>(v)] = 1;
            std::vector<Vec3> pts;
            for (std::size_t i = 0; i < sh.tp.size(); ++i)
                if (used[i]) pts.push_back(sh.tp[i]);
            sh.regionTrees[r].build(
                treeDomain(pts), static_cast<label>(tris.size()),
                [&](label t, const octree::Box& b) {
                    const auto& f = sh.tf[static_cast<std::size_t>(tris[static_cast<std::size_t>(t)])];
                    return (of13Mode() ? triOverlapsBox13 : triOverlapsBox)(sh.tp[static_cast<std::size_t>(f[0])],
                                                                            sh.tp[static_cast<std::size_t>(f[1])],
                                                                            sh.tp[static_cast<std::size_t>(f[2])], b);
                },
                10);
        }
    }
    LineHit h;
    double hD2 = 0;
    for (std::size_t r = 0; r < sh.regionTris.size(); ++r) {
        if (only >= 0 && r != static_cast<std::size_t>(only)) continue;
        const auto& tris = sh.regionTris[r];
        if (tris.empty()) continue;
        Vec3 bestP{};
        const label idx = sh.regionTrees[r].findNearest(
            sample, distSqr, [&](const std::vector<label>& ids, const Vec3& smp, double& best, label& bi) {
                for (label li : ids) {
                    const auto& f = sh.tf[static_cast<std::size_t>(tris[static_cast<std::size_t>(li)])];
                    const Vec3 np =
                        triNearest(sh.tp[static_cast<std::size_t>(f[0])], sh.tp[static_cast<std::size_t>(f[1])],
                                   sh.tp[static_cast<std::size_t>(f[2])], smp);
                    const double dist = magV(np - smp);
                    const double d2 = dist * dist;
                    if (d2 < best) {
                        best = d2;
                        bi = li;
                        bestP = np;
                    }
                }
            });
        if (idx == -1) continue;
        const Vec3 d = bestP - sample;
        const double d2 = d.x * d.x + d.y * d.y + d.z * d.z;
        if (!h.hit || d2 < hD2) {
            h.hit = true;
            h.p = bestP;
            h.index = idx;
            hD2 = d2;
        }
    }
    return h;
}

// searchableSurface::findNearest within sqrt(distSqr) (strictly nearer for
// triangles, visited in triSurfaceSearch's octree order).
LineHit nearestOnShape(const Shape& sh, const Vec3& sample, double distSqr) {
    LineHit h;
    if (sh.type == "collection") {
        // Members searched without a limit (GREAT), kept if strictly nearer.
        double minDistSqr = distSqr;
        for (std::size_t m = 0; m < sh.sub.size(); ++m) {
            const LineHit lh = nearestOnShape(sh.sub[m], collToLocal(sh, m, sample), fk::great());
            if (!lh.hit) continue;
            const Vec3 gp = collToGlobal(sh, m, lh.p);
            const Vec3 d = gp - sample;
            const double dSqr = dotV(d, d);
            if (dSqr < minDistSqr) {
                minDistSqr = dSqr;
                h.hit = true;
                h.p = gp;
                h.index = lh.index + sh.subOffset[m];
            }
        }
        return h;
    }
    if (sh.type == "sphere") {
        const Vec3 n = sample - sh.a;
        const double magN = magV(n);
        const double dr = magN - sh.radius;
        if (distSqr >= dr * dr) {
            h.hit = true;
            h.p = magN < fk::rootVSmall() ? sh.a + Vec3{1, 0, 0} * sh.radius : sh.a + n / magN * sh.radius;
        }
        return h;
    }
    if (sh.type == "box") {
        // searchableBox::findNearest(bbMid, sample, distSqr)
        const Vec3 mid = 0.5 * (sh.a + sh.b);
        double p[3] = {sample.x, sample.y, sample.z}, nr[3] = {0, 0, 0};
        const double lo[3] = {sh.a.x, sh.a.y, sh.a.z}, hi[3] = {sh.b.x, sh.b.y, sh.b.z}, md[3] = {mid.x, mid.y, mid.z};
        label idx = -1;
        bool outside = false;
        for (int d = 0; d < 3; ++d) {
            if (p[d] < lo[d]) {
                p[d] = lo[d];
                idx = 2 * d;
                outside = true;
            } else if (p[d] > hi[d]) {
                p[d] = hi[d];
                idx = 2 * d + 1;
                outside = true;
            } else if (p[d] > md[d]) {
                nr[d] = hi[d];
            } else {
                nr[d] = lo[d];
            }
        }
        if (!outside) {
            const double dist[3] = {std::abs(p[0] - nr[0]), std::abs(p[1] - nr[1]), std::abs(p[2] - nr[2])};
            const int d = dist[0] < dist[1] ? (dist[0] < dist[2] ? 0 : 2) : (dist[1] < dist[2] ? 1 : 2);
            p[d] = nr[d];
            idx = nr[d] == lo[d] ? 2 * d : 2 * d + 1;
            if (nr[d] != lo[d] && nr[d] != hi[d]) fatal("searchableBox: point not on a box plane");
        }
        const Vec3 np{p[0], p[1], p[2]};
        const Vec3 dv = np - sample;
        if (dotV(dv, dv) > distSqr) return h;
        h.hit = true;
        h.p = np;
        h.index = idx;
        return h;
    }
    if (sh.type == "cylinder") {
        // searchableCylinder::findNearest
        const double ROOTVSMALL = fk::rootVSmall(), SMALL = fk::small();
        const auto [magDir, unitDir] = cylAxis(sh);
        const double r = sh.radius;
        Vec3 v = sample - sh.a;
        const double parallel = dotV(v, unitDir);
        v = v - parallel * unitDir;
        const double magVv = magV(v);
        if (magVv < ROOTVSMALL)
            v = Vec3{0, 0, 0};
        else
            v = v / magVv;
        Vec3 pt;
        if (parallel <= 0) {
            pt = sh.a + std::min(magVv, r) * v;
        } else if (parallel >= magDir) {
            pt = sh.b + std::min(magVv, r) * v;
        } else {
            Vec3 cylPt;
            if (magVv < ROOTVSMALL) {
                Vec3 e1 = crossV(Vec3{1, 0, 0}, unitDir);
                double magE1 = magV(e1);
                if (magE1 < SMALL) {
                    e1 = crossV(Vec3{0, 1, 0}, unitDir);
                    magE1 = magV(e1);
                }
                e1 = e1 / magE1;
                cylPt = sample + r * e1;
            } else {
                cylPt = sample + (r - magVv) * v;
            }
            const Vec3 endPt = (parallel < 0.5 * magDir ? sh.a : sh.b) + std::min(magVv, r) * v;
            const Vec3 dc = sample - cylPt, de = sample - endPt;
            pt = dotV(dc, dc) < dotV(de, de) ? cylPt : endPt;
        }
        const Vec3 dv = sample - pt;
        if (dotV(dv, dv) < distSqr) {
            h.hit = true;
            h.p = pt;
            h.index = 0;
        }
        return h;
    }
    if (sh.type != "triSurface") io::refuse("snappyHexMesh", "snapping to " + sh.type + " surfaces");
    buildSurfaceTree(sh);
    Vec3 bestP{};
    const label idx = sh.tree.findNearest(
        sample, distSqr, [&](const std::vector<label>& ids, const Vec3& smp, double& best, label& bi) {
            for (label ti : ids) {
                const auto& f = sh.tf[static_cast<std::size_t>(ti)];
                const Vec3 np = triNearest(sh.tp[static_cast<std::size_t>(f[0])], sh.tp[static_cast<std::size_t>(f[1])],
                                           sh.tp[static_cast<std::size_t>(f[2])], smp);
                // treeDataPrimitivePatch::findNearestOp: sqr(mag(nearest - sample)).
                const double dist = magV(np - smp);
                const double d2 = dist * dist;
                if (d2 < best) {
                    best = d2;
                    bi = ti;
                    bestP = np;
                }
            }
        });
    if (idx != -1) {
        h.hit = true;
        h.p = bestP;
        h.index = idx;
    }
    return h;
}
}  // namespace

std::vector<char> triSurfaceCalcInside(const TriSurfaceData& d, const std::vector<Vec3>& samples, const char* tool) {
    Shape s;
    s.type = "triSurface";
    for (const auto& q : d.points) s.tp.push_back(Vec3{q[0], q[1], q[2]});
    for (const auto& f : d.faces) s.tf.push_back({f[0], f[1], f[2]});
    for (int r : d.region) s.treg.push_back(r);
    s.regionNames = d.regionNames;
    std::vector<char> inside(samples.size(), 0);
    if (s.tf.empty()) return inside;
    if (!buildSideAddressing(s))
        io::refuse(tool,
                   "a surface that is not closed (edges without exactly two triangles): OpenFOAM's octree "
                   "volume types are then not the nearest-triangle side");
    std::vector<char> used(s.tp.size(), 0);
    for (const auto& f : s.tf)
        for (label v : f) used[static_cast<std::size_t>(v)] = 1;
    std::vector<Vec3> pts;
    for (std::size_t i = 0; i < s.tp.size(); ++i)
        if (used[i]) pts.push_back(s.tp[i]);
    const octree::Box bb = treeDomain(pts);
    for (std::size_t i = 0; i < samples.size(); ++i)
        inside[i] = bb.contains(samples[i]) && triSurfaceInside(s, samples[i]) ? 1 : 0;
    return inside;
}

// foam_dictionary.cpp
std::string foamDictionaryBlock(const io::Dictionary& d, int precision);

// ---- layerParameters (v1912 snappyHexMeshDriver/layerParameters).
enum class LayerSpec { illegal, firstAndTotal, firstAndExpansion, finalAndTotal, finalAndExpansion, totalAndExpansion };

struct LayerParameters {
    const io::Dictionary* dict = nullptr;
    std::vector<label> numLayers;  // per patch, -1 if none given
    // OpenFOAM 13 mergeFaces per patch: -1 if on a meshed patch, 0 no,
    // 1 yes (top-level default, then the patch's layer entry).
    std::vector<int> mergeFaces;
    bool relativeSizes = false;
    LayerSpec spec = LayerSpec::illegal;
    std::vector<double> firstLayerThickness, finalLayerThickness, thickness, expansionRatio, minThickness;
    double featureAngle = 0, mergePatchFacesAngle = 0, concaveAngle = 90;
    label nGrow = 0;
    double maxFaceThicknessRatio = 0;
    label nBufferCellsNoExtrude = 0, nLayerIter = 0, nRelaxedIter = std::numeric_limits<int32_t>::max();
    bool additionalReporting = false;
    std::string meshShrinker = "displacementMedialAxis";

    // layerParameters::layerExpansionRatio(n, totalOverFirst), with v1912's
    // integer exponent 1/(n-1) in the bounds.
    static double expansionFromRatio(label n, double totalOverFirst) {
        if (n <= 1) return 1.0;
        const label maxIters = of13Mode() ? 100 : 20;  // OpenFOAM 13: 100 Newton steps
        const double tol = 1e-8;
        if (std::abs(double(n) - totalOverFirst) < tol) return 1.0;
        double minR, maxR;
        const double e = double(1 / (n - 1));
        if (totalOverFirst < double(n)) {
            minR = 0.0;
            maxR = std::pow(totalOverFirst / double(n), e);
        } else {
            minR = std::pow(totalOverFirst / double(n), e);
            maxR = totalOverFirst / double(n - 1);
        }
        double r = 0.5 * (minR + maxR);
        for (label i = 0; i < maxIters; ++i) {
            const double prevr = r;
            const double fx = std::pow(r, double(n)) - totalOverFirst * r - (1 - totalOverFirst);
            const double dfx = double(n) * std::pow(r, double(n - 1)) - totalOverFirst;
            r -= fx / dfx;
            if (std::abs(r - prevr) < tol) break;
        }
        return r;
    }
    double layerThickness(label n, double first, double fin, double total, double exp) const {
        switch (spec) {
            case LayerSpec::firstAndTotal:
            case LayerSpec::finalAndTotal:
            case LayerSpec::totalAndExpansion:
                return total;
            case LayerSpec::firstAndExpansion:
                if (std::abs(exp - 1) < fk::small()) return first * double(n);
                return first * (1.0 - std::pow(exp, double(n))) / (1.0 - exp);
            case LayerSpec::finalAndExpansion:
                if (std::abs(exp - 1) < fk::small()) return fin * double(n);
                {
                    const double inv = 1.0 / exp;
                    return fin * (1.0 - std::pow(inv, double(n))) / (1.0 - inv);
                }
            default:
                throw std::runtime_error("layerParameters: illegal thickness specification");
        }
    }
    double layerExpansionRatio(label n, double first, double fin, double total, double exp) const {
        switch (spec) {
            case LayerSpec::firstAndExpansion:
            case LayerSpec::finalAndExpansion:
            case LayerSpec::totalAndExpansion:
                return exp;
            case LayerSpec::firstAndTotal:
                return expansionFromRatio(n, total / first);
            case LayerSpec::finalAndTotal:
                return 1.0 / expansionFromRatio(n, total / fin);
            default:
                throw std::runtime_error("layerParameters: illegal thickness specification");
        }
    }
    double finalLayerThicknessRatio(label n, double exp) const {
        if (n > 0) {
            if (std::abs(exp - 1) < fk::small()) return 1.0 / double(n);
            return std::pow(exp, double(n - 1)) * (1.0 - exp) / (1.0 - std::pow(exp, double(n)));
        }
        return 0.0;
    }
    // v2412 layerParameters::layerThickness(nLayers, thickness, expansion,
    // layerStart, layerSize): the thickness of a slice of the layers.
    double sliceThickness(label n, double thickness, double exp, label start, label size) const {
        if (size == 0 || n == 0) return 0.0;
        if (size > n || start >= n) throw std::runtime_error("layerParameters: illegal input for slice of layer");
        if (std::abs(exp - 1) < fk::small()) return thickness * double(size) / double(n);
        const double first = finalLayerThicknessRatio(n, exp) * thickness / std::pow(exp, double(n - 1));
        const double startThickness = first * std::pow(exp, double(start));
        return startThickness * (1.0 - std::pow(exp, double(size))) / (1.0 - exp);
    }
    double firstLayerThicknessOf(label n, double first, double fin, double total, double exp) const {
        switch (spec) {
            case LayerSpec::firstAndExpansion:
            case LayerSpec::firstAndTotal:
                return first;
            case LayerSpec::finalAndExpansion:
                return fin * std::pow(1.0 / exp, double(n - 1));
            case LayerSpec::finalAndTotal: {
                const double r = layerExpansionRatio(n, first, fin, total, exp);
                return fin / std::pow(r, double(n - 1));
            }
            case LayerSpec::totalAndExpansion: {
                const double r = finalLayerThicknessRatio(n, exp);
                return r * total / std::pow(exp, double(n - 1));
            }
            default:
                throw std::runtime_error("layerParameters: illegal thickness specification");
        }
    }
};

// layerParameters(dict, boundaryMesh): prints the thickness specification.
// dictionary::endLineNumber: line of the last token of the last entry.
int dictEndLine(const io::Dictionary& d) {
    const io::Entry* last = nullptr;
    for (const io::Entry* e : d.entries()) last = e;
    if (!last) return -1;
    if (last->isDict()) return dictEndLine(last->dict());
    const io::TokenList& t = last->stream();
    return t.empty() ? -1 : t.back().line;
}

// dictionary::startLineNumber: line of the first token of the first entry.
int dictStartLine(const io::Dictionary& d) {
    const io::Entry* first = nullptr;
    for (const io::Entry* e : d.entries()) {
        first = e;
        break;
    }
    if (!first) return -1;
    if (first->isDict()) return dictStartLine(first->dict());
    const io::TokenList& t = first->stream();
    return t.empty() ? -1 : t.front().line;
}

// messageStream: " from line S to line E" when S < E, else " at line S".
std::string ioLines(const io::Dictionary& d) {
    const int a = dictStartLine(d), b = dictEndLine(d);
    if (a < 0) return "";
    return a < b ? " from line " + std::to_string(a) + " to line " + std::to_string(b)
                 : " at line " + std::to_string(a);
}

LayerParameters readLayerParameters(const io::Dictionary& dict, const std::vector<std::string>& patchNames,
                                    const std::vector<std::vector<std::string> >& patchGroups,
                                    const std::string& dictName) {
    LayerParameters lp;
    lp.dict = &dict;
    const std::size_t nP = patchNames.size();
    lp.numLayers.assign(nP, -1);
    lp.mergeFaces.assign(nP, dict.found("mergeFaces") ? (dict.get<bool>("mergeFaces") ? 1 : 0) : -1);
    lp.relativeSizes = dict.get<bool>("relativeSizes");
    lp.firstLayerThickness.assign(nP, -123);
    lp.finalLayerThickness.assign(nP, -123);
    lp.thickness.assign(nP, -123);
    lp.expansionRatio.assign(nP, -123);
    lp.minThickness.assign(nP, dict.get<double>("minThickness"));
    lp.featureAngle = dict.get<double>("featureAngle");
    lp.mergePatchFacesAngle = dict.getOrDefault<double>("mergePatchFacesAngle", lp.featureAngle);
    lp.concaveAngle = dict.getOrDefault<double>("concaveAngle", 90.0);
    lp.nGrow = dict.get<label>("nGrow");
    lp.maxFaceThicknessRatio = dict.get<double>("maxFaceThicknessRatio");
    lp.nBufferCellsNoExtrude = dict.get<label>("nBufferCellsNoExtrude");
    lp.nLayerIter = dict.get<label>("nLayerIter");
    if (io::v2412Dialect() && dict.getOrDefault<double>("nOuterIter", 1) != 1)
        io::refuse(kTool, "addLayersControls nOuterIter other than 1");
    lp.additionalReporting = dict.getOrDefault<bool>("additionalReporting", false);
    lp.meshShrinker = dict.getOrDefault<std::string>("meshShrinker", "displacementMedialAxis");
    int nSpec = 0;
    const bool haveFirst = dict.found("firstLayerThickness");
    if (haveFirst) {
        lp.firstLayerThickness.assign(nP, dict.get<double>("firstLayerThickness"));
        ++nSpec;
    }
    const bool haveFinal = dict.found("finalLayerThickness");
    if (haveFinal) {
        lp.finalLayerThickness.assign(nP, dict.get<double>("finalLayerThickness"));
        ++nSpec;
    }
    const bool haveTotal = dict.found("thickness");
    if (haveTotal) {
        lp.thickness.assign(nP, dict.get<double>("thickness"));
        ++nSpec;
    }
    const bool haveExp = dict.found("expansionRatio");
    if (haveExp) {
        lp.expansionRatio.assign(nP, dict.get<double>("expansionRatio"));
        ++nSpec;
    }
    if (haveFirst && haveTotal) {
        lp.spec = LayerSpec::firstAndTotal;
        std::cout << (io::v2412Dialect() ? "Layer specification as\n- first layer thickness ('firstLayerThickness')\n- "
                                           "overall thickness ('thickness')\n"
                                         : "Layer thickness specified as first layer and overall thickness.\n");
    } else if (haveFirst && haveExp) {
        lp.spec = LayerSpec::firstAndExpansion;
        std::cout << (io::v2412Dialect() ? "Layer specification as\n- first layer thickness ('firstLayerThickness')\n- "
                                           "expansion ratio ('expansionRatio')\n"
                                         : "Layer thickness specified as first layer and expansion ratio.\n");
    } else if (haveFinal && haveTotal) {
        lp.spec = LayerSpec::finalAndTotal;
        std::cout << (io::v2412Dialect() ? "Layer specification as\n- final layer thickness ('finalLayerThickness')\n- "
                                           "overall thickness ('thickness')\n"
                                         : "Layer thickness specified as final layer and overall thickness.\n");
    } else if (haveFinal && haveExp) {
        lp.spec = LayerSpec::finalAndExpansion;
        std::cout << (io::v2412Dialect() ? "Layer specification as\n- final layer thickness ('finalLayerThickness')\n- "
                                           "expansion ratio ('expansionRatio')\n"
                                         : "Layer thickness specified as final layer and expansion ratio.\n");
    } else if (haveTotal && haveExp) {
        lp.spec = LayerSpec::totalAndExpansion;
        std::cout << (io::v2412Dialect() ? "Layer specification as\n- overall thickness ('thickness')\n- expansion "
                                           "ratio ('expansionRatio')\n"
                                         : "Layer thickness specified as overall thickness and expansion ratio.\n");
    }
    if (lp.spec == LayerSpec::illegal || nSpec != 2)
        throw std::runtime_error("addLayersControls: over- or underspecified layer thickness");
    if (dict.found("nRelaxedIter")) lp.nRelaxedIter = dict.get<label>("nRelaxedIter");
    if (lp.nLayerIter < 0 || lp.nRelaxedIter < 0)
        throw std::runtime_error("addLayersControls: layer iterations should be >= 0");
    if (!dict.isDict("layers")) throw std::runtime_error("Entry 'layers' not found in addLayersControls");
    const io::Dictionary& layersDict = dict.subDict("layers");
    for (const io::Entry* e : layersDict.entries()) {
        if (!e->isDict()) continue;
        // polyBoundaryMesh::patchSet(wordRe): patch names, then group names.
        std::vector<std::size_t> ids;
        for (std::size_t pi = 0; pi < nP; ++pi)
            if (e->matches(patchNames[pi])) ids.push_back(pi);
        if (!e->isPattern() && !ids.empty()) {
        } else {
            for (std::size_t pi = 0; pi < nP; ++pi)
                for (const std::string& g : patchGroups[pi])
                    if (e->matches(g) && std::find(ids.begin(), ids.end(), pi) == ids.end()) ids.push_back(pi);
        }
        if (ids.empty()) {
            // polyBoundaryMesh::patchSet and layerParameters warnings (Sout).
            const std::string key = e->quoted() ? "\"" + e->keyword() + "\"" : e->keyword();
            std::cout << "--> FOAM Warning : \n    From function Foam::labelHashSet "
                         "Foam::polyBoundaryMesh::patchSet(const Foam::UList<Foam::wordRe>&, bool, bool) const\n"
                         "    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line 891\n"
                         "    Cannot find any patch or group names matching "
                      << key << "\n";
            std::cout << "--> FOAM Warning : \n    From function Foam::layerParameters::layerParameters(const "
                         "Foam::dictionary&, const Foam::polyBoundaryMesh&, bool)\n"
                         "    in file snappyHexMeshDriver/layerParameters/layerParameters.C at line 284\n"
                         "    Reading \""
                      << dictName << ".layers\"" << ioLines(layersDict) << "\n    Layer specification for " << key
                      << " does not match any patch.\nValid patches are " << nP << (nP > 10 ? "\n(\n" : "(");
            for (std::size_t pi = 0; pi < nP; ++pi)
                std::cout << (nP > 10 ? "" : pi ? " " : "") << patchNames[pi] << (nP > 10 ? "\n" : "");
            std::cout << ")\n";
            continue;
        }
        const io::Dictionary& ld = e->dict();
        for (std::size_t pi : ids) {
            lp.numLayers[pi] = ld.get<label>("nSurfaceLayers");
            auto readIf = [&](const char* k, std::vector<double>& v) {
                if (ld.found(k)) v[pi] = ld.get<double>(k);
            };
            switch (lp.spec) {
                case LayerSpec::firstAndTotal:
                    readIf("firstLayerThickness", lp.firstLayerThickness);
                    readIf("thickness", lp.thickness);
                    break;
                case LayerSpec::firstAndExpansion:
                    readIf("firstLayerThickness", lp.firstLayerThickness);
                    readIf("expansionRatio", lp.expansionRatio);
                    break;
                case LayerSpec::finalAndTotal:
                    readIf("finalLayerThickness", lp.finalLayerThickness);
                    readIf("thickness", lp.thickness);
                    break;
                case LayerSpec::finalAndExpansion:
                    readIf("finalLayerThickness", lp.finalLayerThickness);
                    readIf("expansionRatio", lp.expansionRatio);
                    break;
                case LayerSpec::totalAndExpansion:
                    readIf("thickness", lp.thickness);
                    readIf("expansionRatio", lp.expansionRatio);
                    break;
                default:
                    break;
            }
            readIf("minThickness", lp.minThickness);
            if (ld.found("mergeFaces")) lp.mergeFaces[pi] = ld.get<bool>("mergeFaces") ? 1 : 0;
        }
    }
    return lp;
}

// ---- Layer addition (v1912 snappyLayerDriver, medialAxisMeshMover,
// fieldSmoother): helpers that work on the layer patch.

enum ExtrudeMode : int { NOEXTRUDE = 0, EXTRUDE = 1, EXTRUDEREMOVE = 2 };

// Mesh edges in OpenFOAM's numbering (start < end) and point -> edges
// (ascending).
struct MeshEdges {
    std::vector<std::pair<label, label> > edges;
    std::vector<std::vector<label> > pointEdges;
    std::unordered_map<std::uint64_t, label> index;
    // Rotational cyclic coupling of the mesh (null: none).
    const PointCoupling* cpl = nullptr;
    bool coupled() const { return cpl && !cpl->empty(); }
    // syncTools::getMasterEdges: not the second half's copy of a coupled edge.
    bool isMasterEdge(std::size_t e) const { return !coupled() || !cpl->isSlaveEdge(edges[e].first, edges[e].second); }
};

MeshEdges meshEdgesOf(const PolyMesh& m) {
    MeshEdges me;
    me.index = foamEdgeNumbers(m);
    me.edges.resize(me.index.size());
    for (const auto& [k, e] : me.index)
        me.edges[static_cast<std::size_t>(e)] = {static_cast<label>(k >> 32), static_cast<label>(k & 0xffffffffu)};
    me.pointEdges.assign(static_cast<std::size_t>(m.nPoints()), {});
    for (std::size_t e = 0; e < me.edges.size(); ++e) {
        auto& ed = me.edges[e];
        if (ed.first > ed.second) std::swap(ed.first, ed.second);
        me.pointEdges[static_cast<std::size_t>(ed.first)].push_back(static_cast<label>(e));
        me.pointEdges[static_cast<std::size_t>(ed.second)].push_back(static_cast<label>(e));
    }
    return me;
}

// motionSmootherAlgo::modifyMotionPoints: twoDPointCorrector on 2-D meshes
// (empty patches; nGeometricD 2). Plane normal and normal edges come from the
// mesh at the first call.
struct TwoDCorrector {
    int twoDRequired = -1;  // -1: not yet known
    Vec3 twoDNormal{};
    std::vector<label> twoDEdges;
    static void geometricD(const PolyMesh& mesh, std::array<int, 3>& dirs) {
        dirs = {1, 1, 1};
        Vec3 emptyDir{0, 0, 0};
        bool anyEmpty = false;
        const MeshGeometry g = computeGeometry(mesh);
        for (const Patch& pt : mesh.patches) {
            if (pt.size == 0) continue;
            if (pt.type == "wedge") io::refuse(kTool, "snapping meshes with wedge patches");
            if (pt.type != "empty") continue;
            anyEmpty = true;
            Vec3 sum{0, 0, 0};
            for (label i = 0; i < pt.size; ++i) {
                const Vec3& a = g.faceAreas[static_cast<std::size_t>(pt.start + i)];
                sum = sum + Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            }
            emptyDir = emptyDir + sum;
        }
        if (!anyEmpty) return;
        const double m = magV(emptyDir);
        emptyDir = m < fk::rootVSmall() ? Vec3{0, 0, 0} : emptyDir / m;
        dirs = {emptyDir.x > 1e-6 ? -1 : 1, emptyDir.y > 1e-6 ? -1 : 1, emptyDir.z > 1e-6 ? -1 : 1};
    }
    void modify(const PolyMesh& mesh, const std::vector<std::pair<label, label> >& edges, std::vector<Vec3>& newPts) {
        std::array<int, 3> dirs{};
        if (twoDRequired == -1) {
            geometricD(mesh, dirs);
            twoDRequired = (dirs[0] + 1) / 2 + (dirs[1] + 1) / 2 + (dirs[2] + 1) / 2 == 2 ? 1 : 0;
        }
        if (twoDRequired == 0) return;
        std::cout << "Correcting 2-D mesh motion";
        if (twoDEdges.empty()) {
            // twoDPointCorrector::calcAddressing
            const MeshGeometry g = computeGeometry(mesh);
            Vec3 pn{0, 0, 0};
            for (const Patch& pt : mesh.patches)
                if (pt.type == "empty" && pt.size > 0) {
                    pn = g.faceAreas[static_cast<std::size_t>(pt.start)];
                    break;
                }
            const double m = magV(pn);
            if (m < fk::vSmall()) fatal("Cannot determine normal vector from patches.");
            twoDNormal = pn / m;
            for (std::size_t e = 0; e < edges.size(); ++e) {
                const Vec3 v = mesh.points[static_cast<std::size_t>(edges[e].second)] -
                               mesh.points[static_cast<std::size_t>(edges[e].first)];
                const double sv = magV(v);
                const Vec3 u = sv < fk::rootVSmall() ? Vec3{0, 0, 0} : v / sv;
                if (std::abs(dotV(u, twoDNormal)) > 1.0 - 1e-4) twoDEdges.push_back(static_cast<label>(e));
            }
            const std::size_t nPts = mesh.points.size();
            if (nPts % 2 != 0) {
                std::cout
                    << "--> FOAM Warning : \n    From function void Foam::twoDPointCorrector::calcAddressing() const\n"
                       "    in file twoDPointCorrector/twoDPointCorrector.C at line 150\n"
                       "    the number of vertices in the geometry is odd - this should not be the case for a "
                       "2-D case. Please check the geometry.\n";
            }
            if (2 * twoDEdges.size() != nPts) {
                std::cout
                    << "--> FOAM Warning : \n    From function void Foam::twoDPointCorrector::calcAddressing() const\n"
                       "    in file twoDPointCorrector/twoDPointCorrector.C at line 162\n"
                       "    The number of points in the mesh is not equal to twice the number of edges normal "
                       "to the plane - this may be OK only for wedge geometries.\n"
                       "    Please check the geometry or adjust the orthogonality tolerance.\n\n"
                       "Number of normal edges: "
                    << twoDEdges.size() << " number of points: " << nPts << "\n";
            }
        }
        const Vec3& pn = twoDNormal;
        // The normal projection is written as a loop over the normal
        // edges nested in another one (v1912): each end point gets it
        // (number of normal edges) times per edge it is on; repeating
        // it stops changing after a few rounds (period-2 handled).
        const std::size_t nRepeat = twoDEdges.size();
        auto project = [&](label q) {
            Vec3& p = newPts[static_cast<std::size_t>(q)];
            const Vec3& o = mesh.points[static_cast<std::size_t>(q)];
            auto f = [&](const Vec3& x) { return x + pn * dotV(pn, o - x); };
            Vec3 prev2 = p;
            for (std::size_t it = 0; it < nRepeat; ++it) {
                const Vec3 nx = f(p);
                if (nx.x == p.x && nx.y == p.y && nx.z == p.z) return;
                if (it > 0 && nx.x == prev2.x && nx.y == prev2.y && nx.z == prev2.z) {
                    // period 2: the remaining count decides
                    if ((nRepeat - it) % 2 == 1) p = nx;
                    return;
                }
                prev2 = p;
                p = nx;
            }
        };
        for (label e : twoDEdges) {
            project(edges[static_cast<std::size_t>(e)].first);
            project(edges[static_cast<std::size_t>(e)].second);
        }
        // twoDPointCorrector::correctPoints (A held at the mesh centre
        // in the empty directions, bounds of the current points).
        geometricD(mesh, dirs);
        Vec3 bMin = mesh.points[0], bMax = mesh.points[0];
        for (const Vec3& q : mesh.points) {
            bMin = Vec3{std::min(bMin.x, q.x), std::min(bMin.y, q.y), std::min(bMin.z, q.z)};
            bMax = Vec3{std::max(bMax.x, q.x), std::max(bMax.y, q.y), std::max(bMax.z, q.z)};
        }
        for (label e : twoDEdges) {
            Vec3& pS = newPts[static_cast<std::size_t>(edges[static_cast<std::size_t>(e)].first)];
            Vec3& pE = newPts[static_cast<std::size_t>(edges[static_cast<std::size_t>(e)].second)];
            Vec3 A = 0.5 * (pS + pE);
            if (dirs[0] == -1) A.x = 0.5 * (bMin.x + bMax.x);
            if (dirs[1] == -1) A.y = 0.5 * (bMin.y + bMax.y);
            if (dirs[2] == -1) A.z = 0.5 * (bMin.z + bMax.z);
            pS = A + pn * dotV(pn, pS - A);
            pE = A + pn * dotV(pn, pE - A);
        }
        std::cout << " ...done\n";
    }
};

// indirectPrimitivePatch with the addressing the layer code uses.
struct LayerPatch {
    std::vector<label> faces;  // mesh faces (addressing)
    std::vector<label> meshPoints;
    std::vector<label> pointMap;  // mesh point -> local (-1)
    std::vector<std::vector<label> > localFaces;
    std::vector<std::array<label, 2> > edges;
    label nInternalEdges = 0;
    std::vector<std::vector<label> > edgeFaces, faceEdges, pointEdges, pointFaces;
    std::vector<label> meshEdges;   // per patch edge: mesh edge
    std::vector<Vec3> faceNormals;  // face::unitNormal
    std::size_t nPoints() const { return meshPoints.size(); }
    std::size_t size() const { return faces.size(); }
    Vec3 localPoint(const PolyMesh& m, label i) const {
        return m.points[static_cast<std::size_t>(meshPoints[static_cast<std::size_t>(i)])];
    }
    void movePoints(const PolyMesh& m) {
        for (std::size_t f = 0; f < faces.size(); ++f)
            faceNormals[f] = ofNormalised(ofFaceAreaNormal(m.points, m.face(faces[f]), m.faceSize(faces[f])));
    }
};

LayerPatch makeLayerPatch(const PolyMesh& m, const std::vector<label>& faces, const MeshEdges& me) {
    LayerPatch pp;
    pp.faces = faces;
    std::vector<std::vector<label> > fl(faces.size());
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const label f = faces[i];
        fl[i].assign(m.face(f), m.face(f) + m.faceSize(f));
    }
    const PrimitivePatch prim(fl);
    pp.meshPoints = prim.meshPoints;
    pp.localFaces = prim.localFaces;
    pp.edges = prim.edges;
    pp.nInternalEdges = prim.nInternalEdges;
    pp.edgeFaces = prim.edgeFaces;
    pp.faceEdges = prim.faceEdges;
    pp.pointEdges = prim.pointEdges;
    pp.pointMap.assign(static_cast<std::size_t>(m.nPoints()), -1);
    for (std::size_t i = 0; i < pp.meshPoints.size(); ++i)
        pp.pointMap[static_cast<std::size_t>(pp.meshPoints[i])] = static_cast<label>(i);
    pp.pointFaces.assign(pp.meshPoints.size(), {});
    for (std::size_t f = 0; f < pp.localFaces.size(); ++f)
        for (label v : pp.localFaces[f]) pp.pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
    pp.meshEdges.resize(pp.edges.size());
    for (std::size_t e = 0; e < pp.edges.size(); ++e)
        pp.meshEdges[e] = me.index.at(edgeKey64(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])],
                                                pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])]));
    pp.faceNormals.resize(faces.size());
    pp.movePoints(m);
    return pp;
}

// snappyLayerDriver::unmarkExtrusion (point and face).
bool unmarkExtrusionPt(label i, std::vector<Vec3>& patchDisp, std::vector<label>& patchNLayers,
                       std::vector<int>& status) {
    const std::size_t k = static_cast<std::size_t>(i);
    if (status[k] == EXTRUDE || status[k] == EXTRUDEREMOVE) {
        status[k] = NOEXTRUDE;
        patchNLayers[k] = 0;
        patchDisp[k] = Vec3{0, 0, 0};
        return true;
    }
    return false;
}
bool unmarkExtrusionFace(const std::vector<label>& lf, std::vector<Vec3>& patchDisp, std::vector<label>& patchNLayers,
                         std::vector<int>& status) {
    bool any = false;
    for (label v : lf)
        if (unmarkExtrusionPt(v, patchDisp, patchNLayers, status)) any = true;
    return any;
}

// avgPointData: per face the plain mean of its points' values.
std::vector<double> avgPointData(const LayerPatch& pp, const std::vector<double>& pointFld) {
    std::vector<double> out(pp.size(), 0.0);
    for (std::size_t f = 0; f < pp.size(); ++f) {
        const auto& lf = pp.localFaces[f];
        if (lf.empty()) continue;
        for (label v : lf) out[f] += pointFld[static_cast<std::size_t>(v)];
        out[f] /= static_cast<double>(lf.size());
    }
    return out;
}

// setNumLayers: the max over the patches of each point; returns the
// ideal number of added cells.
label setNumLayers(const PolyMesh& m, const std::vector<label>& numLayers, const std::vector<label>& patchIDs,
                   const LayerPatch& pp, std::vector<label>& patchNLayers) {
    std::cout << "\nHandling points with inconsistent layer specification ...\n";
    std::vector<label> maxLayers(pp.nPoints(), std::numeric_limits<int32_t>::min());
    for (label pi : patchIDs) {
        const Patch& pt = m.patches[static_cast<std::size_t>(pi)];
        const label wanted = numLayers[static_cast<std::size_t>(pi)];
        for (label i = 0; i < pt.size; ++i) {
            const label f = pt.start + i;
            for (label k = 0; k < m.faceSize(f); ++k) {
                const std::size_t q = static_cast<std::size_t>(pp.pointMap[static_cast<std::size_t>(m.face(f)[k])]);
                maxLayers[q] = std::max(maxLayers[q], wanted);
            }
        }
    }
    for (std::size_t i = 0; i < maxLayers.size(); ++i) {
        if (maxLayers[i] == std::numeric_limits<int32_t>::min()) fatal("setNumLayers: a patch point without layers");
        patchNLayers[i] = maxLayers[i];
    }
    label nAdded = 0;
    for (const auto& lf : pp.localFaces) {
        label n = 0;
        for (label v : lf) n = std::max(n, patchNLayers[static_cast<std::size_t>(v)]);
        nAdded += n;
    }
    return nAdded;
}

// handleNonStringConnected: faces sharing two or more points that are not
// one consecutive string are not extruded.
void handleNonStringConnected(const PolyMesh& m, const LayerPatch& pp, std::vector<Vec3>& patchDisp,
                              std::vector<label>& patchNLayers, std::vector<int>& status) {
    auto constrainFp = [](label sz, label fp) { return fp >= sz ? 0 : (fp < 0 ? sz - 1 : fp); };
    auto meshFace = [&](std::size_t f) {
        const label mf = pp.faces[f];
        return std::vector<label>(m.face(mf), m.face(mf) + m.faceSize(mf));
    };
    auto checkOrder = [&](label nCommon, const std::vector<label>& cur, const std::vector<label>& nb) {
        const label cs = static_cast<label>(cur.size()), ns = static_cast<label>(nb.size());
        for (label fp = 0; fp < cs; ++fp) {
            const auto it = std::find(nb.begin(), nb.end(), cur[static_cast<std::size_t>(fp)]);
            if (it == nb.end()) continue;
            const label n = static_cast<label>(it - nb.begin());
            const label fpPlus1 = (fp + 1) % cs, fpMin1 = (fp - 1 + cs) % cs;
            const label nbPlus1 = (n + 1) % ns, nbMin1 = (n - 1 + ns) % ns;
            label curInc, nbInc;
            if (nb[static_cast<std::size_t>(nbPlus1)] == cur[static_cast<std::size_t>(fpPlus1)]) {
                curInc = 1;
                nbInc = 1;
            } else if (nb[static_cast<std::size_t>(nbPlus1)] == cur[static_cast<std::size_t>(fpMin1)]) {
                curInc = -1;
                nbInc = 1;
            } else if (nb[static_cast<std::size_t>(nbMin1)] == cur[static_cast<std::size_t>(fpMin1)]) {
                curInc = -1;
                nbInc = -1;
            } else {
                curInc = 1;
                nbInc = -1;
            }
            label curNb = n, curFp = fp;
            do {
                curFp = constrainFp(cs, curFp + curInc);
                curNb = constrainFp(ns, curNb + nbInc);
            } while (cur[static_cast<std::size_t>(curFp)] == nb[static_cast<std::size_t>(curNb)]);
            curInc = -curInc;
            nbInc = -nbInc;
            for (label c = 0; c < nCommon; ++c) {
                curFp = constrainFp(cs, curFp + curInc);
                curNb = constrainFp(ns, curNb + nbInc);
                if (cur[static_cast<std::size_t>(curFp)] != nb[static_cast<std::size_t>(curNb)]) return false;
            }
            break;
        }
        return true;
    };
    for (std::size_t f = 0; f < pp.size(); ++f) {
        std::map<label, label> nCommon;
        for (label v : pp.localFaces[f])
            for (label nf : pp.pointFaces[static_cast<std::size_t>(v)])
                if (static_cast<label>(f) < nf) ++nCommon[nf];
        const std::vector<label> cur = meshFace(f);
        for (const auto& [nbF, n] : nCommon) {
            const std::vector<label> nb = meshFace(static_cast<std::size_t>(nbF));
            if (n >= 2 && n != static_cast<label>(nb.size()) && n != static_cast<label>(cur.size())) {
                if (!checkOrder(n, cur, nb)) {
                    unmarkExtrusionFace(pp.localFaces[f], patchDisp, patchNLayers, status);
                    unmarkExtrusionFace(pp.localFaces[static_cast<std::size_t>(nbF)], patchDisp, patchNLayers, status);
                }
            }
        }
    }
}

// PrimitivePatch::checkPointManifold for one patch point: the faces of the
// point all connect through the point's edges.
bool pointManifold(const LayerPatch& bp, std::size_t q) {
    const auto& pf = bp.pointFaces[q];
    if (pf.empty()) return true;
    std::set<label> seen{pf[0]};
    std::vector<label> stack{pf[0]};
    while (!stack.empty()) {
        const label f = stack.back();
        stack.pop_back();
        for (label e : bp.faceEdges[static_cast<std::size_t>(f)]) {
            const auto& ed = bp.edges[static_cast<std::size_t>(e)];
            if (ed[0] != static_cast<label>(q) && ed[1] != static_cast<label>(q)) continue;
            for (label g : bp.edgeFaces[static_cast<std::size_t>(e)])
                if (seen.insert(g).second) stack.push_back(g);
        }
    }
    return seen.size() == pf.size();
}

// handleNonManifolds (serial: edgeGlobalFaces = mesh faces of the patch
// edge's faces, so only the > 2 faces test and the baffle test act).
void handleNonManifolds(const LayerPatch& pp, const std::vector<std::vector<label> >& edgeGlobalFaces,
                        std::vector<Vec3>& patchDisp, std::vector<label>& patchNLayers, std::vector<int>& status) {
    std::cout << "\nHandling non-manifold points ...\n";
    std::cout << "\nChecking patch manifoldness ...\n";
    std::set<label> nonManifold;
    const bool of13 = of13Mode();
    if (of13) {
        // OpenFOAM 13 checkManifold: also points pinched between faces
        // (PrimitivePatch::checkPointManifold).
        for (std::size_t q = 0; q < pp.nPoints(); ++q)
            if (!pointManifold(pp, q)) nonManifold.insert(pp.meshPoints[q]);
    }
    for (std::size_t e = 0; e < pp.edges.size(); ++e)
        if (pp.edgeFaces[e].size() > 2) {
            nonManifold.insert(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])]);
            nonManifold.insert(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])]);
        }
    for (std::size_t e = 0; e < pp.edges.size(); ++e)
        if (pp.edgeFaces[e].size() == 1 && edgeGlobalFaces[e].size() > 2) {
            nonManifold.insert(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])]);
            nonManifold.insert(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])]);
        }
    const label nNonManif = static_cast<label>(nonManifold.size());
    std::cout << "Outside of local patch is multiply connected across edges or points at " << nNonManif << " points.\n";
    if (nNonManif > 0)
        for (std::size_t i = 0; i < pp.nPoints(); ++i)
            if (nonManifold.count(pp.meshPoints[i]))
                unmarkExtrusionPt(static_cast<label>(i), patchDisp, patchNLayers, status);
    std::cout << "Set displacement to zero for all " << nNonManif << " non-manifold points\n";
    if (of13) return;  // no baffle-face test in OpenFOAM 13
    label nBaffleFaces = 0;
    for (std::size_t f = 0; f < pp.size(); ++f) {
        const auto& fEdges = pp.faceEdges[f];
        const auto& g0 = edgeGlobalFaces[static_cast<std::size_t>(fEdges[0])];
        if (g0.size() != 2) continue;
        const auto e0 = std::minmax(g0[0], g0[1]);
        bool isBaffle = true;
        for (std::size_t fp = 1; fp < fEdges.size(); ++fp) {
            const auto& g = edgeGlobalFaces[static_cast<std::size_t>(fEdges[fp])];
            if (g.size() != 2 || std::minmax(g[0], g[1]) != e0) {
                isBaffle = false;
                break;
            }
        }
        if (isBaffle && unmarkExtrusionFace(pp.localFaces[f], patchDisp, patchNLayers, status)) ++nBaffleFaces;
    }
    if (nBaffleFaces) std::cout << "Set displacement to zero for all points on " << nBaffleFaces << " baffle faces\n";
}

// handleFeatureAngle: edges whose two faces' normals differ more than the
// feature angle (nomalsCombine: x *= (x & y)).
void handleFeatureAngle(const LayerPatch& pp, double minAngle, const Out& out, std::vector<Vec3>& patchDisp,
                        std::vector<label>& patchNLayers, std::vector<int>& status) {
    const double minCos = std::cos(minAngle * 3.14159265358979323846 / 180.0);
    if (of13Mode()) {
        std::cout << "\nHandling feature edges ...\n";
        if (!(minCos < 1 - fk::small())) return;
    } else {
        std::cout << "\nHandling feature edges (angle < " << out.num(minAngle) << ") ...\n";
        if (!(minCos < 1 - fk::small() && minCos > -1 + fk::small())) return;
    }
    label nFeats = 0;
    for (std::size_t e = 0; e < pp.edges.size(); ++e) {
        const auto& eFaces = pp.edgeFaces[e];
        Vec3 n = pp.faceNormals[static_cast<std::size_t>(eFaces[0])];
        for (std::size_t i = 1; i < eFaces.size(); ++i)
            n = n * dotV(n, pp.faceNormals[static_cast<std::size_t>(eFaces[i])]);
        const double c = dotV(n, pp.faceNormals[static_cast<std::size_t>(eFaces[0])]);
        if (c < minCos) {
            unmarkExtrusionPt(pp.edges[e][0], patchDisp, patchNLayers, status);
            unmarkExtrusionPt(pp.edges[e][1], patchDisp, patchNLayers, status);
            ++nFeats;
        }
    }
    std::cout << "Set displacement to zero for points on " << nFeats << " feature edges\n";
}

// handleWarpedFaces (relativeSizes only).
void handleWarpedFaces(const PolyMesh& m, const LayerPatch& pp, double faceRatio, double edge0Len,
                       const std::vector<label>& cellLevel, const std::vector<Vec3>& faceCentres, const Out& out,
                       std::vector<Vec3>& patchDisp, std::vector<label>& patchNLayers, std::vector<int>& status) {
    std::cout << "\nHandling cells with warped patch faces ...\n";
    label nWarped = 0;
    for (std::size_t i = 0; i < pp.size(); ++i) {
        const label f = pp.faces[i];
        const label n = m.faceSize(f);
        if (n <= 3) continue;
        const label ownLevel = cellLevel[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])];
        const double edgeLen = edge0Len / double(1 << ownLevel);
        const Vec3& fc = faceCentres[static_cast<std::size_t>(f)];
        const Vec3& fn = pp.faceNormals[i];
        double minVal = 1e300, maxVal = -1e300;
        for (label k = 0; k < n; ++k) {
            const double v = dotV(m.points[static_cast<std::size_t>(m.face(f)[k])] - fc, fn);
            minVal = std::min(minVal, v);
            maxVal = std::max(maxVal, v);
        }
        if (maxVal - minVal > faceRatio * edgeLen &&
            unmarkExtrusionFace(pp.localFaces[i], patchDisp, patchNLayers, status))
            ++nWarped;
    }
    std::cout << "Set displacement to zero on " << nWarped << " warped faces since layer would be > "
              << out.num(faceRatio) << " of the size of the bounding box.\n";
}

// growNoExtrusion.
void growNoExtrusion(const LayerPatch& pp, std::vector<Vec3>& patchDisp, std::vector<label>& patchNLayers,
                     std::vector<int>& status) {
    std::cout << "\nGrowing non-extrusion points by one layer ...\n";
    std::vector<int> grown = status;
    label nGrown = 0;
    for (const auto& lf : pp.localFaces) {
        bool squeeze = false;
        for (label v : lf)
            if (status[static_cast<std::size_t>(v)] == NOEXTRUDE) {
                squeeze = true;
                break;
            }
        if (!squeeze) continue;
        for (label v : lf)
            if (status[static_cast<std::size_t>(v)] == EXTRUDE && grown[static_cast<std::size_t>(v)] != NOEXTRUDE) {
                grown[static_cast<std::size_t>(v)] = NOEXTRUDE;
                ++nGrown;
            }
    }
    status = std::move(grown);
    for (std::size_t i = 0; i < status.size(); ++i)
        if (status[i] == NOEXTRUDE) {
            patchDisp[i] = Vec3{0, 0, 0};
            patchNLayers[i] = 0;
        }
    std::cout << "Set displacement to zero for an additional " << nGrown << " points.\n";
}

// syncPatchDisplacement (serial): the minThickness truncation.
void syncPatchDisplacement(const std::vector<double>& minThickness, std::vector<Vec3>& patchDisp,
                           std::vector<label>& patchNLayers, std::vector<int>& status) {
    while (true) {
        label nChanged = 0;
        for (std::size_t i = 0; i < patchDisp.size(); ++i)
            if (magV(patchDisp[i]) < minThickness[i] &&
                unmarkExtrusionPt(static_cast<label>(i), patchDisp, patchNLayers, status))
                ++nChanged;
        if (nChanged == 0) break;
    }
}

// PatchTools::pointNormals(mesh, pp): sum of the unit face normals,
// divided by (mag + VSMALL).
std::vector<Vec3> layerPointNormals(const LayerPatch& pp) {
    std::vector<Vec3> n(pp.nPoints(), Vec3{0, 0, 0});
    for (std::size_t f = 0; f < pp.size(); ++f)
        for (label v : pp.localFaces[f]) n[static_cast<std::size_t>(v)] += pp.faceNormals[f];
    for (Vec3& v : n) {
        const double s = magV(v) + fk::vSmall();
        v = Vec3{v.x / s, v.y / s, v.z / s};
    }
    return n;
}

// getPatchDisplacement.
void getPatchDisplacement(const PolyMesh& m, const LayerPatch& pp, const std::vector<double>& thickness,
                          const std::vector<double>& minThickness, std::vector<Vec3>& patchDisp,
                          std::vector<label>& patchNLayers, std::vector<int>& status) {
    std::cout << "\nDetermining displacement for added points according to pointNormal ...\n";
    const std::vector<Vec3> pointNormals = layerPointNormals(pp);
    for (std::size_t i = 0; i < pp.nPoints(); ++i) patchDisp[i] = thickness[i] * pointNormals[i];
    label nNoVisNormal = 0, nExtrudeRemove = 0;
    for (std::size_t i = 0; i < pp.nPoints(); ++i) {
        if (status[i] == NOEXTRUDE) {
            patchNLayers[i] = 0;
            patchDisp[i] = Vec3{0, 0, 0};
        } else {
            bool vis = true;
            for (label f : pp.pointFaces[i])
                if (dotV(pp.faceNormals[static_cast<std::size_t>(f)], pointNormals[i]) < fk::small()) {
                    vis = false;
                    break;
                }
            if (!vis) {
                status[i] = EXTRUDEREMOVE;
                ++nNoVisNormal;
            }
        }
    }
    for (std::size_t i = 0; i < pp.nPoints(); ++i) {
        if (status[i] != EXTRUDEREMOVE) continue;
        Vec3 avg{0, 0, 0};
        label n = 0;
        for (label e : pp.pointEdges[i]) {
            const auto& ed = pp.edges[static_cast<std::size_t>(e)];
            const label o = ed[0] == static_cast<label>(i) ? ed[1] : ed[0];
            if (status[static_cast<std::size_t>(o)] != NOEXTRUDE) {
                avg += pp.localPoint(m, o) + patchDisp[static_cast<std::size_t>(o)];
                ++n;
            }
        }
        if (n > 0) {
            patchDisp[i] = avg / double(n) - pp.localPoint(m, static_cast<label>(i));
            ++nExtrudeRemove;
        }
    }
    std::cout << "Detected " << nNoVisNormal << " points with point normal pointing through faces.\n"
              << "Reset displacement at " << nExtrudeRemove << " points to average of surrounding points.\n";
    syncPatchDisplacement(minThickness, patchDisp, patchNLayers, status);
    std::cout << "\n";
}

// truncateDisplacement (no illegal patch faces).
label truncateDisplacement(const LayerPatch& pp, const std::vector<std::vector<label> >& edgeGlobalFaces,
                           const std::vector<double>& minThickness, std::vector<Vec3>& patchDisp,
                           std::vector<label>& patchNLayers, std::vector<int>& status) {
    label nChanged = 0;
    for (std::size_t i = 0; i < pp.nPoints(); ++i) {
        if (magV(patchDisp[i]) < minThickness[i]) {
            if (unmarkExtrusionPt(static_cast<label>(i), patchDisp, patchNLayers, status)) ++nChanged;
        } else if (status[i] == NOEXTRUDE) {
            patchDisp[i] = Vec3{0, 0, 0};
            patchNLayers[i] = 0;
        }
    }
    auto sameEdgeNeighbour = [&](label myG, label nbrG, label e) {
        const auto& ef = edgeGlobalFaces[static_cast<std::size_t>(e)];
        return ef.size() == 2 && std::minmax(myG, nbrG) == std::minmax(ef[0], ef[1]);
    };
    while (true) {
        syncPatchDisplacement(minThickness, patchDisp, patchNLayers, status);
        label nPinched = 0;
        for (const auto& lf : pp.localFaces) {
            label nTrans = 0;
            int prev = status[static_cast<std::size_t>(lf.back())];
            for (label v : lf) {
                const int cur = status[static_cast<std::size_t>(v)];
                if (prev == NOEXTRUDE && cur != NOEXTRUDE) ++nTrans;
                prev = cur;
            }
            if (nTrans > 1 && unmarkExtrusionFace(lf, patchDisp, patchNLayers, status)) {
                ++nPinched;
                ++nChanged;
            }
        }
        std::cout << "truncateDisplacement : Unextruded " << nPinched
                  << " faces due to non-consecutive vertices being extruded.\n";
        label nButterFly = 0;
        std::vector<label> verts;
        for (std::size_t e = 0; e < pp.edges.size(); ++e) {
            const auto& globFaces = edgeGlobalFaces[e];
            if (globFaces.size() != 2) continue;
            const label myFace = pp.edgeFaces[e][0];
            const label myG = pp.faces[static_cast<std::size_t>(myFace)];
            const label nbrG = globFaces[0] != myG ? globFaces[0] : globFaces[1];
            // getVertexString
            const auto& fEdges = pp.faceEdges[static_cast<std::size_t>(myFace)];
            const label nfe = static_cast<label>(fEdges.size());
            const label fp =
                static_cast<label>(std::find(fEdges.begin(), fEdges.end(), static_cast<label>(e)) - fEdges.begin());
            label startFp = fp;
            for (label i = 0; i < nfe; ++i) {
                const label prevFp = (startFp - 1 + nfe) % nfe;
                if (!sameEdgeNeighbour(myG, nbrG, fEdges[static_cast<std::size_t>(prevFp)])) break;
                startFp = prevFp;
            }
            label endFp = fp;
            for (label i = 0; i < nfe; ++i) {
                const label nextFp = (endFp + 1) % nfe;
                if (!sameEdgeNeighbour(myG, nbrG, fEdges[static_cast<std::size_t>(nextFp)])) break;
                endFp = nextFp;
            }
            const auto& f = pp.localFaces[static_cast<std::size_t>(myFace)];
            const label fs = static_cast<label>(f.size());
            verts.clear();
            label k = startFp;
            while (k != endFp) {
                verts.push_back(f[static_cast<std::size_t>(k)]);
                k = (k + 1) % fs;
            }
            verts.push_back(f[static_cast<std::size_t>(k)]);
            k = (k + 1) % fs;
            verts.push_back(f[static_cast<std::size_t>(k)]);
            if (status[static_cast<std::size_t>(verts.front())] != NOEXTRUDE ||
                status[static_cast<std::size_t>(verts.back())] != NOEXTRUDE) {
                bool pinch = false;
                for (std::size_t i = 1; i + 1 < verts.size(); ++i)
                    if (status[static_cast<std::size_t>(verts[i])] == NOEXTRUDE) {
                        pinch = true;
                        break;
                    }
                if (pinch)
                    for (label v : verts)
                        if (unmarkExtrusionPt(v, patchDisp, patchNLayers, status)) {
                            ++nButterFly;
                            ++nChanged;
                        }
            }
        }
        std::cout << "truncateDisplacement : Unextruded " << nButterFly
                  << " faces due to stringed edges with inconsistent extrusion.\n";
        if (nPinched + nButterFly == 0) break;
    }
    return nChanged;
}

// setupLayerInfoTruncation.
void setupLayerInfoTruncation(const LayerPatch& pp, const std::vector<label>& patchNLayers,
                              const std::vector<int>& status, label nBufferCellsNoExtrude,
                              std::vector<label>& nPatchPointLayers, std::vector<label>& nPatchFaceLayers) {
    std::cout << "\nSetting up information for layer truncation ...\n";
    if (nBufferCellsNoExtrude < 0) {
        std::cout << "\nPerforming no layer truncation. nBufferCellsNoExtrude set to less than 0  ...\n";
        for (std::size_t f = 0; f < pp.size(); ++f)
            for (label v : pp.localFaces[f])
                if (patchNLayers[static_cast<std::size_t>(v)] > 0) {
                    nPatchFaceLayers[f] = patchNLayers[static_cast<std::size_t>(v)];
                    break;
                }
        nPatchPointLayers = patchNLayers;
        for (label& n : nPatchFaceLayers)
            if (n == -1) n = 0;
        return;
    }
    std::vector<label> maxLevel(pp.size(), 0);
    for (std::size_t f = 0; f < pp.size(); ++f) {
        bool noExtrude = false;
        label mLevel = 0;
        for (label v : pp.localFaces[f]) {
            if (status[static_cast<std::size_t>(v)] == NOEXTRUDE) noExtrude = true;
            mLevel = std::max(mLevel, patchNLayers[static_cast<std::size_t>(v)]);
        }
        if (mLevel > 0) {
            if (noExtrude) nPatchFaceLayers[f] = 1;
            maxLevel[f] = mLevel;
        }
    }
    label nLevels = 0;
    for (label n : patchNLayers) nLevels = std::max(nLevels, n);
    for (label ilevel = 1; ilevel < nLevels; ++ilevel) {
        const label nBuffer = ilevel == 1 ? nBufferCellsNoExtrude - 1 : nBufferCellsNoExtrude;
        for (label ib = 0; ib < nBuffer + 1; ++ib) {
            std::vector<label> temp = nPatchFaceLayers;
            std::vector<char> found(pp.nPoints(), 0);
            for (std::size_t q = 0; q < pp.nPoints(); ++q)
                for (label f : pp.pointFaces[q])
                    if (nPatchFaceLayers[static_cast<std::size_t>(f)] != -1 &&
                        maxLevel[static_cast<std::size_t>(f)] > 0) {
                        found[q] = 1;
                        break;
                    }
            for (std::size_t q = 0; q < pp.nPoints(); ++q)
                if (found[q])
                    for (label f : pp.pointFaces[q]) {
                        const std::size_t fk = static_cast<std::size_t>(f);
                        if (nPatchFaceLayers[fk] == -1 && maxLevel[fk] > 0 && ilevel < maxLevel[fk]) temp[fk] = ilevel;
                    }
            nPatchFaceLayers = std::move(temp);
        }
    }
    for (std::size_t f = 0; f < pp.size(); ++f)
        if (nPatchFaceLayers[f] == -1) nPatchFaceLayers[f] = maxLevel[f];
    for (std::size_t q = 0; q < pp.nPoints(); ++q) {
        if (status[q] != NOEXTRUDE) {
            for (label f : pp.pointFaces[q])
                nPatchPointLayers[q] = std::max(nPatchPointLayers[q], nPatchFaceLayers[static_cast<std::size_t>(f)]);
        } else {
            nPatchPointLayers[q] = 0;
        }
    }
}

// PointEdgeWave of PointData<T> (pointEdgePoint plus transported data):
// tolerance 0.01; `pInfo` holds the seeds' values on entry.
template <class D>
struct PointDataInfo {
    Vec3 o{1e300, 1e300, 1e300};
    double d2 = fk::great();
    D data{};
    bool valid() const { return o.x != 1e300 || o.y != 1e300 || o.z != 1e300; }
    bool same(const PointDataInfo& r) const { return o.x == r.o.x && o.y == r.o.y && o.z == r.o.z && d2 == r.d2; }
    bool update(const Vec3& pt, const PointDataInfo& w2) {
        const Vec3 dv = pt - w2.o;
        const double dist2 = dv.x * dv.x + dv.y * dv.y + dv.z * dv.z;
        if (!valid()) {
            d2 = dist2;
            o = w2.o;
            data = w2.data;
            return true;
        }
        const double diff = d2 - dist2;
        if (diff < 0) return false;
        if ((diff < fk::small()) || ((d2 > fk::small()) && (diff / d2 < 0.01))) return false;
        d2 = dist2;
        o = w2.o;
        data = w2.data;
        return true;
    }
};

// Returns the number of unvisited points.
template <class D>
label pointEdgeWave(const PolyMesh& m, const MeshEdges& me, const std::vector<label>& seeds,
                    const std::vector<PointDataInfo<D> >& seedInfo, std::vector<PointDataInfo<D> >& pInfo,
                    label maxIter) {
    const std::size_t nP = static_cast<std::size_t>(m.nPoints());
    std::vector<PointDataInfo<D> > eInfo(me.edges.size());
    std::vector<char> chP(nP, 0), chE(me.edges.size(), 0);
    std::vector<label> changedP, changedE;
    label nUnvisited = static_cast<label>(nP);
    for (const auto& pi : pInfo)
        if (pi.valid()) --nUnvisited;
    for (std::size_t i = 0; i < seeds.size(); ++i) {
        const std::size_t q = static_cast<std::size_t>(seeds[i]);
        const bool wasValid = pInfo[q].valid();
        pInfo[q] = seedInfo[i];
        if (!wasValid && pInfo[q].valid()) --nUnvisited;
        if (!chP[q]) {
            chP[q] = 1;
            changedP.push_back(seeds[i]);
        }
    }
    // handleCyclicPatches: the partner's changed points, origin moved
    // across (leaveDomain, forwardT, enterDomain), vector data rotated.
    auto handleCyclic = [&]() {
        if (!me.coupled()) return;
        for (const PointCoupling::WavePatch& wp : me.cpl->wave) {
            std::vector<std::pair<label, PointDataInfo<D> > > recv;
            for (const label x : wp.points) {
                const label y = me.cpl->partner[static_cast<std::size_t>(x)];
                if (y < 0 || !chP[static_cast<std::size_t>(y)]) continue;
                PointDataInfo<D> info = pInfo[static_cast<std::size_t>(y)];
                const Vec3& py = m.points[static_cast<std::size_t>(y)];
                const Vec3& px = m.points[static_cast<std::size_t>(x)];
                const Vec3 o1{info.o.x - py.x, info.o.y - py.y, info.o.z - py.z};
                const Vec3 o2 = PointCoupling::mul(wp.T, o1);
                info.o = Vec3{o2.x + px.x, o2.y + px.y, o2.z + px.z};
                if constexpr (std::is_same_v<D, Vec3>) info.data = PointCoupling::mul(wp.T, info.data);
                recv.emplace_back(x, info);
            }
            for (const auto& [x, info] : recv) {
                PointDataInfo<D>& pi = pInfo[static_cast<std::size_t>(x)];
                if (pi.same(info)) continue;
                const bool wasValid = pi.valid();
                if (pi.update(m.points[static_cast<std::size_t>(x)], info) && !chP[static_cast<std::size_t>(x)]) {
                    chP[static_cast<std::size_t>(x)] = 1;
                    changedP.push_back(x);
                }
                if (!wasValid && pi.valid()) --nUnvisited;
            }
        }
    };
    handleCyclic();
    for (label iter = 0; iter < maxIter; ++iter) {
        for (label q : changedP) {
            const PointDataInfo<D> info = pInfo[static_cast<std::size_t>(q)];
            for (label e : me.pointEdges[static_cast<std::size_t>(q)]) {
                PointDataInfo<D>& ei = eInfo[static_cast<std::size_t>(e)];
                if (ei.same(info)) continue;
                const auto [a, b] = me.edges[static_cast<std::size_t>(e)];
                const Vec3 c = 0.5 * (m.points[static_cast<std::size_t>(a)] + m.points[static_cast<std::size_t>(b)]);
                if (ei.update(c, info) && !chE[static_cast<std::size_t>(e)]) {
                    chE[static_cast<std::size_t>(e)] = 1;
                    changedE.push_back(e);
                }
            }
            chP[static_cast<std::size_t>(q)] = 0;
        }
        changedP.clear();
        if (changedE.empty()) break;
        for (label e : changedE) {
            const PointDataInfo<D> info = eInfo[static_cast<std::size_t>(e)];
            const auto [a, b] = me.edges[static_cast<std::size_t>(e)];
            for (label q : {a, b}) {
                PointDataInfo<D>& pi = pInfo[static_cast<std::size_t>(q)];
                if (pi.same(info)) continue;
                const bool wasValid = pi.valid();
                if (pi.update(m.points[static_cast<std::size_t>(q)], info) && !chP[static_cast<std::size_t>(q)]) {
                    chP[static_cast<std::size_t>(q)] = 1;
                    changedP.push_back(q);
                }
                if (!wasValid && pi.valid()) --nUnvisited;
            }
            chE[static_cast<std::size_t>(e)] = 0;
        }
        changedE.clear();
        handleCyclic();
        if (changedP.empty()) break;
    }
    return nUnvisited;
}

// meshRefinement::calculateEdgeWeights + weightedSum (all edges master).
struct EdgeWeights {
    std::vector<double> w, invSum;
};
// `meshWide`: edges are mesh edges over all mesh points (master edges
// only, coupled sums synchronised); otherwise patch edges of a patch that
// does not touch the coupling.
struct EdgeSum {
    const MeshEdges* me = nullptr;  // mesh-wide with coupling
};
template <class T>
std::vector<T> weightedSum(const std::vector<std::array<label, 2> >& edges, const std::vector<double>& w,
                           const std::vector<T>& data, const EdgeSum& es = {}) {
    std::vector<T> sum(data.size(), T{});
    const bool coupled = es.me && es.me->coupled();
    for (std::size_t e = 0; e < edges.size(); ++e) {
        if (coupled && !es.me->isMasterEdge(e)) continue;
        const std::size_t v0 = static_cast<std::size_t>(edges[e][0]), v1 = static_cast<std::size_t>(edges[e][1]);
        sum[v0] += w[e] * data[v1];
        sum[v1] += w[e] * data[v0];
    }
    if (coupled) {
        auto plus = [](auto& x, const auto& y) { x += y; };
        if constexpr (std::is_same_v<T, Vec3>)
            es.me->cpl->syncVec(sum, plus);
        else
            es.me->cpl->sync(sum, plus);
    }
    return sum;
}
EdgeWeights calcEdgeWeights(const PolyMesh& m, const std::vector<label>& meshPoints,
                            const std::vector<std::array<label, 2> >& edges, const EdgeSum& es = {}) {
    EdgeWeights ew;
    ew.w.resize(edges.size());
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const Vec3 d = m.points[static_cast<std::size_t>(meshPoints[static_cast<std::size_t>(edges[e][1])])] -
                       m.points[static_cast<std::size_t>(meshPoints[static_cast<std::size_t>(edges[e][0])])];
        ew.w[e] = 1.0 / std::max(fk::small(), magV(d));
    }
    ew.invSum = weightedSum(edges, ew.w, std::vector<double>(meshPoints.size(), 1.0), es);
    for (double& v : ew.invSum)
        if (v > 0.0) v = 1.0 / v;
    return ew;
}
std::vector<std::array<label, 2> > asEdgeArray(const MeshEdges& me) {
    std::vector<std::array<label, 2> > out(me.edges.size());
    for (std::size_t e = 0; e < me.edges.size(); ++e) out[e] = {me.edges[e].first, me.edges[e].second};
    return out;
}

// fieldSmoother::smoothPatchNormals / smoothNormals (fixed points kept).
void smoothNormalsOn(const PolyMesh& m, const std::vector<label>& meshPoints,
                     const std::vector<std::array<label, 2> >& edges, label nIter, const std::vector<char>* isFixed,
                     std::vector<Vec3>& normals, const Out& out, const EdgeSum& es = {}) {
    const EdgeWeights ew = calcEdgeWeights(m, meshPoints, edges, es);
    const bool coupled = es.me && es.me->coupled();
    for (label iter = 0; iter < nIter; ++iter) {
        std::vector<Vec3> average = weightedSum(edges, ew.w, normals, es);
        for (std::size_t i = 0; i < average.size(); ++i) average[i] = average[i] * ew.invSum[i];
        if (iter % 10 == 0) {
            // meshRefinement::gAverage over the master points.
            double sum = 0;
            label n = 0;
            for (std::size_t i = 0; i < normals.size(); ++i) {
                if (coupled && !es.me->cpl->isMasterPoint(static_cast<label>(i))) continue;
                sum += magV(normals[i] - average[i]);
                ++n;
            }
            std::cout << "    Iteration " << iter << "   residual " << out.num(sum / double(n)) << "\n";
        }
        for (std::size_t i = 0; i < average.size(); ++i) {
            if (isFixed && (*isFixed)[i]) continue;
            average[i] = 0.5 * (normals[i] + average[i]);
            normals[i] = ofNormalised(average[i]);
        }
    }
}

// medialAxisMeshMover state (update() on construction).
struct MedialAxis {
    std::vector<double> medialDist, medialRatio;
    std::vector<Vec3> medialVec, dispVec;
};

// medialAxisMeshMover::update. `patchKinds` per mesh patch: 0 skipped
// (coupled, empty or adapt), 1 fixesValue, 2 slip.
MedialAxis medialAxisUpdate(const PolyMesh& m, const MeshEdges& me, const LayerPatch& pp,
                            const io::Dictionary& coeffDict, const std::vector<int>& patchKinds, const Out& out) {
    const std::string tn = "displacementMedialAxis";
    std::cout << tn << " : Calculating distance to Medial Axis ...\n";
    const std::size_t nP = static_cast<std::size_t>(m.nPoints());
    const label nSmoothSurfaceNormals = coeffDict.get<label>("nSmoothSurfaceNormals");
    const bool of13 = of13Mode();
    // OpenFOAM 13 also reads the old name minMedianAxisAngle.
    const char* medialKey =
        of13 && !coeffDict.found("minMedialAxisAngle") ? "minMedianAxisAngle" : "minMedialAxisAngle";
    if (!coeffDict.found(medialKey))
        io::refuse(kTool, "addLayersControls without minMedialAxisAngle (minMedianAxisAngle)");
    const double minMedialAxisAngle = coeffDict.get<double>(medialKey);
    const double deg = 3.14159265358979323846 / 180.0;
    const double minMedialAxisAngleCos = std::cos(minMedialAxisAngle * deg);
    const double featureAngle = coeffDict.get<double>("featureAngle");
    const double slipFeatureAngle =
        coeffDict.found("slipFeatureAngle") ? coeffDict.get<double>("slipFeatureAngle") : 0.5 * featureAngle;
    const label nSmoothNormals = coeffDict.get<label>("nSmoothNormals");
    const label nMedialAxisIter = coeffDict.getOrDefault<label>("nMedialAxisIter", static_cast<label>(nP));
    const bool disableWallEdges = coeffDict.getOrDefault<bool>("disableWallEdges", false);

    std::vector<Vec3> pointNormals = layerPointNormals(pp);
    std::vector<std::array<label, 2> > ppEdges = pp.edges;
    std::cout << (of13 ? tn : std::string("fieldSmoother")) << " : Smoothing normals ...\n";
    smoothNormalsOn(m, pp.meshPoints, ppEdges, nSmoothSurfaceNormals, nullptr, pointNormals, out);

    std::vector<PointDataInfo<Vec3> > pointWallDist(nP);
    {
        std::vector<PointDataInfo<Vec3> > wallInfo(pp.nPoints());
        for (std::size_t i = 0; i < pp.nPoints(); ++i) {
            wallInfo[i].o = m.points[static_cast<std::size_t>(pp.meshPoints[i])];
            wallInfo[i].d2 = 0.0;
            wallInfo[i].data = pointNormals[i];
        }
        const label nUnvisit = pointEdgeWave(m, me, pp.meshPoints, wallInfo, pointWallDist, nMedialAxisIter);
        if (nUnvisit > 0) {
            if (nMedialAxisIter > 0)
                std::cout << tn << " : Limited walk to " << nMedialAxisIter << " steps. Not visited " << nUnvisit
                          << " out of " << nP << " points\n";
            else
                io::refuse(kTool, "layers where the medial-axis walk does not visit all points");
        }
    }
    MedialAxis ma;
    ma.medialDist.assign(nP, 0.0);
    ma.medialVec.assign(nP, Vec3{0, 0, 0});
    ma.medialRatio.assign(nP, 0.0);
    ma.dispVec.assign(nP, Vec3{0, 0, 0});
    {
        std::vector<PointDataInfo<char> > pointMedialDist(nP);
        std::vector<PointDataInfo<char> > maxInfo;
        std::vector<label> maxPoints;
        auto add = [&](label q, const Vec3& origin, double d2) {
            PointDataInfo<char> pi;
            pi.o = origin;
            pi.d2 = d2;
            maxPoints.push_back(q);
            maxInfo.push_back(pi);
            pointMedialDist[static_cast<std::size_t>(q)] = pi;
        };
        for (std::size_t e = 0; e < me.edges.size(); ++e) {
            const label e0 = me.edges[e].first, e1 = me.edges[e].second;
            const auto& w0 = pointWallDist[static_cast<std::size_t>(e0)];
            const auto& w1 = pointWallDist[static_cast<std::size_t>(e1)];
            if (!w0.valid() || !w1.valid()) {
                for (label q : {e0, e1})
                    if (!pointMedialDist[static_cast<std::size_t>(q)].valid())
                        add(q, m.points[static_cast<std::size_t>(q)], 0.0);
                continue;
            }
            // isMaxEdge
            bool isMax = true;
            if (disableWallEdges || of13) {
                if (magV(m.points[static_cast<std::size_t>(e0)] - w0.o) < fk::small() ||
                    magV(m.points[static_cast<std::size_t>(e1)] - w1.o) < fk::small())
                    isMax = false;
            }
            if (isMax && !(dotV(w0.data, w1.data) < minMedialAxisAngleCos)) isMax = false;
            if (!isMax) continue;
            const Vec3& p0 = m.points[static_cast<std::size_t>(e0)];
            const Vec3& p1 = m.points[static_cast<std::size_t>(e1)];
            Vec3 eVec = p1 - p0;
            const double eMag = magV(eVec);
            if (!(eMag > fk::vSmall())) continue;
            eVec = Vec3{eVec.x / eMag, eVec.y / eMag, eVec.z / eMag};
            const double dist0 = dotV(p0 - w0.o, eVec);
            const double dist1 = dotV(w1.o - p1, eVec);
            const double s = 0.5 * (dist1 + eMag + dist0);
            bool have = false;
            Vec3 mp{};
            if (s <= dist0) {
                const Vec3 d = p0 - w0.o;
                if (of13 || dotV(d, d) > fk::small() * fk::small()) {
                    mp = p0;
                    have = true;
                }
            } else if (s >= dist0 + eMag) {
                const Vec3 d = p1 - w1.o;
                if (of13 || dotV(d, d) > fk::small() * fk::small()) {
                    mp = p1;
                    have = true;
                }
            } else {
                mp = p0 + (s - dist0) * eVec;
                have = true;
            }
            if (!have) continue;
            for (label q : {e0, e1})
                if (!pointMedialDist[static_cast<std::size_t>(q)].valid()) {
                    const Vec3 d = m.points[static_cast<std::size_t>(q)] - mp;
                    add(q, mp, dotV(d, d));
                }
        }
        for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
            if (patchKinds[pi] == 0) continue;
            const Patch& pt = m.patches[pi];
            std::vector<label> fs;
            for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
            const LayerPatch wp = makeLayerPatch(m, fs, me);
            if (patchKinds[pi] == 1) {
                std::cout << tn << " : Inserting all points on patch " << pt.name << "\n";
                for (label q : wp.meshPoints)
                    if (!pointMedialDist[static_cast<std::size_t>(q)].valid())
                        add(q, m.points[static_cast<std::size_t>(q)], 0.0);
            } else {
                std::cout << tn << " : Inserting points on patch " << pt.name << " if angle to nearest layer patch > "
                          << out.num(slipFeatureAngle) << " degrees.\n";
                const double slipCos = std::cos(slipFeatureAngle * deg);
                const std::vector<Vec3> pn = layerPointNormals(wp);
                for (std::size_t i = 0; i < wp.nPoints(); ++i) {
                    const label q = wp.meshPoints[i];
                    const auto& wd = pointWallDist[static_cast<std::size_t>(q)];
                    if (wd.valid() && !pointMedialDist[static_cast<std::size_t>(q)].valid()) {
                        const double cosAngle = dotV(-1.0 * wd.data, pn[i]);
                        if (cosAngle > slipCos) add(q, m.points[static_cast<std::size_t>(q)], 0.0);
                    }
                }
            }
        }
        pointEdgeWave(m, me, maxPoints, maxInfo, pointMedialDist, 2 * nMedialAxisIter);
        for (std::size_t q = 0; q < nP; ++q) {
            if (pointMedialDist[q].valid()) {
                ma.medialDist[q] = std::sqrt(pointMedialDist[q].d2);
                ma.medialVec[q] = pointMedialDist[q].o;
            } else {
                ma.medialDist[q] = 0.0;
                ma.medialVec[q] = Vec3{1, 0, 0};
            }
        }
    }
    for (std::size_t q = 0; q < nP; ++q)
        ma.dispVec[q] = pointWallDist[q].valid() ? pointWallDist[q].data : Vec3{1, 0, 0};
    {
        std::cout << (of13 ? tn : std::string("fieldSmoother")) << " : Smoothing normals in interior ...\n";
        std::vector<char> isFixed(nP, 0);
        for (label q : pp.meshPoints) isFixed[static_cast<std::size_t>(q)] = 1;
        if (me.coupled()) me.cpl->sync(isFixed, [](char& x, char y) { x = std::max(x, y); });
        std::vector<label> ident(nP);
        std::iota(ident.begin(), ident.end(), 0);
        smoothNormalsOn(m, ident, asEdgeArray(me), nSmoothNormals, &isFixed, ma.dispVec, out, EdgeSum{&me});
    }
    for (std::size_t q = 0; q < nP; ++q) {
        if (!pointWallDist[q].valid()) {
            ma.medialRatio[q] = 0.0;
        } else {
            const double wDist2 = pointWallDist[q].d2;
            const double mDist = ma.medialDist[q];
            if (wDist2 < fk::small() * fk::small() && mDist < fk::small())
                ma.medialRatio[q] = 0.0;
            else
                ma.medialRatio[q] = mDist / (std::sqrt(wDist2) + mDist);
        }
    }
    return ma;
}

// medialAxisMeshMover::calculateDisplacement: fills `displacement` (all
// mesh points); patchDisp/status as the mover sees them.
void medialAxisDisplacement(const PolyMesh& m, const MeshEdges& me, const LayerPatch& pp, const MedialAxis& ma,
                            const io::Dictionary& coeffDict, const std::vector<double>& minThickness,
                            std::vector<int>& status, std::vector<Vec3>& patchDisp, std::vector<Vec3>& displacement,
                            const Out& out) {
    const std::string tn = "displacementMedialAxis";
    std::cout << tn << " : Smoothing using Medial Axis ...\n";
    const std::size_t nP = static_cast<std::size_t>(m.nPoints());
    const label nSmoothDisplacement = coeffDict.getOrDefault<label>("nSmoothDisplacement", 0);
    if (nSmoothDisplacement > 0) io::refuse(kTool, "nSmoothDisplacement > 0");
    const double maxThicknessToMedialRatio = coeffDict.get<double>("maxThicknessToMedialRatio");
    const double featureAngle = coeffDict.get<double>("featureAngle");
    const bool of13 = of13Mode();
    // OpenFOAM 13 has no layerTerminationAngle: half the feature angle.
    const double layerTerminationAngle =
        of13 ? 0.5 * featureAngle : coeffDict.getOrDefault<double>("layerTerminationAngle", 0.5 * featureAngle);
    const double deg = 3.14159265358979323846 / 180.0;
    const double minCosLayerTermination = std::cos(layerTerminationAngle * deg);
    const label nSmoothPatchThickness = coeffDict.get<label>("nSmoothThickness");
    const label nMedialAxisIter = coeffDict.getOrDefault<label>("nMedialAxisIter", static_cast<label>(nP));
    const bool detectExtrusionIsland = coeffDict.getOrDefault<bool>("detectExtrusionIsland", false);
    std::vector<label> dummyLayers(pp.nPoints(), 0);
    auto unmark = [&](label i) {
        // medialAxisMeshMover::unmarkExtrusion (no layer count).
        const std::size_t k = static_cast<std::size_t>(i);
        if (status[k] == EXTRUDE || status[k] == EXTRUDEREMOVE) {
            status[k] = NOEXTRUDE;
            patchDisp[k] = Vec3{0, 0, 0};
            return true;
        }
        return false;
    };
    std::vector<double> thickness(pp.nPoints());
    for (std::size_t i = 0; i < pp.nPoints(); ++i) thickness[i] = status[i] == NOEXTRUDE ? 0.0 : magV(patchDisp[i]);
    label nExclude = 0;
    for (std::size_t i = 0; i < pp.nPoints(); ++i) {
        if (status[i] == NOEXTRUDE) continue;
        const std::size_t q = static_cast<std::size_t>(pp.meshPoints[i]);
        const double mDist = ma.medialDist[q];
        double ratio = thickness[i] / (mDist + fk::vSmall());
        const Vec3 n = ofNormalised(patchDisp[i]);
        // OpenFOAM 13 points the medial direction the other way.
        const Vec3 mVec =
            of13 ? ofNormalised(m.points[q] - ma.medialVec[q]) : ofNormalised(ma.medialVec[q] - m.points[q]);
        ratio *= dotV(n, mVec);
        if (ratio > maxThicknessToMedialRatio) {
            thickness[i] = 0.5 * (minThickness[i] + thickness[i]);
            patchDisp[i] = thickness[i] * n;
            ++nExclude;
        }
    }
    std::cout << tn << " : Reducing layer thickness at " << nExclude
              << " nodes where thickness to medial axis distance is large \n";

    // findIsolatedRegions
    {
        if (of13) {
            std::cout << tn << " : Removing isolated regions ...\n";
        } else {
            std::cout << tn << " : Removing isolated regions ...\n- if partially extruded faces make angle < "
                      << out.num(std::acos(minCosLayerTermination) * 180.0 / 3.14159265358979323846) << "\n";
            std::cout << (detectExtrusionIsland ? "- if exclusively surrounded by non-extruded points\n"
                                                : "- if exclusively surrounded by non-extruded faces\n");
        }
        label nPointCounter = 0;
        while (true) {
            if (minCosLayerTermination > -1) {
                // handleFeatureAngleLayerTerminations
                std::vector<char> extrudedFaces(pp.size(), 1);
                for (std::size_t f = 0; f < pp.size(); ++f)
                    for (label v : pp.localFaces[f])
                        if (status[static_cast<std::size_t>(v)] == NOEXTRUDE) {
                            extrudedFaces[f] = 0;
                            break;
                        }
                for (std::size_t e = 0; e < pp.edges.size(); ++e) {
                    const auto& eFaces = pp.edgeFaces[e];
                    if (eFaces.size() != 2) continue;
                    const label v0 = pp.edges[e][0], v1 = pp.edges[e][1];
                    if (status[static_cast<std::size_t>(v0)] == NOEXTRUDE &&
                        status[static_cast<std::size_t>(v1)] == NOEXTRUDE)
                        continue;
                    if (extrudedFaces[static_cast<std::size_t>(eFaces[0])] &&
                        extrudedFaces[static_cast<std::size_t>(eFaces[1])])
                        continue;
                    if (dotV(pp.faceNormals[static_cast<std::size_t>(eFaces[0])],
                             pp.faceNormals[static_cast<std::size_t>(eFaces[1])]) < minCosLayerTermination) {
                        if (unmark(v0)) ++nPointCounter;
                        if (unmark(v1)) ++nPointCounter;
                    }
                }
                // syncPatchDisplacement (mover's own: no layer counts)
                while (true) {
                    label nChanged = 0;
                    for (std::size_t i = 0; i < patchDisp.size(); ++i)
                        if (magV(patchDisp[i]) < minThickness[i] && unmark(static_cast<label>(i))) ++nChanged;
                    if (nChanged == 0) break;
                }
            }
            std::vector<char> kept(pp.nPoints(), 0);
            if (detectExtrusionIsland) {
                std::vector<label> islandPoint(pp.size(), -1);
                for (std::size_t f = 0; f < pp.size(); ++f)
                    for (label v : pp.localFaces[f])
                        if (status[static_cast<std::size_t>(v)] != NOEXTRUDE) {
                            if (islandPoint[f] == -1)
                                islandPoint[f] = v;
                            else if (islandPoint[f] != -2)
                                islandPoint[f] = -2;
                        }
                for (std::size_t q = 0; q < pp.nPoints(); ++q)
                    if (status[q] != NOEXTRUDE)
                        for (label f : pp.pointFaces[q])
                            if (islandPoint[static_cast<std::size_t>(f)] != static_cast<label>(q)) {
                                kept[q] = 1;
                                break;
                            }
            } else {
                std::vector<char> extrudedFaces(pp.size(), 1);
                for (std::size_t f = 0; f < pp.size(); ++f)
                    for (label v : pp.localFaces[f])
                        if (status[static_cast<std::size_t>(v)] == NOEXTRUDE) {
                            extrudedFaces[f] = 0;
                            break;
                        }
                for (std::size_t q = 0; q < pp.nPoints(); ++q)
                    for (label f : pp.pointFaces[q])
                        if (extrudedFaces[static_cast<std::size_t>(f)]) {
                            kept[q] = 1;
                            break;
                        }
            }
            label nChanged = 0;
            for (std::size_t q = 0; q < pp.nPoints(); ++q)
                if (!kept[q] && unmark(static_cast<label>(q))) {
                    ++nPointCounter;
                    ++nChanged;
                }
            if (nChanged == 0) break;
        }
        std::vector<label> isolated(pp.nPoints(), 0);
        for (const auto& e : pp.edges) {
            if (status[static_cast<std::size_t>(e[1])] != NOEXTRUDE) isolated[static_cast<std::size_t>(e[0])] += 1;
            if (status[static_cast<std::size_t>(e[0])] != NOEXTRUDE) isolated[static_cast<std::size_t>(e[1])] += 1;
        }
        for (std::size_t f = 0; f < pp.size(); ++f) {
            const auto& lf = pp.localFaces[f];
            bool failed = false;
            for (label v : lf)
                if (isolated[static_cast<std::size_t>(v)] > 2) {
                    failed = true;
                    break;
                }
            if (failed) continue;
            bool all = true;
            for (label v : lf)
                if (status[static_cast<std::size_t>(v)] == NOEXTRUDE) {
                    all = false;
                    break;
                }
            if (all)
                for (label v : lf)
                    if (unmark(v)) ++nPointCounter;
        }
        std::cout << tn << " : Number of isolated points extrusion stopped : " << nPointCounter << "\n";
    }
    for (std::size_t i = 0; i < pp.nPoints(); ++i)
        if (status[i] == NOEXTRUDE) thickness[i] = 0.0;

    // fieldSmoother::minSmoothField
    {
        const EdgeWeights ew = calcEdgeWeights(m, pp.meshPoints, pp.edges);
        std::cout << (of13 ? tn : std::string("fieldSmoother")) << " : Smoothing field ...\n";
        for (label iter = 0; iter < nSmoothPatchThickness; ++iter) {
            std::vector<double> average = weightedSum(pp.edges, ew.w, thickness);
            for (std::size_t i = 0; i < average.size(); ++i) average[i] *= ew.invSum[i];
            for (std::size_t i = 0; i < thickness.size(); ++i) {
                average[i] = 0.5 * (thickness[i] + average[i]);
                if (std::abs(average[i]) < std::abs(thickness[i]) && std::abs(average[i]) >= std::abs(minThickness[i]))
                    thickness[i] = average[i];
            }
            if (iter % 10 == 0) {
                double sum = 0;
                for (std::size_t i = 0; i < thickness.size(); ++i) sum += std::abs(thickness[i] - average[i]);
                std::cout << "    Iteration " << iter << "   residual " << out.num(sum / double(thickness.size()))
                          << "\n";
            }
        }
    }

    std::vector<PointDataInfo<double> > pointWallDist(nP);
    {
        std::vector<PointDataInfo<double> > wallInfo(pp.nPoints());
        for (std::size_t i = 0; i < pp.nPoints(); ++i) {
            wallInfo[i].o = m.points[static_cast<std::size_t>(pp.meshPoints[i])];
            wallInfo[i].d2 = 0.0;
            wallInfo[i].data = thickness[i];
        }
        pointEdgeWave(m, me, pp.meshPoints, wallInfo, pointWallDist, nMedialAxisIter);
    }
    displacement.assign(nP, Vec3{0, 0, 0});
    for (std::size_t q = 0; q < nP; ++q)
        if (pointWallDist[q].valid()) displacement[q] = (-ma.medialRatio[q] * pointWallDist[q].data) * ma.dispVec[q];
}

label countExtrusion(const LayerPatch& pp, const std::vector<int>& status) {
    label n = 0;
    for (const auto& lf : pp.localFaces)
        for (label v : lf)
            if (status[static_cast<std::size_t>(v)] != NOEXTRUDE) {
                ++n;
                break;
            }
    return n;
}

int runSnappyHexMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath;
    bool overwrite = false, noOverwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-dict")
                dictPath = value();
            else if (s == "-overwrite")
                overwrite = true;
            else if (s == "-noOverwrite")
                noOverwrite = true;
            else if (s == "-decomposeParDict")
                value();  // read only in parallel runs (serial: method none)
            else if (s == "-fileHandler") {
                const std::string h = value();
                if (h != "uncollated") io::refuse(kTool, "-fileHandler " + h);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela snappyHexMesh [-case <dir>] [-dict <file>] [-overwrite] [-noOverwrite] "
                             "[-decomposeParDict <file>]\n"
                             "Castellate a hexahedral mesh (refinement regions) as OpenFOAM's snappyHexMesh does.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        const fs::path root(caseDir);
        // OpenFOAM 13 (a top-level controlDict solver): overwrite by default
        // (-noOverwrite keeps the start time), the "..." log forms,
        // constant/geometry, insidePoint and level for refinement regions.
        const bool of13 = io::isFoundationCase(caseDir);
        // OpenFOAM 13 face centres (round-off) for the snap displacements.
        if (of13) {
            io::setFoundationDialect(true);
            of13Mode() = true;
            fk::setFoundation(true);
        }
        const bool deprecatedOverwrite = of13 && overwrite;
        if (of13)
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite is not an option of this OpenFOAM version");
        io::ControlDict control = io::readControlDict(caseDir);
        // Time::setControls: firstTime/latestTime pick from the time
        // directories ("constant", value 0, when there are none).
        if (control.startFrom == "latestTime" || control.startFrom == "firstTime") {
            const auto times = io::listTimes(caseDir);
            control.startTime =
                times.empty() ? 0.0 : (control.startFrom == "latestTime" ? times.back() : times.front()).value;
        }
        Out out;
        out.precision = control.writePrecision;
        CpuTimer timer;
        std::cout << "Create time\n\n";
        // Time::readDict: OptimisationSwitches from controlDict are reported
        // entry by entry (simpleObjectRegistry::setValues), and an enabled
        // write-now signal says so.
        if (const io::Dictionary* os = control.dict.findDict("OptimisationSwitches"); os && !os->empty()) {
            std::cout << "Overriding OptimisationSwitches according to controlDict\n";
            for (const io::Entry* e : os->entries()) {
                if (e->isDict()) io::refuse(kTool, "OptimisationSwitches sub-dictionaries");
                static const std::set<std::string> known = {"writeNowSignal",
                                                            "stopAtWriteNowSignal",
                                                            "fileModificationSkew",
                                                            "fileModificationChecking",
                                                            "commsType",
                                                            "floatTransfer",
                                                            "nProcsSimpleSum",
                                                            "maxThreadFileBufferSize",
                                                            "maxMasterFileBufferSize",
                                                            "fileHandler"};
                if (!known.count(e->keyword())) io::refuse(kTool, "OptimisationSwitches entry " + e->keyword());
                std::string v;
                for (const io::Token& t : e->stream()) v += (v.empty() ? "" : " ") + t.toString();
                std::string k = e->keyword();
                if (k.size() < 15) k.resize(15, ' ');
                std::cout << "    " << k << " " << v << ";\n\n";
                if (e->keyword() == "writeNowSignal" && std::stol(v) >= 0)
                    std::cout << "sigWriteNow : Enabling writing upon signal " << v << "\n";
                if (e->keyword() == "stopAtWriteNowSignal" && std::stol(v) >= 0)
                    std::cout << "sigStopAtWriteNow : Enabling writing and stopping upon signal " << v << "\n";
                if (e->keyword() == "fileHandler" && v != "uncollated") io::refuse(kTool, "fileHandler " + v);
            }
        }
        const std::string startName = io::timeName(control.startTime, control);
        std::cout << "Create mesh for time = " << startName << "\n\n";
        const fs::path meshDir = io::polyMeshDir(caseDir);
        State st;
        st.mesh = io::readPolyMesh(meshDir.string(), &st.extras, false);
        std::cout << "Read mesh in = " << timer.increment() << " s\n";
        if (deprecatedOverwrite)
            std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";
        if (of13) {
            // systemDict: the name (or the -dict value; a directory gets the
            // name appended) is reported before reading.
            std::string shown = "snappyHexMeshDict";
            if (!dictPath.empty()) {
                shown = dictPath;
                const fs::path full = fs::path(dictPath).is_absolute() ? fs::path(dictPath) : root / dictPath;
                if (fs::is_directory(full)) {
                    shown = (fs::path(dictPath) / "snappyHexMeshDict").string();
                    dictPath = (full / "snappyHexMeshDict").string();
                } else if (fs::path(dictPath).has_parent_path()) {
                    dictPath = full.string();
                } else {
                    dictPath = (root / "system" / dictPath).string();
                }
            }
            std::cout << "Reading \"" << shown << "\"\n\n";
        }
        // A refined mesh (cellLevel/pointLevel) only for an OpenFOAM 13
        // run without castellation (checked once the dictionary is read).
        const bool hasLevels = fs::exists(meshDir / "cellLevel") || fs::exists(meshDir / "pointLevel");
        // symmetryPlanePolyPatch::calcGeometry: the plane normal is the
        // average unit face normal of the mesh as read, kept through all
        // later topology changes.
        std::map<std::string, Vec3> symPlaneN;
        for (const auto& p : st.mesh.patches) {
            if (p.type != "symmetryPlane" || p.size == 0) continue;
            Vec3 sum{0, 0, 0};
            std::vector<Vec3> nf;
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                const Vec3 a = ofFaceAreaNormal(st.mesh.points, st.mesh.face(f), st.mesh.faceSize(f));
                const double m = magV(a);
                nf.push_back(m < fk::rootVSmall() ? Vec3{0, 0, 0} : a / m);
                sum = sum + nf.back();
            }
            const Vec3 n = sum / static_cast<double>(p.size);
            for (const Vec3& v : nf) {
                const Vec3 d = n - v;
                if (dotV(d, d) > fk::small()) fatal("Symmetry plane '" + p.name + "' is not planar.");
            }
            symPlaneN[p.name] = n;
        }
        // Coupled patches: rotational cyclic (and cyclicSlip) pairs are
        // ported for castellation; snapping and layers refuse them below.
        bool hasCyclic = false;
        for (const auto& p : st.mesh.patches) {
            if (p.type == "cyclic" || p.type == "cyclicSlip") {
                if (p.coupling.transform != "rotational")
                    io::refuse(kTool,
                               "cyclic patches with transform " +
                                   (p.coupling.transform.empty() ? std::string("unknown") : p.coupling.transform) +
                                   " (" + p.name + ")");
                hasCyclic = hasCyclic || p.size > 0;
            } else if (p.type == "cyclicAMI" || p.type == "processor" || p.type == "processorCyclic" ||
                       p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI") {
                io::refuse(kTool, "coupled patches (" + p.name + ")");
            }
        }

        const fs::path dictFile = dictPath.empty() ? root / "system" / "snappyHexMeshDict" : fs::path(dictPath);
        io::ParseOptions popts;
        popts.caseDir = root.string();
        popts.foundation = of13;
        const io::Dictionary dict = io::readDictionary(dictFile.string(), popts);
        auto sub = [&](const io::Dictionary& d, const char* k) -> const io::Dictionary& {
            if (!d.isDict(k)) fatal(std::string("Entry '") + k + "' not found in dictionary " + dictFile.string());
            return d.subDict(k);
        };
        const io::Dictionary& geometryDict = sub(dict, "geometry");
        const io::Dictionary& refineDict = sub(dict, "castellatedMeshControls");
        const io::Dictionary& motionDict = sub(dict, "meshQualityControls");
        sub(dict, "snapControls");
        const io::Dictionary& layerDict = sub(dict, "addLayersControls");

        // Merge distance.
        Vec3 bbMin = st.mesh.points.empty() ? Vec3{} : st.mesh.points[0], bbMax = bbMin;
        for (const Vec3& p : st.mesh.points) {
            bbMin = Vec3{std::min(bbMin.x, p.x), std::min(bbMin.y, p.y), std::min(bbMin.z, p.z)};
            bbMax = Vec3{std::max(bbMax.x, p.x), std::max(bbMax.y, p.y), std::max(bbMax.z, p.z)};
        }
        const double mergeTol = dict.get<double>("mergeTolerance");
        const Vec3 span = bbMax - bbMin;
        const double mergeDist = mergeTol * std::sqrt(span.x * span.x + span.y * span.y + span.z * span.z);
        std::cout << "\nOverall mesh bounding box  : " << out.vec(bbMin) << " " << out.vec(bbMax)
                  << "\nRelative tolerance         : " << out.num(mergeTol)
                  << "\nAbsolute matching distance : " << out.num(mergeDist) << "\n\n";
        if (control.writeFormat == "ascii" && mergeTol < std::pow(10.0, -control.writePrecision))
            fatal("Your current settings specify ASCII writing with " + std::to_string(control.writePrecision) +
                  " digits precision.\nYour merging tolerance (" + out.num(mergeTol) +
                  ") is finer than this.\nChange to binary writeFormat, or increase the writePrecision\n"
                  "or adjust the merge tolerance (mergeTol).");
        const bool keepPatches = dict.getOrDefault<bool>("keepPatches", false);
        // (An empty debugFlags list is no debug output.)
        const bool debugFlags = dict.found("debugFlags") && !dict.get<std::vector<std::string> >("debugFlags").empty();
        if (dict.getOrDefault<label>("debug", 0) != 0 || debugFlags) io::refuse(kTool, "debug flags");
        // writeFlags: noRefinement skips the refinement data (cellLevel,
        // pointLevel, level0Edge, surfaceIndex); layerSets keeps the sets
        // directory; scalarLevels writes the levels as fields.
        bool writeRefinement = true, keepSets = false, writeLevels = false, writeLayerSets = false,
             writeLayerFields = false;
        if (dict.found("writeFlags")) {
            for (const auto& tok : dict.lookupStream("writeFlags")) {
                if (tok.isPunct()) continue;
                const std::string w = tok.isStringOrWord() ? tok.text : tok.toString();
                if (w == "noRefinement")
                    writeRefinement = false;
                else if (w == "layerSets")
                    keepSets = writeLayerSets = true;
                else if (w == "layerFields")
                    writeLayerFields = true;
                else if (w == "mesh")
                    continue;
                else if (w == "scalarLevels")
                    writeLevels = true;
                else
                    fatal("Unknown writeFlags entry " + w);
            }
        }

        // Geometry.
        std::vector<Shape> shapes;
        // searchableSurface::geometryDir: OpenFOAM 13 reads constant/geometry
        // when it exists.
        const std::string geometryDir =
            of13 && fs::is_directory(root / "constant" / "geometry") ? "geometry" : "triSurface";
        for (const io::Entry* e : geometryDict.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            std::string rawType = g.get<std::string>("type");
            // OpenFOAM 13 searchableSurfaces names (the old names stay
            // accepted as backward-compatible aliases).
            if (of13) {
                if (rawType == "triSurface")
                    rawType = "triSurfaceMesh";
                else if (rawType == "closedTriSurface")
                    rawType = "closedTriSurfaceMesh";
                else if (rawType == "collection")
                    rawType = "searchableSurfaceCollection";
            }
            std::string type = rawType;
            if (type.rfind("searchable", 0) == 0) {
                type = type.substr(10);
                if (!type.empty()) type[0] = static_cast<char>(std::tolower(type[0]));
            }
            Shape s;
            s.name = g.found("name") ? g.get<std::string>("name") : e->keyword();
            s.ioName = e->keyword();
            s.type = type;
            if (type == "box") {
                s.a = readVec(g, "min");
                s.b = readVec(g, "max");
            } else if (type == "sphere") {
                s.a = g.found("origin") ? readVec(g, "origin") : readVec(g, "centre");
                s.radius = g.get<double>("radius");
            } else if (type == "cylinder") {
                s.a = readVec(g, "point1");
                s.b = readVec(g, "point2");
                s.radius = g.get<double>("radius");
            } else if (rawType == "triSurfaceMesh" || rawType == "closedTriSurfaceMesh" ||
                       rawType == "distributedTriSurfaceMesh") {
                // distributedTriSurfaceMesh: in a serial run every query is
                // triSurfaceMesh's (v1912 tests Pstream::parRun()).
                s.type = "triSurface";
                s.closed = rawType == "closedTriSurfaceMesh";
                for (const io::Entry* k : g.entries())
                    if (k->keyword() != "type" && k->keyword() != "name" && k->keyword() != "file" &&
                        k->keyword() != "regions" && k->keyword() != "patchInfo" &&  // patchInfo: not read here
                        !(g.get<std::string>("type") == "distributedTriSurfaceMesh" &&
                          (k->keyword() == "distributionType" || k->keyword() == "mergeDistance")))
                        io::refuse(kTool, "triSurfaceMesh entries with " + k->keyword() + " (" + e->keyword() + ")");
                const std::string fileName = g.found("file") ? g.get<std::string>("file") : e->keyword();
                const fs::path file = root / "constant" / geometryDir / fileName;
                std::string ext = file.extension().string();
                for (char& ch : ext) ch = static_cast<char>(std::tolower(ch));
                // triSurface::read: "<name>.<ext>.gz" is read as <ext>, unzipped.
                if (ext == ".gz") {
                    ext = file.stem().extension().string();
                    for (char& ch : ext) ch = static_cast<char>(std::tolower(ch));
                }
                std::error_code ec;
                if (!io::fileExists(file.string())) fatal("Cannot find triSurfaceMesh file " + file.string());
                TriSurfaceData d;
                bool asciiStl = false;
                if (ext == ".stl") {
                    const std::string raw = io::readFileContents(file.string());
                    // Binary STL: 80-byte header, count, 50 bytes a facet.
                    bool binary = false;
                    if (raw.size() >= 84) {
                        std::uint32_t nTri = 0;
                        std::memcpy(&nTri, raw.data() + 80, 4);
                        binary = raw.size() == 84 + 50 * static_cast<std::size_t>(nTri);
                    }
                    asciiStl = !binary;
                    d = readStlSurface(raw, fileName, kTool);
                } else if (ext == ".obj")
                    d = readObjSurface(io::readFileContents(file.string()), fileName, kTool, !of13Mode());
                else
                    io::refuse(kTool, "triSurfaceMesh files of type " + ext + " (" + fileName + ")");
                for (const auto& q : d.points) s.tp.push_back(Vec3{q[0], q[1], q[2]});
                for (const auto& f : d.faces) s.tf.push_back({f[0], f[1], f[2]});
                for (int r : d.region) s.treg.push_back(r);
                s.regionNames = d.regionNames;
                // An ASCII STL "solid" without a name is the region "solid"
                // (STLAsciiParse::beginSolid).
                // OBJ faces before any group go to "zone0"
                // (OBJsurfaceFormat::read).
                for (std::string& rn : s.regionNames)
                    if (rn.empty()) {
                        if (ext == ".obj") {
                            rn = "zone0";
                            continue;
                        }
                        if (!asciiStl) io::refuse(kTool, "surfaces with unnamed regions (" + fileName + ")");
                        rn = "solid";
                    }
                // searchableSurfaces: user names for the surface's regions.
                // The patch takes the user name as it is; the local name
                // stays the key for refinementSurfaces' regions.
                s.regionUserNames.assign(s.regionNames.size(), "");
                if (const io::Dictionary* rd = g.findDict("regions"))
                    for (std::size_t r = 0; r < s.regionNames.size(); ++r)
                        if (const io::Dictionary* d2 = rd->findDict(s.regionNames[r]))
                            s.regionUserNames[r] = d2->get<std::string>("name");
            } else if (rawType == "searchableSurfaceCollection") {
                // searchableSurfaceCollection: members are earlier geometries
                // (looked up by keyword), scaled then moved by a Cartesian
                // coordinate system.
                s.type = "collection";
                s.mergeSubRegions = g.get<bool>("mergeSubRegions");
                std::cout << "SearchableCollection : " << s.ioName << "\n";
                label startIndex = 0;
                for (const io::Entry* me : g.entries()) {
                    if (!me->isDict()) continue;
                    const io::Dictionary& sd = me->dict();
                    const Vec3 scale = readVec(sd, "scale");
                    // The old form keeps the system in a coordinateSystem
                    // sub-dictionary (type cartesian) with its axes in a
                    // coordinateRotation (type axesRotation or axes).
                    const io::Dictionary& tdOuter = sd.subDict("transform");
                    const bool oldForm = tdOuter.found("coordinateSystem");
                    const io::Dictionary& cs = oldForm ? tdOuter.subDict("coordinateSystem") : tdOuter;
                    if (oldForm && cs.found("type") && cs.get<std::string>("type") != "cartesian")
                        io::refuse(kTool, "searchableSurfaceCollection coordinate systems of type " +
                                              cs.get<std::string>("type") + " (" + e->keyword() + ")");
                    const bool oldRot = oldForm && cs.found("coordinateRotation");
                    if (oldRot) {
                        const io::Dictionary& rd = cs.subDict("coordinateRotation");
                        const std::string rt = rd.found("type") ? rd.get<std::string>("type") : "";
                        if (rt != "axesRotation" && rt != "axes")
                            io::refuse(kTool, "searchableSurfaceCollection rotations of type " + rt + " (" +
                                                  e->keyword() + ")");
                    }
                    const io::Dictionary& td = oldRot ? cs.subDict("coordinateRotation") : cs;
                    if ((!oldForm && (td.found("rotation") || td.found("coordinateRotation") || td.found("type"))) ||
                        (oldForm && !oldRot && (cs.found("rotation") || cs.found("coordinateRotation"))))
                        io::refuse(kTool, "searchableSurfaceCollection transforms other than origin with e1/e2/e3 (" +
                                              e->keyword() + ")");
                    const Vec3 origin = cs.found("origin") ? readVec(cs, "origin") : Vec3{0, 0, 0};
                    // coordinateRotations::axes: the identity only.
                    std::string axesText;
                    auto unitAlong = [](const Vec3& v, int d) {
                        const double c[3] = {v.x, v.y, v.z};
                        for (int k = 0; k < 3; ++k)
                            if (k == d ? !(c[k] > 0) : c[k] != 0) return false;
                        return true;
                    };
                    bool identity = false;
                    if (td.found("e1") && td.found("e2")) {
                        const Vec3 a1 = readVec(td, "e1"), a2 = readVec(td, "e2");
                        identity = unitAlong(a1, 0) && unitAlong(a2, 1);
                        axesText = "e1: " + out.vec(a1) + " e2: " + out.vec(a2);
                    } else if (td.found("e2") && td.found("e3")) {
                        const Vec3 a1 = readVec(td, "e2"), a2 = readVec(td, "e3");
                        identity = unitAlong(a1, 1) && unitAlong(a2, 2);
                        axesText = "e2: " + out.vec(a1) + " e3: " + out.vec(a2);
                    } else if (td.found("e3") && td.found("e1")) {
                        const Vec3 a1 = readVec(td, "e3"), a2 = readVec(td, "e1");
                        identity = unitAlong(a1, 2) && unitAlong(a2, 0);
                        axesText = "e1: " + out.vec(a2) + " e3: " + out.vec(a1);
                    } else {
                        io::refuse(kTool, "searchableSurfaceCollection transforms without e1/e2/e3 axes (" +
                                              e->keyword() + ")");
                    }
                    if (!identity)
                        io::refuse(kTool,
                                   "searchableSurfaceCollection transforms with a rotation (" + e->keyword() + ")");
                    const std::string subName = sd.get<std::string>("surface");
                    const Shape* member = nullptr;
                    for (const Shape& o : shapes)
                        if (o.ioName == subName) member = &o;
                    if (!member) fatal("Cannot find searchableSurface " + subName + " for collection " + e->keyword());
                    if (member->type != "box" && member->type != "sphere" && member->type != "cylinder")
                        io::refuse(kTool, "searchableSurfaceCollection members of type " + member->type + " (" +
                                              subName + ")");
                    s.sub.push_back(*member);
                    s.subScale.push_back(scale);
                    s.subOrigin.push_back(origin);
                    s.subOffset.push_back(startIndex);
                    startIndex += member->size();
                    if (of13) {
                        // OpenFOAM 13: transform { coordinateSystem { type
                        // cartesian; origin; coordinateRotation { type
                        // axesRotation; ... } } }, printed as its dictionary.
                        if (!oldRot || cs.get<std::string>("type") != "cartesian" ||
                            cs.subDict("coordinateRotation").get<std::string>("type") != "axesRotation")
                            io::refuse(kTool,
                                       "OpenFOAM 13 collection transforms other than coordinateSystem "
                                       "cartesian with axesRotation (" +
                                           e->keyword() + ")");
                        std::cout << "    instance : " << me->keyword() << "\n    surface  : " << member->ioName
                                  << "\n    scale    : " << out.vec(scale) << "\n    coordsys : cartesian\n{\n"
                                  << "    type            cartesian;\n    origin          " << out.vec(origin)
                                  << ";\n    coordinateRotation\n    {\n        type            axesRotation;\n"
                                  << "        e1              (1 0 0);\n        e2              (0 1 0);\n"
                                  << "        e3              (0 0 1);\n    }\n}\n\n";
                    } else {
                        std::cout << "    instance : " << me->keyword() << "\n    surface  : " << member->ioName
                                  << "\n    scale    : " << out.vec(scale)
                                  << "\n    transform: origin: " << out.vec(origin) << " " << axesText << "\n";
                    }
                    // regions(): instance_surfI when merged, else instance_region.
                    if (s.mergeSubRegions) {
                        s.regionNames.push_back(me->keyword() + "_" + std::to_string(s.sub.size() - 1));
                    } else {
                        s.regionNames.push_back(me->keyword() + "_region0");
                    }
                }
                s.subOffset.push_back(startIndex);
                s.regionUserNames.assign(s.regionNames.size(), "");
            } else {
                io::refuse(kTool, "geometry of type " + g.get<std::string>("type") + " (" + e->keyword() + ")");
            }
            shapes.push_back(s);
        }

        // Refinement surfaces and features.
        std::cout << (of13 ? "Reading refinement surfaces...\n" : "Reading refinement surfaces.\n");
        std::vector<RefSurface> surfaces;
        if (const io::Dictionary* sd = refineDict.findDict("refinementSurfaces")) {
            std::set<std::string> unused;
            for (const io::Entry* e : sd->entries()) unused.insert(e->keyword());
            for (std::size_t g = 0; g < shapes.size(); ++g) {
                const io::Entry* e = sd->findEntry(shapes[g].name);
                if (!e || !e->isDict()) continue;
                unused.erase(e->keyword());
                const io::Dictionary& d = e->dict();
                static const std::set<std::string> kSurfKeys = {
                    "level",          "patchInfo",   "regions",           "faceZone", "cellZone",
                    "cellZoneInside", "insidePoint", "zoneInside",        "faceType", "gapLevel",
                    "gapMode",        "blockLevel",  "gapLevelIncrement", "inGroups"};  // inGroups: not read by v1912
                const bool esiBuffer = !of13 && io::esiVersion() >= 2412;
                for (const io::Entry* k : d.entries())
                    if (!kSurfKeys.count(k->keyword()) && !(of13 && k->keyword() == "mode") &&
                        !(esiBuffer && (k->keyword() == "addBufferLayers" || k->keyword() == "insidePoints")))
                        io::refuse(kTool, "refinementSurfaces entries with " + k->keyword());

                RefSurface rs;
                rs.geom = static_cast<label>(g);
                rs.name = shapes[g].name;
                auto readLevel = [&](const io::Dictionary& ld, const std::string& what, RefRegion& r) {
                    const std::vector<double> lv = ld.get<std::vector<double> >("level");
                    if (lv.size() != 2) fatal("level of refinement surface " + what + " should be (min max)");
                    r.minLevel = static_cast<label>(lv[0]);
                    r.maxLevel = static_cast<label>(lv[1]);
                };
                auto readPatchInfo = [&](const io::Dictionary& pd, RefRegion& r) {
                    if (!pd.isDict("patchInfo")) return;
                    const io::Dictionary& pi = pd.subDict("patchInfo");
                    r.patchType = pi.get<std::string>("type");
                    r.patchInfo = pi;
                };
                // gapLevel/gapMode (refinementSurfaces: extendedGapLevel).
                auto readGap = [&](const io::Dictionary& gd, const std::string& what, RefRegion& r) {
                    r.gap = {0, 0, 0};
                    if (gd.found("gapLevel")) {
                        const std::vector<double> gl = gd.get<std::vector<double> >("gapLevel");
                        if (gl.size() != 3) fatal("gapLevel of refinement surface " + what + " should be (n min max)");
                        r.gap = {static_cast<label>(gl[0]), static_cast<label>(gl[1]), static_cast<label>(gl[2])};
                    }
                    r.gapMode = readGapMode(gd);
                    if (r.gapMode == GAP_UNKNOWN || r.gap[0] < 0 || r.gap[1] < 0 || r.gap[2] < 0 || r.gap[1] > r.gap[2])
                        fatal("Illegal gapLevel specification for surface " + what);
                    if (gd.getOrDefault<label>("gapLevelIncrement", 0) != 0)
                        io::refuse(kTool, "refinementSurfaces with gapLevelIncrement");
                };
                RefRegion base;
                readLevel(d, rs.name, base);
                readPatchInfo(d, base);
                readGap(d, rs.name, base);
                if (d.found("blockLevel")) base.blockLevel = d.get<label>("blockLevel");
                if (esiBuffer) base.addBufferLayers = d.getOrDefault<bool>("addBufferLayers", true);
                // surfaceZonesInfo(surface, dict)
                if (d.found("faceZone")) {
                    rs.faceZone = d.get<std::string>("faceZone");
                    bool hasSide = false;
                    // OpenFOAM 13 reads `mode` first, then `cellZoneInside`.
                    const char* sideKey = of13 && d.found("mode") ? "mode" : "cellZoneInside";
                    if (d.found(sideKey)) {
                        hasSide = true;
                        const std::string m = d.get<std::string>(sideKey);
                        if (m == "inside")
                            rs.zoneInside = ZoneInside::Inside;
                        else if (m == "outside")
                            rs.zoneInside = ZoneInside::Outside;
                        else if (m == "insidePoint")
                            rs.zoneInside = ZoneInside::InsidePoint;
                        else if (m == "none")
                            rs.zoneInside = ZoneInside::None;
                        else
                            fatal(m + " is not in enumeration: 4 ( inside outside insidePoint none )");
                        if (rs.zoneInside == ZoneInside::InsidePoint) {
                            if (esiBuffer && d.found("insidePoints")) {
                                // v2412 surfaceZonesInfo: a list of inside points.
                                if (d.found("insidePoint"))
                                    fatal("Cannot supply both 'insidePoint' and 'insidePoints' in " + d.path());
                                std::vector<double> nums;
                                const io::TokenList& t = d.lookupStream("insidePoints");
                                for (const auto& tk : t)
                                    if (tk.isNumber()) nums.push_back(tk.number());
                                const std::size_t skip = !t.empty() && t[0].isLabel() ? 1 : 0;
                                if (nums.size() < skip || (nums.size() - skip) % 3 != 0)
                                    fatal("Cannot read insidePoints in " + d.path());
                                for (std::size_t k = skip; k + 2 < nums.size(); k += 3)
                                    rs.insidePoints.push_back(Vec3{nums[k], nums[k + 1], nums[k + 2]});
                                if (rs.insidePoints.empty()) io::refuse(kTool, "an empty insidePoints list");
                                rs.insidePoint = rs.insidePoints[0];
                            } else {
                                rs.insidePoint = readVec(d, "insidePoint");
                                rs.insidePoints = {rs.insidePoint};
                            }
                        }
                    } else if (!of13 && d.found("zoneInside")) {
                        hasSide = true;
                        rs.zoneInside = d.get<bool>("zoneInside") ? ZoneInside::Inside : ZoneInside::Outside;
                    }
                    if (d.found("cellZone")) {
                        rs.cellZone = d.get<std::string>("cellZone");
                        if ((rs.zoneInside == ZoneInside::Inside || rs.zoneInside == ZoneInside::Outside) &&
                            !(shapes[g].type != "triSurface" || buildSideAddressing(shapes[g]))) {
                            if (!of13)
                                io::refuse(kTool, "cellZoneInside inside/outside on a surface that is not closed");
                            // OpenFOAM 13 warns and leaves the surface to the walk.
                            rs.closed = false;
                            std::cerr << "--> FOAM Warning : \n";
                            std::cout << "    From function Foam::surfaceZonesInfo::surfaceZonesInfo(const "
                                         "Foam::searchableSurface&, const Foam::dictionary&)\n    in file "
                                         "refinementSurfaces/surfaceZonesInfo.C at line 99\n    Reading \""
                                      << fs::absolute(dictFile).lexically_normal().string() << "/" << rs.name << "\""
                                      << (dictEndLine(d) >= 0 ? " at line " + std::to_string(dictEndLine(d)) : "")
                                      << "\n    Illegal entry zoneInside "
                                      << (rs.zoneInside == ZoneInside::Inside ? "inside" : "outside")
                                      << " for faceZone " << rs.faceZone << " since surface is not closed.\n";
                        }
                    } else if (hasSide)
                        io::refuse(kTool, "cellZoneInside without cellZone (v1912 warning)");
                    if (d.found("faceType")) {
                        rs.faceType = d.get<std::string>("faceType");
                        if (rs.faceType != "internal" && rs.faceType != "baffle" && rs.faceType != "boundary")
                            fatal(rs.faceType + " is not in enumeration: 3 ( internal baffle boundary )");
                    }
                }
                const Shape& sh = shapes[g];
                const label nReg = sh.nRegions();
                const io::Dictionary* regDict = d.findDict("regions");
                for (label r = 0; r < nReg; ++r) {
                    RefRegion rr = base;
                    const bool named = sh.type == "triSurface" || sh.type == "collection";
                    const std::string rname = named ? sh.regionNames[static_cast<std::size_t>(r)] : "region0";
                    const std::string user = named ? sh.regionUserNames[static_cast<std::size_t>(r)] : std::string();
                    rr.name = !user.empty() ? user : nReg == 1 ? rs.name : rs.name + "_" + rname;
                    if (regDict && regDict->isDict(rname)) {
                        const io::Dictionary& rd = regDict->subDict(rname);
                        for (const io::Entry* k : rd.entries())
                            if (k->keyword() != "level" && k->keyword() != "patchInfo" && k->keyword() != "gapLevel" &&
                                k->keyword() != "gapMode" && k->keyword() != "blockLevel" &&
                                k->keyword() != "gapLevelIncrement" && k->keyword() != "status" &&  // not read by v1912
                                !(esiBuffer && k->keyword() == "addBufferLayers"))
                                io::refuse(kTool, "refinementSurfaces region entries with " + k->keyword());
                        if (rd.found("level")) readLevel(rd, rs.name + " " + rname, rr);
                        readPatchInfo(rd, rr);
                        readGap(rd, rs.name + " " + rname, rr);
                        if (esiBuffer && rd.found("addBufferLayers"))
                            rr.addBufferLayers = rd.get<bool>("addBufferLayers");
                        if (rd.found("blockLevel")) rr.blockLevel = rd.get<label>("blockLevel");
                    }
                    rs.regions.push_back(rr);
                }
                // refinementSurfaces ignores region keys that match no region.
                surfaces.push_back(rs);
            }
            if (!unused.empty()) io::refuse(kTool, "refinementSurfaces entries that name no geometry");
        }
        label nGlobalRegions = 0;
        for (RefSurface& rs : surfaces) {
            rs.firstRegion = nGlobalRegions;
            nGlobalRegions += static_cast<label>(rs.regions.size());
        }
        // surfaceZonesInfo::addCellZonesToMesh: the cellZones of the named
        // surfaces, after the existing ones (faceZones come with the patches).
        auto findZone = [](const std::vector<io::Zone>& zs, const std::string& n) {
            for (std::size_t z = 0; z < zs.size(); ++z)
                if (zs[z].name == n) return static_cast<label>(z);
            return label(-1);
        };
        for (RefSurface& rs : surfaces) {
            if (rs.faceZone.empty() || rs.cellZone.empty()) continue;
            label z = findZone(st.extras.cellZones, rs.cellZone);
            if (z < 0) {
                io::Zone nz;
                nz.name = rs.cellZone;
                nz.type = "cellZone";
                st.extras.cellZones.push_back(nz);
                z = static_cast<label>(st.extras.cellZones.size() - 1);
            }
            rs.cellZoneID = z;
        }
        // refinementParameters: locationInMesh (zone "none") or
        // locationsInMesh ((point zone) ...); then addCellZonesToMesh for
        // the named zones.
        std::vector<Vec3> locations;
        std::vector<std::string> zonesInMesh;
        if (of13) {
            // OpenFOAM 13 refinementParameters::cellSelectionPoints:
            // insidePoints, else insidePoint, else locationInMesh.
            if (refineDict.found("outsidePoints") || refineDict.found("outsidePoint"))
                io::refuse(kTool, "outsidePoint/outsidePoints");
            if (refineDict.found("insidePoints")) {
                std::vector<double> nums;
                for (const auto& t : refineDict.lookupStream("insidePoints"))
                    if (t.isNumber()) nums.push_back(t.number());
                const io::TokenList& t = refineDict.lookupStream("insidePoints");
                std::size_t skip = !t.empty() && t[0].isLabel() ? 1 : 0;  // optional list size
                if ((nums.size() - skip) % 3 != 0) fatal("Cannot read insidePoints in " + refineDict.path());
                for (std::size_t k = skip; k + 2 < nums.size(); k += 3) {
                    locations.push_back(Vec3{nums[k], nums[k + 1], nums[k + 2]});
                    zonesInMesh.push_back("none");
                }
            } else if (refineDict.found("insidePoint") || refineDict.found("locationInMesh")) {
                locations.push_back(
                    readVec(refineDict, refineDict.found("insidePoint") ? "insidePoint" : "locationInMesh"));
                zonesInMesh.push_back("none");
            } else {
                fatal(
                    "Neither insidePoint/insidePoints nor outsidePoint/outsidePoints specified: cannot select any "
                    "cells.");
            }
        } else if (refineDict.found("locationInMesh")) {
            if (refineDict.found("locationsInMesh"))
                fatal("Cannot both specify 'locationInMesh' and 'locationsInMesh'");
            locations.push_back(readVec(refineDict, "locationInMesh"));
            zonesInMesh.push_back("none");
        } else if (refineDict.found("locationsInMesh")) {
            const io::TokenList& t = refineDict.lookupStream("locationsInMesh");
            std::size_t i = 0;
            auto bad = [&]() { fatal("Cannot read locationsInMesh in " + refineDict.path()); };
            auto punct = [&](char c) {
                if (i >= t.size() || !t[i].isPunct(c)) bad();
                ++i;
            };
            auto number = [&]() {
                if (i >= t.size() || !t[i].isNumber()) bad();
                return t[i++].number();
            };
            if (i < t.size() && t[i].isLabel()) ++i;  // optional list size
            punct('(');
            while (i < t.size() && !t[i].isPunct(')')) {
                punct('(');
                punct('(');
                const double x = number(), y = number(), z = number();
                punct(')');
                if (i >= t.size() || !t[i].isStringOrWord()) bad();
                std::string zn = t[i++].text;
                if (zn.empty()) zn = "none";
                punct(')');
                locations.push_back(Vec3{x, y, z});
                zonesInMesh.push_back(zn);
            }
            punct(')');
        } else {
            fatal("No 'locationInMesh' or 'locationsInMesh' provided");
        }
        for (const std::string& zn : zonesInMesh) {
            if (zn == "none" || findZone(st.extras.cellZones, zn) >= 0) continue;
            io::Zone nz;
            nz.name = zn;
            nz.type = "cellZone";
            st.extras.cellZones.push_back(nz);
        }
        std::cout << "Read refinement surfaces in = " << timer.increment() << " s\n\n";

        // Shells.
        // shellSurfaces: refinementRegions or limitRegions.
        auto readShells = [&](const io::Dictionary& regions, const char* what, bool limit) {
            std::vector<Shell> shells;
            std::set<std::string> unmatched;
            for (const io::Entry* e : regions.entries()) unmatched.insert(e->keyword());
            for (std::size_t g = 0; g < shapes.size(); ++g) {
                const io::Entry* e = regions.findEntry(shapes[g].name);
                if (!e) continue;
                unmatched.erase(e->keyword());
                const io::Dictionary& d = e->dict();
                const std::string mode = d.get<std::string>("mode");
                const bool spanMode = of13 && (mode == "insideSpan" || mode == "outsideSpan");
                if (mode != "inside" && mode != "outside" && mode != "distance" && !spanMode)
                    fatal("Unknown refinement mode " + mode);
                if (of13 && mode == "distance" &&
                    (d.found("smoothDirection") || d.found("regions") || d.found("gapLevel") ||
                     d.found("levelIncrement") || d.found("gapMode")))
                    io::refuse(kTool, "distance refinement regions with extra entries");
                for (const char* k : {"smoothDirection", "regions"})
                    if (d.found(k)) io::refuse(kTool, std::string("refinement regions with ") + k);
                Shell sh;
                sh.geom = static_cast<label>(g);
                sh.inside = mode == "inside" || mode == "insideSpan";
                sh.distance = mode == "distance";
                if (spanMode) {
                    // refinementRegions::setAndCheckLevels: level (distance level).
                    std::vector<double> nums;
                    for (const auto& tk : d.lookupStream("level"))
                        if (tk.isNumber()) nums.push_back(tk.number());
                    if (nums.size() != 2) fatal("Cannot read level (distance level) of shell " + shapes[g].name);
                    sh.span = true;
                    sh.spanDistance = nums[0];
                    sh.level = static_cast<label>(nums[1]);
                    const Shape& gs = shapes[g];
                    if (gs.type != "triSurface")
                        fatal("Surface " + gs.ioName +
                              " is not a triSurface as required by refinement modes insideSpan "
                              "and outsideSpan");
                    if (!gs.closed)
                        io::refuse(kTool, "insideSpan/outsideSpan on a surface that is not closed (" + gs.ioName + ")");
                    sh.cellsAcrossSpan = d.get<double>("cellsAcrossSpan");
                    // The surface's local points: numbered by first use.
                    sh.localPoint.assign(gs.tp.size(), -1);
                    label nLocal = 0;
                    for (const auto& f : gs.tf)
                        for (label v : f)
                            if (sh.localPoint[static_cast<std::size_t>(v)] == -1)
                                sh.localPoint[static_cast<std::size_t>(v)] = nLocal++;
                    const fs::path cfile =
                        root / "constant" / "geometry" /
                        (gs.ioName + ".closeness." + (sh.inside ? "internal" : "external") + "PointCloseness");
                    if (!io::fileExists(cfile.string())) fatal("Cannot find file " + cfile.string());
                    const io::Dictionary cd = io::readDictionary(cfile.string());
                    sh.closeness = io::readPatchEntry(cd, "value", 1, static_cast<std::size_t>(nLocal));
                    std::cout << "Refinement level " << sh.level << " for all cells "
                              << (sh.inside ? "inside" : "outside") << " " << gs.ioName << " within distance "
                              << out.num(sh.spanDistance) << "\n";
                } else if (of13 && !sh.distance && (d.found("level") || !d.found("levels"))) {
                    // OpenFOAM 13 refinementRegions::setAndCheckLevels: `level`
                    // (levels kept for backward compatibility, a warning when
                    // both are given).
                    if (d.found("levels")) io::refuse(kTool, "refinement regions with both level and levels");
                    const io::TokenList& lt = d.lookupStream("level");
                    if (lt.size() != 1 || !lt[0].isLabel()) fatal("Cannot read level of shell " + shapes[g].name);
                    sh.level = static_cast<label>(lt[0].number());
                    sh.levels = {sh.level};
                    if (sh.level < -1)
                        fatal("Shell " + shapes[g].name + " has illegal refinement level " + std::to_string(sh.level));
                    if (sh.level == -1 && !limit) io::refuse(kTool, "refinement level -1 (cell removal)");
                } else {
                    // levels ((distance level) ...): one pair for inside/outside.
                    const io::TokenList& toks = d.lookupStream("levels");
                    std::vector<double> nums;
                    for (const auto& t : toks)
                        if (t.isNumber()) nums.push_back(t.number());
                    if (nums.size() % 2 != 0 || nums.empty())
                        fatal("levels of shell " + shapes[g].name + ": (distance level) pairs");
                    if (mode != "distance" && nums.size() != 2)
                        fatal("For refinement mode " + mode +
                              " specify only one distance+level. (its distance gets discarded)");
                    // shellSurfaces::setAndCheckLevels
                    for (std::size_t j = 0; j < nums.size(); j += 2) {
                        sh.dists.push_back(nums[j]);
                        sh.levels.push_back(static_cast<label>(nums[j + 1]));
                        const label lv = sh.levels.back();
                        if (lv < -1)
                            fatal("Shell " + shapes[g].name + " has illegal refinement level " + std::to_string(lv));
                        if (lv == -1 && !limit) io::refuse(kTool, "refinement level -1 (cell removal)");
                        if (j > 0 &&
                            (sh.dists.back() <= sh.dists[sh.dists.size() - 2] || lv > sh.levels[sh.levels.size() - 2]))
                            fatal("For refinement mode " + mode +
                                  " : Refinement should be specified in order of increasing distance (and decreasing "
                                  "refinement level).\nDistance:" +
                                  out.num(sh.dists.back()) + " refinementLevel:" + std::to_string(lv));
                    }
                    sh.level = sh.levels[0];
                    if (sh.distance) {
                        std::cout << "Refinement level according to distance to " << shapes[g].ioName << "\n";
                        for (std::size_t j = 0; j < sh.levels.size(); ++j)
                            std::cout << "    level " << sh.levels[j] << " for all cells within "
                                      << out.num(sh.dists[j]) << " metre.\n";
                    }
                }  // levels
                if (!sh.distance && !sh.span && shapes[g].type == "triSurface" && !shapes[g].closed &&
                    !buildSideAddressing(shapes[g]))
                    fatal(of13 ? "Shell " + shapes[g].name + " does not support testing for inside/outside"
                               : "Shell " + shapes[g].name + " does not support testing for " + mode +
                                     "\nProbably it is not closed.");
                if (of13 && (d.found("gapLevel") || d.found("levelIncrement") || d.found("gapMode")))
                    io::refuse(kTool, "OpenFOAM 13 refinement regions with gapLevel/levelIncrement");
                if (d.found("gapLevel")) {
                    const std::vector<double> gl = d.get<std::vector<double> >("gapLevel");
                    if (gl.size() != 3) fatal("gapLevel of shell " + shapes[g].name + " should be (n min max)");
                    sh.gap = {static_cast<label>(gl[0]), static_cast<label>(gl[1]), static_cast<label>(gl[2])};
                }
                sh.gapMode = readGapMode(d);
                if (d.found("levelIncrement")) {
                    if (sh.distance) fatal("Unsupported mode distance");
                    std::vector<double> li;
                    for (const auto& t : d.lookupStream("levelIncrement"))
                        if (t.isNumber()) li.push_back(t.number());
                    if (li.size() != 5)
                        fatal("levelIncrement of shell " + shapes[g].name + " should be (min max (nx ny nz))");
                    sh.dirMin = static_cast<label>(li[0]);
                    sh.dirMax = static_cast<label>(li[1]);
                    sh.dirIncrement = {static_cast<label>(li[2]), static_cast<label>(li[3]), static_cast<label>(li[4])};
                }
                if (sh.distance && sh.gap[2] > 0)
                    fatal("'gapLevel' specification cannot be used with mode distance for shell " + shapes[g].ioName);
                shells.push_back(sh);
                if (!sh.distance && !sh.span)
                    std::cout << "Refinement level " << sh.level << " for all cells " << mode << " " << shapes[g].ioName
                              << "\n";
                if (d.found("levelIncrement"))
                    std::cout << "Additional directional refinement level for all cells " << mode << " "
                              << shapes[g].ioName << "\n";
                // shellSurfaces::checkGapLevels (region 0)
                if (sh.gap[0] > 0)
                    std::cout << "Refinement level up to " << sh.gap[2] << " for all cells in gaps for shell "
                              << shapes[g].ioName << "\n";
            }
            if (!unmatched.empty()) io::refuse(kTool, std::string(what) + " entries that name no geometry");
            // shellSurfaces::orient: triangulated shells flipped so a point
            // beyond all of them is outside.
            {
                Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                bool hasSurface = false;
                for (const Shell& sh : shells) {
                    const Shape& g = shapes[static_cast<std::size_t>(sh.geom)];
                    if (sh.distance || g.type != "triSurface" || g.tf.empty()) continue;
                    hasSurface = true;
                    for (const Vec3& q : g.tp) {
                        lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                        hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                    }
                }
                if (hasSurface) {
                    const Vec3 outsidePt = hi + (hi - lo);
                    for (const Shell& sh : shells) {
                        Shape& g = shapes[static_cast<std::size_t>(sh.geom)];
                        if (sh.distance || g.type != "triSurface") continue;
                        if (orientShell(g, outsidePt))
                            std::cout << (of13 ? "refinementRegions" : "shellSurfaces")
                                      << " : Flipped orientation of surface " << g.ioName << " so point "
                                      << out.vec(outsidePt) << " is outside.\n";
                    }
                }
            }
            return shells;
        };
        std::cout << (of13 ? "Reading refinement regions...\n" : "Reading refinement shells.\n");
        // OpenFOAM 13: refinementRegions is optional.
        static const io::Dictionary noRegions;
        std::vector<Shell> shells = readShells(
            of13 && !refineDict.isDict("refinementRegions") ? noRegions : sub(refineDict, "refinementRegions"),
            "refinementRegions", false);
        std::cout << (of13 ? "Read refinement regions in = " : "Read refinement shells in = ") << timer.increment()
                  << " s\n\n";
        if (!of13) std::cout << "Setting refinement level of surface to be consistent with shells.\n";
        // shellSurfaces::findHigherLevel of one shell: `level` raised to the
        // shell's level at p. Distance mode: the farthest band of a higher
        // level is searched, then the band the nearest point lies in.
        auto raiseByShell = [&](const Shell& shl, const Vec3& p, label level) {
            const Shape& shp = shapes[static_cast<std::size_t>(shl.geom)];
            if (!shl.distance) return shl.level > level && shp.inside(p) == shl.inside ? shl.level : level;
            for (std::size_t j = shl.levels.size(); j-- > 0;) {
                if (shl.levels[j] <= level) continue;
                const LineHit h = nearestOnShape(shp, p, shl.dists[j] * shl.dists[j]);
                if (!h.hit) return level;
                const Vec3 dv = h.p - p;
                const double dist = std::sqrt(dv.x * dv.x + dv.y * dv.y + dv.z * dv.z);
                std::size_t k = 0;  // findLower + 1: the first band not below dist
                while (k < shl.dists.size() && shl.dists[k] < dist) ++k;
                return shl.levels[k];
            }
            return level;
        };
        // shellSurfaces::findHigherLevel: the highest shell level above `level`.
        // meshCutter level0EdgeLength (of the starting mesh), for span shells.
        double spanLevel0Edge = -1;
        for (const Shell& shl : shells)
            if (shl.span && spanLevel0Edge < 0) spanLevel0Edge = double(HexRefinement(st.mesh, true).level0Edge());
        auto shellLevelAt = [&](const Vec3& p, label level) {
            for (const Shell& shl : shells) {
                if (shl.span) {
                    // refinementRegions::findHigherLevel, insideSpan/outsideSpan:
                    // no inside test; the level from the closeness at the
                    // nearest surface point within the distance (it may lower
                    // the level).
                    if (!(shl.level > level)) continue;
                    const Shape& gs = shapes[static_cast<std::size_t>(shl.geom)];
                    const LineHit h = nearestOnShape(gs, p, shl.spanDistance * shl.spanDistance);
                    if (!h.hit) continue;
                    const auto& f = gs.tf[static_cast<std::size_t>(h.index)];
                    const Vec3& a = gs.tp[static_cast<std::size_t>(f[0])];
                    const Vec3 v0 = gs.tp[static_cast<std::size_t>(f[1])] - a;
                    const Vec3 v1 = gs.tp[static_cast<std::size_t>(f[2])] - a;
                    const Vec3 v2 = h.p - a;
                    // triangle::pointToBarycentric
                    const double d00 = dotV(v0, v0), d01 = dotV(v0, v1), d11 = dotV(v1, v1);
                    const double d20 = dotV(v2, v0), d21 = dotV(v2, v1);
                    const double denom = d00 * d11 - d01 * d01;
                    double b0, b1, b2;
                    if (std::abs(denom) < fk::small()) {
                        b0 = b1 = b2 = 1.0 / 3.0;
                    } else {
                        b1 = (d11 * d20 - d01 * d21) / denom;
                        b2 = (d00 * d21 - d01 * d20) / denom;
                        b0 = 1 - b1 - b2;
                    }
                    auto cl = [&](int k) {
                        return shl.closeness[static_cast<std::size_t>(
                            shl.localPoint[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])])];
                    };
                    const double spanV = cl(0) * b0 + cl(1) * b1 + cl(2) * b2;
                    const double minSpan = shl.cellsAcrossSpan * spanLevel0Edge / double(1 << (shl.level - 1));
                    if (spanV > minSpan) {
                        // Foam::log2(label): the ratio truncated to a label,
                        // then its highest set bit (0 for 0).
                        label ratio = static_cast<label>(shl.cellsAcrossSpan * spanLevel0Edge / spanV);
                        label lg = 0;
                        while (ratio >>= 1) ++lg;
                        const label lv = lg + 1;
                        level = std::min(shl.level, lv);
                    } else {
                        level = shl.level;
                    }
                    continue;
                }
                level = raiseByShell(shl, p, level);
            }
            return level;
        };
        // refinementSurfaces::setMinLevelFields: per triangle the level of its
        // region raised by the shells around its centre (-1 when its points
        // see other shell levels).
        // OpenFOAM 13 (refinementSurfaces::setMinLevelFields, from the
        // meshRefinement constructor, silent): only surfaces with more than
        // one region; each triangle takes the higher of its region level and
        // the shell level at its centre (extendedRefinementSpan, default
        // true; else the region level).
        const bool extendedSpan = refineDict.getOrDefault<bool>("extendedRefinementSpan", true);
        for (const RefSurface& rs : surfaces) {
            Shape& sh = shapes[static_cast<std::size_t>(rs.geom)];
            if (sh.type != "triSurface" || sh.tf.size() <= 10) continue;
            const std::size_t nT = sh.tf.size();
            if (of13) {
                if (sh.regionNames.size() <= 1) continue;
                sh.levelField.resize(nT);
                for (std::size_t t = 0; t < nT; ++t) {
                    const auto& f = sh.tf[t];
                    const Vec3& a = sh.tp[static_cast<std::size_t>(f[0])];
                    const Vec3& b = sh.tp[static_cast<std::size_t>(f[1])];
                    const Vec3& c = sh.tp[static_cast<std::size_t>(f[2])];
                    const Vec3 ctr = (1.0 / 3.0) * (a + b + c);
                    const label lvl = rs.regions[static_cast<std::size_t>(sh.treg[t])].minLevel;
                    sh.levelField[t] = extendedSpan ? std::max(lvl, shellLevelAt(ctr, lvl)) : lvl;
                }
                continue;
            }
            std::vector<label> minLevelField(nT), shellLevel(nT);
            for (std::size_t t = 0; t < nT; ++t) {
                const auto& f = sh.tf[t];
                const Vec3& a = sh.tp[static_cast<std::size_t>(f[0])];
                const Vec3& b = sh.tp[static_cast<std::size_t>(f[1])];
                const Vec3& c = sh.tp[static_cast<std::size_t>(f[2])];
                const Vec3 ctr = (1.0 / 3.0) * (a + b + c);  // triFace::centre
                minLevelField[t] = rs.regions[static_cast<std::size_t>(sh.treg[t])].minLevel;
                shellLevel[t] = shellLevelAt(ctr, minLevelField[t]);
            }
            std::vector<label> minPointLevel(sh.tp.size(), std::numeric_limits<label>::max());
            for (std::size_t t = 0; t < nT; ++t)
                for (label q : sh.tf[t])
                    minPointLevel[static_cast<std::size_t>(q)] =
                        std::min(minPointLevel[static_cast<std::size_t>(q)], shellLevel[t]);
            std::vector<label> pointLevel(sh.tp.size());
            for (std::size_t q = 0; q < sh.tp.size(); ++q) pointLevel[q] = shellLevelAt(sh.tp[q], minPointLevel[q]);
            label nUncached = 0;
            for (std::size_t t = 0; t < nT; ++t) {
                const auto& f = sh.tf[t];
                if (pointLevel[static_cast<std::size_t>(f[0])] != shellLevel[t] ||
                    pointLevel[static_cast<std::size_t>(f[1])] != shellLevel[t] ||
                    pointLevel[static_cast<std::size_t>(f[2])] != shellLevel[t]) {
                    shellLevel[t] = -1;
                    ++nUncached;
                }
            }
            std::cout << "For geometry " << sh.ioName << " detected " << nUncached << " uncached triangles out of "
                      << nT << "\n";
            sh.levelField.resize(nT);
            for (std::size_t t = 0; t < nT; ++t)
                sh.levelField[t] =
                    std::min(minLevelField[t], shellLevel[t]) < 0 ? -1 : std::max(minLevelField[t], shellLevel[t]);
        }
        if (!of13) std::cout << "Checked shell refinement in = " << timer.increment() << " s\n\n";
        // Limit shells: refinement stops at their level (-1: cells removed).
        std::vector<Shell> limitShells;
        if (refineDict.isDict("limitRegions") && !refineDict.subDict("limitRegions").empty()) {
            std::cout << "Reading limit shells.\n";
            limitShells = readShells(refineDict.subDict("limitRegions"), "limitRegions", true);
            for (const Shell& sh : limitShells)
                if (sh.gap[0] > 0 || sh.dirMin <= sh.dirMax)
                    io::refuse(kTool, "limitRegions with gapLevel or levelIncrement");
            std::cout << "Read limit shells in = " << timer.increment() << " s\n\n";
        }
        // shellSurfaces::findLevel: the limit shell (-1: none) holding p at
        // or below `level` (the first one in order).
        auto limitShellAt = [&](const Vec3& p, label level) {
            label shell = -1, minLevel = level;
            for (std::size_t si = 0; si < limitShells.size() && shell == -1; ++si) {
                const Shell& sh = limitShells[si];
                const Shape& shp = shapes[static_cast<std::size_t>(sh.geom)];
                if (!sh.distance) {
                    if (sh.levels[0] <= minLevel && shp.inside(p) == sh.inside) shell = static_cast<label>(si);
                    continue;
                }
                for (std::size_t j = sh.levels.size(); j-- > 0;) {
                    if (sh.levels[j] > minLevel) continue;
                    const LineHit h = nearestOnShape(shp, p, sh.dists[j] * sh.dists[j]);
                    if (h.hit) shell = static_cast<label>(si);
                    break;
                }
            }
            return shell;
        };

        // refinementFeatures: edgeMesh files from constant/triSurface (an
        // extendedFeatureEdgeMesh of the same name is refused), points with
        // more than two edges numbered first.
        struct Feature {
            std::string file;
            std::vector<Vec3> pts;
            std::vector<std::array<label, 2> > edges;
            std::vector<std::vector<label> > pointEdges;
            std::vector<double> distances;
            std::vector<label> levels;
            label nFeaturePts = 0;           // points with more than two edges (numbered first)
            std::vector<label> regionEdges;  // extendedEdgeMesh::regionEdges (all edges for an edgeMesh)
        };
        std::vector<Feature> features;
        // refinementFeatures::buildTrees (built on first use by feature snapping).
        std::vector<octree::Tree> featureEdgeTrees, featurePointTrees, featureRegionEdgeTrees;
        auto buildFeatureTrees = [&]() {
            if (featureEdgeTrees.size() == features.size()) return;
            featureEdgeTrees.assign(features.size(), {});
            featurePointTrees.assign(features.size(), {});
            featureRegionEdgeTrees.assign(features.size(), {});
            for (std::size_t fi = 0; fi < features.size(); ++fi) {
                const Feature& F = features[fi];
                const octree::Box bb = treeDomain(F.pts);
                featureEdgeTrees[fi].build(bb, static_cast<label>(F.edges.size()), [&](label e, const octree::Box& b) {
                    const auto& ed = F.edges[static_cast<std::size_t>(e)];
                    return b.intersectsSegment(F.pts[static_cast<std::size_t>(ed[0])],
                                               F.pts[static_cast<std::size_t>(ed[1])]);
                });
                featurePointTrees[fi].build(bb, F.nFeaturePts, [&](label q, const octree::Box& b) {
                    return b.contains(F.pts[static_cast<std::size_t>(q)]);
                });
                // refinementFeatures::regionEdgeTrees: shapes are the region
                // edges in list order.
                featureRegionEdgeTrees[fi].build(
                    bb, static_cast<label>(F.regionEdges.size()), [&](label k, const octree::Box& b) {
                        const auto& ed = F.edges[static_cast<std::size_t>(F.regionEdges[static_cast<std::size_t>(k)])];
                        return b.intersectsSegment(F.pts[static_cast<std::size_t>(ed[0])],
                                                   F.pts[static_cast<std::size_t>(ed[1])]);
                    });
            }
        };
        std::cout << (of13 ? "Reading features...\n" : "Reading features.\n");
        if (refineDict.found("features")) {
            const io::TokenList& t = refineDict.lookupStream("features");
            std::vector<std::string> groups;
            {
                int depth = 0;
                std::string cur;
                for (const auto& tok : t) {
                    if (tok.isPunct('{')) {
                        if (depth++ == 0) {
                            cur.clear();
                            continue;
                        }
                    } else if (tok.isPunct('}')) {
                        if (--depth == 0) {
                            groups.push_back(cur);
                            continue;
                        }
                    }
                    if (depth > 0)
                        cur += tok.toString() + " ";
                    else if (!tok.isPunct())
                        io::refuse(kTool, "a features entry that is not a dictionary");
                }
            }
            for (const std::string& gtext : groups) {
                const io::Dictionary fd = io::parseDictionary(gtext, "features");
                Feature ft;
                ft.file = fd.get<std::string>("file");
                const fs::path constDir = fs::path(caseDir) / "constant";
                const fs::path extPath = constDir / "extendedFeatureEdgeMesh" / ft.file;
                if (fs::exists(extPath.string() + ".gz")) io::refuse(kTool, "compressed extendedFeatureEdgeMesh files");
                if (fs::exists(extPath)) {
                    // extendedEdgeMesh IO: points, edges, the point and edge
                    // class starts, normals, normalVolumeTypes,
                    // normalDirections, edgeNormals, featurePointNormals,
                    // featurePointEdges, regionEdges. Feature points (convex,
                    // concave, mixed) come first.
                    const std::string raw = io::readFileContents(extPath.string());
                    const std::size_t h = raw.find("FoamFile");
                    std::size_t pos = 0;
                    if (h != std::string::npos) {
                        const std::size_t close = raw.find('}', h);
                        if (close == std::string::npos) fatal("cannot read " + extPath.string());
                        if (raw.substr(h, close - h).find("binary") != std::string::npos)
                            io::refuse(kTool, "binary extendedFeatureEdgeMesh files");
                        pos = close + 1;
                    }
                    const io::TokenList tk = io::tokenize(std::string_view(raw).substr(pos), extPath.string());
                    std::size_t i = 0;
                    auto expect = [&](char c) {
                        if (i >= tk.size() || !tk[i].isPunct(c)) fatal("cannot read " + extPath.string());
                        ++i;
                    };
                    auto num = [&]() {
                        if (i >= tk.size() || !tk[i].isNumber()) fatal("cannot read " + extPath.string());
                        return tk[i++].number();
                    };
                    auto skipList = [&]() {  // N ( ... ) or N { v }, nested
                        num();
                        if (i >= tk.size() || !(tk[i].isPunct('(') || tk[i].isPunct('{')))
                            fatal("cannot read " + extPath.string());
                        int depth = 0;
                        do {
                            if (tk[i].isPunct('(') || tk[i].isPunct('{'))
                                ++depth;
                            else if (tk[i].isPunct(')') || tk[i].isPunct('}'))
                                --depth;
                            ++i;
                        } while (depth > 0 && i < tk.size());
                    };
                    const label np = static_cast<label>(num());
                    expect('(');
                    for (label k = 0; k < np; ++k) {
                        expect('(');
                        const double x = num(), y = num(), z = num();
                        expect(')');
                        ft.pts.push_back(Vec3{x, y, z});
                    }
                    expect(')');
                    const label ne = static_cast<label>(num());
                    expect('(');
                    for (label k = 0; k < ne; ++k) {
                        expect('(');
                        const label ea = static_cast<label>(num()), eb = static_cast<label>(num());
                        expect(')');
                        ft.edges.push_back({ea, eb});
                    }
                    expect(')');
                    label starts[7];
                    for (label& v : starts) v = static_cast<label>(num());
                    for (int k = 0; k < 6; ++k) skipList();
                    const label nr = static_cast<label>(num());
                    if (i < tk.size() && tk[i].isPunct('{')) {
                        io::refuse(kTool, "uniform regionEdges lists");
                    }
                    expect('(');
                    for (label k = 0; k < nr; ++k) ft.regionEdges.push_back(static_cast<label>(num()));
                    expect(')');
                    ft.nFeaturePts = starts[2];
                    std::cout << "Read extendedFeatureEdgeMesh " << ft.file << "\n    points      : " << ft.pts.size()
                              << "\n    edges       : " << ft.edges.size() << "\n    boundingBox : ";
                    Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                    for (const Vec3& q : ft.pts) {
                        lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                        hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                    }
                    std::cout << "(" << out.num(lo.x) << " " << out.num(lo.y) << " " << out.num(lo.z) << ") ("
                              << out.num(hi.x) << " " << out.num(hi.y) << " " << out.num(hi.z) << ")\n";
                    auto row = [](const char* what, label n) {
                        std::cout << "        " << what << std::setw(8) << n << "\n";
                    };
                    std::cout << "    point classification :\n";
                    row("convex feature points          : ", starts[0]);
                    row("concave feature points         : ", starts[1] - starts[0]);
                    row("mixed feature points           : ", starts[2] - starts[1]);
                    row("other (non-feature) points     : ", static_cast<label>(ft.pts.size()) - starts[2]);
                    std::cout << "    edge classification :\n";
                    row("external (convex angle) edges  : ", starts[3]);
                    row("internal (concave angle) edges : ", starts[4] - starts[3]);
                    row("flat region edges              : ", starts[5] - starts[4]);
                    row("open edges                     : ", starts[6] - starts[5]);
                    row("multiply connected edges       : ", static_cast<label>(ft.edges.size()) - starts[6]);
                    std::cout << "\n";
                    ft.pointEdges.assign(ft.pts.size(), {});
                    for (std::size_t e = 0; e < ft.edges.size(); ++e)
                        for (label v : ft.edges[e])
                            ft.pointEdges[static_cast<std::size_t>(v)].push_back(static_cast<label>(e));
                } else {
                    const fs::path fpath = constDir / geometryDir / ft.file;
                    if (!fs::exists(fpath)) fatal("Could not open " + fpath.string());
                    {
                        // edgeMeshFormat: the points list, then the edges list;
                        // ASCII or binary (raw doubles, 32-bit labels).
                        const std::string raw = io::readFileContents(fpath.string());
                        std::size_t pos = 0;
                        bool binary = false;
                        {
                            const std::size_t h = raw.find("FoamFile");
                            if (h != std::string::npos) {
                                const std::size_t open = raw.find('{', h), close = raw.find('}', h);
                                if (open == std::string::npos || close == std::string::npos)
                                    fatal("cannot read " + fpath.string());
                                const std::string head = raw.substr(open, close - open);
                                binary = head.find("binary") != std::string::npos;
                                if (head.find("label=64") != std::string::npos)
                                    io::refuse(kTool, "64-bit label feature edge files");
                                pos = close + 1;
                            }
                        }
                        auto skipWs = [&]() {
                            for (;;) {
                                while (pos < raw.size() && std::isspace(static_cast<unsigned char>(raw[pos]))) ++pos;
                                if (raw.compare(pos, 2, "//") == 0) {
                                    while (pos < raw.size() && raw[pos] != '\n') ++pos;
                                } else if (raw.compare(pos, 2, "/*") == 0) {
                                    const std::size_t e = raw.find("*/", pos + 2);
                                    pos = e == std::string::npos ? raw.size() : e + 2;
                                } else {
                                    return;
                                }
                            }
                        };
                        auto readCount = [&]() {
                            skipWs();
                            std::size_t q = pos;
                            while (q < raw.size() && std::isdigit(static_cast<unsigned char>(raw[q]))) ++q;
                            if (q == pos) fatal("cannot read " + fpath.string());
                            const label n = static_cast<label>(std::stol(raw.substr(pos, q - pos)));
                            pos = q;
                            return n;
                        };
                        auto expectCh = [&](char c) {
                            skipWs();
                            if (pos >= raw.size() || raw[pos] != c) fatal("cannot read " + fpath.string());
                            ++pos;
                        };
                        if (binary) {
                            const label np = readCount();
                            expectCh('(');
                            for (label k = 0; k < np; ++k) {
                                double xyz[3];
                                if (pos + sizeof(xyz) > raw.size()) fatal("cannot read " + fpath.string());
                                std::memcpy(xyz, raw.data() + pos, sizeof(xyz));
                                pos += sizeof(xyz);
                                ft.pts.push_back(Vec3{xyz[0], xyz[1], xyz[2]});
                            }
                            expectCh(')');
                            const label ne = readCount();
                            expectCh('(');
                            for (label k = 0; k < ne; ++k) {
                                std::int32_t ab[2];
                                if (pos + sizeof(ab) > raw.size()) fatal("cannot read " + fpath.string());
                                std::memcpy(ab, raw.data() + pos, sizeof(ab));
                                pos += sizeof(ab);
                                ft.edges.push_back({static_cast<label>(ab[0]), static_cast<label>(ab[1])});
                            }
                            expectCh(')');
                        } else {
                            const io::TokenList tk = io::tokenize(std::string_view(raw).substr(pos), fpath.string());
                            std::size_t i = 0;
                            auto expect = [&](char c) {
                                if (i >= tk.size() || !tk[i].isPunct(c)) fatal("cannot read " + fpath.string());
                                ++i;
                            };
                            auto num = [&]() {
                                if (i >= tk.size() || !tk[i].isNumber()) fatal("cannot read " + fpath.string());
                                return tk[i++].number();
                            };
                            // A list may come without its size: "( ... )".
                            auto count = [&]() -> label {
                                if (i < tk.size() && tk[i].isPunct('(')) return -1;
                                return static_cast<label>(num());
                            };
                            auto more = [&](label k, label n) {
                                return n >= 0 ? k < n : !(i < tk.size() && tk[i].isPunct(')'));
                            };
                            const label np = count();
                            expect('(');
                            for (label k = 0; more(k, np); ++k) {
                                expect('(');
                                const double x = num(), y = num(), z = num();
                                expect(')');
                                ft.pts.push_back(Vec3{x, y, z});
                            }
                            expect(')');
                            const label ne = count();
                            expect('(');
                            for (label k = 0; more(k, ne); ++k) {
                                expect('(');
                                const label ea = static_cast<label>(num()), eb = static_cast<label>(num());
                                expect(')');
                                ft.edges.push_back({ea, eb});
                            }
                            expect(')');
                        }
                    }
                    std::cout << "Read edgeMesh " << ft.file << "\n    points      : " << ft.pts.size()
                              << "\n    edges       : " << ft.edges.size() << "\n    boundingBox : ";
                    {
                        Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                        for (const Vec3& q : ft.pts) {
                            lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                            hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                        }
                        if (ft.pts.empty()) {
                            lo = Vec3{1e300, 1e300, 1e300};
                            hi = Vec3{-1e300, -1e300, -1e300};
                        }
                        std::cout << "(" << out.num(lo.x) << " " << out.num(lo.y) << " " << out.num(lo.z) << ") ("
                                  << out.num(hi.x) << " " << out.num(hi.y) << " " << out.num(hi.z) << ")\n\n";
                    }
                    {
                        std::vector<std::vector<label> > pe(ft.pts.size());
                        for (std::size_t e = 0; e < ft.edges.size(); ++e)
                            for (label v : ft.edges[e])
                                pe[static_cast<std::size_t>(v)].push_back(static_cast<label>(e));
                        std::vector<label> oldToNew(ft.pts.size(), -1);
                        std::vector<Vec3> np;
                        for (std::size_t q = 0; q < pe.size(); ++q)
                            if (pe[q].size() > 2) {
                                oldToNew[q] = static_cast<label>(np.size());
                                np.push_back(ft.pts[q]);
                            }
                        ft.nFeaturePts = static_cast<label>(np.size());
                        for (std::size_t q = 0; q < pe.size(); ++q)
                            if (oldToNew[q] == -1) {
                                oldToNew[q] = static_cast<label>(np.size());
                                np.push_back(ft.pts[q]);
                            }
                        ft.pts = std::move(np);
                        for (auto& e : ft.edges)
                            for (label& v : e) v = oldToNew[static_cast<std::size_t>(v)];
                        ft.pointEdges.assign(ft.pts.size(), {});
                        for (std::size_t e = 0; e < ft.edges.size(); ++e)
                            for (label v : ft.edges[e])
                                ft.pointEdges[static_cast<std::size_t>(v)].push_back(static_cast<label>(e));
                    }
                    // Every edge of an edgeMesh is a region edge.
                    ft.regionEdges.resize(ft.edges.size());
                    std::iota(ft.regionEdges.begin(), ft.regionEdges.end(), 0);
                }
                if (fd.found("levels")) {
                    const io::TokenList& lt = fd.lookupStream("levels");
                    std::vector<double> nums;
                    for (const auto& tok : lt)
                        if (tok.isNumber()) nums.push_back(tok.number());
                    if (nums.empty() || nums.size() % 2) fatal("features: cannot read levels");
                    for (std::size_t k = 0; k < nums.size(); k += 2) {
                        ft.distances.push_back(nums[k]);
                        ft.levels.push_back(static_cast<label>(nums[k + 1]));
                    }
                } else {
                    ft.levels.push_back(fd.getOrDefault<label>("level", 0));
                    ft.distances.push_back(0.0);
                }
                std::cout << "Refinement level according to distance to \"" << ft.file << "\" (" << ft.pts.size()
                          << " points, " << ft.edges.size() << " edges).\n";
                for (std::size_t k = 0; k < ft.levels.size(); ++k)
                    std::cout << "    level " << ft.levels[k] << " for all cells within " << out.num(ft.distances[k])
                              << " metre.\n";
                features.push_back(std::move(ft));
            }
        }
        std::cout << "Read features in = " << timer.increment() << " s\n\n";

        // Refinement parameters.
        refineDict.get<label>("maxGlobalCells");
        refineDict.get<label>("maxLocalCells");  // serial: balanceAndRefine == refineAndBalance
        const label minRefineCells = refineDict.get<label>("minRefinementCells");
        const label nBufferLayers = refineDict.get<label>("nCellsBetweenLevels");
        const label maxGlobalCells = refineDict.get<label>("maxGlobalCells");
        refineDict.get<bool>("allowFreeStandingZoneFaces");
        const double planarAngle = refineDict.found("planarAngle") ? refineDict.get<double>("planarAngle")
                                                                   : refineDict.get<double>("resolveFeatureAngle");
        if (!refineDict.getOrDefault<bool>("useTopologicalSnapDetection", true))
            io::refuse(kTool, "useTopologicalSnapDetection false");
        const bool handleSnapProblems = refineDict.getOrDefault<bool>("handleSnapProblems", true);
        // OpenFOAM 13 has no interface (transition) refinement.
        const bool interfaceRefine = !of13 && refineDict.getOrDefault<bool>("interfaceRefine", true);
        if (minRefineCells == -1) io::refuse(kTool, "minRefinementCells -1");
        if (nBufferLayers < 1) fatal("Illegal maxFaceDiff " + std::to_string(nBufferLayers) + "\nValue should be >= 1");
        // locationsOutsideMesh (List<point>): a leak (one in a kept region)
        // is fatal in OpenFOAM after it writes the leak path; refused here.
        std::vector<Vec3> outsideLocations;
        const bool useLeakClosure = refineDict.getOrDefault<bool>("useLeakClosure", false);
        if (refineDict.found("locationsOutsideMesh")) {
            std::vector<double> nums;
            for (const auto& t : refineDict.lookupStream("locationsOutsideMesh"))
                if (t.isNumber()) nums.push_back(t.number());
            const io::TokenList& t = refineDict.lookupStream("locationsOutsideMesh");
            if (!t.empty() && t.front().isLabel()) nums.erase(nums.begin());  // list size
            if (nums.size() % 3 != 0) fatal("Cannot read locationsOutsideMesh in " + refineDict.path());
            for (std::size_t k = 0; k < nums.size(); k += 3)
                outsideLocations.push_back(Vec3{nums[k], nums[k + 1], nums[k + 2]});
        }
        const io::Dictionary* fzControls = refineDict.findDict("faceZoneControls");

        // v2412 meshRefinement::MeshType: castellatedBufferLayer(2) adds a
        // buffer layer on the faceZone (and addBufferLayers) patches before
        // snapping.
        bool bufferMesh = false, bufferMesh2 = false;
        if (!of13 && io::esiVersion() >= 2412 && dict.found("type")) {
            const std::string meshType = dict.get<std::string>("type");
            bufferMesh = meshType == "castellatedBufferLayer" || meshType == "castellatedBufferLayer2";
            bufferMesh2 = meshType == "castellatedBufferLayer2";
            if (!bufferMesh && meshType != "castellated") fatal("Unknown meshType " + meshType);
        }
        const bool wantRefine = dict.get<bool>("castellatedMesh");
        if (hasLevels && (!of13 || wantRefine))
            io::refuse(kTool, "meshes that are already refined (cellLevel/pointLevel)");
        const bool wantSnap = dict.get<bool>("snap");
        const bool wantLayers = dict.get<bool>("addLayers");
        // Snapping (implicit feature snapping only, checked in doSnap) and
        // layers (on patches away from the cyclics, checked in doLayers)
        // across rotational cyclics are ported.
        // mergePatchFaces false: FaceMergeType NONE (castellation merges only
        // sets of 4 faces, without undo; nothing merged after snapping).
        const bool mergePatchFacesOn = dict.getOrDefault<bool>("mergePatchFaces", true);
        if (mergePatchFacesOn && dict.getOrDefault<bool>("mergeAcrossPatches", false))
            io::refuse(kTool, "mergeAcrossPatches");
        const quality::Controls qc = quality::readControls(motionDict, of13);
        if (motionDict.getOrDefault<double>("minVolCollapseRatio", -1) > 0)
            io::refuse(kTool, "minVolCollapseRatio (collapse checks on problem cells)");
        if (nonManifoldPoints(st.mesh, quality::cellFaces(st.mesh)) > 0)
            io::refuse(kTool, "meshes with non-manifold boundary points");
        if (duplicateFacePairs(st.mesh) > 0) io::refuse(kTool, "meshes with baffles");

        zonesToLists(st, of13);
        // (Faces in several faceZones: only through the layer stage.)
        if (!st.faceZoneExtra.empty() && (wantRefine || wantSnap))
            io::refuse(kTool, "castellation or snapping on meshes with faces in more than one faceZone");
        PolyMesh& mesh = st.mesh;
        // Cells that are not hexahedra (refineMesh's split cells in DTCHull,
        // a refined mesh's split hexes) are fine as long as refinement never
        // reaches them.
        auto hexPtr = std::make_unique<HexRefinement>(mesh, true);
        hexPtr->setRefuseProtected(true);
        // hexRef8: cellLevel and pointLevel read when present (else zero),
        // level0Edge read when present. Nothing is refined then, so the
        // levels stay fixed (no refinement engine).
        std::vector<label> readCellLevel, readPointLevel;
        if (hasLevels) {
            readCellLevel.assign(static_cast<std::size_t>(mesh.nCells), 0);
            readPointLevel.assign(static_cast<std::size_t>(mesh.nPoints()), 0);
            if (fs::exists(meshDir / "cellLevel")) readCellLevel = io::readSetLabels((meshDir / "cellLevel").string());
            if (fs::exists(meshDir / "pointLevel"))
                readPointLevel = io::readSetLabels((meshDir / "pointLevel").string());
            if (readCellLevel.size() != static_cast<std::size_t>(mesh.nCells) ||
                readPointLevel.size() != static_cast<std::size_t>(mesh.nPoints()))
                fatal("cellLevel/pointLevel sizes do not match the mesh");
            if (fs::exists(meshDir / "level0Edge"))
                hexPtr->setLevel0Edge(io::readDictionary((meshDir / "level0Edge").string()).get<double>("value"));
        }

        // ------------------------------------------------------------ surface intersections
        // Per face the surface its cell-cell ray hits (-1: none).
        std::vector<label> surfaceIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
        std::vector<std::string> meshedPatches;  // surface and faceZone patches
        // Cell and point levels once the engine is gone (baffles).
        bool engineOn = true;
        std::vector<label> fixedCellLevel, fixedPointLevel;
        if (hasLevels) {
            engineOn = false;
            fixedCellLevel = readCellLevel;
            fixedPointLevel = readPointLevel;
        }
        auto curCellLevel = [&]() -> const std::vector<label>& {
            return engineOn ? hexPtr->cellLevel() : fixedCellLevel;
        };
        auto curPointLevel = [&]() -> const std::vector<label>& {
            return engineOn ? hexPtr->pointLevel() : fixedPointLevel;
        };
        auto isMeshedPatch = [&](label patch) {
            return std::find(meshedPatches.begin(), meshedPatches.end(),
                             mesh.patches[static_cast<std::size_t>(patch)].name) != meshedPatches.end();
        };
        // Coupled (cyclic) patches: per patch its neighbour patch (-1 when not
        // coupled).
        auto coupledNeighbour = [&](std::size_t pi) -> label {
            const Patch& pt = mesh.patches[pi];
            if (pt.type != "cyclic" && pt.type != "cyclicSlip") return -1;
            for (std::size_t j = 0; j < mesh.patches.size(); ++j)
                if (mesh.patches[j].name == pt.coupling.neighbourPatch) return static_cast<label>(j);
            fatal("cyclic patch " + pt.name + ": no neighbourPatch " + pt.coupling.neighbourPatch);
            return -1;
        };
        // syncTools::getMasterFaces: the faces of the second (non-owner) half
        // of a cyclic pair are not masters. Global face and point counts
        // (globalMeshData::nTotalFaces/nTotalPoints) count coupled faces and
        // coupled points once.
        auto isSlaveCyclicPatch = [&](std::size_t pi) {
            const label ni = coupledNeighbour(pi);
            return ni >= 0 && static_cast<label>(pi) > ni;
        };
        auto nMasterFaces = [&]() {
            label n = mesh.nFaces();
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                if (isSlaveCyclicPatch(pi)) n -= mesh.patches[pi].size;
            return n;
        };
        auto isMasterFace = [&](label f) {
            if (f < mesh.nInternalFaces()) return true;
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                if (f >= pt.start && f < pt.start + pt.size) return !isSlaveCyclicPatch(pi);
            }
            return true;
        };
        auto nTotalPoints = [&]() {
            std::vector<label> parent;
            auto find = [&](label x) {
                while (parent[static_cast<std::size_t>(x)] != x) x = parent[static_cast<std::size_t>(x)];
                return x;
            };
            label merged = 0;
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const label ni = coupledNeighbour(pi);
                if (ni < 0 || static_cast<label>(pi) > ni) continue;
                if (parent.empty()) {
                    parent.resize(static_cast<std::size_t>(mesh.nPoints()));
                    std::iota(parent.begin(), parent.end(), 0);
                }
                const Patch& pa = mesh.patches[pi];
                const Patch& pb = mesh.patches[static_cast<std::size_t>(ni)];
                for (label i = 0; i < pa.size && i < pb.size; ++i) {
                    const label* va = mesh.face(pa.start + i);
                    const label* vb = mesh.face(pb.start + i);
                    const label n = mesh.faceSize(pa.start + i);
                    if (mesh.faceSize(pb.start + i) != n) continue;
                    for (label k = 0; k < n; ++k) {
                        const label x = find(va[k]), y = find(vb[(n - k) % n]);
                        if (x != y) {
                            parent[static_cast<std::size_t>(std::max(x, y))] = std::min(x, y);
                            ++merged;
                        }
                    }
                }
            }
            return mesh.nPoints() - merged;
        };
        // cyclicPolyPatch::calcTransforms (rotational) for patch pi as half0
        // and transformPosition: forwardT & (x - rotationCentre) + centre.
        struct CycTransform {
            double T[9];
            Vec3 centre;
        };
        auto cyclicTransform = [&](const MeshGeometry& g, std::size_t pi) -> CycTransform {
            const Patch& p0 = mesh.patches[pi];
            const Patch& p1 = mesh.patches[static_cast<std::size_t>(coupledNeighbour(pi))];
            const PatchCoupling& c = p0.coupling;
            if (c.transform != "rotational") io::refuse(kTool, "cyclic patches with transform " + c.transform);
            const Vec3 axis0 = c.rotationAxis;
            const double ma = magV(axis0);
            const Vec3 axis = Vec3{axis0.x / ma, axis0.y / ma, axis0.z / ma};
            const Vec3 ctr = c.rotationCentre;
            auto maxRadius = [&](const Patch& pp) {
                Vec3 best{};
                double bestR = -1;
                for (label i = 0; i < pp.size; ++i) {
                    const Vec3 n = crossV(g.faceCentres[static_cast<std::size_t>(pp.start + i)] - ctr, axis);
                    const double r = dotV(n, n);
                    if (r > bestR) {
                        bestR = r;
                        best = n;
                    }
                }
                return best;
            };
            auto normalise = [](Vec3 v) {
                const double m = magV(v);
                return m < 1e-150 ? Vec3{0, 0, 0} : Vec3{v.x / m, v.y / m, v.z / m};
            };
            const Vec3 n0 = normalise(maxRadius(p0));
            const Vec3 m1 = maxRadius(p1);
            const Vec3 n1 = normalise(Vec3{-m1.x, -m1.y, -m1.z});
            const Vec3 mn1{-n1.x, -n1.y, -n1.z};
            const Vec3 e0[3] = {axis, crossV(n0, axis), n0};
            const Vec3 e1[3] = {axis, crossV(mn1, axis), mn1};
            auto comp = [](const Vec3& v, int k) { return k == 0 ? v.x : (k == 1 ? v.y : v.z); };
            // revT = E1.T() & E0: revT[i][j] = sum_k E1[k][i] * E0[k][j];
            // forwardT = revT.T().
            CycTransform t{};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    t.T[3 * j + i] = comp(e1[0], i) * comp(e0[0], j) + comp(e1[1], i) * comp(e0[1], j) +
                                     comp(e1[2], i) * comp(e0[2], j);
            t.centre = ctr;
            return t;
        };
        // The coupling of the rotational cyclic pairs of the current mesh,
        // with the per-patch data PointEdgeWave's cyclic handling uses.
        auto makeWaveCoupling = [&]() {
            PointCoupling pc;
            if (cyclicPairs(mesh).empty()) {
                pc.partner.assign(static_cast<std::size_t>(mesh.nPoints()), -1);
                pc.slave.assign(static_cast<std::size_t>(mesh.nPoints()), 0);
                return pc;
            }
            const MeshGeometry g = computeGeometry(mesh);
            auto fwd = [&](std::size_t pi) {
                const CycTransform t = cyclicTransform(g, pi);
                std::array<double, 9> a{};
                std::copy(t.T, t.T + 9, a.begin());
                return a;
            };
            pc = buildPointCoupling(mesh, fwd, kTool);
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                if ((pt.type != "cyclic" && pt.type != "cyclicSlip") || pt.size == 0) continue;
                PointCoupling::WavePatch wp;
                wp.T = fwd(pi);
                std::unordered_set<label> seen;
                for (label f = pt.start; f < pt.start + pt.size; ++f)
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        if (seen.insert(mesh.face(f)[k]).second) wp.points.push_back(mesh.face(f)[k]);
                pc.wave.push_back(std::move(wp));
            }
            return pc;
        };
        auto transformPosition = [](const CycTransform& t, const Vec3& x) {
            const Vec3 d{x.x - t.centre.x, x.y - t.centre.y, x.z - t.centre.z};
            return Vec3{t.T[0] * d.x + t.T[1] * d.y + t.T[2] * d.z + t.centre.x,
                        t.T[3] * d.x + t.T[4] * d.y + t.T[5] * d.z + t.centre.y,
                        t.T[6] * d.x + t.T[7] * d.y + t.T[8] * d.z + t.centre.z};
        };
        // The reader keeps cyclicSlip patches as cyclic; their point
        // patches slip (cyclicSlipPointPatchField), plain cyclic ones
        // don't evaluate.
        auto cyclicSlipFlags = [&]() {
            std::vector<char> f(mesh.patches.size(), 0);
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                f[pi] = mesh.patches[pi].type == "cyclicSlip" ||
                        (pi < st.extras.patches.size() && st.extras.patches[pi].name == mesh.patches[pi].name &&
                         st.extras.patches[pi].type == "cyclicSlip");
            return f;
        };
        // polyMeshGeometry's view of the coupled faces: the cell across,
        // moved by the face's own patch transform.
        auto coupledFaces = [&](const MeshGeometry& g) {
            quality::CoupledFaces cf;
            const std::vector<std::pair<label, label> > cycPairs = cyclicPairs(mesh);
            if (cycPairs.empty()) return cf;
            const std::size_t nF = static_cast<std::size_t>(mesh.nFaces());
            cf.coupled.assign(nF, 0);
            cf.neiCc.assign(nF, Vec3{0, 0, 0});
            cf.neiVol.assign(nF, 0.0);
            for (const auto& [a, b] : cycPairs)
                for (const label side : {a, b}) {
                    const label other = side == a ? b : a;
                    const Patch& ps = mesh.patches[static_cast<std::size_t>(side)];
                    const Patch& po = mesh.patches[static_cast<std::size_t>(other)];
                    const CycTransform t = cyclicTransform(g, static_cast<std::size_t>(side));
                    for (label i = 0; i < ps.size; ++i) {
                        const std::size_t f = static_cast<std::size_t>(ps.start + i);
                        const label oc = mesh.owner[static_cast<std::size_t>(po.start + i)];
                        cf.coupled[f] = 1;
                        cf.neiCc[f] = transformPosition(t, g.cellCentres[static_cast<std::size_t>(oc)]);
                        cf.neiVol[f] = g.cellVolumes[static_cast<std::size_t>(oc)];
                    }
                }
            return cf;
        };
        // syncTools::syncFaceList(orEqOp) over the coupled faces.
        auto syncFaceFlags = [&](std::vector<char>& flags) { syncCoupledFaceFlags(mesh, flags); };
        auto plusEq = [](auto& x, const auto& y) { x += y; };
        auto maxMagEq = [](Vec3& x, const Vec3& y) {
            // motionSmootherAlgo::maxMagEqOp, per component.
            auto one = [](double& a, double b) {
                const double ma = std::abs(a), mb = std::abs(b);
                if (ma < mb)
                    a = b;
                else if (ma == mb && b > a)
                    a = b;
            };
            one(x.x, y.x);
            one(x.y, y.y);
            one(x.z, y.z);
        };
        auto minMagSqrEq = [](Vec3& x, const Vec3& y) {
            if (dotV(y, y) < dotV(x, x)) x = y;
        };

        // meshRefinement::calcNeighbourData: per boundary face the level and
        // centre of the cell across (meshed patches: extrapolated; coupled
        // patches: the partner face's cell, transformed).
        auto calcNeighbourData = [&](const MeshGeometry& g, std::vector<label>& neiLevel, std::vector<Vec3>& neiCc) {
            const label nInt = mesh.nInternalFaces();
            neiLevel.assign(static_cast<std::size_t>(mesh.nFaces() - nInt), 0);
            neiCc.assign(static_cast<std::size_t>(mesh.nFaces() - nInt), Vec3{});
            const auto& cl = curCellLevel();
            const auto& pl = curPointLevel();
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                const bool meshed = isMeshedPatch(static_cast<label>(pi));
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i;
                    const std::size_t b = static_cast<std::size_t>(f - nInt);
                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                    const Vec3& fc = g.faceCentres[static_cast<std::size_t>(f)];
                    if (meshed) {
                        const Vec3& sa = g.faceAreas[static_cast<std::size_t>(f)];
                        const double ms = std::sqrt(sa.x * sa.x + sa.y * sa.y + sa.z * sa.z);
                        const Vec3 fn = ms > fk::vSmall() ? Vec3{sa.x / ms, sa.y / ms, sa.z / ms} : Vec3{};
                        const label ownLevel = cl[static_cast<std::size_t>(own)];
                        // hexRef8::faceLevel (faces of at most 4 points: the
                        // highest point level).
                        label faceLevel = -1;
                        const label n = mesh.faceSize(f);
                        const label* v = mesh.face(f);
                        if (n <= 4) {
                            for (label k = 0; k < n; ++k)
                                faceLevel = std::max(faceLevel, pl[static_cast<std::size_t>(v[k])]);
                        } else {
                            auto anchors = [&](label lv) {
                                label c = 0;
                                for (label k = 0; k < n; ++k)
                                    if (pl[static_cast<std::size_t>(v[k])] <= lv) ++c;
                                return c;
                            };
                            faceLevel = anchors(ownLevel) == 4       ? ownLevel
                                        : anchors(ownLevel + 1) == 4 ? ownLevel + 1
                                                                     : -1;
                        }
                        if (faceLevel < 0) faceLevel = ownLevel;
                        const Vec3& cc = g.cellCentres[static_cast<std::size_t>(own)];
                        double d = (fc.x - cc.x) * fn.x + (fc.y - cc.y) * fn.y + (fc.z - cc.z) * fn.z;
                        if (faceLevel > ownLevel) d *= 0.5;
                        neiLevel[b] = faceLevel;
                        neiCc[b] = Vec3{fc.x + d * fn.x, fc.y + d * fn.y, fc.z + d * fn.z};
                    } else {
                        neiLevel[b] = cl[static_cast<std::size_t>(own)];
                        neiCc[b] = fc;
                    }
                }
            }
            // syncTools::swapBoundaryFacePositions / swapBoundaryFaceList.
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const label ni = coupledNeighbour(pi);
                if (ni < 0) continue;
                const Patch& pt = mesh.patches[pi];
                const Patch& nb = mesh.patches[static_cast<std::size_t>(ni)];
                const CycTransform t = cyclicTransform(g, pi);
                for (label i = 0; i < pt.size; ++i) {
                    const std::size_t b = static_cast<std::size_t>(pt.start + i - nInt);
                    const label nOwn = mesh.owner[static_cast<std::size_t>(nb.start + i)];
                    neiLevel[b] = cl[static_cast<std::size_t>(nOwn)];
                    neiCc[b] = transformPosition(t, g.cellCentres[static_cast<std::size_t>(nOwn)]);
                }
            }
        };
        // meshRefinement::calcCellCellRays for the given faces.
        auto cellCellRays = [&](const MeshGeometry& g, const std::vector<label>& neiLevel,
                                const std::vector<Vec3>& neiCc, const std::vector<label>& faces,
                                std::vector<Vec3>& start, std::vector<Vec3>& end, std::vector<label>& minLevel) {
            const auto& cl = curCellLevel();
            const label nInt = mesh.nInternalFaces();
            start.resize(faces.size());
            end.resize(faces.size());
            minLevel.resize(faces.size());
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const label f = faces[i];
                const label own = mesh.owner[static_cast<std::size_t>(f)];
                start[i] = g.cellCentres[static_cast<std::size_t>(own)];
                if (f < nInt) {
                    const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                    end[i] = g.cellCentres[static_cast<std::size_t>(nei)];
                    minLevel[i] = std::min(cl[static_cast<std::size_t>(own)], cl[static_cast<std::size_t>(nei)]);
                } else {
                    end[i] = neiCc[static_cast<std::size_t>(f - nInt)];
                    minLevel[i] =
                        std::min(cl[static_cast<std::size_t>(own)], neiLevel[static_cast<std::size_t>(f - nInt)]);
                }
            }
            // Extend the segments by ROOTSMALL.
            const double rootSmall = fk::rootSmall();  // doubleScalarROOTSMALL
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const Vec3 d = end[i] - start[i];
                const Vec3 sv{rootSmall * d.x, rootSmall * d.y, rootSmall * d.z};
                start[i] = Vec3{start[i].x - sv.x, start[i].y - sv.y, start[i].z - sv.z};
                end[i] = Vec3{end[i].x + sv.x, end[i].y + sv.y, end[i].z + sv.z};
            }
        };
        // refinementSurfaces::findHigherIntersection: per segment the first
        // surface (in order) whose hit wants a level above currentLevel
        // (surface min level, raised by the shells around the hit point).
        auto findHigherIntersection = [&](const std::vector<Vec3>& start, const std::vector<Vec3>& end,
                                          const std::vector<label>& currentLevel, std::vector<label>& surf,
                                          std::vector<label>& surfLevel) {
            surf.assign(start.size(), -1);
            surfLevel.assign(start.size(), -1);
            for (std::size_t si = 0; si < surfaces.size(); ++si) {
                const RefSurface& rs = surfaces[si];
                const Shape& sh = shapes[static_cast<std::size_t>(rs.geom)];
                for (std::size_t i = 0; i < start.size(); ++i) {
                    if (surf[i] != -1) continue;
                    const LineHit h = lineFirst(sh, start[i], end[i]);
                    if (!h.hit) continue;
                    label level;
                    if (of13) {
                        // OpenFOAM 13: the cached triangle level, else the
                        // level of the surface's region 0 (no shell test).
                        level = sh.levelField.empty() ? rs.regions[0].minLevel
                                                      : sh.levelField[static_cast<std::size_t>(h.index)];
                        if (level > currentLevel[i]) {
                            surf[i] = static_cast<label>(si);
                            surfLevel[i] = level;
                        }
                        continue;
                    }
                    const label region = hitRegion(sh, h);
                    level = rs.regions[static_cast<std::size_t>(region)].minLevel;
                    // refinementSurfaces::findHigherLevel: the cached
                    // triangle level, else the shells at the hit point.
                    const label cached = sh.levelField.empty() ? -1 : sh.levelField[static_cast<std::size_t>(h.index)];
                    if (cached != -1)
                        level = std::max(level, cached);
                    else
                        level = shellLevelAt(h.p, level);
                    if (level > currentLevel[i]) {
                        surf[i] = static_cast<label>(si);
                        surfLevel[i] = level;
                    }
                }
            }
        };
        auto countHits = [&]() {
            label n = 0;
            for (std::size_t f = 0; f < surfaceIndex.size(); ++f)
                if (surfaceIndex[f] != -1 && isMasterFace(static_cast<label>(f))) ++n;
            return n;
        };
        // meshRefinement::updateIntersections.
        // OpenFOAM 13 polyMesh::tetBasePtIs: computed by splitMeshRegions
        // (for findCell), dropped by the next topology change (an
        // intersection update) or motion; a mesh written while it is held
        // gets a tetBasePtIs file.
        std::unique_ptr<PolyMesh> tetBaseMesh;
        auto updateIntersections = [&](const std::vector<label>& changedFaces) {
            tetBaseMesh.reset();
            std::cout << "Edge intersection testing:\n    Number of edges             : " << nMasterFaces()
                      << "\n    Number of edges to retest   : "
                      << std::count_if(changedFaces.begin(), changedFaces.end(), isMasterFace) << "\n";
            if (!changedFaces.empty() && !surfaces.empty()) {
                const MeshGeometry g = computeGeometry(mesh);
                std::vector<label> neiLevel, minLevel, hit, hitLevel;
                std::vector<Vec3> neiCc, start, end;
                calcNeighbourData(g, neiLevel, neiCc);
                cellCellRays(g, neiLevel, neiCc, changedFaces, start, end, minLevel);
                findHigherIntersection(start, end, std::vector<label>(start.size(), -1), hit, hitLevel);
                for (std::size_t i = 0; i < changedFaces.size(); ++i)
                    surfaceIndex[static_cast<std::size_t>(changedFaces[i])] = hit[i];
            } else {
                for (label f : changedFaces) surfaceIndex[static_cast<std::size_t>(f)] = -1;
            }
            syncCoupledFaceMax(mesh, surfaceIndex);
            std::cout << "    Number of intersected edges : " << countHits() << "\n";
        };
        auto edgeTest = [&](label nRetest) {
            if (nRetest != 0) fatal("internal: edgeTest with faces to retest");
            updateIntersections({});
        };
        auto printMeshInfo = [&](const std::string& msg) {
            std::cout << msg << " : cells:" << mesh.nCells << "  faces:" << nMasterFaces()
                      << "  points:" << nTotalPoints() << "\nCells per refinement level:\n";
            const auto& lv = curCellLevel();
            const label maxL = lv.empty() ? 0 : *std::max_element(lv.begin(), lv.end());
            std::vector<label> n(static_cast<std::size_t>(maxL + 1), 0);
            for (label l : lv) ++n[static_cast<std::size_t>(l)];
            for (std::size_t l = 0; l < n.size(); ++l) std::cout << "    " << l << '\t' << n[l] << "\n";
        };

        // meshRefinement::unmarkInternalRefinement.
        auto unmarkLimitShells = [&](std::vector<char>& flags) {
            if (limitShells.empty()) return;
            const MeshGeometry g = computeGeometry(mesh);
            const auto& cl = curCellLevel();
            label n = 0;
            for (label c = 0; c < mesh.nCells; ++c)
                if (flags[static_cast<std::size_t>(c)] &&
                    limitShellAt(g.cellCentres[static_cast<std::size_t>(c)], cl[static_cast<std::size_t>(c)]) != -1) {
                    flags[static_cast<std::size_t>(c)] = 0;
                    ++n;
                }
            if (n > 0) std::cout << "Unmarked for refinement due to limit shells                : " << n << " cells.\n";
        };
        std::cout << "\nDetermining initial surface intersections\n-----------------------------------------\n\n";
        if (!of13) edgeTest(0);
        {
            std::vector<label> all(static_cast<std::size_t>(mesh.nFaces()));
            std::iota(all.begin(), all.end(), 0);
            updateIntersections(all);
        }
        std::cout << "Calculated surface intersections in = " << timer.increment() << " s\n\n";
        printMeshInfo("Initial mesh");
        // (v2412: curvature-based surface levels; no surface sets
        // curvatureLevel, as other keys are refused.)
        if (io::v2412Dialect())
            std::cout << "Setting refinement level of surface to be consistent with curvature.\nChecked curvature "
                         "refinement in = "
                      << timer.increment() << " s\n\n";

        std::cout << "\nAdding patches for surface regions\n----------------------------------\n\n";
        std::cout << std::left << std::setw(6) << "Patch" << std::setw(20) << "Type" << std::setw(30) << "Region"
                  << "\n"
                  << std::setw(6) << "-----" << std::setw(20) << "----" << std::setw(30) << "------" << "\n";
        std::set<std::string> surfaceFaceZones;  // faceZones that come from surfaces
        for (RefSurface& rs : surfaces) {
            std::cout << rs.name << ":\n\n";
            auto addPatch = [&](const RefRegion& rr, const std::string& name) {
                label idx = -1;
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    if (mesh.patches[p].name == name) idx = static_cast<label>(p);
                if (idx >= 0) {
                    // meshRefinement::addPatch keeps an existing patch as it
                    // is (type, groups, faces).
                    if (std::find(meshedPatches.begin(), meshedPatches.end(), name) == meshedPatches.end())
                        meshedPatches.push_back(name);
                    std::cout << std::setw(6) << idx << std::setw(20)
                              << mesh.patches[static_cast<std::size_t>(idx)].type << std::setw(30) << name << "\n";
                    return idx;
                }
                Patch np;
                np.name = name;
                np.type = rr.patchType;
                np.start = mesh.nFaces();
                np.size = 0;
                mesh.patches.push_back(np);
                io::Dictionary pd = rr.patchInfo;
                if (!pd.found("type")) pd.setText("type", rr.patchType);
                st.extras.patches.push_back(patchEntry(name, pd, kTool));
                meshedPatches.push_back(name);
                const label pi = static_cast<label>(mesh.patches.size() - 1);
                std::cout << std::setw(6) << pi << std::setw(20) << rr.patchType << std::setw(30) << name << "\n";
                return pi;
            };
            for (RefRegion& rr : rs.regions) {
                rr.patch = addPatch(rr, rr.name);
                // Zoned surface: a master and a "_slave" patch per region.
                if (!rs.faceZone.empty()) rr.slavePatch = addPatch(rr, rr.name + "_slave");
            }
            if (!rs.faceZone.empty() && !rs.regions.empty()) {
                // meshRefinement::addFaceZone (master/slave patch of the
                // first region).
                label z = findZone(st.extras.faceZones, rs.faceZone);
                if (z < 0) {
                    io::Zone nz;
                    nz.name = rs.faceZone;
                    nz.type = "faceZone";
                    st.extras.faceZones.push_back(nz);
                    z = static_cast<label>(st.extras.faceZones.size() - 1);
                }
                rs.faceZoneID = z;
                surfaceFaceZones.insert(rs.faceZone);
            }
            std::cout << "\n";
        }
        std::cout << "Added patches in = " << timer.increment() << " s\n\n";
        surfaceIndex.resize(static_cast<std::size_t>(mesh.nFaces()), -1);

        // snappyRefineDriver::addFaceZones: a master and a slave patch per
        // faceZone (names in the given hash order), removed again at the
        // end when they get no faces.
        std::vector<label> zoneMasterPatch, zoneSlavePatch;  // per faceZone
        std::vector<std::string> zoneFaceType;               // per faceZone
        auto addFaceZonePatches = [&](const std::vector<std::pair<std::string, std::string> >& names) {
            if (names.empty()) return;
            std::cout << "\nAdding patches for face zones\n-----------------------------\n\n";
            std::cout << std::setw(6) << "Patch" << std::setw(20) << "Type" << std::setw(30) << "Name" << std::setw(30)
                      << "FaceZone" << std::setw(10) << "FaceType" << "\n"
                      << std::setw(6) << "-----" << std::setw(20) << "----" << std::setw(30) << "----" << std::setw(30)
                      << "--------" << std::setw(10) << "--------" << "\n";
            for (const auto& [fz, slave] : names) {
                std::string type = "wall";
                std::string faceType = "internal";
                if (fzControls && fzControls->isDict(fz)) {
                    const io::Dictionary& d = fzControls->subDict(fz);
                    if (d.isDict("patchInfo")) type = d.subDict("patchInfo").get<std::string>("type");
                    faceType = d.getOrDefault<std::string>("faceType", "internal");
                }
                std::vector<label> ids;
                for (const std::string& pn : {fz, slave}) {
                    label idx = -1;
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                        if (mesh.patches[p].name == pn) idx = static_cast<label>(p);
                    if (idx >= 0) io::refuse(kTool, "faceZone patches that already exist (" + pn + ")");
                    Patch np;
                    np.name = pn;
                    np.type = type;
                    np.start = mesh.nFaces();
                    np.size = 0;
                    mesh.patches.push_back(np);
                    io::Dictionary pd;
                    pd.setText("type", type);
                    st.extras.patches.push_back(patchEntry(pn, pd, kTool));
                    meshedPatches.push_back(pn);
                    ids.push_back(static_cast<label>(mesh.patches.size() - 1));
                    std::cout << std::setw(6) << mesh.patches.size() - 1 << std::setw(20) << type << std::setw(30) << pn
                              << std::setw(30) << fz << std::setw(10) << faceType << "\n";
                }
                const label z = findZone(st.extras.faceZones, fz);
                zoneMasterPatch.resize(st.extras.faceZones.size(), -1);
                zoneSlavePatch.resize(st.extras.faceZones.size(), -1);
                zoneFaceType.resize(st.extras.faceZones.size(), "internal");
                zoneMasterPatch[static_cast<std::size_t>(z)] = ids[0];
                zoneSlavePatch[static_cast<std::size_t>(z)] = ids[1];
                zoneFaceType[static_cast<std::size_t>(z)] = faceType;
            }
            std::cout << "\n";
        };
        zoneMasterPatch.assign(st.extras.faceZones.size(), -1);
        zoneSlavePatch.assign(st.extras.faceZones.size(), -1);
        zoneFaceType.assign(st.extras.faceZones.size(), "internal");
        for (const RefSurface& rs : surfaces)
            if (rs.faceZoneID >= 0) {
                zoneFaceType[static_cast<std::size_t>(rs.faceZoneID)] = rs.faceType;
                zoneMasterPatch[static_cast<std::size_t>(rs.faceZoneID)] = rs.regions[0].patch;
                zoneSlavePatch[static_cast<std::size_t>(rs.faceZoneID)] = rs.regions[0].slavePatch;
            }
        if (of13) {
            // OpenFOAM 13 adds no patches for the mesh's own faceZones: they
            // are carried through the topology changes. Only a mesh that is
            // castellated or snapped again is supported with them.
            for (const auto& z : st.extras.faceZones)
                if (!surfaceFaceZones.count(z.name) && (wantRefine || wantSnap))
                    io::refuse(kTool, "OpenFOAM 13 meshes with faceZones of their own (" + z.name + ")");
        } else {
            FoamHashOrder order(128);
            for (const auto& z : st.extras.faceZones)
                if (!surfaceFaceZones.count(z.name)) order.insert(z.name);
            std::vector<std::pair<std::string, std::string> > names;
            for (const std::string& fz : order.keys()) {
                std::string slave = fz + "_slave";
                if (const auto i = fz.find("_to_"); i != std::string::npos)
                    slave = fz.substr(i + 4) + "_to_" + fz.substr(0, i);
                names.emplace_back(fz, slave);
            }
            addFaceZonePatches(names);
        }
        if (of13) {
            // OpenFOAM 13: decompositionMethod::NewDistributor, then
            // refinementParameters::cellSelectionPoints.
            std::cout << "Selecting distributor none\n";
            std::cout << "Cell selection insidePoints: " << locations.size();
            if (locations.size() <= 10) {
                std::cout << "(";
                for (std::size_t k = 0; k < locations.size(); ++k) std::cout << (k ? " " : "") << out.vec(locations[k]);
                std::cout << ")\n";
            } else {
                std::cout << "\n(\n";
                for (const Vec3& l : locations) std::cout << out.vec(l) << "\n";
                std::cout << ")\n";
            }
        } else {
            {
                // Re-do the intersections on the meshed patches (an existing
                // patch reused for a surface region has faces already).
                static const std::set<std::string> kConstraint = {"empty",
                                                                  "symmetry",
                                                                  "symmetryPlane",
                                                                  "wedge",
                                                                  "cyclic",
                                                                  "cyclicAMI",
                                                                  "cyclicACMI",
                                                                  "cyclicSlip",
                                                                  "processor",
                                                                  "processorCyclic",
                                                                  "nonuniformTransformCyclic"};
                std::vector<label> fs;
                for (const std::string& name : meshedPatches)
                    for (const Patch& pt : mesh.patches)
                        if (pt.name == name && !kConstraint.count(pt.type))
                            for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                updateIntersections(fs);
            }
            std::cout << (io::v2412Dialect() ? "Decomposition method none [1]\n"
                                             : "Selecting decompositionMethod none [1]\n");
        }
        if (!mergePatchFacesOn) std::cout << "Not merging patch-faces of cell to preserve (split)hex cell shape.\n\n";
        // The engine works on the mesh with the added patches.
        {
            const double e0 = hexPtr->level0Edge();
            hexPtr = std::make_unique<HexRefinement>(mesh, true);
            hexPtr->setRefuseProtected(true);
            if (hasLevels) hexPtr->setLevel0Edge(e0);  // the levels stay fixed
        }
        HexRefinement& hex = *hexPtr;
        hex.setStrictProtected(of13);

        // ------------------------------------------------------------ refinement
        if (wantRefine) std::cout << "\nRefinement phase\n----------------\n\n";
        // OpenFOAM 13 meshSearch::findCell: indexedOctree::findInside on a
        // cell tree (treeDataCell, mesh bounds extended by 1e-4, levels 8,
        // leaf 10, duplicity 5) with pointInCell tets.
        auto findCell13 = [&](const Vec3& pt) -> label {
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            const auto base = quality::faceBasePoints(mesh, g);
            octree::Box bb{mesh.points.empty() ? Vec3{} : mesh.points[0],
                           mesh.points.empty() ? Vec3{} : mesh.points[0]};
            for (const Vec3& q : mesh.points) {
                bb.min = Vec3{std::min(bb.min.x, q.x), std::min(bb.min.y, q.y), std::min(bb.min.z, q.z)};
                bb.max = Vec3{std::max(bb.max.x, q.x), std::max(bb.max.y, q.y), std::max(bb.max.z, q.z)};
            }
            {
                // treeBoundBox::extend(s): asymmetric growth by s*|span|.
                const Vec3 a{(std::sqrt(5.0) + 1) / 2, std::sqrt(2.0), (std::sqrt(13.0) - 1) / 2};
                const Vec3 b{a.y, a.z, a.x};
                const Vec3 sp = bb.max - bb.min;
                const double delta = 1e-4 * std::sqrt(sp.x * sp.x + sp.y * sp.y + sp.z * sp.z);
                const double rvs = fk::rootVSmall();  // rootVSmall
                bb.min = Vec3{bb.min.x - std::max(delta * a.x, rvs), bb.min.y - std::max(delta * a.y, rvs),
                              bb.min.z - std::max(delta * a.z, rvs)};
                bb.max = Vec3{bb.max.x + std::max(delta * b.x, rvs), bb.max.y + std::max(delta * b.y, rvs),
                              bb.max.z + std::max(delta * b.z, rvs)};
            }
            std::vector<octree::Box> cellBb(static_cast<std::size_t>(mesh.nCells));
            for (label c = 0; c < mesh.nCells; ++c) {
                octree::Box cb{Vec3{1e300, 1e300, 1e300}, Vec3{-1e300, -1e300, -1e300}};
                for (label f : cells[static_cast<std::size_t>(c)])
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        const Vec3& q = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                        cb.min = Vec3{std::min(cb.min.x, q.x), std::min(cb.min.y, q.y), std::min(cb.min.z, q.z)};
                        cb.max = Vec3{std::max(cb.max.x, q.x), std::max(cb.max.y, q.y), std::max(cb.max.z, q.z)};
                    }
                cellBb[static_cast<std::size_t>(c)] = cb;
            }
            octree::Tree tree;
            tree.build(
                bb, mesh.nCells,
                [&](label c, const octree::Box& box) {
                    const octree::Box& cb = cellBb[static_cast<std::size_t>(c)];
                    return cb.max.x >= box.min.x && cb.min.x <= box.max.x && cb.max.y >= box.min.y &&
                           cb.min.y <= box.max.y && cb.max.z >= box.min.z && cb.min.z <= box.max.z;
                },
                8, 10, 5.0);
            return tree.findInside(pt, [&](label c) { return quality::pointInCellTets(mesh, g, cells, base, c, pt); });
        };
        auto findLocation = [&](const Vec3& loc) {
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            const label c =
                of13 ? findCell13(loc) : quality::findCell(mesh, g, cells, quality::faceBasePoints(mesh, g), loc);
            if (c < 0)
                fatal("Point " + out.vec(loc) +
                      " is not inside the mesh or on a face or edge.\nBounding box of the mesh:" + out.vec(bbMin) +
                      " " + out.vec(bbMax));
            return c;
        };
        if (wantRefine) {
            for (const Vec3& loc : locations)
                std::cout << "Found point " << out.vec(loc) << " in cell " << findLocation(loc) << " on processor 0\n";
        }  // wantRefine
        // meshRefinement::findRegion: the cell, else the cell of the point
        // moved by mergeDistance in every direction.
        auto findCellAt = [&](const Vec3& pt) {
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            const auto base = quality::faceBasePoints(mesh, g);
            auto find = [&](const Vec3& q) {
                return of13 ? findCell13(q) : quality::findCell(mesh, g, cells, base, q);
            };
            label c = find(pt);
            if (c < 0) c = find(pt + Vec3{mergeDist, mergeDist, mergeDist});
            if (c < 0)
                fatal("Point " + out.vec(pt) + " is not inside the mesh.\nBounding box of the mesh:" + out.vec(bbMin) +
                      " " + out.vec(bbMax));
            return c;
        };
        // meshRefinement::findRegions leak report: shortestPathSet "leakPath"
        // (no leak-path marking, 50 iterations, walls = the "wall" group)
        // from every locationInMesh to every locationsOutsideMesh point,
        // written by the setFormat writer (ensight or vtk) to
        // postProcessing/<points instance>/leakPath_leakPath.<case|vtk>.
        // Returns the file name.
        const std::string setFormat = dict.getOrDefault<std::string>("setFormat", "vtk");
        auto writeLeakPath = [&](const std::vector<char>& blocked) -> std::string {
            // v2412 shortestPathSet: a face touches the wall only through an
            // edge of two leak points; once a walk closes no new wall face the
            // next walk avoids the cells (and the faces between them) of the
            // paths found so far (markLeakPath mode); the unreachable warning
            // only on the first walk; coordSetWriter ensight output.
            const bool v2412Leak = io::esiVersion() >= 2412 && !io::foundationDialect();
            if (setFormat != "ensight" && setFormat != "vtk")
                io::refuse(kTool, "leak path output in setFormat " + setFormat);
            if (v2412Leak && setFormat != "ensight")
                io::refuse(kTool, "v2412 leak path output in setFormat " + setFormat + " (coordSet vtk writer)");
            if (v2412Leak && dict.found("formatOptions"))
                io::refuse(kTool, "v2412 leak path output with formatOptions");
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            const auto base = quality::faceBasePoints(mesh, g);
            const label nF = mesh.nFaces(), nInt = mesh.nInternalFaces();
            auto isBlocked = [&](label f) { return !blocked.empty() && blocked[static_cast<std::size_t>(f)]; };
            std::vector<char> isLeakPoint(static_cast<std::size_t>(mesh.nPoints()), 0),
                isLeakFace(static_cast<std::size_t>(nF), 0), isLeakCell(static_cast<std::size_t>(mesh.nCells), 0);
            auto setFacePoints = [&](std::vector<char>& pts, label f) {
                for (label k = 0; k < mesh.faceSize(f); ++k) pts[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
            };
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                bool wall = pt.type == "wall";
                if (!wall && pi < st.extras.patches.size() && st.extras.patches[pi].name == pt.name) {
                    const auto& gr = st.extras.patches[pi].groups;
                    wall = std::find(gr.begin(), gr.end(), "wall") != gr.end();
                }
                if (wall)
                    for (label i = 0; i < pt.size; ++i) setFacePoints(isLeakPoint, pt.start + i);
            }
            for (label f = 0; f < nF; ++f)
                if (isBlocked(f)) setFacePoints(isLeakPoint, f);
            {
                std::vector<label> pv(isLeakPoint.begin(), isLeakPoint.end());
                syncCoupledPointMax(mesh, pv);
                for (std::size_t q = 0; q < pv.size(); ++q) isLeakPoint[q] = static_cast<char>(pv[q] != 0);
            }
            const label kMax = std::numeric_limits<label>::max();
            std::vector<Vec3> samplePts;
            std::vector<label> sampleSeg;
            std::vector<double> sampleDist;
            // shortestPathSet::findMinFace
            auto findMinFace = [&](label c, const std::vector<label>& faceDist, bool distanceMode, const Vec3& origin) {
                label minDist = kMax, minFace = -1, nMin = 0;
                for (label f : cells[static_cast<std::size_t>(c)]) {
                    const label d = faceDist[static_cast<std::size_t>(f)];
                    if (d < minDist) {
                        minDist = d;
                        minFace = f;
                        nMin = 1;
                    } else if (d == minDist) {
                        ++nMin;
                    }
                }
                if (nMin > 1) {
                    if (distanceMode) {
                        double minD2 = 1e150;  // ROOTVGREAT
                        for (label f : cells[static_cast<std::size_t>(c)]) {
                            if (faceDist[static_cast<std::size_t>(f)] != minDist) continue;
                            const Vec3 d = g.faceCentres[static_cast<std::size_t>(f)] - origin;
                            const double d2 = dotV(d, d);
                            if (d2 < minD2) {
                                minD2 = d2;
                                minFace = f;
                            }
                        }
                    } else {
                        label minLeak = kMax;
                        for (label f : cells[static_cast<std::size_t>(c)]) {
                            if (faceDist[static_cast<std::size_t>(f)] != minDist) continue;
                            label nLeak = 0;
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                nLeak += isLeakPoint[static_cast<std::size_t>(mesh.face(f)[k])];
                            if (nLeak < minLeak) {
                                minLeak = nLeak;
                                minFace = f;
                            }
                        }
                    }
                }
                if (minFace < 0) io::refuse(kTool, "leak path through a cell with only blocked faces");
                return minFace;
            };
            // shortestPathSet::touchesWall
            auto touchesWall = [&](label f) {
                const label n = mesh.faceSize(f);
                for (label k = 0; k < n; ++k)
                    if (isLeakPoint[static_cast<std::size_t>(mesh.face(f)[k])] &&
                        (!v2412Leak || isLeakPoint[static_cast<std::size_t>(mesh.face(f)[(k + 1) % n])]) &&
                        !isLeakFace[static_cast<std::size_t>(f)]) {
                        isLeakFace[static_cast<std::size_t>(f)] = 1;
                        return true;
                    }
                return false;
            };
            // polyMesh::findCell (CELL_TETS): the cell octree's leaf holding
            // the point, its cells in index order, the first whose tet
            // decomposition contains the point (tetrahedron::inside, SMALL
            // tolerance). Cells whose bounding box holds the point are all in
            // that leaf, so the lowest such cell wins.
            auto cellOf = [&](const Vec3& p) -> label {
                auto areaN = [](const Vec3& a, const Vec3& b, const Vec3& c) { return 0.5 * crossV(b - a, c - a); };
                auto outside = [&](const Vec3& n0, const Vec3& basePt) {
                    const Vec3 n = n0 / (magV(n0) + 1e-300);
                    return dotV(p - basePt, n) > 1e-15;
                };
                for (label c = 0; c < mesh.nCells; ++c) {
                    Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                    for (label f : cells[static_cast<std::size_t>(c)])
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const Vec3& q = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                            lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                            hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                        }
                    if (p.x < lo.x || p.y < lo.y || p.z < lo.z || p.x > hi.x || p.y > hi.y || p.z > hi.z) continue;
                    const Vec3& cc = g.cellCentres[static_cast<std::size_t>(c)];
                    for (label f : cells[static_cast<std::size_t>(c)]) {
                        const label n = mesh.faceSize(f);
                        const label* v = mesh.face(f);
                        label b0 = base[static_cast<std::size_t>(f)];
                        if (b0 < 0) b0 = 0;
                        for (label t = 1; t < n - 1; ++t) {
                            label fa = (t + b0) % n, fo = (fa + 1) % n;
                            if (mesh.owner[static_cast<std::size_t>(f)] != c) std::swap(fa, fo);
                            const Vec3& A = cc;
                            const Vec3& B = mesh.points[static_cast<std::size_t>(v[b0])];
                            const Vec3& C = mesh.points[static_cast<std::size_t>(v[fa])];
                            const Vec3& D = mesh.points[static_cast<std::size_t>(v[fo])];
                            if (outside(areaN(B, C, D), B) || outside(areaN(A, D, C), C) ||
                                outside(areaN(A, B, D), B) || outside(areaN(A, C, B), B))
                                continue;
                            return c;
                        }
                    }
                }
                return -1;
            };
            label prevSegment = 0;
            double prevDistance = 0;
            for (const Vec3& insidePt : locations) {
                const label insideCell = cellOf(insidePt);
                for (const Vec3& outsidePt : outsideLocations) {
                    const std::size_t nOld = sampleSeg.size();
                    const label outsideCell = cellOf(outsidePt);
                    double trackLength = 0;
                    bool markLeakPath = false;
                    label iter = 0;
                    for (; iter < 50; ++iter) {
                        const auto nOldLeakFaces = std::count(isLeakFace.begin(), isLeakFace.end(), 1);
                        // topoDistanceData FaceCellWave from the inside cell's
                        // faces: a cell takes its face's distance, a face its
                        // cell's plus one; blocked and leak faces are walls.
                        std::vector<label> faceDist(static_cast<std::size_t>(nF), -1),
                            cellDist(static_cast<std::size_t>(mesh.nCells), -1);
                        for (label f = 0; f < nF; ++f)
                            if (isBlocked(f) || isLeakFace[static_cast<std::size_t>(f)])
                                faceDist[static_cast<std::size_t>(f)] = kMax;
                        if (markLeakPath) {
                            // v2412: cells on earlier paths and the faces
                            // between two of them (the end cells excluded).
                            auto pathCell = [&](label c) {
                                return c != insideCell && c != outsideCell && isLeakCell[static_cast<std::size_t>(c)];
                            };
                            for (label c = 0; c < mesh.nCells; ++c)
                                if (pathCell(c)) cellDist[static_cast<std::size_t>(c)] = kMax;
                            for (label f = 0; f < nInt; ++f)
                                if (pathCell(mesh.owner[static_cast<std::size_t>(f)]) &&
                                    pathCell(mesh.neighbour[static_cast<std::size_t>(f)]))
                                    faceDist[static_cast<std::size_t>(f)] = kMax;
                        }
                        std::vector<label> changedFaces;
                        if (insideCell != -1)
                            for (label f : cells[static_cast<std::size_t>(insideCell)])
                                if (faceDist[static_cast<std::size_t>(f)] == -1) {
                                    faceDist[static_cast<std::size_t>(f)] = 0;
                                    changedFaces.push_back(f);
                                }
                        while (!changedFaces.empty()) {
                            std::vector<label> changedCells;
                            for (label f : changedFaces) {
                                for (label c : {mesh.owner[static_cast<std::size_t>(f)],
                                                f < nInt ? mesh.neighbour[static_cast<std::size_t>(f)] : label(-1)}) {
                                    if (c < 0 || cellDist[static_cast<std::size_t>(c)] != -1) continue;
                                    cellDist[static_cast<std::size_t>(c)] = faceDist[static_cast<std::size_t>(f)];
                                    changedCells.push_back(c);
                                }
                            }
                            changedFaces.clear();
                            for (label c : changedCells)
                                for (label f : cells[static_cast<std::size_t>(c)])
                                    if (faceDist[static_cast<std::size_t>(f)] == -1) {
                                        faceDist[static_cast<std::size_t>(f)] =
                                            cellDist[static_cast<std::size_t>(c)] + 1;
                                        changedFaces.push_back(f);
                                    }
                        }
                        bool foundPath = outsideCell != -1 && cellDist[static_cast<std::size_t>(outsideCell)] != -1;
                        if (outsideCell != -1 && !foundPath && (!v2412Leak || iter == 0)) {
                            std::cerr << "--> FOAM Warning : \n";
                            std::cout << "    Point " << out.vec(outsidePt) << " not reachable by walk from "
                                      << out.vec(insidePt)
                                      << ". Probably mesh has island/regions. Skipped route detection.\n\n";
                        }
                        if (!v2412Leak && !foundPath) break;
                        if (v2412Leak && !foundPath) {
                            trackLength = sampleDist.empty() ? 0.0 : sampleDist.back();
                            if (!markLeakPath) break;
                            if (std::count(isLeakFace.begin(), isLeakFace.end(), 1) > nOldLeakFaces) {
                                markLeakPath = false;
                                continue;
                            }
                            break;
                        }
                        // Walk back from the outside cell through the faces
                        // nearest the seed until a blocked or boundary face,
                        // or the inside cell.
                        label frontCell = outsideCell;
                        Vec3 origin = outsidePt;
                        bool findMinDistance = true;
                        label frontFace = findMinFace(frontCell, faceDist, findMinDistance, origin);
                        std::vector<char> newLeakPoint = isLeakPoint;
                        while (frontFace < nInt) {
                            if (isBlocked(frontFace)) break;
                            label nbr = mesh.owner[static_cast<std::size_t>(frontFace)];
                            if (nbr == frontCell) nbr = mesh.neighbour[static_cast<std::size_t>(frontFace)];
                            if (nbr == insideCell) break;
                            frontCell = nbr;
                            frontFace = findMinFace(frontCell, faceDist, findMinDistance, origin);
                            const label cd = cellDist[static_cast<std::size_t>(frontCell)];
                            if (faceDist[static_cast<std::size_t>(frontFace)] <= cd) {
                                samplePts.push_back(g.cellCentres[static_cast<std::size_t>(frontCell)]);
                                sampleSeg.push_back(iter);
                                sampleDist.push_back(trackLength + static_cast<double>(cd));
                                isLeakCell[static_cast<std::size_t>(frontCell)] = 1;
                                if (touchesWall(frontFace)) {
                                    setFacePoints(newLeakPoint, frontFace);
                                    origin = g.faceCentres[static_cast<std::size_t>(frontFace)];
                                    findMinDistance = false;
                                }
                            }
                        }
                        isLeakPoint = std::move(newLeakPoint);
                        if (v2412Leak) {
                            trackLength = sampleDist.empty() ? 0.0 : sampleDist.back();
                            if (std::count(isLeakFace.begin(), isLeakFace.end(), 1) > nOldLeakFaces)
                                markLeakPath = false;
                            else
                                markLeakPath = true;
                        } else {
                            trackLength =
                                sampleDist.empty() ? 0 : static_cast<double>(static_cast<label>(sampleDist.back()));
                        }
                    }
                    if (v2412Leak && iter == 50) {
                        std::cerr << "--> FOAM Warning : \n";
                        std::cout << "    Did not manage to close gap using " << iter
                                  << " leak paths\nThis can cause problems when using the paths to close leaks\n\n";
                    }
                    label maxSegment = 0;
                    double maxDistance = 0;
                    for (std::size_t i = nOld; i < sampleSeg.size(); ++i) {
                        sampleSeg[i] += prevSegment;
                        maxSegment = std::max(maxSegment, sampleSeg[i]);
                        sampleDist[i] += prevDistance;
                        maxDistance = std::max(maxDistance, sampleDist[i]);
                    }
                    prevSegment = maxSegment;
                    prevDistance = maxDistance;
                }
            }
            if (sampleSeg.empty()) io::refuse(kTool, "a leak with no leak path found (v1912 writes no tracks)");
            // Tracks: per segment its points sorted by distance (stable).
            const label nSeg = *std::max_element(sampleSeg.begin(), sampleSeg.end()) + 1;
            std::vector<std::vector<Vec3> > tracks(static_cast<std::size_t>(nSeg));
            {
                std::vector<std::vector<std::pair<double, Vec3> > > seg(static_cast<std::size_t>(nSeg));
                for (std::size_t i = 0; i < sampleSeg.size(); ++i)
                    seg[static_cast<std::size_t>(sampleSeg[i])].emplace_back(sampleDist[i], samplePts[i]);
                for (std::size_t k = 0; k < seg.size(); ++k) {
                    std::stable_sort(seg[k].begin(), seg[k].end(),
                                     [](const auto& a, const auto& b) { return a.first < b.first; });
                    for (const auto& [d, pt] : seg[k]) tracks[k].push_back(pt);
                }
            }
            // ensightSetWriter (tracks): <name>.case, .mesh, .000.<value>;
            // vtkSetWriter: <name>.vtk.
            const std::string inst =
                overwrite ? std::string("constant") : io::timeName(control.startTime + control.deltaT, control);
            const fs::path dir = (fs::absolute(root) / "postProcessing" / inst).lexically_normal();
            fs::create_directories(dir);
            const std::string baseName = "leakPath_leakPath";
            if (setFormat == "vtk") {
                // vtkSetWriter (tracks): float points and values at the
                // stream's precision 6.
                auto f6 = [](double v) {
                    std::ostringstream os;
                    os.precision(6);
                    os << static_cast<float>(v);
                    return os.str();
                };
                std::size_t nPts = 0;
                for (const auto& t : tracks) nPts += t.size();
                std::ofstream os(dir / (baseName + ".vtk"));
                os << "# vtk DataFile Version 2.0\nleakPath\nASCII\nDATASET POLYDATA\nPOINTS " << nPts << " double\n";
                for (const auto& t : tracks)
                    for (const Vec3& pt : t) os << f6(pt.x) << ' ' << f6(pt.y) << ' ' << f6(pt.z) << '\n';
                os << "LINES " << tracks.size() << ' ' << nPts + tracks.size() << '\n';
                std::size_t id = 0;
                for (const auto& t : tracks) {
                    os << t.size();
                    for (std::size_t i = 0; i < t.size(); ++i) os << ' ' << id++;
                    os << '\n';
                }
                os << "POINT_DATA " << nPts << "\n FIELD attributes 1\nleakPath 1 " << nPts << " float\n";
                for (std::size_t k = 0; k < tracks.size(); ++k) {
                    for (std::size_t i = 0; i < tracks[k].size(); ++i) os << (i ? " " : "") << k;
                    os << '\n';
                }
                return (dir / (baseName + ".vtk")).string();
            }
            if (v2412Leak) {
                // v2412 coordSetWriters::ensightWriter (collated, binary):
                // <dir>/leakPath/leakPath.case, fieldsDict and
                // data/00000000/{geometry,leakPath,time}; one part per track
                // (bar2 lines, a single point as "point"), values = track
                // index. An existing geometry file is kept (as v2412).
                for (const auto& t : tracks)
                    if (t.empty()) io::refuse(kTool, "v2412 leak path with an empty track");
                const fs::path base = dir / "leakPath";
                const fs::path data = base / "data" / "00000000";
                fs::create_directories(data);
                const std::string caseText =
                    "FORMAT\ntype: ensight gold\n\nGEOMETRY\nmodel:  data/00000000/geometry\n\nVARIABLE\n"
                    "scalar per node:    1  leakPath        data/********/leakPath\n\nTIME\ntime set:               "
                    "1\nnumber of steps:        1\nfilename start number:  0\nfilename increment:     1\ntime "
                    "values:\n  0.00000e+00\n\n# end\n";
                const std::string fieldsText =
                    "// State file for writer output\n\ntimes           1 ( 0 );\n\ngeometry        1 ( 0 );\n\n"
                    "fields\n{\n    leakPath\n    {\n        type            \"scalar\";\n    }\n}\n\n// End\n";
                if (fs::exists(base / "fieldsDict")) {
                    std::ifstream is(base / "fieldsDict", std::ios::binary);
                    std::ostringstream old;
                    old << is.rdbuf();
                    if (old.str() != fieldsText)
                        io::refuse(kTool, "an existing v2412 leak path fieldsDict with other times or fields");
                }
                auto str80 = [](std::ofstream& os, const std::string& t) {
                    char buf[80] = {};
                    std::memcpy(buf, t.data(), std::min<std::size_t>(t.size(), 79));
                    os.write(buf, 80);
                };
                auto int4 = [](std::ofstream& os, long v) {
                    const std::int32_t i = static_cast<std::int32_t>(v);
                    os.write(reinterpret_cast<const char*>(&i), 4);
                };
                auto flt4 = [](std::ofstream& os, double v) {
                    const float x = static_cast<float>(v);
                    os.write(reinterpret_cast<const char*>(&x), 4);
                };
                if (!fs::exists(data / "geometry")) {
                    std::ofstream os(data / "geometry", std::ios::binary);
                    for (const char* h : {"C Binary", "Ensight Geometry File", "Written by OpenFOAM 2412",
                                          "node id assign", "element id assign"})
                        str80(os, h);
                    for (std::size_t k = 0; k < tracks.size(); ++k) {
                        const auto& t = tracks[k];
                        const long n = static_cast<long>(t.size());
                        str80(os, "part");
                        int4(os, static_cast<long>(k + 1));
                        str80(os, "track" + std::to_string(k));
                        str80(os, "coordinates");
                        int4(os, n);
                        for (int c = 0; c < 3; ++c)
                            for (const Vec3& pt : t) flt4(os, c == 0 ? pt.x : c == 1 ? pt.y : pt.z);
                        if (n == 1) {
                            str80(os, "point");
                            int4(os, 1);
                            int4(os, 1);
                        } else {
                            str80(os, "bar2");
                            int4(os, n - 1);
                            for (long i = 0; i + 1 < n; ++i) {
                                int4(os, i + 1);
                                int4(os, i + 2);
                            }
                        }
                    }
                }
                {
                    std::ofstream os(data / "leakPath", std::ios::binary);
                    str80(os, "scalar");
                    for (std::size_t k = 0; k < tracks.size(); ++k) {
                        str80(os, "part");
                        int4(os, static_cast<long>(k + 1));
                        str80(os, "coordinates");
                        for (std::size_t i = 0; i < tracks[k].size(); ++i) flt4(os, static_cast<double>(k));
                    }
                }
                {
                    std::ofstream os(base / "fieldsDict", std::ios::binary);
                    os << fieldsText;
                }
                {
                    std::ofstream os(base / "leakPath.case", std::ios::binary);
                    os << caseText;
                }
                {
                    std::ofstream os(data / "time", std::ios::binary);
                    os << "#   timestep time\n00000000 0\n";
                }
                return (base / "leakPath.case").string();
            }
            auto e5 = [](double v) {
                char buf[64];
                std::snprintf(buf, sizeof buf, "%12.5e", std::abs(v) >= 1.17549435e-38 ? v : 0.0);  // floatScalarVSMALL
                return std::string(buf);
            };
            auto w10 = [](long v) {
                char buf[32];
                std::snprintf(buf, sizeof buf, "%10ld", v);
                return std::string(buf);
            };
            {
                std::ofstream os(dir / (baseName + ".case"));
                os << "FORMAT\ntype: ensight gold\n\nGEOMETRY\nmodel:        1     " << baseName
                   << ".mesh\n\nVARIABLE\nscalar per node:            1       " << std::left << std::setw(15)
                   << "leakPath" << " " << baseName
                   << ".***.leakPath\n\nTIME\ntime set:                      1\nnumber of steps:               "
                      "1\nfilename start number:         0\nfilename increment:            1\ntime values:\n"
                      "0.00000e+00\n";
            }
            {
                std::ofstream os(dir / (baseName + ".mesh"));
                os << "Ensight Geometry File\nWritten by OpenFOAM\nnode id assign\nelement id assign\n";
                for (std::size_t k = 0; k < tracks.size(); ++k) {
                    const auto& t = tracks[k];
                    os << "part\n"
                       << w10(static_cast<long>(k + 1)) << "\ninternalMesh\ncoordinates\n"
                       << w10(static_cast<long>(t.size())) << "\n";
                    for (int c = 0; c < 3; ++c)
                        for (const Vec3& pt : t) os << e5(c == 0 ? pt.x : c == 1 ? pt.y : pt.z) << "\n";
                    os << "bar2\n" << w10(static_cast<long>(t.size()) - 1) << "\n";
                    for (std::size_t i = 0; i + 1 < t.size(); ++i)
                        os << w10(static_cast<long>(i + 1)) << w10(static_cast<long>(i + 2)) << "\n";
                }
            }
            {
                std::ofstream os(dir / (baseName + ".000.leakPath"));
                os << "scalar\n";
                for (std::size_t k = 0; k < tracks.size(); ++k) {
                    os << "part\n" << w10(static_cast<long>(k + 1)) << "\ncoordinates\n";
                    for (std::size_t i = 0; i < tracks[k].size(); ++i) os << e5(static_cast<double>(k)) << "\n";
                }
            }
            return (dir / (baseName + ".case")).string();
        };
        // Regions holding any of locationsInMesh (meshRefinement::findRegions).
        auto keepRegions = [&](const std::vector<label>& region, label nRegions,
                               const std::vector<char>& blocked = std::vector<char>()) {
            std::vector<char> keep(static_cast<std::size_t>(nRegions), 0);
            for (const Vec3& loc : locations)
                keep[static_cast<std::size_t>(region[static_cast<std::size_t>(findCellAt(loc))])] = 1;
            if (!outsideLocations.empty()) {
                const MeshGeometry g = computeGeometry(mesh);
                const auto cells = quality::cellFaces(mesh);
                const auto base = quality::faceBasePoints(mesh, g);
                for (const Vec3& pt : outsideLocations) {
                    label c = quality::findCell(mesh, g, cells, base, pt);
                    if (c < 0) c = quality::findCell(mesh, g, cells, base, pt + Vec3{mergeDist, mergeDist, mergeDist});
                    if (c >= 0 && keep[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])]) {
                        const label r = region[static_cast<std::size_t>(c)];
                        std::size_t index = 0;  // the first location in that region
                        while (region[static_cast<std::size_t>(findCellAt(locations[index]))] != r) ++index;
                        const std::string fName = writeLeakPath(blocked);
                        std::string outside = std::to_string(outsideLocations.size()) + "(";
                        for (std::size_t i = 0; i < outsideLocations.size(); ++i)
                            outside += (i ? " " : "") + out.vec(outsideLocations[i]);
                        fatal("Location in mesh " + out.vec(locations[index]) + " is inside same mesh region " +
                              std::to_string(r) + " as one of the locations outside mesh " + outside +
                              ")\n    Dumped leak path to \"" + fName + "\"");
                    }
                }
            }
            return keep;
        };

        // meshRefinement::userFaceData in REMOVE mode (empty: not kept): a
        // face keeps its value only while it is not split.
        std::vector<label> userFaceData;
        // hexRef8 on coupled (cyclic) patches: the new edge midpoints are
        // synced through globalMeshData (componentwise max, the slave side
        // rotated to the first half and back) and the new face centres
        // through the patches (each side takes the componentwise max of its
        // own and the partner's, moved by its own transform).
        struct CycRefineCache {
            std::vector<CycTransform> t;    // per patch (cyclic halves)
            std::vector<label> firstHalf;   // per patch: its first half (-1 not cyclic)
            std::vector<label> pointPatch;  // per engine point: first-half patch, -1
            std::vector<label> facePatch;   // per engine face: patch
        } cycRefine;
        auto cmax = [](const Vec3& a, const Vec3& b) {
            return Vec3{std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
        };
        auto rot = [](const CycTransform& t, const Vec3& v) {
            return Vec3{t.T[0] * v.x + t.T[1] * v.y + t.T[2] * v.z, t.T[3] * v.x + t.T[4] * v.y + t.T[5] * v.z,
                        t.T[6] * v.x + t.T[7] * v.y + t.T[8] * v.z};
        };
        auto rotT = [](const CycTransform& t, const Vec3& v) {
            return Vec3{t.T[0] * v.x + t.T[3] * v.y + t.T[6] * v.z, t.T[1] * v.x + t.T[4] * v.y + t.T[7] * v.z,
                        t.T[2] * v.x + t.T[5] * v.y + t.T[8] * v.z};
        };
        if (hasCyclic) {
            hex.setCoupledPositionSync(
                [&](label p, label q, label pp2, label pq, Vec3& a, Vec3& b) {
                    const std::vector<label>& pt = cycRefine.pointPatch;
                    const bool aFirst = pt[static_cast<std::size_t>(p)] >= 0 && pt[static_cast<std::size_t>(q)] >= 0;
                    Vec3& m = aFirst ? a : b;
                    Vec3& s2 = aFirst ? b : a;
                    const label h0 = pt[static_cast<std::size_t>(aFirst ? p : pp2)];
                    (void)pq;
                    const CycTransform& t = cycRefine.t[static_cast<std::size_t>(h0)];
                    m = cmax(m, Vec3{0, 0, 0} + rot(t, s2));
                    s2 = rotT(t, m);
                },
                [&](label fa, label fb, Vec3& a, Vec3& b) {
                    const label pa = cycRefine.facePatch[static_cast<std::size_t>(fa)];
                    const label pb = cycRefine.facePatch[static_cast<std::size_t>(fb)];
                    const Vec3 aT = transformPosition(cycRefine.t[static_cast<std::size_t>(pb)], a);
                    const Vec3 bT = transformPosition(cycRefine.t[static_cast<std::size_t>(pa)], b);
                    a = cmax(a, bT);
                    b = cmax(b, aT);
                });
        }
        auto prepareCycRefine = [&](const MeshGeometry& g) {
            if (!hasCyclic) return;
            const PolyMesh& em = hex.mesh();
            cycRefine.t.assign(mesh.patches.size(), CycTransform{});
            cycRefine.firstHalf.assign(mesh.patches.size(), -1);
            for (const auto& [a, b] : cyclicPairs(mesh)) {
                cycRefine.t[static_cast<std::size_t>(a)] = cyclicTransform(g, static_cast<std::size_t>(a));
                cycRefine.t[static_cast<std::size_t>(b)] = cyclicTransform(g, static_cast<std::size_t>(b));
                cycRefine.firstHalf[static_cast<std::size_t>(a)] = a;
                cycRefine.firstHalf[static_cast<std::size_t>(b)] = a;
            }
            cycRefine.pointPatch.assign(em.points.size(), -1);
            cycRefine.facePatch.assign(static_cast<std::size_t>(em.nFaces()), -1);
            for (std::size_t pi = 0; pi < em.patches.size(); ++pi) {
                const Patch& pt = em.patches[pi];
                for (label f = pt.start; f < pt.start + pt.size; ++f) {
                    cycRefine.facePatch[static_cast<std::size_t>(f)] = static_cast<label>(pi);
                    if (cycRefine.firstHalf[pi] != static_cast<label>(pi)) continue;
                    for (label k = 0; k < em.faceSize(f); ++k)
                        cycRefine.pointPatch[static_cast<std::size_t>(em.face(f)[k])] = static_cast<label>(pi);
                }
            }
        };
        auto refineCells = [&](const std::vector<label>& cellsToRefine, const std::string& msg) {
            const MeshGeometry g = computeGeometry(mesh);
            const label nOldCells = mesh.nCells;
            const std::vector<label> oldPointLevel = hex.pointLevel(), oldCellLevel = hex.cellLevel();
            prepareCycRefine(g);
            const HexRefinementMap map = hex.refine(cellsToRefine, g.cellCentres, g.faceCentres);
            PolyMesh nm = hex.mesh();
            orderHexRefinementFaces(mesh, oldPointLevel, oldCellLevel, cellsToRefine, nm);
            hex.adoptFaceStarts(nm);
            // Zones.
            std::vector<label> cz(static_cast<std::size_t>(nm.nCells), -1),
                fz(static_cast<std::size_t>(nm.nFaces()), -1), pz(static_cast<std::size_t>(nm.nPoints()), -1);
            std::vector<char> ff(static_cast<std::size_t>(nm.nFaces()), 0);
            for (label c = 0; c < nm.nCells; ++c) {
                const label o = map.cellMap[static_cast<std::size_t>(c)];
                if (o >= 0) cz[static_cast<std::size_t>(c)] = st.cellZone[static_cast<std::size_t>(o)];
            }
            for (label f = 0; f < nm.nFaces(); ++f)
                if (map.faceKind[static_cast<std::size_t>(f)] == HexRefinementMap::FaceKind::copy) {
                    const label o = map.faceMap[static_cast<std::size_t>(f)];
                    if (o >= 0) {
                        fz[static_cast<std::size_t>(f)] = st.faceZone[static_cast<std::size_t>(o)];
                        ff[static_cast<std::size_t>(f)] = st.faceFlip[static_cast<std::size_t>(o)];
                    }
                }
            for (label p = 0; p < nm.nPoints(); ++p) {
                const label o = map.pointMap[static_cast<std::size_t>(p)];
                if (o >= 0) pz[static_cast<std::size_t>(p)] = st.pointZone[static_cast<std::size_t>(o)];
            }
            // Changed faces (meshRefinement::getChangedFaces).
            std::vector<char> oldRefine(static_cast<std::size_t>(nOldCells), 0);
            for (label c : cellsToRefine) oldRefine[static_cast<std::size_t>(c)] = 1;
            auto touched = [&](label newCell) {
                const label o = map.cellMap[static_cast<std::size_t>(newCell)];
                return !(o >= 0 && !oldRefine[static_cast<std::size_t>(o)]);
            };
            const auto nCells = quality::cellFaces(nm);
            std::vector<char> changed(static_cast<std::size_t>(nm.nFaces()), 0);
            auto markCell = [&](label c) {
                for (label f : nCells[static_cast<std::size_t>(c)]) changed[static_cast<std::size_t>(f)] = 1;
            };
            for (label f = 0; f < nm.nInternalFaces(); ++f)
                if (touched(nm.owner[static_cast<std::size_t>(f)]) ||
                    touched(nm.neighbour[static_cast<std::size_t>(f)])) {
                    markCell(nm.owner[static_cast<std::size_t>(f)]);
                    markCell(nm.neighbour[static_cast<std::size_t>(f)]);
                }
            {
                // Boundary faces, the refined state synced across coupled
                // faces (orEqOp).
                std::vector<char> refinedB(static_cast<std::size_t>(nm.nFaces()), 0);
                for (label f = nm.nInternalFaces(); f < nm.nFaces(); ++f)
                    refinedB[static_cast<std::size_t>(f)] = touched(nm.owner[static_cast<std::size_t>(f)]);
                syncCoupledFaceFlags(nm, refinedB);
                for (label f = nm.nInternalFaces(); f < nm.nFaces(); ++f)
                    if (refinedB[static_cast<std::size_t>(f)]) markCell(nm.owner[static_cast<std::size_t>(f)]);
            }
            syncCoupledFaceFlags(nm, changed);
            std::vector<label> si(static_cast<std::size_t>(nm.nFaces()), -1);
            for (label f = 0; f < nm.nFaces(); ++f) {
                const label o = map.faceMap[static_cast<std::size_t>(f)];
                if (o >= 0) si[static_cast<std::size_t>(f)] = surfaceIndex[static_cast<std::size_t>(o)];
            }
            if (!userFaceData.empty()) {
                std::vector<label> refs(userFaceData.size(), 0), nd(static_cast<std::size_t>(nm.nFaces()), -1);
                // OpenFOAM 13 hexRef8::createInternalFaces: each new face
                // inside a refined cell takes as master the cell's (internal)
                // face on which its edge midpoint's two anchors and two face
                // midpoints became known, which then counts as referenced
                // more than once (v1912 adds these faces without a master).
                if (of13) {
                    const auto oldCells = quality::cellFaces(mesh);
                    const label nOldInternal = mesh.nInternalFaces();
                    using Key = std::uint64_t;
                    const auto edgeKey = [](label a, label b) {
                        if (a > b) std::swap(a, b);
                        return (Key{1} << 62) | (static_cast<Key>(a) << 31) | static_cast<Key>(b);
                    };
                    for (label c : cellsToRefine) {
                        const label cLevel = oldCellLevel[static_cast<std::size_t>(c)];
                        auto lev = [&](label p) { return oldPointLevel[static_cast<std::size_t>(p)]; };
                        std::map<Key, std::pair<label, label> > anchorsOf;
                        std::map<Key, std::pair<Key, Key> > midsOf;
                        // primitiveMesh::calcCells order: the owned faces
                        // ascending, then the neighboured ones.
                        std::vector<label> cf = oldCells[static_cast<std::size_t>(c)];
                        std::sort(cf.begin(), cf.end(), [&](label x, label y) {
                            const bool ox = mesh.owner[static_cast<std::size_t>(x)] == c,
                                       oy = mesh.owner[static_cast<std::size_t>(y)] == c;
                            return ox != oy ? ox : x < y;
                        });
                        for (label facei : cf) {
                            const label* fv = mesh.face(facei);
                            const label n = mesh.faceSize(facei);
                            auto findLevelAt = [&](label start, bool fwd) {
                                label fp = start;
                                for (label i = 0; i < n; ++i) {
                                    if (lev(fv[fp]) == cLevel + 1) return fp;
                                    fp = fwd ? (fp + 1) % n : (fp + n - 1) % n;
                                }
                                return label(-1);
                            };
                            label nAnchors = 0, anchorFp = -1;
                            for (label k = 0; k < n; ++k)
                                if (lev(fv[k]) <= cLevel) {
                                    if (anchorFp < 0) anchorFp = k;
                                    ++nAnchors;
                                }
                            Key faceMid;
                            if (nAnchors == 1) {
                                const label em = findLevelAt((anchorFp + 1) % n, true);
                                const label fm = em < 0 ? -1 : findLevelAt((em + 1) % n, true);
                                if (fm < 0) continue;
                                faceMid = static_cast<Key>(fv[fm]);
                            } else if (nAnchors == 4) {
                                faceMid = (Key{1} << 61) | static_cast<Key>(facei);
                            } else {
                                continue;
                            }
                            auto store = [&](Key mid, label anchor) {
                                bool changed = false;
                                auto ai = anchorsOf.find(mid);
                                bool twoAnchors = false, twoMids = false;
                                if (ai == anchorsOf.end()) {
                                    anchorsOf[mid] = {anchor, -1};
                                } else {
                                    auto& e = ai->second;
                                    if (anchor != e.first && e.second == -1) {
                                        e.second = anchor;
                                        changed = true;
                                    }
                                    twoAnchors = e.first != -1 && e.second != -1;
                                }
                                auto mi = midsOf.find(mid);
                                const Key none = ~Key{0};
                                if (mi == midsOf.end()) {
                                    midsOf[mid] = {faceMid, none};
                                } else {
                                    auto& e = mi->second;
                                    if (faceMid != e.first && e.second == none) {
                                        e.second = faceMid;
                                        changed = true;
                                    }
                                    twoMids = e.second != none;
                                }
                                if (changed && twoAnchors && twoMids && facei < nOldInternal)
                                    ++refs[static_cast<std::size_t>(facei)];
                            };
                            for (label fp0 = 0; fp0 < n; ++fp0) {
                                if (lev(fv[fp0]) > cLevel) continue;
                                const label fp1 = (fp0 + 1) % n;
                                if (lev(fv[fp1]) <= cLevel)
                                    store(edgeKey(fv[fp0], fv[fp1]), fv[fp0]);
                                else {
                                    const label em = findLevelAt(fp1, true);
                                    if (em >= 0) store(static_cast<Key>(fv[em]), fv[fp0]);
                                }
                                const label fpm = (fp0 + n - 1) % n;
                                if (lev(fv[fpm]) <= cLevel)
                                    store(edgeKey(fv[fpm], fv[fp0]), fv[fp0]);
                                else {
                                    const label em = findLevelAt(fpm, false);
                                    if (em >= 0) store(static_cast<Key>(fv[em]), fv[fp0]);
                                }
                            }
                        }
                    }
                }
                for (label f = 0; f < nm.nFaces(); ++f) {
                    const label o = map.faceMap[static_cast<std::size_t>(f)];
                    if (map.faceKind[static_cast<std::size_t>(f)] == HexRefinementMap::FaceKind::copy && o >= 0)
                        ++refs[static_cast<std::size_t>(o)];
                }
                for (label f = 0; f < nm.nFaces(); ++f) {
                    const label o = map.faceMap[static_cast<std::size_t>(f)];
                    if (map.faceKind[static_cast<std::size_t>(f)] == HexRefinementMap::FaceKind::copy && o >= 0 &&
                        refs[static_cast<std::size_t>(o)] == 1)
                        nd[static_cast<std::size_t>(f)] = userFaceData[static_cast<std::size_t>(o)];
                }
                userFaceData = std::move(nd);
            }
            mesh = nm;
            surfaceIndex = std::move(si);
            st.cellZone = std::move(cz);
            st.faceZone = std::move(fz);
            st.faceFlip = std::move(ff);
            st.pointZone = std::move(pz);
            std::vector<label> changedFaces;
            for (label f = 0; f < mesh.nFaces(); ++f)
                if (changed[static_cast<std::size_t>(f)]) changedFaces.push_back(f);
            updateIntersections(changedFaces);
            std::cout << "Refined mesh in = " << timer.increment() << " s\n";
            printMeshInfo("After refinement " + msg);
        };
        auto refineStop = [&](label n, bool stop, const char* what) {
            std::cout << "Determined cells to refine in = " << timer.increment() << " s\n";
            std::cout << "Selected for " << what << " : " << n << " cells (out of " << mesh.nCells << ")\n";
            if (stop) {
                std::cout << "Stopping refining since too few cells selected.\n\n";
                return true;
            }
            return false;
        };

        // ------------------------------------------------ gap refinement
        // (meshRefinementGapRefine): shells and surfaces with gapLevel
        // (nGapCells minLevel maxLevel) and gapMode.
        const label kLabelMin = std::numeric_limits<label>::min();
        // max(shells.maxGapLevel()) / max(surfaces.maxGapLevel()) (labelMin
        // for an empty list).
        label shellMaxGap = kLabelMin, surfMaxGap = kLabelMin;
        for (const Shell& sh : shells) shellMaxGap = std::max(shellMaxGap, sh.gap[2]);
        for (const RefSurface& rs : surfaces) {
            label m = 0;
            for (const RefRegion& rr : rs.regions) m = std::max(m, rr.gap[2]);
            surfMaxGap = std::max(surfMaxGap, m);
        }
        const double gapPlanarCos = std::cos(planarAngle * 3.14159265358979323846 / 180.0);
        auto globalRegionOf = [&](label si, const LineHit& h) {
            const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
            return rs.firstRegion + hitRegion(shapes[static_cast<std::size_t>(rs.geom)], h);
        };
        auto regionAt = [&](label gr) -> const RefRegion& {
            for (const RefSurface& rs : surfaces)
                if (gr >= rs.firstRegion && gr < rs.firstRegion + static_cast<label>(rs.regions.size()))
                    return rs.regions[static_cast<std::size_t>(gr - rs.firstRegion)];
            fatal("internal: global region out of range");
        };
        // shellSurfaces::findHigherGapLevel (region 0 of each shell).
        auto findHigherGapLevel = [&](const std::vector<Vec3>& pts, const std::vector<label>& ptLevel,
                                      std::vector<GapInfo>& info, std::vector<int>& mode) {
            info.assign(pts.size(), GapInfo{0, 0, 0});
            mode.assign(pts.size(), GAP_MIXED);
            for (const Shell& sh : shells) {
                if (sh.gap[2] == 0) continue;
                const Shape& shape = shapes[static_cast<std::size_t>(sh.geom)];
                for (std::size_t i = 0; i < pts.size(); ++i) {
                    if (!(ptLevel[i] >= sh.gap[1] && ptLevel[i] < sh.gap[2])) continue;
                    const bool isInside = shape.inside(pts[i]);
                    if (((sh.inside && isInside) || (!sh.inside && !isInside)) && sh.gap[2] > info[i][2]) {
                        info[i] = sh.gap;
                        mode[i] = sh.gapMode;
                    }
                }
            }
        };
        // meshRefinement::mergeGapInfo
        auto mergeGapInfo = [](const GapInfo& shellInfo, int shellMode, const GapInfo& surfInfo, int surfMode,
                               GapInfo& info, int& mode) {
            if (surfInfo[0] == 0) {
                info = shellInfo;
                mode = shellMode;
            } else {
                info = surfInfo;
                mode = surfMode;
            }
        };
        struct Rays {
            std::vector<Vec3> start, end, start2, end2;
            std::vector<double> gapSize, gapSize2;
        };
        // meshRefinement::generateRays (surface-normal rays only).
        auto generateRays1 = [&](const Vec3& nearPoint, const Vec3& n, const GapInfo& gi, int mode, label cLevel,
                                 std::vector<Vec3>& start, std::vector<Vec3>& end) {
            const std::size_t nOld = start.size();
            if (cLevel >= gi[1] && cLevel < gi[2] && gi[0] > 0) {
                const double cellSize = hex.level0Edge() / std::pow(2.0, cLevel);
                const double nearGap = gi[0] * cellSize;
                if (mode == GAP_OUTSIDE) {
                    start.push_back(nearPoint + 1e-6 * n);
                    end.push_back(nearPoint + nearGap * n);
                } else if (mode == GAP_INSIDE) {
                    start.push_back(nearPoint - 1e-6 * n);
                    end.push_back(nearPoint - nearGap * n);
                } else if (mode == GAP_MIXED) {
                    start.push_back(nearPoint + 1e-6 * n);
                    end.push_back(nearPoint + nearGap * n);
                    start.push_back(nearPoint - 1e-6 * n);
                    end.push_back(nearPoint - nearGap * n);
                }
            }
            return static_cast<label>(start.size() - nOld);
        };
        // meshRefinement::generateRays (pairs of opposite rays).
        auto generateRays2 = [&](bool useSurfaceNormal, const Vec3& nearPoint, const Vec3& nearNormal,
                                 const GapInfo& gi, int mode, const Vec3& cc, label cLevel, Rays& r) {
            const std::size_t nOld = r.start.size();
            if (cLevel >= gi[1] && cLevel < gi[2] && gi[0] > 0) {
                const double cellSize = hex.level0Edge() / std::pow(2.0, cLevel);
                const double nearGap = gi[0] * cellSize;
                const Vec3 v = cc - nearPoint;
                const double magV = std::sqrt(dotV(v, v));
                auto add = [&](const Vec3& s1, const Vec3& e1, double g1, const Vec3& s2, const Vec3& e2, double g2) {
                    r.start.push_back(s1);
                    r.end.push_back(e1);
                    r.gapSize.push_back(g1);
                    r.start2.push_back(s2);
                    r.end2.push_back(e2);
                    r.gapSize2.push_back(g2);
                };
                if (useSurfaceNormal || magV < 0.5 * cellSize) {
                    const Vec3& n = nearNormal;
                    if (mode == GAP_OUTSIDE) {
                        add(nearPoint + 1e-6 * n, nearPoint + nearGap * n, nearGap, nearPoint + 1e-6 * n,
                            nearPoint - 1e-6 * n, nearGap);
                    } else if (mode == GAP_INSIDE) {
                        add(nearPoint - 1e-6 * n, nearPoint - nearGap * n, nearGap, nearPoint - 1e-6 * n,
                            nearPoint + 1e-6 * n, nearGap);
                    } else if (mode == GAP_MIXED) {
                        add(nearPoint + 1e-6 * n, nearPoint + nearGap * n, nearGap, nearPoint + 1e-6 * n,
                            nearPoint - 1e-6 * n, nearGap);
                        add(nearPoint - 1e-6 * n, nearPoint - nearGap * n, nearGap, nearPoint - 1e-6 * n,
                            nearPoint + 1e-6 * n, nearGap);
                    }
                } else {
                    const double s0 = dotV(v, nearNormal);
                    const double kSmall = fk::small();
                    if (mode == GAP_MIXED || (mode == GAP_OUTSIDE && s0 > kSmall) ||
                        (mode == GAP_INSIDE && s0 < -kSmall)) {
                        const Vec3 n = v / (magV + fk::rootVSmall());
                        Vec3 e2{1, 0, 0};
                        const double s = dotV(e2, n);
                        if (std::abs(s) < 0.9) {
                            e2 = e2 - s * n;
                        } else {
                            e2 = Vec3{0, 1, 0};
                            e2 = e2 - dotV(e2, n) * n;
                        }
                        e2 = e2 / std::sqrt(dotV(e2, e2));
                        const Vec3 e3 = crossV(n, e2);
                        add(cc, cc + nearGap * n, nearGap, cc, cc - nearGap * n, nearGap);
                        add(cc, cc + nearGap * e2, nearGap, cc, cc - nearGap * e2, nearGap);
                        add(cc, cc + nearGap * e3, nearGap, cc, cc - nearGap * e3, nearGap);
                    }
                }
            }
            return static_cast<label>(r.start.size() - nOld);
        };
        // refinementSurfaces::findNearestIntersection(start, end, surface,
        // hit, normal): every surface in turn on the segment shortened to
        // the nearest hit so far.
        struct GapHit {
            label surf = -1;
            LineHit hit;
            Vec3 normal{0, 0, 0};
        };
        auto nearestSurfaceHit = [&](const Vec3& start, const Vec3& end) {
            GapHit out;
            Vec3 nearest = end;
            for (std::size_t si = 0; si < surfaces.size(); ++si) {
                const Shape& sh = shapes[static_cast<std::size_t>(surfaces[si].geom)];
                const LineHit h = lineAny(sh, start, nearest);
                if (!h.hit) continue;
                out.surf = static_cast<label>(si);
                out.hit = h;
                out.normal = hitNormal(sh, h);
                nearest = h.p;
            }
            return out;
        };
        // meshRefinement::markSurfaceGapRefinement: surface-intersected
        // cells inside gap shells whose rays find an opposite surface.
        auto markSurfaceGapRefinement = [&](const MeshGeometry& g, const std::vector<label>& neiLevel,
                                            const std::vector<Vec3>& neiCc, std::vector<char>& refine) {
            label nNew = 0;
            if (shellMaxGap <= 0) return nNew;
            const auto& cl = curCellLevel();
            const label nInt = mesh.nInternalFaces();
            std::vector<label> testFaces;  // getRefineCandidateFaces
            for (label f = 0; f < mesh.nFaces(); ++f) {
                if (surfaceIndex[static_cast<std::size_t>(f)] == -1) continue;
                const label own = mesh.owner[static_cast<std::size_t>(f)];
                if (f < nInt) {
                    const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                    if (!refine[static_cast<std::size_t>(own)] || !refine[static_cast<std::size_t>(nei)])
                        testFaces.push_back(f);
                } else if (!refine[static_cast<std::size_t>(own)]) {
                    testFaces.push_back(f);
                }
            }
            std::vector<Vec3> start, end;
            std::vector<label> minLevel;
            cellCellRays(g, neiLevel, neiCc, testFaces, start, end, minLevel);
            std::vector<label> cellToCompact(static_cast<std::size_t>(mesh.nCells), -1),
                bFaceToCompact(static_cast<std::size_t>(mesh.nFaces() - nInt), -1);
            std::vector<Vec3> compactCc;
            std::vector<label> compactLevel;
            for (label f : testFaces) {
                const label own = mesh.owner[static_cast<std::size_t>(f)];
                if (cellToCompact[static_cast<std::size_t>(own)] == -1) {
                    cellToCompact[static_cast<std::size_t>(own)] = static_cast<label>(compactCc.size());
                    compactCc.push_back(g.cellCentres[static_cast<std::size_t>(own)]);
                    compactLevel.push_back(cl[static_cast<std::size_t>(own)]);
                }
                if (f < nInt) {
                    const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                    if (cellToCompact[static_cast<std::size_t>(nei)] == -1) {
                        cellToCompact[static_cast<std::size_t>(nei)] = static_cast<label>(compactCc.size());
                        compactCc.push_back(g.cellCentres[static_cast<std::size_t>(nei)]);
                        compactLevel.push_back(cl[static_cast<std::size_t>(nei)]);
                    }
                } else {
                    const std::size_t b = static_cast<std::size_t>(f - nInt);
                    if (bFaceToCompact[b] == -1) {
                        bFaceToCompact[b] = static_cast<label>(compactCc.size());
                        compactCc.push_back(neiCc[b]);
                        compactLevel.push_back(neiLevel[b]);
                    }
                }
            }
            std::vector<GapInfo> shellInfo;
            std::vector<int> shellMode;
            findHigherGapLevel(compactCc, compactLevel, shellInfo, shellMode);
            Rays r;
            std::vector<label> cellMap;
            for (std::size_t i = 0; i < testFaces.size(); ++i) {
                const GapHit h1 = nearestSurfaceHit(start[i], end[i]);
                if (h1.surf == -1) continue;
                const RefRegion& reg = regionAt(globalRegionOf(h1.surf, h1.hit));
                const label f = testFaces[i];
                const Vec3& surfPt = h1.hit.p;
                auto tryCell = [&](label compactI, const Vec3& cc, label cLevel, label mapCell) {
                    if (compactI == -1 || shellInfo[static_cast<std::size_t>(compactI)][2] <= 0) return;
                    GapInfo gi;
                    int gm;
                    mergeGapInfo(shellInfo[static_cast<std::size_t>(compactI)],
                                 shellMode[static_cast<std::size_t>(compactI)], reg.gap, reg.gapMode, gi, gm);
                    const label nRays = generateRays2(false, surfPt, h1.normal, gi, gm,
                                                      surfPt + dotV(cc - surfPt, h1.normal) * h1.normal, cLevel, r);
                    for (label j = 0; j < nRays; ++j) cellMap.push_back(mapCell);
                };
                const label own = mesh.owner[static_cast<std::size_t>(f)];
                tryCell(cellToCompact[static_cast<std::size_t>(own)], g.cellCentres[static_cast<std::size_t>(own)],
                        cl[static_cast<std::size_t>(own)], own);
                if (f < nInt) {
                    const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                    tryCell(cellToCompact[static_cast<std::size_t>(nei)], g.cellCentres[static_cast<std::size_t>(nei)],
                            cl[static_cast<std::size_t>(nei)], nei);
                } else {
                    const std::size_t b = static_cast<std::size_t>(f - nInt);
                    tryCell(bFaceToCompact[b], neiCc[b], neiLevel[b], -1);
                }
            }
            std::cout << "Shooting " << r.start.size() << " rays from " << testFaces.size() << " intersected faces\n";
            for (std::size_t i = 0; i < r.start.size(); ++i) {
                const GapHit a = nearestSurfaceHit(r.start[i], r.end[i]);
                const GapHit b = nearestSurfaceHit(r.start2[i], r.end2[i]);
                if (a.surf == -1 || b.surf == -1) continue;
                const label c = cellMap[i];
                const Vec3 d = a.hit.p - b.hit.p;
                if (c != -1 && std::abs(dotV(a.normal, b.normal)) > gapPlanarCos &&
                    dotV(d, d) < r.gapSize[i] * r.gapSize[i]) {
                    if (!refine[static_cast<std::size_t>(c)]) {
                        refine[static_cast<std::size_t>(c)] = 1;
                        ++nNew;
                    }
                }
            }
            return nNew;
        };
        // treeDataCell findInside: the lowest-numbered cell holding p.
        auto findInsideCell = [&](const MeshGeometry& g, const std::vector<std::vector<label> >& cellsF,
                                  const std::vector<label>& basePts, const Vec3& p) {
            for (label c = 0; c < mesh.nCells; ++c) {
                // bounding box prefilter
                bool inBb = true;
                Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (label f : cellsF[static_cast<std::size_t>(c)])
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        const Vec3& q = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                        lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                        hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                    }
                inBb = p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y && p.z >= lo.z && p.z <= hi.z;
                if (inBb && quality::pointInCellTets(mesh, g, cellsF, basePts, c, p)) return c;
            }
            return label(-1);
        };
        // meshRefinement::markSmallFeatureRefinement: cells holding a
        // triangle centre whose rays along the normal find a surface.
        auto markSmallFeatureRefinement = [&](std::vector<char>& refine) {
            label nRefine = 0;
            if (shellMaxGap <= 0) return nRefine;
            const MeshGeometry g = computeGeometry(mesh);
            const auto cellsF = quality::cellFaces(mesh);
            const auto basePts = quality::faceBasePoints(mesh, g);
            const auto& cl = curCellLevel();
            for (std::size_t si = 0; si < surfaces.size(); ++si) {
                const RefSurface& rs = surfaces[si];
                const Shape& sh = shapes[static_cast<std::size_t>(rs.geom)];
                if (sh.type != "triSurface") io::refuse(kTool, "gap refinement with analytic refinement surfaces");
                const std::size_t nT = sh.tf.size();
                std::vector<Vec3> ctrs(nT), normal(nT);
                std::vector<label> region(nT);
                for (std::size_t t = 0; t < nT; ++t) {
                    const Vec3& a = sh.tp[static_cast<std::size_t>(sh.tf[t][0])];
                    const Vec3& b = sh.tp[static_cast<std::size_t>(sh.tf[t][1])];
                    const Vec3& c = sh.tp[static_cast<std::size_t>(sh.tf[t][2])];
                    ctrs[t] = (1.0 / 3.0) * (a + b + c);
                    double r2 = 0;
                    for (const Vec3* q : {&a, &b, &c}) {
                        const Vec3 d = ctrs[t] - *q;
                        r2 = std::max(r2, dotV(d, d));
                    }
                    r2 += fk::small() * fk::small();
                    const LineHit h = nearestOnShape(sh, ctrs[t], r2);
                    if (!h.hit) fatal("markSmallFeatureRefinement: no nearest for a triangle centre");
                    region[t] = hitRegion(sh, h);
                    normal[t] = hitNormal(sh, h);
                }
                std::vector<GapInfo> shellInfo;
                std::vector<int> shellMode;
                findHigherGapLevel(ctrs, std::vector<label>(nT, 0), shellInfo, shellMode);
                std::vector<label> map, cellMap;
                std::vector<Vec3> rayStart, rayEnd;
                label nTestCells = 0;
                for (std::size_t t = 0; t < nT; ++t) {
                    if (shellInfo[t][2] <= 0) continue;
                    const RefRegion& reg = rs.regions[static_cast<std::size_t>(region[t])];
                    GapInfo gi;
                    int gm;
                    mergeGapInfo(shellInfo[t], shellMode[t], reg.gap, reg.gapMode, gi, gm);
                    const label c = findInsideCell(g, cellsF, basePts, ctrs[t]);
                    if (c == -1 || refine[static_cast<std::size_t>(c)]) continue;
                    const label nRays =
                        generateRays1(ctrs[t], normal[t], gi, gm, cl[static_cast<std::size_t>(c)], rayStart, rayEnd);
                    if (nRays > 0) {
                        ++nTestCells;
                        for (label j = 0; j < nRays; ++j) {
                            cellMap.push_back(c);
                            map.push_back(static_cast<label>(t));
                        }
                    }
                }
                std::cout << "Selected " << nTestCells << " cells containing triangle centres out of " << mesh.nCells
                          << "\n";
                for (std::size_t i = 0; i < rayStart.size(); ++i) {
                    const GapHit h = nearestSurfaceHit(rayStart[i], rayEnd[i]);
                    if (h.surf == -1) continue;
                    if (std::abs(dotV(normal[static_cast<std::size_t>(map[i])], h.normal)) > gapPlanarCos) {
                        const label c = cellMap[i];
                        if (!refine[static_cast<std::size_t>(c)]) {
                            refine[static_cast<std::size_t>(c)] = 1;
                            ++nRefine;
                        }
                    }
                }
                std::cout << "For surface " << sh.ioName << " found " << nRefine << " cells in small gaps\n";
            }
            return nRefine;
        };

        // meshRefinement::markInternalGapRefinement: unmarked cells in gap
        // shells, rays from the nearest surface; the detected gap size
        // (optionally spread by a transportData wave) against the wanted
        // number of cells across.
        auto markInternalGapRefinement = [&](bool spreadGapSize, std::vector<char>& refine) {
            label nNew = 0;
            if (shellMaxGap <= 0) return nNew;
            const MeshGeometry g = computeGeometry(mesh);
            const auto& cl = curCellLevel();
            const double edge0Len = hex.level0Edge();
            // selectGapCandidates
            std::vector<label> cellMap;
            for (label c = 0; c < mesh.nCells; ++c)
                if (!refine[static_cast<std::size_t>(c)]) cellMap.push_back(c);
            std::cout << "Selected " << cellMap.size() << " unmarked cells out of " << mesh.nCells << "\n";
            std::vector<GapInfo> shellInfo;
            std::vector<int> shellMode;
            {
                std::vector<Vec3> pts;
                std::vector<label> lv;
                for (label c : cellMap) {
                    pts.push_back(g.cellCentres[static_cast<std::size_t>(c)]);
                    lv.push_back(cl[static_cast<std::size_t>(c)]);
                }
                findHigherGapLevel(pts, lv, shellInfo, shellMode);
                std::vector<label> cm;
                std::vector<GapInfo> si;
                std::vector<int> sm;
                for (std::size_t i = 0; i < shellInfo.size(); ++i) {
                    if (shellInfo[i][2] <= 0) continue;
                    cm.push_back(cellMap[i]);
                    si.push_back(shellInfo[i]);
                    sm.push_back(shellMode[i]);
                }
                std::cout << "Selected " << cm.size() << " cells inside gap shells out of " << mesh.nCells << "\n";
                cellMap = std::move(cm);
                shellInfo = std::move(si);
                shellMode = std::move(sm);
            }
            std::vector<label> numGapCells(static_cast<std::size_t>(mesh.nCells), -1);
            std::vector<double> detected(static_cast<std::size_t>(mesh.nCells), fk::great());
            Rays r;
            std::vector<label> rayCell;
            label nTestCells = 0;
            for (std::size_t i = 0; i < cellMap.size(); ++i) {
                const label c = cellMap[i];
                const Vec3& cc = g.cellCentres[static_cast<std::size_t>(c)];
                const double cellSize = edge0Len / std::pow(2.0, cl[static_cast<std::size_t>(c)]);
                const double gs = shellInfo[i][0] * cellSize;
                // refinementSurfaces::findNearestRegion over all surfaces
                double minDistSqr = gs * gs;
                label nearSurf = -1;
                LineHit nearHit;
                for (std::size_t si = 0; si < surfaces.size(); ++si) {
                    const LineHit h =
                        nearestOnShape(shapes[static_cast<std::size_t>(surfaces[si].geom)], cc, minDistSqr);
                    if (!h.hit) continue;
                    nearSurf = static_cast<label>(si);
                    nearHit = h;
                    const Vec3 d = h.p - cc;
                    minDistSqr = dotV(d, d);
                }
                if (nearSurf == -1) continue;
                const Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(nearSurf)].geom)];
                const RefRegion& reg = regionAt(globalRegionOf(nearSurf, nearHit));
                GapInfo gi;
                int gm;
                mergeGapInfo(shellInfo[i], shellMode[i], reg.gap, reg.gapMode, gi, gm);
                const label cLevel = cl[static_cast<std::size_t>(c)];
                if (cLevel >= gi[1] && cLevel < gi[2])
                    numGapCells[static_cast<std::size_t>(c)] =
                        std::max(numGapCells[static_cast<std::size_t>(c)], gi[0]);
                const label nRays = generateRays2(false, nearHit.p, hitNormal(sh, nearHit), gi, gm, cc, cLevel, r);
                if (nRays > 0) {
                    ++nTestCells;
                    for (label j = 0; j < nRays; ++j) rayCell.push_back(c);
                }
            }
            std::cout << "Selected " << nTestCells << " cells for testing out of " << mesh.nCells << "\n";
            for (std::size_t i = 0; i < r.start.size(); ++i) {
                const GapHit a = nearestSurfaceHit(r.start[i], r.end[i]);
                const GapHit b = nearestSurfaceHit(r.start2[i], r.end2[i]);
                if (a.surf == -1 || b.surf == -1) continue;
                const label c = rayCell[i];
                const Vec3 d = a.hit.p - b.hit.p;
                const double d2 = dotV(d, d);
                if (std::abs(dotV(a.normal, b.normal)) > gapPlanarCos && d2 < r.gapSize[i] * r.gapSize[i])
                    detected[static_cast<std::size_t>(c)] =
                        std::min(detected[static_cast<std::size_t>(c)], std::sqrt(d2));
            }
            if (spreadGapSize) {
                // FaceCellWave<transportData>: (origin, gapSize, distSqr),
                // blocked at surface-intersected faces.
                struct TD {
                    Vec3 origin{1e300, 1e300, 1e300};
                    double data = 0, distSqr = 0;
                    bool valid() const { return !(origin.x == 1e300 && origin.y == 1e300 && origin.z == 1e300); }
                };
                const label nInt = mesh.nInternalFaces();
                std::vector<label> seeds;
                std::vector<TD> seedInfo;
                for (label f = 0; f < nInt; ++f) {
                    const double m =
                        std::min(detected[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])],
                                 detected[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]);
                    if (m < fk::great()) {
                        seeds.push_back(f);
                        seedInfo.push_back(TD{g.faceCentres[static_cast<std::size_t>(f)], m, 0.0});
                    }
                }
                for (label f = nInt; f < mesh.nFaces(); ++f) {
                    const double m = detected[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    if (m < fk::great()) {
                        seeds.push_back(f);
                        seedInfo.push_back(TD{g.faceCentres[static_cast<std::size_t>(f)], m, 0.0});
                    }
                }
                std::cout << "Selected " << seeds.size() << " faces for spreading gap size out of " << mesh.nFaces()
                          << "\n";
                auto update = [](const Vec3& pt, const TD& w2, TD& info) {
                    const Vec3 dd = pt - w2.origin;
                    const double dist2 = dotV(dd, dd);
                    if (info.valid()) {
                        const double diff = info.distSqr - dist2;
                        if (diff < 0) return false;
                        if (diff < fk::small() || (info.distSqr > fk::small() && diff / info.distSqr < 0.01))
                            return false;
                    }
                    info.distSqr = dist2;
                    info.origin = w2.origin;
                    info.data = w2.data;
                    if (info.distSqr > (0.25 * info.data) * (0.25 * info.data)) return false;
                    return true;
                };
                std::vector<TD> faceData(static_cast<std::size_t>(mesh.nFaces())),
                    cellData(static_cast<std::size_t>(mesh.nCells));
                const auto cellsF = quality::cellFaces(mesh);
                faceCellWave(
                    mesh, cellsF, seeds, seedInfo, faceData, cellData, mesh.nCells + 1,
                    [&](label c, label f, const TD& nb, TD& info) {
                        if (surfaceIndex[static_cast<std::size_t>(f)] != -1) return false;
                        return update(g.cellCentres[static_cast<std::size_t>(c)], nb, info);
                    },
                    [&](label f, label, const TD& nb, TD& info) {
                        if (surfaceIndex[static_cast<std::size_t>(f)] != -1) return false;
                        return update(g.faceCentres[static_cast<std::size_t>(f)], nb, info);
                    },
                    [](const TD& a, const TD& b) {
                        return a.origin.x == b.origin.x && a.origin.y == b.origin.y && a.origin.z == b.origin.z;
                    });
                for (label c : rayCell) {
                    const TD& cd = cellData[static_cast<std::size_t>(c)];
                    if (cd.valid() && numGapCells[static_cast<std::size_t>(c)] != -1)
                        detected[static_cast<std::size_t>(c)] =
                            std::min(detected[static_cast<std::size_t>(c)], cd.data);
                }
            }
            for (label c : rayCell) {
                if (numGapCells[static_cast<std::size_t>(c)] == -1) continue;
                const double cellSize = edge0Len / std::pow(2.0, cl[static_cast<std::size_t>(c)]);
                const double needed = numGapCells[static_cast<std::size_t>(c)] * cellSize;
                if (needed > detected[static_cast<std::size_t>(c)] && !refine[static_cast<std::size_t>(c)]) {
                    refine[static_cast<std::size_t>(c)] = 1;
                    ++nNew;
                }
            }
            return nNew;
        };

        // Feature refinement (snappyRefineDriver::featureEdgeRefine,
        // meshRefinement::markFeatureCellLevel): particles tracked from
        // locationInMesh to the feature points with other than two edges
        // (and the first point of each closed loop), then along the feature
        // edges; the cells they pass get the feature level.
        if (wantRefine) {
            if (!features.empty()) {
                for (label iter = 0; iter < 100; ++iter) {
                    std::cout << "\nFeature refinement iteration " << iter << "\n------------------------------\n\n";
                    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                    if (mesh.nCells >= maxGlobalCells) {
                        std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells << ".\n";
                    } else {
                        const MeshGeometry g = computeGeometry(mesh);
                        const lagrangian::TrackMesh tm(mesh, g);
                        const lagrangian::TrackMeshView view = tm.hostView();
                        struct Tp {
                            lagrangian::TrackState st;
                            Vec3 start{}, end{};
                            label level = 0, i = 0, j = 0, k = -1;
                            // OpenFOAM 13: progress counters and the
                            // fraction of the edge still to go.
                            double behind = 0, fraction = 1;
                            label nBehind = 0;
                        };
                        std::vector<label> maxFeatureLevel(static_cast<std::size_t>(mesh.nCells), -1);
                        const auto& cl = hex.cellLevel();
                        // OpenFOAM 13 trackedParticle::move (tracking13.hpp): the
                        // remaining fraction of the edge scales each track to a
                        // face; false when it stops on the boundary.
                        auto move13 = [&](Tp& p) {
                            tracking13::Particle q{p.st, p.behind, p.nBehind};
                            bool keep = true, ok = true;
                            while (keep) {
                                label& ml = maxFeatureLevel[static_cast<std::size_t>(q.st.cell)];
                                ml = std::max(ml, p.level);
                                const Vec3 sv = p.end - p.start;
                                double r = 0;
                                const bool onF = tracking13::toFace(
                                    view, q, Vec3{p.fraction * sv.x, p.fraction * sv.y, p.fraction * sv.z}, 0, r, ok);
                                if (!ok) io::refuse(kTool, "feature edges the particle tracking cannot follow");
                                p.fraction *= r;
                                if (!onF) break;
                                if (q.st.face < view.nInternalFaces)
                                    lagrangian::changeCell(view, q.st);
                                else
                                    keep = false;
                            }
                            p.st = q.st;
                            p.behind = q.stepFractionBehind;
                            p.nBehind = q.nTracksBehind;
                            return keep;
                        };
                        // v1912 trackedParticle::move: false when it stops on the
                        // boundary.
                        auto move = [&](Tp& p) {
                            if (of13Mode()) return move13(p);
                            p.st.stepFraction = 0;
                            bool keep = true;
                            while (keep && p.st.stepFraction < 1) {
                                label& ml = maxFeatureLevel[static_cast<std::size_t>(p.st.cell)];
                                ml = std::max(ml, p.level);
                                const double f = 1 - p.st.stepFraction;
                                const Vec3 sv = p.end - p.start;
                                bool ok = true;
                                lagrangian::trackToFace(view, p.st, Vec3{f * sv.x, f * sv.y, f * sv.z}, f, ok);
                                if (!ok) io::refuse(kTool, "feature edges the particle tracking cannot follow");
                                if (lagrangian::onInternalFace(view, p.st))
                                    lagrangian::changeCell(view, p.st);
                                else if (lagrangian::onBoundaryFace(view, p.st))
                                    keep = false;
                            }
                            return keep;
                        };
                        auto moveCloud = [&](std::vector<Tp>& cloud) {
                            std::vector<Tp> kept;
                            for (Tp& p : cloud)
                                if (move(p)) kept.push_back(p);
                            cloud.swap(kept);
                        };
                        std::vector<Tp> startCloud;
                        for (const Vec3& location : locations) {
                            const label celli = tm.findCell(location);
                            if (celli != -1) {
                                lagrangian::TrackState st0;
                                if (of13Mode()) {
                                    tracking13::Particle q;
                                    q.st.stepFraction = 1;
                                    bool ok = true;
                                    tracking13::locate(tm, view, location, celli, q, ok);
                                    if (!ok) io::refuse(kTool, "feature edges the particle tracking cannot follow");
                                    st0 = q.st;
                                } else {
                                    st0 = lagrangian::locateFromCellCentre(tm, view, location, celli);
                                }
                                for (std::size_t fi = 0; fi < features.size(); ++fi) {
                                    const Feature& ft = features[fi];
                                    std::vector<label> edgeRegion(ft.edges.size(), -1);
                                    label nRegions = 0;
                                    for (std::size_t e0 = 0; e0 < ft.edges.size(); ++e0) {
                                        if (edgeRegion[e0] != -1) continue;
                                        edgeRegion[e0] = nRegions;
                                        std::vector<label> visit{static_cast<label>(e0)};
                                        while (!visit.empty()) {
                                            std::vector<label> next;
                                            for (label e : visit)
                                                for (label v : ft.edges[static_cast<std::size_t>(e)])
                                                    for (label ne : ft.pointEdges[static_cast<std::size_t>(v)])
                                                        if (edgeRegion[static_cast<std::size_t>(ne)] == -1) {
                                                            edgeRegion[static_cast<std::size_t>(ne)] = nRegions;
                                                            next.push_back(ne);
                                                        }
                                            visit.swap(next);
                                        }
                                        ++nRegions;
                                    }
                                    std::vector<char> regionVisited(static_cast<std::size_t>(nRegions), 0);
                                    auto seed = [&](label pointi) {
                                        Tp p;
                                        p.st = st0;
                                        p.start = of13Mode() ? location : lagrangian::position(view, p.st);
                                        p.end = ft.pts[static_cast<std::size_t>(pointi)];
                                        p.level = ft.levels[0];
                                        p.i = static_cast<label>(fi);
                                        p.j = pointi;
                                        p.k = -1;
                                        startCloud.push_back(p);
                                    };
                                    for (std::size_t q = 0; q < ft.pointEdges.size(); ++q)
                                        if (ft.pointEdges[q].size() != 2) {
                                            seed(static_cast<label>(q));
                                            if (!ft.pointEdges[q].empty())
                                                regionVisited[static_cast<std::size_t>(
                                                    edgeRegion[static_cast<std::size_t>(ft.pointEdges[q][0])])] = 1;
                                        }
                                    for (std::size_t e = 0; e < ft.edges.size(); ++e) {
                                        char& rv = regionVisited[static_cast<std::size_t>(edgeRegion[e])];
                                        if (!rv) {
                                            rv = 1;
                                            seed(ft.edges[e][0]);
                                        }
                                    }
                                }
                            }
                        }
                        std::vector<std::vector<char> > edgeVisited(features.size());
                        for (std::size_t fi = 0; fi < features.size(); ++fi)
                            edgeVisited[fi].assign(features[fi].edges.size(), 0);
                        moveCloud(startCloud);
                        std::fill(maxFeatureLevel.begin(), maxFeatureLevel.end(), -1);
                        std::vector<Tp> cloud;
                        for (const Tp& sp : startCloud) {
                            const Feature& ft = features[static_cast<std::size_t>(sp.i)];
                            for (label e : ft.pointEdges[static_cast<std::size_t>(sp.j)]) {
                                char& ev = edgeVisited[static_cast<std::size_t>(sp.i)][static_cast<std::size_t>(e)];
                                if (ev) continue;
                                ev = 1;
                                const auto& ed = ft.edges[static_cast<std::size_t>(e)];
                                const label other = ed[0] == sp.j ? ed[1] : ed[0];
                                Tp p = sp;
                                p.start = lagrangian::position(view, p.st);
                                p.end = ft.pts[static_cast<std::size_t>(other)];
                                p.j = other;
                                p.k = e;
                                p.fraction = 1;
                                cloud.push_back(p);
                            }
                        }
                        while (true) {
                            moveCloud(cloud);
                            std::vector<Tp> kept;
                            for (Tp& p : cloud) {
                                const Feature& ft = features[static_cast<std::size_t>(p.i)];
                                bool keepP = false;
                                for (label e : ft.pointEdges[static_cast<std::size_t>(p.j)]) {
                                    char& ev = edgeVisited[static_cast<std::size_t>(p.i)][static_cast<std::size_t>(e)];
                                    if (ev) continue;
                                    ev = 1;
                                    const auto& ed = ft.edges[static_cast<std::size_t>(e)];
                                    const label other = ed[0] == p.j ? ed[1] : ed[0];
                                    p.start = lagrangian::position(view, p.st);
                                    p.end = ft.pts[static_cast<std::size_t>(other)];
                                    p.j = other;
                                    p.k = e;
                                    p.fraction = 1;
                                    keepP = true;
                                    break;
                                }
                                if (keepP) kept.push_back(p);
                            }
                            cloud.swap(kept);
                            if (cloud.empty()) break;
                        }
                        label nFeat = 0;
                        for (label c = 0; c < mesh.nCells; ++c)
                            if (maxFeatureLevel[static_cast<std::size_t>(c)] > cl[static_cast<std::size_t>(c)]) {
                                flags[static_cast<std::size_t>(c)] = 1;
                                ++nFeat;
                            }
                        std::cout << "Marked for refinement due to explicit features             : " << nFeat
                                  << " cells.\n";
                    }
                    unmarkLimitShells(flags);
                    hex.consistentRefinement(flags);
                    std::vector<label> toRefine;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                    const label n = static_cast<label>(toRefine.size());
                    if (refineStop(n, n <= 0, "feature refinement")) break;
                    refineCells(toRefine, "feature refinement iteration " + std::to_string(iter));
                }
            }

            // Surface refinement (snappyRefineDriver::surfaceOnlyRefine).
            auto surfaceOnlyRefine = [&](label maxIter) {
                bool curvatureOn = false;
                for (const RefSurface& rs : surfaces)
                    for (const RefRegion& rr : rs.regions) curvatureOn = curvatureOn || rr.minLevel != rr.maxLevel;
                const double featAngle = refineDict.get<double>("resolveFeatureAngle");
                if (featAngle < 0 || featAngle > 180) curvatureOn = false;
                const double curvature = std::cos(featAngle * 3.14159265358979323846 / 180.0);
                label overallMaxLevel = 0;
                for (const RefSurface& rs : surfaces)
                    for (const RefRegion& rr : rs.regions) overallMaxLevel = std::max(overallMaxLevel, rr.maxLevel);
                for (label iter = 0; iter < maxIter; ++iter) {
                    std::cout << "\nSurface refinement iteration " << iter << "\n------------------------------\n\n";
                    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                    if (mesh.nCells >= maxGlobalCells) {
                        std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells << ".\n";
                    } else {
                        // meshRefinement::markSurfaceRefinement
                        const MeshGeometry g = computeGeometry(mesh);
                        std::vector<label> neiLevel, minLevel, hit, hitLevel;
                        std::vector<Vec3> neiCc, start, end;
                        calcNeighbourData(g, neiLevel, neiCc);
                        std::vector<label> testFaces;
                        for (label f = 0; f < mesh.nFaces(); ++f)
                            if (surfaceIndex[static_cast<std::size_t>(f)] != -1) testFaces.push_back(f);
                        cellCellRays(g, neiLevel, neiCc, testFaces, start, end, minLevel);
                        findHigherIntersection(start, end, minLevel, hit, hitLevel);
                        const auto& cl = hex.cellLevel();
                        label nSurf = 0;
                        for (std::size_t i = 0; i < testFaces.size(); ++i) {
                            if (hit[i] == -1) continue;
                            const label f = testFaces[i];
                            const label own = mesh.owner[static_cast<std::size_t>(f)];
                            if (hitLevel[i] > cl[static_cast<std::size_t>(own)] &&
                                !flags[static_cast<std::size_t>(own)]) {
                                flags[static_cast<std::size_t>(own)] = 1;
                                ++nSurf;
                            }
                            if (f < mesh.nInternalFaces()) {
                                const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                                if (hitLevel[i] > cl[static_cast<std::size_t>(nei)] &&
                                    !flags[static_cast<std::size_t>(nei)]) {
                                    flags[static_cast<std::size_t>(nei)] = 1;
                                    ++nSurf;
                                }
                            }
                        }
                        std::cout << "Marked for refinement due to surface intersection          : " << nSurf
                                  << " cells.\n";
                        // Intersected cells only inside gaps.
                        if (gapPlanarCos >= -1 && gapPlanarCos <= 1 && shellMaxGap > 0) {
                            const label nGapSurf = markSurfaceGapRefinement(g, neiLevel, neiCc, flags);
                            std::cout << "Marked for refinement due to surface intersection (at gaps): " << nGapSurf
                                      << " cells.\n";
                        }
                        if (curvatureOn) {
                            // meshRefinement::markSurfaceCurvatureRefinement
                            std::vector<label> cTest;
                            for (label f = 0; f < mesh.nFaces(); ++f) {
                                if (surfaceIndex[static_cast<std::size_t>(f)] == -1) continue;
                                const label own = mesh.owner[static_cast<std::size_t>(f)];
                                if (!flags[static_cast<std::size_t>(own)] ||
                                    (f < mesh.nInternalFaces() &&
                                     !flags[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]))
                                    cTest.push_back(f);
                            }
                            std::vector<Vec3> cs, ce;
                            std::vector<label> cMin;
                            cellCellRays(g, neiLevel, neiCc, cTest, cs, ce, cMin);
                            std::vector<std::vector<Vec3> > cellN(static_cast<std::size_t>(mesh.nCells));
                            std::vector<std::vector<label> > cellL(static_cast<std::size_t>(mesh.nCells));
                            for (std::size_t i = 0; i < cTest.size(); ++i) {
                                std::vector<Vec3> fn;
                                std::vector<label> fl;
                                for (std::size_t si = 0; si < surfaces.size(); ++si) {
                                    const RefSurface& rs = surfaces[si];
                                    const Shape& sh = shapes[static_cast<std::size_t>(rs.geom)];
                                    for (const LineHit& h : lineAll(sh, cs[i], ce[i])) {
                                        const label region = hitRegion(sh, h);
                                        const label maxL = rs.regions[static_cast<std::size_t>(region)].maxLevel;
                                        if (cMin[i] >= 0 && cMin[i] < maxL) {
                                            fn.push_back(hitNormal(sh, h));
                                            fl.push_back(maxL);
                                        }
                                    }
                                }
                                const label f = cTest[i];
                                const label own = mesh.owner[static_cast<std::size_t>(f)];
                                for (std::size_t k = 0; k < fn.size(); ++k) {
                                    if (fl[k] > cl[static_cast<std::size_t>(own)]) {
                                        cellN[static_cast<std::size_t>(own)].push_back(fn[k]);
                                        cellL[static_cast<std::size_t>(own)].push_back(fl[k]);
                                    }
                                    if (f < mesh.nInternalFaces()) {
                                        const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                                        if (fl[k] > cl[static_cast<std::size_t>(nei)]) {
                                            cellN[static_cast<std::size_t>(nei)].push_back(fn[k]);
                                            cellL[static_cast<std::size_t>(nei)].push_back(fl[k]);
                                        }
                                    }
                                }
                            }
                            label nCurv = 0;
                            auto mark = [&](label c) {
                                if (!flags[static_cast<std::size_t>(c)]) {
                                    flags[static_cast<std::size_t>(c)] = 1;
                                    ++nCurv;
                                }
                            };
                            for (label c = 0; c < mesh.nCells; ++c) {
                                const auto& nn = cellN[static_cast<std::size_t>(c)];
                                const auto& ll = cellL[static_cast<std::size_t>(c)];
                                for (std::size_t i = 0; i < nn.size(); ++i)
                                    for (std::size_t j = i + 1; j < nn.size(); ++j)
                                        if (dotV(nn[i], nn[j]) < curvature &&
                                            cl[static_cast<std::size_t>(c)] < std::max(ll[i], ll[j]))
                                            mark(c);
                            }
                            auto countMatches = [](const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
                                std::size_t n = 0;
                                for (const Vec3& x : a)
                                    for (const Vec3& y : b) {
                                        const Vec3 d = x - y;
                                        if (dotV(d, d) < 1e-6) {
                                            ++n;
                                            break;
                                        }
                                    }
                                return n;
                            };
                            for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                                const label own = mesh.owner[static_cast<std::size_t>(f)];
                                const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                                const auto& on = cellN[static_cast<std::size_t>(own)];
                                const auto& nn = cellN[static_cast<std::size_t>(nei)];
                                if (countMatches(on, nn) == on.size() || countMatches(nn, on) == nn.size()) continue;
                                for (std::size_t i = 0; i < on.size(); ++i)
                                    for (std::size_t j = 0; j < nn.size(); ++j)
                                        if (dotV(on[i], nn[j]) < curvature) {
                                            if (cl[static_cast<std::size_t>(own)] <
                                                cellL[static_cast<std::size_t>(own)][i])
                                                mark(own);
                                            if (cl[static_cast<std::size_t>(nei)] <
                                                cellL[static_cast<std::size_t>(nei)][j])
                                                mark(nei);
                                        }
                            }
                            std::cout << "Marked for refinement due to curvature/regions             : " << nCurv
                                      << " cells.\n";
                        }
                    }
                    unmarkLimitShells(flags);
                    hex.consistentRefinement(flags);
                    std::vector<label> toRefine;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                    const label n = static_cast<label>(toRefine.size());
                    if (refineStop(n, n == 0 || (iter >= overallMaxLevel && n <= minRefineCells), "refinement")) break;
                    refineCells(toRefine, "surface refinement iteration " + std::to_string(iter));
                }
            };
            // snappyRefineDriver::smallFeatureRefine
            auto smallFeatureRefine = [&](label maxIter) {
                if (std::max(surfMaxGap, shellMaxGap) <= 0 && !(surfMaxGap > 0 || shellMaxGap > 0)) return;
                for (label iter = 0; iter < maxIter; ++iter) {
                    std::cout << "\nSmall surface feature refinement iteration " << iter
                              << "\n--------------------------------------------\n\n";
                    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                    if (mesh.nCells >= maxGlobalCells) {
                        std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells << ".\n";
                    } else if (gapPlanarCos >= -1 && gapPlanarCos <= 1 && shellMaxGap > 0) {
                        const label nGap = markSmallFeatureRefinement(flags);
                        std::cout << "Marked for refinement due to close opposite surfaces       : " << nGap
                                  << " cells.\n";
                    }
                    unmarkLimitShells(flags);
                    hex.consistentRefinement(flags);
                    std::vector<label> toRefine;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                    const label n = static_cast<label>(toRefine.size());
                    if (refineStop(n, n == 0, "refinement")) break;
                    refineCells(toRefine, "small feature refinement iteration " + std::to_string(iter));
                }
            };
            // Initial automatic gap-level refinement (gaps smaller than the
            // cell size).
            if (surfMaxGap > 0 || shellMaxGap > 0) {
                surfaceOnlyRefine(20);
                smallFeatureRefine(100);
            }
            surfaceOnlyRefine(100);
        }  // wantRefine

        // ------------------------------------------------------------ removal
        // Per global surface region (one per surface) its patch.
        const label defaultPatch = surfaces.empty() ? 0 : surfaces[0].regions[0].patch;
        // Global surface region -> patch.
        std::vector<label> globalToPatch;
        for (const RefSurface& rs : surfaces)
            for (const RefRegion& rr : rs.regions) globalToPatch.push_back(rr.patch);
        auto globalRegion = [&](std::size_t si, const LineHit& h) {
            const Shape& sh = shapes[static_cast<std::size_t>(surfaces[si].geom)];
            return surfaces[si].firstRegion + (hitRegion(sh, h));
        };
        // Applies a mesh change: the engine, the zones and surfaceIndex
        // follow; `changed` (old faces) are retested.
        auto applyChange = [&](const TopoResult& r, const std::vector<label>& changed, bool engine) {
            const PolyMesh old = mesh;
            if (!engine && engineOn) {
                fixedCellLevel = hex.cellLevel();
                fixedPointLevel = hex.pointLevel();
                engineOn = false;
            }
            if (!engineOn) {
                std::vector<label> cl, pl;
                for (label c : r.cellMap) cl.push_back(fixedCellLevel[static_cast<std::size_t>(c)]);
                for (label p : r.pointMap) pl.push_back(fixedPointLevel[static_cast<std::size_t>(p)]);
                fixedCellLevel = std::move(cl);
                fixedPointLevel = std::move(pl);
            }
            if (engine && engineOn) {
                try {
                    hex.removeCells(r.mesh, r.cellMap, r.pointMap, r.faceMap);
                } catch (const std::runtime_error& e) {
                    io::refuse(kTool, std::string("removing these cells (") + e.what() + ")");
                }
            }
            std::vector<label> cz(r.cellMap.size()), fz(r.faceMap.size()), pz(r.pointMap.size()), si(r.faceMap.size());
            std::vector<char> ff(r.faceMap.size());
            for (std::size_t c = 0; c < r.cellMap.size(); ++c)
                cz[c] = st.cellZone[static_cast<std::size_t>(r.cellMap[c])];
            for (std::size_t p = 0; p < r.pointMap.size(); ++p)
                pz[p] = st.pointZone[static_cast<std::size_t>(r.pointMap[p])];
            for (std::size_t f = 0; f < r.faceMap.size(); ++f) {
                const std::size_t o = static_cast<std::size_t>(r.faceMap[f]);
                fz[f] = st.faceZone[o];
                const bool flipped = r.cellMap[static_cast<std::size_t>(r.mesh.owner[f])] != old.owner[o];
                ff[f] = static_cast<char>(st.faceFlip[o] != flipped);
                si[f] = surfaceIndex[o];
            }
            if (!st.faceZoneExtra.empty()) {
                std::vector<std::vector<std::pair<label, char> > > fe(r.faceMap.size());
                for (std::size_t f = 0; f < r.faceMap.size(); ++f) {
                    const std::size_t o = static_cast<std::size_t>(r.faceMap[f]);
                    const bool flipped = r.cellMap[static_cast<std::size_t>(r.mesh.owner[f])] != old.owner[o];
                    for (const auto& [z, fl] : st.faceZoneExtra[o]) fe[f].emplace_back(z, (fl != 0) != flipped);
                }
                st.faceZoneExtra = std::move(fe);
            }
            st.cellZone = std::move(cz);
            st.faceZone = std::move(fz);
            st.faceFlip = std::move(ff);
            st.pointZone = std::move(pz);
            surfaceIndex = std::move(si);
            mesh = r.mesh;
            updateIntersections(changed);
        };
        // meshRefinement::zonify (private): per face the unnamed surface
        // region between its cell centres (findNearestIntersection from both
        // ends: -1 if none), the named surface there (namedSurfaceIndex,
        // posOrientation), and per cell its zone: -1 reachable from
        // locationInMesh, >= 0 a cellZone, -2 unvisited.
        std::vector<label> namedSurfaces, unnamedSurfaces;
        for (std::size_t si = 0; si < surfaces.size(); ++si)
            (surfaces[si].faceZone.empty() ? unnamedSurfaces : namedSurfaces).push_back(static_cast<label>(si));
        const bool allowFreeStandingZoneFaces =
            namedSurfaces.empty() ? true : refineDict.get<bool>("allowFreeStandingZoneFaces");
        auto zonify = [&](std::vector<label>& region1, std::vector<label>& region2, std::vector<label>& cellToZone,
                          std::vector<label>* namedOut = nullptr, std::vector<char>* posOut = nullptr,
                          bool allowFreeStanding = true, label backgroundZoneID = -2, label nErodeCellZones = 0,
                          bool intersectionsOnly = false) {
            // v2412 adds the hole-closure points (only found with
            // locationsOutsideMesh) to a "frozenPoints" pointZone, created
            // empty otherwise.
            const bool v2412Zoning = io::esiVersion() >= 2412 && !io::foundationDialect();
            if (v2412Zoning) {
                if (findZone(st.extras.pointZones, "frozenPoints") < 0) {
                    io::Zone nz;
                    nz.name = "frozenPoints";
                    nz.type = "pointZone";
                    st.extras.pointZones.push_back(nz);
                }
            }
            const label nF = mesh.nFaces(), nInt = mesh.nInternalFaces();
            const std::vector<label> partner = coupledFacePartners(mesh);
            region1.assign(static_cast<std::size_t>(nF), -1);
            region2.assign(static_cast<std::size_t>(nF), -1);
            std::vector<label> namedSurfaceIndex, surfaceToCellZone(surfaces.size(), -1);
            std::vector<char> posOrientation;
            for (label si : namedSurfaces)
                surfaceToCellZone[static_cast<std::size_t>(si)] = surfaces[static_cast<std::size_t>(si)].cellZoneID;
            std::vector<label> testFaces;
            for (label f = 0; f < nF; ++f)
                if (surfaceIndex[static_cast<std::size_t>(f)] != -1) testFaces.push_back(f);
            const MeshGeometry g = computeGeometry(mesh);
            std::vector<label> neiLevel, minLevel;
            std::vector<Vec3> neiCc, start, end;
            calcNeighbourData(g, neiLevel, neiCc);
            cellCellRays(g, neiLevel, neiCc, testFaces, start, end, minLevel);
            // refinementSurfaces::findNearestIntersection over `surfs`.
            struct NearHit {
                label surf = -1;
                LineHit hit;
                label region = -1;
            };
            auto nearestIntersection = [&](const std::vector<label>& surfs, std::size_t i, NearHit& h1, NearHit& h2) {
                h1 = NearHit{};
                Vec3 nearest = end[i];
                for (label si : surfs) {
                    const LineHit h =
                        lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)], start[i],
                                nearest);
                    if (h.hit) {
                        h1.surf = si;
                        h1.hit = h;
                        h1.region = globalRegion(static_cast<std::size_t>(si), h);
                        nearest = h.p;
                    }
                }
                h2 = h1;
                nearest = h1.surf >= 0 ? h1.hit.p : end[i];
                for (label si : surfs) {
                    const LineHit h = lineAny(
                        shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)], end[i], nearest);
                    if (h.hit) {
                        h2.surf = si;
                        h2.hit = h;
                        h2.region = globalRegion(static_cast<std::size_t>(si), h);
                        nearest = h.p;
                    }
                }
            };
            // 1. getIntersections: unnamed surfaces (region per side, only
            // when both ends hit) and named ones (the nearer hit by
            // magSqr of the hit point, as v1912 compares them).
            for (std::size_t i = 0; i < testFaces.size(); ++i) {
                NearHit h1, h2;
                if (!unnamedSurfaces.empty()) {
                    nearestIntersection(unnamedSurfaces, i, h1, h2);
                    if (h1.surf >= 0 && h2.surf >= 0) {
                        region1[static_cast<std::size_t>(testFaces[i])] = h1.region;
                        region2[static_cast<std::size_t>(testFaces[i])] = h2.region;
                    }
                }
            }
            // OpenFOAM 13 getBafflePatches: only these per-face regions.
            if (intersectionsOnly) return;
            // v2412 hole closure: with locationsOutsideMesh the faces that
            // separate the locations (holeToFace::calcClosure, eroded) take
            // the unnamed regions of the wall faces they were reached from.
            std::vector<label> unnamedClosureFaces;
            if (v2412Zoning && !outsideLocations.empty()) {
                for (label f = 0; f < nF; ++f)
                    if (partner[static_cast<std::size_t>(f)] >= 0)
                        io::refuse(kTool, "locationsOutsideMesh hole closure with coupled patches");
                std::vector<label> unnamedFaces;
                for (label f = 0; f < nF; ++f)
                    if (region1[static_cast<std::size_t>(f)] != -1) unnamedFaces.push_back(f);
                const auto cellsF = quality::cellFaces(mesh);
                const auto base = quality::faceBasePoints(mesh, g);
                std::vector<std::string> zoneNames;
                std::vector<std::vector<Vec3> > zonePts;
                for (std::size_t li = 0; li < locations.size(); ++li) {
                    const std::string nm = zonesInMesh[li].empty() ? "none" : zonesInMesh[li];
                    const auto it = std::find(zoneNames.begin(), zoneNames.end(), nm);
                    if (it == zoneNames.end()) {
                        zoneNames.push_back(nm);
                        zonePts.push_back({locations[li]});
                    } else {
                        zonePts[static_cast<std::size_t>(it - zoneNames.begin())].push_back(locations[li]);
                    }
                }
                zonePts.push_back(outsideLocations);
                std::vector<char> isUnnamed(static_cast<std::size_t>(nF), 0);
                for (label f : unnamedFaces) isUnnamed[static_cast<std::size_t>(f)] = 1;
                std::vector<std::vector<label> > zoneCells(zonePts.size());
                for (std::size_t z = 0; z < zonePts.size(); ++z)
                    for (const Vec3& pt : zonePts[z]) {
                        const label c = quality::findCell(mesh, g, cellsF, base, pt);
                        zoneCells[z].push_back(c);
                        if (c == -1) continue;
                        bool open = false;
                        for (label f : cellsF[static_cast<std::size_t>(c)])
                            open = open || !isUnnamed[static_cast<std::size_t>(f)];
                        if (!open)
                            fatal("problem : location:" + out.vec(pt) + " in zone:" + std::to_string(z) +
                                  " is found in cell at:" + std::to_string(c) +
                                  out.vec(g.cellCentres[static_cast<std::size_t>(c)]) +
                                  " which is completely surrounded by blocked faces");
                    }
                const HoleClosure hc = holeClosure(mesh, cellsF, zoneCells, unnamedFaces, true);
                if (!hc.faces.empty()) {
                    std::vector<char> blockedFace(static_cast<std::size_t>(nF), 0);
                    for (label f : unnamedFaces) blockedFace[static_cast<std::size_t>(f)] = 1;
                    const std::string fName = writeLeakPath(blockedFace);
                    std::cout << "Dumped leak path to \"" << fName << "\"\n";
                    std::string ins = std::to_string(locations.size()) + "(",
                                outs = std::to_string(outsideLocations.size()) + "(";
                    for (std::size_t i = 0; i < locations.size(); ++i) ins += (i ? " " : "") + out.vec(locations[i]);
                    for (std::size_t i = 0; i < outsideLocations.size(); ++i)
                        outs += (i ? " " : "") + out.vec(outsideLocations[i]);
                    const std::string msg =
                        "Locations in mesh " + ins + ") connect to one of the locations outside mesh " + outs + ")";
                    const std::string from =
                        "void Foam::meshRefinement::zonify(bool, Foam::label, Foam::label, const Foam::pointField&, "
                        "const Foam::wordList&, const Foam::pointField&, bool, const "
                        "Foam::refPtr<Foam::coordSetWriter>&, Foam::refPtr<Foam::surfaceWriter>&, Foam::labelList&, "
                        "Foam::labelList&, Foam::labelList&, Foam::labelList&, Foam::bitSet&) const";
                    if (!useLeakClosure)
                        fatal(msg + "\n\n\n    From " + from +
                              "\n    in file meshRefinement/meshRefinementBaffles.C at line 3044.");
                    std::cout << "--> FOAM Warning : \n    From " << from
                              << "\n    in file meshRefinement/meshRefinementBaffles.C at line 3045\n    " << msg
                              << "\n";
                    const std::vector<label> r1 = region1, r2 = region2;
                    for (std::size_t i = 0; i < hc.faces.size(); ++i) {
                        const label slot = hc.toBlocked[i];
                        if (slot == -1) continue;
                        const std::size_t f = static_cast<std::size_t>(hc.faces[i]);
                        const std::size_t sf = static_cast<std::size_t>(unnamedFaces[static_cast<std::size_t>(slot)]);
                        region1[f] = r1[sf];
                        region2[f] = r2[sf];
                    }
                    unnamedClosureFaces = hc.faces;
                }
            }
            if (!namedSurfaces.empty()) {
                namedSurfaceIndex.assign(static_cast<std::size_t>(nF), -1);
                posOrientation.assign(static_cast<std::size_t>(nF), 0);
                for (std::size_t i = 0; i < testFaces.size(); ++i) {
                    NearHit h1, h2;
                    nearestIntersection(namedSurfaces, i, h1, h2);
                    const std::size_t f = static_cast<std::size_t>(testFaces[i]);
                    const Vec3& area = g.faceAreas[f];
                    auto useHit = [&](const NearHit& h) {
                        namedSurfaceIndex[f] = h.surf;
                        const Vec3 n = hitNormal(
                            shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(h.surf)].geom)], h.hit);
                        posOrientation[f] = dotV(area, n) > 0;
                    };
                    if (h1.surf != -1) {
                        if (h2.surf != -1 && dotV(h2.hit.p, h2.hit.p) < dotV(h1.hit.p, h1.hit.p))
                            useHit(h2);
                        else
                            useHit(h1);
                    } else if (h2.surf != -1)
                        useHit(h2);
                }
                syncCoupledFaceMax(mesh, namedSurfaceIndex);
            }
            // v2412: the points on the inner edges of the closure faces go
            // into the "frozenPoints" pointZone (not moved by the snap).
            if (v2412Zoning && !unnamedClosureFaces.empty()) {
                std::vector<std::vector<label> > fl(unnamedClosureFaces.size());
                for (std::size_t i = 0; i < unnamedClosureFaces.size(); ++i)
                    fl[i].assign(mesh.face(unnamedClosureFaces[i]),
                                 mesh.face(unnamedClosureFaces[i]) + mesh.faceSize(unnamedClosureFaces[i]));
                const PrimitivePatch cp(fl);
                const label fz = findZone(st.extras.pointZones, "frozenPoints");
                for (std::size_t e = 0; e < cp.edges.size(); ++e) {
                    if (cp.edgeFaces[e].size() == 1) continue;
                    for (label k : cp.edges[e]) {
                        label& z = st.pointZone[static_cast<std::size_t>(cp.meshPoints[static_cast<std::size_t>(k)])];
                        if (z != -1 && z != fz) io::refuse(kTool, "hole-closure points already in a pointZone");
                        z = fz;
                    }
                }
                const std::string inst =
                    overwrite ? std::string("constant") : io::timeName(control.startTime + control.deltaT, control);
                const fs::path name =
                    (fs::absolute(root) / "postProcessing" / inst / "unnamedClosureFaces").lexically_normal();
                std::cout << "Writing " << unnamedClosureFaces.size() << " unnamedClosureFaces to \"" << name.string()
                          << "\"\n";
                writeFacesVtp(name, mesh, unnamedClosureFaces);
            }
            // 2. Walk from locationInMesh through the unnamed surfaces.
            std::cout << "Setting cellZones according to locationsInMesh:\n";
            for (std::size_t li = 0; li < locations.size(); ++li)
                std::cout << "Location : " << out.vec(locations[li]) << "\n    cellZone : " << zonesInMesh[li] << "\n";
            std::cout << "\n";
            cellToZone.assign(static_cast<std::size_t>(mesh.nCells), -2);
            auto insideWalk = [&](const std::vector<char>& blocked, const Vec3& pt, label zoneID,
                                  const std::string& zoneName) {
                label nRegions = 0;
                const std::vector<label> region = cellRegions(mesh, nRegions, blocked);
                label keep = -1;
                {
                    const MeshGeometry g = computeGeometry(mesh);
                    const auto cells = quality::cellFaces(mesh);
                    const auto base = quality::faceBasePoints(mesh, g);
                    label c = quality::findCell(mesh, g, cells, base, pt);
                    if (c < 0) c = quality::findCell(mesh, g, cells, base, pt + Vec3{mergeDist, mergeDist, mergeDist});
                    if (c >= 0) keep = region[static_cast<std::size_t>(c)];
                }
                std::cout << "For cellZone " << zoneName << " found point " << out.vec(pt) << " in global region "
                          << keep << " out of " << nRegions << " regions.\n";
                if (keep < 0) findCellAt(pt);  // not inside: fatal
                for (label c = 0; c < mesh.nCells; ++c) {
                    if (region[static_cast<std::size_t>(c)] != keep) continue;
                    label& cz = cellToZone[static_cast<std::size_t>(c)];
                    if (cz == -2)
                        cz = zoneID;
                    else if (cz != zoneID) {
                        if (cz != -1) io::refuse(kTool, "cells claimed by two cellZones (v1912 warning)");
                        cz = zoneID;
                    }
                }
            };
            {
                std::vector<char> blocked(static_cast<std::size_t>(nF), 0);
                for (std::size_t f = 0; f < blocked.size(); ++f) blocked[f] = region1[f] != -1;
                for (std::size_t li = 0; li < locations.size(); ++li)
                    insideWalk(blocked, locations[li], findZone(st.extras.cellZones, zonesInMesh[li]), zonesInMesh[li]);
            }
            // 3. Named surfaces with an insidePoint.
            {
                std::vector<label> loc;
                for (label si : namedSurfaces)
                    if (!surfaces[static_cast<std::size_t>(si)].cellZone.empty() &&
                        surfaces[static_cast<std::size_t>(si)].zoneInside == ZoneInside::InsidePoint)
                        loc.push_back(si);
                if (!loc.empty()) {
                    std::cout << "Found " << loc.size()
                              << " named surfaces with a provided inside point. Assigning cells inside these "
                                 "surfaces to the corresponding cellZone.\n\n";
                    std::vector<char> blocked(static_cast<std::size_t>(nF), 0);
                    for (std::size_t f = 0; f < blocked.size(); ++f)
                        blocked[f] = std::max(region1[f], namedSurfaceIndex[f]) != -1;
                    for (label si : loc) {
                        const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                        for (const Vec3& pt : rs.insidePoints) insideWalk(blocked, pt, rs.cellZoneID, rs.cellZone);
                    }
                }
            }
            // 4. Closed named surfaces: geometric inside test.
            std::vector<label> closedNamed;
            for (label si : namedSurfaces) {
                const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                if (!rs.cellZone.empty() &&
                    (rs.zoneInside == ZoneInside::Inside || rs.zoneInside == ZoneInside::Outside))
                    closedNamed.push_back(si);
            }
            if (!closedNamed.empty()) {
                std::cout << "Found " << closedNamed.size()
                          << " closed, named surfaces. Assigning cells in/outside these surfaces to the "
                             "corresponding cellZone.\n\n";
                // refinementSurfaces::findInside
                auto findInside = [&](const Vec3& p) {
                    for (label si : closedNamed) {
                        const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                        const bool in = shapes[static_cast<std::size_t>(rs.geom)].inside(p);
                        if ((in && rs.zoneInside == ZoneInside::Inside) ||
                            (!in && rs.zoneInside == ZoneInside::Outside))
                            return si;
                    }
                    return label(-1);
                };
                for (label c = 0; c < mesh.nCells; ++c) {
                    const label si = findInside(g.cellCentres[static_cast<std::size_t>(c)]);
                    label& cz = cellToZone[static_cast<std::size_t>(c)];
                    if (si != -1 && (cz == -2 || cz == -1)) cz = surfaceToCellZone[static_cast<std::size_t>(si)];
                }
                for (label f = 0; f < nF; ++f) {
                    if (namedSurfaceIndex[static_cast<std::size_t>(f)] == -1) continue;
                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                    const Vec3& ownCc = g.cellCentres[static_cast<std::size_t>(own)];
                    if (f < nInt) {
                        const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                        const Vec3& nc = g.cellCentres[static_cast<std::size_t>(nei)];
                        const Vec3 d = 1e-4 * (nc - ownCc);
                        const label o = findInside(ownCc - d), n = findInside(nc + d);
                        if (o != -1)
                            cellToZone[static_cast<std::size_t>(own)] = surfaceToCellZone[static_cast<std::size_t>(o)];
                        if (n != -1)
                            cellToZone[static_cast<std::size_t>(nei)] = surfaceToCellZone[static_cast<std::size_t>(n)];
                    } else {
                        const Vec3 d = 1e-4 * (neiCc[static_cast<std::size_t>(f - nInt)] - ownCc);
                        const label o = findInside(ownCc - d);
                        if (o != -1)
                            cellToZone[static_cast<std::size_t>(own)] = surfaceToCellZone[static_cast<std::size_t>(o)];
                    }
                }
                for (label f = 0; f < nInt; ++f) {
                    const label oz = cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label nz = cellToZone[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    if (namedSurfaceIndex[static_cast<std::size_t>(f)] == -1 && oz != nz) {
                        const label minZone = oz == -1 ? nz : nz == -1 ? oz : std::min(oz, nz);
                        for (std::size_t si = 0; si < surfaceToCellZone.size(); ++si)
                            if (surfaceToCellZone[si] == minZone) {
                                namedSurfaceIndex[static_cast<std::size_t>(f)] = static_cast<label>(si);
                                break;
                            }
                    }
                }
                // Coupled faces (zones read before any of them changes).
                std::vector<label> nbrZone(static_cast<std::size_t>(nF), -2);
                for (label f = nInt; f < nF; ++f)
                    if (partner[static_cast<std::size_t>(f)] >= 0)
                        nbrZone[static_cast<std::size_t>(f)] = cellToZone[static_cast<std::size_t>(
                            mesh.owner[static_cast<std::size_t>(partner[static_cast<std::size_t>(f)])])];
                for (label f = nInt; f < nF; ++f) {
                    if (partner[static_cast<std::size_t>(f)] < 0) continue;
                    const label oz = cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label nz = nbrZone[static_cast<std::size_t>(f)];
                    if (namedSurfaceIndex[static_cast<std::size_t>(f)] == -1 && oz != nz) {
                        const label minZone = oz == -1 ? nz : nz == -1 ? oz : std::min(oz, nz);
                        for (std::size_t si = 0; si < surfaceToCellZone.size(); ++si)
                            if (surfaceToCellZone[si] == minZone) {
                                namedSurfaceIndex[static_cast<std::size_t>(f)] = static_cast<label>(si);
                                break;
                            }
                    }
                }
                syncCoupledFaceMax(mesh, namedSurfaceIndex);
            }
            const bool esi24Zonify = io::esiVersion() >= 2412 && !io::foundationDialect();
            // meshRefinement::makeConsistentFaceIndex: zone faces only between
            // different cellZones (standalone faceZone surfaces excepted).
            auto makeConsistentFaceIndex = [&] {
                std::cout << "Only keeping zone faces inbetween different cellZones.\n\n";
                auto standalone = [&](label si) { return surfaces[static_cast<std::size_t>(si)].cellZone.empty(); };
                for (label f = 0; f < nF; ++f) {
                    label& si = namedSurfaceIndex[static_cast<std::size_t>(f)];
                    if (si == -1 || standalone(si)) continue;
                    const label q = f < nInt ? -1 : partner[static_cast<std::size_t>(f)];
                    if (f >= nInt && q < 0) {
                        si = -1;
                        continue;
                    }
                    const label nc = f < nInt ? mesh.neighbour[static_cast<std::size_t>(f)]
                                              : mesh.owner[static_cast<std::size_t>(q)];
                    if (cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] ==
                        cellToZone[static_cast<std::size_t>(nc)])
                        si = -1;
                }
            };
            // v2412 meshRefinement::growCellZone (nCellZoneErodeIter < 0): a
            // wallPoints wave one layer out from the cellZones (tag = zone)
            // and the walls (unnamed intersections and boundary faces, tag
            // labelMax) moves cells within reach of another zone into the
            // nearest one, then clears the intersections between cells of
            // one zone around every reached cell.
            auto growCellZone = [&](label nGrow) {
                if (nGrow != 1) {
                    std::cout << "--> FOAM Warning : \n    From void Foam::meshRefinement::growCellZone(Foam::label, "
                                 "Foam::label, Foam::labelList&, Foam::labelList&, Foam::labelList&, "
                                 "Foam::labelList&) const\n    in file meshRefinement/meshRefinementBaffles.C at line "
                                 "2282\n    Growing currently only supported for single layer. Exiting zone growing\n";
                    return;
                }
                for (label f = nInt; f < nF; ++f)
                    if (partner[static_cast<std::size_t>(f)] >= 0)
                        io::refuse(kTool, "nCellZoneErodeIter < 0 (v2412 growCellZone) with coupled patches");
                constexpr label kWall = std::numeric_limits<label>::max();
                struct WP {
                    std::vector<Vec3> origin;
                    std::vector<double> distSqr;
                    std::vector<std::array<label, 3> > surface;
                };
                auto tagged = [](const Vec3& o, label tag) {
                    WP w;
                    w.origin.push_back(o);
                    w.distSqr.push_back(0.0);
                    w.surface.push_back({tag, tag == kWall ? kWall : 0, kWall});
                    return w;
                };
                std::vector<WP> faceInfo(static_cast<std::size_t>(nF)), cellInfo(static_cast<std::size_t>(mesh.nCells));
                for (label c = 0; c < mesh.nCells; ++c)
                    if (cellToZone[static_cast<std::size_t>(c)] >= 0)
                        cellInfo[static_cast<std::size_t>(c)] =
                            tagged(g.cellCentres[static_cast<std::size_t>(c)], cellToZone[static_cast<std::size_t>(c)]);
                std::vector<label> seeds;
                std::vector<WP> seedInfo;
                auto unnamed = [&](label f) {
                    return region1[static_cast<std::size_t>(f)] != -1 || region2[static_cast<std::size_t>(f)] != -1;
                };
                for (label f = 0; f < nInt; ++f) {
                    const label oz = cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label nz = cellToZone[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    const Vec3& fc = g.faceCentres[static_cast<std::size_t>(f)];
                    if (oz >= 0 && nz < 0) {
                        seeds.push_back(f);
                        seedInfo.push_back(tagged(fc, oz));
                    } else if (oz < 0 && nz >= 0) {
                        seeds.push_back(f);
                        seedInfo.push_back(tagged(fc, nz));
                    } else if (unnamed(f)) {
                        seeds.push_back(f);
                        seedInfo.push_back(tagged(fc, kWall));
                    }
                }
                for (label f = nInt; f < nF; ++f)
                    if (cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] < 0) {
                        seeds.push_back(f);
                        seedInfo.push_back(tagged(g.faceCentres[static_cast<std::size_t>(f)], kWall));
                    }
                // wallPoints::updateCell/updateFace (no blocked faces, limitless
                // block size: everything propagates).
                auto upd = [](const Vec3& pt, WP& info, const WP& nb) {
                    bool changed = false;
                    for (std::size_t i = 0; i < nb.surface.size(); ++i) {
                        const Vec3 d = pt - nb.origin[i];
                        const double d2 = dotV(d, d);
                        const auto it = std::find(info.surface.begin(), info.surface.end(), nb.surface[i]);
                        if (it == info.surface.end()) {
                            info.origin.push_back(nb.origin[i]);
                            info.distSqr.push_back(d2);
                            info.surface.push_back(nb.surface[i]);
                            changed = true;
                            continue;
                        }
                        const auto idx = static_cast<std::size_t>(it - info.surface.begin());
                        const double diff = info.distSqr[idx] - d2;
                        if (diff < 0) continue;
                        if (diff < fk::small() || (info.distSqr[idx] > fk::small() && diff / info.distSqr[idx] < 0.01))
                            continue;
                        info.distSqr[idx] = d2;
                        info.origin[idx] = nb.origin[i];
                        info.surface[idx] = nb.surface[i];
                        changed = true;
                    }
                    return changed;
                };
                const auto cellsF = quality::cellFaces(mesh);
                faceCellWave(
                    mesh, cellsF, seeds, seedInfo, faceInfo, cellInfo, nGrow,
                    [&](label c, label, const WP& nb, WP& info) {
                        return upd(g.cellCentres[static_cast<std::size_t>(c)], info, nb);
                    },
                    [&](label f, label, const WP& nb, WP& info) {
                        return upd(g.faceCentres[static_cast<std::size_t>(f)], info, nb);
                    },
                    [](const WP& a, const WP& b) {
                        if (a.surface != b.surface || a.distSqr != b.distSqr || a.origin.size() != b.origin.size())
                            return false;
                        for (std::size_t i = 0; i < a.origin.size(); ++i)
                            if (!(a.origin[i].x == b.origin[i].x && a.origin[i].y == b.origin[i].y &&
                                  a.origin[i].z == b.origin[i].z))
                                return false;
                        return true;
                    });
                constexpr double kGreat2 = 1e30;  // sqr(GREAT)
                std::vector<char> changedCell(static_cast<std::size_t>(mesh.nCells), 0);
                for (label c = 0; c < mesh.nCells; ++c) {
                    const WP& w = cellInfo[static_cast<std::size_t>(c)];
                    if (w.origin.empty()) continue;
                    changedCell[static_cast<std::size_t>(c)] = 1;
                    if (w.surface.size() < 2) continue;
                    double minD = kGreat2;
                    label minZone = -1;
                    for (std::size_t i = 0; i < w.surface.size(); ++i) {
                        const label z = w.surface[i][0];
                        if (z != cellToZone[static_cast<std::size_t>(c)] && w.distSqr[i] < minD) {
                            minD = w.distSqr[i];
                            minZone = z;
                        }
                    }
                    if (minD < kGreat2 && minZone != cellToZone[static_cast<std::size_t>(c)] && minZone != kWall)
                        cellToZone[static_cast<std::size_t>(c)] = minZone;
                }
                if (backgroundZoneID != -2)
                    for (label& z : cellToZone)
                        if (z == -2) z = backgroundZoneID;
                for (label c = 0; c < mesh.nCells; ++c) {
                    if (!changedCell[static_cast<std::size_t>(c)]) continue;
                    const label cz = cellToZone[static_cast<std::size_t>(c)];
                    for (label f : cellsF[static_cast<std::size_t>(c)]) {
                        const label o = mesh.owner[static_cast<std::size_t>(f)];
                        // Uncoupled boundary faces: the cell's own zone.
                        const label nbrZone = f < nInt ? cellToZone[static_cast<std::size_t>(
                                                             o != c ? o : mesh.neighbour[static_cast<std::size_t>(f)])]
                                                       : cellToZone[static_cast<std::size_t>(o)];
                        if (nbrZone != cz) continue;
                        region1[static_cast<std::size_t>(f)] = -1;
                        region2[static_cast<std::size_t>(f)] = -1;
                        if (!namedSurfaceIndex.empty()) namedSurfaceIndex[static_cast<std::size_t>(f)] = -1;
                    }
                }
            };
            // 5. Unassigned regions: walk from known cellZones.
            if (!namedSurfaces.empty() && nErodeCellZones > 0) {
                std::cout << "Eroding cellZone cells to make these consistent with faceZone faces\n\n";
                // meshRefinement::erodeCellZone.
                for (label iter = 0; iter < nErodeCellZones; ++iter) {
                    label nChanged = 0;
                    std::vector<label> eroded(cellToZone);
                    for (label f = 0; f < nInt; ++f) {
                        if (region1[static_cast<std::size_t>(f)] != -1 ||
                            namedSurfaceIndex[static_cast<std::size_t>(f)] != -1)
                            continue;
                        const auto own = static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]);
                        const auto nei = static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)]);
                        if (cellToZone[own] == -2 && cellToZone[nei] >= -1) {
                            eroded[nei] = backgroundZoneID;
                            ++nChanged;
                        } else if (cellToZone[nei] == -2 && cellToZone[own] >= -1) {
                            eroded[own] = backgroundZoneID;
                            ++nChanged;
                        }
                    }
                    for (label f = nInt; f < nF; ++f) {
                        const label q = partner[static_cast<std::size_t>(f)];
                        if (q < 0 || region1[static_cast<std::size_t>(f)] != -1 ||
                            namedSurfaceIndex[static_cast<std::size_t>(f)] != -1)
                            continue;
                        const auto own = static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]);
                        if (cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(q)])] == -2 &&
                            cellToZone[own] >= -1) {
                            eroded[own] = backgroundZoneID;
                            ++nChanged;
                        }
                    }
                    cellToZone.swap(eroded);
                    if (nChanged == 0) break;
                }
            } else if (esi24Zonify && nErodeCellZones < 0 && !namedSurfaces.empty()) {
                std::cout << "Growing cellZones by " << -nErodeCellZones << " layers\n\n";
                growCellZone(-nErodeCellZones);
                if (!allowFreeStanding) makeConsistentFaceIndex();
            } else if (!namedSurfaces.empty()) {
                std::cout << "Walking from known cellZones; crossing a faceZone face changes cellZone\n\n";
                std::vector<char> blocked(static_cast<std::size_t>(nF), 0);
                for (std::size_t f = 0; f < blocked.size(); ++f)
                    blocked[f] = !(region1[f] == -1 && namedSurfaceIndex[f] == -1);
                label nRegions = 0;
                const std::vector<label> cellRegion = cellRegions(mesh, nRegions, blocked);
                std::vector<label> regionToCellZone(static_cast<std::size_t>(nRegions), -2);
                for (label c = 0; c < mesh.nCells; ++c) {
                    const label r = cellRegion[static_cast<std::size_t>(c)];
                    if (cellToZone[static_cast<std::size_t>(c)] != -2 &&
                        regionToCellZone[static_cast<std::size_t>(r)] == -2)
                        regionToCellZone[static_cast<std::size_t>(r)] = cellToZone[static_cast<std::size_t>(c)];
                }
                // meshRefinement::calcRegionToZone
                auto calcRegionToZone = [&](label surfZoneI, label ownRegion, label neiRegion) {
                    if (ownRegion == neiRegion) return false;
                    label& ro = regionToCellZone[static_cast<std::size_t>(ownRegion)];
                    label& rn = regionToCellZone[static_cast<std::size_t>(neiRegion)];
                    if (ro == -2) {
                        if (surfZoneI == -1) {
                            if (rn != -2) {
                                ro = rn;
                                return true;
                            }
                        } else if (rn == surfZoneI) {
                            if (backgroundZoneID != -2) {
                                ro = backgroundZoneID;
                                return true;
                            }
                        } else if (rn != -2) {
                            ro = surfZoneI;
                            return true;
                        }
                    } else if (rn == -2) {
                        if (surfZoneI == -1) {
                            rn = ro;
                            return true;
                        }
                        if (ro == surfZoneI) {
                            if (backgroundZoneID != -2) {
                                rn = backgroundZoneID;
                                return true;
                            }
                        } else if (ro != -2) {
                            rn = surfZoneI;
                            return true;
                        }
                    }
                    return false;
                };
                for (;;) {
                    bool changed = false;
                    for (label f = 0; f < nInt; ++f) {
                        const label si = namedSurfaceIndex[static_cast<std::size_t>(f)];
                        if (region1[static_cast<std::size_t>(f)] == -1 && si != -1)
                            changed |= calcRegionToZone(
                                surfaceToCellZone[static_cast<std::size_t>(si)],
                                cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])],
                                cellRegion[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]);
                    }
                    // Coupled faces: the partner's owner region.
                    for (label f = nInt; f < nF; ++f) {
                        const label q = partner[static_cast<std::size_t>(f)];
                        const label si = namedSurfaceIndex[static_cast<std::size_t>(f)];
                        if (q >= 0 && region1[static_cast<std::size_t>(f)] == -1 && si != -1)
                            changed |= calcRegionToZone(
                                surfaceToCellZone[static_cast<std::size_t>(si)],
                                cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])],
                                cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(q)])]);
                    }
                    if (!changed) break;
                }
                for (label c = 0; c < mesh.nCells; ++c) {
                    const label r = cellRegion[static_cast<std::size_t>(c)];
                    if (cellToZone[static_cast<std::size_t>(c)] == -2 &&
                        regionToCellZone[static_cast<std::size_t>(r)] != -2)
                        cellToZone[static_cast<std::size_t>(c)] = regionToCellZone[static_cast<std::size_t>(r)];
                }
                if (!allowFreeStanding) makeConsistentFaceIndex();
            } else if (esi24Zonify && nErodeCellZones < 0 &&
                       std::any_of(cellToZone.begin(), cellToZone.end(), [](label z) { return z >= 0; })) {
                // v2412: with non-trivial cellZones (several locationsInMesh)
                // the zones grow even without named surfaces.
                std::cout << "Growing cellZones by " << -nErodeCellZones << " layers\n\n";
                growCellZone(-nErodeCellZones);
                if (!allowFreeStanding && !namedSurfaceIndex.empty()) makeConsistentFaceIndex();
            }
            if (namedOut) *namedOut = std::move(namedSurfaceIndex);
            if (posOut) *posOut = std::move(posOrientation);
        };
        // OpenFOAM 13 meshRefinement::zonify (the older algorithm): the named
        // surface hit between the cell centres of each intersected face
        // (findNearestIntersection over the named surfaces, the nearer hit by
        // magSqr of the hit point), then cell zones from the closed named
        // surfaces (geometric test, perturbed centres next to zone faces),
        // from the inside points of named surfaces (walk), and from a walk
        // from the locations in the mesh that changes zone across zone faces.
        auto zonify13 = [&](std::vector<label>& cellToZone, std::vector<label>& namedSurfaceIndex,
                            std::vector<char>& posOrientation, bool allowFreeStanding) {
            const label nF = mesh.nFaces(), nInt = mesh.nInternalFaces();
            std::vector<label> surfaceToCellZone(surfaces.size(), -1);
            for (label si : namedSurfaces)
                surfaceToCellZone[static_cast<std::size_t>(si)] = surfaces[static_cast<std::size_t>(si)].cellZoneID;
            const MeshGeometry g = computeGeometry(mesh);
            std::vector<label> neiLevel;
            std::vector<Vec3> neiCc;
            calcNeighbourData(g, neiLevel, neiCc);
            namedSurfaceIndex.assign(static_cast<std::size_t>(nF), -1);
            posOrientation.assign(static_cast<std::size_t>(nF), 0);
            {
                std::vector<label> testFaces;
                for (label f = 0; f < nF; ++f)
                    if (surfaceIndex[static_cast<std::size_t>(f)] != -1) testFaces.push_back(f);
                for (label f : testFaces) {
                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                    Vec3 start = g.cellCentres[static_cast<std::size_t>(own)];
                    Vec3 end =
                        f < nInt ? g.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]
                                 : neiCc[static_cast<std::size_t>(f - nInt)];
                    const Vec3 smallVec = fk::rootSmall() * (end - start);
                    start = start - smallVec;
                    end = end + smallVec;
                    // refinementSurfaces::findNearestIntersection
                    label s1 = -1, s2 = -1;
                    LineHit h1, h2;
                    Vec3 nearest = end;
                    for (label si : namedSurfaces) {
                        const LineHit h =
                            lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                    start, nearest);
                        if (h.hit) {
                            s1 = si;
                            h1 = h;
                            nearest = h.p;
                        }
                    }
                    s2 = s1;
                    h2 = h1;
                    nearest = s1 != -1 ? h1.p : end;
                    for (label si : namedSurfaces) {
                        const LineHit h =
                            lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)], end,
                                    nearest);
                        if (h.hit) {
                            s2 = si;
                            h2 = h;
                            nearest = h.p;
                        }
                    }
                    const Vec3& area = g.faceAreas[static_cast<std::size_t>(f)];
                    auto use = [&](label si, const LineHit& h) {
                        namedSurfaceIndex[static_cast<std::size_t>(f)] = si;
                        const Vec3 n =
                            hitNormal(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)], h);
                        posOrientation[static_cast<std::size_t>(f)] = dotV(area, n) > 0;
                    };
                    if (s1 != -1) {
                        if (s2 != -1 && dotV(h2.p, h2.p) < dotV(h1.p, h1.p))
                            use(s2, h2);
                        else
                            use(s1, h1);
                    } else if (s2 != -1) {
                        use(s2, h2);
                    }
                }
            }
            auto firstSurfaceOfZone = [&](label zone) {
                for (std::size_t si = 0; si < surfaceToCellZone.size(); ++si)
                    if (surfaceToCellZone[si] == zone) return static_cast<label>(si);
                return label(-1);
            };
            cellToZone.assign(static_cast<std::size_t>(mesh.nCells), -2);
            // Closed named surfaces with a cellZone: findCellZoneGeometric.
            std::vector<label> closedNamed;
            for (label si : namedSurfaces) {
                const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                if (!rs.cellZone.empty() &&
                    (rs.zoneInside == ZoneInside::Inside || rs.zoneInside == ZoneInside::Outside) && rs.closed)
                    closedNamed.push_back(si);
            }
            if (!closedNamed.empty()) {
                std::cout << "Found " << closedNamed.size()
                          << " closed, named surfaces. Assigning cells in/outside these surfaces to the "
                             "corresponding cellZone.\n\n";
                // refinementSurfaces::findInside
                auto findInside = [&](const Vec3& p) {
                    for (label si : closedNamed) {
                        const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                        const bool in = shapes[static_cast<std::size_t>(rs.geom)].inside(p);
                        if ((in && rs.zoneInside == ZoneInside::Inside) ||
                            (!in && rs.zoneInside == ZoneInside::Outside))
                            return si;
                    }
                    return label(-1);
                };
                for (label c = 0; c < mesh.nCells; ++c) {
                    label& cz = cellToZone[static_cast<std::size_t>(c)];
                    if (cz != -2) continue;
                    const label si = findInside(g.cellCentres[static_cast<std::size_t>(c)]);
                    if (si != -1) cz = surfaceToCellZone[static_cast<std::size_t>(si)];
                }
                for (label f = 0; f < nF; ++f) {
                    if (namedSurfaceIndex[static_cast<std::size_t>(f)] == -1) continue;
                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                    const Vec3& ownCc = g.cellCentres[static_cast<std::size_t>(own)];
                    if (f < nInt) {
                        const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                        const Vec3& nc = g.cellCentres[static_cast<std::size_t>(nei)];
                        const Vec3 d = 1e-4 * (nc - ownCc);
                        const label o = findInside(ownCc - d), n = findInside(nc + d);
                        if (o != -1)
                            cellToZone[static_cast<std::size_t>(own)] = surfaceToCellZone[static_cast<std::size_t>(o)];
                        if (n != -1)
                            cellToZone[static_cast<std::size_t>(nei)] = surfaceToCellZone[static_cast<std::size_t>(n)];
                    } else {
                        const Vec3 d = 1e-4 * (neiCc[static_cast<std::size_t>(f - nInt)] - ownCc);
                        const label o = findInside(ownCc - d);
                        if (o != -1)
                            cellToZone[static_cast<std::size_t>(own)] = surfaceToCellZone[static_cast<std::size_t>(o)];
                    }
                }
                // Zone jumps without a zone face get the surface of the
                // higher zone.
                for (label f = 0; f < nInt; ++f) {
                    const label oz = cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label nz = cellToZone[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    if (namedSurfaceIndex[static_cast<std::size_t>(f)] == -1 && oz != nz)
                        namedSurfaceIndex[static_cast<std::size_t>(f)] = firstSurfaceOfZone(std::max(oz, nz));
                }
            }
            std::vector<char> blocked(static_cast<std::size_t>(nF), 0);
            for (std::size_t f = 0; f < blocked.size(); ++f) blocked[f] = namedSurfaceIndex[f] != -1;
            // Named surfaces with an inside point: findCellZoneInsideWalk.
            {
                std::vector<label> loc;
                for (label si : namedSurfaces)
                    if (!surfaces[static_cast<std::size_t>(si)].cellZone.empty() &&
                        surfaces[static_cast<std::size_t>(si)].zoneInside == ZoneInside::InsidePoint)
                        loc.push_back(si);
                if (!loc.empty()) {
                    std::cout << "Found " << loc.size()
                              << " named surfaces with a provided inside point. Assigning cells inside these "
                                 "surfaces to the corresponding cellZone.\n\n";
                    label nRegions = 0;
                    const std::vector<label> region = cellRegions(mesh, nRegions, blocked);
                    for (label si : loc) {
                        const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                        if (rs.insidePoints.size() > 1) io::refuse(kTool, "insidePoints with more than one point");
                        std::cout << "For surface " << rs.name << " finding inside point " << out.vec(rs.insidePoint)
                                  << "\n";
                        const label keep = region[static_cast<std::size_t>(findCellAt(rs.insidePoint))];
                        std::cout << "For surface " << rs.name << " found point " << out.vec(rs.insidePoint)
                                  << " in global region " << keep << " out of " << nRegions << " regions.\n";
                        const label zone = surfaceToCellZone[static_cast<std::size_t>(si)];
                        for (label c = 0; c < mesh.nCells; ++c) {
                            if (region[static_cast<std::size_t>(c)] != keep) continue;
                            label& cz = cellToZone[static_cast<std::size_t>(c)];
                            if (cz == -2)
                                cz = zone;
                            else if (cz != zone)
                                io::refuse(kTool,
                                           "cells inside a named surface already in another zone "
                                           "(OpenFOAM 13 warning)");
                        }
                    }
                }
            }
            // findCellZoneTopo: walk from the locations in the mesh.
            {
                std::cout << "Walking from locations-in-mesh ";
                if (locations.size() <= 10) {
                    std::cout << locations.size() << "(";
                    for (std::size_t k = 0; k < locations.size(); ++k)
                        std::cout << (k ? " " : "") << out.vec(locations[k]);
                    std::cout << ")";
                } else {
                    std::cout << "\n" << locations.size() << "\n(\n";
                    for (const Vec3& l : locations) std::cout << out.vec(l) << "\n";
                    std::cout << ")";
                }
                std::cout << " to assign cellZones - crossing a faceZone face changes cellZone\n\n";
                label nRegions = 0;
                const std::vector<label> cellRegion = cellRegions(mesh, nRegions, blocked);
                std::vector<label> regionToCellZone(static_cast<std::size_t>(nRegions), -2);
                for (label c = 0; c < mesh.nCells; ++c)
                    if (cellToZone[static_cast<std::size_t>(c)] != -2)
                        regionToCellZone[static_cast<std::size_t>(cellRegion[static_cast<std::size_t>(c)])] =
                            cellToZone[static_cast<std::size_t>(c)];
                for (const Vec3& loc : locations) {
                    const label r = cellRegion[static_cast<std::size_t>(findCellAt(loc))];
                    std::cout << "Found point " << out.vec(loc) << " in global region " << r << " out of " << nRegions
                              << " regions.\n";
                    if (regionToCellZone[static_cast<std::size_t>(r)] == -2)
                        regionToCellZone[static_cast<std::size_t>(r)] = -1;
                }
                // meshRefinement::calcRegionToZone
                auto calcRegionToZone = [&](label surfZoneI, label ownRegion, label neiRegion) {
                    if (ownRegion == neiRegion) return false;
                    label& ro = regionToCellZone[static_cast<std::size_t>(ownRegion)];
                    label& rn = regionToCellZone[static_cast<std::size_t>(neiRegion)];
                    if (ro == -2) {
                        if (rn == surfZoneI) {
                            ro = -1;
                            return true;
                        }
                        if (rn != -2) {
                            ro = surfZoneI;
                            return true;
                        }
                    } else if (rn == -2) {
                        if (ro == surfZoneI) {
                            rn = -1;
                            return true;
                        }
                        if (ro != -2) {
                            rn = surfZoneI;
                            return true;
                        }
                    }
                    return false;
                };
                for (;;) {
                    bool changed = false;
                    for (label f = 0; f < nInt; ++f) {
                        const label si = namedSurfaceIndex[static_cast<std::size_t>(f)];
                        if (si != -1)
                            changed |= calcRegionToZone(
                                surfaceToCellZone[static_cast<std::size_t>(si)],
                                cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])],
                                cellRegion[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]);
                    }
                    if (!changed) break;
                }
                for (label r = 0; r < nRegions; ++r)
                    if (regionToCellZone[static_cast<std::size_t>(r)] == -2)
                        fatal("For region " + std::to_string(r) + " haven't set cell zone.");
                for (label c = 0; c < mesh.nCells; ++c)
                    cellToZone[static_cast<std::size_t>(c)] =
                        regionToCellZone[static_cast<std::size_t>(cellRegion[static_cast<std::size_t>(c)])];
            }
            // makeConsistentFaceIndex: zone faces only between different
            // cellZones; none on (uncoupled) boundary faces.
            if (!allowFreeStanding) {
                std::cout << "Only selecting zone faces in between different cellZones.\n\n";
                for (label f = 0; f < nInt; ++f) {
                    const label oz = cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label nz = cellToZone[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    label& si = namedSurfaceIndex[static_cast<std::size_t>(f)];
                    if (oz == nz && si != -1)
                        si = -1;
                    else if (oz != nz && si == -1)
                        fatal("Different cell zones on either side of face " + std::to_string(f) +
                              " but face not marked with a surface.");
                }
                for (label f = nInt; f < nF; ++f) namedSurfaceIndex[static_cast<std::size_t>(f)] = -1;
            }
        };
        // meshRefinement::getBafflePatches (no cellZones: every intersected
        // face is baffled).
        const label nErodeCellZone = refineDict.getOrDefault<label>("nCellZoneErodeIter", 0);
        auto getBafflePatches = [&](std::vector<label>& ownPatch, std::vector<label>& neiPatch, label nErode) {
            std::vector<label> r1, r2, cellToZone, named;
            if (of13) {
                // OpenFOAM 13: the unnamed-surface regions hit from both
                // ends, nothing else (silent).
                zonify(r1, r2, cellToZone, nullptr, nullptr, true, -2, 0, true);
                ownPatch.assign(r1.size(), -1);
                neiPatch.assign(r1.size(), -1);
                for (std::size_t f = 0; f < r1.size(); ++f) {
                    if (r1[f] == -1 || r2[f] == -1) continue;
                    ownPatch[f] = globalToPatch[static_cast<std::size_t>(r1[f])];
                    neiPatch[f] = globalToPatch[static_cast<std::size_t>(r2[f])];
                }
                return;
            }
            zonify(r1, r2, cellToZone, &named, nullptr, true, -2, nErode);
            const label nInt = mesh.nInternalFaces();
            ownPatch.assign(static_cast<std::size_t>(mesh.nFaces()), -1);
            neiPatch.assign(static_cast<std::size_t>(mesh.nFaces()), -1);
            const std::vector<label> partner = coupledFacePartners(mesh);
            for (std::size_t f = 0; f < ownPatch.size(); ++f) {
                if (r1[f] == -1 && r2[f] == -1) continue;
                // No baffle where one side is a valid cellZone and the
                // other a different one (unless a named surface is there).
                // neiCellZone: the coupled partner's owner, else the owner.
                const label oz = cellToZone[static_cast<std::size_t>(mesh.owner[f])];
                const label nz =
                    static_cast<label>(f) < nInt ? cellToZone[static_cast<std::size_t>(mesh.neighbour[f])]
                    : partner[f] >= 0
                        ? cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(partner[f])])]
                        : oz;
                if (oz != nz && ((oz >= 0 && nz != -2) || (nz >= 0 && oz != -2)) && (named.empty() || named[f] == -1))
                    continue;
                if (r1[f] != -1) ownPatch[f] = globalToPatch[static_cast<std::size_t>(r1[f])];
                if (r2[f] != -1) neiPatch[f] = globalToPatch[static_cast<std::size_t>(r2[f])];
            }
            syncCoupledFaceMax(mesh, ownPatch);
            syncCoupledFaceMax(mesh, neiPatch);
        };
        // meshRefinement::splitMesh: removes the cells of region -1 after
        // walking nBufferLayers back from them.
        // removeCells::getExposedFaces / setRefinement + doRemoveCells:
        // exposed faces go to facePatch (defaultPatch with a warning if -1).
        auto removeCellsExposed = [&](const std::vector<char>& removed, const std::vector<label>& ownPatch,
                                      const std::vector<label>* nearestOwnPatch = nullptr) {
            const label nInt = mesh.nInternalFaces();
            std::vector<TopoFace> faces = topoFaces(mesh);
            std::vector<label> exposed;
            const MeshGeometry g = computeGeometry(mesh);
            for (label f = 0; f < nInt; ++f) {
                TopoFace& t = faces[static_cast<std::size_t>(f)];
                const bool ro = removed[static_cast<std::size_t>(t.own)], rn = removed[static_cast<std::size_t>(t.nei)];
                if (ro && rn) {
                    t.removed = true;
                } else if (ro || rn) {
                    exposed.push_back(f);
                    label patch = ownPatch[static_cast<std::size_t>(f)];
                    if (patch == -1 && io::v2412Dialect())
                        io::refuse(kTool, "an exposed face with no patch (v2412's nearest-patch fallback)");
                    (void)nearestOwnPatch;
                    if (patch == -1) {
                        std::cerr << "--> FOAM Warning : \n";
                        std::cout << "    For exposed face " << f
                                  << " fc:" << out.vec(g.faceCentres[static_cast<std::size_t>(f)])
                                  << " found no patch.\n    Taking patch " << defaultPatch << " instead.\n";
                        patch = defaultPatch;
                    }
                    if (ro) {
                        t.v = reverseFace(t.v);
                        t.own = t.nei;
                    }
                    t.nei = -1;
                    t.patch = patch;
                }
            }
            for (label f = nInt; f < mesh.nFaces(); ++f)
                if (removed[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                    faces[static_cast<std::size_t>(f)].removed = true;
            std::vector<label> nUsing(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (const TopoFace& t : faces)
                if (!t.removed)
                    for (label p : t.v) ++nUsing[static_cast<std::size_t>(p)];
            std::vector<char> pointRemoved(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (std::size_t p = 0; p < pointRemoved.size(); ++p) pointRemoved[p] = nUsing[p] == 0;
            if (std::count(nUsing.begin(), nUsing.end(), 1) > 0)
                io::refuse(kTool, "removing cells that leaves points on one face");
            if (std::count(removed.begin(), removed.end(), 1) == 0) {
                updateIntersections({});
                return;
            }
            const TopoResult r = changeMesh(mesh, faces, removed, pointRemoved);
            std::vector<label> changed;
            for (label f : exposed) changed.push_back(r.reverseFaceMap[static_cast<std::size_t>(f)]);
            applyChange(r, changed, engineOn);
        };
        auto splitMesh = [&](label nLayers, std::vector<label>& cellRegion, std::vector<label>& ownPatch,
                             const std::vector<label>& neiPatch) {
            const label nInt = mesh.nInternalFaces();
            const auto cells = quality::cellFaces(mesh);
            const bool esi24 = io::v2412Dialect();
            // v2412: the nearest start face's patch as a fall-back for the
            // exposed faces (meshRefinement::nearestFace: a topological
            // FaceCellWave from the faces with a patch, nLayers + 4 sweeps).
            std::vector<label> nearestOwnPatch;
            if (esi24 && nLayers > 0) {
                using TD = std::pair<label, label>;  // (distance, start face)
                std::vector<label> starts;
                std::vector<TD> startInfo;
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (ownPatch[static_cast<std::size_t>(f)] != -1) {
                        startInfo.push_back({0, static_cast<label>(starts.size())});
                        starts.push_back(f);
                    }
                std::vector<TD> faceInfo(static_cast<std::size_t>(mesh.nFaces()), TD{-1, -1}),
                    cellInfo(static_cast<std::size_t>(mesh.nCells), TD{-1, -1});
                faceCellWave(
                    mesh, cells, starts, startInfo, faceInfo, cellInfo, nLayers + 4,
                    [](label, label, const TD& nbr, TD& info) {
                        if (info.first != -1) return false;
                        info = nbr;
                        return true;
                    },
                    [](label, label, const TD& nbr, TD& info) {
                        if (info.first != -1) return false;
                        info = {nbr.first + 1, nbr.second};
                        return true;
                    },
                    [](const TD& a, const TD& b) { return a == b; });
                nearestOwnPatch.assign(static_cast<std::size_t>(mesh.nFaces()), -1);
                bool warned = false;
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    const TD& t = faceInfo[static_cast<std::size_t>(f)];
                    if (t.first == -1) {
                        if (!warned) {
                            const MeshGeometry g = computeGeometry(mesh);
                            std::cerr << "--> FOAM Warning : \n";
                            std::cout << "    From void Foam::meshRefinement::nearestFace(const Foam::labelUList&, "
                                         "const Foam::bitSet&, Foam::autoPtr<Foam::mapDistribute>&, "
                                         "Foam::labelList&, Foam::label) const\n    in file "
                                         "meshRefinement/meshRefinement.C at line 527\n    Did not visit some "
                                         "faces, e.g. face "
                                      << f << " at " << out.vec(g.faceCentres[static_cast<std::size_t>(f)]) << "\n";
                            warned = true;
                        }
                    } else {
                        nearestOwnPatch[static_cast<std::size_t>(f)] =
                            ownPatch[static_cast<std::size_t>(starts[static_cast<std::size_t>(t.second)])];
                    }
                }
            }
            for (label layer = 0; layer < nLayers; ++layer) {
                std::vector<label> pointBaffle(static_cast<std::size_t>(mesh.nPoints()), -1);
                for (label f = 0; f < nInt; ++f) {
                    const label ownR = cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label neiR =
                        cellRegion[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    label np = -2;
                    if (ownR == -1 && neiR != -1) {
                        np = std::max(defaultPatch, ownPatch[static_cast<std::size_t>(f)]);
                    } else if (ownR != -1 && neiR == -1) {
                        np = neiPatch[static_cast<std::size_t>(f)];
                        if (np == -1) np = std::max(defaultPatch, ownPatch[static_cast<std::size_t>(f)]);
                    }
                    if (np != -2)
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            pointBaffle[static_cast<std::size_t>(mesh.face(f)[k])] = np;
                }
                if (esi24) {
                    // v2412: a boundary face whose cell is KEPT marks its
                    // points (coupled patches as internal faces; refused).
                    for (const Patch& pp : mesh.patches)
                        if (pp.size > 0 && (pp.type == "cyclic" || pp.type == "cyclicSlip" || pp.type == "cyclicAMI" ||
                                            pp.type == "processor" || pp.type == "processorCyclic"))
                            io::refuse(kTool, "buffer layers next to coupled patch " + pp.name + " (v2412)");
                    for (label f = nInt; f < mesh.nFaces(); ++f)
                        if (cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] != -1)
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                pointBaffle[static_cast<std::size_t>(mesh.face(f)[k])] =
                                    std::max(defaultPatch, ownPatch[static_cast<std::size_t>(f)]);
                } else {
                    for (label f = nInt; f < mesh.nFaces(); ++f)
                        if (cellRegion[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] == -1)
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                pointBaffle[static_cast<std::size_t>(mesh.face(f)[k])] =
                                    std::max(defaultPatch, ownPatch[static_cast<std::size_t>(f)]);
                }
                syncCoupledPointMax(mesh, pointBaffle);
                // Points back to faces: the lowest point decides.
                std::vector<std::vector<label> > pointFaces(static_cast<std::size_t>(mesh.nPoints()));
                for (label f = 0; f < mesh.nFaces(); ++f)
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        pointFaces[static_cast<std::size_t>(mesh.face(f)[k])].push_back(f);
                for (label p = 0; p < mesh.nPoints(); ++p) {
                    if (pointBaffle[static_cast<std::size_t>(p)] == -1) continue;
                    for (label f : pointFaces[static_cast<std::size_t>(p)])
                        if (ownPatch[static_cast<std::size_t>(f)] == -1)
                            ownPatch[static_cast<std::size_t>(f)] = pointBaffle[static_cast<std::size_t>(p)];
                }
                syncCoupledFaceMax(mesh, ownPatch);
                // Faces to cells and back.
                std::vector<label> newOwnPatch = ownPatch;
                const label labelMax = std::numeric_limits<label>::max();
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    const label pf = ownPatch[static_cast<std::size_t>(f)];
                    if (pf == -1) continue;
                    auto take = [&](label c) {
                        if (cellRegion[static_cast<std::size_t>(c)] != -1) return;
                        cellRegion[static_cast<std::size_t>(c)] = labelMax;
                        for (label g : cells[static_cast<std::size_t>(c)])
                            if (ownPatch[static_cast<std::size_t>(g)] == -1)
                                newOwnPatch[static_cast<std::size_t>(g)] = pf;
                    };
                    take(mesh.owner[static_cast<std::size_t>(f)]);
                    if (f < nInt) take(mesh.neighbour[static_cast<std::size_t>(f)]);
                }
                ownPatch = std::move(newOwnPatch);
                syncCoupledFaceMax(mesh, ownPatch);
            }
            std::vector<char> removed(static_cast<std::size_t>(mesh.nCells), 0);
            label nKeep = 0;
            for (label c = 0; c < mesh.nCells; ++c) {
                removed[static_cast<std::size_t>(c)] = cellRegion[static_cast<std::size_t>(c)] == -1;
                if (!removed[static_cast<std::size_t>(c)]) ++nKeep;
            }
            if (of13) {
                // OpenFOAM 13 meshRefinement::splitMesh.
                std::cout << "Selecting all cells in regions containing any of the points in " << locations.size()
                          << "(";
                for (std::size_t k = 0; k < locations.size(); ++k) std::cout << (k ? " " : "") << out.vec(locations[k]);
                std::cout << ")\nSelected: " << nKeep << " cells.\n";
            } else {
                std::cout << "Keeping all cells containing inside points\nSelected for keeping : " << nKeep
                          << " cells.\n";
            }
            removeCellsExposed(removed, ownPatch, esi24 && nLayers > 0 ? &nearestOwnPatch : nullptr);
        };
        // snappyRefineDriver::surfaceProximityBlock (one iteration) ->
        // meshRefinement::removeGapCells: cells between close opposite
        // surfaces with blockLevel are removed.
        auto removeGapCells = [&]() {
            const label labelMaxV = std::numeric_limits<label>::max();
            std::vector<label> blockedSurfaces;
            for (std::size_t si = 0; si < surfaces.size(); ++si) {
                label m = labelMaxV;
                for (const RefRegion& rr : surfaces[si].regions) m = std::min(m, rr.blockLevel);
                if (m < labelMaxV) blockedSurfaces.push_back(static_cast<label>(si));
            }
            const MeshGeometry g = computeGeometry(mesh);
            const auto cellsF = quality::cellFaces(mesh);
            const label nInt = mesh.nInternalFaces();
            std::vector<char> refine(static_cast<std::size_t>(mesh.nCells), 0);
            label nRefine = 0;
            if (io::v2412Dialect()) {
                // v2412 meshRefinement::markFakeGapRefinement: candidate
                // faces grown by a wallPoints wave (markProximityCandidateFaces),
                // then a pair of opposite rays from every candidate cell
                // near a blocked surface (gap level (100 blockLevel 100),
                // mixed); cells whose rays hit close parallel surfaces.
                if (blockedSurfaces.size() != surfaces.size())
                    io::refuse(kTool, "blockLevel on only some refinementSurfaces (v2412)");
                std::vector<double> blockSize(static_cast<std::size_t>(nGlobalRegions), -1.0);
                double maxBlockSize = -1;
                for (label si : blockedSurfaces) {
                    const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                    for (std::size_t r = 0; r < rs.regions.size(); ++r) {
                        double& b = blockSize[static_cast<std::size_t>(rs.firstRegion) + r];
                        if (rs.regions[r].blockLevel != labelMaxV)
                            b = hex.level0Edge() / std::pow(2.0, double(rs.regions[r].blockLevel));
                        maxBlockSize = std::max(maxBlockSize, b);
                    }
                }
                std::vector<label> testFaces;
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (surfaceIndex[static_cast<std::size_t>(f)] != -1) testFaces.push_back(f);
                std::vector<label> neiLevel, minLevel;
                std::vector<Vec3> neiCc;
                calcNeighbourData(g, neiLevel, neiCc);
                // markProximityCandidateFaces
                {
                    std::vector<std::vector<label> > faceZones(surfaces.size());
                    for (label si : blockedSurfaces) {
                        Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                        if (sh.type != "triSurface") continue;
                        buildSideAddressing(sh);
                        std::vector<label> zone(sh.tf.size(), -1);
                        label nZones = 0;
                        for (std::size_t f0 = 0; f0 < sh.tf.size(); ++f0) {
                            if (zone[f0] != -1) continue;
                            std::vector<label> front{static_cast<label>(f0)};
                            zone[f0] = nZones;
                            while (!front.empty()) {
                                std::vector<label> next;
                                for (label f : front)
                                    for (label e : sh.faceEdges[static_cast<std::size_t>(f)]) {
                                        const auto& ef = sh.edgeFaces[static_cast<std::size_t>(e)];
                                        if (ef.size() == 1) continue;
                                        for (label nf : ef)
                                            if (zone[static_cast<std::size_t>(nf)] == -1) {
                                                zone[static_cast<std::size_t>(nf)] = nZones;
                                                next.push_back(nf);
                                            }
                                    }
                                front = std::move(next);
                            }
                            ++nZones;
                        }
                        if (nZones > 1) faceZones[static_cast<std::size_t>(si)] = std::move(zone);
                    }
                    std::vector<Vec3> start, end;
                    cellCellRays(g, neiLevel, neiCc, testFaces, start, end, minLevel);
                    struct WP {
                        std::vector<Vec3> origin;
                        std::vector<double> distSqr;
                        std::vector<std::array<label, 3> > surface;
                    };
                    std::vector<label> seeds;
                    std::vector<WP> seedInfo;
                    for (std::size_t i = 0; i < testFaces.size(); ++i) {
                        label s1 = -1, s2 = -1;
                        LineHit h1, h2;
                        Vec3 nearest = end[i];
                        for (label si : blockedSurfaces) {
                            const LineHit h =
                                lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                        start[i], nearest);
                            if (h.hit) {
                                s1 = si;
                                h1 = h;
                                nearest = h.p;
                            }
                        }
                        if (s1 == -1) continue;
                        s2 = s1;
                        h2 = h1;
                        nearest = h1.p;
                        for (label si : blockedSurfaces) {
                            const LineHit h =
                                lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                        end[i], nearest);
                            if (h.hit) {
                                s2 = si;
                                h2 = h;
                                nearest = h.p;
                            }
                        }
                        const label f = testFaces[i];
                        const Vec3& fc = g.faceCentres[static_cast<std::size_t>(f)];
                        WP w;
                        auto add = [&](label si, const LineHit& h) {
                            const Shape& sh =
                                shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                            const label reg = hitRegion(sh, h);
                            const auto& fz = faceZones[static_cast<std::size_t>(si)];
                            w.origin.push_back(h.p);
                            const Vec3 d = h.p - fc;
                            w.distSqr.push_back(dotV(d, d));
                            w.surface.push_back({si, reg, fz.empty() ? reg : fz[static_cast<std::size_t>(h.index)]});
                        };
                        add(s1, h1);
                        const bool same =
                            h1.index == h2.index && h1.p.x == h2.p.x && h1.p.y == h2.p.y && h1.p.z == h2.p.z;
                        if (h2.hit && !same) add(s2, h2);
                        seeds.push_back(f);
                        seedInfo.push_back(std::move(w));
                    }
                    // wallPoints::updateCell/updateFace with blocked
                    // (intersected) faces: an origin travels within three
                    // block sizes of itself.
                    auto upd = [&](const Vec3& pt, WP& info, const WP& nb) {
                        bool changed = false;
                        for (std::size_t i = 0; i < nb.surface.size(); ++i) {
                            const Vec3 d = pt - nb.origin[i];
                            const double dist2 = dotV(d, d);
                            const auto& ns = nb.surface[i];
                            const double bs = blockSize[static_cast<std::size_t>(
                                surfaces[static_cast<std::size_t>(ns[0])].firstRegion + ns[1])];
                            if (!(dist2 < (3 * bs) * (3 * bs))) continue;
                            const auto it = std::find(info.surface.begin(), info.surface.end(), ns);
                            if (it == info.surface.end()) {
                                info.origin.push_back(nb.origin[i]);
                                info.distSqr.push_back(dist2);
                                info.surface.push_back(ns);
                                changed = true;
                                continue;
                            }
                            const std::size_t idx = static_cast<std::size_t>(it - info.surface.begin());
                            const double diff = info.distSqr[idx] - dist2;
                            if (diff < 0) continue;
                            if (diff < fk::small() ||
                                (info.distSqr[idx] > fk::small() && diff / info.distSqr[idx] < 0.01))
                                continue;
                            info.distSqr[idx] = dist2;
                            info.origin[idx] = nb.origin[i];
                            info.surface[idx] = ns;
                            changed = true;
                        }
                        return changed;
                    };
                    std::vector<WP> faceInfo(static_cast<std::size_t>(mesh.nFaces())),
                        cellInfo(static_cast<std::size_t>(mesh.nCells));
                    faceCellWave(
                        mesh, cellsF, seeds, seedInfo, faceInfo, cellInfo, mesh.nCells,
                        [&](label c, label, const WP& nb, WP& info) {
                            return upd(g.cellCentres[static_cast<std::size_t>(c)], info, nb);
                        },
                        [&](label f, label, const WP& nb, WP& info) {
                            if (surfaceIndex[static_cast<std::size_t>(f)] != -1) return false;
                            return upd(g.faceCentres[static_cast<std::size_t>(f)], info, nb);
                        },
                        [](const WP& a, const WP& b) {
                            if (a.surface != b.surface || a.distSqr != b.distSqr || a.origin.size() != b.origin.size())
                                return false;
                            for (std::size_t i = 0; i < a.origin.size(); ++i)
                                if (!(a.origin[i].x == b.origin[i].x && a.origin[i].y == b.origin[i].y &&
                                      a.origin[i].z == b.origin[i].z))
                                    return false;
                            return true;
                        });
                    std::vector<char> isProx(static_cast<std::size_t>(mesh.nFaces()), 0);
                    for (label f : testFaces) isProx[static_cast<std::size_t>(f)] = 1;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (!cellInfo[static_cast<std::size_t>(c)].origin.empty())
                            for (label f : cellsF[static_cast<std::size_t>(c)]) isProx[static_cast<std::size_t>(f)] = 1;
                    testFaces.clear();
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (isProx[static_cast<std::size_t>(f)]) testFaces.push_back(f);
                }
                std::vector<char> isTestCell(static_cast<std::size_t>(mesh.nCells), 0);
                for (label f : testFaces) {
                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                    if (!refine[static_cast<std::size_t>(own)]) isTestCell[static_cast<std::size_t>(own)] = 1;
                    if (f < nInt) {
                        const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                        if (!refine[static_cast<std::size_t>(nei)]) isTestCell[static_cast<std::size_t>(nei)] = 1;
                    }
                }
                const auto& cl = curCellLevel();
                Rays r;
                std::vector<label> rayCell;
                label nTestCells = 0;
                for (label c = 0; c < mesh.nCells; ++c) {
                    if (!isTestCell[static_cast<std::size_t>(c)]) continue;
                    const Vec3& cc = g.cellCentres[static_cast<std::size_t>(c)];
                    // findNearestRegion over the blocked surfaces; the
                    // search's squared distance is the largest block size.
                    double minDistSqr = maxBlockSize;
                    label nearSurf = -1;
                    LineHit nearHit;
                    for (label si : blockedSurfaces) {
                        const LineHit h = nearestOnShape(
                            shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)], cc,
                            minDistSqr);
                        if (!h.hit) continue;
                        nearSurf = si;
                        nearHit = h;
                        const Vec3 d = h.p - cc;
                        minDistSqr = dotV(d, d);
                    }
                    if (nearSurf == -1) continue;
                    const Shape& sh =
                        shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(nearSurf)].geom)];
                    const GapInfo gi{100, regionAt(globalRegionOf(nearSurf, nearHit)).blockLevel, 100};
                    const label nRays = generateRays2(false, nearHit.p, hitNormal(sh, nearHit), gi, GAP_MIXED, cc,
                                                      cl[static_cast<std::size_t>(c)], r);
                    if (nRays > 0) {
                        ++nTestCells;
                        for (label j = 0; j < nRays; ++j) rayCell.push_back(c);
                    }
                }
                std::cout << "Selected " << nTestCells << " cells for testing out of " << mesh.nCells << "\n";
                for (std::size_t i = 0; i < r.start.size(); ++i) {
                    const GapHit a = nearestSurfaceHit(r.start[i], r.end[i]);
                    const GapHit b = nearestSurfaceHit(r.start2[i], r.end2[i]);
                    if (a.surf == -1 || b.surf == -1) continue;
                    const label c = rayCell[i];
                    if (refine[static_cast<std::size_t>(c)]) continue;
                    const Vec3 d = a.hit.p - b.hit.p;
                    const double d2 = dotV(d, d);
                    const double maxGap = std::max(blockSize[static_cast<std::size_t>(globalRegionOf(a.surf, a.hit))],
                                                   blockSize[static_cast<std::size_t>(globalRegionOf(b.surf, b.hit))]);
                    if (std::abs(dotV(a.normal, b.normal)) > gapPlanarCos && d2 < maxGap * maxGap) {
                        refine[static_cast<std::size_t>(c)] = 1;
                        ++nRefine;
                    }
                }
            } else
            // markProximityRefinementWave
            {
                // Zones of open triSurfaces split by their open edges.
                std::vector<std::vector<label> > faceZones(surfaces.size());
                for (label si : blockedSurfaces) {
                    Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                    if (sh.type != "triSurface") continue;
                    buildSideAddressing(sh);
                    std::vector<label> zone(sh.tf.size(), -1);
                    label nZones = 0;
                    for (std::size_t f0 = 0; f0 < sh.tf.size(); ++f0) {
                        if (zone[f0] != -1) continue;
                        std::vector<label> front{static_cast<label>(f0)};
                        zone[f0] = nZones;
                        while (!front.empty()) {
                            std::vector<label> next;
                            for (label f : front)
                                for (label e : sh.faceEdges[static_cast<std::size_t>(f)]) {
                                    const auto& ef = sh.edgeFaces[static_cast<std::size_t>(e)];
                                    if (ef.size() == 1) continue;  // open edge: border
                                    for (label nf : ef)
                                        if (zone[static_cast<std::size_t>(nf)] == -1) {
                                            zone[static_cast<std::size_t>(nf)] = nZones;
                                            next.push_back(nf);
                                        }
                                }
                            front = std::move(next);
                        }
                        ++nZones;
                    }
                    if (nZones > 1) faceZones[static_cast<std::size_t>(si)] = std::move(zone);
                }
                std::vector<double> regionToBlockSize(static_cast<std::size_t>(nGlobalRegions), 0.0);
                for (label si : blockedSurfaces) {
                    const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                    for (std::size_t r = 0; r < rs.regions.size(); ++r)
                        regionToBlockSize[static_cast<std::size_t>(rs.firstRegion) + r] =
                            hex.level0Edge() / std::pow(2.0, double(rs.regions[r].blockLevel));
                }
                std::vector<label> testFaces;
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (surfaceIndex[static_cast<std::size_t>(f)] != -1) testFaces.push_back(f);
                std::vector<label> neiLevel, minLevel;
                std::vector<Vec3> neiCc, start, end;
                calcNeighbourData(g, neiLevel, neiCc);
                cellCellRays(g, neiLevel, neiCc, testFaces, start, end, minLevel);
                struct WP {
                    std::vector<Vec3> origin;
                    std::vector<double> distSqr;
                    std::vector<std::array<label, 3> > surface;
                };
                std::vector<label> seeds;
                std::vector<WP> seedInfo;
                for (std::size_t i = 0; i < testFaces.size(); ++i) {
                    // findNearestIntersection over blockedSurfaces, both ways
                    label s1 = -1, s2 = -1;
                    LineHit h1, h2;
                    Vec3 nearest = end[i];
                    for (label si : blockedSurfaces) {
                        const LineHit h =
                            lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                    start[i], nearest);
                        if (h.hit) {
                            s1 = si;
                            h1 = h;
                            nearest = h.p;
                        }
                    }
                    if (s1 == -1) continue;
                    s2 = s1;
                    h2 = h1;
                    nearest = h1.p;
                    for (label si : blockedSurfaces) {
                        const LineHit h =
                            lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                    end[i], nearest);
                        if (h.hit) {
                            s2 = si;
                            h2 = h;
                            nearest = h.p;
                        }
                    }
                    const label f = testFaces[i];
                    const Vec3& fc = g.faceCentres[static_cast<std::size_t>(f)];
                    WP w;
                    auto add = [&](label si, const LineHit& h) {
                        const Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                        const label reg = hitRegion(sh, h);
                        const auto& fz = faceZones[static_cast<std::size_t>(si)];
                        w.origin.push_back(h.p);
                        const Vec3 d = fc - h.p;
                        w.distSqr.push_back(dotV(d, d));
                        w.surface.push_back({si, reg, fz.empty() ? reg : fz[static_cast<std::size_t>(h.index)]});
                    };
                    add(s1, h1);
                    const bool same = h1.index == h2.index && h1.p.x == h2.p.x && h1.p.y == h2.p.y && h1.p.z == h2.p.z;
                    if (h2.hit && !same) add(s2, h2);
                    seeds.push_back(f);
                    seedInfo.push_back(std::move(w));
                }
                auto upd = [](const Vec3& pt, WP& info, const WP& nb) {
                    bool changed = false;
                    for (std::size_t i = 0; i < nb.surface.size(); ++i) {
                        const auto it = std::find(info.surface.begin(), info.surface.end(), nb.surface[i]);
                        const Vec3 d = pt - nb.origin[i];
                        const double dist2 = dotV(d, d);
                        if (it == info.surface.end()) {
                            info.origin.push_back(nb.origin[i]);
                            info.distSqr.push_back(dist2);
                            info.surface.push_back(nb.surface[i]);
                            changed = true;
                            continue;
                        }
                        const std::size_t idx = static_cast<std::size_t>(it - info.surface.begin());
                        const double diff = info.distSqr[idx] - dist2;
                        if (diff < 0) continue;
                        if (diff < fk::small() || (info.distSqr[idx] > fk::small() && diff / info.distSqr[idx] < 0.01))
                            continue;
                        info.distSqr[idx] = dist2;
                        info.origin[idx] = nb.origin[i];
                        info.surface[idx] = nb.surface[i];
                        changed = true;
                    }
                    return changed;
                };
                std::vector<WP> faceInfo(static_cast<std::size_t>(mesh.nFaces())),
                    cellInfo(static_cast<std::size_t>(mesh.nCells));
                faceCellWave(
                    mesh, cellsF, seeds, seedInfo, faceInfo, cellInfo, mesh.nCells,
                    [&](label c, label, const WP& nb, WP& info) {
                        return upd(g.cellCentres[static_cast<std::size_t>(c)], info, nb);
                    },
                    [&](label f, label, const WP& nb, WP& info) {
                        return upd(g.faceCentres[static_cast<std::size_t>(f)], info, nb);
                    },
                    [](const WP& a, const WP& b) {
                        if (a.surface != b.surface || a.distSqr != b.distSqr || a.origin.size() != b.origin.size())
                            return false;
                        for (std::size_t i = 0; i < a.origin.size(); ++i)
                            if (!(a.origin[i].x == b.origin[i].x && a.origin[i].y == b.origin[i].y &&
                                  a.origin[i].z == b.origin[i].z))
                                return false;
                        return true;
                    });
                for (label c = 0; c < mesh.nCells; ++c) {
                    const WP& w = cellInfo[static_cast<std::size_t>(c)];
                    if (w.origin.empty()) continue;
                    const Vec3& cc = g.cellCentres[static_cast<std::size_t>(c)];
                    double smallGap = 0;
                    for (std::size_t i = 0; i < w.origin.size(); ++i)
                        for (std::size_t j = i + 1; j < w.origin.size(); ++j) {
                            const Vec3 di = cc - w.origin[i], dj = cc - w.origin[j];
                            const double maxDist = std::max(std::sqrt(dotV(di, di)), std::sqrt(dotV(dj, dj)));
                            if (dotV(di, dj) < 0) {
                                const label gi =
                                    surfaces[static_cast<std::size_t>(w.surface[i][0])].firstRegion + w.surface[i][1];
                                const label gj =
                                    surfaces[static_cast<std::size_t>(w.surface[j][0])].firstRegion + w.surface[j][1];
                                const double maxSize = std::max(regionToBlockSize[static_cast<std::size_t>(gi)],
                                                                regionToBlockSize[static_cast<std::size_t>(gj)]);
                                const Vec3 dij = w.origin[i] - w.origin[j];
                                if (dotV(dij, dij) < (2 * maxSize) * (2 * maxSize))
                                    smallGap = std::max(smallGap, maxDist);
                            }
                        }
                    if (smallGap > fk::small() && !refine[static_cast<std::size_t>(c)]) {
                        refine[static_cast<std::size_t>(c)] = 1;
                        ++nRefine;
                    }
                }
            }
            std::cout << "Marked for blocking due to close opposite surfaces         : " << nRefine << " cells.\n";
            const label growIter = refineDict.getOrDefault<label>("nFilterIter", 2);
            if (growIter) {
                const auto& cl = curCellLevel();
                const std::vector<char> oldRefine = refine;
                auto markOutsideFaces = [&](bool useLevels, std::vector<char>& isOutside) {
                    isOutside.assign(static_cast<std::size_t>(mesh.nFaces()), 0);
                    for (label f = 0; f < nInt; ++f) {
                        const label o = mesh.owner[static_cast<std::size_t>(f)],
                                    n = mesh.neighbour[static_cast<std::size_t>(f)];
                        const bool sameLevel =
                            !useLevels || cl[static_cast<std::size_t>(o)] == cl[static_cast<std::size_t>(n)];
                        if (sameLevel && (refine[static_cast<std::size_t>(o)] != refine[static_cast<std::size_t>(n)]))
                            isOutside[static_cast<std::size_t>(f)] = 1;
                    }
                    // Boundary faces: the swapped neighbour value of an
                    // uncoupled face is the owner's own, so never outside.
                };
                auto countFaceDirs = [&](const std::vector<char>& isOutside, label c) {
                    bool have[3] = {false, false, false};
                    for (label f : cellsF[static_cast<std::size_t>(c)]) {
                        if (!isOutside[static_cast<std::size_t>(f)]) continue;
                        const Vec3& n = g.faceAreas[static_cast<std::size_t>(f)];
                        const double m2 = dotV(n, n);
                        if (m2 <= fk::rootVSmall()) continue;  // ROOTVSMALL
                        const double comp[3] = {n.x, n.y, n.z};
                        for (int d = 0; d < 3; ++d)
                            if (comp[d] * comp[d] > 0.99 * m2) {
                                have[d] = true;
                                break;
                            }
                    }
                    return label(have[0]) + label(have[1]) + label(have[2]);
                };
                std::vector<char> isOutside;
                for (label it = 0; it < growIter; ++it) {
                    markOutsideFaces(true, isOutside);
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (!refine[static_cast<std::size_t>(c)] && countFaceDirs(isOutside, c) == 3) {
                            refine[static_cast<std::size_t>(c)] = 1;
                            ++nRefine;
                        }
                }
                for (label it = 0; it < growIter; ++it) {
                    markOutsideFaces(false, isOutside);
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (refine[static_cast<std::size_t>(c)] && !oldRefine[static_cast<std::size_t>(c)] &&
                            countFaceDirs(isOutside, c) >= 3) {
                            refine[static_cast<std::size_t>(c)] = 0;
                            --nRefine;
                        }
                }
                std::cout << "Marked for blocking after filtering                        : " << nRefine << " cells.\n";
            }
            // nearestIntersection(unnamedSurfaces, defaultRegion): per face
            // the region reached first by a topological wave from the
            // intersected faces.
            if (unnamedSurfaces.empty()) io::refuse(kTool, "blockLevel without unnamed surfaces");
            const label defaultRegion = surfaces[static_cast<std::size_t>(unnamedSurfaces[0])].firstRegion;
            std::vector<label> nearestRegion(static_cast<std::size_t>(mesh.nFaces()), defaultRegion);
            {
                std::vector<label> testFaces;
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (surfaceIndex[static_cast<std::size_t>(f)] != -1) testFaces.push_back(f);
                std::vector<label> neiLevel, minLevel;
                std::vector<Vec3> neiCc, start, end;
                calcNeighbourData(g, neiLevel, neiCc);
                cellCellRays(g, neiLevel, neiCc, testFaces, start, end, minLevel);
                struct TopoD {
                    label data = -1, distance = -1;
                };
                std::vector<label> seeds;
                std::vector<TopoD> seedInfo;
                for (std::size_t i = 0; i < testFaces.size(); ++i) {
                    label s1 = -1, s2 = -1;
                    LineHit h1, h2;
                    Vec3 nearest = end[i];
                    for (label si : unnamedSurfaces) {
                        const LineHit h =
                            lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                    start[i], nearest);
                        if (h.hit) {
                            s1 = si;
                            h1 = h;
                            nearest = h.p;
                        }
                    }
                    s2 = s1;
                    h2 = h1;
                    nearest = s1 != -1 ? h1.p : end[i];
                    for (label si : unnamedSurfaces) {
                        const LineHit h =
                            lineAny(shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)],
                                    end[i], nearest);
                        if (h.hit) {
                            s2 = si;
                            h2 = h;
                            nearest = h.p;
                        }
                    }
                    if (s1 != -1) {
                        seeds.push_back(testFaces[i]);
                        seedInfo.push_back(TopoD{globalRegionOf(s1, h1), 0});
                    } else if (s2 != -1) {
                        seeds.push_back(testFaces[i]);
                        seedInfo.push_back(TopoD{globalRegionOf(s2, h2), 0});
                    }
                }
                std::vector<TopoD> faceData(static_cast<std::size_t>(mesh.nFaces())),
                    cellData(static_cast<std::size_t>(mesh.nCells));
                faceCellWave(
                    mesh, cellsF, seeds, seedInfo, faceData, cellData, mesh.nCells + 1,
                    [](label, label, const TopoD& nb, TopoD& info) {
                        if (info.distance != -1) return false;
                        info = nb;
                        ++info.distance;
                        return true;
                    },
                    [](label, label, const TopoD& nb, TopoD& info) {
                        if (info.distance != -1) return false;
                        info = nb;
                        return true;
                    },
                    [](const TopoD& a, const TopoD& b) { return a.data == b.data && a.distance == b.distance; });
                bool warned = false;
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    if (faceData[static_cast<std::size_t>(f)].distance == -1) {
                        if (!warned)
                            io::refuse(kTool, "gap blocking where the region wave misses faces (v1912 warning)");
                        warned = true;
                    } else {
                        nearestRegion[static_cast<std::size_t>(f)] = faceData[static_cast<std::size_t>(f)].data;
                    }
                }
            }
            std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
            for (label f = 0; f < mesh.nFaces(); ++f)
                facePatch[static_cast<std::size_t>(f)] =
                    globalToPatch[static_cast<std::size_t>(nearestRegion[static_cast<std::size_t>(f)])];
            removeCellsExposed(refine, facePatch);
        };
        if (wantRefine && minRefineCells != -1) {
            label minBlock = std::numeric_limits<label>::max();
            for (const RefSurface& rs : surfaces)
                for (const RefRegion& rr : rs.regions) minBlock = std::min(minBlock, rr.blockLevel);
            if (minBlock != std::numeric_limits<label>::max()) {
                std::cout << "\nGap blocking iteration 0\n------------------------\n\n";
                removeGapCells();
            }
        }
        if (wantRefine) {
            // snappyRefineDriver::removeInsideCells.
            auto removeInsideCells = [&](label nBuffer) {
                // (v2412: nothing without limit shells and buffer layers, and
                // the limit-shell pass only with limit shells.)
                const bool esi24 = io::v2412Dialect();
                if (esi24 && limitShells.empty() && nBuffer == 0) return;
                std::cout
                    << "\nRemoving mesh beyond surface intersections\n------------------------------------------\n\n";
                if (!esi24 || !limitShells.empty()) {
                    // removeLimitShells: the cells in limit shells of level -1 go
                    // (v1912 passes nErodeCellZones = 1 here) ...
                    std::vector<label> ownPatch, neiPatch;
                    getBafflePatches(ownPatch, neiPatch, 1);
                    std::vector<label> cellRegion(static_cast<std::size_t>(mesh.nCells), 0);
                    if (!limitShells.empty()) {
                        const MeshGeometry g = computeGeometry(mesh);
                        for (label c = 0; c < mesh.nCells; ++c)
                            if (limitShellAt(g.cellCentres[static_cast<std::size_t>(c)], -1) != -1)
                                cellRegion[static_cast<std::size_t>(c)] = -1;
                    }
                    splitMesh(nBuffer, cellRegion, ownPatch, neiPatch);
                }
                {
                    // ... then the cells not reachable from locationInMesh.
                    std::vector<label> ownPatch, neiPatch;
                    getBafflePatches(ownPatch, neiPatch, nErodeCellZone);
                    std::vector<char> blocked(static_cast<std::size_t>(mesh.nFaces()), 0);
                    for (std::size_t f = 0; f < blocked.size(); ++f)
                        blocked[f] = ownPatch[f] != -1 || neiPatch[f] != -1;
                    label nRegions = 0;
                    std::vector<label> cellRegion = cellRegions(mesh, nRegions, blocked);
                    const std::vector<char> keep = keepRegions(cellRegion, nRegions, blocked);
                    for (label& r : cellRegion)
                        if (!keep[static_cast<std::size_t>(r)]) r = -1;
                    splitMesh(nBuffer, cellRegion, ownPatch, neiPatch);
                }
            };
            if (of13) {
                std::cout
                    << "\nRemoving mesh beyond surface intersections\n------------------------------------------\n\n";
                // OpenFOAM 13 splitMesh: regions split by the faces whose cell
                // centre ray meets the unnamed surfaces at both ends; the
                // regions holding an inside point are kept, one buffer layer.
                std::vector<label> r1, r2, cz;
                zonify(r1, r2, cz, nullptr, nullptr, true, -2, 0, true);
                std::vector<label> ownPatch(r1.size(), -1), neiPatch(r1.size(), -1);
                std::vector<char> blocked(r1.size(), 0);
                for (std::size_t f = 0; f < r1.size(); ++f) {
                    if (r1[f] == -1 || r2[f] == -1) continue;
                    ownPatch[f] = globalToPatch[static_cast<std::size_t>(r1[f])];
                    neiPatch[f] = globalToPatch[static_cast<std::size_t>(r2[f])];
                    blocked[f] = 1;
                }
                label nRegions = 0;
                std::vector<label> cellRegion = cellRegions(mesh, nRegions, blocked);
                const std::vector<char> keep = keepRegions(cellRegion, nRegions);
                for (label& r : cellRegion)
                    if (!keep[static_cast<std::size_t>(r)]) r = -1;
                splitMesh(1, cellRegion, ownPatch, neiPatch);
            } else {
                removeInsideCells(1);
            }

            // snappyRefineDriver::bigGapOnlyRefine (spreadGapSize): skipped when
            // the overall maximum gap level is 0 (the maximum of two empty
            // gap-level lists is labelMin, so it runs without surfaces and
            // shells and selects nothing).
            if (std::max(surfMaxGap, shellMaxGap) != 0) {
                const label overallMaxGap = std::max(surfMaxGap, shellMaxGap);
                for (label iter = 0; iter < 100; ++iter) {
                    std::cout << "\nBig gap refinement iteration " << iter << "\n------------------------------\n\n";
                    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                    if (mesh.nCells >= maxGlobalCells) {
                        std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells << ".\n";
                    } else if (gapPlanarCos >= -1 && gapPlanarCos <= 1 && shellMaxGap > 0) {
                        const label nGap = markInternalGapRefinement(true, flags);
                        std::cout << "Marked for refinement due to opposite surfaces             : " << nGap
                                  << " cells.\n";
                    }
                    unmarkLimitShells(flags);
                    hex.consistentRefinement(flags);
                    std::vector<label> toRefine;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                    const label n = static_cast<label>(toRefine.size());
                    if (refineStop(n, n == 0 || (iter >= overallMaxGap && n <= minRefineCells), "refinement")) break;
                    refineCells(toRefine, "big gap refinement iteration " + std::to_string(iter));
                }
            }

            // Shell refinement.
            label overallMaxShellLevel = 0;
            for (const Shell& s : shells) overallMaxShellLevel = std::max(overallMaxShellLevel, s.level);
            if (maxGlobalCells <= 0) fatal("maxGlobalCells must be positive");
            userFaceData.assign(static_cast<std::size_t>(mesh.nFaces()), -1);
            for (std::size_t f = 0; f < userFaceData.size(); ++f)
                if (surfaceIndex[f] != -1) userFaceData[f] = 0;
            for (label iter = 0; iter < 100; ++iter) {
                std::cout << "\nShell refinement iteration " << iter << "\n----------------------------\n\n";
                std::vector<label> candidates;
                if (mesh.nCells >= maxGlobalCells) {
                    std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells << ".\n";
                } else {
                    const MeshGeometry g = computeGeometry(mesh);
                    const auto& lv = hex.cellLevel();
                    std::vector<char> marked(static_cast<std::size_t>(mesh.nCells), 0);
                    // markInternalDistanceToFeatureRefinement (only with a
                    // feature distance above 0): the level band of the distance
                    // to the nearest feature edge.
                    label nDist = 0;
                    {
                        double maxDist = -1e300;
                        for (const Feature& ft : features)
                            for (double d : ft.distances) maxDist = std::max(maxDist, d);
                        if (maxDist > 0) {
                            std::vector<label> fl(lv.begin(), lv.end());
                            for (const Feature& ft : features) {
                                for (label c = 0; c < mesh.nCells; ++c) {
                                    const std::size_t cs = static_cast<std::size_t>(c);
                                    double candDistSqr = -1;
                                    for (std::size_t li = ft.levels.size(); li-- > 0;)
                                        if (ft.levels[li] > fl[cs]) {
                                            candDistSqr = ft.distances[li] * ft.distances[li];
                                            break;
                                        }
                                    if (candDistSqr < 0) continue;
                                    const Vec3 p = g.cellCentres[cs];
                                    double best = candDistSqr;
                                    bool hit = false;
                                    for (const auto& e : ft.edges) {
                                        const Vec3 a = ft.pts[static_cast<std::size_t>(e[0])];
                                        const Vec3 b = ft.pts[static_cast<std::size_t>(e[1])];
                                        const Vec3 ab = b - a;
                                        const double l2 = dotV(ab, ab);
                                        double t = l2 > fk::vSmall() ? dotV(p - a, ab) / l2 : 0;
                                        t = std::min(1.0, std::max(0.0, t));
                                        const Vec3 q{a.x + t * ab.x, a.y + t * ab.y, a.z + t * ab.z};
                                        const Vec3 dq = p - q;
                                        const double d2 = dotV(dq, dq);
                                        if (d2 < best) {
                                            best = d2;
                                            hit = true;
                                        }
                                    }
                                    if (!hit) continue;
                                    const double d = std::sqrt(best);
                                    label minDistI = -1;
                                    for (std::size_t k = 0; k < ft.distances.size(); ++k)
                                        if (ft.distances[k] < d) minDistI = static_cast<label>(k);
                                    fl[cs] = ft.levels[static_cast<std::size_t>(minDistI + 1)];
                                }
                            }
                            for (label c = 0; c < mesh.nCells; ++c)
                                if (fl[static_cast<std::size_t>(c)] > lv[static_cast<std::size_t>(c)]) {
                                    marked[static_cast<std::size_t>(c)] = 1;
                                    ++nDist;
                                }
                        }
                    }
                    std::cout << "Marked for refinement due to distance to explicit features : " << nDist
                              << " cells.\n";
                    std::vector<label> maxLevel(lv.begin(), lv.end());
                    if (of13) {
                        for (label c = 0; c < mesh.nCells; ++c)
                            if (!marked[static_cast<std::size_t>(c)])  // only cells not yet marked are tested
                                maxLevel[static_cast<std::size_t>(c)] = shellLevelAt(
                                    g.cellCentres[static_cast<std::size_t>(c)], maxLevel[static_cast<std::size_t>(c)]);
                    } else {
                        for (const Shell& s : shells)
                            for (label c = 0; c < mesh.nCells; ++c)
                                maxLevel[static_cast<std::size_t>(c)] =
                                    raiseByShell(s, g.cellCentres[static_cast<std::size_t>(c)],
                                                 maxLevel[static_cast<std::size_t>(c)]);
                    }
                    label nShell = 0;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (!marked[static_cast<std::size_t>(c)] &&
                            maxLevel[static_cast<std::size_t>(c)] > lv[static_cast<std::size_t>(c)]) {
                            marked[static_cast<std::size_t>(c)] = 1;
                            ++nShell;
                        }
                    std::cout << "Marked for refinement due to refinement shells             : " << nShell
                              << " cells.\n";
                    unmarkLimitShells(marked);
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (marked[static_cast<std::size_t>(c)]) candidates.push_back(c);
                }
                const auto cells = quality::cellFaces(mesh);
                std::vector<label> bFaces, bPoints;
                for (std::size_t f = 0; f < userFaceData.size(); ++f)
                    if (userFaceData[f] == 0) bFaces.push_back(static_cast<label>(f));
                {
                    std::vector<char> on(static_cast<std::size_t>(mesh.nPoints()), 0);
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (surfaceIndex[static_cast<std::size_t>(f)] != -1)
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                on[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                    for (std::size_t p = 0; p < on.size(); ++p)
                        if (on[p]) bPoints.push_back(static_cast<label>(p));
                }
                std::vector<label> toRefine;
                if (nBufferLayers <= 2) {
                    toRefine = consistentSlowRefinement(mesh, cells, hex.cellLevel(), nBufferLayers, candidates, bFaces,
                                                        1, bPoints);
                } else {
                    const MeshGeometry g = computeGeometry(mesh);
                    toRefine = consistentSlowRefinement2(mesh, cells, hex.cellLevel(), hex.level0Edge(), nBufferLayers,
                                                         candidates, bFaces, g.cellCentres, g.faceCentres);
                }
                const label n = static_cast<label>(toRefine.size());
                if (refineStop(n, n == 0 || (iter >= overallMaxShellLevel && n <= minRefineCells),
                               "internal refinement"))
                    break;
                refineCells(toRefine, "shell refinement iteration " + std::to_string(iter));
            }
            userFaceData.clear();

            // Cells in limit shells of level -1 that refinement exposed, no
            // buffer layer this time.
            if (!limitShells.empty()) removeInsideCells(0);

            // Dangling coarse cells (21: 1 coarse + 5 refined faces, 24: 6
            // refined faces).
            for (label nFaces : {21, 24}) {
                for (label iter = 0; iter < 100; ++iter) {
                    std::cout << "\nDangling coarse cells refinement iteration " << iter
                              << "\n--------------------------------------------\n\n";
                    const auto cells = quality::cellFaces(mesh);
                    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                    for (label c = 0; c < mesh.nCells; ++c) {
                        label nInt = 0;
                        for (label f : cells[static_cast<std::size_t>(c)])
                            if (f < mesh.nInternalFaces()) ++nInt;
                        if (nInt == nFaces) flags[static_cast<std::size_t>(c)] = 1;
                    }
                    hex.consistentRefinement(flags);
                    std::vector<label> toRefine;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                    const label n = static_cast<label>(toRefine.size());
                    if (refineStop(n, n == 0 || (iter >= 1 && n <= minRefineCells), "refinement")) break;
                    refineCells(toRefine, "coarse cell refinement iteration " + std::to_string(iter));
                }
            }
            if (interfaceRefine) {
                // Cells with a surface-hit face of a higher level than the cell
                // and another surface-hit face pointing the opposite way (outward
                // normals more than 135 degrees apart).
                const double oppositeCos = std::cos(135.0 * 3.14159265358979323846 / 180.0);
                const bool esi24Interface = io::v2412Dialect();
                for (label iter = 0; iter < 100; ++iter) {
                    std::cout << "\nRefinement transition refinement iteration " << iter
                              << "\n--------------------------------------------\n\n";
                    const auto cells = quality::cellFaces(mesh);
                    const MeshGeometry g = computeGeometry(mesh);
                    const auto& cl = hex.cellLevel();
                    const auto& pl = hex.pointLevel();
                    auto faceLevel = [&](label f) -> label {
                        const label n = mesh.faceSize(f);
                        const label* v = mesh.face(f);
                        if (n <= 4) {
                            label best = std::numeric_limits<label>::min();
                            for (label i = 0; i < n; ++i) best = std::max(best, pl[static_cast<std::size_t>(v[i])]);
                            return best;
                        }
                        const label own = cl[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                        auto anchors = [&](label lvl) {
                            label k = 0;
                            for (label i = 0; i < n; ++i) k += pl[static_cast<std::size_t>(v[i])] <= lvl;
                            return k;
                        };
                        if (anchors(own) == 4) return own;
                        if (anchors(own + 1) == 4) return own + 1;
                        return -1;
                    };
                    auto outward = [&](label c, label f) {
                        Vec3 a = g.faceAreas[static_cast<std::size_t>(f)];
                        const double m = std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
                        a = Vec3{a.x / m, a.y / m, a.z / m};
                        if (mesh.owner[static_cast<std::size_t>(f)] != c) a = Vec3{-a.x, -a.y, -a.z};
                        return a;
                    };
                    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                    for (label c = 0; c < mesh.nCells; ++c) {
                        const auto& cF = cells[static_cast<std::size_t>(c)];
                        const label cLevel = cl[static_cast<std::size_t>(c)];
                        bool transition = false;
                        for (label f : cF)
                            if (surfaceIndex[static_cast<std::size_t>(f)] != -1 && faceLevel(f) != cLevel)
                                transition = true;
                        if (!transition) continue;
                        bool found = false;
                        for (label f : cF) {
                            if (surfaceIndex[static_cast<std::size_t>(f)] == -1 || faceLevel(f) <= cLevel) continue;
                            const Vec3 n = outward(c, f);
                            for (label f2 : cF) {
                                if (f2 == f || surfaceIndex[static_cast<std::size_t>(f2)] == -1) continue;
                                // (v2412: the opposite face finer too.)
                                if (esi24Interface && faceLevel(f2) <= cLevel) continue;
                                const Vec3 n2 = outward(c, f2);
                                if (n.x * n2.x + n.y * n2.y + n.z * n2.z < oppositeCos) {
                                    found = true;
                                    break;
                                }
                            }
                            if (found) break;
                        }
                        if (found) flags[static_cast<std::size_t>(c)] = 1;
                    }
                    hex.consistentRefinement(flags);
                    std::vector<label> toRefine;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                    const label n = static_cast<label>(toRefine.size());
                    if (refineStop(n, n == 0 || (iter >= 1 && n <= minRefineCells), "refinement")) break;
                    refineCells(toRefine, "interface cell refinement iteration " + std::to_string(iter));
                }
            }
            // snappyRefineDriver::directionalShellRefine: cells of the selected
            // levels inside (outside) shells with levelIncrement are split in
            // two, x, y then z, until their directional level reaches level +
            // increment; cutting by meshCutter, so the mesh leaves hexRef8.
            {
                label overallMin = std::numeric_limits<label>::max(), overallMax = std::numeric_limits<label>::min();
                for (const Shell& sh : shells) {
                    overallMin = std::min(overallMin, sh.dirMin);
                    overallMax = std::max(overallMax, sh.dirMax);
                }
                if (overallMin <= overallMax) {
                    std::vector<std::array<label, 3> > dirCellLevel(static_cast<std::size_t>(mesh.nCells));
                    for (label c = 0; c < mesh.nCells; ++c) {
                        const label l = curCellLevel()[static_cast<std::size_t>(c)];
                        dirCellLevel[static_cast<std::size_t>(c)] = {l, l, l};
                    }
                    for (label iter = 0; iter < 100; ++iter) {
                        std::cout << "\nDirectional shell refinement iteration " << iter
                                  << "\n----------------------------------------\n\n";
                        label nAllRefine = 0;
                        for (int dir = 0; dir < 3; ++dir) {
                            std::vector<label> currentLevel(static_cast<std::size_t>(mesh.nCells));
                            for (label c = 0; c < mesh.nCells; ++c)
                                currentLevel[static_cast<std::size_t>(c)] =
                                    dirCellLevel[static_cast<std::size_t>(c)][static_cast<std::size_t>(dir)];
                            // meshRefinement::directionalRefineCandidates
                            std::vector<char> refine(static_cast<std::size_t>(mesh.nCells), 0);
                            if (mesh.nCells >= maxGlobalCells) {
                                std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells
                                          << ".\n";
                            } else {
                                const MeshGeometry g = computeGeometry(mesh);
                                const auto& cl = curCellLevel();
                                for (const Shell& sh : shells) {
                                    const label add = sh.dirIncrement[static_cast<std::size_t>(dir)];
                                    const Shape& shape = shapes[static_cast<std::size_t>(sh.geom)];
                                    for (label c = 0; c < mesh.nCells; ++c) {
                                        const label level = cl[static_cast<std::size_t>(c)];
                                        if (level >= sh.dirMin && level <= sh.dirMax &&
                                            currentLevel[static_cast<std::size_t>(c)] < level + add &&
                                            shape.inside(g.cellCentres[static_cast<std::size_t>(c)]) == sh.inside)
                                            refine[static_cast<std::size_t>(c)] = 1;
                                    }
                                }
                                unmarkLimitShells(refine);
                            }
                            // hexRef8::consistentRefinement(currentLevel, cells, maxSet true)
                            for (;;) {
                                label nChanged = 0;
                                for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                                    const label own = mesh.owner[static_cast<std::size_t>(f)];
                                    const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                                    const label ol = currentLevel[static_cast<std::size_t>(own)] +
                                                     refine[static_cast<std::size_t>(own)];
                                    const label nl = currentLevel[static_cast<std::size_t>(nei)] +
                                                     refine[static_cast<std::size_t>(nei)];
                                    if (ol > nl + 1) {
                                        refine[static_cast<std::size_t>(nei)] = 1;
                                        ++nChanged;
                                    } else if (nl > ol + 1) {
                                        refine[static_cast<std::size_t>(own)] = 1;
                                        ++nChanged;
                                    }
                                }
                                if (nChanged == 0) break;
                            }
                            std::vector<label> cellsToRefine;
                            for (label c = 0; c < mesh.nCells; ++c)
                                if (refine[static_cast<std::size_t>(c)]) cellsToRefine.push_back(c);
                            std::cout << "Determined cells to refine in = " << timer.increment() << " s\n";
                            static const char* names[3] = {"x", "y", "z"};
                            std::cout << "Selected for direction " << names[dir]
                                      << " refinement : " << cellsToRefine.size() << " cells (out of " << mesh.nCells
                                      << ")\n";
                            nAllRefine += static_cast<label>(cellsToRefine.size());
                            if (cellsToRefine.empty()) continue;
                            // meshRefinement::directionalRefine
                            Vec3 refDir{0, 0, 0};
                            (dir == 0 ? refDir.x : dir == 1 ? refDir.y : refDir.z) = 1;
                            cutter::CutResult cut;
                            try {
                                cut = cutter::cutCells(mesh, computeGeometry(mesh).cellCentres, cellsToRefine, refDir);
                            } catch (const std::runtime_error& e) {
                                io::refuse(kTool,
                                           std::string("directional refinement with this cut (") + e.what() + ")");
                            }
                            if (engineOn) {
                                fixedCellLevel = hex.cellLevel();
                                fixedPointLevel = hex.pointLevel();
                                engineOn = false;
                            }
                            const label nC = mesh.nCells, nP = mesh.nPoints();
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
                            const TopoResult r =
                                changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                                           std::vector<char>(ext.points.size(), 0));
                            auto cellMaster = [&](label o) {
                                return o < nC ? o : cut.addedCellMaster[static_cast<std::size_t>(o - nC)];
                            };
                            std::vector<label> cz, cl2, pz, pl2, fz, si;
                            std::vector<char> ff;
                            std::vector<std::array<label, 3> > dcl;
                            std::vector<char> isRefine(static_cast<std::size_t>(nC), 0);
                            for (label c : cellsToRefine) isRefine[static_cast<std::size_t>(c)] = 1;
                            for (label o : r.cellMap) {
                                const label mc = cellMaster(o);
                                cz.push_back(st.cellZone[static_cast<std::size_t>(mc)]);
                                cl2.push_back(fixedCellLevel[static_cast<std::size_t>(mc)]);
                                auto d = dirCellLevel[static_cast<std::size_t>(mc)];
                                if (isRefine[static_cast<std::size_t>(mc)]) ++d[static_cast<std::size_t>(dir)];
                                dcl.push_back(d);
                            }
                            for (label o : r.pointMap) {
                                if (o < nP) {
                                    pz.push_back(st.pointZone[static_cast<std::size_t>(o)]);
                                    pl2.push_back(fixedPointLevel[static_cast<std::size_t>(o)]);
                                } else {
                                    pz.push_back(-1);
                                    pl2.push_back(fixedPointLevel[static_cast<std::size_t>(
                                                      cut.newPointMaster[static_cast<std::size_t>(o - nP)])] +
                                                  1);
                                }
                            }
                            for (label o : r.faceMap) {
                                fz.push_back(o >= 0 ? st.faceZone[static_cast<std::size_t>(o)] : -1);
                                ff.push_back(o >= 0 ? st.faceFlip[static_cast<std::size_t>(o)] : 0);
                                si.push_back(o >= 0 ? surfaceIndex[static_cast<std::size_t>(o)] : -1);
                            }
                            // meshRefinement::getChangedFaces
                            const auto nCellsF = quality::cellFaces(r.mesh);
                            std::vector<char> changed(static_cast<std::size_t>(r.mesh.nFaces()), 0);
                            auto touched = [&](label c) {
                                return isRefine[static_cast<std::size_t>(
                                           cellMaster(r.cellMap[static_cast<std::size_t>(c)]))] != 0;
                            };
                            auto markCell = [&](label c) {
                                for (label f : nCellsF[static_cast<std::size_t>(c)])
                                    changed[static_cast<std::size_t>(f)] = 1;
                            };
                            for (label f = 0; f < r.mesh.nInternalFaces(); ++f)
                                if (touched(r.mesh.owner[static_cast<std::size_t>(f)]) ||
                                    touched(r.mesh.neighbour[static_cast<std::size_t>(f)])) {
                                    markCell(r.mesh.owner[static_cast<std::size_t>(f)]);
                                    markCell(r.mesh.neighbour[static_cast<std::size_t>(f)]);
                                }
                            for (label f = r.mesh.nInternalFaces(); f < r.mesh.nFaces(); ++f)
                                if (touched(r.mesh.owner[static_cast<std::size_t>(f)]))
                                    markCell(r.mesh.owner[static_cast<std::size_t>(f)]);
                            mesh = r.mesh;
                            st.cellZone = std::move(cz);
                            st.pointZone = std::move(pz);
                            st.faceZone = std::move(fz);
                            st.faceFlip = std::move(ff);
                            surfaceIndex = std::move(si);
                            fixedCellLevel = std::move(cl2);
                            fixedPointLevel = std::move(pl2);
                            dirCellLevel = std::move(dcl);
                            std::vector<label> changedFaces;
                            for (label f = 0; f < mesh.nFaces(); ++f)
                                if (changed[static_cast<std::size_t>(f)]) changedFaces.push_back(f);
                            updateIntersections(changedFaces);
                            std::cout << "Refined mesh in = " << timer.increment() << " s\n";
                        }
                        if (nAllRefine == 0) {
                            std::cout << "Stopping refining since no cells selected.\n\n";
                            break;
                        }
                        printMeshInfo("After directional refinement iteration " + std::to_string(iter));
                    }
                    if (!engineOn)
                        for (label c = 0; c < mesh.nCells; ++c) {
                            const auto& d = dirCellLevel[static_cast<std::size_t>(c)];
                            fixedCellLevel[static_cast<std::size_t>(c)] = std::max({d[0], d[1], d[2]});
                        }
                }
            }
        }  // wantRefine

        // ------------------------------------------------------------ baffles and zones
        // meshRefinement::createBaffles: an internal face with ownPatch
        // becomes a boundary face of its owner and gets a reversed copy for
        // its neighbour (neiPatch); a boundary face moves to ownPatch. The
        // faces of the cells next to them are retested.
        auto createBaffles = [&](const std::vector<label>& ownPatch, const std::vector<label>& neiPatch) {
            std::vector<TopoFace> faces = topoFaces(mesh);
            const label nInt = mesh.nInternalFaces();
            label nBaffles = 0;
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const label op = ownPatch[static_cast<std::size_t>(f)];
                if (op == -1) continue;
                TopoFace& t = faces[static_cast<std::size_t>(f)];
                ++nBaffles;
                if (f < nInt) {
                    const label np = neiPatch[static_cast<std::size_t>(f)];
                    if (np == -1) fatal("No neighbour patch for internal face " + std::to_string(f));
                    TopoFace dup;
                    dup.v = reverseFace(t.v);
                    dup.own = t.nei;
                    dup.patch = np;
                    dup.master = f;
                    t.nei = -1;
                    t.patch = op;
                    faces.push_back(std::move(dup));
                } else {
                    t.patch = op;
                }
            }
            if (nBaffles == 0) {
                // OpenFOAM 13 still changes the (unchanged) mesh: an edge
                // test of no faces.
                if (of13) updateIntersections({});
                return;
            }
            const TopoResult r = changeMesh(mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0),
                                            std::vector<char>(static_cast<std::size_t>(mesh.nPoints()), 0));
            const auto cells = quality::cellFaces(r.mesh);
            std::vector<char> mark(r.faceMap.size(), 0);
            auto markCell = [&](label c) {
                for (label g : cells[static_cast<std::size_t>(c)]) mark[static_cast<std::size_t>(g)] = 1;
            };
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const label nf = r.reverseFaceMap[static_cast<std::size_t>(f)];
                if (ownPatch[static_cast<std::size_t>(f)] != -1 && nf >= 0)
                    markCell(r.mesh.owner[static_cast<std::size_t>(nf)]);
            }
            for (std::size_t f = 0; f < r.faceMap.size(); ++f) {
                const label o = r.faceMap[f];
                if (o >= 0 && r.reverseFaceMap[static_cast<std::size_t>(o)] != static_cast<label>(f))
                    markCell(r.mesh.owner[f]);
            }
            std::vector<label> changed;
            for (std::size_t f = 0; f < mark.size(); ++f)
                if (mark[f]) changed.push_back(static_cast<label>(f));
            applyChange(r, changed, false);
        };
        // The meshed (surface and faceZone) patches.
        auto adaptPatches = [&]() {
            std::vector<label> ids;
            for (const std::string& n : meshedPatches)
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    if (mesh.patches[p].name == n) ids.push_back(static_cast<label>(p));
            return ids;
        };
        // meshRefinement::nearestPatch: per face the meshed patch a
        // FaceCellWave of topological distance reaches it from first.
        auto nearestPatch = [&](const std::vector<label>& adapt) {
            if (adapt.empty()) return std::vector<label>(static_cast<std::size_t>(mesh.nFaces()), 0);
            std::vector<label> result(static_cast<std::size_t>(mesh.nFaces()), adapt[0]);
            std::vector<label> faceDist(static_cast<std::size_t>(mesh.nFaces()), -1), faceData(faceDist.size(), -1);
            std::vector<label> cellDist(static_cast<std::size_t>(mesh.nCells), -1), cellData(cellDist.size(), -1);
            std::vector<label> changedFaces;
            for (label p : adapt) {
                const Patch& pt = mesh.patches[static_cast<std::size_t>(p)];
                for (label i = 0; i < pt.size; ++i) {
                    faceDist[static_cast<std::size_t>(pt.start + i)] = 0;
                    faceData[static_cast<std::size_t>(pt.start + i)] = p;
                    changedFaces.push_back(pt.start + i);
                }
            }
            const auto cells = quality::cellFaces(mesh);
            std::vector<char> faceFlag(faceDist.size(), 0), cellFlag(cellDist.size(), 0);
            while (!changedFaces.empty()) {
                std::vector<label> changedCells;
                for (label f : changedFaces) {
                    auto upd = [&](label c) {
                        if (cellDist[static_cast<std::size_t>(c)] != -1) return;
                        cellDist[static_cast<std::size_t>(c)] = faceDist[static_cast<std::size_t>(f)];
                        cellData[static_cast<std::size_t>(c)] = faceData[static_cast<std::size_t>(f)];
                        if (!cellFlag[static_cast<std::size_t>(c)]) {
                            cellFlag[static_cast<std::size_t>(c)] = 1;
                            changedCells.push_back(c);
                        }
                    };
                    upd(mesh.owner[static_cast<std::size_t>(f)]);
                    if (f < mesh.nInternalFaces()) upd(mesh.neighbour[static_cast<std::size_t>(f)]);
                    faceFlag[static_cast<std::size_t>(f)] = 0;
                }
                changedFaces.clear();
                for (label c : changedCells) {
                    for (label f : cells[static_cast<std::size_t>(c)]) {
                        if (faceDist[static_cast<std::size_t>(f)] != -1) continue;
                        faceDist[static_cast<std::size_t>(f)] = cellDist[static_cast<std::size_t>(c)] + 1;
                        faceData[static_cast<std::size_t>(f)] = cellData[static_cast<std::size_t>(c)];
                        if (!faceFlag[static_cast<std::size_t>(f)]) {
                            faceFlag[static_cast<std::size_t>(f)] = 1;
                            changedFaces.push_back(f);
                        }
                    }
                    cellFlag[static_cast<std::size_t>(c)] = 0;
                }
            }
            bool warned = false;
            for (std::size_t f = 0; f < faceDist.size(); ++f) {
                if (faceDist[f] == -1) {
                    if (!warned) {
                        const MeshGeometry g = computeGeometry(mesh);
                        std::cerr << "--> FOAM Warning : \n";
                        if (of13Mode())  // OpenFOAM 13 nearestPatch: the location lines and its wording
                            std::cout << "    From function Foam::labelList Foam::meshRefinement::nearestPatch(const "
                                         "Foam::labelList&) const\n    in file "
                                         "meshRefinement/meshRefinementProblemCells.C at line 432\n";
                        else if (io::esiVersion() >= 2412 && !io::foundationDialect())
                            std::cout << "    From void Foam::meshRefinement::nearestPatch(const Foam::labelList&, "
                                         "Foam::labelList&, Foam::labelList&) const\n    in file "
                                         "meshRefinement/meshRefinement.C at line 632\n";
                        std::cout << "    Did not visit some faces, e.g. face " << f << " at "
                                  << out.vec(g.faceCentres[f])
                                  << (of13Mode() ? "\nAssigning  these cells to patch "
                                                 : "\nAssigning these faces to patch ")
                                  << adapt[0] << "\n";
                        warned = true;
                    }
                } else {
                    result[f] = faceData[f];
                }
            }
            return result;
        };
        // meshRefinement::markFacesOnProblemCells (topological, no
        // collapse check): the internal faces of cells that snapping would
        // squash, and of faces with every edge on the meshed boundary.
        auto markFacesOnProblemCells = [&]() {
            const std::vector<label> adapt = adaptPatches();
            const auto& cl = curCellLevel();
            const auto& pl = curPointLevel();
            std::vector<char> isBP(static_cast<std::size_t>(mesh.nPoints()), 0),
                isBF(static_cast<std::size_t>(mesh.nFaces()), 0);
            std::set<std::pair<label, label> > isBE;
            auto edgeOf = [](label a, label b) { return std::make_pair(std::min(a, b), std::max(a, b)); };
            auto markBoundaryFace = [&](label f) {
                isBF[static_cast<std::size_t>(f)] = 1;
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                for (label k = 0; k < n; ++k) {
                    isBE.insert(edgeOf(v[k], v[(k + 1) % n]));
                    isBP[static_cast<std::size_t>(v[k])] = 1;
                }
            };
            for (label p : adapt) {
                const Patch& pt = mesh.patches[static_cast<std::size_t>(p)];
                for (label i = 0; i < pt.size; ++i) markBoundaryFace(pt.start + i);
            }
            // syncPointList / syncEdgeList / syncFaceList (orEqOp) over the
            // cyclic pairs.
            const std::vector<label> partner = coupledFacePartners(mesh);
            auto syncBoundary = [&]() {
                std::vector<label> pv(isBP.begin(), isBP.end());
                syncCoupledPointMax(mesh, pv);
                for (std::size_t p = 0; p < pv.size(); ++p) isBP[p] = static_cast<char>(pv[p] != 0);
                syncCoupledFaceFlags(mesh, isBF);
                for (const auto& [a, b] : cyclicPairs(mesh)) {
                    const Patch& pa = mesh.patches[static_cast<std::size_t>(a)];
                    const Patch& pb = mesh.patches[static_cast<std::size_t>(b)];
                    for (label i = 0; i < pa.size && i < pb.size; ++i) {
                        const label n = mesh.faceSize(pa.start + i);
                        if (mesh.faceSize(pb.start + i) != n) continue;
                        const label* va = mesh.face(pa.start + i);
                        const label* vb = mesh.face(pb.start + i);
                        for (label k = 0; k < n; ++k) {
                            const auto ea = edgeOf(va[k], va[(k + 1) % n]);
                            const auto eb = edgeOf(vb[(n - k) % n], vb[(2 * n - k - 1) % n]);
                            if (isBE.count(ea) || isBE.count(eb)) {
                                isBE.insert(ea);
                                isBE.insert(eb);
                            }
                        }
                    }
                }
            };
            syncBoundary();
            const std::vector<label> nearest = nearestPatch(adapt);
            std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
            label nBaffle = 0;
            const auto cells = quality::cellFaces(mesh);
            auto blockCell = [&](label c) {
                for (label f : cells[static_cast<std::size_t>(c)])
                    if (facePatch[static_cast<std::size_t>(f)] == -1 && f < mesh.nInternalFaces()) {
                        facePatch[static_cast<std::size_t>(f)] = nearest[static_cast<std::size_t>(f)];
                        ++nBaffle;
                        markBoundaryFace(f);
                    }
            };
            std::vector<char> seven(static_cast<std::size_t>(mesh.nCells), 0);
            std::set<label> nonBoundaryAnchors;
            for (label c = 0; c < mesh.nCells; ++c) {
                std::set<label> pts;
                for (label f : cells[static_cast<std::size_t>(c)])
                    for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                label nBA = 0, nonBA = -1;
                for (label p : pts)
                    if (pl[static_cast<std::size_t>(p)] <= cl[static_cast<std::size_t>(c)]) {
                        if (isBP[static_cast<std::size_t>(p)])
                            ++nBA;
                        else
                            nonBA = p;
                    }
                if (nBA == 8) {
                    blockCell(c);
                } else if (nBA == 7 && nonBA != -1) {
                    seven[static_cast<std::size_t>(c)] = 1;
                    nonBoundaryAnchors.insert(nonBA);
                }
            }
            if (!nonBoundaryAnchors.empty()) {
                std::vector<std::vector<label> > pointCells(static_cast<std::size_t>(mesh.nPoints()));
                for (label c = 0; c < mesh.nCells; ++c) {
                    std::set<label> pts;
                    for (label f : cells[static_cast<std::size_t>(c)])
                        for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                    for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
                }
                for (label p : nonBoundaryAnchors) {
                    label n = 0;
                    for (label c : pointCells[static_cast<std::size_t>(p)]) n += seven[static_cast<std::size_t>(c)];
                    if (n > 3)
                        for (label c : pointCells[static_cast<std::size_t>(p)])
                            if (seven[static_cast<std::size_t>(c)]) blockCell(c);
                }
            }
            syncBoundary();
            // Internal faces, then coupled faces (counted on the master side).
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const bool coupled = f >= mesh.nInternalFaces() && partner[static_cast<std::size_t>(f)] >= 0;
                if (f >= mesh.nInternalFaces() && !coupled) continue;
                if (facePatch[static_cast<std::size_t>(f)] != -1) continue;
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                bool all = true;
                for (label k = 0; k < n && all; ++k) all = isBE.count(edgeOf(v[k], v[(k + 1) % n])) > 0;
                if (all) {
                    facePatch[static_cast<std::size_t>(f)] = nearest[static_cast<std::size_t>(f)];
                    if (!coupled || isMasterFace(f)) ++nBaffle;
                }
            }
            std::cout << "markFacesOnProblemCells : marked " << nBaffle
                      << " additional internal faces to be converted into baffles.\n";
            return facePatch;
        };
        auto problemCells = [&]() {
            std::cout << "\nIntroducing baffles to block off problem cells\n"
                         "----------------------------------------------\n\n";
            const std::vector<label> facePatch = markFacesOnProblemCells();
            std::cout << "Analyzed problem cells in = " << timer.increment() << " s\n\n";
            std::cout << "\nIntroducing baffles to delete problem cells.\n\n";
            createBaffles(facePatch, facePatch);
            std::cout << "Created baffles in = " << timer.increment() << " s\n\n\n";
            printMeshInfo("After introducing baffles");
        };
        // meshRefinement::splitMeshRegions: removes the cells not reachable
        // from locationInMesh.
        auto splitMeshRegions = [&]() {
            if (of13) tetBaseMesh = std::make_unique<PolyMesh>(mesh);
            label nReg = 0;
            const std::vector<label> region = cellRegions(mesh, nReg);
            const std::vector<char> keep = keepRegions(region, nReg);
            std::vector<char> removed(static_cast<std::size_t>(mesh.nCells), 0);
            label nRemove = 0;
            for (label c = 0; c < mesh.nCells; ++c)
                if (!keep[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])]) {
                    removed[static_cast<std::size_t>(c)] = 1;
                    ++nRemove;
                }
            if (nRemove == 0) return;
            // Foam::List output: one line up to 10 entries, else one per line.
            const bool longList = locations.size() > 10;
            std::cout << (of13 ? "Keeping all cells in regions containing any point in "
                               : "Keeping all cells containing points ")
                      << locations.size() << (longList ? "\n(\n" : "(");
            for (std::size_t li = 0; li < locations.size(); ++li)
                std::cout << (longList ? "" : li ? " " : "") << out.vec(locations[li]) << (longList ? "\n" : "");
            std::cout << ")\nSelected for keeping : " << mesh.nCells - nRemove << " cells.\n";
            std::vector<TopoFace> faces = topoFaces(mesh);
            for (TopoFace& t : faces) {
                if (!removed[static_cast<std::size_t>(t.own)]) continue;
                if (t.nei >= 0 && !removed[static_cast<std::size_t>(t.nei)])
                    io::refuse(kTool, "removing unreachable cells that exposes internal faces");
                t.removed = true;
            }
            std::vector<label> nUsing(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (const TopoFace& t : faces)
                if (!t.removed)
                    for (label p : t.v) ++nUsing[static_cast<std::size_t>(p)];
            std::vector<char> pointRemoved(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (std::size_t p = 0; p < pointRemoved.size(); ++p) pointRemoved[p] = nUsing[p] == 0;
            applyChange(changeMesh(mesh, faces, removed, pointRemoved), {}, false);
        };
        auto baffleAndSplit = [&](bool handle) {
            std::cout << "Introducing baffles for " << countHits() << " faces that are intersected by the surface.\n\n";
            {
                std::vector<label> ownPatch, neiPatch;
                getBafflePatches(ownPatch, neiPatch, nErodeCellZone);
                createBaffles(ownPatch, neiPatch);
            }
            std::cout << "Created baffles in = " << timer.increment() << " s\n\n\n";
            printMeshInfo("After introducing baffles");
            if (handle) {
                problemCells();
            }
            if (handle && !of13) {
                std::vector<label> ownPatch, neiPatch;
                getBafflePatches(ownPatch, neiPatch, nErodeCellZone);
                createBaffles(ownPatch, neiPatch);
            }
            std::cout << "\nRemove unreachable sections of mesh\n-----------------------------------\n\n";
            splitMeshRegions();
            std::cout << "Split mesh in = " << timer.increment() << " s\n\n\n";
            printMeshInfo("After subsetting");
        };
        // meshRefinement::mergeBaffles: each pair becomes one internal face
        // (the face of the lower owner); the kept faces are retested.
        auto mergeBaffles = [&](const std::vector<std::pair<label, label> >& couples, TopoResult* rOut = nullptr) {
            std::vector<TopoFace> faces = topoFaces(mesh);
            for (const auto& [f0, f1] : couples) {
                const label o0 = mesh.owner[static_cast<std::size_t>(f0)],
                            o1 = mesh.owner[static_cast<std::size_t>(f1)];
                const label keep = o0 < o1 ? f0 : f1, drop = o0 < o1 ? f1 : f0;
                faces[static_cast<std::size_t>(drop)].removed = true;
                TopoFace& t = faces[static_cast<std::size_t>(keep)];
                t.nei = o0 < o1 ? o1 : o0;
                t.patch = -1;
            }
            const TopoResult r = changeMesh(mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0),
                                            std::vector<char>(static_cast<std::size_t>(mesh.nPoints()), 0));
            std::vector<label> changed;
            for (const auto& [f0, f1] : couples)
                for (label f : {f0, f1})
                    if (r.reverseFaceMap[static_cast<std::size_t>(f)] != -1)
                        changed.push_back(r.reverseFaceMap[static_cast<std::size_t>(f)]);
            if (rOut) *rOut = r;
            applyChange(r, changed, false);
        };
        // meshRefinement::freeStandingBaffles: baffles with an edge used by
        // no other boundary face, whose two cell centres see two surface hits
        // with normals within planarAngle.
        auto freeStandingBaffles = [&](const std::vector<std::pair<label, label> >& couples) {
            const label baffleValue = 1000000;
            std::map<std::pair<label, label>, label> perEdge;
            auto forEdges = [&](label f, const std::function<void(const std::pair<label, label>&)>& fn) {
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                for (label k = 0; k < n; ++k) fn({std::min(v[k], v[(k + 1) % n]), std::max(v[k], v[(k + 1) % n])});
            };
            for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
                forEdges(f, [&](const auto& e) { ++perEdge[e]; });
            for (const auto& [f0, f1] : couples)
                for (label f : {f0, f1}) forEdges(f, [&](const auto& e) { perEdge[e] += baffleValue; });
            std::vector<std::pair<label, label> > filtered;
            for (const auto& c : couples) {
                // v2412 buffer-layer meshes merge baffles on different
                // patches too (mergeSameOnly false).
                if (!bufferMesh && mesh.whichPatch(c.first) != mesh.whichPatch(c.second)) continue;
                bool edge = false;
                forEdges(c.first, [&](const auto& e) { edge = edge || perEdge[e] == 2 * baffleValue + 2; });
                if (edge) filtered.push_back(c);
            }
            std::cout << "freeStandingBaffles : detected " << filtered.size() << " free-standing baffles out of "
                      << couples.size() << "\n\n";
            if (filtered.empty()) return filtered;
            const MeshGeometry g = computeGeometry(mesh);
            const double planarCos = std::cos(planarAngle * 3.14159265358979323846 / 180.0);
            std::vector<std::pair<label, label> > planar;
            for (const auto& c : filtered) {
                Vec3 start = g.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(c.first)])];
                Vec3 end = g.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(c.second)])];
                const double rs = fk::rootSmall();  // doubleScalarROOTSMALL
                const Vec3 d = end - start;
                const Vec3 sv{rs * d.x, rs * d.y, rs * d.z};
                start = Vec3{start.x - sv.x, start.y - sv.y, start.z - sv.z};
                end = Vec3{end.x + sv.x, end.y + sv.y, end.z + sv.z};
                auto normalAt = [&](std::size_t si, const LineHit& h) {
                    const Shape& sh = shapes[static_cast<std::size_t>(surfaces[si].geom)];
                    if (sh.type == "triSurface") {
                        // triFace::unitNormal
                        const auto& f = sh.tf[static_cast<std::size_t>(h.index)];
                        const Vec3& a = sh.tp[static_cast<std::size_t>(f[0])];
                        const Vec3 c = crossV(sh.tp[static_cast<std::size_t>(f[1])] - a,
                                              sh.tp[static_cast<std::size_t>(f[2])] - a);
                        const Vec3 n{0.5 * c.x, 0.5 * c.y, 0.5 * c.z};
                        const double m = std::sqrt(dotV(n, n));
                        return m < fk::rootVSmall() ? Vec3{} : Vec3{n.x / m, n.y / m, n.z / m};
                    }
                    const Vec3 n = h.p - sh.a;
                    const double m = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
                    return m > 0 ? Vec3{n.x / m, n.y / m, n.z / m} : Vec3{};
                };
                LineHit h1, h2;
                Vec3 n1{}, n2{};
                std::size_t s1 = 0, s2 = 0;
                Vec3 nearest = end;
                for (std::size_t si = 0; si < surfaces.size(); ++si) {
                    const LineHit h = lineAny(shapes[static_cast<std::size_t>(surfaces[si].geom)], start, nearest);
                    if (h.hit) {
                        h1 = h;
                        n1 = normalAt(si, h);
                        s1 = si;
                        nearest = h.p;
                    }
                }
                h2 = h1;
                n2 = n1;
                s2 = s1;
                nearest = h1.hit ? h1.p : end;
                for (std::size_t si = 0; si < surfaces.size(); ++si) {
                    const LineHit h = lineAny(shapes[static_cast<std::size_t>(surfaces[si].geom)], end, nearest);
                    if (h.hit) {
                        h2 = h;
                        n2 = normalAt(si, h);
                        s2 = si;
                        nearest = h.p;
                    }
                }
                // Two distinct hits: OpenFOAM 13 compares the surfaces and
                // triangles hit, v1912 the hit points' distance.
                const Vec3 dh = h1.p - h2.p;
                const bool distinct = of13 ? (s1 != s2 || h1.index != h2.index)
                                           : std::sqrt(dh.x * dh.x + dh.y * dh.y + dh.z * dh.z) > mergeDist;
                if (h1.hit && h2.hit && distinct) {
                    if (n1.x * n2.x + n1.y * n2.y + n1.z * n2.z > planarCos) {
                        const Vec3 n = end - start;
                        if (std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z) > fk::vSmall()) planar.push_back(c);
                    }
                }
            }
            std::cout << "freeStandingBaffles : detected " << planar.size() << " planar (within "
                      << out.num(planarAngle) << " degrees) free-standing baffles out of " << filtered.size() << "\n\n";
            return planar;
        };
        auto mergeFreeStanding = [&]() {
            std::cout << "\nMerge free-standing baffles\n---------------------------\n\n";
            const std::vector<std::pair<label, label> > couples = freeStandingBaffles(duplicateFaces(mesh));
            std::cout << "Detected free-standing baffles : " << couples.size() << "\n";
            if (!couples.empty()) {
                mergeBaffles(couples);
                problemCells();
                if (!of13) {
                    std::cout << "\nRemove unreachable sections of mesh\n-----------------------------------\n\n";
                    splitMeshRegions();
                }
            }
            std::cout << "Merged free-standing baffles in = " << timer.increment() << " s\n\n\n";
        };
        if (wantRefine) {
            std::cout << "\nSplitting mesh at surface intersections\n---------------------------------------\n\n";
            baffleAndSplit(handleSnapProblems);
            if (!handleSnapProblems) mergeFreeStanding();

            // meshRefinement::zonify (public): cellZones and faceZones from the
            // named surfaces.
            if (!of13 || !namedSurfaces.empty()) {
                std::cout << "\nIntroducing zones for interfaces\n--------------------------------\n\n";
                if (of13) {
                    for (label si : namedSurfaces) {
                        const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                        std::cout << "Surface : " << rs.name << "\n    faceZone : " << rs.faceZone
                                  << "\n    cellZone : " << rs.cellZone << "\n";
                    }
                } else if (!namedSurfaces.empty()) {
                    std::cout << "Setting cellZones according to named surfaces:\n";
                    const bool esi24Names = io::esiVersion() >= 2412;
                    for (label si : namedSurfaces) {
                        const RefSurface& rs = surfaces[static_cast<std::size_t>(si)];
                        if (esi24Names) {
                            // v2412 surfaceZonesInfo: a faceZone name per region
                            // (wordList output: one line up to 10 entries).
                            const std::size_t n = std::max<std::size_t>(rs.regions.size(), 1);
                            std::cout << "Surface : " << rs.name << "\n    faceZones : " << n;
                            if (n <= 10) {
                                std::cout << "(";
                                for (std::size_t r = 0; r < n; ++r) std::cout << (r ? " " : "") << rs.faceZone;
                                std::cout << ")";
                            } else {
                                std::cout << "\n(\n";
                                for (std::size_t r = 0; r < n; ++r) std::cout << rs.faceZone << "\n";
                                std::cout << ")";
                            }
                            std::cout << "\n    cellZone  : " << rs.cellZone << "\n";
                            continue;
                        }
                        std::cout << "Surface : " << rs.name << "\n    faceZone : " << rs.faceZone
                                  << "\n    cellZone : " << rs.cellZone << "\n";
                    }
                    std::cout << "\n";
                }
                std::vector<label> r1, r2, cellToZone, named;
                std::vector<char> posOrientation;
                if (of13)
                    zonify13(cellToZone, named, posOrientation, allowFreeStandingZoneFaces);
                else
                    zonify(r1, r2, cellToZone, &named, &posOrientation, allowFreeStandingZoneFaces, -1, nErodeCellZone);
                const label nF = mesh.nFaces(), nInt = mesh.nInternalFaces();
                std::vector<label> faceToZone(static_cast<std::size_t>(nF), -1);
                for (label f = 0; f < nF && !named.empty(); ++f)
                    if (named[static_cast<std::size_t>(f)] != -1)
                        faceToZone[static_cast<std::size_t>(f)] =
                            surfaces[static_cast<std::size_t>(named[static_cast<std::size_t>(f)])].faceZoneID;
                auto zoneOf = [&](label f) {
                    return cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                };
                const std::vector<label> partner = coupledFacePartners(mesh);
                auto neiZoneOf = [&](label f) {
                    // neiCellZone: the coupled partner's owner; -1 on
                    // uncoupled boundary faces.
                    if (f < nInt)
                        return cellToZone[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    const label q = partner[static_cast<std::size_t>(f)];
                    return q >= 0 ? cellToZone[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(q)])]
                                  : label(-1);
                };
                // Internal and coupled faces (uncoupled boundary faces see
                // their own zone in allocateInterRegionFaceZone).
                auto interFace = [&](label f) { return f < nInt || partner[static_cast<std::size_t>(f)] >= 0; };
                // allocateInterRegionFaceZone: faces between different zones
                // that no named surface covers get a faceZone "<a>_to_<b>"
                // (lower zone first, no zone last), added in sorted name-pair
                // order. (Uncoupled boundary faces see their own zone.)
                auto zoneKey = [&](label oz, label nz) {
                    const bool swap = oz == -1 || (nz != -1 && oz > nz);
                    return swap ? std::make_pair(nz, oz) : std::make_pair(oz, nz);
                };
                auto czName = [&](label z) {
                    return z == -1 ? std::string("none") : st.extras.cellZones[static_cast<std::size_t>(z)].name;
                };
                // OpenFOAM 13 has no inter-region faceZones.
                FoamHashOrder newZoneOrder(0);
                std::map<std::string, std::string> newZoneSlave;
                if (!of13) {
                    std::map<std::pair<label, label>, std::pair<std::string, std::string> > idsToWords;
                    for (label f = 0; f < nF; ++f)
                        if (interFace(f) && faceToZone[static_cast<std::size_t>(f)] == -1 &&
                            zoneOf(f) != neiZoneOf(f)) {
                            const auto key = zoneKey(zoneOf(f), neiZoneOf(f));
                            idsToWords.emplace(key, std::make_pair(czName(key.first), czName(key.second)));
                        }
                    std::map<std::pair<std::string, std::string>, std::pair<label, label> > sortedPairs;
                    for (const auto& [ids, words] : idsToWords) sortedPairs.emplace(words, ids);
                    std::cout << "Setting faceZones according to neighbouring cellZones:\n";
                    std::map<std::pair<label, label>, label> fZoneLookup;
                    newZoneOrder = FoamHashOrder(sortedPairs.size());
                    for (const auto& [words, ids] : sortedPairs) {
                        const std::string fzName = words.first + "_to_" + words.second;
                        std::cout << "cellZones : " << words.first << " " << words.second
                                  << "\n    faceZone : " << fzName << "\n";
                        label z = findZone(st.extras.faceZones, fzName);
                        if (z < 0) {
                            io::Zone nz;
                            nz.name = fzName;
                            nz.type = "faceZone";
                            st.extras.faceZones.push_back(nz);
                            z = static_cast<label>(st.extras.faceZones.size() - 1);
                        }
                        fZoneLookup[ids] = z;
                        newZoneOrder.insert(fzName);
                        newZoneSlave[fzName] = words.second + "_to_" + words.first;
                    }
                    for (label f = 0; f < nF; ++f)
                        if (interFace(f) && faceToZone[static_cast<std::size_t>(f)] == -1 && zoneOf(f) != neiZoneOf(f))
                            faceToZone[static_cast<std::size_t>(f)] = fZoneLookup[zoneKey(zoneOf(f), neiZoneOf(f))];
                    std::cout << "\n";
                }
                // Free-standing zone faces (same zone on both sides; -1 across
                // uncoupled boundaries) get a geometric orientation: connected
                // regions (through edges used by at most two of them), each made
                // consistent by a walk (patchFaceOrientation) and flipped when
                // most faces oppose the surface normal.
                std::vector<char> meshFlip(static_cast<std::size_t>(nF), 0);
                {
                    std::vector<label> fsFaces;
                    for (label f = 0; f < nF; ++f)
                        if (faceToZone[static_cast<std::size_t>(f)] != -1 && zoneOf(f) == neiZoneOf(f))
                            fsFaces.push_back(f);
                    if (!fsFaces.empty()) {
                        std::cout << "Detected " << fsFaces.size() << " free-standing zone faces\n";
                        // PrimitivePatch edges: per face its edges (f[k], f[k+1]);
                        // edgeFaces ascending.
                        const std::size_t nPF = fsFaces.size();
                        std::map<std::pair<label, label>, label> edgeIndex;
                        std::vector<std::vector<label> > faceEdges(nPF), edgeFaces;
                        std::vector<std::pair<label, label> > edgeVerts;
                        for (std::size_t i = 0; i < nPF; ++i) {
                            const label f = fsFaces[i];
                            const label n = mesh.faceSize(f);
                            for (label k = 0; k < n; ++k) {
                                const label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % n];
                                const auto key = std::make_pair(std::min(a, b), std::max(a, b));
                                auto it = edgeIndex.find(key);
                                if (it == edgeIndex.end()) {
                                    it = edgeIndex.emplace(key, static_cast<label>(edgeVerts.size())).first;
                                    edgeVerts.push_back(key);
                                    edgeFaces.emplace_back();
                                }
                                faceEdges[i].push_back(it->second);
                                edgeFaces[static_cast<std::size_t>(it->second)].push_back(static_cast<label>(i));
                            }
                        }
                        const std::size_t nPE = edgeVerts.size();
                        // face::edgeDirection: +1 if the face walks a -> b.
                        auto edgeDir = [&](std::size_t i, label e) {
                            const label f = fsFaces[i];
                            const label n = mesh.faceSize(f);
                            const auto& ev = edgeVerts[static_cast<std::size_t>(e)];
                            for (label k = 0; k < n; ++k)
                                if (mesh.face(f)[k] == ev.first) {
                                    if (mesh.face(f)[(k + 1) % n] == ev.second) return 1;
                                    if (mesh.face(f)[(k + n - 1) % n] == ev.second) return -1;
                                }
                            return 0;
                        };
                        std::vector<char> protectedEdge(nPE, 0);
                        label nProtected = 0;
                        for (std::size_t e = 0; e < nPE; ++e)
                            if (edgeFaces[e].size() > 2) {
                                protectedEdge[e] = 1;
                                ++nProtected;
                            }
                        // markPatchZones
                        std::vector<label> fsZone(nPF, -1);
                        label nFsZones = 0;
                        for (std::size_t seed = 0; seed < nPF; ++seed) {
                            if (fsZone[seed] != -1) continue;
                            fsZone[seed] = nFsZones;
                            std::vector<label> front{static_cast<label>(seed)};
                            while (!front.empty()) {
                                std::vector<label> next;
                                for (label i : front)
                                    for (label e : faceEdges[static_cast<std::size_t>(i)]) {
                                        if (protectedEdge[static_cast<std::size_t>(e)]) continue;
                                        for (label j : edgeFaces[static_cast<std::size_t>(e)])
                                            if (fsZone[static_cast<std::size_t>(j)] == -1) {
                                                fsZone[static_cast<std::size_t>(j)] = nFsZones;
                                                next.push_back(j);
                                            }
                                    }
                                front.swap(next);
                            }
                            ++nFsZones;
                        }
                        // consistentOrientation (PatchEdgeFaceWave order; first
                        // visit wins). Status: 0 unvisited, 1 noflip, 2 flip.
                        auto orient = [&](const std::vector<label>& zoneCount) {
                            std::cout << "Protected from visiting " << nProtected << " non-manifold edges\n\n";
                            std::vector<char> faceSt(nPF, 0), edgeSt(nPE, 0);
                            for (std::size_t e = 0; e < nPE; ++e)
                                if (protectedEdge[e]) edgeSt[e] = 1;
                            auto flipped = [](char v) { return static_cast<char>(v == 1 ? 2 : 1); };
                            for (std::size_t seed = 0; seed < nPF; ++seed) {
                                if (faceSt[seed]) continue;
                                faceSt[seed] = zoneCount[static_cast<std::size_t>(fsZone[seed])] < 0 ? 2 : 1;
                                std::vector<label> changedEdges;
                                for (label e : faceEdges[seed]) {
                                    char& es = edgeSt[static_cast<std::size_t>(e)];
                                    if (es) continue;
                                    es = edgeDir(seed, e) < 0 ? flipped(faceSt[seed]) : faceSt[seed];
                                    changedEdges.push_back(e);
                                }
                                while (!changedEdges.empty()) {
                                    std::vector<label> changedFaces;
                                    for (label e : changedEdges)
                                        for (label j : edgeFaces[static_cast<std::size_t>(e)]) {
                                            char& fsv = faceSt[static_cast<std::size_t>(j)];
                                            if (fsv) continue;
                                            const char ev = edgeSt[static_cast<std::size_t>(e)];
                                            fsv = edgeDir(static_cast<std::size_t>(j), e) > 0 ? flipped(ev) : ev;
                                            changedFaces.push_back(j);
                                        }
                                    changedEdges.clear();
                                    for (label j : changedFaces)
                                        for (label e : faceEdges[static_cast<std::size_t>(j)]) {
                                            char& es = edgeSt[static_cast<std::size_t>(e)];
                                            if (es) continue;
                                            const char fv = faceSt[static_cast<std::size_t>(j)];
                                            es = edgeDir(static_cast<std::size_t>(j), e) < 0 ? flipped(fv) : fv;
                                            changedEdges.push_back(e);
                                        }
                                }
                            }
                            for (std::size_t i = 0; i < nPF; ++i)
                                meshFlip[static_cast<std::size_t>(fsFaces[i])] = faceSt[i] == 2;
                        };
                        std::vector<label> zoneCount(static_cast<std::size_t>(nFsZones), 0);
                        orient(zoneCount);
                        for (std::size_t i = 0; i < nPF; ++i) {
                            const std::size_t f = static_cast<std::size_t>(fsFaces[i]);
                            const bool pos = !posOrientation.empty() && posOrientation[f];
                            zoneCount[static_cast<std::size_t>(fsZone[i])] +=
                                pos == static_cast<bool>(meshFlip[f]) ? -1 : 1;
                        }
                        std::cout << "Split " << nPF << " free-standing zone faces into " << nFsZones
                                  << " disconnected regions with size (negative denotes wrong orientation) :\n";
                        for (label z = 0; z < nFsZones; ++z)
                            std::cout << "    " << z << "\t" << zoneCount[static_cast<std::size_t>(z)] << "\n";
                        std::cout << "\n";
                        orient(zoneCount);
                    }
                }
                for (label f = 0; f < nF; ++f) {
                    const label z = faceToZone[static_cast<std::size_t>(f)];
                    if (z == -1) continue;
                    const label oz = zoneOf(f), nz = neiZoneOf(f);
                    st.faceZone[static_cast<std::size_t>(f)] = z;
                    st.faceFlip[static_cast<std::size_t>(f)] =
                        oz == nz ? meshFlip[static_cast<std::size_t>(f)] != 0 : (oz == -1 || (nz != -1 && oz > nz));
                }
                for (label c = 0; c < mesh.nCells; ++c)
                    if (cellToZone[static_cast<std::size_t>(c)] >= 0)
                        st.cellZone[static_cast<std::size_t>(c)] = cellToZone[static_cast<std::size_t>(c)];
                if (!st.extras.cellZones.empty()) {
                    std::cout << "CellZones:\n";
                    for (std::size_t z = 0; z < st.extras.cellZones.size(); ++z)
                        std::cout << "    " << st.extras.cellZones[z].name << "\tsize:"
                                  << std::count(st.cellZone.begin(), st.cellZone.end(), static_cast<label>(z)) << "\n";
                    std::cout << "\n";
                }
                if (!st.extras.faceZones.empty()) {
                    std::cout << "FaceZones:\n";
                    for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z)
                        std::cout << "    " << st.extras.faceZones[z].name << "\tsize:"
                                  << std::count(st.faceZone.begin(), st.faceZone.end(), static_cast<label>(z)) << "\n";
                    std::cout << "\n";
                }
                edgeTest(0);
                std::vector<std::pair<std::string, std::string> > names;
                for (const std::string& fz : newZoneOrder.keys()) names.emplace_back(fz, newZoneSlave[fz]);
                addFaceZonePatches(names);
            }
        }  // wantRefine

        // meshRefinement::dupNonManifoldPoints (localPointRegion +
        // duplicatePoints): a boundary point whose cells fall apart into
        // several groups (connected through internal faces using the point)
        // gets one copy per further group, numbered after the existing
        // points; the faces of those groups use the copies. Copies get
        // the level of their point.
        // With `given` the candidate points are those (localPointRegion(mesh,
        // candidatePoints)) and the "Found" line is printed here.
        // pointToMaster (optional): per new point -1, or for duplicated
        // points and their originals the new index of the original;
        // reverseFaceMap (optional): old face -> new face.
        auto dupNonManifoldPoints = [&](const std::vector<char>* given = nullptr,
                                        std::vector<label>* pointToMaster = nullptr,
                                        std::vector<label>* reverseFaceMapOut = nullptr,
                                        const std::vector<std::pair<label, label> >* nonDupBaffles = nullptr) {
            const label nInt = mesh.nInternalFaces(), nBnd = mesh.nFaces() - nInt;
            const auto cells = quality::cellFaces(mesh);
            std::vector<char> candidatePoint(static_cast<std::size_t>(mesh.nPoints()), 0);
            if (given) candidatePoint = *given;
            for (std::size_t pi = 0; pi < mesh.patches.size() && !given; ++pi) {
                const std::string& t = mesh.patches[pi].type;
                if (t == "cyclic" || t == "cyclicSlip" || t == "cyclicAMI" || t == "processor" ||
                    t == "processorCyclic")
                    continue;
                for (label i = 0; i < mesh.patches[pi].size; ++i) {
                    const label f = mesh.patches[pi].start + i;
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        candidatePoint[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                }
            }
            std::vector<label> candFaces, candCellsIns;
            std::vector<char> cellSeen(static_cast<std::size_t>(mesh.nCells), 0);
            for (label f = 0; f < mesh.nFaces(); ++f) {
                bool any = false;
                for (label k = 0; k < mesh.faceSize(f) && !any; ++k)
                    any = candidatePoint[static_cast<std::size_t>(mesh.face(f)[k])];
                if (!any) continue;
                candFaces.push_back(f);
                for (label c : {mesh.owner[static_cast<std::size_t>(f)],
                                f < nInt ? mesh.neighbour[static_cast<std::size_t>(f)] : label(-1)})
                    if (c >= 0 && !cellSeen[static_cast<std::size_t>(c)]) {
                        cellSeen[static_cast<std::size_t>(c)] = 1;
                        candCellsIns.push_back(c);
                    }
            }
            const std::vector<label> candFaceOrder = labelHashSetOrder(candFaces, 2 * nBnd);
            const std::vector<label> candCells = labelHashSetOrder(candCellsIns, nBnd);
            std::vector<std::vector<label> > minRegion(static_cast<std::size_t>(mesh.nFaces()));
            for (label f : candFaces) {
                const label own = mesh.owner[static_cast<std::size_t>(f)];
                const label v = f < nInt ? std::min(own, mesh.neighbour[static_cast<std::size_t>(f)]) : own;
                minRegion[static_cast<std::size_t>(f)].assign(static_cast<std::size_t>(mesh.faceSize(f)), v);
            }
            for (;;) {
                label nChanged = 0;
                for (label c : candCells) {
                    std::map<label, label> minPoint;
                    for (label f : cells[static_cast<std::size_t>(c)]) {
                        const auto& mr = minRegion[static_cast<std::size_t>(f)];
                        if (mr.empty()) continue;
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const label p = mesh.face(f)[k];
                            const auto it = minPoint.find(p);
                            if (it == minPoint.end())
                                minPoint[p] = mr[static_cast<std::size_t>(k)];
                            else
                                it->second = std::min(it->second, mr[static_cast<std::size_t>(k)]);
                        }
                    }
                    for (label f : cells[static_cast<std::size_t>(c)]) {
                        auto& mr = minRegion[static_cast<std::size_t>(f)];
                        if (mr.empty()) continue;
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const label v = minPoint.at(mesh.face(f)[k]);
                            if (v != mr[static_cast<std::size_t>(k)]) {
                                mr[static_cast<std::size_t>(k)] = v;
                                ++nChanged;
                            }
                        }
                    }
                }
                if (nChanged == 0) break;
                // Baffles treated as connected: minEqOpFace (y walked in
                // reverse from its first point), then the second face takes
                // the first's list as it is (v1912).
                if (nonDupBaffles)
                    for (const auto& [f0, f1] : *nonDupBaffles) {
                        auto& x = minRegion[static_cast<std::size_t>(f0)];
                        const auto& y = minRegion[static_cast<std::size_t>(f1)];
                        if (!x.empty()) {
                            std::size_t j = 0;
                            for (std::size_t i = 0; i < x.size(); ++i) {
                                x[i] = std::min(x[i], y[j]);
                                j = j == 0 ? y.size() - 1 : j - 1;
                            }
                        }
                        minRegion[static_cast<std::size_t>(f1)] = x;
                    }
            }
            // countPointRegions
            std::vector<label> minPointRegion(static_cast<std::size_t>(mesh.nPoints()), -1);
            std::map<label, label> meshPointMap;  // point -> local
            std::vector<label> pointIns;
            std::vector<std::vector<label> > pointRegions;
            std::set<label> faceMap;
            for (label f : candFaceOrder) {
                if (f < nInt) continue;
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const label p = mesh.face(f)[k];
                    if (!candidatePoint[static_cast<std::size_t>(p)]) continue;
                    const label region = minRegion[static_cast<std::size_t>(f)][static_cast<std::size_t>(k)];
                    label& mp = minPointRegion[static_cast<std::size_t>(p)];
                    if (mp == -1) {
                        mp = region;
                    } else if (mp != region) {
                        const auto it = meshPointMap.find(p);
                        if (it != meshPointMap.end()) {
                            auto& regs = pointRegions[static_cast<std::size_t>(it->second)];
                            if (std::find(regs.begin(), regs.end(), region) == regs.end()) regs.push_back(region);
                        } else {
                            meshPointMap[p] = static_cast<label>(pointRegions.size());
                            pointIns.push_back(p);
                            pointRegions.push_back({mp, region});
                        }
                        faceMap.insert(f);
                    }
                }
            }
            for (label f : candFaceOrder) {
                if (f >= nInt) continue;
                for (label k = 0; k < mesh.faceSize(f); ++k)
                    if (meshPointMap.count(mesh.face(f)[k])) faceMap.insert(f);
            }
            if (given) {
                std::cout << "dupNonManifoldPoints : Found : " << pointRegions.size() << " non-manifold points (out of "
                          << mesh.nPoints() << ")\n";
                if (pointRegions.empty()) return;
            }
            // duplicatePoints::setRefinement
            const label nP = mesh.nPoints();
            std::vector<Vec3> newPts;
            std::vector<label> newMaster;
            std::vector<std::vector<label> > dups(pointRegions.size());
            for (label p : labelHashSetOrder(pointIns, static_cast<label>(candFaces.size() / 100))) {
                const label li = meshPointMap.at(p);
                auto& d = dups[static_cast<std::size_t>(li)];
                d.push_back(p);
                for (std::size_t i = 1; i < pointRegions[static_cast<std::size_t>(li)].size(); ++i) {
                    d.push_back(nP + static_cast<label>(newPts.size()));
                    newPts.push_back(mesh.points[static_cast<std::size_t>(p)]);
                    newMaster.push_back(p);
                }
            }
            std::vector<TopoFace> tf = topoFaces(mesh);
            for (label f : faceMap) {
                auto& v = tf[static_cast<std::size_t>(f)].v;
                for (std::size_t k = 0; k < v.size(); ++k) {
                    const auto it = meshPointMap.find(v[k]);
                    if (it == meshPointMap.end()) continue;
                    const auto& regs = pointRegions[static_cast<std::size_t>(it->second)];
                    const label reg = minRegion[static_cast<std::size_t>(f)][k];
                    const std::size_t idx =
                        static_cast<std::size_t>(std::find(regs.begin(), regs.end(), reg) - regs.begin());
                    if (idx >= regs.size()) fatal("internal: face region not found for a duplicated point");
                    v[k] = dups[static_cast<std::size_t>(it->second)][idx];
                }
            }
            if (engineOn) {
                fixedCellLevel = hex.cellLevel();
                fixedPointLevel = hex.pointLevel();
                engineOn = false;
            }
            PolyMesh ext = mesh;
            for (std::size_t i = 0; i < newPts.size(); ++i) {
                ext.points.push_back(newPts[i]);
                fixedPointLevel.push_back(fixedPointLevel[static_cast<std::size_t>(newMaster[i])]);
                st.pointZone.push_back(-1);
            }
            const TopoResult r = changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                                            std::vector<char>(ext.points.size(), 0));
            if (pointToMaster) {
                std::vector<label> reversePointMap(ext.points.size(), -1);
                for (std::size_t q = 0; q < r.pointMap.size(); ++q)
                    reversePointMap[static_cast<std::size_t>(r.pointMap[q])] = static_cast<label>(q);
                pointToMaster->assign(r.pointMap.size(), -1);
                for (std::size_t q = 0; q < r.pointMap.size(); ++q) {
                    const label o = r.pointMap[q];
                    if (o < nP) continue;
                    const label m =
                        reversePointMap[static_cast<std::size_t>(newMaster[static_cast<std::size_t>(o - nP)])];
                    (*pointToMaster)[q] = m;
                    (*pointToMaster)[static_cast<std::size_t>(m)] = m;
                }
            }
            if (reverseFaceMapOut) *reverseFaceMapOut = r.reverseFaceMap;
            applyChange(r, {}, false);
        };
        if (wantRefine) {
            std::cout << "\nHandling cells with snap problems\n---------------------------------\n\n";
            baffleAndSplit(handleSnapProblems);
            mergeFreeStanding();
            {
                const label nNonManifold = nonManifoldPoints(mesh, quality::cellFaces(mesh));
                std::cout << "dupNonManifoldPoints : Found : " << nNonManifold << " non-manifold points (out of "
                          << mesh.nPoints() << ")\n";
                if (nNonManifold > 0)
                    dupNonManifoldPoints();
                else if (of13)
                    updateIntersections({});  // OpenFOAM 13 changes the unchanged mesh
                const std::size_t nCouples = duplicateFaces(mesh).size();
                std::cout << "Detected unsplittable baffles : " << nCouples << "\n";
                if (nCouples > 0) {
                    // Merge the baffles left after the point duplication, then
                    // remove any now dangling parts.
                    mergeBaffles(duplicateFaces(mesh));
                    splitMeshRegions();
                    std::cout << "Merged free-standing baffles in = " << timer.increment() << " s.\n";
                }
            }
        }  // wantRefine

        // meshRefinement::mergePatchFacesUndo + mergeEdgesUndo (after
        // castellation with cos 45, after snapping with the feature cos).
        // preserve: faces whose merge sets are dropped (baffle pairs of
        // internal/baffle faceZones after snapping).
        // concaveCos: combineFaces' concavity limit (layers: concaveAngle);
        // by default the same as minCos.
        auto mergeFacesAndEdges = [&](const double minCos, const bool castellation,
                                      const std::vector<char>* preserve = nullptr, bool mergeSize4 = false,
                                      double concaveCos = 2.0, const std::vector<int>* mergeFacesOf = nullptr) {
            if (concaveCos == 2.0) concaveCos = minCos;
            // motionSmoother::checkMesh of an undo iteration: faces in error.
            auto undoCheck = [&](label iteration, std::vector<char>& wrong) {
                std::cout << "\nUndo iteration " << iteration << "\n----------------\n";
                const MeshGeometry g = computeGeometry(mesh);
                const auto cells = quality::cellFaces(mesh);
                std::vector<label> all(static_cast<std::size_t>(mesh.nFaces()));
                std::iota(all.begin(), all.end(), 0);
                std::string log;
                const label nErrors = quality::checkMesh(mesh, g, cells, qc, all, {}, wrong, log);
                std::cout << log;
                return nErrors;
            };
            // Points added by an undo go after the existing ones: the change
            // is made on a copy holding them, with their levels and zones.
            auto withAddedPoints = [&](const std::vector<Vec3>& pts, const std::vector<label>& levels) {
                PolyMesh ext = mesh;
                for (std::size_t i = 0; i < pts.size(); ++i) {
                    ext.points.push_back(pts[i]);
                    fixedPointLevel.push_back(levels[i]);
                    st.pointZone.push_back(-1);
                }
                return ext;
            };
            auto reversePointMap = [](const TopoResult& r, std::size_t nOld) {
                std::vector<label> rev(nOld, -1);
                for (std::size_t i = 0; i < r.pointMap.size(); ++i)
                    rev[static_cast<std::size_t>(r.pointMap[i])] = static_cast<label>(i);
                return rev;
            };
            // meshRefinement::growFaceCellFace: all faces of the cells on
            // either side of the given faces, ascending.
            auto growFaceCellFace = [](const PolyMesh& m, const std::vector<label>& faces) {
                const auto cells = quality::cellFaces(m);
                std::vector<char> sel(static_cast<std::size_t>(m.nFaces()), 0);
                for (label f : faces) {
                    for (label g : cells[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])])
                        sel[static_cast<std::size_t>(g)] = 1;
                    if (f < m.nInternalFaces())
                        for (label g : cells[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])])
                            sel[static_cast<std::size_t>(g)] = 1;
                }
                std::vector<label> out;
                for (label f = 0; f < m.nFaces(); ++f)
                    if (sel[static_cast<std::size_t>(f)]) out.push_back(f);
                return out;
            };

            // ---- meshRefinement::mergePatchFacesUndo (combineFaces).
            if (castellation) std::cout << "\nMerge refined boundary faces\n----------------------------\n\n";
            {
                static const std::set<std::string> kConstraint = {"empty",
                                                                  "symmetry",
                                                                  "symmetryPlane",
                                                                  "wedge",
                                                                  "cyclic",
                                                                  "cyclicAMI",
                                                                  "cyclicACMI",
                                                                  "cyclicSlip",
                                                                  "processor",
                                                                  "processorCyclic",
                                                                  "nonuniformTransformCyclic"};
                const label nInt = mesh.nInternalFaces();
                std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                    for (label i = 0; i < mesh.patches[pi].size; ++i)
                        facePatch[static_cast<std::size_t>(mesh.patches[pi].start + i)] = static_cast<label>(pi);
                std::vector<label> inserted;
                // The patches whose faces may merge: the meshed patches, in
                // order; OpenFOAM 13's layer phase: a labelHashSet of them
                // with the layers' mergeFaces yes added and no removed.
                std::vector<label> mergePatches;
                for (const std::string& name : meshedPatches)
                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                        if (mesh.patches[pi].name == name) mergePatches.push_back(static_cast<label>(pi));
                if (mergeFacesOf) {
                    std::vector<label> ins = mergePatches;
                    for (std::size_t pi = 0; pi < mergeFacesOf->size(); ++pi)
                        if ((*mergeFacesOf)[pi] == 1) ins.push_back(static_cast<label>(pi));
                    std::vector<label> ordered =
                        labelHashSetOrder(ins, 2 * static_cast<label>(mergePatches.size()), true);
                    mergePatches.clear();
                    for (label pi : ordered)
                        if (static_cast<std::size_t>(pi) >= mergeFacesOf->size() ||
                            (*mergeFacesOf)[static_cast<std::size_t>(pi)] != 0)
                            mergePatches.push_back(pi);
                }
                std::vector<char> isMergePatch(mesh.patches.size(), 0);
                for (label pi : mergePatches) isMergePatch[static_cast<std::size_t>(pi)] = 1;
                for (label pi : mergePatches) {
                    const Patch& pt = mesh.patches[static_cast<std::size_t>(pi)];
                    if (kConstraint.count(pt.type)) continue;
                    for (label i = 0; i < pt.size; ++i)
                        inserted.push_back(mesh.owner[static_cast<std::size_t>(pt.start + i)]);
                }
                {
                    std::vector<char> seen(static_cast<std::size_t>(mesh.nCells), 0);
                    std::vector<label> uniq;
                    for (label c : inserted)
                        if (!seen[static_cast<std::size_t>(c)]) {
                            seen[static_cast<std::size_t>(c)] = 1;
                            uniq.push_back(c);
                        }
                    inserted = std::move(uniq);
                }
                const std::vector<label> boundaryCells = labelHashSetOrder(inserted, mesh.nFaces() - nInt);
                const MeshGeometry g = computeGeometry(mesh);
                const auto cells = quality::cellFaces(mesh);
                const auto edgeNo = foamEdgeNumbers(mesh);
                auto unit = [](const Vec3& a) {
                    const double n = std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
                    return n > fk::vSmall() ? Vec3{a.x / n, a.y / n, a.z / n} : Vec3{0, 0, 0};
                };
                auto dotV3 = [](const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; };
                std::vector<std::vector<label> > allSets;
                for (label c : boundaryCells) {
                    const auto& cF = cells[static_cast<std::size_t>(c)];
                    // Per edge of the cell (labelHashSet order): its two faces.
                    std::vector<label> edgeIns;
                    std::map<label, std::vector<label> > edgeFaces;  // edge -> cell faces, ascending
                    std::vector<label> sortedF(cF.begin(), cF.end());
                    std::sort(sortedF.begin(), sortedF.end());
                    for (label f : cF) {
                        const label n = mesh.faceSize(f);
                        for (label i = 0; i < n; ++i)
                            edgeIns.push_back(edgeNo.at(edgeKey64(mesh.face(f)[i], mesh.face(f)[(i + 1) % n])));
                    }
                    for (label f : sortedF) {
                        const label n = mesh.faceSize(f);
                        for (label i = 0; i < n; ++i) {
                            auto& ef = edgeFaces[edgeNo.at(edgeKey64(mesh.face(f)[i], mesh.face(f)[(i + 1) % n]))];
                            if (ef.empty() || ef.back() != f) ef.push_back(f);
                        }
                    }
                    {
                        std::set<label> s2;
                        std::vector<label> u;
                        for (label e : edgeIns)
                            if (s2.insert(e).second) u.push_back(e);
                        edgeIns = std::move(u);
                    }
                    const std::vector<label> cEdges = labelHashSetOrder(edgeIns, 128);
                    // regioniseFaces
                    std::vector<label> regionKeys;  // faceRegion insertion order
                    std::map<label, label> faceRegion;
                    for (label e : cEdges) {
                        const auto& ef = edgeFaces.at(e);
                        if (ef.size() < 2) continue;
                        const label f0 = ef[0], f1 = ef[1];
                        const label p0 = facePatch[static_cast<std::size_t>(f0)],
                                    p1 = facePatch[static_cast<std::size_t>(f1)];
                        if (p0 == -1 || p1 == -1) continue;
                        if (kConstraint.count(mesh.patches[static_cast<std::size_t>(p0)].type) ||
                            kConstraint.count(mesh.patches[static_cast<std::size_t>(p1)].type))
                            continue;
                        if (p0 != p1) continue;
                        // OpenFOAM 13 regioniseFaces: only faces of the
                        // merge patches (v1912: any patch).
                        if (of13 && !isMergePatch[static_cast<std::size_t>(p0)]) continue;
                        if (dotV3(unit(g.faceAreas[static_cast<std::size_t>(f0)]),
                                  unit(g.faceAreas[static_cast<std::size_t>(f1)])) <= minCos)
                            continue;
                        const auto i0 = faceRegion.find(f0), i1 = faceRegion.find(f1);
                        const label r0 = i0 == faceRegion.end() ? -1 : i0->second;
                        const label r1 = i1 == faceRegion.end() ? -1 : i1->second;
                        auto insert = [&](label f, label r) {
                            faceRegion[f] = r;
                            regionKeys.push_back(f);
                        };
                        if (r0 == -1) {
                            if (r1 == -1) {
                                const label use = static_cast<label>(faceRegion.size());
                                insert(f0, use);
                                insert(f1, use);
                            } else {
                                insert(f0, r1);
                            }
                        } else if (r1 == -1) {
                            insert(f1, r0);
                        } else if (r0 != r1) {
                            const label use = std::min(r0, r1), freeR = std::max(r0, r1);
                            for (auto& kv : faceRegion)
                                if (kv.second == freeR) kv.second = use;
                        }
                    }
                    if (faceRegion.empty()) continue;
                    // faceNeighboursValid
                    if (faceRegion.size() > 1) {
                        bool valid = true;
                        for (label f : cF) {
                            if (faceRegion.count(f)) continue;
                            std::vector<label> nbrFaces;
                            std::set<label> nbrRegions;
                            const label n = mesh.faceSize(f);
                            for (label i = 0; i < n; ++i) {
                                const auto& ef =
                                    edgeFaces.at(edgeNo.at(edgeKey64(mesh.face(f)[i], mesh.face(f)[(i + 1) % n])));
                                label other = -1;
                                if (ef.size() >= 2) other = ef[0] == f ? ef[1] : ef[0];
                                const auto it = faceRegion.find(other);
                                if (it != faceRegion.end())
                                    nbrRegions.insert(it->second);
                                else if (std::find(nbrFaces.begin(), nbrFaces.end(), other) == nbrFaces.end())
                                    nbrFaces.push_back(other);
                            }
                            if (nbrFaces.size() + nbrRegions.size() < 3) {
                                valid = false;
                                break;
                            }
                        }
                        if (!valid) continue;
                    }
                    // Region -> faces in faceRegion's hash order; sets in the
                    // hash order of the regions.
                    const std::vector<label> faceOrder = labelHashSetOrder(regionKeys, static_cast<label>(cF.size()));
                    std::map<label, std::vector<label> > regionToFaces;
                    std::vector<label> regionIns;
                    for (label f : faceOrder) {
                        const label r = faceRegion.at(f);
                        auto& v = regionToFaces[r];
                        if (v.empty()) regionIns.push_back(r);
                        v.push_back(f);
                    }
                    for (label r : labelHashSetOrder(regionIns, static_cast<label>(faceRegion.size()))) {
                        const auto& setFaces = regionToFaces.at(r);
                        std::vector<label> loop;
                        if (!outsideFace(mesh, setFaces, loop)) continue;
                        // combineFaces::convexFace: the sign comes from the
                        // merged (outside) face's own area normal.
                        if (!convexFace(concaveCos, mesh.points, loop,
                                        ofFaceAreaNormal(mesh.points, loop.data(), static_cast<label>(loop.size()))))
                            continue;
                        allSets.push_back(setFaces);
                    }
                }
                if (preserve) {
                    std::vector<std::vector<label> > kept;
                    for (auto& set : allSets) {
                        bool keep = true;
                        for (label f : set) keep = keep && !(*preserve)[static_cast<std::size_t>(f)];
                        if (keep) kept.push_back(std::move(set));
                    }
                    allSets.swap(kept);
                }
                if (mergeSize4) {
                    // meshRefinement::mergePatchFaces(mergeSize 4), its
                    // compaction loop as written (`compactI != setI` drops
                    // the first set).
                    std::size_t compactI = 0;
                    for (std::size_t setI = 0; setI < allSets.size(); ++setI)
                        if (allSets[setI].size() == 4 && compactI != setI) allSets[compactI++] = allSets[setI];
                    allSets.resize(compactI);
                }
                std::cout << "Merging " << allSets.size() << " sets of faces.\n\n";
                if (allSets.empty()) {
                    if (!mergeSize4) std::cout << "No faces merged ...\n";
                } else {
                    // combineFaces::setRefinement: the master (first) face
                    // becomes the outside face, the others go, and so do
                    // the points no face uses any more (kept for undo).
                    std::vector<TopoFace> faces = topoFaces(mesh);
                    std::vector<label> nPointFaces(static_cast<std::size_t>(mesh.nPoints()), 0);
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        for (label i = 0; i < mesh.faceSize(f); ++i)
                            ++nPointFaces[static_cast<std::size_t>(mesh.face(f)[i])];
                    std::vector<label> masterFace;
                    std::vector<std::vector<std::vector<label> > > setVerts;
                    for (const auto& setFaces : allSets) {
                        std::vector<label> loop;
                        outsideFace(mesh, setFaces, loop);
                        masterFace.push_back(setFaces[0]);
                        setVerts.emplace_back();
                        for (label f : setFaces)
                            setVerts.back().emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                        faces[static_cast<std::size_t>(setFaces[0])].v = loop;
                        for (std::size_t i = 1; i < setFaces.size(); ++i)
                            faces[static_cast<std::size_t>(setFaces[i])].removed = true;
                        for (label f : setFaces)
                            for (label i = 0; i < mesh.faceSize(f); ++i)
                                --nPointFaces[static_cast<std::size_t>(mesh.face(f)[i])];
                        for (label p : loop) ++nPointFaces[static_cast<std::size_t>(p)];
                    }
                    std::vector<char> pointRemoved(static_cast<std::size_t>(mesh.nPoints()), 0);
                    std::vector<Vec3> savedPoints;
                    std::vector<label> savedLevel;
                    std::vector<label> meshToSaved(static_cast<std::size_t>(mesh.nPoints()), -1);
                    {
                        const std::vector<label> lv = curPointLevel();
                        for (std::size_t p = 0; p < pointRemoved.size(); ++p)
                            if (nPointFaces[p] == 0) {
                                pointRemoved[p] = 1;
                                meshToSaved[p] = static_cast<label>(savedPoints.size());
                                savedPoints.push_back(mesh.points[p]);
                                savedLevel.push_back(lv[p]);
                            }
                    }
                    for (auto& sv : setVerts)
                        for (auto& f : sv)
                            for (label& p : f)
                                if (pointRemoved[static_cast<std::size_t>(p)])
                                    p = -meshToSaved[static_cast<std::size_t>(p)] - 1;
                    auto renumber = [&](const TopoResult& r, std::size_t nOldPoints) {
                        const std::vector<label> rev = reversePointMap(r, nOldPoints);
                        for (label& mf : masterFace)
                            if (mf >= 0) mf = r.reverseFaceMap[static_cast<std::size_t>(mf)];
                        for (auto& sv : setVerts)
                            for (auto& f : sv)
                                for (label& p : f)
                                    if (p >= 0) p = rev[static_cast<std::size_t>(p)];
                    };
                    {
                        const TopoResult r = changeMesh(
                            mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), pointRemoved);
                        const std::size_t nOld = mesh.points.size();
                        std::vector<label> newMasters;
                        for (label f : masterFace) newMasters.push_back(r.reverseFaceMap[static_cast<std::size_t>(f)]);
                        applyChange(r, growFaceCellFace(r.mesh, newMasters), false);
                        renumber(r, nOld);
                    }
                    for (label iteration = 0; iteration < 100 && !mergeSize4; ++iteration) {
                        std::vector<char> wrong;
                        if (undoCheck(iteration, wrong) == 0) break;
                        // Masters whose cell uses a face in error.
                        const auto cells = quality::cellFaces(mesh);
                        std::vector<label> restoreSets;
                        for (std::size_t si = 0; si < masterFace.size(); ++si) {
                            const label mf = masterFace[si];
                            if (mf < 0) continue;
                            for (label f : cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mf)])])
                                if (wrong[static_cast<std::size_t>(f)]) {
                                    restoreSets.push_back(static_cast<label>(si));
                                    break;
                                }
                        }
                        std::cout << "Masters that need to be restored:" << restoreSets.size() << "\n";
                        if (restoreSets.empty()) break;
                        // combineFaces::setUnrefinement: the saved points come
                        // back (first use first), the master face gets its
                        // old points, the other faces are added after it.
                        std::vector<TopoFace> tf = topoFaces(mesh);
                        std::vector<label> added(savedPoints.size(), -1);
                        std::vector<Vec3> newPts;
                        std::vector<label> newLevels;
                        std::vector<label> restoredTopo;
                        const label nP = mesh.nPoints();
                        for (label si : restoreSets) {
                            auto& sv = setVerts[static_cast<std::size_t>(si)];
                            for (auto& f : sv)
                                for (label& p : f)
                                    if (p < 0) {
                                        const std::size_t li = static_cast<std::size_t>(-p - 1);
                                        if (added[li] == -1) {
                                            added[li] = nP + static_cast<label>(newPts.size());
                                            newPts.push_back(savedPoints[li]);
                                            newLevels.push_back(savedLevel[li]);
                                        }
                                        p = added[li];
                                    }
                            const label mf = masterFace[static_cast<std::size_t>(si)];
                            tf[static_cast<std::size_t>(mf)].v = sv[0];
                            const label mOwn = tf[static_cast<std::size_t>(mf)].own;
                            const label mPatch = tf[static_cast<std::size_t>(mf)].patch;
                            restoredTopo.push_back(mf);
                            for (std::size_t i = 1; i < sv.size(); ++i) {
                                TopoFace t;
                                t.v = sv[i];
                                t.own = mOwn;
                                t.patch = mPatch;
                                t.master = mf;
                                restoredTopo.push_back(static_cast<label>(tf.size()));
                                tf.push_back(std::move(t));
                            }
                            sv.clear();
                            masterFace[static_cast<std::size_t>(si)] = -1;
                        }
                        const PolyMesh ext = withAddedPoints(newPts, newLevels);
                        const TopoResult r =
                            changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                                       std::vector<char>(ext.points.size(), 0));
                        std::vector<label> restored;
                        for (label t : restoredTopo) restored.push_back(r.reverseFaceMap[static_cast<std::size_t>(t)]);
                        applyChange(r, growFaceCellFace(r.mesh, restored), false);
                        renumber(r, ext.points.size());
                        std::cout << "\n";
                    }
                }
            }

            // ---- meshRefinement::mergeEdgesUndo (removePoints).
            std::cout << "\nMerging all points on surface that\n- are used by only two boundary faces and\n"
                         "- make an angle with a cosine of more than "
                      << out.num(minCos) << ".\n\n";
            std::vector<char> canDelete;
            const label nRemove = straightEdgePoints(mesh, minCos, &canDelete);
            if (nRemove > 0) {
                std::cout << "Removing " << nRemove << " straight edge points ...\n\n";
                // removePoints::setRefinement (undoable): the points go, the
                // faces using them (labelHashSet order) are saved.
                std::vector<Vec3> savedPoints;
                std::vector<char> pointRestored;
                std::vector<label> pointToSaved(static_cast<std::size_t>(mesh.nPoints()), -1);
                std::vector<label> inserted;
                {
                    std::vector<std::vector<label> > pointFaces(static_cast<std::size_t>(mesh.nPoints()));
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        for (label i = 0; i < mesh.faceSize(f); ++i)
                            pointFaces[static_cast<std::size_t>(mesh.face(f)[i])].push_back(f);
                    std::vector<char> seen(static_cast<std::size_t>(mesh.nFaces()), 0);
                    for (label p = 0; p < mesh.nPoints(); ++p) {
                        if (!canDelete[static_cast<std::size_t>(p)]) continue;
                        pointToSaved[static_cast<std::size_t>(p)] = static_cast<label>(savedPoints.size());
                        savedPoints.push_back(mesh.points[static_cast<std::size_t>(p)]);
                        for (label f : pointFaces[static_cast<std::size_t>(p)])
                            if (!seen[static_cast<std::size_t>(f)]) {
                                seen[static_cast<std::size_t>(f)] = 1;
                                inserted.push_back(f);
                            }
                    }
                }
                pointRestored.assign(savedPoints.size(), 0);
                std::vector<label> savedFaceLabels = labelHashSetOrder(inserted, 4 * nRemove);
                std::vector<std::vector<label> > savedFaces;
                std::vector<TopoFace> faces = topoFaces(mesh);
                for (label f : savedFaceLabels) {
                    std::vector<label> nv, sv;
                    for (label i = 0; i < mesh.faceSize(f); ++i) {
                        const label p = mesh.face(f)[i];
                        if (canDelete[static_cast<std::size_t>(p)]) {
                            sv.push_back(-pointToSaved[static_cast<std::size_t>(p)] - 1);
                        } else {
                            nv.push_back(p);
                            sv.push_back(p);
                        }
                    }
                    faces[static_cast<std::size_t>(f)].v = std::move(nv);
                    savedFaces.push_back(std::move(sv));
                }
                auto renumber = [&](const TopoResult& r, std::size_t nOldPoints) {
                    const std::vector<label> rev = reversePointMap(r, nOldPoints);
                    for (label& f : savedFaceLabels)
                        if (f >= 0) f = r.reverseFaceMap[static_cast<std::size_t>(f)];
                    for (auto& f : savedFaces)
                        for (label& p : f)
                            if (p >= 0) p = rev[static_cast<std::size_t>(p)];
                };
                {
                    const TopoResult r =
                        changeMesh(mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), canDelete);
                    const std::size_t nOld = mesh.points.size();
                    std::vector<label> moved;
                    for (label f : savedFaceLabels) moved.push_back(r.reverseFaceMap[static_cast<std::size_t>(f)]);
                    applyChange(r, growFaceCellFace(r.mesh, moved), false);
                    renumber(r, nOld);
                }
                // meshRefinement::doRestorePoints: removePoints::
                // getUnrefimentSet + setUnrefinement for the given faces.
                // Restored points get point level -1 (hexRef8 maps added
                // points to -1 and nothing restores them).
                auto restorePoints = [&](const std::vector<label>& undoFaces) {
                    std::vector<char> undo(static_cast<std::size_t>(mesh.nFaces()), 0);
                    for (label f : undoFaces) undo[static_cast<std::size_t>(f)] = 1;
                    std::vector<label> ins;
                    std::vector<char> inSet(savedPoints.size(), 0);
                    for (std::size_t si = 0; si < savedFaceLabels.size(); ++si) {
                        if (!undo[static_cast<std::size_t>(savedFaceLabels[si])]) continue;
                        for (label p : savedFaces[si])
                            if (p < 0 && !inSet[static_cast<std::size_t>(-p - 1)]) {
                                inSet[static_cast<std::size_t>(-p - 1)] = 1;
                                ins.push_back(-p - 1);
                            }
                    }
                    const std::vector<label> localPoints = labelHashSetOrder(ins, static_cast<label>(undoFaces.size()));
                    std::vector<label> added(savedPoints.size(), -1);
                    std::vector<Vec3> newPts;
                    const label nP = mesh.nPoints();
                    for (label li : localPoints) {
                        if (pointRestored[static_cast<std::size_t>(li)]) fatal("internal: point restored twice");
                        added[static_cast<std::size_t>(li)] = nP + static_cast<label>(newPts.size());
                        newPts.push_back(savedPoints[static_cast<std::size_t>(li)]);
                        pointRestored[static_cast<std::size_t>(li)] = 1;
                    }
                    std::vector<TopoFace> tf = topoFaces(mesh);
                    std::vector<char> keep(savedFaceLabels.size(), 1);
                    for (std::size_t si = 0; si < savedFaceLabels.size(); ++si) {
                        bool touches = false;
                        for (label p : savedFaces[si])
                            if (p < 0 && inSet[static_cast<std::size_t>(-p - 1)]) touches = true;
                        if (!touches) continue;
                        std::vector<label> nv;
                        bool hasSaved = false;
                        for (label& p : savedFaces[si]) {
                            if (p < 0) {
                                const label a = added[static_cast<std::size_t>(-p - 1)];
                                if (a != -1) {
                                    p = a;
                                    nv.push_back(a);
                                } else {
                                    hasSaved = true;
                                }
                            } else {
                                nv.push_back(p);
                            }
                        }
                        tf[static_cast<std::size_t>(savedFaceLabels[si])].v = std::move(nv);
                        if (!hasSaved) keep[si] = 0;
                    }
                    {
                        std::vector<label> fl;
                        std::vector<std::vector<label> > fv;
                        for (std::size_t si = 0; si < savedFaceLabels.size(); ++si)
                            if (keep[si]) {
                                fl.push_back(savedFaceLabels[si]);
                                fv.push_back(std::move(savedFaces[si]));
                            }
                        savedFaceLabels = std::move(fl);
                        savedFaces = std::move(fv);
                    }
                    const PolyMesh ext = withAddedPoints(newPts, std::vector<label>(newPts.size(), -1));
                    const TopoResult r = changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                                                    std::vector<char>(ext.points.size(), 0));
                    std::vector<label> retest;
                    for (label f : undoFaces)
                        if (r.reverseFaceMap[static_cast<std::size_t>(f)] >= 0)
                            retest.push_back(r.reverseFaceMap[static_cast<std::size_t>(f)]);
                    applyChange(r, growFaceCellFace(r.mesh, retest), false);
                    renumber(r, ext.points.size());
                };
                for (label iteration = 0; iteration < 100; ++iteration) {
                    std::vector<char> wrong;
                    const label nErrors = undoCheck(iteration, wrong);
                    if (nErrors == 0) break;
                    std::vector<char> isSaved(static_cast<std::size_t>(mesh.nFaces()), 0);
                    for (label f : savedFaceLabels) isSaved[static_cast<std::size_t>(f)] = 1;
                    std::vector<label> masterErrorFaces;
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (isSaved[static_cast<std::size_t>(f)] && wrong[static_cast<std::size_t>(f)])
                            masterErrorFaces.push_back(f);
                    std::cout << "Detected " << masterErrorFaces.size()
                              << " error faces on boundaries that have been merged. These will be restored to their "
                                 "original faces.\n\n";
                    if (masterErrorFaces.empty()) {
                        std::cout << "Detected " << nErrors
                                  << " error faces in mesh. Restoring neighbours of faces in error.\n\n";
                        std::vector<label> errorFaces;
                        for (label f = 0; f < mesh.nFaces(); ++f)
                            if (wrong[static_cast<std::size_t>(f)]) errorFaces.push_back(f);
                        restorePoints(growFaceCellFace(mesh, errorFaces));
                        break;
                    }
                    restorePoints(masterErrorFaces);
                }
            } else {
                std::cout << "No straight edges simplified and no points removed ...\n";
            }
        };
        // snappyRefineDriver::erodeNonManifoldZoneFaces (v2412 buffer-layer
        // meshes with faceZones): zone faces with both an open edge and a
        // non-manifold edge (counted over the zone faces) leave their zone,
        // until none does.
        if (wantRefine && handleSnapProblems && bufferMesh && !st.extras.faceZones.empty()) {
            std::cout << "\nErode non-manifold zone faces\n-----------------------------\n\n";
            label nChanged = 0;
            while (true) {
                std::vector<label> zoneFaces;
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (st.faceZone[static_cast<std::size_t>(f)] >= 0) zoneFaces.push_back(f);
                std::map<std::pair<label, label>, label> edgeCount;
                auto forEdges = [&](label f, const std::function<void(const std::pair<label, label>&)>& fn) {
                    const label n = mesh.faceSize(f);
                    const label* v = mesh.face(f);
                    for (label k = 0; k < n; ++k) fn({std::min(v[k], v[(k + 1) % n]), std::max(v[k], v[(k + 1) % n])});
                };
                for (label f : zoneFaces) forEdges(f, [&](const auto& e) { ++edgeCount[e]; });
                std::vector<label> eroded;
                for (label f : zoneFaces) {
                    label nOpen = 0, nNonManif = 0;
                    forEdges(f, [&](const auto& e) {
                        const label c = edgeCount[e];
                        if (c == 1)
                            ++nOpen;
                        else if (c > 2)
                            ++nNonManif;
                    });
                    if (nNonManif > 0 && nOpen > 0) eroded.push_back(f);
                }
                if (eroded.empty()) break;
                for (label f : eroded) {
                    st.faceZone[static_cast<std::size_t>(f)] = -1;
                    st.faceFlip[static_cast<std::size_t>(f)] = 0;
                }
                nChanged += static_cast<label>(eroded.size());
            }
            std::cout << "Eroded " << nChanged << " free-standing zone faces in = " << timer.increment() << " s.\n";
        }
        // mergePatchFaces only when preparing for snapping.
        if (wantRefine && handleSnapProblems)
            mergeFacesAndEdges(std::cos(45.0 * 3.14159265358979323846 / 180.0), true, nullptr, !mergePatchFacesOn);

        // Remove patches without faces (after snapping when snapping).
        auto removeEmptyPatches = [&]() {
            std::vector<Patch> keptPatches;
            std::vector<io::PatchInfo> keptInfo;
            // OpenFOAM 13 removeZeroSizedPatches: constraint types stay, the
            // removed patches are listed.
            static const std::set<std::string> constraintTypes = {"empty",
                                                                  "wedge",
                                                                  "symmetry",
                                                                  "symmetryPlane",
                                                                  "cyclic",
                                                                  "cyclicSlip",
                                                                  "cyclicAMI",
                                                                  "processor",
                                                                  "processorCyclic",
                                                                  "nonConformalCyclic",
                                                                  "nonConformalError",
                                                                  "nonConformalProcessorCyclic",
                                                                  "internal"};
            std::string removedLog;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                if (mesh.patches[p].size > 0 || (of13 && constraintTypes.count(mesh.patches[p].type))) {
                    keptPatches.push_back(mesh.patches[p]);
                    keptInfo.push_back(st.extras.patches[p]);
                } else {
                    removedLog += "    " + mesh.patches[p].name + " type " + mesh.patches[p].type + " at position " +
                                  std::to_string(p) + "\n";
                }
            }
            if (of13 && !removedLog.empty()) std::cout << "\nRemoving zero-sized patches:\n" << removedLog << "\n";
            mesh.patches = keptPatches;
            st.extras.patches = keptInfo;
        };
        if (wantRefine && !keepPatches && !wantSnap && !wantLayers) removeEmptyPatches();

        // ------------------------------------------------------------ write
        double timeValue = control.startTime;
        if (wantRefine && !overwrite) timeValue += control.deltaT;
        fs::path outDir;
        std::string location0;
        // A scalar field file in time directory tdir: zero dimensions,
        // defaultType on the plain patches (constraint patches keep their
        // type), with a value entry when patchValues is given.
        auto writeScalarField = [&](const std::string& tdir, const char* cls, const char* name,
                                    const std::vector<double>& v, const char* defaultType,
                                    const std::vector<std::vector<double> >* patchValues) {
            const io::WriteOptions fo = control.writeOptions();
            std::string t = io::fileHeader(cls, tdir, name, fo);
            // Field headers carry the arch line only in binary, after the class.
            // (v2412: the arch line always, where fileHeader puts it.)
            const std::size_t a = io::v2412Dialect() ? std::string::npos : t.find("    arch ");
            if (a != std::string::npos) {
                const std::string archLine = t.substr(a, t.find('\n', a) + 1 - a);
                t.erase(a, archLine.size());
                if (fo.binary) {
                    const std::size_t c = t.find("    class ");
                    if (c != std::string::npos) t.insert(t.find('\n', c) + 1, archLine);
                }
            }
            // OpenFOAM 13: dimensionless as "[]", one blank line.
            t += of13                 ? "dimensions      [];\n\n"
                 : io::v2412Dialect() ? "dimensions      [0 0 0 0 0 0 0];\n\n"
                                      : "dimensions      [0 0 0 0 0 0 0];\n\n\n";
            auto valueText = [&](const std::vector<double>& vals) {
                std::string r;
                bool same = !vals.empty();
                for (double x : vals) same = same && x == vals[0];
                if (same) {
                    std::ostringstream os;
                    os.precision(control.writePrecision);
                    os << "uniform " << vals[0] << ";\n";
                    r = os.str();
                } else {
                    r = "nonuniform List<scalar> \n";
                    io::appendScalarList(r, vals.data(), vals.size(), 1, fo);
                    if (fo.binary) {
                        while (!r.empty() && r.back() == '\n') r.pop_back();
                    } else if (r.back() != '\n') {
                        r += '\n';
                    }
                    r += ";\n";
                }
                return r;
            };
            t += "internalField   " + valueText(v);
            t += "\nboundaryField\n{\n";
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                static const std::set<std::string> constraint = {"empty",  "symmetryPlane", "symmetry", "wedge",
                                                                 "cyclic", "cyclicAMI",     "processor"};
                if (pt.type != "patch" && pt.type != "wall" && !constraint.count(pt.type))
                    io::refuse(kTool, std::string("writing the ") + name + " field with " + pt.type + " patches");
                t += "    " + pt.name + "\n    {\n        type            " +
                     (constraint.count(pt.type) ? pt.type : std::string(defaultType)) + ";\n";
                if (patchValues && !constraint.count(pt.type))
                    t += "        value           " + valueText((*patchValues)[pi]);
                t += "    }\n";
            }
            t += "}\n";
            t += io::fileFooter();
            io::writeFileContents((root / tdir / name).string(), t, fo.compress);
        };
        auto writeMesh = [&](const std::string& msg) {
            printMeshInfo(msg);
            const std::string tname = overwrite ? "constant" : io::timeName(timeValue, control);
            std::cout << "Writing mesh to time " << tname << "\n";
            outDir = overwrite ? meshDir : root / tname / "polyMesh";
            location0 = (fs::path(tname) / "polyMesh").string();
            listsToZones(st);
            st.extras.topoChangeNote = of13;  // OpenFOAM 13 note after its topology changes
            io::WriteOptions wo = control.writeOptions();
            wo.pointsMinPrecision = 0;
            if (!keepSets) fs::remove_all(outDir / "sets");
            fs::create_directories(outDir);
            io::writePolyMesh(mesh, outDir.string(), wo, &st.extras, location0);
            if (tetBaseMesh && tetBaseMesh->points.size() == mesh.points.size() &&
                std::equal(mesh.points.begin(), mesh.points.end(), tetBaseMesh->points.begin(),
                           [](const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }) &&
                tetBaseMesh->faceOffsets == mesh.faceOffsets && tetBaseMesh->faceVertices == mesh.faceVertices &&
                tetBaseMesh->owner == mesh.owner && tetBaseMesh->neighbour == mesh.neighbour)
                writeLabelList(outDir / "tetBasePtIs", "labelList", location0, "tetBasePtIs",
                               functionObjects::tetBasePointsOF13(mesh, computeGeometry(mesh)), wo);
            for (const char* z : {"cellZones", "faceZones", "pointZones"})
                if (!of13 && !fs::exists(outDir / z)) {
                    const std::string key = std::string(z) == "cellZones"   ? "cellLabels"
                                            : std::string(z) == "faceZones" ? "faceLabels"
                                                                            : "pointLabels";
                    io::writeZones({}, (outDir / z).string(), "regIOobject", key.c_str(), wo, location0);
                }
            if (writeRefinement) {
                writeLabelList(outDir / "cellLevel", "labelList", location0, "cellLevel", curCellLevel(), wo);
                writeLabelList(outDir / "pointLevel", "labelList", location0, "pointLevel", curPointLevel(), wo);
                writeLabelList(outDir / "surfaceIndex", "labelList", location0, "surfaceIndex", surfaceIndex, wo);
                {
                    // Binary format only changes the header (the value is a
                    // plain dictionary entry).
                    std::ostringstream ls;
                    ls << ofHeader("uniformDimensionedScalarField", location0, "level0Edge", wo);
                    ls.precision(control.writePrecision);
                    ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << hex.level0Edge() << ";\n\n"
                       << io::fileFooter();
                    io::writeFileContents((outDir / "level0Edge").string(), ls.str(), wo.compress);
                }
            }
            // meshRefinement::dumpRefinementLevel: volScalarField cellLevel
            // (zeroGradient) and pointScalarField pointLevel (calculated) in
            // the current time.
            if (writeLevels) {
                const std::string tdir = io::timeName(overwrite ? control.startTime : timeValue, control);
                fs::create_directories(root / tdir);
                auto writeLevelField = [&](const char* cls, const char* name, const std::vector<label>& lv,
                                           const char* defaultType) {
                    writeScalarField(tdir, cls, name, std::vector<double>(lv.begin(), lv.end()), defaultType, nullptr);
                };
                if (of13) {
                    // OpenFOAM 13: calculated patches with their value (0).
                    std::vector<std::vector<double> > zeros;
                    for (const Patch& pt : mesh.patches)
                        zeros.emplace_back(static_cast<std::size_t>(std::max<label>(pt.size, 1)), 0.0);
                    const std::vector<label>& cl = curCellLevel();
                    writeScalarField(tdir, "volScalarField", "cellLevel", std::vector<double>(cl.begin(), cl.end()),
                                     "calculated", &zeros);
                } else {
                    writeLevelField("volScalarField", "cellLevel", curCellLevel(), "zeroGradient");
                }
                writeLevelField("pointScalarField", "pointLevel", curPointLevel(), "calculated");
            }
            std::cout << "Wrote mesh in = " << timer.increment() << " s.\n";
        };
        if (wantRefine) {
            writeMesh("Refined mesh");
            std::cout << "Mesh refined in = " << timer.increment() << " s.\n";
        }  // wantRefine
        // ------------------------------------------------------------ snap
        // snappySnapDriver::doSnap without feature snapping (motionSmoother
        // with fixedValue displacement on the meshed patches and slip on the
        // others).
        // meshRefinement::createZoneBaffles over every faceZone: each zone
        // face becomes a baffle pair (master patch on the side the zone
        // points away from).
        auto createAllZoneBaffles = [&]() {
            const std::size_t nFaceZones = st.extras.faceZones.size();
            // (OpenFOAM 13: when there are named surfaces.)
            bool named = !of13 && nFaceZones > 0;
            if (of13)
                for (const RefSurface& rs : surfaces) named = named || !rs.faceZone.empty();
            if (named) {
                std::cout << "Converting zoned faces into baffles ...\n";
                std::vector<label> ownPatch(static_cast<std::size_t>(mesh.nFaces()), -1), neiPatch(ownPatch);
                std::vector<label> nBaffles(nFaceZones, 0);
                for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                    const label z = st.faceZone[static_cast<std::size_t>(f)];
                    // (OpenFOAM 13: the mesh's own faceZones, without
                    // patches, are not baffled.)
                    if (z < 0 || static_cast<std::size_t>(z) >= zoneMasterPatch.size() ||
                        zoneMasterPatch[static_cast<std::size_t>(z)] < 0)
                        continue;
                    const label mp = zoneMasterPatch[static_cast<std::size_t>(z)],
                                sp = zoneSlavePatch[static_cast<std::size_t>(z)];
                    const bool flip = st.faceFlip[static_cast<std::size_t>(f)] != 0;
                    ownPatch[static_cast<std::size_t>(f)] = flip ? sp : mp;
                    neiPatch[static_cast<std::size_t>(f)] = flip ? mp : sp;
                    ++nBaffles[static_cast<std::size_t>(z)];
                }
                label nTotal = 0;
                for (label n : nBaffles) nTotal += n;
                if (of13) {
                    // OpenFOAM 13 getZoneBafflePatches: the patches of region
                    // 0 of each named surface; always reports the count.
                    for (const RefSurface& rs : surfaces) {
                        if (rs.faceZone.empty()) continue;
                        const RefRegion& r0 = rs.regions.front();
                        std::cout << "For zone " << rs.faceZone << " found patches "
                                  << mesh.patches[static_cast<std::size_t>(r0.patch)].name << " and "
                                  << mesh.patches[static_cast<std::size_t>(r0.slavePatch)].name << "\n";
                    }
                    if (nTotal > 0) createBaffles(ownPatch, neiPatch);
                } else if (nTotal > 0) {
                    std::cout << "\n"
                              << std::left << std::setw(30) << "FaceZone" << std::setw(10) << "FaceType"
                              << std::setw(10) << "nBaffles" << "\n"
                              << std::setw(30) << "--------" << std::setw(10) << "--------" << std::setw(10)
                              << "--------" << "\n";
                    for (std::size_t z = 0; z < nFaceZones; ++z)
                        std::cout << std::setw(30) << st.extras.faceZones[z].name << std::setw(10) << zoneFaceType[z]
                                  << std::setw(10) << nBaffles[z] << "\n";
                    std::cout << "\n";
                    createBaffles(ownPatch, neiPatch);
                }
                std::cout << "Created " << nTotal << " baffles in = " << timer.increment() << " s\n\n\n";
            }
        };
        // resume: the second pass after the buffer layer (castellatedBufferLayer)
        // was added, the snapping itself; true when the pass stopped there.
        label bufferInitErrors = 0;
        auto doSnap = [&](bool resume) -> bool {
            const io::Dictionary& snapDict = sub(dict, "snapControls");
            const label nSmoothPatch = snapDict.get<label>("nSmoothPatch");
            const double snapTol = snapDict.get<double>("tolerance");
            const label nSmoothDispl = snapDict.get<label>("nSolveIter");
            const label nSnap = snapDict.get<label>("nRelaxIter");
            if (snapDict.getOrDefault<label>("nSmoothInternal", 0) > 0) io::refuse(kTool, "nSmoothInternal");
            // Feature snapping: only the iteration scheme without attraction
            // (implicit, explicit and multi-region feature snapping off).
            const label nFeatureSnap = snapDict.getOrDefault<label>("nFeatureSnapIter", -1);
            const bool doFeatures = nFeatureSnap > 0;
            const bool implicitSnap = snapDict.getOrDefault<bool>("implicitFeatureSnap", false);
            const bool explicitSnap = snapDict.getOrDefault<bool>("explicitFeatureSnap", true);
            const bool stringFeatures = snapDict.getOrDefault<bool>("stringFeatures", true);
            const label nFeatIter = doFeatures ? nFeatureSnap : 1;
            const bool multiRegionSnap = snapDict.getOrDefault<bool>("multiRegionFeatureSnap", false);
            bool snapCyclic = false;
            for (const auto& [a, b] : cyclicPairs(mesh))
                snapCyclic = snapCyclic || mesh.patches[static_cast<std::size_t>(a)].size > 0;
            if (doFeatures && explicitSnap && snapCyclic)
                io::refuse(kTool, "explicit feature snapping on meshes with cyclic patches");
            if (doFeatures) {
                // OpenFOAM 13 has none of these switches.
                if (!of13 && snapDict.getOrDefault<bool>("explicitFeatureSnap", true)) {
                    if (snapDict.getOrDefault<bool>("releasePoints", false)) io::refuse(kTool, "releasePoints");
                    if (snapDict.getOrDefault<bool>("avoidDiagonal", false)) io::refuse(kTool, "avoidDiagonal");
                    if (snapDict.getOrDefault<bool>("baffleFeaturePoints", false))
                        io::refuse(kTool, "baffleFeaturePoints");
                    if (!snapDict.getOrDefault<bool>("detectBaffles", true)) io::refuse(kTool, "detectBaffles false");
                }
                if (snapDict.getOrDefault<label>("nFaceSplitInterval", std::numeric_limits<label>::min()) > 0)
                    io::refuse(kTool, "face splitting (nFaceSplitInterval)");
            }
            const bool detectNear = snapDict.getOrDefault<bool>("detectNearSurfacesSnap", true);
            const bool strictRegionSnap = snapDict.getOrDefault<bool>("strictRegionSnap", false);
            if (strictRegionSnap && (of13 || !io::v2412Dialect())) io::refuse(kTool, "strictRegionSnap");
            const double featAngle = refineDict.get<double>("resolveFeatureAngle");
            const double featureCos = (featAngle < 0 || featAngle > 180)
                                          ? -fk::great()
                                          : std::cos(featAngle * 3.14159265358979323846 / 180.0);
            const double planarCos = std::cos(planarAngle * 3.14159265358979323846 / 180.0);
            double errorReduction = 0;
            label nSmoothScale = 0;
            {
                const io::Dictionary* d = &motionDict;
                while (d && !d->found("errorReduction")) d = d->parent();
                if (!d) fatal("Entry 'errorReduction' not found in dictionary " + motionDict.path());
                errorReduction = d->get<double>("errorReduction");
                d = &motionDict;
                while (d && !d->found("nSmoothScale")) d = d->parent();
                if (!d) fatal("Entry 'nSmoothScale' not found in dictionary " + motionDict.path());
                nSmoothScale = d->get<label>("nSmoothScale");
            }
            static const std::set<std::string> kConstraint = {"empty",
                                                              "symmetry",
                                                              "symmetryPlane",
                                                              "wedge",
                                                              "cyclic",
                                                              "cyclicAMI",
                                                              "cyclicACMI",
                                                              "cyclicSlip",
                                                              "processor",
                                                              "processorCyclic",
                                                              "nonuniformTransformCyclic"};
            for (const Patch& pt : mesh.patches)
                if (kConstraint.count(pt.type) && pt.type != "symmetry" && pt.type != "symmetryPlane" &&
                    pt.type != "empty" && pt.type != "cyclic" && pt.type != "cyclicSlip" && pt.size > 0)
                    io::refuse(kTool, "snapping meshes with " + pt.type + " patches");
            // faceZones: every one needs its master/slave patches (zoned
            // refinement surfaces, inter-cellZone faceZones; faceType
            // internal only).
            zoneMasterPatch.resize(st.extras.faceZones.size(), -1);
            zoneSlavePatch.resize(st.extras.faceZones.size(), -1);
            zoneFaceType.resize(st.extras.faceZones.size(), "internal");
            for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z)
                if (zoneMasterPatch[z] == -1)
                    io::refuse(kTool, "snapping meshes with faceZones that have no patches (" +
                                          st.extras.faceZones[z].name + ")");
            std::vector<label> unzonedSurfaces, zonedSurfaces;
            for (std::size_t si = 0; si < surfaces.size(); ++si)
                (surfaces[si].faceZone.empty() ? unzonedSurfaces : zonedSurfaces).push_back(static_cast<label>(si));

            if (engineOn) {
                fixedCellLevel = hexPtr->cellLevel();
                fixedPointLevel = hexPtr->pointLevel();
                engineOn = false;
            }

            if (!resume) {
                std::cout << "\nMorphing phase\n--------------\n\n";
                // meshRefinement::createZoneBaffles: every faceZone face becomes
                // a baffle pair (master patch on the side the zone points away
                // from).
                createAllZoneBaffles();
            }
            // The baffle pairs of the faceZones of type internal, checked
            // across (meshRefinement::subsetBaffles).
            auto zoneBaffles = [&]() {
                std::vector<std::pair<label, label> > out;
                for (const auto& pr : duplicateFaces(mesh)) {
                    const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                    if (z0 != -1 && zoneFaceType[static_cast<std::size_t>(z0)] == "internal" &&
                        z0 == st.faceZone[static_cast<std::size_t>(pr.second)]) {
                        // OpenFOAM 13 keeps createZoneBaffles' pairs: the
                        // original (owner side) face first, the added one
                        // second.
                        if (of13 && mesh.owner[static_cast<std::size_t>(pr.second)] <
                                        mesh.owner[static_cast<std::size_t>(pr.first)])
                            out.emplace_back(pr.second, pr.first);
                        else
                            out.push_back(pr);
                    }
                }
                return out;
            };
            // meshRefinement::dupNonManifoldBoundaryPoints: points only on
            // faceZones of type boundary get duplicated per side.
            if (!resume) {
                std::vector<unsigned char> status(static_cast<std::size_t>(mesh.nPoints()), 0);
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    const label z = st.faceZone[static_cast<std::size_t>(f)];
                    if (z < 0) continue;
                    const unsigned char v = zoneFaceType[static_cast<std::size_t>(z)] == "boundary" ? 1 : 2;
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        unsigned char& ps = status[static_cast<std::size_t>(mesh.face(f)[k])];
                        ps = std::max(ps, v);
                    }
                }
                std::vector<char> cand(status.size(), 0);
                label n = 0;
                if (of13) {
                    // OpenFOAM 13: per baffle/boundary surface its counts (both
                    // running totals); every point of a boundary zone's faces
                    // is a candidate.
                    label nFilter = 0;
                    for (const RefSurface& rs : surfaces) {
                        if (rs.faceZoneID < 0 || rs.faceType == "internal") continue;
                        for (label f = 0; f < mesh.nFaces(); ++f) {
                            if (st.faceZone[static_cast<std::size_t>(f)] != rs.faceZoneID) continue;
                            ++nFilter;
                            if (rs.faceType != "boundary") continue;
                            for (label k = 0; k < mesh.faceSize(f); ++k) {
                                char& c = cand[static_cast<std::size_t>(mesh.face(f)[k])];
                                if (!c) {
                                    c = 1;
                                    ++n;
                                }
                            }
                        }
                        std::cout << "Surface : " << rs.name << "\n    faces to become baffle : " << nFilter
                                  << "\n    points to duplicate    : " << n << "\n";
                    }
                } else {
                    for (std::size_t p = 0; p < status.size(); ++p)
                        if (status[p] == 1) {
                            cand[p] = 1;
                            ++n;
                        }
                    std::cout << "Duplicating " << n << " points on faceZones of type boundary\n";
                }
                if (n > 0) dupNonManifoldPoints(&cand);
                if (of13) std::cout << "\n";  // after the duplication's log
            }
            const std::vector<std::pair<label, label> > internalBaffles = zoneBaffles();
            if (doFeatures && !resume) std::cout << "Snapping to features in " << nFeatIter << " iterations ...\n";

            // Coupled (cyclic) points: globalMeshData's transforms are those
            // of the mesh as it is now (fixed until the next topology
            // change); the patches' own transforms follow the points.
            const std::vector<std::pair<label, label> > cycPairs = cyclicPairs(mesh);
            auto fwdTensor = [&](const MeshGeometry& g, std::size_t pi) {
                const CycTransform t = cyclicTransform(g, pi);
                std::array<double, 9> a{};
                std::copy(t.T, t.T + 9, a.begin());
                return a;
            };
            PointCoupling cpl;
            if (!cycPairs.empty()) {
                const MeshGeometry g0 = computeGeometry(mesh);
                cpl = buildPointCoupling(mesh, [&](std::size_t pi) { return fwdTensor(g0, pi); }, kTool);
            } else {
                cpl.partner.assign(static_cast<std::size_t>(mesh.nPoints()), -1);
                cpl.slave.assign(static_cast<std::size_t>(mesh.nPoints()), 0);
            }
            auto isCoupledPatchType = [](const std::string& t) { return t == "cyclic" || t == "cyclicSlip"; };
            const std::vector<char> isCyclicSlip = cyclicSlipFlags();

            // meshedPatches(): the surface patches (not constraint types).
            std::vector<label> adaptPatchIDs;
            for (const std::string& name : meshedPatches)
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                    if (mesh.patches[pi].name == name && !kConstraint.count(mesh.patches[pi].type))
                        adaptPatchIDs.push_back(static_cast<label>(pi));
            std::vector<char> isAdapt(mesh.patches.size(), 0);
            for (label p : adaptPatchIDs) isAdapt[static_cast<std::size_t>(p)] = 1;
            auto adaptFaces = [&]() {
                std::vector<label> fs;
                for (label p : adaptPatchIDs) {
                    const Patch& pt = mesh.patches[static_cast<std::size_t>(p)];
                    for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                }
                return fs;
            };
            SnapPatch pp = makeSnapPatch(mesh, adaptFaces());
            const std::size_t nPP = pp.meshPoints.size();
            auto localPoints = [&]() {
                std::vector<Vec3> lp(nPP);
                for (std::size_t i = 0; i < nPP; ++i) lp[i] = mesh.points[static_cast<std::size_t>(pp.meshPoints[i])];
                return lp;
            };
            // calcSnapDistance: tolerance times the longest patch edge at
            // each patch point.
            auto calcSnapDistance = [&](const SnapPatch& p) {
                std::vector<double> maxLen(p.meshPoints.size(), -1e15);
                for (const label f : p.faces) {
                    const label n = mesh.faceSize(f);
                    for (label k = 0; k < n; ++k) {
                        const label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % n];
                        const double len =
                            magV(mesh.points[static_cast<std::size_t>(b)] - mesh.points[static_cast<std::size_t>(a)]);
                        for (label q : {a, b}) {
                            double& m = maxLen[static_cast<std::size_t>(p.pointMap[static_cast<std::size_t>(q)])];
                            m = std::max(m, len);
                        }
                    }
                }
                cpl.syncPatch(p.pointMap, maxLen, [](double& x, double y) { x = std::max(x, y); }, -1e15);
                for (double& m : maxLen) m *= snapTol;
                return maxLen;
            };
            std::vector<double> snapDist = calcSnapDistance(pp);
            // snappySnapDriver::getZoneSurfacePoints: the patch points on the
            // faces of a zoned surface's faceZone, ascending.
            auto zonePoints = [&](label si) {
                const label z = surfaces[static_cast<std::size_t>(si)].faceZoneID;
                std::vector<char> on(nPP, 0);
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    if (st.faceZone[static_cast<std::size_t>(f)] != z) continue;
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        const label q = pp.pointMap[static_cast<std::size_t>(mesh.face(f)[k])];
                        if (q != -1) on[static_cast<std::size_t>(q)] = 1;
                    }
                }
                std::vector<label> out;
                for (std::size_t i = 0; i < nPP; ++i)
                    if (on[i]) out.push_back(static_cast<label>(i));
                return out;
            };

            // Mesh edges in OpenFOAM's numbering and point -> edges.
            const label nP = mesh.nPoints();
            std::vector<std::pair<label, label> > edges;
            std::vector<std::vector<label> > pointEdges(static_cast<std::size_t>(nP));
            {
                const auto idx = foamEdgeNumbers(mesh);
                edges.resize(idx.size());
                for (const auto& [k, e] : idx)
                    edges[static_cast<std::size_t>(e)] = {static_cast<label>(k >> 32),
                                                          static_cast<label>(k & 0xffffffffu)};
                for (std::size_t e = 0; e < edges.size(); ++e) {
                    if (edges[e].first > edges[e].second) std::swap(edges[e].first, edges[e].second);
                    pointEdges[static_cast<std::size_t>(edges[e].first)].push_back(static_cast<label>(e));
                    pointEdges[static_cast<std::size_t>(edges[e].second)].push_back(static_cast<label>(e));
                }
            }
            // syncTools::getMasterEdges: the coupled edges of the second
            // cyclic halves are not masters.
            std::vector<char> isMasterEdge(edges.size(), 1);
            if (!cpl.empty())
                for (std::size_t e = 0; e < edges.size(); ++e)
                    if (cpl.isSlaveEdge(edges[e].first, edges[e].second)) isMasterEdge[e] = 0;
            std::vector<std::vector<label> > pointCellsL(static_cast<std::size_t>(nP));
            {
                const auto cellsF = quality::cellFaces(mesh);
                for (label c = 0; c < mesh.nCells; ++c) {
                    std::set<label> pts;
                    for (label f : cellsF[static_cast<std::size_t>(c)])
                        for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                    for (label q : pts) pointCellsL[static_cast<std::size_t>(q)].push_back(c);
                }
            }
            // Per non-adapt patch its points (for the slip condition).
            std::vector<SnapPatch> wallPatches(mesh.patches.size());
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                std::vector<label> fs;
                for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                wallPatches[pi] = makeSnapPatch(mesh, fs);
            }

            // pointConstraints (built on the unsnapped mesh): the perimeter
            // points of the patches, combined symmetry-patch normals.
            std::vector<std::pair<label, std::array<double, 9> > > cornerT;
            {
                std::map<label, std::pair<int, Vec3> > pc;  // point -> (first, second)
                std::vector<label> order;
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const SnapPatch& wp = wallPatches[pi];
                    if (wp.faces.empty() || mesh.patches[pi].type == "empty" ||
                        isCoupledPatchType(mesh.patches[pi].type))
                        continue;
                    std::map<std::pair<label, label>, int> cnt;
                    for (label f : wp.faces)
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % mesh.faceSize(f)];
                            if (a > b) std::swap(a, b);
                            ++cnt[{a, b}];
                        }
                    std::vector<char> onEdge(wp.meshPoints.size(), 0);
                    for (const auto& [e, c] : cnt)
                        if (c == 1) {
                            onEdge[static_cast<std::size_t>(wp.pointMap[static_cast<std::size_t>(e.first)])] = 1;
                            onEdge[static_cast<std::size_t>(wp.pointMap[static_cast<std::size_t>(e.second)])] = 1;
                        }
                    const bool symPlane = mesh.patches[pi].type == "symmetryPlane";
                    const bool sym = mesh.patches[pi].type == "symmetry" || symPlane;
                    const std::vector<Vec3> nrm =
                        symPlane ? std::vector<Vec3>(wp.meshPoints.size(), symPlaneN.at(mesh.patches[pi].name))
                                 : (sym ? patchPointNormals(mesh, wp) : std::vector<Vec3>{});
                    for (std::size_t i = 0; i < wp.meshPoints.size(); ++i) {
                        if (!onEdge[i]) continue;
                        const label q = wp.meshPoints[i];
                        auto it = pc.find(q);
                        if (it == pc.end()) {
                            it = pc.emplace(q, std::make_pair(0, Vec3{0, 0, 0})).first;
                            order.push_back(q);
                        }
                        if (!sym) continue;
                        auto& [first, second] = it->second;
                        const Vec3& cd = nrm[i];
                        if (first == 0) {
                            first = 1;
                            second = cd;
                        } else if (first == 1) {
                            const Vec3 pn = crossV(cd, second);
                            const double m = magV(pn);
                            if (m > 1e-3) {
                                first = 2;
                                second = pn / m;
                            }
                        } else if (first == 2) {
                            if (std::abs(dotV(cd, second)) > 1e-3) {
                                first = 3;
                                second = Vec3{0, 0, 0};
                            }
                        }
                    }
                }
                for (label q : order) {
                    const auto& [first, n] = pc[q];
                    if (first == 0) continue;
                    std::array<double, 9> t{};
                    if (first == 1)
                        t = {1 - n.x * n.x, -(n.x * n.y), -(n.x * n.z), -(n.y * n.x), 1 - n.y * n.y,
                             -(n.y * n.z),  -(n.z * n.x), -(n.z * n.y), 1 - n.z * n.z};
                    else if (first == 2)
                        t = {n.x * n.x, n.x * n.y, n.x * n.z, n.y * n.x, n.y * n.y,
                             n.y * n.z, n.z * n.x, n.z * n.y, n.z * n.z};
                    cornerT.emplace_back(q, t);
                }
            }
            auto constrainCorners = [&](std::vector<Vec3>& fld) {
                for (const auto& [q, t] : cornerT) {
                    const Vec3 v = fld[static_cast<std::size_t>(q)];
                    fld[static_cast<std::size_t>(q)] =
                        Vec3{t[0] * v.x + t[1] * v.y + t[2] * v.z, t[3] * v.x + t[4] * v.y + t[5] * v.z,
                             t[6] * v.x + t[7] * v.y + t[8] * v.z};
                }
            };

            // motionSmoother state.
            std::vector<Vec3> disp(static_cast<std::size_t>(nP), Vec3{0, 0, 0});
            std::vector<double> scale(static_cast<std::size_t>(nP), 1.0);
            std::vector<Vec3> oldPoints = mesh.points;
            std::vector<char> isInternal(static_cast<std::size_t>(nP), 1);
            for (label q : pp.meshPoints) isInternal[static_cast<std::size_t>(q)] = 0;

            // Patch evaluation of a displacement-like field: `order` true
            // evaluates every patch in index order (fixedValue patches
            // re-impose their values), false only slips the non-adapt
            // patches.
            // The fixedValue values of the adapt patches (pp points), set by
            // setDisplacement; evaluating the patches re-imposes them.
            std::vector<Vec3> fixedVals(nPP, Vec3{0, 0, 0});
            auto slipPatches = [&](std::vector<Vec3>& fld, bool restoreAdapt, bool onlySymmetry = false) {
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const SnapPatch& wp = wallPatches[pi];
                    if (wp.faces.empty()) continue;
                    if (onlySymmetry && mesh.patches[pi].type != "symmetry" &&
                        mesh.patches[pi].type != "symmetryPlane" && !isCyclicSlip[pi])
                        continue;
                    // emptyPointPatchField: no values, nothing to evaluate;
                    // cyclicPointPatchField: evaluate does nothing.
                    if (mesh.patches[pi].type == "empty" || (mesh.patches[pi].type == "cyclic" && !isCyclicSlip[pi]))
                        continue;
                    if (isAdapt[pi]) {
                        if (restoreAdapt)
                            for (label q : wp.meshPoints)
                                fld[static_cast<std::size_t>(q)] =
                                    fixedVals[static_cast<std::size_t>(pp.pointMap[static_cast<std::size_t>(q)])];
                        continue;
                    }
                    // symmetryPlanePointPatchField: the plane's fixed normal.
                    const bool symPlane = mesh.patches[pi].type == "symmetryPlane";
                    const std::vector<Vec3> nrm =
                        symPlane ? std::vector<Vec3>(wp.meshPoints.size(), symPlaneN.at(mesh.patches[pi].name))
                                 : patchPointNormals(mesh, wp);
                    for (std::size_t i = 0; i < wp.meshPoints.size(); ++i) {
                        Vec3& v = fld[static_cast<std::size_t>(wp.meshPoints[i])];
                        v = slipProject(v, nrm[i]);
                    }
                }
                constrainCorners(fld);
            };
            // motionSmootherAlgo::setDisplacement.
            auto charMaxEq = [](char& x, char y) { x = std::max(x, y); };
            auto setDisplacement = [&](std::vector<Vec3>& patchDisp) {
                // Coupled points coupled to a patch point lose their value
                // (the patch's values take precedence).
                if (!cpl.empty()) {
                    std::vector<char> isPP(static_cast<std::size_t>(nP), 0);
                    for (label q : pp.meshPoints) isPP[static_cast<std::size_t>(q)] = 1;
                    cpl.sync(isPP, charMaxEq);
                    for (const auto& pr : cpl.pairs)
                        for (label q : {pr.master, pr.slave})
                            if (isPP[static_cast<std::size_t>(q)]) disp[static_cast<std::size_t>(q)] = Vec3{0, 0, 0};
                }
                for (std::size_t i = 0; i < nPP; ++i) disp[static_cast<std::size_t>(pp.meshPoints[i])] = patchDisp[i];
                cpl.syncVec(disp, maxMagEq);
                slipPatches(disp, false);
                for (std::size_t i = 0; i < nPP; ++i) patchDisp[i] = disp[static_cast<std::size_t>(pp.meshPoints[i])];
                fixedVals = patchDisp;
            };
            auto correct = [&]() {
                oldPoints = mesh.points;
                std::fill(scale.begin(), scale.end(), 1.0);
            };
            auto avgScalar = [&](const std::vector<double>& fld, const std::vector<double>& w) {
                std::vector<double> res(static_cast<std::size_t>(nP), 0.0), sumW(static_cast<std::size_t>(nP), 0.0);
                for (std::size_t e = 0; e < edges.size(); ++e) {
                    if (!isMasterEdge[e]) continue;
                    const auto [a, b] = edges[e];
                    res[static_cast<std::size_t>(a)] += w[e] * fld[static_cast<std::size_t>(b)];
                    sumW[static_cast<std::size_t>(a)] += w[e];
                    res[static_cast<std::size_t>(b)] += w[e] * fld[static_cast<std::size_t>(a)];
                    sumW[static_cast<std::size_t>(b)] += w[e];
                }
                cpl.sync(res, plusEq);
                cpl.sync(sumW, plusEq);
                for (std::size_t q = 0; q < res.size(); ++q)
                    res[q] = std::abs(sumW[q]) < fk::vSmall() ? fld[q] : res[q] / sumW[q];
                return res;
            };
            auto avgVector = [&](const std::vector<Vec3>& fld, const std::vector<double>& w) {
                std::vector<Vec3> res(static_cast<std::size_t>(nP), Vec3{0, 0, 0});
                std::vector<double> sumW(static_cast<std::size_t>(nP), 0.0);
                for (std::size_t e = 0; e < edges.size(); ++e) {
                    if (!isMasterEdge[e]) continue;
                    const auto [a, b] = edges[e];
                    res[static_cast<std::size_t>(a)] += w[e] * fld[static_cast<std::size_t>(b)];
                    sumW[static_cast<std::size_t>(a)] += w[e];
                    res[static_cast<std::size_t>(b)] += w[e] * fld[static_cast<std::size_t>(a)];
                    sumW[static_cast<std::size_t>(b)] += w[e];
                }
                cpl.syncVec(res, plusEq);
                cpl.sync(sumW, plusEq);
                for (std::size_t q = 0; q < res.size(); ++q)
                    res[q] = std::abs(sumW[q]) < fk::vSmall() ? fld[q] : res[q] / sumW[q];
                slipPatches(res, false, true);
                return res;
            };
            TwoDCorrector twoD;
            auto modifyMotionPoints = [&](std::vector<Vec3>& newPts) { twoD.modify(mesh, edges, newPts); };
            // motionSmootherAlgo::scaleMesh.
            auto scaleMesh = [&](std::vector<label>& checkFaces, label nAllowable) {
                cpl.syncVec(disp, maxMagEq);
                std::cout << "Moving mesh using displacement scaling : min:"
                          << out.num(*std::min_element(scale.begin(), scale.end()))
                          << "  max:" << out.num(*std::max_element(scale.begin(), scale.end())) << "\n";
                // curPoints: oldPoints + slip-corrected scale*disp.
                std::vector<Vec3> total(static_cast<std::size_t>(nP));
                for (std::size_t q = 0; q < total.size(); ++q) total[q] = scale[q] * disp[q];
                slipPatches(total, false);
                cpl.syncVec(total, maxMagEq);
                {
                    std::vector<Vec3> newPts(total.size());
                    for (std::size_t q = 0; q < total.size(); ++q) newPts[q] = oldPoints[q] + total[q];
                    modifyMotionPoints(newPts);
                    mesh.points = std::move(newPts);
                }
                const MeshGeometry g = computeGeometry(mesh);
                const auto cellsF = quality::cellFaces(mesh);
                std::vector<char> wrong;
                std::string log;
                const quality::CoupledFaces cf = coupledFaces(g);
                const label nWrong = quality::checkMesh(mesh, g, cellsF, qc, checkFaces, internalBaffles, wrong, log,
                                                        nullptr, true, &cf);
                std::cout << log;
                if (nWrong <= nAllowable) return true;
                syncFaceFlags(wrong);
                if (std::abs(errorReduction) < fk::small()) {
                    std::vector<char> grown = wrong;
                    for (label f = 0; f < mesh.nFaces(); ++f) {
                        if (!wrong[static_cast<std::size_t>(f)]) continue;
                        for (label h : cellsF[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                            grown[static_cast<std::size_t>(h)] = 1;
                        if (f < mesh.nInternalFaces())
                            for (label h :
                                 cellsF[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])])
                                grown[static_cast<std::size_t>(h)] = 1;
                    }
                    wrong = std::move(grown);
                    syncFaceFlags(wrong);
                }
                std::vector<char> used(static_cast<std::size_t>(nP), 0);
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (wrong[static_cast<std::size_t>(f)])
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            used[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                cpl.sync(used, charMaxEq);
                // getAffectedFacesAndPoints.
                std::vector<char> affected(static_cast<std::size_t>(nP), 0);
                std::vector<char> nbrFaces = wrong;
                for (label it = 0; it < nSmoothScale; ++it) {
                    std::vector<char> pts(static_cast<std::size_t>(nP), 0);
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (nbrFaces[static_cast<std::size_t>(f)])
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                pts[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                    for (label q = 0; q < nP; ++q)
                        if (pts[static_cast<std::size_t>(q)])
                            for (label c : pointCellsL[static_cast<std::size_t>(q)])
                                for (label h : cellsF[static_cast<std::size_t>(c)])
                                    nbrFaces[static_cast<std::size_t>(h)] = 1;
                    syncFaceFlags(nbrFaces);
                    if (it == nSmoothScale - 2)
                        for (label f = 0; f < mesh.nFaces(); ++f)
                            if (nbrFaces[static_cast<std::size_t>(f)])
                                for (label k = 0; k < mesh.faceSize(f); ++k)
                                    affected[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                }
                // v1912 checks only the affected faces in the next iteration;
                // OpenFOAM 13 keeps checking every face.
                if (!of13) {
                    checkFaces.clear();
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (nbrFaces[static_cast<std::size_t>(f)]) checkFaces.push_back(f);
                }
                for (label q : pp.meshPoints)
                    if (used[static_cast<std::size_t>(q)]) scale[static_cast<std::size_t>(q)] *= errorReduction;
                for (label q = 0; q < nP; ++q)
                    if (used[static_cast<std::size_t>(q)] && isInternal[static_cast<std::size_t>(q)])
                        scale[static_cast<std::size_t>(q)] *= errorReduction;
                std::vector<double> eW(edges.size());
                for (std::size_t e = 0; e < edges.size(); ++e)
                    eW[e] = 1.0 / (magV(oldPoints[static_cast<std::size_t>(edges[e].second)] -
                                        oldPoints[static_cast<std::size_t>(edges[e].first)]) +
                                   fk::small());
                for (label it = 0; it < nSmoothScale; ++it) {
                    {
                        const std::vector<double> oldScale = scale;
                        const std::vector<double> a = avgScalar(oldScale, eW);
                        for (label q : pp.meshPoints)
                            if (affected[static_cast<std::size_t>(q)])
                                scale[static_cast<std::size_t>(q)] = std::min(
                                    oldScale[static_cast<std::size_t>(q)],
                                    0.5 * oldScale[static_cast<std::size_t>(q)] + 0.5 * a[static_cast<std::size_t>(q)]);
                    }
                    {
                        const std::vector<double> oldScale = scale;
                        const std::vector<double> a = avgScalar(oldScale, eW);
                        for (label q = 0; q < nP; ++q)
                            if (affected[static_cast<std::size_t>(q)] && isInternal[static_cast<std::size_t>(q)])
                                scale[static_cast<std::size_t>(q)] = std::min(
                                    oldScale[static_cast<std::size_t>(q)],
                                    0.5 * oldScale[static_cast<std::size_t>(q)] + 0.5 * a[static_cast<std::size_t>(q)]);
                    }
                }
                cpl.sync(scale, [](double& x, double y) { x = std::max(x, y); });
                return false;
            };
            // Iterated scaleMesh with errorReduction 0 in the second half.
            auto scaleLoop = [&](std::vector<label> checkFaces, label nInit, const char* head) {
                const double savedReduction = errorReduction;
                bool ok = false;
                for (label it = 0; it < 2 * nSnap; ++it) {
                    std::cout << "\n" << head << it << "\n";
                    if (it == nSnap) {
                        std::cout << "Displacement scaling for error reduction set to 0.\n";
                        errorReduction = 0;
                    }
                    if (scaleMesh(checkFaces, nInit)) {
                        std::cout << "Successfully moved mesh\n";
                        ok = true;
                        break;
                    }
                }
                errorReduction = savedReduction;
                return ok;
            };
            std::vector<label> allFaces(static_cast<std::size_t>(mesh.nFaces()));
            std::iota(allFaces.begin(), allFaces.end(), 0);

            label nInitErrors = bufferInitErrors;
            if (!resume) {
                std::cout << "Constructing mesh displacer ...\n";
                std::cout << "Using mesh parameters " << foamDictionaryBlock(motionDict, out.precision) << "\n\n";
                std::cout << "Checking initial mesh ...\n";
                {
                    const MeshGeometry g = computeGeometry(mesh);
                    std::vector<char> wrong;
                    std::string log;
                    const quality::CoupledFaces cf = coupledFaces(g);
                    nInitErrors = quality::checkMesh(mesh, g, quality::cellFaces(mesh), qc, allFaces, {}, wrong, log,
                                                     nullptr, true, &cf);
                    std::cout << log;
                }
                std::cout << "Detected " << nInitErrors
                          << " illegal faces (concave, zero area or negative cell pyramid volume)\n";
                std::cout << "Checked initial mesh in = " << timer.increment() << " s\n\n\n";

                // preSmoothPatch.
                std::cout << "Smoothing patch points ...\n";
            }  // !resume
            for (label smoothIter = 0; smoothIter < (resume ? 0 : nSmoothPatch); ++smoothIter) {
                std::cout << "Smoothing iteration " << smoothIter << "\n";
                // smoothPatchDisplacement.
                const std::vector<Vec3> lp = localPoints();
                std::vector<char> nonManifold(nPP, 0);
                label nNonManifold = 0;
                {
                    std::map<std::array<double, 3>, std::vector<label> > same;
                    for (std::size_t i = 0; i < nPP; ++i)
                        same[{lp[i].x, lp[i].y, lp[i].z}].push_back(static_cast<label>(i));
                    for (const auto& [k, v] : same)
                        if (v.size() > 1)
                            for (label i : v) {
                                nonManifold[static_cast<std::size_t>(i)] = 1;
                                ++nNonManifold;
                            }
                }
                std::cout << "Found " << nNonManifold << " non-manifold point(s).\n";
                std::vector<Vec3> avgBoundary(nPP, Vec3{0, 0, 0});
                std::vector<label> nBoundary(nPP, 0);
                // Only the first face of a faceZone baffle pair counts.
                std::vector<char> isSlaveFace(static_cast<std::size_t>(mesh.nFaces()), 0);
                for (const auto& pr : internalBaffles) isSlaveFace[static_cast<std::size_t>(pr.second)] = 1;
                for (std::size_t i = 0; i < nPP; ++i)
                    for (label lf : pp.pointFaces[i]) {
                        const label f = pp.faces[static_cast<std::size_t>(lf)];
                        if (isSlaveFace[static_cast<std::size_t>(f)]) continue;
                        // OpenFOAM 13 sums positions relative to the point.
                        avgBoundary[i] += of13 ? ofFaceCentre(mesh.points, mesh.face(f), mesh.faceSize(f)) - lp[i]
                                               : ofFaceCentre(mesh.points, mesh.face(f), mesh.faceSize(f));
                        ++nBoundary[i];
                    }
                cpl.syncPatchVec(pp.pointMap, avgBoundary, plusEq, Vec3{0, 0, 0});
                cpl.syncPatch(pp.pointMap, nBoundary, plusEq, label(0));
                for (std::size_t i = 0; i < nPP; ++i)
                    avgBoundary[i] = of13 ? avgBoundary[i] / static_cast<double>(nBoundary[i]) + lp[i]
                                          : avgBoundary[i] / static_cast<double>(nBoundary[i]);
                const MeshGeometry g = computeGeometry(mesh);
                std::vector<Vec3> globalSum(static_cast<std::size_t>(nP), Vec3{0, 0, 0});
                std::vector<label> globalNum(static_cast<std::size_t>(nP), 0);
                for (label f = 0; f < mesh.nInternalFaces(); ++f)
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        globalSum[static_cast<std::size_t>(mesh.face(f)[k])] +=
                            of13 ? g.faceCentres[static_cast<std::size_t>(f)] -
                                       mesh.points[static_cast<std::size_t>(mesh.face(f)[k])]
                                 : g.faceCentres[static_cast<std::size_t>(f)];
                        ++globalNum[static_cast<std::size_t>(mesh.face(f)[k])];
                    }
                // Coupled faces count as internal ones (once, from the owner
                // half).
                for (const auto& [ca, cb] : cycPairs) {
                    const Patch& cp = mesh.patches[static_cast<std::size_t>(ca)];
                    for (label f = cp.start; f < cp.start + cp.size; ++f)
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            globalSum[static_cast<std::size_t>(mesh.face(f)[k])] +=
                                g.faceCentres[static_cast<std::size_t>(f)];
                            ++globalNum[static_cast<std::size_t>(mesh.face(f)[k])];
                        }
                }
                cpl.syncVec(globalSum, plusEq);
                cpl.sync(globalNum, plusEq);
                std::vector<label> anyCell(static_cast<std::size_t>(nP), -1);
                for (label f = 0; f < mesh.nFaces(); ++f)
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        anyCell[static_cast<std::size_t>(mesh.face(f)[k])] = mesh.owner[static_cast<std::size_t>(f)];
                std::vector<Vec3> patchDisp(nPP);
                for (std::size_t i = 0; i < nPP; ++i) {
                    const label mp = pp.meshPoints[i];
                    const label nInt = globalNum[static_cast<std::size_t>(mp)];
                    const Vec3 avgInternal = nInt == 0 ? globalSum[static_cast<std::size_t>(mp)]
                                             : of13
                                                 ? globalSum[static_cast<std::size_t>(mp)] / static_cast<double>(nInt) +
                                                       mesh.points[static_cast<std::size_t>(mp)]
                                                 : globalSum[static_cast<std::size_t>(mp)] / static_cast<double>(nInt);
                    const Vec3& cur = lp[i];
                    Vec3 newPos;
                    if (!nonManifold[i]) {
                        const double internalBlend = 0.1, blend = 0.1;
                        const Vec3 avgPos = ((internalBlend * nInt) * avgInternal +
                                             ((1 - internalBlend) * nBoundary[i]) * avgBoundary[i]) /
                                            (internalBlend * nInt + (1 - internalBlend) * nBoundary[i]);
                        newPos = (1 - blend) * avgPos + blend * cur;
                    } else if (nInt == 0) {
                        const Vec3& cc = g.cellCentres[static_cast<std::size_t>(anyCell[static_cast<std::size_t>(mp)])];
                        const double cellCBlend = 0.8, blend = 0.1;
                        const Vec3 avgPos = (1 - cellCBlend) * avgBoundary[i] + cellCBlend * cc;
                        newPos = (1 - blend) * avgPos + blend * cur;
                    } else {
                        const double internalBlend = 0.9, blend = 0.1;
                        const Vec3 avgPos = internalBlend * avgInternal + (1 - internalBlend) * avgBoundary[i];
                        newPos = (1 - blend) * avgPos + blend * cur;
                    }
                    patchDisp[i] = newPos - cur;
                }
                setDisplacement(patchDisp);
                correct();
                scaleLoop(allFaces, nInitErrors, "Scaling iteration ");
                std::cout << "\n";
            }
            correct();
            if (!resume) std::cout << "Patch points smoothed in = " << timer.increment() << " s\n\n\n";
            if (bufferMesh && !resume) {
                // v2412 snappySnapDriver::doSnap, castellatedBufferLayer: one
                // layer of cells added inside the mesh on the buffer patches
                // (addPatchCellLayer without extrusion), the points duplicated
                // for the faceZones merged back, then the layer inflated by
                // laplacian point smoothing (displacementPointSmoothing), all
                // before the snapping iterations.
                if (bufferMesh2) io::refuse(kTool, "type castellatedBufferLayer2");
                std::cout << "Adding buffer layers ...\n";
                for (const Patch& pt : mesh.patches)
                    if (pt.size > 0 && pt.type != "wall" && pt.type != "patch")
                        io::refuse(kTool, "buffer layers on meshes with " + pt.type + " patches");
                if (!st.faceZoneExtra.empty()) io::refuse(kTool, "buffer layers with faces in several faceZones");
                std::vector<label> bufPatchIDs;
                for (const RefSurface& rs : surfaces)
                    for (const RefRegion& rr : rs.regions)
                        if (rr.addBufferLayers) {
                            bufPatchIDs.push_back(rr.patch);
                            if (rr.slavePatch >= 0 && rr.slavePatch != rr.patch) bufPatchIDs.push_back(rr.slavePatch);
                        }
                auto appendUniq = [&](label p) {
                    if (p >= 0 && std::find(bufPatchIDs.begin(), bufPatchIDs.end(), p) == bufPatchIDs.end())
                        bufPatchIDs.push_back(p);
                };
                for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z)
                    if (zoneMasterPatch[z] != -1) {
                        appendUniq(zoneMasterPatch[z]);
                        appendUniq(zoneSlavePatch[z]);
                    }
                std::vector<char> isBufPatch(mesh.patches.size(), 0);
                for (label p : bufPatchIDs) isBufPatch[static_cast<std::size_t>(p)] = 1;
                auto bufPatchFaces = [&]() {
                    std::vector<label> fs;
                    for (label p : bufPatchIDs) {
                        const Patch& pt = mesh.patches[static_cast<std::size_t>(p)];
                        for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                    }
                    return fs;
                };
                // Patch evaluation of a point displacement (point patch fields
                // in patch order): fixedValue patches set their values (from
                // `fixed`, or zero), the others (slip) project out the
                // normal component; no corner constraints (no constraint
                // patches).
                auto evalPatches = [&](std::vector<Vec3>& fld, const std::vector<char>& isFixed,
                                       const std::vector<Vec3>* fixed) {
                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                        const Patch& pt = mesh.patches[pi];
                        if (pt.size == 0) continue;
                        std::vector<label> fs;
                        for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                        const SnapPatch wp = makeSnapPatch(mesh, fs);
                        if (isFixed[pi]) {
                            for (label q : wp.meshPoints)
                                fld[static_cast<std::size_t>(q)] =
                                    fixed ? (*fixed)[static_cast<std::size_t>(q)] : Vec3{0, 0, 0};
                            continue;
                        }
                        const std::vector<Vec3> nrm = patchPointNormals(mesh, wp);
                        for (std::size_t i = 0; i < wp.meshPoints.size(); ++i) {
                            Vec3& v = fld[static_cast<std::size_t>(wp.meshPoints[i])];
                            v = slipProject(v, nrm[i]);
                        }
                    }
                };
                std::vector<std::pair<label, label> > bufBaffles = internalBaffles;

                // snappyLayerDriver::dupFaceZonePoints
                std::vector<label> pointToMaster;
                {
                    std::vector<label> numLayersB(mesh.patches.size(), 0);
                    for (label p : bufPatchIDs) numLayersB[static_cast<std::size_t>(p)] = 1;
                    const MeshEdges me0 = meshEdgesOf(mesh);
                    const LayerPatch pp0 = makeLayerPatch(mesh, bufPatchFaces(), me0);
                    std::vector<label> nl(pp0.nPoints(), 0);
                    setNumLayers(mesh, numLayersB, bufPatchIDs, pp0, nl);
                    std::vector<char> cand(static_cast<std::size_t>(mesh.nPoints()), 0);
                    for (label q : pp0.meshPoints) cand[static_cast<std::size_t>(q)] = 1;
                    std::vector<char> nonDupZone(st.extras.faceZones.size(), 0);
                    for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z)
                        if (zoneMasterPatch[z] != -1)
                            nonDupZone[z] = !isBufPatch[static_cast<std::size_t>(zoneMasterPatch[z])] &&
                                            !isBufPatch[static_cast<std::size_t>(zoneSlavePatch[z])];
                    std::vector<std::pair<label, label> > nonDup;
                    for (const auto& pr : duplicateFaces(mesh)) {
                        const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                        if (z0 != -1 && nonDupZone[static_cast<std::size_t>(z0)] &&
                            z0 == st.faceZone[static_cast<std::size_t>(pr.second)])
                            nonDup.push_back(pr);
                    }
                    std::vector<label> rfm;
                    dupNonManifoldPoints(&cand, &pointToMaster, &rfm, &nonDup);
                    if (!rfm.empty())
                        for (auto& [a, b] : bufBaffles) {
                            a = rfm[static_cast<std::size_t>(a)];
                            b = rfm[static_cast<std::size_t>(b)];
                        }
                }

                // The layer: patch, thickness (wantedThickness 0.1 of the
                // cell size times the point normals, constrained by the snap
                // displacement conditions) and its table.
                const MeshEdges bme = meshEdgesOf(mesh);
                LayerPatch bp = makeLayerPatch(mesh, bufPatchFaces(), bme);
                bp.movePoints(mesh);
                const std::size_t nB = bp.nPoints();
                std::vector<Vec3> thickness(nB, Vec3{0, 0, 0});
                {
                    const auto& cl = curCellLevel();
                    std::vector<label> maxPointLevel(nB, std::numeric_limits<int32_t>::min());
                    for (std::size_t f = 0; f < bp.size(); ++f) {
                        const label ownLevel =
                            cl[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(bp.faces[f])])];
                        for (label v : bp.localFaces[f])
                            maxPointLevel[static_cast<std::size_t>(v)] =
                                std::max(maxPointLevel[static_cast<std::size_t>(v)], ownLevel);
                    }
                    // PatchTools::pointNormals
                    std::vector<Vec3> nrm(nB, Vec3{0, 0, 0});
                    for (std::size_t f = 0; f < bp.size(); ++f)
                        for (label v : bp.localFaces[f]) nrm[static_cast<std::size_t>(v)] += bp.faceNormals[f];
                    const double edge0Len = double(hexPtr->level0Edge());
                    for (std::size_t i = 0; i < nB; ++i) {
                        const double m = magV(nrm[i]) + 1e-300;
                        const Vec3 n{nrm[i].x / m, nrm[i].y / m, nrm[i].z / m};
                        const double t = 0.1 * (edge0Len / double(1 << maxPointLevel[i]));
                        thickness[i] = Vec3{t * n.x, t * n.y, t * n.z};
                    }
                    std::vector<Vec3> fld(static_cast<std::size_t>(mesh.nPoints()), Vec3{0, 0, 0});
                    for (std::size_t i = 0; i < nB; ++i) fld[static_cast<std::size_t>(bp.meshPoints[i])] = thickness[i];
                    const std::vector<Vec3> fixedV = fld;
                    evalPatches(fld, isAdapt, &fixedV);
                    for (std::size_t i = 0; i < nB; ++i) thickness[i] = fld[static_cast<std::size_t>(bp.meshPoints[i])];
                    std::size_t maxLen = 0;
                    for (label p : bufPatchIDs)
                        maxLen = std::max(maxLen, mesh.patches[static_cast<std::size_t>(p)].name.size());
                    auto padL = [](const std::string& s, std::size_t w) {
                        return s.size() >= w ? s : s + std::string(w - s.size(), ' ');
                    };
                    double sumMag = 0;
                    for (std::size_t i = 0; i < nB; ++i) sumMag += magV(thickness[i]);
                    std::ostringstream avg;
                    avg.precision(3);
                    avg << (nB > 0 ? sumMag / double(nB) : 0.0);
                    std::cout << "\n"
                              << padL("patch", maxLen) << " faces    layers thickness[m]\n"
                              << padL("-----", maxLen) << " -----    ------ ------------\n";
                    for (label p : bufPatchIDs) {
                        const Patch& pt = mesh.patches[static_cast<std::size_t>(p)];
                        std::cout << padL(pt.name, maxLen) << " " << padL(std::to_string(pt.size), 8) << " "
                                  << padL("1", 6) << " " << padL(avg.str(), 8) << "\n";
                    }
                    std::cout << "\n";
                }

                // snappySnapDriver::addBufferLayers
                std::vector<label> nPointLayers(nB, 1), nFaceLayers(bp.size(), 1);
                for (std::size_t e = 0; e < bp.edges.size(); ++e) {
                    if (bp.edgeFaces[e].size() > 2) {
                        nPointLayers[static_cast<std::size_t>(bp.edges[e][0])] = 0;
                        nPointLayers[static_cast<std::size_t>(bp.edges[e][1])] = 0;
                    } else if (bp.edgeFaces[e].empty()) {
                        fatal("addBufferLayers: a patch edge without faces");
                    }
                }
                for (std::size_t f = 0; f < bp.size(); ++f) {
                    bool any = false;
                    for (label v : bp.localFaces[f]) any = any || nPointLayers[static_cast<std::size_t>(v)] == 1;
                    if (!any) nFaceLayers[f] = 0;
                }
                // determineSidePatches (addPatchCellLayer::calcExtrudeInfo).
                std::vector<label> edgePatchID(bp.edges.size(), -1), inflateFaceID(bp.edges.size(), -1);
                std::vector<label> edgeZoneID(bp.edges.size(), -1);
                std::vector<char> edgeFlip(bp.edges.size(), 0);
                {
                    std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                        for (label i = 0; i < mesh.patches[pi].size; ++i)
                            facePatch[static_cast<std::size_t>(mesh.patches[pi].start + i)] = static_cast<label>(pi);
                    std::vector<std::vector<label> > pointFacesM(static_cast<std::size_t>(mesh.nPoints()));
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            pointFacesM[static_cast<std::size_t>(mesh.face(f)[k])].push_back(f);
                    for (std::size_t e = 0; e < bp.edges.size(); ++e) {
                        const label a = bp.meshPoints[static_cast<std::size_t>(bp.edges[e][0])];
                        const label b = bp.meshPoints[static_cast<std::size_t>(bp.edges[e][1])];
                        std::vector<label> meshFaces;
                        for (label f : pointFacesM[static_cast<std::size_t>(a)]) {
                            const label n = mesh.faceSize(f);
                            for (label k = 0; k < n; ++k) {
                                const label p = mesh.face(f)[k], q = mesh.face(f)[(k + 1) % n];
                                if ((p == a && q == b) || (p == b && q == a)) {
                                    meshFaces.push_back(f);
                                    break;
                                }
                            }
                        }
                        std::set<label> ppFaces;
                        for (label f : bp.edgeFaces[e]) ppFaces.insert(bp.faces[static_cast<std::size_t>(f)]);
                        const bool twoFaces = bp.edgeFaces[e].size() == 2;
                        for (label f : meshFaces) {
                            if (ppFaces.count(f)) continue;
                            const bool internal = f < mesh.nInternalFaces();
                            if (internal && !twoFaces) continue;
                            const label patchI = facePatch[static_cast<std::size_t>(f)];
                            const label zoneI = st.faceZone[static_cast<std::size_t>(f)];
                            if (patchI != -1 || zoneI != -1) {
                                inflateFaceID[e] = f;
                                if (!twoFaces) edgePatchID[e] = patchI;
                                edgeZoneID[e] = zoneI;
                                if (zoneI != -1) {
                                    bool flip = st.faceFlip[static_cast<std::size_t>(f)] != 0;
                                    const label n = mesh.faceSize(f);
                                    const label* v = mesh.face(f);
                                    for (label k = 0; k < n; ++k) {
                                        const label pv = v[k], qv = v[(k + 1) % n];
                                        if (pv == a && qv == b) break;
                                        if (pv == b && qv == a) {
                                            flip = !flip;
                                            break;
                                        }
                                    }
                                    edgeFlip[e] = flip;
                                }
                                break;
                            }
                        }
                    }
                    for (std::size_t e = 0; e < bp.edges.size(); ++e)
                        if (bp.edgeFaces[e].size() == 1 && edgePatchID[e] == -1)
                            io::refuse(kTool, "a buffer layer patch edge without a side patch");
                }
                std::cout << "\nAdding in total 0 inter-processor patches to handle extrusion of non-manifold "
                             "processor boundaries.\n";
                // addPatchCellLayer::setRefinement (addToMesh, no extrusion):
                // the new points inside the mesh, the added cell between the
                // patch face (kept, now owned by the added cell) and the
                // layer face on the new points (owned by the old cell).
                {
                    PolyMesh ext = mesh;
                    std::vector<TopoFace> faces = topoFaces(mesh);
                    std::vector<label> tZone = st.faceZone;
                    std::vector<char> tFlip = st.faceFlip;
                    std::vector<label> pointMaster(static_cast<std::size_t>(mesh.nPoints()));
                    std::iota(pointMaster.begin(), pointMaster.end(), 0);
                    std::vector<label> cellMaster(static_cast<std::size_t>(mesh.nCells));
                    std::iota(cellMaster.begin(), cellMaster.end(), 0);
                    std::vector<label> addedPt(nB, -1);
                    for (std::size_t i = 0; i < nB; ++i) {
                        if (nPointLayers[i] <= 0) continue;
                        const label mp = bp.meshPoints[i];
                        const Vec3 d{-thickness[i].x, -thickness[i].y, -thickness[i].z};
                        addedPt[i] = static_cast<label>(ext.points.size());
                        ext.points.push_back(mesh.points[static_cast<std::size_t>(mp)] + d);
                        pointMaster.push_back(mp);
                    }
                    std::vector<label> addedCell(bp.size(), -1);
                    for (std::size_t f = 0; f < bp.size(); ++f) {
                        if (nFaceLayers[f] <= 0) continue;
                        addedCell[f] = ext.nCells++;
                        cellMaster.push_back(mesh.owner[static_cast<std::size_t>(bp.faces[f])]);
                    }
                    std::vector<label> layerFaceT(bp.size(), -1);
                    for (std::size_t f = 0; f < bp.size(); ++f) {
                        if (addedCell[f] < 0) continue;
                        const label mf = bp.faces[f];
                        layerFaceT[f] = static_cast<label>(faces.size());
                        TopoFace t;
                        for (label v : bp.localFaces[f]) {
                            const label a = addedPt[static_cast<std::size_t>(v)];
                            t.v.push_back(a >= 0 ? a : bp.meshPoints[static_cast<std::size_t>(v)]);
                        }
                        t.own = mesh.owner[static_cast<std::size_t>(mf)];
                        t.nei = addedCell[f];
                        t.patch = -1;
                        t.master = mf;
                        faces.push_back(std::move(t));
                        tZone.push_back(-1);
                        tFlip.push_back(0);
                    }
                    for (std::size_t f = 0; f < bp.size(); ++f)
                        if (addedCell[f] >= 0) faces[static_cast<std::size_t>(bp.faces[f])].own = addedCell[f];
                    // Side faces (one layer): per string of patch edges with
                    // the same neighbour face, the original points forward
                    // and the added ones back, reversed (no extrusion).
                    auto extruded = [&](std::size_t e) {
                        return addedPt[static_cast<std::size_t>(bp.edges[e][0])] >= 0 ||
                               addedPt[static_cast<std::size_t>(bp.edges[e][1])] >= 0;
                    };
                    auto globalNbr = [&](std::size_t e, label gf) -> label {
                        const auto& ef = bp.edgeFaces[e];
                        if (ef.size() != 2) return -1;
                        const label g0 = bp.faces[static_cast<std::size_t>(ef[0])],
                                    g1 = bp.faces[static_cast<std::size_t>(ef[1])];
                        return g0 != gf ? g0 : g1;
                    };
                    auto nbrFaceOf = [&](std::size_t e, label f) -> label {
                        const auto& ef = bp.edgeFaces[e];
                        if (ef.size() == 2) return ef[0] != f ? ef[0] : ef[1];
                        return -1;
                    };
                    std::vector<char> doneEdge(bp.edges.size(), 0);
                    for (std::size_t pf = 0; pf < bp.size(); ++pf) {
                        const auto& fEdges = bp.faceEdges[pf];
                        const label nfe = static_cast<label>(fEdges.size());
                        const label gFace = bp.faces[pf];
                        for (label fpi = 0; fpi < nfe; ++fpi) {
                            label startFp = -1;
                            for (label k = 0; k < nfe; ++k) {
                                const std::size_t e = static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)]);
                                if (!doneEdge[e] && extruded(e)) {
                                    startFp = k;
                                    break;
                                }
                            }
                            if (startFp == -1) continue;
                            const label nbrG =
                                globalNbr(static_cast<std::size_t>(fEdges[static_cast<std::size_t>(startFp)]), gFace);
                            auto sameNbr = [&](label k) {
                                const std::size_t e = static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)]);
                                return !doneEdge[e] && extruded(e) && globalNbr(e, gFace) == nbrG;
                            };
                            label endFp;
                            if (nbrG == -1) {
                                endFp = startFp;
                            } else {
                                const label initFp = startFp;
                                while (true) {
                                    const label prevFp = (startFp - 1 + nfe) % nfe;
                                    if (prevFp == initFp) fatal("addPatchCellLayer: problem walking the edge string");
                                    if (!sameNbr(prevFp)) break;
                                    startFp = prevFp;
                                }
                                endFp = startFp;
                                while (true) {
                                    const label nextFp = (endFp + 1) % nfe;
                                    if (!sameNbr(nextFp)) break;
                                    endFp = nextFp;
                                }
                            }
                            const auto& f = bp.localFaces[pf];
                            const label fs = static_cast<label>(f.size());
                            const label nStr = endFp >= startFp ? endFp - startFp + 2 : endFp + fs - startFp + 2;
                            std::vector<label> sv(static_cast<std::size_t>(nStr));
                            label k = startFp;
                            for (label i = 0; i < nStr - 1; ++i) {
                                sv[static_cast<std::size_t>(i)] = f[static_cast<std::size_t>(k)];
                                doneEdge[static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)])] = 1;
                                k = (k + 1) % fs;
                            }
                            sv.back() = f[static_cast<std::size_t>(k)];
                            const label startEdge = fEdges[static_cast<std::size_t>(startFp)];
                            std::vector<label> nf;
                            auto addVertex = [&](label p) {
                                if (nf.empty() || (nf.back() != p && nf.front() != p)) nf.push_back(p);
                            };
                            for (label v : sv) addVertex(bp.meshPoints[static_cast<std::size_t>(v)]);
                            for (auto it = sv.rbegin(); it != sv.rend(); ++it) {
                                const label a = addedPt[static_cast<std::size_t>(*it)];
                                addVertex(a >= 0 ? a : bp.meshPoints[static_cast<std::size_t>(*it)]);
                            }
                            if (nf.size() < 3) continue;
                            {
                                std::set<label> u(nf.begin(), nf.end());
                                if (u.size() != nf.size())
                                    fatal("addPatchCellLayer: side face with duplicate vertices");
                            }
                            TopoFace t;
                            t.v = reverseFace(nf);
                            const label nbrF = nbrFaceOf(static_cast<std::size_t>(startEdge), static_cast<label>(pf));
                            t.own = addedCell[pf];
                            if (nbrF == -1) {
                                t.nei = -1;
                                t.patch = edgePatchID[static_cast<std::size_t>(startEdge)];
                                t.master = inflateFaceID[static_cast<std::size_t>(startEdge)];
                            } else {
                                t.nei = addedCell[static_cast<std::size_t>(nbrF)];
                                t.patch = -1;
                                t.master = -1;
                                if (t.own > t.nei) fatal("addPatchCellLayer: side face owner above neighbour");
                            }
                            faces.push_back(std::move(t));
                            const label ez = edgeZoneID[static_cast<std::size_t>(startEdge)];
                            tZone.push_back(ez);
                            tFlip.push_back(ez != -1 && !edgeFlip[static_cast<std::size_t>(startEdge)] ? 1 : 0);
                        }
                    }
                    // findDuplicatedPoints: from the cells owning the patch
                    // faces, through the faces (not the patch faces) using an
                    // extruded point, every face using it moves to the new
                    // point.
                    {
                        const label nF0 = mesh.nFaces(), nIF0 = mesh.nInternalFaces();
                        std::vector<char> isDup(nB, 0);
                        for (std::size_t i = 0; i < nB; ++i) isDup[i] = nPointLayers[i] > 0;
                        for (std::size_t f = 0; f < bp.size(); ++f)
                            if (nFaceLayers[f] == 0)
                                for (label v : bp.localFaces[f]) isDup[static_cast<std::size_t>(v)] = 0;
                        std::vector<char> blocked(static_cast<std::size_t>(nF0), 0);
                        for (label f : bp.faces) blocked[static_cast<std::size_t>(f)] = 1;
                        std::vector<std::vector<char> > mark(static_cast<std::size_t>(nF0));
                        std::vector<char> affected(static_cast<std::size_t>(mesh.nCells), 0);
                        for (std::size_t f = 0; f < bp.size(); ++f) {
                            const auto& lf = bp.localFaces[f];
                            const label mf = bp.faces[f];
                            for (std::size_t k = 0; k < lf.size(); ++k) {
                                if (!isDup[static_cast<std::size_t>(lf[k])]) continue;
                                auto& m = mark[static_cast<std::size_t>(mf)];
                                m.resize(lf.size(), 0);
                                m[k] = 1;
                                affected[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mf)])] = 1;
                            }
                        }
                        auto skipPoint = [&](label p) {
                            const label l = bp.pointMap[static_cast<std::size_t>(p)];
                            return l >= 0 && !isDup[static_cast<std::size_t>(l)];
                        };
                        const auto cellsF = quality::cellFaces(mesh);
                        while (true) {
                            std::vector<char> newAffected(static_cast<std::size_t>(mesh.nCells), 0);
                            label nChanged = 0;
                            for (label c = 0; c < mesh.nCells; ++c) {
                                if (!affected[static_cast<std::size_t>(c)]) continue;
                                std::set<label> minPV;
                                for (label f : cellsF[static_cast<std::size_t>(c)]) {
                                    const auto& m = mark[static_cast<std::size_t>(f)];
                                    for (std::size_t k = 0; k < m.size(); ++k)
                                        if (m[k] && !skipPoint(mesh.face(f)[k])) minPV.insert(mesh.face(f)[k]);
                                }
                                for (label f : cellsF[static_cast<std::size_t>(c)]) {
                                    const label oldN = nChanged;
                                    const label n = mesh.faceSize(f);
                                    for (label k = 0; k < n; ++k) {
                                        const label p = mesh.face(f)[k];
                                        if (!minPV.count(p) || skipPoint(p)) continue;
                                        auto& m = mark[static_cast<std::size_t>(f)];
                                        m.resize(static_cast<std::size_t>(n), 0);
                                        if (!m[static_cast<std::size_t>(k)]) {
                                            m[static_cast<std::size_t>(k)] = 1;
                                            ++nChanged;
                                        }
                                    }
                                    if (!blocked[static_cast<std::size_t>(f)] && nChanged > oldN) {
                                        newAffected[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] =
                                            1;
                                        if (f < nIF0)
                                            newAffected[static_cast<std::size_t>(
                                                mesh.neighbour[static_cast<std::size_t>(f)])] = 1;
                                    }
                                }
                            }
                            if (nChanged == 0) break;
                            affected = std::move(newAffected);
                        }
                        for (label f = 0; f < nF0; ++f) {
                            const auto& m = mark[static_cast<std::size_t>(f)];
                            if (blocked[static_cast<std::size_t>(f)] || m.empty()) continue;
                            for (std::size_t k = 0; k < m.size(); ++k) {
                                if (!m[k]) continue;
                                const label l = bp.pointMap[static_cast<std::size_t>(mesh.face(f)[k])];
                                if (l >= 0)
                                    faces[static_cast<std::size_t>(f)].v[k] = addedPt[static_cast<std::size_t>(l)];
                            }
                        }
                    }
                    std::vector<char> cellRemoved(static_cast<std::size_t>(ext.nCells), 0);
                    std::vector<char> pointRemoved(ext.points.size(), 0);
                    TopoResult r = changeMesh(ext, faces, cellRemoved, pointRemoved);
                    for (label& c : r.cellMap) c = cellMaster[static_cast<std::size_t>(c)];
                    for (label& p : r.pointMap) p = pointMaster[static_cast<std::size_t>(p)];
                    // meshRefinement::updateMesh: levels, zones and
                    // intersections follow; the faces of the added cells are
                    // tested again.
                    std::vector<label> cl, pl, cz, pz, fz(r.faceMap.size(), -1), si;
                    std::vector<char> ff(r.faceMap.size(), 0);
                    for (label c : r.cellMap) {
                        cl.push_back(fixedCellLevel[static_cast<std::size_t>(c)]);
                        cz.push_back(st.cellZone[static_cast<std::size_t>(c)]);
                    }
                    for (label p : r.pointMap) {
                        pl.push_back(fixedPointLevel[static_cast<std::size_t>(p)]);
                        pz.push_back(st.pointZone[static_cast<std::size_t>(p)]);
                    }
                    for (std::size_t i = 0; i < faces.size(); ++i) {
                        const label nf = r.reverseFaceMap[i];
                        if (nf < 0) continue;
                        fz[static_cast<std::size_t>(nf)] = tZone[i];
                        ff[static_cast<std::size_t>(nf)] = tFlip[i];
                    }
                    for (label f : r.faceMap) si.push_back(f >= 0 ? surfaceIndex[static_cast<std::size_t>(f)] : -1);
                    fixedCellLevel = std::move(cl);
                    fixedPointLevel = std::move(pl);
                    st.cellZone = std::move(cz);
                    st.pointZone = std::move(pz);
                    st.faceZone = std::move(fz);
                    st.faceFlip = std::move(ff);
                    surfaceIndex = std::move(si);
                    mesh = r.mesh;
                    // (addPatchCellLayer::addedCells: the owners of the layer
                    // faces, which without extrusion are the old cells.)
                    std::vector<char> changedF(static_cast<std::size_t>(mesh.nFaces()), 0);
                    {
                        const auto cellsN = quality::cellFaces(mesh);
                        for (label lf : layerFaceT) {
                            if (lf < 0) continue;
                            const label nf = r.reverseFaceMap[static_cast<std::size_t>(lf)];
                            const label c = mesh.owner[static_cast<std::size_t>(nf)];
                            for (label f : cellsN[static_cast<std::size_t>(c)])
                                changedF[static_cast<std::size_t>(f)] = 1;
                        }
                    }
                    std::vector<label> changed;
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (changedF[static_cast<std::size_t>(f)]) changed.push_back(f);
                    updateIntersections(changed);

                    // snappyLayerDriver::mapFaceZonePoints, then
                    // meshRefinement::mergePoints: the points of the baffle
                    // faces that were duplicated, grouped geometrically
                    // (mergeDistance; master the lowest point), merged.
                    if (!pointToMaster.empty()) {
                        std::vector<char> oldBaffleFace(faces.size(), 0);
                        for (const auto& [b0, b1] : bufBaffles) {
                            oldBaffleFace[static_cast<std::size_t>(b0)] = 1;
                            oldBaffleFace[static_cast<std::size_t>(b1)] = 1;
                        }
                        std::vector<label> cand;
                        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) {
                            const label o = r.faceMap[static_cast<std::size_t>(f)];
                            if (o == -1 || !oldBaffleFace[static_cast<std::size_t>(o)]) continue;
                            for (label k = 0; k < mesh.faceSize(f); ++k) {
                                const label q = mesh.face(f)[k];
                                if (pointToMaster[static_cast<std::size_t>(r.pointMap[static_cast<std::size_t>(q)])] !=
                                    -1)
                                    cand.push_back(q);
                            }
                        }
                        std::vector<std::size_t> order(cand.size());
                        std::iota(order.begin(), order.end(), 0);
                        auto px = [&](std::size_t i) { return mesh.points[static_cast<std::size_t>(cand[i])]; };
                        std::stable_sort(order.begin(), order.end(),
                                         [&](std::size_t x, std::size_t y) { return px(x).x < px(y).x; });
                        std::vector<label> group(cand.size(), -1);
                        std::vector<std::vector<std::size_t> > groups;
                        const double tol2 = mergeDist * mergeDist;
                        for (std::size_t oi = 0; oi < order.size(); ++oi) {
                            const std::size_t i = order[oi];
                            for (std::size_t oj = oi; oj-- > 0;) {
                                const std::size_t j = order[oj];
                                if (px(i).x - px(j).x > mergeDist) break;
                                const Vec3 d = px(i) - px(j);
                                if (dotV(d, d) <= tol2) {
                                    group[i] = group[j];
                                    break;
                                }
                            }
                            if (group[i] == -1) {
                                group[i] = static_cast<label>(groups.size());
                                groups.emplace_back();
                            }
                            groups[static_cast<std::size_t>(group[i])].push_back(i);
                        }
                        std::vector<label> p2m(static_cast<std::size_t>(mesh.nPoints()), -1);
                        for (const auto& g : groups) {
                            if (g.size() < 2) continue;
                            label m = cand[g[0]];
                            for (std::size_t i : g) m = std::min(m, cand[i]);
                            for (std::size_t i : g) p2m[static_cast<std::size_t>(cand[i])] = m;
                        }
                        bool any = false;
                        for (label m : p2m) any = any || m != -1;
                        if (any) {
                            std::vector<TopoFace> mf = topoFaces(mesh);
                            std::vector<char> removedP(static_cast<std::size_t>(mesh.nPoints()), 0);
                            for (std::size_t q = 0; q < p2m.size(); ++q)
                                if (p2m[q] != -1 && p2m[q] != static_cast<label>(q)) removedP[q] = 1;
                            for (TopoFace& t : mf)
                                for (label& v : t.v)
                                    if (p2m[static_cast<std::size_t>(v)] != -1) v = p2m[static_cast<std::size_t>(v)];
                            const TopoResult mr = changeMesh(
                                mesh, mf, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), removedP);
                            applyChange(mr, {}, false);
                        }
                    }
                }

                // displacementPointSmoothing (laplacian pointSmoother): the
                // displacement from points0, fixed on the buffer patches,
                // slip elsewhere; per iteration every boundary point goes to
                // the average of its boundary face centres, every other point
                // to the average of its cell centres (polyMeshGeometry).
                std::cout << "Inflating buffer layers ...\n";
                {
                    const std::string solverName = snapDict.get<std::string>("solver");
                    std::cout << "Selecting motion solver: " << solverName << "\n";
                    if (solverName != "displacementPointSmoothing")
                        io::refuse(kTool, "buffer layer motion solver " + solverName);
                    const io::Dictionary& coeffs = sub(snapDict, (solverName + "Coeffs").c_str());
                    std::cout << "Applying motion to entire mesh\n";
                    const std::string smoother = coeffs.get<std::string>("pointSmoother");
                    std::cout << "Selecting pointSmoother type " << smoother << "\n";
                    if (smoother != "laplacian") io::refuse(kTool, "pointSmoother " + smoother);
                    const label nIter = coeffs.get<label>("nPointSmootherIter");
                    if (coeffs.found("relaxationFactors"))
                        io::refuse(kTool, "displacementPointSmoothing relaxationFactors");
                    if (!coeffs.getOrDefault<bool>("moveInternalFaces", true))
                        io::refuse(kTool, "displacementPointSmoothing moveInternalFaces false");
                    const std::vector<Vec3> p0 = mesh.points;
                    std::vector<Vec3> disp(static_cast<std::size_t>(mesh.nPoints()), Vec3{0, 0, 0});
                    laplacianPointSmoothing(mesh, p0, disp, nIter,
                                            [&](std::vector<Vec3>& d) { evalPatches(d, isBufPatch, nullptr); });
                    for (std::size_t q = 0; q < p0.size(); ++q) mesh.points[q] = p0[q] + disp[q];
                }
                bufferInitErrors = nInitErrors;
                return true;
            }

            label nWarnFaceCentre = 0;  // static warning counters of calcNearestFace
            label nWarnFaceCentreZone = 0;
            for (label iter = 0; iter < nFeatIter; ++iter) {
                std::cout << "\nMorph iteration " << iter << "\n-----------------\n";
                const std::vector<Vec3> lp = localPoints();
                std::vector<Vec3> patchDisp(nPP, Vec3{0, 0, 0});
                std::vector<Vec3> nearestPoint, nearestNormal;
                if (detectNear) {
                    nearestPoint.assign(nPP, Vec3{1e300, 1e300, 1e300});
                    nearestNormal.assign(nPP, Vec3{0, 0, 0});
                }
                // calcNearestSurface (all surfaces unzoned).
                std::cout << "Calculating patchDisplacement as distance to nearest surface point ...\n";
                if (strictRegionSnap)
                    std::cout << "    non-zone points : attract to local region on surface only\n"
                                 "    zone points     : attract to local region on surface only\n\n";
                else if (!of13)
                    std::cout << "    non-zone points : attract to nearest of all non-zone surfaces\n"
                                 "    zone points     : attract to zone surface only\n\n";
                {
                    std::vector<label> snapSurf(nPP, -1);
                    std::vector<double> minSnapDist(snapDist);
                    // strictRegionSnap: the points on each region's patch
                    // (then its slave patch) to that region only, within the
                    // distance of any earlier hit.
                    auto patchPoints = [&](label patchi) {
                        std::vector<char> on(nPP, 0);
                        const Patch& pt = mesh.patches[static_cast<std::size_t>(patchi)];
                        for (label f = pt.start; f < pt.start + pt.size; ++f)
                            for (label k = 0; k < mesh.faceSize(f); ++k) {
                                const label q = pp.pointMap[static_cast<std::size_t>(mesh.face(f)[k])];
                                if (q != -1) on[static_cast<std::size_t>(q)] = 1;
                            }
                        std::vector<label> out;
                        for (std::size_t i = 0; i < nPP; ++i)
                            if (on[i]) out.push_back(static_cast<label>(i));
                        return out;
                    };
                    auto snapToRegion = [&](label si, label region, label patchi) {
                        const Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                        for (const label i : patchPoints(patchi)) {
                            const std::size_t ui = static_cast<std::size_t>(i);
                            const LineHit nh =
                                nearestOnShapeRegions(sh, lp[ui], minSnapDist[ui] * minSnapDist[ui], region);
                            if (!nh.hit) continue;
                            if (detectNear) {
                                nearestPoint[ui] = nh.p;
                                nearestNormal[ui] = hitNormal(sh, nh);
                            }
                            patchDisp[ui] = nh.p - lp[ui];
                            minSnapDist[ui] = magV(patchDisp[ui]);
                            snapSurf[ui] = si;
                        }
                    };
                    if (strictRegionSnap)
                        for (std::size_t si = 0; si < surfaces.size(); ++si)
                            for (std::size_t r = 0; r < surfaces[si].regions.size(); ++r) {
                                const RefRegion& rr = surfaces[si].regions[r];
                                snapToRegion(static_cast<label>(si), static_cast<label>(r), rr.patch);
                                if (rr.slavePatch >= 0 && rr.slavePatch != rr.patch)
                                    snapToRegion(static_cast<label>(si), static_cast<label>(r), rr.slavePatch);
                            }
                    for (std::size_t i = 0; i < nPP && !strictRegionSnap; ++i) {
                        double minDistSqr = snapDist[i] * snapDist[i];
                        label hitSurf = -1;
                        Vec3 hitPt{};
                        label hitTri = 0;
                        for (const label si : unzonedSurfaces) {
                            const Shape& sh =
                                shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                            const LineHit nh = nearestOnShape(sh, lp[i], minDistSqr);
                            const bool hit = nh.hit;
                            const Vec3 hp = nh.p;
                            const label tri = nh.index;
                            if (hit) {
                                minDistSqr = dotV(hp - lp[i], hp - lp[i]);
                                hitSurf = static_cast<label>(si);
                                hitPt = hp;
                                hitTri = tri;
                            }
                        }
                        if (hitSurf != -1) {
                            if (detectNear) {
                                const Shape& sh =
                                    shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(hitSurf)].geom)];
                                LineHit h;
                                h.hit = true;
                                h.p = hitPt;
                                h.index = hitTri;
                                nearestPoint[i] = hitPt;
                                nearestNormal[i] = hitNormal(sh, h);
                            }
                            patchDisp[i] = hitPt - lp[i];
                            snapSurf[i] = hitSurf;
                        }
                    }
                    // Zone points attract to their own surface only (within the
                    // distance of any earlier zone hit).
                    for (const label si : strictRegionSnap ? std::vector<label>{} : zonedSurfaces) {
                        const Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                        for (const label i : zonePoints(si)) {
                            const std::size_t ui = static_cast<std::size_t>(i);
                            const LineHit nh = nearestOnShapeRegions(sh, lp[ui], minSnapDist[ui] * minSnapDist[ui]);
                            if (!nh.hit) continue;
                            if (detectNear) {
                                nearestPoint[ui] = nh.p;
                                nearestNormal[ui] = hitNormal(sh, nh);
                            }
                            patchDisp[ui] = nh.p - lp[ui];
                            minSnapDist[ui] = magV(patchDisp[ui]);
                            snapSurf[ui] = si;
                        }
                    }
                    static label nWarn = 0;  // v1912: one counter for the whole run
                    for (std::size_t i = 0; i < nPP; ++i)
                        if (snapSurf[i] == -1 && nWarn < 100) {
                            std::cerr << "--> FOAM Warning : \n";
                            if (io::v2412Dialect())
                                std::cout << "    From static Foam::vectorField "
                                             "Foam::snappySnapDriver::calcNearestSurface(bool, const "
                                             "Foam::meshRefinement&, const Foam::labelList&, const Foam::labelList&, "
                                             "const Foam::indirectPrimitivePatch&, const Foam::pointField&, const "
                                             "Foam::scalarField&, Foam::pointField&, Foam::vectorField&)\n    in file "
                                             "snappyHexMeshDriver/snappySnapDriver.C at line 2062\n";
                            std::cout << "    For point:" << i << " coordinate:" << out.vec(lp[i])
                                      << " did not find any surface within:" << out.num(snapDist[i]) << " metre.\n";
                            if (++nWarn == 100) {
                                std::cerr << "--> FOAM Warning : \n";
                                std::cout << "    Reached warning limit " << nWarn
                                          << ". Suppressing further warnings.\n";
                            }
                        }
                    std::vector<double> magDisp(nPP);
                    double sum = 0;
                    label nMaster = 0;
                    const std::vector<char> isMaster = cpl.patchMasters(pp.meshPoints, pp.pointMap);
                    for (std::size_t i = 0; i < nPP; ++i) {
                        magDisp[i] = magV(patchDisp[i]);
                        if (!isMaster[i]) continue;
                        sum += magDisp[i];
                        ++nMaster;
                    }
                    if (nPP > 0)
                        std::cout << "Wanted displacement : average:" << out.num(sum / static_cast<double>(nMaster))
                                  << " min:" << out.num(*std::min_element(magDisp.begin(), magDisp.end()))
                                  << " max:" << out.num(*std::max_element(magDisp.begin(), magDisp.end())) << "\n";
                }
                std::cout << "Calculated surface displacement in = " << timer.increment() << " s\n\n\n";
                for (std::size_t i = 0; i < nPP; ++i) {
                    const double magDisp = magV(patchDisp[i]);
                    if (magDisp > snapDist[i]) {
                        patchDisp[i] *= snapDist[i] / magDisp;
                        std::cout << "Limiting displacement for " << i << " from " << out.num(magDisp) << " to "
                                  << out.num(snapDist[i]) << "\n";
                    }
                }
                cpl.syncPatchVec(pp.pointMap, patchDisp, minMagSqrEq, Vec3{1e15, 1e15, 1e15});
                if (detectNear) {
                    // detectNearSurfaces.
                    std::cout << "Detecting near surfaces ...\n";
                    const MeshGeometry g = computeGeometry(mesh);
                    label nOverride = 0;
                    // avgCellCentres: per patch point the mean of its faces'
                    // owner cell centres (coupled points summed across).
                    std::vector<Vec3> avgCcs(nPP, Vec3{0, 0, 0});
                    {
                        std::vector<label> nCc(nPP, 0);
                        for (std::size_t i = 0; i < nPP; ++i)
                            for (label lf : pp.pointFaces[i]) {
                                // (OpenFOAM 13 sums the offsets from the point.)
                                avgCcs[i] +=
                                    g.cellCentres[static_cast<std::size_t>(
                                        mesh.owner[static_cast<std::size_t>(pp.faces[static_cast<std::size_t>(lf)])])] -
                                    (of13 ? lp[i] : Vec3{0, 0, 0});
                                ++nCc[i];
                            }
                        cpl.syncPatchVec(pp.pointMap, avgCcs, plusEq, Vec3{0, 0, 0});
                        cpl.syncPatch(pp.pointMap, nCc, plusEq, label(0));
                        for (std::size_t i = 0; i < nPP; ++i) {
                            avgCcs[i] /= static_cast<double>(nCc[i]);
                            if (of13) avgCcs[i] += lp[i];
                        }
                    }
                    const std::vector<char> isMasterPt = cpl.patchMasters(pp.meshPoints, pp.pointMap);
                    // Unzoned surfaces for every point, then each zoned surface
                    // for its zone points.
                    auto gapTest = [&](std::size_t i, const std::vector<label>& surfs) {
                        const Vec3 avgCc = avgCcs[i];
                        const Vec3& pt = lp[i];
                        const Vec3 d = 2 * (avgCc - pt);
                        const Vec3 start = pt - d, end = pt + d;
                        LineHit h1, h2;
                        Vec3 n1{}, n2{};
                        Vec3 nearest = end;
                        for (const label si : surfs) {
                            const Shape& sh =
                                shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                            const LineHit h = lineAny(sh, start, nearest);
                            if (h.hit) {
                                h1 = h;
                                n1 = hitNormal(sh, h);
                                nearest = h.p;
                            }
                        }
                        h2 = h1;
                        n2 = n1;
                        nearest = h1.hit ? h1.p : end;
                        bool any2 = false;
                        for (const label si : surfs) {
                            const Shape& sh =
                                shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                            const LineHit h = lineAny(sh, end, nearest);
                            if (h.hit) {
                                h2 = h;
                                n2 = hitNormal(sh, h);
                                nearest = h.p;
                                any2 = true;
                            }
                        }
                        if (!any2 && !h1.hit) h2 = LineHit{};
                        bool override = false;
                        if (h1.hit && h2.hit) {
                            // meshRefinement::isGap.
                            const Vec3 dd = h2.p - h1.p;
                            if (magV(dd) > mergeDist) {
                                const double cosAngle = dotV(n1, n2);
                                Vec3 avg{0, 0, 0};
                                if (cosAngle < (-1 + planarCos))
                                    avg = 0.5 * (n1 - n2);
                                else if (cosAngle > (1 - planarCos))
                                    avg = 0.5 * (n1 + n2);
                                if (avg.x != 0 || avg.y != 0 || avg.z != 0) {
                                    avg /= magV(avg);
                                    if (std::abs(dotV(avg, dd)) > mergeDist) {
                                        patchDisp[i] = h2.p - pt;
                                        override = true;
                                    }
                                }
                            }
                        }
                        if (override && isMasterPt[i]) ++nOverride;
                    };
                    for (std::size_t i = 0; i < nPP; ++i) gapTest(i, unzonedSurfaces);
                    for (const label si : zonedSurfaces)
                        for (const label i : zonePoints(si)) gapTest(static_cast<std::size_t>(i), {si});
                    std::cout << "Overriding nearest with intersection of close gaps at " << nOverride << " out of "
                              << nPP << " points.\n";
                }
                // calcNearestSurfaceFeature without any attraction: every point
                // unconstrained; the displacement is smoothed and relaxed.
                if (doFeatures) {
                    const double featureAttract = static_cast<double>(iter + 1) / static_cast<double>(nFeatIter);
                    std::cout << "Overriding displacement on features :\n"
                                 "   implicit features    : "
                              << (implicitSnap ? "true" : "false")
                              << "\n"
                                 "   explicit features    : "
                              << (explicitSnap ? "true" : "false")
                              << "\n"
                                 "   multi-patch features : "
                              << (multiRegionSnap ? "true" : "false") << "\n\n";
                    // pointConstraint: number of constraints and the direction.
                    struct PC {
                        int first = 0;
                        Vec3 second{0, 0, 0};
                        void apply(const Vec3& cd) {
                            if (first == 0) {
                                first = 1;
                                second = cd;
                            } else if (first == 1) {
                                const Vec3 pn = crossV(cd, second);
                                const double m = magV(pn);
                                if (m > 1e-3) {
                                    first = 2;
                                    second = pn / m;
                                }
                            } else if (first == 2) {
                                if (std::abs(dotV(cd, second)) > 1e-3) {
                                    first = 3;
                                    second = Vec3{0, 0, 0};
                                }
                            }
                        }
                    };
                    std::vector<Vec3> patchAttraction(nPP, Vec3{0, 0, 0});
                    std::vector<PC> patchConstraints(nPP);
                    const std::vector<Vec3>& nearestDisp = patchDisp;
                    if (implicitSnap || explicitSnap) {
                        // calcNearestFace: nearest surface to each patch face
                        // centre within the largest snap distance of its points.
                        const std::size_t nF = pp.faces.size();
                        std::vector<Vec3> faceDisp(nF, Vec3{0, 0, 0}), faceNormal(nF, Vec3{0, 0, 0}), fcs(nF);
                        std::vector<label> facePatch(nF, -1);
                        // Zoned faces search their own surface (one pass per
                        // zoned surface), the rest the unzoned surfaces.
                        // OpenFOAM 13 passes the whole per-face distance list
                        // with the selected faces: the k-th selected face
                        // searches within the k-th patch face's distance.
                        auto nearestFace = [&](std::size_t f, const std::vector<label>& surfs, label& nWarnF,
                                               std::size_t distFace) {
                            const label mf = pp.faces[f];
                            const label* fv = mesh.face(mf);
                            const label fn = mesh.faceSize(mf);
                            double fsd = -1e300;
                            {
                                const label df = pp.faces[distFace];
                                const label* dv = mesh.face(df);
                                for (label k = 0; k < mesh.faceSize(df); ++k)
                                    fsd = std::max(fsd, snapDist[static_cast<std::size_t>(
                                                            pp.pointMap[static_cast<std::size_t>(dv[k])])]);
                            }
                            const Vec3 fc = ofFaceCentre(mesh.points, fv, fn);
                            fcs[f] = fc;
                            double minDistSqr = fsd * fsd;
                            label hitSurf = -1;
                            LineHit best;
                            for (const label si : surfs) {
                                const Shape& sh =
                                    shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                                const LineHit nh = nearestOnShape(sh, fc, minDistSqr);
                                if (nh.hit) {
                                    minDistSqr = dotV(nh.p - fc, nh.p - fc);
                                    hitSurf = si;
                                    best = nh;
                                }
                            }
                            if (hitSurf != -1) {
                                const RefSurface& rs = surfaces[static_cast<std::size_t>(hitSurf)];
                                const Shape& sh = shapes[static_cast<std::size_t>(rs.geom)];
                                faceDisp[f] = best.p - fc;
                                faceNormal[f] = hitNormal(sh, best);
                                const label reg = hitRegion(sh, best);
                                facePatch[f] = rs.regions[static_cast<std::size_t>(reg)].patch;
                            } else if (of13 || nWarnF < 100) {
                                std::cerr << "--> FOAM Warning : \n";
                                if (of13)
                                    std::cout << "    From function void "
                                                 "Foam::snappySnapDriver::calcNearestFace(Foam::label, "
                                                 "const Foam::indirectPrimitivePatch&, const Foam::scalarField&, "
                                                 "Foam::vectorField&, Foam::vectorField&, Foam::labelList&, "
                                                 "Foam::vectorField&) const\n    in file "
                                                 "snappyHexMeshDriver/snappySnapDriverFeature.C at line "
                                              << (surfs.size() == 1 &&
                                                          !surfaces[static_cast<std::size_t>(surfs[0])].faceZone.empty()
                                                      ? 332
                                                      : 396)
                                              << "\n";
                                std::cout << "    Did not find surface near face centre " << out.vec(fc) << "\n";
                                if (++nWarnF == 100 && !of13) {
                                    std::cerr << "--> FOAM Warning : \n";
                                    std::cout << "    Reached warning limit " << nWarnF
                                              << ". Suppressing further warnings.\n";
                                }
                            }
                        };
                        std::vector<char> zoned(nF, 0);
                        for (const label si : zonedSurfaces) {
                            const label z = surfaces[static_cast<std::size_t>(si)].faceZoneID;
                            std::size_t k = 0;
                            for (std::size_t f = 0; f < nF; ++f)
                                if (st.faceZone[static_cast<std::size_t>(pp.faces[f])] == z) {
                                    zoned[f] = 1;
                                    nearestFace(f, {si}, nWarnFaceCentreZone, of13 ? k++ : f);
                                }
                        }
                        {
                            std::size_t k = 0;
                            for (std::size_t f = 0; f < nF; ++f)
                                if (!zoned[f]) nearestFace(f, unzonedSurfaces, nWarnFaceCentre, of13 ? k++ : f);
                        }
                        // calcNearestFacePointProperties.
                        std::vector<std::vector<Vec3> > pfN(nPP), pfD(nPP), pfC(nPP);
                        std::vector<std::vector<label> > pfP(nPP);
                        for (std::size_t i = 0; i < nPP; ++i)
                            for (label f : pp.pointFaces[i]) {
                                const std::size_t fi = static_cast<std::size_t>(f);
                                if (facePatch[fi] == -1) continue;
                                pfN[i].push_back(faceNormal[fi]);
                                pfD[i].push_back(faceDisp[fi]);
                                pfC[i].push_back(fcs[fi]);
                                pfP[i].push_back(facePatch[fi]);
                            }
                        {
                            // Points on the patch's open edges (or on baffle
                            // pairs) also see the other boundary faces.
                            std::vector<char> isBoundaryPoint(nPP, 0);
                            std::map<std::vector<label>, std::vector<label> > byPoints;
                            for (std::size_t f = 0; f < nF; ++f) {
                                const label mf = pp.faces[f];
                                std::vector<label> key(mesh.face(mf), mesh.face(mf) + mesh.faceSize(mf));
                                std::sort(key.begin(), key.end());
                                byPoints[key].push_back(static_cast<label>(f));
                            }
                            std::vector<label> dup(nF, -1);
                            for (const auto& kv : byPoints)
                                if (kv.second.size() == 2) {
                                    dup[static_cast<std::size_t>(kv.second[0])] = kv.second[1];
                                    dup[static_cast<std::size_t>(kv.second[1])] = kv.second[0];
                                }
                            std::map<std::pair<label, label>, std::vector<label> > edgeFaces;
                            for (std::size_t f = 0; f < nF; ++f) {
                                const label mf = pp.faces[f];
                                const label n = mesh.faceSize(mf);
                                for (label k = 0; k < n; ++k) {
                                    label a = pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])];
                                    label b = pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[(k + 1) % n])];
                                    if (a > b) std::swap(a, b);
                                    edgeFaces[{a, b}].push_back(static_cast<label>(f));
                                }
                            }
                            for (const auto& [e, ef] : edgeFaces)
                                // OpenFOAM 13: only the open edges (pp.boundaryPoints).
                                if (ef.size() == 1 ||
                                    (!of13 && ef.size() == 2 && dup[static_cast<std::size_t>(ef[0])] == ef[1])) {
                                    isBoundaryPoint[static_cast<std::size_t>(e.first)] = 1;
                                    isBoundaryPoint[static_cast<std::size_t>(e.second)] = 1;
                                }
                            std::vector<char> inPP(static_cast<std::size_t>(mesh.nFaces()), 0);
                            for (label mf : pp.faces) inPP[static_cast<std::size_t>(mf)] = 1;
                            const MeshGeometry g = computeGeometry(mesh);
                            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                                const Patch& pt = mesh.patches[pi];
                                if (pt.type == "empty" || pt.type == "cyclic" || pt.type == "cyclicSlip" ||
                                    pt.type == "processor" || pt.type == "cyclicAMI" || pt.type == "processorCyclic")
                                    continue;
                                for (label k = 0; k < pt.size; ++k) {
                                    const label mf = pt.start + k;
                                    if (inPP[static_cast<std::size_t>(mf)]) continue;
                                    const label* fv = mesh.face(mf);
                                    for (label q = 0; q < mesh.faceSize(mf); ++q) {
                                        const label lpi = pp.pointMap[static_cast<std::size_t>(fv[q])];
                                        if (lpi == -1 || !isBoundaryPoint[static_cast<std::size_t>(lpi)]) continue;
                                        const std::size_t li = static_cast<std::size_t>(lpi);
                                        const Vec3& fa = g.faceAreas[static_cast<std::size_t>(mf)];
                                        pfN[li].push_back(fa / magV(fa));
                                        pfD[li].push_back(g.faceCentres[static_cast<std::size_t>(mf)] -
                                                          mesh.points[static_cast<std::size_t>(fv[q])]);
                                        pfC[li].push_back(g.faceCentres[static_cast<std::size_t>(mf)]);
                                        pfP[li].push_back(static_cast<label>(pi));
                                    }
                                }
                            }
                        }
                        // v2412 turns the face centres into offsets from the
                        // patch point before the sync and back after it (the
                        // round trip changes the last bit).
                        const bool esiCentreOffsets = io::v2412Dialect();
                        if (esiCentreOffsets)
                            for (std::size_t i = 0; i < nPP; ++i) {
                                const Vec3 pt = mesh.points[static_cast<std::size_t>(pp.meshPoints[i])];
                                for (Vec3& c : pfC[i]) c = c - pt;
                            }
                        // syncPointList(listPlusEqOp): the master's lists get
                        // the slave's (rotated) appended; the slave gets the
                        // master's rotated back.
                        for (const auto& pr : cpl.pairs) {
                            const label a = pp.pointMap[static_cast<std::size_t>(pr.master)];
                            const label b = pp.pointMap[static_cast<std::size_t>(pr.slave)];
                            if (a < 0 && b < 0) continue;
                            std::vector<Vec3> mN, mD, mC;
                            std::vector<label> mP;
                            if (a >= 0) {
                                const std::size_t ua = static_cast<std::size_t>(a);
                                mN = pfN[ua];
                                mD = pfD[ua];
                                mC = pfC[ua];
                                mP = pfP[ua];
                            }
                            if (b >= 0) {
                                const std::size_t ub = static_cast<std::size_t>(b);
                                for (std::size_t k = 0; k < pfN[ub].size(); ++k) {
                                    mN.push_back(cpl.toMaster(pr, pfN[ub][k]));
                                    mD.push_back(cpl.toMaster(pr, pfD[ub][k]));
                                    mC.push_back(Vec3{0, 0, 0} + cpl.toMaster(pr, pfC[ub][k]));
                                    mP.push_back(pfP[ub][k]);
                                }
                            }
                            if (b >= 0) {
                                const std::size_t ub = static_cast<std::size_t>(b);
                                pfN[ub].resize(mN.size());
                                pfD[ub].resize(mN.size());
                                pfC[ub].resize(mN.size());
                                for (std::size_t k = 0; k < mN.size(); ++k) {
                                    pfN[ub][k] = cpl.toSlave(pr, mN[k]);
                                    pfD[ub][k] = cpl.toSlave(pr, mD[k]);
                                    pfC[ub][k] = cpl.toSlave(pr, mC[k] - Vec3{0, 0, 0});
                                }
                                pfP[ub] = mP;
                            }
                            if (a >= 0) {
                                const std::size_t ua = static_cast<std::size_t>(a);
                                pfN[ua] = std::move(mN);
                                pfD[ua] = std::move(mD);
                                pfC[ua] = std::move(mC);
                                pfP[ua] = std::move(mP);
                            }
                        }
                        if (esiCentreOffsets)
                            for (std::size_t i = 0; i < nPP; ++i) {
                                const Vec3 pt = mesh.points[static_cast<std::size_t>(pp.meshPoints[i])];
                                for (Vec3& c : pfC[i]) c = c + pt;
                            }
                        for (std::size_t i = 0; i < nPP; ++i) {
                            const std::size_t n = pfC[i].size();
                            std::vector<double> key(n);
                            for (std::size_t k = 0; k < n; ++k) key[k] = magV(pfC[i][k]);
                            std::vector<std::size_t> order(n);
                            for (std::size_t k = 0; k < n; ++k) order[k] = k;
                            std::stable_sort(order.begin(), order.end(),
                                             [&](std::size_t a, std::size_t b) { return key[a] < key[b]; });
                            auto perm = [&](auto& v) {
                                auto c = v;
                                for (std::size_t k = 0; k < n; ++k) v[k] = c[order[k]];
                            };
                            perm(pfN[i]);
                            perm(pfD[i]);
                            perm(pfC[i]);
                            perm(pfP[i]);
                        }
                        // featureAttractionUsingReconstruction: bin the face
                        // normals and attract to the plane, edge or corner.
                        struct Plane {
                            Vec3 n, o;
                        };
                        auto mkPlane = [](const Vec3& o, const Vec3& n) { return Plane{n / magV(n), o}; };
                        auto planeIntersect = [](const Plane& a, const Plane& b, Vec3& refPt, Vec3& dir) {
                            const Vec3 &n1 = a.n, &n2 = b.n;
                            const double n1p1 = dotV(n1, a.o), n2p2 = dotV(n2, b.o);
                            dir = crossV(n1, n2);
                            const double mx = std::abs(dir.x), my = std::abs(dir.y), mz = std::abs(dir.z);
                            int iZero, i1, i2;
                            if (mx > my) {
                                if (mx > mz)
                                    iZero = 0, i1 = 1, i2 = 2;
                                else
                                    iZero = 2, i1 = 0, i2 = 1;
                            } else {
                                if (my > mz)
                                    iZero = 1, i1 = 2, i2 = 0;
                                else
                                    iZero = 2, i1 = 0, i2 = 1;
                            }
                            auto c = [](const Vec3& v, int i) { return i == 0 ? v.x : i == 1 ? v.y : v.z; };
                            double pt[3];
                            pt[iZero] = 0;
                            pt[i1] =
                                (c(n2, i2) * n1p1 - c(n1, i2) * n2p2) / (c(n1, i1) * c(n2, i2) - c(n2, i1) * c(n1, i2));
                            pt[i2] =
                                (c(n2, i1) * n1p1 - c(n1, i1) * n2p2) / (c(n1, i2) * c(n2, i1) - c(n1, i1) * c(n2, i2));
                            refPt = Vec3{pt[0], pt[1], pt[2]};
                        };
                        auto coeffs = [](const Plane& p, double cf[4]) {
                            const double mx = std::abs(p.n.x), my = std::abs(p.n.y), mz = std::abs(p.n.z);
                            if (mx > my) {
                                if (mx > mz)
                                    cf[0] = 1, cf[1] = p.n.y / p.n.x, cf[2] = p.n.z / p.n.x;
                                else
                                    cf[0] = p.n.x / p.n.z, cf[1] = p.n.y / p.n.z, cf[2] = 1;
                            } else {
                                if (my > mz)
                                    cf[0] = p.n.x / p.n.y, cf[1] = 1, cf[2] = p.n.z / p.n.y;
                                else
                                    cf[0] = p.n.x / p.n.z, cf[1] = p.n.y / p.n.z, cf[2] = 1;
                            }
                            cf[3] = -cf[0] * p.o.x - cf[1] * p.o.y - cf[2] * p.o.z;
                        };
                        auto planePlane = [&](const Plane& p1, const Plane& p2, const Plane& p3) {
                            double a[4], b[4], c[4];
                            coeffs(p1, a);
                            coeffs(p2, b);
                            coeffs(p3, c);
                            const double xx = a[0], xy = a[1], xz = a[2], yx = b[0], yy = b[1], yz = b[2], zx = c[0],
                                         zy = c[1], zz = c[2];
                            const double det =
                                xx * yy * zz + xy * yz * zx + xz * yx * zy - xx * yz * zy - xy * yx * zz - xz * yy * zx;
                            const double i00 = (yy * zz - zy * yz) / det, i01 = (xz * zy - xy * zz) / det,
                                         i02 = (xy * yz - xz * yy) / det;
                            const double i10 = (zx * yz - yx * zz) / det, i11 = (xx * zz - xz * zx) / det,
                                         i12 = (yx * xz - xx * yz) / det;
                            const double i20 = (yx * zy - yy * zx) / det, i21 = (xy * zx - xx * zy) / det,
                                         i22 = (xx * yy - yx * xy) / det;
                            const double bx = -a[3], by = -b[3], bz = -c[3];
                            return Vec3{i00 * bx + i01 * by + i02 * bz, i10 * bx + i11 * by + i12 * bz,
                                        i20 * bx + i21 * by + i22 * bz};
                        };
                        std::vector<Vec3> reconD(nPP, Vec3{0, 0, 0});
                        std::vector<PC> reconC(nPP);
                        // Per point: the normal bin of each point face (-1 none)
                        // and the number of bins (faceToNormalBin, surfaceNormals).
                        std::vector<std::vector<label> > reconBin(nPP);
                        std::vector<label> reconNBins(nPP, 0);
                        for (std::size_t i = 0; i < nPP; ++i) {
                            std::vector<Vec3> sp, sn;
                            const double sd = snapDist[i];
                            std::vector<label>& f2b = reconBin[i];
                            f2b.assign(pfN[i].size(), -1);
                            for (std::size_t k = 0; k < pfN[i].size(); ++k) {
                                const Vec3& fSN = pfN[i][k];
                                const Vec3& fD = pfD[i][k];
                                if (!(dotV(fD, fD) < sd * sd && magV(fSN) > fk::vSmall())) continue;
                                const Vec3 pt = pfC[i][k] + fD;
                                label bin = -1;
                                for (std::size_t j = 0; j < sn.size(); ++j) {
                                    const double ca = dotV(fSN, sn[j]);
                                    if (ca >= featureCos || ca < (-1 + 0.001)) {
                                        bin = static_cast<label>(j);
                                        break;
                                    }
                                }
                                f2b[k] = bin;
                                if (bin != -1) continue;
                                if (sp.size() <= 1) {
                                    f2b[k] = static_cast<label>(sn.size());
                                    sp.push_back(pt);
                                    sn.push_back(fSN);
                                } else if (sp.size() == 2) {
                                    Vec3 rp, dir;
                                    planeIntersect(mkPlane(sp[0], sn[0]), mkPlane(sp[1], sn[1]), rp, dir);
                                    const Vec3 fnrm = dir / magV(dir);
                                    if (std::abs(dotV(fSN, fnrm)) >= 0.001) {
                                        f2b[k] = static_cast<label>(sn.size());
                                        sp.push_back(pt);
                                        sn.push_back(fSN);
                                    }
                                } else if (sp.size() == 3) {
                                    const Plane p0 = mkPlane(sp[0], sn[0]), p1 = mkPlane(sp[1], sn[1]),
                                                p2 = mkPlane(sp[2], sn[2]);
                                    const Vec3 p012 = planePlane(p0, p1, p2);
                                    Vec3 rp, dir;
                                    planeIntersect(p0, p1, rp, dir);
                                    const Vec3 fnrm = dir / magV(dir);
                                    if (std::abs(dotV(fSN, fnrm)) >= 0.001) {
                                        const Vec3 p013 = planePlane(p0, p1, mkPlane(pt, fSN));
                                        if (magV(p012 - p013) > sd) {
                                            f2b[k] = static_cast<label>(sn.size());
                                            sp.push_back(pt);
                                            sn.push_back(fSN);
                                        }
                                    }
                                }
                            }
                            reconNBins[i] = static_cast<label>(sn.size());
                            const Vec3& pt = lp[i];
                            Vec3 d{0, 0, 0};
                            PC c;
                            if (sn.size() == 1) {
                                d = dotV(sp[0] - pt, sn[0]) * sn[0];
                            } else if (sn.size() == 2) {
                                Vec3 rp, dir;
                                planeIntersect(mkPlane(sp[0], sn[0]), mkPlane(sp[1], sn[1]), rp, dir);
                                const Vec3 n = dir / magV(dir);
                                d = rp - pt;
                                d -= dotV(d, n) * n;
                            } else if (sn.size() == 3) {
                                d = planePlane(mkPlane(sp[0], sn[0]), mkPlane(sp[1], sn[1]), mkPlane(sp[2], sn[2])) -
                                    pt;
                            }
                            // Four planes: no attraction, no constraint.
                            if (sn.empty() || sn.size() > 3) continue;
                            if (dotV(d, d) > sd * sd) d *= std::sqrt(sd * sd / dotV(d, d));
                            for (const Vec3& n : sn) c.apply(n);
                            reconD[i] = d;
                            reconC[i] = c;
                        }
                        auto better = [](const PC& c, const Vec3& d, const PC& oc, const Vec3& od) {
                            return c.first > oc.first || (c.first == oc.first && dotV(d, d) < dotV(od, od));
                        };
                        if (implicitSnap)
                            for (std::size_t i = 0; i < nPP; ++i)
                                if (better(reconC[i], reconD[i], patchConstraints[i], patchAttraction[i])) {
                                    patchAttraction[i] = reconD[i];
                                    patchConstraints[i] = reconC[i];
                                }
                        if (explicitSnap) {
                            // featureAttractionUsingFeatureEdges.
                            buildFeatureTrees();
                            const std::size_t nFeat = features.size();
                            std::vector<std::vector<std::vector<Vec3> > > edgeAttractors(nFeat);
                            std::vector<std::vector<std::vector<PC> > > edgeConstraints(nFeat);
                            std::vector<std::vector<label> > pointAttractor(nFeat);
                            std::vector<std::vector<PC> > pointConstraints(nFeat);
                            for (std::size_t ft = 0; ft < nFeat; ++ft) {
                                edgeAttractors[ft].resize(features[ft].edges.size());
                                edgeConstraints[ft].resize(features[ft].edges.size());
                                pointAttractor[ft].assign(features[ft].pts.size(), -1);
                                pointConstraints[ft].resize(features[ft].pts.size());
                            }
                            std::vector<Vec3> rawAttr(nPP, Vec3{0, 0, 0});
                            std::vector<PC> rawCon(nPP);
                            // refinementFeatures::findNearestEdge / findNearestPoint.
                            // region: findNearestRegionEdge (the region-edge trees).
                            auto nearestEdge = [&](const Vec3& sample, double distSqr, label& feat, label& edgeI,
                                                   Vec3& hitPt, bool region) {
                                feat = -1;
                                edgeI = -1;
                                for (std::size_t ft = 0; ft < nFeat; ++ft) {
                                    const Feature& F = features[ft];
                                    if (F.edges.empty()) continue;
                                    const double d2 = feat != -1 ? dotV(hitPt - sample, hitPt - sample) : distSqr;
                                    Vec3 np{};
                                    const octree::Tree& tree =
                                        region ? featureRegionEdgeTrees[ft] : featureEdgeTrees[ft];
                                    label e = tree.findNearest(
                                        sample, d2,
                                        [&](const std::vector<label>& idx, const Vec3& smp, double& best, label& bi) {
                                            for (label k : idx) {
                                                const auto& ed = F.edges[static_cast<std::size_t>(
                                                    region ? F.regionEdges[static_cast<std::size_t>(k)] : k)];
                                                const Vec3 hp =
                                                    lineNearest(F.pts[static_cast<std::size_t>(ed[0])],
                                                                F.pts[static_cast<std::size_t>(ed[1])], smp);
                                                const double dist = magV(smp - hp);
                                                if (dist * dist < best) {
                                                    best = dist * dist;
                                                    bi = k;
                                                    np = hp;
                                                }
                                            }
                                        });
                                    if (e != -1) {
                                        if (region) e = F.regionEdges[static_cast<std::size_t>(e)];
                                        feat = static_cast<label>(ft);
                                        edgeI = e;
                                        hitPt = np;
                                    }
                                }
                            };
                            auto nearestPoint = [&](const Vec3& sample, double distSqr, label& feat, label& ptI,
                                                    Vec3& hitPt) {
                                feat = -1;
                                ptI = -1;
                                for (std::size_t ft = 0; ft < nFeat; ++ft) {
                                    const Feature& F = features[ft];
                                    if (F.nFeaturePts == 0) continue;
                                    const double d2 = feat != -1 ? dotV(hitPt - sample, hitPt - sample) : distSqr;
                                    const label q = featurePointTrees[ft].findNearest(
                                        sample, d2,
                                        [&](const std::vector<label>& idx, const Vec3& smp, double& best, label& bi) {
                                            for (label k : idx) {
                                                const Vec3 dd = F.pts[static_cast<std::size_t>(k)] - smp;
                                                const double d = dotV(dd, dd);
                                                if (d < best) {
                                                    best = d;
                                                    bi = k;
                                                }
                                            }
                                        });
                                    if (q != -1) {
                                        feat = static_cast<label>(ft);
                                        ptI = q;
                                        hitPt = F.pts[static_cast<std::size_t>(q)];
                                    }
                                }
                            };
                            auto unitVec = [](const Vec3& a, const Vec3& b) {
                                const Vec3 v = b - a;
                                const double m = magV(v);
                                return m < fk::rootVSmall() ? Vec3{0, 0, 0} : v / m;
                            };
                            // findNearFeatureEdge (not region edges).
                            auto nearFeatureEdge = [&](std::size_t pi, const Vec3& estimatedPt, bool region = false) {
                                label ft, e;
                                Vec3 hp{};
                                nearestEdge(estimatedPt, snapDist[pi] * snapDist[pi], ft, e, hp, region);
                                if (ft == -1) return false;
                                const Feature& F = features[static_cast<std::size_t>(ft)];
                                const auto& ed = F.edges[static_cast<std::size_t>(e)];
                                PC c;
                                c.first = 2;
                                c.second = unitVec(F.pts[static_cast<std::size_t>(ed[0])],
                                                   F.pts[static_cast<std::size_t>(ed[1])]);
                                edgeAttractors[static_cast<std::size_t>(ft)][static_cast<std::size_t>(e)].push_back(hp);
                                edgeConstraints[static_cast<std::size_t>(ft)][static_cast<std::size_t>(e)].push_back(c);
                                rawAttr[pi] = hp - lp[pi];
                                rawCon[pi] = c;
                                return true;
                            };
                            // findNearFeaturePoint (not region points).
                            auto nearFeaturePoint = [&](std::size_t pi, const Vec3& estimatedPt, bool region = false) {
                                label ft, fp;
                                Vec3 featPt{};
                                nearestPoint(estimatedPt, snapDist[pi] * snapDist[pi], ft, fp, featPt);
                                if (ft == -1) return false;
                                const Vec3& pt = lp[pi];
                                const double distSqr = dotV(featPt - pt, featPt - pt);
                                label& attractor =
                                    pointAttractor[static_cast<std::size_t>(ft)][static_cast<std::size_t>(fp)];
                                const label oldPointi = attractor;
                                PC& pcon = pointConstraints[static_cast<std::size_t>(ft)][static_cast<std::size_t>(fp)];
                                if (oldPointi != -1) {
                                    const Vec3 od = featPt - lp[static_cast<std::size_t>(oldPointi)];
                                    if (distSqr >= dotV(od, od)) return true;
                                    attractor = static_cast<label>(pi);
                                    pcon.first = 3;
                                    pcon.second = Vec3{0, 0, 0};
                                    rawAttr[pi] = featPt - pt;
                                    rawCon[pi] = pcon;
                                    rawAttr[static_cast<std::size_t>(oldPointi)] = Vec3{0, 0, 0};
                                    rawCon[static_cast<std::size_t>(oldPointi)] = PC{};
                                    nearFeatureEdge(static_cast<std::size_t>(oldPointi),
                                                    lp[static_cast<std::size_t>(oldPointi)], region);
                                } else {
                                    attractor = static_cast<label>(pi);
                                    pcon.first = 3;
                                    pcon.second = Vec3{0, 0, 0};
                                    rawAttr[pi] = featPt - pt;
                                    rawCon[pi] = pcon;
                                }
                                return true;
                            };
                            // determineFeatures.
                            for (std::size_t i = 0; i < nPP; ++i) {
                                if (!better(reconC[i], reconD[i], rawCon[i], rawAttr[i])) continue;
                                rawAttr[i] = reconD[i];
                                rawCon[i] = reconC[i];
                                // findMultiPatchPoint: -1 single patch, 0 the
                                // patches split along geometric features, 1 a flat
                                // region edge. (Features read from edgeMeshes have
                                // every edge as a region edge, so region-edge
                                // searches are the plain edge searches.)
                                auto multiPatch = [&]() -> label {
                                    const auto& ids = pfP[i];
                                    if (ids.empty()) return -1;
                                    bool single = true;
                                    for (std::size_t k = 1; k < ids.size(); ++k)
                                        if (ids[k] != ids[0]) single = false;
                                    if (single) return -1;
                                    if (reconNBins[i] == 1) return 1;
                                    std::vector<label> normalToPatch(static_cast<std::size_t>(reconNBins[i]), -1);
                                    for (std::size_t k = 0; k < reconBin[i].size(); ++k) {
                                        const label b = reconBin[i][k];
                                        if (b == -1) continue;
                                        label& pt = normalToPatch[static_cast<std::size_t>(b)];
                                        if (pt == -1)
                                            pt = ids[k];
                                        else if (pt != -2 && pt != ids[k])
                                            pt = -2;
                                    }
                                    for (label pt : normalToPatch)
                                        if (pt == -2) return 1;
                                    return 0;
                                };
                                if (rawCon[i].first == 1) {
                                    if (multiRegionSnap && multiPatch() != -1)
                                        nearFeatureEdge(i, lp[i] + nearestDisp[i], true);
                                } else if (rawCon[i].first == 2) {
                                    const Vec3 est = lp[i] + rawAttr[i];
                                    bool hasSnapped = false;
                                    if (multiRegionSnap) {
                                        const label mp = multiPatch();
                                        if (mp == 0) {
                                            nearFeatureEdge(i, est, true);
                                            hasSnapped = true;
                                        } else if (mp == 1) {
                                            // OpenFOAM 13: no feature-edge fallback.
                                            if (!nearFeaturePoint(i, est, true) && !of13) nearFeatureEdge(i, est, true);
                                            hasSnapped = true;
                                        }
                                    }
                                    if (!hasSnapped) nearFeatureEdge(i, est);
                                } else if (rawCon[i].first == 3) {
                                    nearFeaturePoint(i, lp[i] + rawAttr[i], multiRegionSnap && multiPatch() != -1);
                                }
                            }
                            // determineBaffleFeatures: patch edges whose two faces
                            // fold back by more than 110 degrees.
                            {
                                std::vector<Vec3> fnrm(pp.faces.size());
                                for (std::size_t f = 0; f < pp.faces.size(); ++f)
                                    fnrm[f] = ofNormalised(ofFaceAreaNormal(mesh.points, mesh.face(pp.faces[f]),
                                                                            mesh.faceSize(pp.faces[f])));
                                std::map<std::pair<label, label>, std::vector<label> > ef;
                                for (std::size_t f = 0; f < pp.faces.size(); ++f) {
                                    const label mf = pp.faces[f];
                                    const label n = mesh.faceSize(mf);
                                    for (label k = 0; k < n; ++k) {
                                        label a = pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])];
                                        label b = pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[(k + 1) % n])];
                                        if (a > b) std::swap(a, b);
                                        ef[{a, b}].push_back(static_cast<label>(f));
                                    }
                                }
                                const double baffleCos =
                                    std::cos((of13 ? 91.0 : 110.0) * 3.14159265358979323846 / 180.0);
                                std::vector<char> status(nPP, 0);
                                label nBaffleEdges = 0;
                                for (const auto& [e, fs] : ef)
                                    if (fs.size() == 2 && dotV(fnrm[static_cast<std::size_t>(fs[0])],
                                                               fnrm[static_cast<std::size_t>(fs[1])]) < baffleCos) {
                                        ++nBaffleEdges;
                                        status[static_cast<std::size_t>(e.first)] = 1;
                                        status[static_cast<std::size_t>(e.second)] = 1;
                                    }
                                std::cout << "Detected " << nBaffleEdges << " baffle edges out of " << ef.size()
                                          << " edges.\n";
                                label nBafflePoints = 0, nEdgeAttract = 0;
                                for (std::size_t i = 0; i < nPP; ++i)
                                    if (status[i]) {
                                        ++nBafflePoints;
                                        if (nearFeatureEdge(i, lp[i])) ++nEdgeAttract;
                                    }
                                if (!of13)
                                    std::cout << "Baffle points     : " << nBafflePoints
                                              << " of which attracted to :\n    feature point : 0\n    feature edge  : "
                                              << nEdgeAttract
                                              << "\n    rest          : " << nBafflePoints - nEdgeAttract << "\n\n";
                            }
                            // reverseAttractMeshPoints: each feature attractor
                            // pulls the nearest selected patch point.
                            {
                                std::vector<char> sel(nPP, 0);
                                label nFeats = 0;
                                for (std::size_t i = 0; i < nPP; ++i)
                                    if (rawCon[i].first >= 2) {
                                        sel[i] = 1;
                                        ++nFeats;
                                    }
                                std::cout << "Initially selected " << nFeats
                                          << (of13 ? " points out of " : " mesh points out of ") << nPP
                                          << " for reverse attraction.\n";
                                std::vector<char> grown = sel;
                                for (std::size_t f = 0; f < pp.faces.size(); ++f) {
                                    const label mf = pp.faces[f];
                                    bool any = false;
                                    for (label k = 0; k < mesh.faceSize(mf) && !any; ++k)
                                        any = sel[static_cast<std::size_t>(
                                            pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])])];
                                    if (any)
                                        for (label k = 0; k < mesh.faceSize(mf); ++k)
                                            grown[static_cast<std::size_t>(
                                                pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])])] = 1;
                                }
                                std::vector<label> attractPoints;
                                for (std::size_t i = 0; i < nPP; ++i)
                                    if (grown[i]) attractPoints.push_back(static_cast<label>(i));
                                std::cout << "Selected " << attractPoints.size()
                                          << (of13 ? " points out of " : " mesh points out of ") << nPP
                                          << " for reverse attraction.\n";
                                octree::Tree ppTree;
                                ppTree.build(
                                    treeDomain(lp), static_cast<label>(attractPoints.size()),
                                    [&](label k, const octree::Box& b) {
                                        return b.contains(
                                            lp[static_cast<std::size_t>(attractPoints[static_cast<std::size_t>(k)])]);
                                    });
                                auto nearestPP = [&](const Vec3& sample) {
                                    const label k = ppTree.findNearest(
                                        sample, 1e30,
                                        [&](const std::vector<label>& idx, const Vec3& smp, double& best, label& bi) {
                                            for (label q : idx) {
                                                const Vec3 dd = lp[static_cast<std::size_t>(
                                                                    attractPoints[static_cast<std::size_t>(q)])] -
                                                                smp;
                                                const double d = dotV(dd, dd);
                                                if (d < best) {
                                                    best = d;
                                                    bi = q;
                                                }
                                            }
                                        });
                                    return k == -1 ? label(-1) : attractPoints[static_cast<std::size_t>(k)];
                                };
                                std::fill(patchAttraction.begin(), patchAttraction.end(), Vec3{0, 0, 0});
                                std::fill(patchConstraints.begin(), patchConstraints.end(), PC{});
                                for (std::size_t ft = 0; ft < nFeat; ++ft)
                                    for (std::size_t e = 0; e < edgeAttractors[ft].size(); ++e)
                                        for (std::size_t k = 0; k < edgeAttractors[ft][e].size(); ++k) {
                                            const Vec3& featPt = edgeAttractors[ft][e][k];
                                            const label q = nearestPP(featPt);
                                            if (q == -1) continue;
                                            const std::size_t qi = static_cast<std::size_t>(q);
                                            const Vec3 attraction = featPt - lp[qi];
                                            if (patchConstraints[qi].first <= 1 ||
                                                dotV(attraction, attraction) <
                                                    dotV(patchAttraction[qi], patchAttraction[qi])) {
                                                patchAttraction[qi] = attraction;
                                                patchConstraints[qi] = edgeConstraints[ft][e][k];
                                            }
                                        }
                                for (std::size_t ft = 0; ft < nFeat; ++ft)
                                    for (std::size_t fp = 0; fp < pointAttractor[ft].size(); ++fp) {
                                        if (pointAttractor[ft][fp] == -1) continue;
                                        const Vec3& featPt = features[ft].pts[fp];
                                        const label q = nearestPP(featPt);
                                        if (q == -1) continue;
                                        const std::size_t qi = static_cast<std::size_t>(q);
                                        const Vec3 attraction = featPt - lp[qi];
                                        if (patchConstraints[qi].first <= 2 ||
                                            dotV(attraction, attraction) <
                                                dotV(patchAttraction[qi], patchAttraction[qi])) {
                                            patchAttraction[qi] = attraction;
                                            patchConstraints[qi] = pointConstraints[ft][fp];
                                        }
                                    }
                            }
                            // OpenFOAM 13 (avoidSnapProblems): releasePointsNextToMultiPatch
                            // with multi-region snapping.
                            if (of13 && multiRegionSnap) {
                                std::vector<char> isMulti(nPP, 0);
                                for (std::size_t i = 0; i < nPP; ++i)
                                    for (std::size_t k = 1; k < pfP[i].size(); ++k)
                                        if (pfP[i][k] != pfP[i][0]) {
                                            isMulti[i] = 1;
                                            break;
                                        }
                                for (std::size_t i = 0; i < nPP; ++i)
                                    if (isMulti[i] && patchConstraints[i].first <= 1 && rawCon[i].first > 1) {
                                        patchAttraction[i] = rawAttr[i];
                                        patchConstraints[i] = rawCon[i];
                                    }
                                label nChanged = 0;
                                for (std::size_t f = 0; f < pp.faces.size(); ++f) {
                                    const label mf = pp.faces[f];
                                    const label n = mesh.faceSize(mf);
                                    auto lpi = [&](label k) {
                                        return static_cast<std::size_t>(
                                            pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])]);
                                    };
                                    label nMulti = 0;
                                    for (label k = 0; k < n; ++k)
                                        if (isMulti[lpi(k)] && patchConstraints[lpi(k)].first > 1) ++nMulti;
                                    if (nMulti == 0) continue;
                                    for (label k = 0; k < n; ++k)
                                        if (!isMulti[lpi(k)] && patchConstraints[lpi(k)].first > 1) {
                                            patchAttraction[lpi(k)] = Vec3{0, 0, 0};
                                            patchConstraints[lpi(k)] = PC{};
                                            ++nChanged;
                                        }
                                }
                                std::cout << "Removing constraints near multi-patch points : changed " << nChanged
                                          << " points\n";
                            }
                            // stringFeatureEdges.
                            if (stringFeatures || of13) {
                                const std::vector<std::vector<label> > pNbrs = patchPointEdgeNbrs(mesh, pp);
                                for (;;) {
                                    label nChanged = 0;
                                    for (std::size_t i = 0; i < nPP; ++i) {
                                        if (patchConstraints[i].first != 2) continue;
                                        const Vec3& pt = lp[i];
                                        const Vec3 featVec = patchConstraints[i].second;
                                        bool hasPos = false, hasNeg = false;
                                        for (label nb : pNbrs[i]) {
                                            const std::size_t ni = static_cast<std::size_t>(nb);
                                            if (patchConstraints[ni].first > 1) {
                                                const Vec3 featPt = lp[ni] + patchAttraction[ni];
                                                if (dotV(featVec, featPt - pt) > 0)
                                                    hasPos = true;
                                                else
                                                    hasNeg = true;
                                            }
                                        }
                                        if (hasPos && hasNeg) continue;
                                        label bestPos = -1, bestNeg = -1;
                                        double minPos = fk::great(), minNeg = fk::great();
                                        for (label nb : pNbrs[i]) {
                                            const std::size_t ni = static_cast<std::size_t>(nb);
                                            if (!(patchConstraints[ni].first <= 1 && rawCon[ni].first > 1)) continue;
                                            const Vec3& nbrFeatVec = rawCon[i].second;
                                            if (!(std::abs(dotV(featVec, nbrFeatVec)) > featureCos)) continue;
                                            const double d2 = dotV(rawAttr[ni], rawAttr[ni]);
                                            const Vec3 featPt = lp[ni] + rawAttr[ni];
                                            if (dotV(featVec, featPt - pt) > 0) {
                                                if (!hasPos && d2 < minPos) {
                                                    minPos = d2;
                                                    bestPos = nb;
                                                }
                                            } else {
                                                if (!hasNeg && d2 < minNeg) {
                                                    minNeg = d2;
                                                    bestNeg = nb;
                                                }
                                            }
                                        }
                                        if (bestPos != -1) {
                                            patchAttraction[static_cast<std::size_t>(bestPos)] =
                                                0.5 * rawAttr[static_cast<std::size_t>(bestPos)];
                                            patchConstraints[static_cast<std::size_t>(bestPos)] =
                                                rawCon[static_cast<std::size_t>(bestPos)];
                                            ++nChanged;
                                        }
                                        if (bestNeg != -1) {
                                            patchAttraction[static_cast<std::size_t>(bestNeg)] =
                                                0.5 * rawAttr[static_cast<std::size_t>(bestNeg)];
                                            patchConstraints[static_cast<std::size_t>(bestNeg)] =
                                                rawCon[static_cast<std::size_t>(bestNeg)];
                                            ++nChanged;
                                        }
                                    }
                                    std::cout << "Stringing feature edges : changed " << nChanged << " points\n";
                                    if (nChanged == 0) break;
                                }
                            }
                            // OpenFOAM 13 (avoidSnapProblems): avoidDiagonalAttraction.
                            if (of13)
                                for (std::size_t f = 0; f < pp.faces.size(); ++f) {
                                    const label mf = pp.faces[f];
                                    const label n = mesh.faceSize(mf);
                                    if (n < 4) continue;
                                    auto lpi = [&](label k) {
                                        return static_cast<std::size_t>(
                                            pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])]);
                                    };
                                    // findDiagonalAttraction: exactly two
                                    // non-adjacent attracted points.
                                    label d0 = -1, d1 = -1;
                                    for (label k = 0; k < n; ++k) {
                                        if (patchConstraints[lpi(k)].first < 2) continue;
                                        if (d0 == -1) {
                                            d0 = k;
                                        } else if (d1 == -1) {
                                            if ((d0 + 1) % n == k || (k + 1) % n == d0) {
                                                d0 = d1 = -1;
                                                break;
                                            }
                                            d1 = k;
                                        } else {
                                            d0 = d1 = -1;
                                            break;
                                        }
                                    }
                                    if (d0 == -1 || d1 == -1) continue;
                                    const std::size_t i0 = lpi(d0), i1 = lpi(d1);
                                    const Vec3 mid =
                                        0.5 * ((lp[i0] + patchAttraction[i0]) + (lp[i1] + patchAttraction[i1]));
                                    const double cosAngle =
                                        std::abs(dotV(patchConstraints[i0].second, patchConstraints[i1].second));
                                    if (!(cosAngle > featureCos)) continue;
                                    // OpenFOAM 13 never lowers its minimum: the
                                    // last unattracted point wins.
                                    label minFp = -1;
                                    for (label k = 0; k < n; ++k)
                                        if (patchConstraints[lpi(k)].first <= 1 &&
                                            dotV(mid - lp[lpi(k)], mid - lp[lpi(k)]) < fk::great())
                                            minFp = k;
                                    if (minFp != -1) {
                                        const std::size_t mi = lpi(minFp);
                                        patchAttraction[mi] = mid - lp[mi];
                                        patchConstraints[mi] = patchConstraints[i0];
                                    }
                                }
                        }
                    }
                    // preventFaceSqueeze.
                    for (std::size_t f = 0; f < pp.faces.size(); ++f) {
                        const label mf = pp.faces[f];
                        const label n = mesh.faceSize(mf);
                        std::vector<Vec3> pts(static_cast<std::size_t>(n)), orig(static_cast<std::size_t>(n));
                        std::vector<label> lf(static_cast<std::size_t>(n)), idx(static_cast<std::size_t>(n));
                        label nCon = 0;
                        for (label k = 0; k < n; ++k) {
                            const std::size_t li =
                                static_cast<std::size_t>(pp.pointMap[static_cast<std::size_t>(mesh.face(mf)[k])]);
                            lf[static_cast<std::size_t>(k)] = static_cast<label>(li);
                            idx[static_cast<std::size_t>(k)] = k;
                            orig[static_cast<std::size_t>(k)] = lp[li];
                            if (patchConstraints[li].first > 1) {
                                pts[static_cast<std::size_t>(k)] = lp[li] + patchAttraction[li];
                                ++nCon;
                            } else {
                                pts[static_cast<std::size_t>(k)] = lp[li];
                            }
                        }
                        if (nCon != n) continue;
                        if (n == 3 && !of13) {
                            label maxFp = -1;
                            double maxS = -1;
                            for (label k = 0; k < n; ++k) {
                                const Vec3 dd =
                                    orig[static_cast<std::size_t>(k)] - orig[static_cast<std::size_t>((k + 1) % n)];
                                const double sq = dotV(dd, dd);
                                if (sq > maxS) {
                                    maxS = sq;
                                    maxFp = k;
                                }
                            }
                            if (maxFp != -1) {
                                const std::size_t li =
                                    static_cast<std::size_t>(lf[static_cast<std::size_t>((maxFp - 1 + n) % n)]);
                                patchAttraction[li] = nearestDisp[li];
                            }
                        } else {
                            const double oldArea = magV(ofFaceAreaNormal(orig, idx.data(), n));
                            const double newArea = magV(ofFaceAreaNormal(pts, idx.data(), n));
                            if (newArea < 0.1 * oldArea) {
                                label maxFp = -1;
                                double maxS = -1;
                                for (label k = 0; k < n; ++k) {
                                    const Vec3& a =
                                        patchAttraction[static_cast<std::size_t>(lf[static_cast<std::size_t>(k)])];
                                    if (dotV(a, a) > maxS) {
                                        maxS = dotV(a, a);
                                        maxFp = k;
                                    }
                                }
                                if (maxFp != -1)
                                    patchAttraction[static_cast<std::size_t>(lf[static_cast<std::size_t>(maxFp)])] *=
                                        0.5;
                            }
                        }
                    }
                    auto maxMagSqr = [&](const std::vector<Vec3>& v) {
                        Vec3 m = v.empty() ? Vec3{0, 0, 0} : v[0];
                        for (const Vec3& x : v)
                            if (dotV(x, x) >= dotV(m, m)) m = x;
                        return m;
                    };
                    const std::vector<char> isMasterPt = cpl.patchMasters(pp.meshPoints, pp.pointMap);
                    auto average = [&](const std::vector<Vec3>& v) {
                        Vec3 sum{0, 0, 0};
                        label n = 0;
                        for (std::size_t i = 0; i < v.size(); ++i)
                            if (isMasterPt[i]) {
                                sum += v[i];
                                ++n;
                            }
                        return n == 0 ? Vec3{1e300, 1e300, 1e300} : sum / static_cast<double>(n);
                    };
                    std::cout << (of13 ? "Attraction:\n     linear   : max:" : "Attraction:\n    linear   : max:")
                              << out.vec(maxMagSqr(patchDisp)) << " avg:" << out.vec(average(patchDisp))
                              << (of13 ? "\n     feature  : max:" : "\n    feature  : max:")
                              << out.vec(maxMagSqr(patchAttraction)) << " avg:" << out.vec(average(patchAttraction))
                              << "\n";
                    for (std::size_t i = 0; i < nPP; ++i)
                        if (patchConstraints[i].first > 1)
                            patchDisp[i] = (1.0 - featureAttract) * patchDisp[i] + featureAttract * patchAttraction[i];
                    {
                        label nPlanar = 0, nEdge = 0, nPoint = 0, nMaster = 0;
                        for (std::size_t i = 0; i < nPP; ++i) {
                            if (!isMasterPt[i]) continue;
                            ++nMaster;
                            const PC& c = patchConstraints[i];
                            if (c.first == 1)
                                ++nPlanar;
                            else if (c.first == 2)
                                ++nEdge;
                            else if (c.first == 3)
                                ++nPoint;
                        }
                        std::cout << (of13 ? "Feature analysis : total master points:"
                                           : "Feature analysis : total master points :")
                                  << nMaster << (of13 ? " attraction to :\n" : " of which attracted to :\n")
                                  << "    feature point   : " << nPoint << "\n    feature edge    : " << nEdge
                                  << "\n    nearest surface : " << nPlanar
                                  << "\n    rest            : " << nMaster - nPoint - nEdge - nPlanar << "\n\n";
                    }
                    if (featureAttract < 1 - 0.001) {
                        // Patch edges (PrimitivePatch order) and which are
                        // masters (meshRefinement::getMasterEdges: lowest
                        // patch edge of a coupled pair).
                        const std::vector<std::pair<label, label> > ppEdges = patchEdgesOrdered(mesh, pp);
                        std::vector<char> isPatchMasterEdge(ppEdges.size(), 1);
                        if (!cpl.empty()) {
                            std::unordered_map<std::uint64_t, std::size_t> edgeIndex;
                            for (std::size_t e = 0; e < ppEdges.size(); ++e)
                                edgeIndex[PointCoupling::key(
                                    pp.meshPoints[static_cast<std::size_t>(ppEdges[e].first)],
                                    pp.meshPoints[static_cast<std::size_t>(ppEdges[e].second)])] = e;
                            for (std::size_t e = 0; e < ppEdges.size(); ++e) {
                                const auto it = cpl.edgePartner.find(
                                    PointCoupling::key(pp.meshPoints[static_cast<std::size_t>(ppEdges[e].first)],
                                                       pp.meshPoints[static_cast<std::size_t>(ppEdges[e].second)]));
                                if (it == cpl.edgePartner.end()) continue;
                                const auto jt = edgeIndex.find(it->second);
                                if (jt != edgeIndex.end() && jt->second < e) isPatchMasterEdge[e] = 0;
                            }
                        }
                        // Per point its (edge, other end) in ascending edge order.
                        std::vector<std::vector<std::pair<std::size_t, label> > > pEdges(nPP);
                        for (std::size_t e = 0; e < ppEdges.size(); ++e) {
                            pEdges[static_cast<std::size_t>(ppEdges[e].first)].emplace_back(e, ppEdges[e].second);
                            pEdges[static_cast<std::size_t>(ppEdges[e].second)].emplace_back(e, ppEdges[e].first);
                        }
                        // PatchTools::pointNormals: coupled points sum the face
                        // normals of both sides.
                        std::vector<Vec3> pn = patchPointNormals(mesh, pp);
                        if (!cpl.empty()) {
                            std::vector<Vec3> fnU(pp.faces.size());
                            for (std::size_t f = 0; f < pp.faces.size(); ++f)
                                fnU[f] = ofNormalised(
                                    ofFaceAreaNormal(mesh.points, mesh.face(pp.faces[f]), mesh.faceSize(pp.faces[f])));
                            for (const auto& pr : cpl.pairs) {
                                const label a = pp.pointMap[static_cast<std::size_t>(pr.master)];
                                const label b = pp.pointMap[static_cast<std::size_t>(pr.slave)];
                                if (a < 0 && b < 0) continue;
                                Vec3 n{0, 0, 0};
                                if (a >= 0)
                                    for (label f : pp.pointFaces[static_cast<std::size_t>(a)])
                                        n += fnU[static_cast<std::size_t>(f)];
                                Vec3 ns{0, 0, 0};
                                if (b >= 0)
                                    for (label f : pp.pointFaces[static_cast<std::size_t>(b)])
                                        ns += cpl.toMaster(pr, fnU[static_cast<std::size_t>(f)]);
                                n += ns;
                                n /= magV(n) + 1e-300;
                                if (a >= 0) pn[static_cast<std::size_t>(a)] = n;
                                if (b >= 0) pn[static_cast<std::size_t>(b)] = cpl.toSlave(pr, n);
                            }
                        }
                        auto smooth = [&](std::vector<Vec3>& d) {
                            std::vector<Vec3> sum(nPP);
                            std::vector<label> cnt(nPP);
                            for (int it = 0; it < 20; ++it) {
                                for (std::size_t i = 0; i < nPP; ++i) {
                                    Vec3 acc{0, 0, 0};
                                    label nc = 0;
                                    const int ci = patchConstraints[i].first;
                                    if (ci <= 1)
                                        for (const auto& [e, nb] : pEdges[i])
                                            if (isPatchMasterEdge[e] &&
                                                patchConstraints[static_cast<std::size_t>(nb)].first >= ci) {
                                                acc += d[static_cast<std::size_t>(nb)];
                                                ++nc;
                                            }
                                    sum[i] = acc;
                                    cnt[i] = nc;
                                }
                                cpl.syncPatchVec(pp.pointMap, sum, plusEq, Vec3{0, 0, 0});
                                cpl.syncPatch(pp.pointMap, cnt, plusEq, label(0));
                                for (std::size_t i = 0; i < nPP; ++i)
                                    if (cnt[i] > 0) d[i] = 0.5 * (d[i] + sum[i] / static_cast<double>(cnt[i]));
                            }
                        };
                        std::vector<Vec3> smoothed = patchDisp, tang = patchDisp;
                        smooth(smoothed);
                        for (std::size_t i = 0; i < nPP; ++i) tang[i] -= dotV(pn[i], patchDisp[i]) * pn[i];
                        smooth(tang);
                        for (std::size_t i = 0; i < nPP; ++i) tang[i] += dotV(pn[i], patchDisp[i]) * pn[i];
                        for (std::size_t i = 0; i < nPP; ++i)
                            patchDisp[i] = (1.0 - featureAttract) * smoothed[i] + featureAttract * tang[i];
                    }
                    for (std::size_t i = 0; i < nPP; ++i) patchDisp[i] *= featureAttract;
                    cpl.syncPatchVec(pp.pointMap, patchDisp, minMagSqrEq, Vec3{1e15, 1e15, 1e15});
                }
                // outwardsDisplacement: only a check.
                {
                    std::vector<Vec3> fn(pp.faces.size());
                    for (std::size_t f = 0; f < pp.faces.size(); ++f)
                        fn[f] = ofNormalised(
                            ofFaceAreaNormal(mesh.points, mesh.face(pp.faces[f]), mesh.faceSize(pp.faces[f])));
                    for (std::size_t i = 0; i < nPP; ++i) {
                        const double m = magV(patchDisp[i]);
                        if (m <= fk::small()) continue;
                        const Vec3 dn = patchDisp[i] / m;
                        bool outwards = true;
                        for (label lf : pp.pointFaces[i])
                            if (dotV(fn[static_cast<std::size_t>(lf)], dn) < fk::small()) outwards = false;
                        if (!outwards) {
                            std::cout << "--> FOAM Warning : Displacement " << out.vec(patchDisp[i])
                                      << " at mesh point " << pp.meshPoints[i] << " coord " << out.vec(lp[i])
                                      << " points through the surrounding patch faces\n";
                            break;
                        }
                    }
                }
                // v2412 freezeExposedPoints: no motion of the "frozenPoints"
                // pointZone (hole-closure points).
                if (io::esiVersion() >= 2412 && !io::foundationDialect()) {
                    if (findZone(st.extras.faceZones, "frozenFaces") >= 0)
                        io::refuse(kTool, "a faceZone frozenFaces (v2412 frozen snap points)");
                    const label fz = findZone(st.extras.pointZones, "frozenPoints");
                    if (fz >= 0)
                        for (std::size_t i = 0; i < nPP; ++i)
                            if (st.pointZone[static_cast<std::size_t>(pp.meshPoints[i])] == fz)
                                patchDisp[i] = Vec3{0, 0, 0};
                }
                setDisplacement(patchDisp);

                // smoothDisplacement: edgeGamma from the edge distance to the
                // patch (PointEdgeWave of pointEdgePoint).
                std::cout << "Smoothing displacement ...\n";
                {
                    struct PE {
                        Vec3 o{1e300, 1e300, 1e300};
                        double d2 = fk::great();
                        bool valid() const { return o.x != 1e300 || o.y != 1e300 || o.z != 1e300; }
                        bool same(const PE& r) const {
                            return o.x == r.o.x && o.y == r.o.y && o.z == r.o.z && d2 == r.d2;
                        }
                        bool update(const Vec3& pt, const PE& w2) {
                            const Vec3 dv = pt - w2.o;
                            const double dist2 = dv.x * dv.x + dv.y * dv.y + dv.z * dv.z;
                            if (!valid()) {
                                d2 = dist2;
                                o = w2.o;
                                return true;
                            }
                            const double diff = d2 - dist2;
                            if (diff < 0) return false;
                            if ((diff < fk::small()) || ((d2 > fk::small()) && (diff / d2 < 0.01))) return false;
                            d2 = dist2;
                            o = w2.o;
                            return true;
                        }
                    };
                    std::vector<PE> pInfo(static_cast<std::size_t>(nP)), eInfo(edges.size());
                    std::vector<char> chP(static_cast<std::size_t>(nP), 0), chE(edges.size(), 0);
                    std::vector<label> changedP, changedE;
                    for (std::size_t i = 0; i < nPP; ++i) {
                        const label q = pp.meshPoints[i];
                        pInfo[static_cast<std::size_t>(q)].o = lp[i];
                        pInfo[static_cast<std::size_t>(q)].d2 = 0;
                        chP[static_cast<std::size_t>(q)] = 1;
                        changedP.push_back(q);
                    }
                    // PointEdgeWave::handleCyclicPatches: each cyclic half
                    // takes the changed points of its partner (moved by its
                    // own transform), in the order of its patch points.
                    std::vector<label> cycOrder;
                    for (const auto& [ca, cb] : cycPairs) {
                        cycOrder.push_back(ca);
                        cycOrder.push_back(cb);
                    }
                    std::sort(cycOrder.begin(), cycOrder.end());
                    auto handleCyclic = [&]() {
                        if (cycOrder.empty()) return;
                        const MeshGeometry gw = computeGeometry(mesh);
                        for (const label P : cycOrder) {
                            const Patch& pt = mesh.patches[static_cast<std::size_t>(P)];
                            const CycTransform t = cyclicTransform(gw, static_cast<std::size_t>(P));
                            std::vector<label> localPts;
                            {
                                std::unordered_set<label> seen;
                                for (label f = pt.start; f < pt.start + pt.size; ++f)
                                    for (label k = 0; k < mesh.faceSize(f); ++k)
                                        if (seen.insert(mesh.face(f)[k]).second) localPts.push_back(mesh.face(f)[k]);
                            }
                            std::vector<std::pair<label, PE> > recv;
                            for (const label x : localPts) {
                                const label y = cpl.partner[static_cast<std::size_t>(x)];
                                if (y < 0 || !chP[static_cast<std::size_t>(y)]) continue;
                                PE info = pInfo[static_cast<std::size_t>(y)];
                                const Vec3& py = mesh.points[static_cast<std::size_t>(y)];
                                const Vec3& px = mesh.points[static_cast<std::size_t>(x)];
                                const Vec3 o1{info.o.x - py.x, info.o.y - py.y, info.o.z - py.z};
                                const Vec3 o2{t.T[0] * o1.x + t.T[1] * o1.y + t.T[2] * o1.z,
                                              t.T[3] * o1.x + t.T[4] * o1.y + t.T[5] * o1.z,
                                              t.T[6] * o1.x + t.T[7] * o1.y + t.T[8] * o1.z};
                                info.o = Vec3{o2.x + px.x, o2.y + px.y, o2.z + px.z};
                                recv.emplace_back(x, info);
                            }
                            for (const auto& [x, info] : recv) {
                                PE& pi = pInfo[static_cast<std::size_t>(x)];
                                if (pi.same(info)) continue;
                                if (pi.update(mesh.points[static_cast<std::size_t>(x)], info) &&
                                    !chP[static_cast<std::size_t>(x)]) {
                                    chP[static_cast<std::size_t>(x)] = 1;
                                    changedP.push_back(x);
                                }
                            }
                        }
                    };
                    handleCyclic();
                    for (label iter = 0; iter < nP; ++iter) {
                        for (label q : changedP) {
                            const PE info = pInfo[static_cast<std::size_t>(q)];
                            for (label e : pointEdges[static_cast<std::size_t>(q)]) {
                                PE& ei = eInfo[static_cast<std::size_t>(e)];
                                if (ei.same(info)) continue;
                                const auto [a, b] = edges[static_cast<std::size_t>(e)];
                                const Vec3 c = 0.5 * (mesh.points[static_cast<std::size_t>(a)] +
                                                      mesh.points[static_cast<std::size_t>(b)]);
                                if (ei.update(c, info) && !chE[static_cast<std::size_t>(e)]) {
                                    chE[static_cast<std::size_t>(e)] = 1;
                                    changedE.push_back(e);
                                }
                            }
                            chP[static_cast<std::size_t>(q)] = 0;
                        }
                        changedP.clear();
                        if (changedE.empty()) break;
                        for (label e : changedE) {
                            const PE info = eInfo[static_cast<std::size_t>(e)];
                            const auto [a, b] = edges[static_cast<std::size_t>(e)];
                            for (label q : {a, b}) {
                                PE& pi = pInfo[static_cast<std::size_t>(q)];
                                if (pi.same(info)) continue;
                                if (pi.update(mesh.points[static_cast<std::size_t>(q)], info) &&
                                    !chP[static_cast<std::size_t>(q)]) {
                                    chP[static_cast<std::size_t>(q)] = 1;
                                    changedP.push_back(q);
                                }
                            }
                            chE[static_cast<std::size_t>(e)] = 0;
                        }
                        changedE.clear();
                        handleCyclic();
                        if (changedP.empty()) break;
                    }
                    std::vector<double> edgeGamma(edges.size());
                    for (std::size_t e = 0; e < edges.size(); ++e)
                        edgeGamma[e] = 1.0 / (std::sqrt(eInfo[e].d2) + fk::small());
                    for (label iter = 0; iter < nSmoothDispl; ++iter) {
                        if (iter % 10 == 0) std::cout << "Iteration " << iter << "\n";
                        const std::vector<Vec3> oldDisp = disp;
                        const std::vector<Vec3> a = avgVector(oldDisp, edgeGamma);
                        for (label q = 0; q < nP; ++q)
                            if (isInternal[static_cast<std::size_t>(q)])
                                disp[static_cast<std::size_t>(q)] =
                                    0.5 * oldDisp[static_cast<std::size_t>(q)] + 0.5 * a[static_cast<std::size_t>(q)];
                        slipPatches(disp, true);
                    }
                }
                std::cout << "Displacement smoothed in = " << timer.increment() << " s\n\n\n";
                std::cout << "Moving mesh ...\n";
                const bool meshOk = scaleLoop(allFaces, nInitErrors, "Iteration ");
                std::cout << "Moved mesh in = " << timer.increment() << " s\n\n\n";
                if (!meshOk) {
                    std::cerr << "--> FOAM Warning : \n";
                    if (of13)
                        std::cout << "    From function void Foam::snappySnapDriver::doSnap(const Foam::dictionary&, "
                                     "const Foam::dictionary&, Foam::scalar, Foam::scalar, const "
                                     "Foam::snapParameters&)\n    in file snappyHexMeshDriver/snappySnapDriver.C at "
                                     "line 2729\n";
                    else if (io::v2412Dialect())
                        std::cout << "    From void Foam::snappySnapDriver::doSnap(const Foam::dictionary&, const "
                                     "Foam::dictionary&, Foam::meshRefinement::FaceMergeType, Foam::scalar, "
                                     "Foam::scalar, const Foam::snapParameters&)\n    in file "
                                     "snappyHexMeshDriver/snappySnapDriver.C at line 3446\n";
                    std::cout << "    Did not successfully snap mesh. Continuing to snap to resolve easy\n"
                                 "    surfaces but the resulting mesh will not satisfy your quality constraints\n\n";
                }
                correct();
            }  // morph iterations

            // meshRefinement::mergeZoneBaffles: the faceZone baffles become
            // internal faces again.
            {
                const auto couples = zoneBaffles();
                if (of13 && !couples.empty())
                    std::cout << "Converting " << couples.size() << " baffles back into zoned faces ...\n";
                if (!couples.empty()) mergeBaffles(couples);
                if (of13 && !couples.empty()) std::cout << "Converted baffles in = " << timer.increment() << " s\n\n\n";
            }

            // repatchToSurface (faceZone faces keep their patch).
            std::cout << "Repatching faces according to nearest surface ...\n";
            {
                const SnapPatch rp = makeSnapPatch(mesh, adaptFaces());
                const std::vector<double> sd = calcSnapDistance(rp);
                const MeshGeometry g = computeGeometry(mesh);
                std::vector<label> ownPatch(static_cast<std::size_t>(mesh.nFaces()), -1);
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                    for (label i = 0; i < mesh.patches[pi].size; ++i)
                        ownPatch[static_cast<std::size_t>(mesh.patches[pi].start + i)] = static_cast<label>(pi);
                label nChanged = 0;
                for (std::size_t i = 0; i < rp.faces.size(); ++i) {
                    const label f = rp.faces[i];
                    double fsd = -1e15;
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        fsd = std::max(
                            fsd, sd[static_cast<std::size_t>(rp.pointMap[static_cast<std::size_t>(mesh.face(f)[k])])]);
                    double minDistSqr = fsd * fsd;
                    const Vec3& fc = g.faceCentres[static_cast<std::size_t>(f)];
                    label hitSurf = -1, hitReg = -1;
                    for (const label si : unzonedSurfaces) {
                        const Shape& sh = shapes[static_cast<std::size_t>(surfaces[static_cast<std::size_t>(si)].geom)];
                        const LineHit nh = nearestOnShape(sh, fc, minDistSqr);
                        if (nh.hit) {
                            minDistSqr = dotV(nh.p - fc, nh.p - fc);
                            hitSurf = si;
                            hitReg = hitRegion(sh, nh);
                        }
                    }
                    if (hitSurf == -1 || st.faceZone[static_cast<std::size_t>(f)] != -1) continue;
                    const label closest = globalToPatch[static_cast<std::size_t>(
                        surfaces[static_cast<std::size_t>(hitSurf)].firstRegion + hitReg)];
                    if (closest != ownPatch[static_cast<std::size_t>(f)]) {
                        ownPatch[static_cast<std::size_t>(f)] = closest;
                        ++nChanged;
                    }
                }
                std::cout << "Repatched " << nChanged << " faces in = " << timer.increment() << " s\n\n\n";
                createBaffles(ownPatch, ownPatch);
            }
            {
                // getInternalOrBaffleDuplicateFace: baffle pairs of the
                // internal and baffle faceZones are not merged.
                std::vector<char> preserve(static_cast<std::size_t>(mesh.nFaces()), 0);
                for (const auto& pr : duplicateFaces(mesh)) {
                    const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                    if (z0 != -1 && zoneFaceType[static_cast<std::size_t>(z0)] != "boundary" &&
                        z0 == st.faceZone[static_cast<std::size_t>(pr.second)])
                        preserve[static_cast<std::size_t>(pr.first)] = preserve[static_cast<std::size_t>(pr.second)] =
                            1;
                }
                if (mergePatchFacesOn) mergeFacesAndEdges(featureCos, false, &preserve);
            }
            return false;
        };
        // ---- Layer addition (snappyLayerDriver::doLayers).
        auto doLayers = [&]() {
            std::vector<std::string> patchNames;
            std::vector<std::vector<std::string> > patchGroups;
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                patchNames.push_back(mesh.patches[pi].name);
                patchGroups.push_back(pi < st.extras.patches.size() ? st.extras.patches[pi].groups
                                                                    : std::vector<std::string>{});
            }
            const LayerParameters lp =
                readLayerParameters(layerDict, patchNames, patchGroups,
                                    fs::absolute(dictFile).lexically_normal().string() + ".addLayersControls");
            if (!overwrite) timeValue += control.deltaT;
            std::cout << "\nShrinking and layer addition phase\n----------------------------------\n\n";
            std::cout << "Using mesh parameters " << foamDictionaryBlock(motionDict, out.precision) << "\n\n";
            if (mergePatchFacesOn) {
                // snappyLayerDriver::mergePatchFacesUndo: no duplicate
                // (baffle) face is merged.
                const double planarAngle = lp.mergePatchFacesAngle;
                const double minCos = std::cos(planarAngle * 3.14159265358979323846 / 180.0);
                const double concaveCos = std::cos(lp.concaveAngle * 3.14159265358979323846 / 180.0);
                std::cout << "\nMerging all faces of a cell\n---------------------------\n"
                          << "    - which are on the same patch\n"
                          << "    - which make an angle < " << out.num(planarAngle)
                          << (of13 ? " degrees\n      (cos:" : " degrees (cos:") << out.num(minCos) << ")\n"
                          << "    - as long as the resulting face doesn't become concave by more than "
                          << out.num(lp.concaveAngle) << " degrees\n"
                          << "      (0=straight, 180=fully concave)\n\n";
                std::vector<char> preserve(static_cast<std::size_t>(mesh.nFaces()), 0);
                for (const auto& pr : duplicateFaces(mesh))
                    preserve[static_cast<std::size_t>(pr.first)] = preserve[static_cast<std::size_t>(pr.second)] = 1;
                mergeFacesAndEdges(minCos, false, &preserve, false, concaveCos, of13 ? &lp.mergeFaces : nullptr);
            }
            // Patches that get layers (coupled patches are refused earlier).
            const std::vector<label>& numLayers = lp.numLayers;
            label nFacesWithLayers = 0;
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                if (numLayers[pi] > 0) nFacesWithLayers += mesh.patches[pi].size;
            // OpenFOAM 13 counts the patch faces only: the zone faces are
            // internal faces again after the snap.
            label nZoneFacesWithLayers = 0;
            for (std::size_t z = 0; z < zoneMasterPatch.size(); ++z) {
                // (OpenFOAM 13: only internal zone faces become baffles.)
                label nz = 0;
                const std::size_t nCount = of13 ? static_cast<std::size_t>(mesh.nInternalFaces()) : st.faceZone.size();
                for (std::size_t f = 0; f < nCount; ++f)
                    if (st.faceZone[f] == static_cast<label>(z)) ++nz;
                const label mpi = zoneMasterPatch[z], spi = zoneSlavePatch[z];
                if (mpi >= 0 && numLayers[static_cast<std::size_t>(mpi)] > 0) nZoneFacesWithLayers += nz;
                if (spi >= 0 && numLayers[static_cast<std::size_t>(spi)] > 0) nZoneFacesWithLayers += nz;
            }
            if (!of13) nFacesWithLayers += nZoneFacesWithLayers;
            if (of13 && nFacesWithLayers > 0 && nZoneFacesWithLayers > 0)
                io::refuse(kTool, "OpenFOAM 13 layers on faceZone faces");
            if (nFacesWithLayers == 0) {
                std::cout << "\nNo layers to generate ...\n";
                return;
            }
            // ---- snappyLayerDriver::doLayers (continued).
            for (const Patch& pt : mesh.patches) {
                if (pt.type == "wedge") io::refuse(kTool, "layers on meshes with " + pt.type + " patches");
            }
            const bool motionShrinker = lp.meshShrinker == "displacementMotionSolver";
            if (lp.meshShrinker != "displacementMedialAxis" && !motionShrinker)
                io::refuse(kTool, "meshShrinker " + lp.meshShrinker);
            // displacementMotionSolver: the motion solver and its diffusivity
            // (uniform, inverseDistance, optionally quadratic).
            std::vector<std::string> diffusionTypes;
            const io::Dictionary* shrinkCoeffs = nullptr;
            bool shrinkSmoothing = false;
            if (motionShrinker) {
                const std::string solver = layerDict.get<std::string>("solver");
                if (solver != "displacementLaplacian" && solver != "displacementPointSmoothing")
                    io::refuse(kTool, "meshShrinker displacementMotionSolver with solver " + solver +
                                          " (displacementLaplacian and displacementPointSmoothing are supported)");
                shrinkSmoothing = solver == "displacementPointSmoothing";
                shrinkCoeffs = &layerDict.subDict(solver + "Coeffs");
                if (shrinkSmoothing) {
                    if (shrinkCoeffs->get<std::string>("pointSmoother") != "laplacian")
                        io::refuse(kTool, "displacementPointSmoothing pointSmoother " +
                                              shrinkCoeffs->get<std::string>("pointSmoother") +
                                              " (laplacian is supported)");
                    if (shrinkCoeffs->found("relaxationFactors"))
                        io::refuse(kTool, "displacementPointSmoothing relaxationFactors");
                    if (!shrinkCoeffs->getOrDefault<bool>("moveInternalFaces", true))
                        io::refuse(kTool, "displacementPointSmoothing moveInternalFaces false");
                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                        const std::string& t = mesh.patches[pi].type;
                        if (mesh.patches[pi].size > 0 && t != "wall" && t != "patch")
                            io::refuse(kTool, "displacementPointSmoothing layer shrinker with a " + t + " patch");
                    }
                }
                for (const char* k : {"fvOptions", "frozenPointsZone", "cellZone", "cellSet"})
                    if (shrinkCoeffs->found(k) || layerDict.found(k))
                        io::refuse(kTool, std::string("displacementMotionSolver with ") + k);
                const io::TokenList& t = shrinkSmoothing ? io::TokenList{} : shrinkCoeffs->lookupStream("diffusivity");
                for (const io::Token& tok : t) {
                    if (tok.isPunct('(')) break;
                    if (!tok.isWord()) io::refuse(kTool, "displacementLaplacian diffusivity " + io::toString(t));
                    const std::string w = tok.text;
                    if (w != "uniform" && w != "quadratic" && w != "inverseDistance")
                        io::refuse(kTool, "displacementLaplacian diffusivity " + w +
                                              " (uniform, inverseDistance and quadratic are supported)");
                    diffusionTypes.push_back(w);
                    if (w != "quadratic") break;
                }
                if (fs::exists(root / io::timeName(control.startTime, control) / "cellDisplacement"))
                    io::refuse(kTool, "displacementMotionSolver with a cellDisplacement field in the start time");
            }
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                if (numLayers[pi] == 0) io::refuse(kTool, "nSurfaceLayers 0 on a patch (fixed points)");
            std::vector<label> patchIDs;
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                if (numLayers[pi] > 0) patchIDs.push_back(static_cast<label>(pi));
            auto patchFaces = [&]() {
                std::vector<label> fs;
                for (label pi : patchIDs) {
                    const Patch& pt = mesh.patches[static_cast<std::size_t>(pi)];
                    for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                }
                return fs;
            };
            // Merged dictionary lookups (meshQualityControls entries win).
            auto lookupDict = [&](const char* key) -> const io::Dictionary& {
                if (motionDict.found(key)) return motionDict;
                return layerDict;
            };

            // checkMeshManifold
            std::cout << "\nChecking mesh manifoldness ...\n";
            {
                std::vector<label> bf;
                for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) bf.push_back(f);
                const MeshEdges meAll = meshEdgesOf(mesh);
                const LayerPatch bp = makeLayerPatch(mesh, bf, meAll);
                bool nonManif = false;
                for (const auto& ef : bp.edgeFaces)
                    if (ef.size() > 2) nonManif = true;
                // PrimitivePatch::checkPointManifold: the faces of a point
                // connect through the point's edges.
                for (std::size_t q = 0; q < bp.nPoints() && !nonManif; ++q) {
                    const auto& pf = bp.pointFaces[q];
                    std::set<label> seen{pf[0]};
                    std::vector<label> stack{pf[0]};
                    while (!stack.empty()) {
                        const label f = stack.back();
                        stack.pop_back();
                        for (label e : bp.faceEdges[static_cast<std::size_t>(f)]) {
                            const auto& ed = bp.edges[static_cast<std::size_t>(e)];
                            if (ed[0] != static_cast<label>(q) && ed[1] != static_cast<label>(q)) continue;
                            for (label g : bp.edgeFaces[static_cast<std::size_t>(e)])
                                if (seen.insert(g).second) stack.push_back(g);
                        }
                    }
                    if (seen.size() != pf.size()) nonManif = true;
                }
                if (nonManif)
                    std::cout << "Outside of mesh is multiply connected across edges or points.\n"
                                 "This is not a fatal error but might cause some unexpected behaviour.\n\n";
                std::cout << "\n";
            }
            std::cout << "Checking initial mesh ...\n";
            label nInitErrors = 0;
            {
                const MeshGeometry g = computeGeometry(mesh);
                std::vector<label> all(static_cast<std::size_t>(mesh.nFaces()));
                std::iota(all.begin(), all.end(), 0);
                std::vector<char> wrong;
                std::string log;
                nInitErrors = quality::checkMesh(mesh, g, quality::cellFaces(mesh), qc, all, {}, wrong, log);
                std::cout << log;
                std::cout << "Detected " << nInitErrors
                          << " illegal faces (concave, zero area or negative cell pyramid volume)\n";
            }
            // addLayers: every faceZone becomes baffles (createZoneBaffles).
            // (OpenFOAM 13 carries the mesh's own faceZones unbaffled.)
            auto zoneHasPatches = [&](std::size_t z) { return z < zoneMasterPatch.size() && zoneMasterPatch[z] != -1; };
            for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z)
                if (!of13 && !zoneHasPatches(z))
                    io::refuse(kTool, "layers on meshes with faceZones that have no patches (" +
                                          st.extras.faceZones[z].name + ")");
            zoneFaceType.resize(st.extras.faceZones.size(), "internal");
            // Type baffle stays two boundary patches (not merged back, not
            // checked across); ported when neither side gets layers.
            for (std::size_t z = 0; z < zoneFaceType.size(); ++z) {
                const std::string& t = zoneFaceType[z];
                const bool layered =
                    numLayers[static_cast<std::size_t>(zoneMasterPatch[z])] > 0 ||
                    (zoneSlavePatch[z] >= 0 && numLayers[static_cast<std::size_t>(zoneSlavePatch[z])] > 0);
                if (t != "internal" && !(t == "baffle" && !layered))
                    io::refuse(kTool, "layers on meshes with faceZones of type " + t +
                                          (t == "baffle" ? " that get layers" : ""));
            }
            if (engineOn) {
                fixedCellLevel = hexPtr->cellLevel();
                fixedPointLevel = hexPtr->pointLevel();
                engineOn = false;
            }
            createAllZoneBaffles();
            // The baffle pairs (owner side face, other side face) of the
            // faceZones of type internal (type baffle stay baffles).
            std::vector<std::pair<label, label> > baffles;
            for (const auto& pr : duplicateFaces(mesh)) {
                const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                if (z0 != -1 && zoneFaceType[static_cast<std::size_t>(z0)] == "internal" &&
                    z0 == st.faceZone[static_cast<std::size_t>(pr.second)])
                    baffles.push_back(pr);
            }
            // dupNonManifoldBoundaryPoints (no faceZones of type boundary).
            if (!of13) std::cout << "Duplicating 0 points on faceZones of type boundary\n";
            // Layers on one side of a faceZone only freeze the other side.
            std::vector<char> nonDupZone(st.extras.faceZones.size(), 0);
            for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z) {
                if (!zoneHasPatches(z)) continue;
                const bool m = numLayers[static_cast<std::size_t>(zoneMasterPatch[z])] > 0;
                const bool sl = numLayers[static_cast<std::size_t>(zoneSlavePatch[z])] > 0;
                if (m != sl && !of13)  // (OpenFOAM 13 has no rule for this)
                    io::refuse(kTool, "layers on one side of a faceZone only");
                nonDupZone[z] = !m;
            }
            // Duplicate the layer patch points that are not manifold
            // (localPointRegion), remembering the copies to merge them back.
            std::vector<label> pointToMaster;
            if (!of13) {  // OpenFOAM 13 duplicates no points
                const MeshEdges me0 = meshEdgesOf(mesh);
                const LayerPatch pp0 = makeLayerPatch(mesh, patchFaces(), me0);
                std::vector<label> nl(pp0.nPoints(), 0);
                setNumLayers(mesh, numLayers, patchIDs, pp0, nl);
                std::vector<char> cand(static_cast<std::size_t>(mesh.nPoints()), 0);
                for (label q : pp0.meshPoints) cand[static_cast<std::size_t>(q)] = 1;
                // Baffles of faceZones without layers stay connected.
                std::vector<std::pair<label, label> > nonDup;
                for (const auto& pr : duplicateFaces(mesh)) {
                    const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                    if (z0 != -1 && nonDupZone[static_cast<std::size_t>(z0)] &&
                        z0 == st.faceZone[static_cast<std::size_t>(pr.second)])
                        nonDup.push_back(pr);
                }
                std::vector<label> rfm;
                dupNonManifoldPoints(&cand, &pointToMaster, &rfm, &nonDup);
                if (!rfm.empty())
                    for (auto& [a, b] : baffles) {
                        a = rfm[static_cast<std::size_t>(a)];
                        b = rfm[static_cast<std::size_t>(b)];
                    }
            }

            // The mover checks across the baffles still sharing points
            // (subsetBaffles of findDuplicateFacePairs, internal zones).
            std::vector<std::pair<label, label> > moverBaffles;
            for (const auto& pr : duplicateFaces(mesh)) {
                const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                if (z0 != -1 && zoneFaceType[static_cast<std::size_t>(z0)] == "internal" &&
                    z0 == st.faceZone[static_cast<std::size_t>(pr.second)])
                    moverBaffles.push_back(pr);
            }
            MeshEdges me = meshEdgesOf(mesh);
            // Rotational cyclic coupling of the mesh layers are added to.
            PointCoupling layerCpl = makeWaveCoupling();
            me.cpl = &layerCpl;
            LayerPatch pp = makeLayerPatch(mesh, patchFaces(), me);
            const std::size_t nPP = pp.nPoints();
            // Layers on faces that reach a cyclic pair would extrude coupled
            // points (addPatchCellLayer across the coupling): not ported.
            for (label q : pp.meshPoints)
                if (layerCpl.partner[static_cast<std::size_t>(q)] >= 0)
                    io::refuse(kTool, "layers on patches that touch cyclic patches");
            // globalEdgeFaces (serial): the mesh faces of each patch edge.
            std::vector<std::vector<label> > edgeGlobalFaces(pp.edges.size());
            for (std::size_t e = 0; e < pp.edges.size(); ++e)
                for (label f : pp.edgeFaces[e]) edgeGlobalFaces[e].push_back(pp.faces[static_cast<std::size_t>(f)]);
            // determineSidePatches (addPatchCellLayer::calcExtrudeInfo).
            std::vector<label> edgePatchID(pp.edges.size(), -1), inflateFaceID(pp.edges.size(), -1);
            std::vector<label> edgeZoneID(pp.edges.size(), -1);
            std::vector<char> edgeFlip(pp.edges.size(), 0);
            // OpenFOAM 13 (addPatchCellLayer ppEdgeFaceZones): a side face
            // joins the faceZones of the other faces on its edge; not ported.
            std::vector<char> of13EdgeZoned(pp.edges.size(), 0);
            {
                std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                    for (label i = 0; i < mesh.patches[pi].size; ++i)
                        facePatch[static_cast<std::size_t>(mesh.patches[pi].start + i)] = static_cast<label>(pi);
                std::vector<std::vector<label> > pointFacesM(static_cast<std::size_t>(mesh.nPoints()));
                for (label f = 0; f < mesh.nFaces(); ++f)
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        pointFacesM[static_cast<std::size_t>(mesh.face(f)[k])].push_back(f);
                auto edgeFacesOf = [&](label a, label b) {
                    std::vector<label> out;
                    const auto& fa = pointFacesM[static_cast<std::size_t>(a)];
                    for (label f : fa) {
                        const label n = mesh.faceSize(f);
                        for (label k = 0; k < n; ++k) {
                            const label p = mesh.face(f)[k], q = mesh.face(f)[(k + 1) % n];
                            if ((p == a && q == b) || (p == b && q == a)) {
                                out.push_back(f);
                                break;
                            }
                        }
                    }
                    return out;
                };
                for (std::size_t e = 0; e < pp.edges.size(); ++e) {
                    const label a = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])];
                    const label b = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])];
                    const std::vector<label> meshFaces = edgeFacesOf(a, b);
                    std::set<label> ppFaces;
                    for (label f : pp.edgeFaces[e]) ppFaces.insert(pp.faces[static_cast<std::size_t>(f)]);
                    const bool twoFaces = pp.edgeFaces[e].size() == 2;
                    for (label f : meshFaces) {
                        if (ppFaces.count(f)) continue;
                        if (of13 &&
                            (st.faceZone[static_cast<std::size_t>(f)] != -1 ||
                             (!st.faceZoneExtra.empty() && !st.faceZoneExtra[static_cast<std::size_t>(f)].empty())))
                            of13EdgeZoned[e] = 1;
                        const bool internal = f < mesh.nInternalFaces();
                        if (internal && !twoFaces) continue;  // useInternalFaces only for 2-face edges
                        // setFaceProps: patch and zone (flip corrected
                        // for the patch edge direction in the face).
                        const label patchI = facePatch[static_cast<std::size_t>(f)];
                        const label zoneI = st.faceZone[static_cast<std::size_t>(f)];
                        if (patchI != -1 || zoneI != -1) {
                            inflateFaceID[e] = f;
                            if (!twoFaces) edgePatchID[e] = patchI;
                            edgeZoneID[e] = zoneI;
                            if (zoneI != -1) {
                                bool flip = st.faceFlip[static_cast<std::size_t>(f)] != 0;
                                const label n = mesh.faceSize(f);
                                const label* v = mesh.face(f);
                                for (label k = 0; k < n; ++k) {
                                    const label pv = v[k], qv = v[(k + 1) % n];
                                    if (pv == a && qv == b) break;
                                    if (pv == b && qv == a) {
                                        flip = !flip;
                                        break;
                                    }
                                }
                                edgeFlip[e] = flip;
                            }
                            break;
                        }
                    }
                }
                for (std::size_t e = 0; e < pp.edges.size(); ++e)
                    if (pp.edgeFaces[e].size() == 1 && edgePatchID[e] == -1)
                        io::refuse(kTool, "a layer patch edge without a side patch");
            }
            // (v2412: under the first outer iteration, after the layer
            // thickness table.)
            if (!io::v2412Dialect())
                std::cout << "\nAdding in total 0 inter-processor patches to handle extrusion of non-manifold "
                             "processor boundaries.\n";

            // OpenFOAM 13 starts from vector::one (v1912: GREAT).
            std::vector<Vec3> patchDisp(nPP, of13 ? Vec3{1, 1, 1} : Vec3{1e15, 1e15, 1e15});
            std::vector<label> patchNLayers(nPP, 0);
            std::vector<int> status(nPP, EXTRUDE);
            const label nIdealTotAddedCells = setNumLayers(mesh, numLayers, patchIDs, pp, patchNLayers);
            if (!of13) handleNonStringConnected(mesh, pp, patchDisp, patchNLayers, status);
            handleNonManifolds(pp, edgeGlobalFaces, patchDisp, patchNLayers, status);
            handleFeatureAngle(pp, lp.featureAngle, out, patchDisp, patchNLayers, status);
            const double edge0Len = double(hexPtr->level0Edge());
            if (lp.relativeSizes) {
                const MeshGeometry g = computeGeometry(mesh);
                handleWarpedFaces(mesh, pp, lp.maxFaceThicknessRatio, edge0Len, curCellLevel(), g.faceCentres, out,
                                  patchDisp, patchNLayers, status);
            }
            for (label i = 0; i < lp.nGrow; ++i) growNoExtrusion(pp, patchDisp, patchNLayers, status);

            // calculateLayerThickness
            std::vector<double> thickness(nPP), minThickness(nPP), expansionRatio(nPP);
            {
                std::vector<double> first(nPP, 1e15), fin(nPP, 1e15), total(nPP, 1e15), expR(nPP, 1e15);
                std::fill(minThickness.begin(), minThickness.end(), 1e15);
                std::vector<std::vector<label> > patchMeshPoints(mesh.patches.size());
                for (label pi : patchIDs) {
                    const Patch& pt = mesh.patches[static_cast<std::size_t>(pi)];
                    std::vector<label> fs;
                    for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                    patchMeshPoints[static_cast<std::size_t>(pi)] = makeSnapPatch(mesh, fs).meshPoints;
                    const std::size_t k = static_cast<std::size_t>(pi);
                    for (label q : patchMeshPoints[k]) {
                        const std::size_t i = static_cast<std::size_t>(pp.pointMap[static_cast<std::size_t>(q)]);
                        first[i] = std::min(first[i], lp.firstLayerThickness[k]);
                        fin[i] = std::min(fin[i], lp.finalLayerThickness[k]);
                        total[i] = std::min(total[i], lp.thickness[k]);
                        expR[i] = std::min(expR[i], lp.expansionRatio[k]);
                        minThickness[i] = std::min(minThickness[i], lp.minThickness[k]);
                    }
                }
                if (lp.relativeSizes) {
                    for (double v : lp.minThickness)
                        if (v < 0 || v > 2)
                            fatal(
                                "Thickness should be factor of local undistorted cell size. Valid values are [0..2].");
                    std::vector<label> maxPointLevel(nPP, std::numeric_limits<int32_t>::min());
                    const auto& cl = curCellLevel();
                    for (std::size_t f = 0; f < pp.size(); ++f) {
                        const label ownLevel =
                            cl[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(pp.faces[f])])];
                        for (label v : pp.localFaces[f])
                            maxPointLevel[static_cast<std::size_t>(v)] =
                                std::max(maxPointLevel[static_cast<std::size_t>(v)], ownLevel);
                    }
                    for (std::size_t i = 0; i < nPP; ++i) {
                        const double edgeLen = edge0Len / double(1 << maxPointLevel[i]);
                        first[i] *= edgeLen;
                        fin[i] *= edgeLen;
                        total[i] *= edgeLen;
                        minThickness[i] *= edgeLen;
                    }
                }
                for (std::size_t i = 0; i < nPP; ++i) {
                    thickness[i] = lp.layerThickness(patchNLayers[i], first[i], fin[i], total[i], expR[i]);
                    expansionRatio[i] = lp.layerExpansionRatio(patchNLayers[i], first[i], fin[i], total[i], expR[i]);
                }
                std::size_t maxLen = 0;
                for (label pi : patchIDs)
                    maxLen = std::max(maxLen, mesh.patches[static_cast<std::size_t>(pi)].name.size());
                auto padL = [](const std::string& s, std::size_t w) {
                    return s.size() >= w ? s : s + std::string(w - s.size(), ' ');
                };
                auto num3 = [](double v) {
                    std::ostringstream os;
                    os.precision(3);
                    os << v;
                    return os.str();
                };
                std::cout << "\n"
                          << padL("patch", maxLen) << " faces    layers avg thickness[m]\n"
                          << padL(" ", maxLen) << "                 near-wall overall\n"
                          << padL("-----", maxLen) << " -----    ------ --------- -------\n";
                for (label pi : patchIDs) {
                    const std::size_t k = static_cast<std::size_t>(pi);
                    double sumT = 0, sumNW = 0;
                    label n = 0;
                    for (label q : patchMeshPoints[k]) {
                        const std::size_t i = static_cast<std::size_t>(pp.pointMap[static_cast<std::size_t>(q)]);
                        sumT += thickness[i];
                        sumNW += lp.firstLayerThicknessOf(patchNLayers[i], first[i], fin[i], thickness[i],
                                                          expansionRatio[i]);
                        ++n;
                    }
                    const double avgT = n > 0 ? sumT / double(n) : 0, avgNW = n > 0 ? sumNW / double(n) : 0;
                    std::cout << padL(mesh.patches[k].name, maxLen) << " "
                              << padL(std::to_string(mesh.patches[k].size), 8) << " "
                              << padL(std::to_string(numLayers[k]), 6) << " " << padL(num3(avgNW), 8) << "  "
                              << padL(num3(avgT), 8) << "\n";
                }
                std::cout << "\n";
            }
            // v2412 adds the layers in outer iterations, each with the
            // thickness of its slice of the layers (one slice: all of them,
            // which still changes the last bit).
            if (io::v2412Dialect())
                for (std::size_t i = 0; i < nPP; ++i)
                    thickness[i] =
                        lp.sliceThickness(patchNLayers[i], thickness[i], expansionRatio[i], 0, patchNLayers[i]);
            std::vector<double> faceWantedThickness(static_cast<std::size_t>(mesh.nFaces()), 0.0);
            {
                const std::vector<double> a = avgPointData(pp, thickness);
                for (std::size_t f = 0; f < pp.size(); ++f)
                    faceWantedThickness[static_cast<std::size_t>(pp.faces[f])] = a[f];
            }

            if (io::v2412Dialect())
                std::cout << "\nOuter iteration : 0\n-------------------\n\nAdding in total 0 inter-processor "
                             "patches to handle extrusion of non-manifold processor boundaries.\n";
            // ---- the medial-axis mesh mover (adapt patches = patchIDs).
            std::cout << "Selecting externalDisplacementMeshMover " << lp.meshShrinker << "\n";
            const std::string moverName = lp.meshShrinker;
            std::vector<char> isAdapt(mesh.patches.size(), 0);
            for (label pi : patchIDs) isAdapt[static_cast<std::size_t>(pi)] = 1;
            std::vector<int> patchKinds(mesh.patches.size(), 2);
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
                if (isAdapt[pi] || mesh.patches[pi].type == "empty" || isCoupledPatchType(mesh.patches[pi].type))
                    patchKinds[pi] = 0;
            MedialAxis ma;
            std::unique_ptr<solvers::LaplacianMotion> shrinker;
            std::vector<Vec3> shrinkPoints0;
            std::unique_ptr<io::Case> shrinkCase;
            std::map<std::string, std::unique_ptr<linalg::LinearSolver> > shrinkSolvers;
            if (motionShrinker) {
                // displacementMotionSolverMeshMover: the solver on the mesh
                // as it is now (points0), pointDisplacement fixedValue on the
                // layer patches, slip elsewhere (constraint types kept).
                if (shrinkSmoothing) {
                    std::cout << "Selecting motion solver: displacementPointSmoothing\n";
                    std::cout << "Applying motion to entire mesh\n";
                    std::cout << "Selecting pointSmoother type laplacian\n";
                    shrinkPoints0 = mesh.points;
                } else {
                    std::cout << "Selecting motion solver: displacementLaplacian\n";
                    std::cout << "Applying solid body motion to entire mesh\n";
                    for (const std::string& w : diffusionTypes) {
                        std::cout << "Selecting motion diffusion: " << w << "\n";
                        if (w == "inverseDistance") std::cout << "Selecting patchDistMethod meshWave\n";
                    }
                    shrinkCase = std::make_unique<io::Case>(caseDir);
                    std::vector<std::string> types(mesh.patches.size(), "slip");
                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                        const std::string& t = mesh.patches[pi].type;
                        if (isAdapt[pi])
                            types[pi] = "fixedValue";
                        else if (t == "empty" || t == "symmetry" || t == "symmetryPlane" || t == "wedge")
                            types[pi] = t;
                    }
                    shrinker = solvers::LaplacianMotion::NewOwnMesh(
                        mesh, *shrinkCase, io::timeName(control.startTime, control), *shrinkCoeffs, types);
                }
            } else {
                ma = medialAxisUpdate(mesh, me, pp, layerDict, patchKinds, out);
            }

            // motionSmootherAlgo pieces (displacement field "pointDisplacement":
            // fixedValue on the layer patches, slip elsewhere).
            const label nP = mesh.nPoints();
            std::vector<std::vector<label> > pointCellsL(static_cast<std::size_t>(nP));
            {
                const auto cellsF = quality::cellFaces(mesh);
                for (label c = 0; c < mesh.nCells; ++c) {
                    std::set<label> pts;
                    for (label f : cellsF[static_cast<std::size_t>(c)])
                        for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                    for (label q : pts) pointCellsL[static_cast<std::size_t>(q)].push_back(c);
                }
            }
            std::vector<SnapPatch> wallPatches(mesh.patches.size());
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& pt = mesh.patches[pi];
                std::vector<label> fs;
                for (label i = 0; i < pt.size; ++i) fs.push_back(pt.start + i);
                wallPatches[pi] = makeSnapPatch(mesh, fs);
            }
            // pointConstraints: perimeter points of the patches, symmetry
            // normals combined.
            std::vector<std::pair<label, std::array<double, 9> > > cornerT;
            {
                std::map<label, std::pair<int, Vec3> > pc;
                std::vector<label> order;
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const SnapPatch& wp = wallPatches[pi];
                    // (coupled point patches are not constrained)
                    if (wp.faces.empty() || isCoupledPatchType(mesh.patches[pi].type)) continue;
                    std::map<std::pair<label, label>, int> cnt;
                    for (label f : wp.faces)
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % mesh.faceSize(f)];
                            if (a > b) std::swap(a, b);
                            ++cnt[{a, b}];
                        }
                    std::vector<char> onEdge(wp.meshPoints.size(), 0);
                    for (const auto& [e, c] : cnt)
                        if (c == 1) {
                            onEdge[static_cast<std::size_t>(wp.pointMap[static_cast<std::size_t>(e.first)])] = 1;
                            onEdge[static_cast<std::size_t>(wp.pointMap[static_cast<std::size_t>(e.second)])] = 1;
                        }
                    const bool symPlane = mesh.patches[pi].type == "symmetryPlane";
                    const bool sym = mesh.patches[pi].type == "symmetry" || symPlane;
                    const std::vector<Vec3> nrm =
                        symPlane ? std::vector<Vec3>(wp.meshPoints.size(), symPlaneN.at(mesh.patches[pi].name))
                                 : (sym ? patchPointNormals(mesh, wp) : std::vector<Vec3>{});
                    for (std::size_t i = 0; i < wp.meshPoints.size(); ++i) {
                        if (!onEdge[i]) continue;
                        const label q = wp.meshPoints[i];
                        auto it = pc.find(q);
                        if (it == pc.end()) {
                            it = pc.emplace(q, std::make_pair(0, Vec3{0, 0, 0})).first;
                            order.push_back(q);
                        }
                        if (!sym) continue;
                        auto& [first, second] = it->second;
                        const Vec3& cd = nrm[i];
                        if (first == 0) {
                            first = 1;
                            second = cd;
                        } else if (first == 1) {
                            const Vec3 pn = crossV(cd, second);
                            const double mg = magV(pn);
                            if (mg > 1e-3) {
                                first = 2;
                                second = pn / mg;
                            }
                        } else if (first == 2) {
                            if (std::abs(dotV(cd, second)) > 1e-3) {
                                first = 3;
                                second = Vec3{0, 0, 0};
                            }
                        }
                    }
                }
                for (label q : order) {
                    const auto& [first, n] = pc[q];
                    if (first == 0) continue;
                    std::array<double, 9> t{};
                    if (first == 1)
                        t = {1 - n.x * n.x, -(n.x * n.y), -(n.x * n.z), -(n.y * n.x), 1 - n.y * n.y,
                             -(n.y * n.z),  -(n.z * n.x), -(n.z * n.y), 1 - n.z * n.z};
                    else if (first == 2)
                        t = {n.x * n.x, n.x * n.y, n.x * n.z, n.y * n.x, n.y * n.y,
                             n.y * n.z, n.z * n.x, n.z * n.y, n.z * n.z};
                    cornerT.emplace_back(q, t);
                }
            }
            auto constrainCorners = [&](std::vector<Vec3>& fld) {
                for (const auto& [q, t] : cornerT) {
                    const Vec3 v = fld[static_cast<std::size_t>(q)];
                    fld[static_cast<std::size_t>(q)] =
                        Vec3{t[0] * v.x + t[1] * v.y + t[2] * v.z, t[3] * v.x + t[4] * v.y + t[5] * v.z,
                             t[6] * v.x + t[7] * v.y + t[8] * v.z};
                }
            };
            // slip (basicSymmetry) on the non-layer patches with the current
            // point normals, then the corner constraints.
            auto slipOthers = [&](std::vector<Vec3>& fld) {
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const SnapPatch& wp = wallPatches[pi];
                    if (wp.faces.empty() || isAdapt[pi]) continue;
                    const std::vector<Vec3> nrm = patchPointNormals(mesh, wp);
                    for (std::size_t i = 0; i < wp.meshPoints.size(); ++i) {
                        Vec3& v = fld[static_cast<std::size_t>(wp.meshPoints[i])];
                        v = slipProject(v, nrm[i]);
                    }
                }
                constrainCorners(fld);
            };
            std::vector<Vec3> disp(static_cast<std::size_t>(nP), Vec3{0, 0, 0});
            std::vector<double> scale(static_cast<std::size_t>(nP), 1.0);
            std::vector<Vec3> oldPoints = mesh.points;
            std::vector<char> isInternal(static_cast<std::size_t>(nP), 1);
            for (label q : pp.meshPoints) isInternal[static_cast<std::size_t>(q)] = 0;
            double errorReduction = 0;
            label nSmoothScale = 0;
            {
                const io::Dictionary* d = &motionDict;
                while (d && !d->found("errorReduction")) d = d->parent();
                if (!d) fatal("Entry 'errorReduction' not found in dictionary " + motionDict.path());
                errorReduction = d->get<double>("errorReduction");
                d = &motionDict;
                while (d && !d->found("nSmoothScale")) d = d->parent();
                if (!d) fatal("Entry 'nSmoothScale' not found in dictionary " + motionDict.path());
                nSmoothScale = d->get<label>("nSmoothScale");
            }
            const label nSnapIter = lookupDict("nRelaxIter").get<label>("nRelaxIter");
            const std::vector<std::array<label, 2> > allEdges = asEdgeArray(me);
            auto avgScalar = [&](const std::vector<double>& fld, const std::vector<double>& w) {
                std::vector<double> res(static_cast<std::size_t>(nP), 0.0), sumW(static_cast<std::size_t>(nP), 0.0);
                for (std::size_t e = 0; e < allEdges.size(); ++e) {
                    if (!me.isMasterEdge(e)) continue;
                    const std::size_t a = static_cast<std::size_t>(allEdges[e][0]),
                                      b = static_cast<std::size_t>(allEdges[e][1]);
                    res[a] += w[e] * fld[b];
                    sumW[a] += w[e];
                    res[b] += w[e] * fld[a];
                    sumW[b] += w[e];
                }
                layerCpl.sync(res, plusEq);
                layerCpl.sync(sumW, plusEq);
                for (std::size_t q = 0; q < res.size(); ++q)
                    res[q] = std::abs(sumW[q]) < fk::vSmall() ? fld[q] : res[q] / sumW[q];
                return res;
            };
            TwoDCorrector twoDL;
            // motionSmootherAlgo::scaleMesh (smoothMesh true).
            // nRelaxedIter: the layer iterations from then on check the
            // meshQualityControls' `relaxed` dictionary (looked up through
            // its parents).
            const quality::Controls* layerQc = &qc;
            quality::Controls relaxedQc;
            auto scaleMesh = [&](std::vector<label>& checkFaces, label nAllowable) {
                layerCpl.syncVec(disp, maxMagEq);
                std::cout << "Moving mesh using displacement scaling : min:"
                          << out.num(*std::min_element(scale.begin(), scale.end()))
                          << "  max:" << out.num(*std::max_element(scale.begin(), scale.end())) << "\n";
                std::vector<Vec3> total(static_cast<std::size_t>(nP));
                for (std::size_t q = 0; q < total.size(); ++q) total[q] = scale[q] * disp[q];
                slipOthers(total);
                layerCpl.syncVec(total, maxMagEq);
                {
                    std::vector<Vec3> newPts(total.size());
                    for (std::size_t q = 0; q < total.size(); ++q) newPts[q] = oldPoints[q] + total[q];
                    twoDL.modify(mesh, me.edges, newPts);
                    mesh.points = std::move(newPts);
                }
                const MeshGeometry g = computeGeometry(mesh);
                const auto cellsF = quality::cellFaces(mesh);
                std::vector<char> wrong;
                std::string log;
                const quality::CoupledFaces cf = coupledFaces(g);
                const label nWrong = quality::checkMesh(mesh, g, cellsF, *layerQc, checkFaces, moverBaffles, wrong, log,
                                                        nullptr, true, &cf);
                std::cout << log;
                if (nWrong <= nAllowable) return true;
                syncFaceFlags(wrong);
                if (std::abs(errorReduction) < fk::small()) {
                    std::vector<char> grown = wrong;
                    for (label f = 0; f < mesh.nFaces(); ++f) {
                        if (!wrong[static_cast<std::size_t>(f)]) continue;
                        for (label h : cellsF[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                            grown[static_cast<std::size_t>(h)] = 1;
                        if (f < mesh.nInternalFaces())
                            for (label h :
                                 cellsF[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])])
                                grown[static_cast<std::size_t>(h)] = 1;
                    }
                    wrong = std::move(grown);
                    syncFaceFlags(wrong);
                }
                std::vector<char> used(static_cast<std::size_t>(nP), 0);
                for (label f = 0; f < mesh.nFaces(); ++f)
                    if (wrong[static_cast<std::size_t>(f)])
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            used[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                layerCpl.sync(used, [](char& x, char y) { x = std::max(x, y); });
                std::vector<char> affected(static_cast<std::size_t>(nP), 0);
                std::vector<char> nbrFaces = wrong;
                for (label it = 0; it < nSmoothScale; ++it) {
                    std::vector<char> pts(static_cast<std::size_t>(nP), 0);
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (nbrFaces[static_cast<std::size_t>(f)])
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                pts[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                    for (label q = 0; q < nP; ++q)
                        if (pts[static_cast<std::size_t>(q)])
                            for (label c : pointCellsL[static_cast<std::size_t>(q)])
                                for (label h : cellsF[static_cast<std::size_t>(c)])
                                    nbrFaces[static_cast<std::size_t>(h)] = 1;
                    syncFaceFlags(nbrFaces);
                    if (it == nSmoothScale - 2)
                        for (label f = 0; f < mesh.nFaces(); ++f)
                            if (nbrFaces[static_cast<std::size_t>(f)])
                                for (label k = 0; k < mesh.faceSize(f); ++k)
                                    affected[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                }
                if (!of13) {  // (OpenFOAM 13 checks the same faces every time)
                    checkFaces.clear();
                    for (label f = 0; f < mesh.nFaces(); ++f)
                        if (nbrFaces[static_cast<std::size_t>(f)]) checkFaces.push_back(f);
                }
                for (label q : pp.meshPoints)
                    if (used[static_cast<std::size_t>(q)]) scale[static_cast<std::size_t>(q)] *= errorReduction;
                for (label q = 0; q < nP; ++q)
                    if (used[static_cast<std::size_t>(q)] && isInternal[static_cast<std::size_t>(q)])
                        scale[static_cast<std::size_t>(q)] *= errorReduction;
                std::vector<double> eW(allEdges.size());
                for (std::size_t e = 0; e < allEdges.size(); ++e)
                    eW[e] = 1.0 / (magV(oldPoints[static_cast<std::size_t>(allEdges[e][1])] -
                                        oldPoints[static_cast<std::size_t>(allEdges[e][0])]) +
                                   fk::small());
                for (label it = 0; it < nSmoothScale; ++it) {
                    {
                        const std::vector<double> oldScale = scale;
                        const std::vector<double> a = avgScalar(oldScale, eW);
                        for (label q : pp.meshPoints)
                            if (affected[static_cast<std::size_t>(q)])
                                scale[static_cast<std::size_t>(q)] = std::min(
                                    oldScale[static_cast<std::size_t>(q)],
                                    0.5 * oldScale[static_cast<std::size_t>(q)] + 0.5 * a[static_cast<std::size_t>(q)]);
                    }
                    {
                        const std::vector<double> oldScale = scale;
                        const std::vector<double> a = avgScalar(oldScale, eW);
                        for (label q = 0; q < nP; ++q)
                            if (affected[static_cast<std::size_t>(q)] && isInternal[static_cast<std::size_t>(q)])
                                scale[static_cast<std::size_t>(q)] = std::min(
                                    oldScale[static_cast<std::size_t>(q)],
                                    0.5 * oldScale[static_cast<std::size_t>(q)] + 0.5 * a[static_cast<std::size_t>(q)]);
                    }
                }
                layerCpl.sync(scale, [](double& x, double y) { x = std::max(x, y); });
                return false;
            };

            // ---- layer iterations.
            const std::vector<Vec3> origPoints = mesh.points;
            struct Extrusion {
                TopoResult r;
                std::vector<std::vector<label> > layerFaces;  // per pp face, new mesh faces
                std::vector<label> cellNLayers;
                std::vector<double> faceRealThickness;
                std::vector<label> faceZone;  // per new face
                std::vector<char> faceFlip;
                std::vector<std::vector<std::pair<label, char> > > faceZoneExtra;
            };
            Extrusion saved;
            bool haveSaved = false;
            for (label iteration = 0; iteration < lp.nLayerIter; ++iteration) {
                std::cout << "\nLayer addition iteration " << iteration << "\n--------------------------\n";
                if (iteration >= lp.nRelaxedIter) {
                    if (layerQc == &qc) {
                        if (!motionDict.isDict("relaxed"))
                            throw std::runtime_error("Entry 'relaxed' not found in dictionary " + motionDict.path());
                        relaxedQc = quality::readControls(motionDict.subDict("relaxed"), of13);
                        layerQc = &relaxedQc;
                    }
                    std::cout << "Switched to relaxed meshQuality constraints.\n";
                }
                syncPatchDisplacement(minThickness, patchDisp, patchNLayers, status);
                getPatchDisplacement(mesh, pp, thickness, minThickness, patchDisp, patchNLayers, status);
                {
                    std::vector<Vec3> oldPatchPos(nPP);
                    for (std::size_t i = 0; i < nPP; ++i) oldPatchPos[i] = pp.localPoint(mesh, static_cast<label>(i));
                    if (!of13)  // OpenFOAM 13 keeps the outward patch displacement
                        for (Vec3& d : patchDisp) d = -1.0 * d;
                    // motionSmootherAlgo::setDisplacement
                    if (me.coupled()) {
                        std::vector<char> isPP(static_cast<std::size_t>(nP), 0);
                        for (label q : pp.meshPoints) isPP[static_cast<std::size_t>(q)] = 1;
                        layerCpl.sync(isPP, [](char& x, char y) { x = std::max(x, y); });
                        for (const auto& pr : layerCpl.pairs)
                            for (label q : {pr.master, pr.slave})
                                if (isPP[static_cast<std::size_t>(q)])
                                    disp[static_cast<std::size_t>(q)] = Vec3{0, 0, 0};
                    }
                    for (std::size_t i = 0; i < nPP; ++i)
                        disp[static_cast<std::size_t>(pp.meshPoints[i])] = patchDisp[i];
                    layerCpl.syncVec(disp, maxMagEq);
                    slipOthers(disp);
                    for (std::size_t i = 0; i < nPP; ++i)
                        patchDisp[i] = disp[static_cast<std::size_t>(pp.meshPoints[i])];
                    // medialAxisMeshMover::move
                    std::vector<int> mStatus(nPP, EXTRUDE);
                    std::vector<Vec3> mDisp(nPP);
                    for (std::size_t i = 0; i < nPP; ++i) {
                        mDisp[i] = disp[static_cast<std::size_t>(pp.meshPoints[i])];
                        if (magV(mDisp[i]) <= minThickness[i] + fk::small()) mStatus[i] = NOEXTRUDE;
                    }
                    if (motionShrinker) {
                        // displacementMotionSolverMeshMover::move: the patch
                        // displacement smoothed (fieldSmoother::minSmoothField,
                        // not below minThickness), then the Laplacian solve.
                        const label nSmooth = layerDict.get<label>("nSmoothThickness");
                        const EdgeWeights ew = calcEdgeWeights(mesh, pp.meshPoints, pp.edges);
                        std::cout << "fieldSmoother : Smoothing field ...\n";
                        for (label it = 0; it < nSmooth; ++it) {
                            std::vector<Vec3> average = weightedSum(pp.edges, ew.w, mDisp);
                            for (std::size_t i = 0; i < nPP; ++i) average[i] = ew.invSum[i] * average[i];
                            for (std::size_t i = 0; i < nPP; ++i) {
                                average[i] = 0.5 * (mDisp[i] + average[i]);
                                if (magV(average[i]) < magV(mDisp[i]) && magV(average[i]) >= std::abs(minThickness[i]))
                                    mDisp[i] = average[i];
                            }
                            if (it % 10 == 0) {
                                double sum = 0;
                                for (std::size_t i = 0; i < nPP; ++i) sum += magV(mDisp[i] - average[i]);
                                std::cout << "    Iteration " << it << "   residual " << out.num(sum / double(nPP))
                                          << "\n";
                            }
                        }
                        for (std::size_t i = 0; i < nPP; ++i)
                            disp[static_cast<std::size_t>(pp.meshPoints[i])] = mDisp[i];
                        slipOthers(disp);
                        if (shrinkSmoothing) {
                            // The solver starts from the mover's displacement;
                            // its conditions: the layer patches fixed at their
                            // values now, slip on the others (patch order),
                            // then the point constraints.
                            const std::vector<Vec3> fixedDisp = disp;
                            laplacianPointSmoothing(
                                mesh, shrinkPoints0, disp, shrinkCoeffs->get<label>("nPointSmootherIter"),
                                [&](std::vector<Vec3>& d) {
                                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                                        const SnapPatch& wp = wallPatches[pi];
                                        if (wp.faces.empty()) continue;
                                        if (isAdapt[pi]) {
                                            for (label q : wp.meshPoints)
                                                d[static_cast<std::size_t>(q)] = fixedDisp[static_cast<std::size_t>(q)];
                                            continue;
                                        }
                                        const std::vector<Vec3> nrm = patchPointNormals(mesh, wp);
                                        for (std::size_t i = 0; i < wp.meshPoints.size(); ++i) {
                                            Vec3& v = d[static_cast<std::size_t>(wp.meshPoints[i])];
                                            v = slipProject(v, nrm[i]);
                                        }
                                    }
                                    constrainCorners(d);
                                });
                        } else {
                            for (label pi : patchIDs) {
                                const Patch& pt = mesh.patches[static_cast<std::size_t>(pi)];
                                std::vector<label> pts;
                                std::set<label> seen;
                                for (label f = pt.start; f < pt.start + pt.size; ++f)
                                    for (label k = 0; k < mesh.faceSize(f); ++k)
                                        if (seen.insert(mesh.face(f)[k]).second) pts.push_back(mesh.face(f)[k]);
                                std::vector<Vec3> vals;
                                for (label q : pts) vals.push_back(disp[static_cast<std::size_t>(q)]);
                                shrinker->setFixedPointValues(pi, pts, vals);
                            }
                            solvers::MotionSolveServices services;
                            services.solver = [&](const std::string& name) -> linalg::LinearSolver& {
                                auto& sp = shrinkSolvers[name];
                                if (!sp) {
                                    // OpenFOAM's own iterates: the solve meets its
                                    // tolerance against a normalisation factor that
                                    // inverseDistance makes huge.
                                    const linalg::SolverControls sc =
                                        fv::solverControls(io::solverDict(shrinkCase->fvSolution(), name));
                                    if (sc.solver != "PCG")
                                        io::refuse(kTool, "displacementMotionSolver: " + name + " solver " + sc.solver +
                                                              " (PCG is supported)");
                                    sp = linalg::makeSequentialSolver(sc);
                                }
                                return *sp;
                            };
                            services.log = [&](const std::vector<linalg::SolverPerformance>& perf) {
                                for (const auto& p : perf) std::cout << p.str(6) << "\n";
                            };
                            const fv::FvSchemes schemes(shrinkCase->fvSchemes());
                            (void)shrinker->newPoints(mesh, control.startTime, 1.0, schemes, false, services);
                            disp = *shrinker->pointDisplacement();
                        }
                    } else {
                        medialAxisDisplacement(mesh, me, pp, ma, layerDict, minThickness, mStatus, mDisp, disp, out);
                    }
                    // shrinkMesh
                    // setDisplacementPatchFields: slip patches evaluated, corners.
                    slipOthers(disp);
                    std::cout << moverName << " : Moving mesh ...\n";
                    const double savedReduction = errorReduction;
                    std::vector<label> checkFaces(static_cast<std::size_t>(mesh.nFaces()));
                    std::iota(checkFaces.begin(), checkFaces.end(), 0);
                    for (label it = 0; it < 2 * nSnapIter; ++it) {
                        std::cout << moverName << " : Iteration " << it << "\n";
                        if (it == nSnapIter) {
                            std::cout << moverName << " : Displacement scaling for error reduction set to 0.\n";
                            errorReduction = 0;
                        }
                        if (scaleMesh(checkFaces, nInitErrors)) {
                            std::cout << moverName << " : Successfully moved mesh\n";
                            break;
                        }
                    }
                    errorReduction = savedReduction;
                    std::cout << moverName << " : Finished moving mesh ...\n";
                    pp.movePoints(mesh);
                    for (std::size_t i = 0; i < nPP; ++i)
                        patchDisp[i] = oldPatchPos[i] - pp.localPoint(mesh, static_cast<label>(i));
                }
                truncateDisplacement(pp, edgeGlobalFaces, minThickness, patchDisp, patchNLayers, status);

                // ---- addPatchCellLayer::setRefinement
                std::vector<label> nPatchPointLayers(nPP, -1), nPatchFaceLayers(pp.size(), -1);
                setupLayerInfoTruncation(pp, patchNLayers, status, lp.nBufferCellsNoExtrude, nPatchPointLayers,
                                         nPatchFaceLayers);
                std::vector<Vec3> finalDisp(nPP, Vec3{0, 0, 0});
                for (std::size_t i = 0; i < nPP; ++i)
                    finalDisp[i] = lp.finalLayerThicknessRatio(nPatchPointLayers[i], expansionRatio[i]) * patchDisp[i];
                Extrusion ex;
                {
                    PolyMesh ext = mesh;
                    std::vector<TopoFace> faces = topoFaces(mesh);
                    // faceZone and flip per TopoFace (setRefinement rules).
                    std::vector<label> tZone = st.faceZone;
                    std::vector<char> tFlip = st.faceFlip;
                    std::vector<label> pointMaster(static_cast<std::size_t>(mesh.nPoints()));
                    std::iota(pointMaster.begin(), pointMaster.end(), 0);
                    std::vector<label> cellMaster(static_cast<std::size_t>(mesh.nCells));
                    std::iota(cellMaster.begin(), cellMaster.end(), 0);
                    std::vector<std::vector<label> > addedPoints(nPP);
                    for (std::size_t i = 0; i < nPP; ++i) {
                        if (nPatchPointLayers[i] <= 0) continue;
                        const label mp = pp.meshPoints[i];
                        Vec3 pt = mesh.points[static_cast<std::size_t>(mp)];
                        Vec3 d = finalDisp[i];
                        for (label l = 0; l < nPatchPointLayers[i]; ++l) {
                            pt = pt + d;
                            addedPoints[i].push_back(static_cast<label>(ext.points.size()));
                            ext.points.push_back(pt);
                            pointMaster.push_back(mp);
                            d = d * (1.0 / expansionRatio[i]);
                        }
                    }
                    std::vector<std::vector<label> > addedCells(pp.size());
                    for (std::size_t f = 0; f < pp.size(); ++f) {
                        if (nPatchFaceLayers[f] <= 0) continue;
                        const label own = mesh.owner[static_cast<std::size_t>(pp.faces[f])];
                        for (label l = 0; l < nPatchFaceLayers[f]; ++l) {
                            addedCells[f].push_back(ext.nCells++);
                            cellMaster.push_back(own);
                        }
                    }
                    std::vector<std::vector<label> > layerFacesT(pp.size());
                    std::vector<label> fPatch(pp.size());
                    for (std::size_t f = 0; f < pp.size(); ++f)
                        fPatch[f] = faces[static_cast<std::size_t>(pp.faces[f])].patch;
                    for (std::size_t f = 0; f < pp.size(); ++f) {
                        if (addedCells[f].empty()) continue;
                        const auto& lf = pp.localFaces[f];
                        const label nAdd = static_cast<label>(addedCells[f].size());
                        layerFacesT[f].assign(static_cast<std::size_t>(nAdd + 1), -1);
                        for (label i = 0; i < nAdd; ++i) {
                            TopoFace t;
                            for (label v : lf) {
                                const auto& ap = addedPoints[static_cast<std::size_t>(v)];
                                if (ap.empty())
                                    t.v.push_back(pp.meshPoints[static_cast<std::size_t>(v)]);
                                else
                                    t.v.push_back(
                                        ap[static_cast<std::size_t>(i + static_cast<label>(ap.size()) - nAdd)]);
                            }
                            t.own = addedCells[f][static_cast<std::size_t>(i)];
                            label tz = -1;
                            char tfl = 0;
                            if (i == nAdd - 1) {
                                t.nei = -1;
                                t.patch = fPatch[f];
                                tz = st.faceZone[static_cast<std::size_t>(pp.faces[f])];
                                if (tz != -1) tfl = st.faceFlip[static_cast<std::size_t>(pp.faces[f])];
                            } else {
                                t.nei = addedCells[f][static_cast<std::size_t>(i + 1)];
                                t.patch = -1;
                            }
                            t.master = pp.faces[f];
                            layerFacesT[f][static_cast<std::size_t>(i + 1)] = static_cast<label>(faces.size());
                            faces.push_back(std::move(t));
                            tZone.push_back(tz);
                            tFlip.push_back(tfl);
                        }
                    }
                    for (std::size_t f = 0; f < pp.size(); ++f) {
                        if (addedCells[f].empty()) continue;
                        const label mf = pp.faces[f];
                        layerFacesT[f][0] = mf;
                        TopoFace& t = faces[static_cast<std::size_t>(mf)];
                        t.nei = addedCells[f][0];
                        t.patch = -1;
                        tZone[static_cast<std::size_t>(mf)] = -1;
                        tFlip[static_cast<std::size_t>(mf)] = 0;
                    }
                    // edgeLayers
                    std::vector<label> edgeLayers(pp.edges.size(), 0);
                    for (std::size_t e = 0; e < pp.edges.size(); ++e) {
                        const auto& ed = pp.edges[e];
                        if (nPatchPointLayers[static_cast<std::size_t>(ed[0])] == 0 &&
                            nPatchPointLayers[static_cast<std::size_t>(ed[1])] == 0) {
                            edgeLayers[e] = 0;
                        } else {
                            label m = -1;
                            for (label f : pp.edgeFaces[e])
                                m = std::max(nPatchFaceLayers[static_cast<std::size_t>(f)], m);
                            edgeLayers[e] = m;
                        }
                    }
                    auto nbrFaceOf = [&](std::size_t e, label f) -> label {
                        const auto& ef = pp.edgeFaces[e];
                        if (ef.size() == 2) return ef[0] != f ? ef[0] : ef[1];
                        return -1;
                    };
                    auto globalNbr = [&](std::size_t e, label gf) -> label {
                        const auto& ef = edgeGlobalFaces[e];
                        if (ef.size() == 2) return ef[0] != gf ? ef[0] : ef[1];
                        return -1;
                    };
                    std::vector<char> doneEdge(pp.edges.size(), 0);
                    auto extruded = [&](std::size_t e) {
                        return !addedPoints[static_cast<std::size_t>(pp.edges[e][0])].empty() ||
                               !addedPoints[static_cast<std::size_t>(pp.edges[e][1])].empty();
                    };
                    for (std::size_t pf = 0; pf < pp.size(); ++pf) {
                        const auto& fEdges = pp.faceEdges[pf];
                        const label nfe = static_cast<label>(fEdges.size());
                        const label gFace = pp.faces[pf];
                        for (label fpi = 0; fpi < nfe; ++fpi) {
                            // getEdgeString
                            label startFp = -1, endFp = -1;
                            for (label k = 0; k < nfe; ++k) {
                                const std::size_t e = static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)]);
                                if (!doneEdge[e] && extruded(e)) {
                                    startFp = k;
                                    break;
                                }
                            }
                            if (startFp == -1) continue;
                            const label nbrG =
                                globalNbr(static_cast<std::size_t>(fEdges[static_cast<std::size_t>(startFp)]), gFace);
                            auto sameNbr = [&](label k) {
                                const std::size_t e = static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)]);
                                return !doneEdge[e] && extruded(e) && globalNbr(e, gFace) == nbrG;
                            };
                            if (nbrG == -1) {
                                endFp = startFp;
                            } else {
                                const label initFp = startFp;
                                while (true) {
                                    const label prevFp = (startFp - 1 + nfe) % nfe;
                                    if (prevFp == initFp) fatal("addPatchCellLayer: problem walking the edge string");
                                    if (!sameNbr(prevFp)) break;
                                    startFp = prevFp;
                                }
                                endFp = startFp;
                                while (true) {
                                    const label nextFp = (endFp + 1) % nfe;
                                    if (!sameNbr(nextFp)) break;
                                    endFp = nextFp;
                                }
                            }
                            const auto& f = pp.localFaces[pf];
                            const label fs = static_cast<label>(f.size());
                            const label nStr = endFp >= startFp ? endFp - startFp + 2 : endFp + fs - startFp + 2;
                            std::vector<label> sv(static_cast<std::size_t>(nStr));
                            label k = startFp;
                            for (label i = 0; i < nStr - 1; ++i) {
                                sv[static_cast<std::size_t>(i)] = f[static_cast<std::size_t>(k)];
                                doneEdge[static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)])] = 1;
                                k = (k + 1) % fs;
                            }
                            sv.back() = f[static_cast<std::size_t>(k)];
                            const label startEdge = fEdges[static_cast<std::size_t>(startFp)];
                            const label nSide = edgeLayers[static_cast<std::size_t>(startEdge)];
                            for (label i = 0; i < nSide; ++i) {
                                std::vector<label> nf;
                                auto addVertex = [&](label p) {
                                    if (nf.empty() || (nf.back() != p && nf.front() != p)) nf.push_back(p);
                                };
                                const label vEnd = sv.back(), vStart = sv.front();
                                auto ap = [&](label v) -> const std::vector<label>& {
                                    return addedPoints[static_cast<std::size_t>(v)];
                                };
                                auto meshPt = [&](label v) { return pp.meshPoints[static_cast<std::size_t>(v)]; };
                                if (i == 0) {
                                    for (label v : sv) addVertex(meshPt(v));
                                } else {
                                    for (label v : sv) {
                                        if (!ap(v).empty()) {
                                            const label off = static_cast<label>(ap(v).size()) - nSide;
                                            addVertex(ap(v)[static_cast<std::size_t>(i + off - 1)]);
                                        } else {
                                            addVertex(meshPt(v));
                                        }
                                    }
                                }
                                if (nSide < static_cast<label>(ap(vEnd).size()) && i == 0 && !ap(vEnd).empty()) {
                                    const label off = static_cast<label>(ap(vEnd).size()) - nSide;
                                    for (label io = 0; io < off; ++io)
                                        addVertex(ap(vEnd)[static_cast<std::size_t>(io)]);
                                }
                                for (auto it = sv.rbegin(); it != sv.rend(); ++it) {
                                    const label v = *it;
                                    if (!ap(v).empty()) {
                                        const label off = static_cast<label>(ap(v).size()) - nSide;
                                        addVertex(ap(v)[static_cast<std::size_t>(i + off)]);
                                    } else {
                                        addVertex(meshPt(v));
                                    }
                                }
                                if (nSide < static_cast<label>(ap(vStart).size()) && i == 0 && !ap(vStart).empty()) {
                                    const label off = static_cast<label>(ap(vStart).size()) - nSide;
                                    for (label io = off - 1; io >= 0; --io)
                                        addVertex(ap(vStart)[static_cast<std::size_t>(io)]);
                                }
                                if (nf.size() < 3) continue;
                                {
                                    std::set<label> u(nf.begin(), nf.end());
                                    if (u.size() != nf.size())
                                        fatal("addPatchCellLayer: side face with duplicate vertices");
                                }
                                const label nbrF =
                                    nbrFaceOf(static_cast<std::size_t>(startEdge), static_cast<label>(pf));
                                // addSideFace
                                TopoFace t;
                                t.v = nf;
                                const auto& ownC = addedCells[pf];
                                if (nbrF == -1) {
                                    label layerOwn;
                                    if (static_cast<label>(ownC.size()) < nSide) {
                                        const label off = nSide - static_cast<label>(ownC.size());
                                        layerOwn = i <= off ? 0 : i - off;
                                    } else {
                                        layerOwn = i;
                                    }
                                    t.own = ownC[static_cast<std::size_t>(layerOwn)];
                                    t.nei = -1;
                                    t.patch = edgePatchID[static_cast<std::size_t>(startEdge)];
                                    t.master = inflateFaceID[static_cast<std::size_t>(startEdge)];
                                } else {
                                    const auto& nbrC = addedCells[static_cast<std::size_t>(nbrF)];
                                    label layerOwn, layerNbr;
                                    if (ownC.size() > nbrC.size()) {
                                        const label off = static_cast<label>(ownC.size() - nbrC.size());
                                        layerOwn = i;
                                        layerNbr = i <= off ? 0 : i - off;
                                    } else if (nbrC.size() > ownC.size()) {
                                        const label off = static_cast<label>(nbrC.size() - ownC.size());
                                        layerNbr = i;
                                        layerOwn = i <= off ? 0 : i - off;
                                    } else {
                                        layerNbr = i;
                                        layerOwn = i;
                                    }
                                    t.own = ownC[static_cast<std::size_t>(layerOwn)];
                                    t.nei = nbrC[static_cast<std::size_t>(layerNbr)];
                                    t.patch = -1;
                                    t.master = -1;
                                    if (t.own > t.nei) fatal("addPatchCellLayer: side face owner above neighbour");
                                }
                                faces.push_back(std::move(t));
                                if (of13 && of13EdgeZoned[static_cast<std::size_t>(startEdge)])
                                    io::refuse(kTool, "layers next to faceZone faces");
                                const label ez = edgeZoneID[static_cast<std::size_t>(startEdge)];
                                tZone.push_back(ez);
                                tFlip.push_back(ez != -1 && !edgeFlip[static_cast<std::size_t>(startEdge)] ? 1 : 0);
                            }
                        }
                    }
                    std::vector<char> cellRemoved(static_cast<std::size_t>(ext.nCells), 0);
                    std::vector<char> pointRemoved(ext.points.size(), 0);
                    // TopoFace masters are mesh faces; added points/cells
                    // are numbered after the existing ones.
                    for (TopoFace& t : faces)
                        if (t.nei >= 0 && t.own > t.nei) fatal("addPatchCellLayer: owner above neighbour");
                    std::vector<label> savedMaster(faces.size());
                    for (std::size_t i = 0; i < faces.size(); ++i) savedMaster[i] = faces[i].master;
                    ex.r = changeMesh(ext, faces, cellRemoved, pointRemoved);
                    // maps to the masters (cells: owner; points: patch point)
                    for (label& c : ex.r.cellMap) c = cellMaster[static_cast<std::size_t>(c)];
                    for (label& p : ex.r.pointMap) p = pointMaster[static_cast<std::size_t>(p)];
                    ex.faceZone.assign(ex.r.faceMap.size(), -1);
                    ex.faceFlip.assign(ex.r.faceMap.size(), 0);
                    if (of13) {
                        // OpenFOAM 13 faceZone::topoChange: a face is in the
                        // zones of the face it maps from (its master), flip kept.
                        if (!st.faceZoneExtra.empty()) ex.faceZoneExtra.resize(ex.r.faceMap.size());
                        for (std::size_t nf = 0; nf < ex.r.faceMap.size(); ++nf) {
                            const label o = ex.r.faceMap[nf];
                            if (o < 0) continue;
                            ex.faceZone[nf] = st.faceZone[static_cast<std::size_t>(o)];
                            ex.faceFlip[nf] = st.faceFlip[static_cast<std::size_t>(o)];
                            if (!st.faceZoneExtra.empty())
                                ex.faceZoneExtra[nf] = st.faceZoneExtra[static_cast<std::size_t>(o)];
                        }
                    } else {
                        for (std::size_t i = 0; i < faces.size(); ++i) {
                            const label nf = ex.r.reverseFaceMap[i];
                            if (nf < 0) continue;
                            ex.faceZone[static_cast<std::size_t>(nf)] = tZone[i];
                            ex.faceFlip[static_cast<std::size_t>(nf)] = tFlip[i];
                        }
                    }
                    ex.layerFaces.resize(pp.size());
                    for (std::size_t f = 0; f < pp.size(); ++f)
                        for (label lfI : layerFacesT[f])
                            ex.layerFaces[f].push_back(ex.r.reverseFaceMap[static_cast<std::size_t>(lfI)]);
                }
                // getLayerCellsFaces
                {
                    const PolyMesh& nm = ex.r.mesh;
                    ex.cellNLayers.assign(static_cast<std::size_t>(nm.nCells), 0);
                    ex.faceRealThickness.assign(static_cast<std::size_t>(nm.nFaces()), 0.0);
                    std::vector<double> magDisp(nPP);
                    for (std::size_t i = 0; i < nPP; ++i) magDisp[i] = magV(patchDisp[i]);
                    const std::vector<double> realT = avgPointData(pp, magDisp);
                    for (std::size_t f = 0; f < pp.size(); ++f) {
                        const auto& layer = ex.layerFaces[f];
                        if (layer.empty()) continue;
                        for (std::size_t i = 0; i + 1 < layer.size(); ++i)
                            ex.cellNLayers[static_cast<std::size_t>(nm.neighbour[static_cast<std::size_t>(layer[i])])] =
                                static_cast<label>(layer.size()) - 1;
                        for (std::size_t i = 1; i < layer.size(); ++i)
                            ex.faceRealThickness[static_cast<std::size_t>(layer[i])] = realT[f];
                    }
                }
                label nAddedCells = 0;
                for (label n : ex.cellNLayers)
                    if (n > 0) ++nAddedCells;
                // The createZoneBaffles pairs in the new mesh (old face ->
                // new boundary face; later faces win), both in one zone.
                std::vector<std::pair<label, label> > iterBaffles;
                {
                    const PolyMesh& nm = ex.r.mesh;
                    std::vector<label> meshToNew(static_cast<std::size_t>(mesh.nFaces()), -1);
                    for (label f = nm.nInternalFaces(); f < nm.nFaces(); ++f) {
                        const label o = ex.r.faceMap[static_cast<std::size_t>(f)];
                        if (o != -1) meshToNew[static_cast<std::size_t>(o)] = f;
                    }
                    for (const auto& [b0, b1] : baffles) {
                        const label n0 = meshToNew[static_cast<std::size_t>(b0)],
                                    n1 = meshToNew[static_cast<std::size_t>(b1)];
                        if (n0 == -1 || n1 == -1) continue;
                        const label z0 = ex.faceZone[static_cast<std::size_t>(n0)];
                        if (z0 != -1 && z0 == ex.faceZone[static_cast<std::size_t>(n1)])
                            iterBaffles.emplace_back(n0, n1);
                    }
                }
                if (!of13)
                    std::cout << "Detected " << iterBaffles.size() << " baffles across faceZones of type internal\n\n";
                // checkAndUnmark
                label nTotChanged = 0;
                {
                    std::cout << "\nChecking mesh with layer ...\n";
                    const PolyMesh& nm = ex.r.mesh;
                    const MeshGeometry g = computeGeometry(nm);
                    const auto cellsF = quality::cellFaces(nm);
                    std::vector<label> all(static_cast<std::size_t>(nm.nFaces()));
                    std::iota(all.begin(), all.end(), 0);
                    std::vector<char> wrong;
                    std::string log;
                    const label nWrong = quality::checkMesh(nm, g, cellsF, *layerQc, all, iterBaffles, wrong, log);
                    std::cout << log;
                    std::cout << "Detected " << nWrong
                              << " illegal faces (concave, zero area or negative cell pyramid volume)\n";
                    for (std::size_t f = 0; f < pp.size(); ++f) {
                        const auto& layer = ex.layerFaces[f];
                        bool uses = false;
                        for (std::size_t i = 0; i + 1 < layer.size() && !uses; ++i) {
                            const label c = nm.neighbour[static_cast<std::size_t>(layer[i])];
                            for (label h : cellsF[static_cast<std::size_t>(c)])
                                if (wrong[static_cast<std::size_t>(h)]) {
                                    uses = true;
                                    break;
                                }
                        }
                        if (uses && unmarkExtrusionFace(pp.localFaces[f], patchDisp, patchNLayers, status))
                            ++nTotChanged;
                    }
                }
                const label nTotExtruded = countExtrusion(pp, status);
                const label nTotFaces = static_cast<label>(pp.size());
                std::cout << "Extruding " << nTotExtruded << " out of " << nTotFaces << " faces ("
                          << out.num(100.0 * nTotExtruded / nTotFaces) << "%). Removed extrusion at " << nTotChanged
                          << " faces.\n"
                          << "Added " << nAddedCells << " out of " << nIdealTotAddedCells << " cells ("
                          << out.num(100.0 * nAddedCells / nIdealTotAddedCells) << "%).\n";
                saved = std::move(ex);
                haveSaved = true;
                if (nTotChanged == 0) break;
                mesh.points = origPoints;
                pp.movePoints(mesh);
                oldPoints = mesh.points;
                std::fill(scale.begin(), scale.end(), 1.0);
                for (label i = 0; i < lp.nGrow; ++i) growNoExtrusion(pp, patchDisp, patchNLayers, status);
                std::cout << "\n";
            }
            if (!haveSaved) io::refuse(kTool, "nLayerIter 0");

            // Apply the stored change.
            {
                const TopoResult& r = saved.r;
                if (engineOn) {
                    fixedCellLevel = curCellLevel();
                    fixedPointLevel = curPointLevel();
                    engineOn = false;
                }
                std::vector<label> cl, pl, cz, pz, si;
                for (label c : r.cellMap) {
                    cl.push_back(fixedCellLevel[static_cast<std::size_t>(c)]);
                    cz.push_back(st.cellZone[static_cast<std::size_t>(c)]);
                }
                for (label p : r.pointMap) {
                    pl.push_back(fixedPointLevel[static_cast<std::size_t>(p)]);
                    pz.push_back(st.pointZone[static_cast<std::size_t>(p)]);
                }
                std::vector<label> fz = saved.faceZone;
                std::vector<char> ff = saved.faceFlip;
                st.faceZoneExtra = saved.faceZoneExtra;
                for (label f : r.faceMap) si.push_back(f >= 0 ? surfaceIndex[static_cast<std::size_t>(f)] : -1);
                fixedCellLevel = std::move(cl);
                fixedPointLevel = std::move(pl);
                st.cellZone = std::move(cz);
                st.pointZone = std::move(pz);
                st.faceZone = std::move(fz);
                st.faceFlip = std::move(ff);
                surfaceIndex = std::move(si);
                mesh = r.mesh;
                updateIntersections({});
                std::vector<double> wanted(static_cast<std::size_t>(mesh.nFaces()), 0.0);
                for (std::size_t f = 0; f < r.faceMap.size(); ++f)
                    wanted[f] = r.faceMap[f] >= 0 ? faceWantedThickness[static_cast<std::size_t>(r.faceMap[f])] : 0.0;
                // printLayerData (v1912: here; OpenFOAM 13: from writeLayerData,
                // after the layer sets and fields).
                auto printLayerData = [&]() {
                    std::size_t maxLen = 0;
                    for (label pi : patchIDs)
                        maxLen = std::max(maxLen, mesh.patches[static_cast<std::size_t>(pi)].name.size());
                    auto padL = [](const std::string& s, std::size_t w) {
                        return s.size() >= w ? s : s + std::string(w - s.size(), ' ');
                    };
                    auto num3 = [](double v) {
                        std::ostringstream os;
                        os.precision(3);
                        os << v;
                        return os.str();
                    };
                    if (io::v2412Dialect()) {
                        // v2412: the mesh sizes, then the target layers too.
                        std::cout << "Mesh with layers : cells:" << mesh.nCells << "  faces:" << mesh.nFaces()
                                  << "  points:" << mesh.nPoints() << "\n\n"
                                  << padL("patch", maxLen) << " faces        layers        overall thickness\n"
                                  << padL(" ", maxLen) << "          target   mesh     [m]       [%]\n"
                                  << padL("-----", maxLen) << " -----    -----    ----     ---       ---\n";
                    } else {
                        std::cout << "\n"
                                  << padL("patch", maxLen) << " faces    layers   overall thickness\n"
                                  << padL(" ", maxLen) << "                   [m]       [%]\n"
                                  << padL("-----", maxLen) << " -----    ------   ---       ---\n";
                    }
                    for (label pi : patchIDs) {
                        const Patch& pt = mesh.patches[static_cast<std::size_t>(pi)];
                        label sumNLayers = 0;
                        double sumReal = 0, sumFraction = 0;
                        for (label i = 0; i < pt.size; ++i) {
                            const std::size_t f = static_cast<std::size_t>(pt.start + i);
                            sumNLayers += saved.cellNLayers[static_cast<std::size_t>(mesh.owner[f])];
                            sumReal += saved.faceRealThickness[f];
                        }
                        for (label i = 0; i < pt.size; ++i) {
                            const std::size_t f = static_cast<std::size_t>(pt.start + i);
                            if (wanted[f] > fk::vSmall()) sumFraction += saved.faceRealThickness[f] / wanted[f];
                        }
                        double avgLayers = 0, avgReal = 0, avgFraction = 0;
                        if (pt.size > 0) {
                            avgLayers = double(sumNLayers) / double(pt.size);
                            avgReal = sumReal / double(pt.size);
                            avgFraction = sumFraction / double(pt.size);
                        }
                        std::cout << padL(pt.name, maxLen) << " " << padL(std::to_string(pt.size), 8) << " ";
                        if (io::v2412Dialect())
                            std::cout << padL(std::to_string(numLayers[static_cast<std::size_t>(pi)]), 8) << " ";
                        std::cout << padL(num3(avgLayers), 8) << " " << padL(num3(avgReal), 8) << "  "
                                  << padL(num3(100 * avgFraction), 8) << "\n";
                    }
                    std::cout << "\n";
                };
                if (!of13) printLayerData();
                // Merge the points duplicated for the faceZones back: the
                // candidates are points of boundary faces from baffle faces
                // whose layer master point was duplicated, grouped
                // geometrically (mergePoints, mergeDistance); the master of a
                // group is its lowest point.
                std::vector<label> p2m;
                if (!pointToMaster.empty()) {
                    std::vector<char> oldBaffleFace(r.reverseFaceMap.size(), 0);
                    for (const auto& [b0, b1] : baffles) {
                        oldBaffleFace[static_cast<std::size_t>(b0)] = 1;
                        oldBaffleFace[static_cast<std::size_t>(b1)] = 1;
                    }
                    std::vector<label> cand;
                    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) {
                        const label o = r.faceMap[static_cast<std::size_t>(f)];
                        if (o == -1 || !oldBaffleFace[static_cast<std::size_t>(o)]) continue;
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const label q = mesh.face(f)[k];
                            if (pointToMaster[static_cast<std::size_t>(r.pointMap[static_cast<std::size_t>(q)])] != -1)
                                cand.push_back(q);
                        }
                    }
                    // Groups of candidates within mergeDistance (sweep on x).
                    std::vector<std::size_t> order(cand.size());
                    std::iota(order.begin(), order.end(), 0);
                    auto px = [&](std::size_t i) { return mesh.points[static_cast<std::size_t>(cand[i])]; };
                    std::stable_sort(order.begin(), order.end(),
                                     [&](std::size_t x, std::size_t y) { return px(x).x < px(y).x; });
                    std::vector<label> group(cand.size(), -1);
                    std::vector<std::vector<std::size_t> > groups;
                    const double tol2 = mergeDist * mergeDist;
                    for (std::size_t oi = 0; oi < order.size(); ++oi) {
                        const std::size_t i = order[oi];
                        for (std::size_t oj = oi; oj-- > 0;) {
                            const std::size_t j = order[oj];
                            if (px(i).x - px(j).x > mergeDist) break;
                            const Vec3 d = px(i) - px(j);
                            if (dotV(d, d) <= tol2) {
                                group[i] = group[j];
                                break;
                            }
                        }
                        if (group[i] == -1) {
                            group[i] = static_cast<label>(groups.size());
                            groups.emplace_back();
                        }
                        groups[static_cast<std::size_t>(group[i])].push_back(i);
                    }
                    p2m.assign(static_cast<std::size_t>(mesh.nPoints()), -1);
                    for (const auto& g : groups) {
                        if (g.size() < 2) continue;
                        label m = cand[g[0]];
                        for (std::size_t i : g) m = std::min(m, cand[i]);
                        for (std::size_t i : g) p2m[static_cast<std::size_t>(cand[i])] = m;
                    }
                }
                label nPointPairs = 0;
                for (label m : p2m)
                    if (m != -1) ++nPointPairs;
                if (nPointPairs > 0) {
                    std::cout << "Merging " << nPointPairs << " duplicated points ...\n";
                    // meshRefinement::mergePoints (polyMeshAdder::mergePoints)
                    std::vector<TopoFace> faces = topoFaces(mesh);
                    std::vector<char> pointRemoved(static_cast<std::size_t>(mesh.nPoints()), 0);
                    for (std::size_t q = 0; q < p2m.size(); ++q)
                        if (p2m[q] != -1 && p2m[q] != static_cast<label>(q)) pointRemoved[q] = 1;
                    for (TopoFace& t : faces)
                        for (label& v : t.v)
                            if (p2m[static_cast<std::size_t>(v)] != -1) v = p2m[static_cast<std::size_t>(v)];
                    const TopoResult mr = changeMesh(
                        mesh, faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), pointRemoved);
                    std::vector<label> cn(mr.cellMap.size());
                    std::vector<double> fr(mr.faceMap.size()), fw(mr.faceMap.size());
                    for (std::size_t c = 0; c < cn.size(); ++c)
                        cn[c] = saved.cellNLayers[static_cast<std::size_t>(mr.cellMap[c])];
                    for (std::size_t f = 0; f < fr.size(); ++f) {
                        fr[f] = saved.faceRealThickness[static_cast<std::size_t>(mr.faceMap[f])];
                        fw[f] = wanted[static_cast<std::size_t>(mr.faceMap[f])];
                    }
                    saved.cellNLayers = std::move(cn);
                    saved.faceRealThickness = std::move(fr);
                    wanted = std::move(fw);
                    applyChange(mr, {}, false);
                    std::cout << "Merged points in = " << timer.increment() << " s\n\n\n";
                }
                std::vector<std::pair<label, label> > zb;
                if (!st.extras.faceZones.empty())
                    for (const auto& pr : duplicateFaces(mesh)) {
                        const label z0 = st.faceZone[static_cast<std::size_t>(pr.first)];
                        if (z0 != -1 && zoneFaceType[static_cast<std::size_t>(z0)] == "internal" &&
                            z0 == st.faceZone[static_cast<std::size_t>(pr.second)])
                            zb.push_back(pr);
                    }
                // (OpenFOAM 13: only when there are baffles, with their count.)
                if (of13 ? !zb.empty() : !st.extras.faceZones.empty()) {
                    if (of13)
                        std::cout << "Converting " << zb.size() << " baffles back into zoned faces ...\n";
                    else
                        std::cout << "Converting baffles back into zoned faces ...\n";
                    if (!zb.empty()) {
                        TopoResult mr;
                        mergeBaffles(zb, &mr);
                        std::vector<label> cn(mr.cellMap.size());
                        std::vector<double> fr(mr.faceMap.size()), fw(mr.faceMap.size());
                        for (std::size_t c = 0; c < cn.size(); ++c)
                            cn[c] = saved.cellNLayers[static_cast<std::size_t>(mr.cellMap[c])];
                        for (std::size_t f = 0; f < fr.size(); ++f) {
                            fr[f] = saved.faceRealThickness[static_cast<std::size_t>(mr.faceMap[f])];
                            fw[f] = wanted[static_cast<std::size_t>(mr.faceMap[f])];
                        }
                        saved.cellNLayers = std::move(cn);
                        saved.faceRealThickness = std::move(fr);
                        wanted = std::move(fw);
                    }
                    std::cout << "Converted baffles in = " << timer.increment() << " s\n\n\n";
                }
                // snappyLayerDriver::writeLayerData.
                if (writeLayerSets) {
                    const std::string tname = overwrite ? "constant" : io::timeName(timeValue, control);
                    const fs::path setsDir = (overwrite ? meshDir : root / tname / "polyMesh") / "sets";
                    const std::string loc = tname + "/polyMesh/sets";
                    fs::create_directories(setsDir);
                    const io::WriteOptions wo = control.writeOptions();
                    auto writeSet = [&](const char* cls, const char* name, const std::vector<label>& members) {
                        // HashSet::writeKeys: never uniform, never binary.
                        // OpenFOAM 13 writes the HashTable form: always a
                        // block, each key followed by a space.
                        const std::vector<label> keys =
                            labelHashSetOrder(members, static_cast<label>(members.size()), of13);
                        std::string body;
                        if (of13) {
                            body = "\n" + std::to_string(keys.size()) + "\n(\n";
                            for (label k : keys) body += std::to_string(k) + " \n";
                            body += ")";
                        } else if (keys.size() <= 10) {
                            body = std::to_string(keys.size()) + "(";
                            for (std::size_t i = 0; i < keys.size(); ++i)
                                body += (i ? " " : "") + std::to_string(keys[i]);
                            body += ")";
                        } else {
                            body = "\n" + std::to_string(keys.size()) + "\n(\n";
                            for (label k : keys) body += std::to_string(k) + "\n";
                            body += ")\n";
                        }
                        io::writeFileContents((setsDir / name).string(),
                                              ofHeader(cls, loc, name, wo) + body + io::fileFooter(), wo.compress);
                    };
                    std::vector<label> added, layerFaces;
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (saved.cellNLayers[static_cast<std::size_t>(c)] > 0) added.push_back(c);
                    for (label f = 0; f < mesh.nInternalFaces(); ++f)
                        if (saved.faceRealThickness[static_cast<std::size_t>(f)] > 0) layerFaces.push_back(f);
                    std::cout << "Writing " << added.size() << " added cells to cellSet addedCells\n";
                    writeSet("cellSet", "addedCells", added);
                    std::cout << "Writing " << layerFaces.size() << " faces inside added layer to faceSet layerFaces\n";
                    writeSet("faceSet", "layerFaces", layerFaces);
                }
                if (writeLayerFields) {
                    std::cout << "\nWriting fields with layer information:\n";
                    const std::string tdir = io::timeName(overwrite ? control.startTime : timeValue, control);
                    fs::create_directories(root / tdir);
                    const std::size_t nPatches = mesh.patches.size();
                    std::vector<char> isLayerPatch(nPatches, 0);
                    for (label pi : patchIDs) isLayerPatch[static_cast<std::size_t>(pi)] = 1;
                    auto patchVals = [&](auto fn) {
                        std::vector<std::vector<double> > pv(nPatches);
                        for (std::size_t pi = 0; pi < nPatches; ++pi) {
                            const Patch& pt = mesh.patches[pi];
                            pv[pi].assign(static_cast<std::size_t>(pt.size), 0.0);
                            if (!isLayerPatch[pi]) continue;
                            for (label i = 0; i < pt.size; ++i) pv[pi][static_cast<std::size_t>(i)] = fn(pt.start + i);
                        }
                        return pv;
                    };
                    {
                        std::vector<double> v(static_cast<std::size_t>(mesh.nCells));
                        for (std::size_t c = 0; c < v.size(); ++c) v[c] = double(saved.cellNLayers[c]);
                        const auto pv = patchVals([&](label f) {
                            return double(
                                saved.cellNLayers[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])]);
                        });
                        std::cout << "    nSurfaceLayers    : actual number of layers\n";
                        // OpenFOAM 13 sets only the patch values.
                        if (of13) std::fill(v.begin(), v.end(), 0.0);
                        writeScalarField(tdir, "volScalarField", "nSurfaceLayers", v, "fixedValue", &pv);
                    }
                    const std::vector<double> zero(static_cast<std::size_t>(mesh.nCells), 0.0);
                    {
                        const auto pv =
                            patchVals([&](label f) { return saved.faceRealThickness[static_cast<std::size_t>(f)]; });
                        std::cout << "    thickness         : overall layer thickness\n";
                        writeScalarField(tdir, "volScalarField", "thickness", zero, "fixedValue", &pv);
                    }
                    {
                        const auto pv = patchVals([&](label f) {
                            const std::size_t k = static_cast<std::size_t>(f);
                            return wanted[k] > fk::vSmall() ? saved.faceRealThickness[k] / wanted[k] : 0.0;
                        });
                        std::cout
                            << "    thicknessFraction : overall layer thickness (fraction of desired thickness)\n";
                        writeScalarField(tdir, "volScalarField", "thicknessFraction", zero, "fixedValue", &pv);
                    }
                    std::cout << "\n";
                }
                if (of13) printLayerData();
            }
        };
        if (wantSnap) {
            if (!overwrite) timeValue += control.deltaT;
            if (doSnap(false)) doSnap(true);
            if (!keepPatches && !wantLayers) removeEmptyPatches();
            writeMesh("Snapped mesh");
            std::cout << "Mesh snapped in = " << timer.increment() << " s.\n";
        }
        if (wantLayers) {
            doLayers();
            if (!keepPatches) removeEmptyPatches();
            writeMesh("Layer mesh");
            std::cout << "Layers added in = " << timer.increment() << " s.\n";
        }
        const io::WriteOptions wo = control.writeOptions();

        // Final check.
        std::cout << "Checking final mesh ...\n";
        {
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            std::vector<label> all(static_cast<std::size_t>(mesh.nFaces()));
            std::iota(all.begin(), all.end(), 0);
            std::vector<char> wrong;
            std::vector<label> order;
            std::string log;
            const label nErrors = quality::checkMesh(mesh, g, cells, qc, all, {}, wrong, log, &order);
            std::cout << log;
            if (nErrors > 0) {
                std::cout << "Finished meshing with " << nErrors
                          << " illegal faces (concave, zero area or negative cell pyramid volume)\n";
                // faceSet(mesh, "wrongFaces", nFaces/100) is written in hash order.
                const std::vector<label> labels = labelHashSetOrder(order, mesh.nFaces() / 100);
                io::WriteOptions o = wo;
                o.binary = false;
                fs::create_directories(outDir / "sets");
                std::string s = io::fileHeader("faceSet", location0 + "/sets", "wrongFaces", o);
                s += labelListText(labels);
                s += io::fileFooter();
                io::writeFileContents((outDir / "sets" / "wrongFaces").string(), s, false);
            } else {
                std::cout << "Finished meshing without any errors\n";
            }
        }
        std::cout << "Finished meshing in = " << timer.elapsed() << " s.\nEnd\n\n";
    } catch (const io::UnsupportedError& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMesh):\n" << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        // (OpenFOAM 13's hexRef8 stops too: refused, not approximated.)
        if (std::string(e.what()).rfind("refining a cell that is not a hexahedron", 0) == 0) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMesh):\nunsupported [snappyHexMesh]: " << e.what()
                      << "\n";
            return 2;
        }
        std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMesh):\n" << e.what() << "\n";
        return 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
