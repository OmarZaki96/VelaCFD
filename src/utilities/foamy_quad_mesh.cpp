// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// vela foamyQuadMesh: a two-dimensional conformal Voronoi mesher that reads
// OpenFOAM's system/foamyQuadMeshDict and writes the same kind of result
// (a polyMesh whose faces are edges, "polyMesh2D", plus MeshedSurface.obj),
// so the tutorial workflow (surfaceFeatureExtract, foamyQuadMesh,
// extrude2DMesh, checkMesh) runs unchanged.
//
// It is Vela's own algorithm, not a copy of OpenFOAM's: OpenFOAM's output
// depends on CGAL's internal ordering and random seeding, so matching it
// point for point is not possible. The mesh is built as follows.
//  - The conformation surfaces are cut by the plane z = locationInMesh.z;
//    the cut is the domain boundary (meshableSide inside/outside per
//    surface, as OpenFOAM decides it). Corners are where feature edges of
//    the surface's extendedFeatureEdgeMesh cross the plane.
//  - The cell size field is OpenFOAM's shapeControlFunctions
//    (searchableSurfaceControl with uniform, uniformDistance,
//    linearDistance and surfaceOffsetLinearDistance sizes, uniformValue
//    surface sizes, priorities), sampled on a background grid.
//  - The boundary is divided into edges of the local size. Every boundary
//    node gets a circle; the two crossing points of the circles of
//    neighbouring nodes are a mirrored pair of Voronoi generators, so the
//    Voronoi edge between them is exactly that boundary edge and the
//    nodes are Voronoi vertices (corners included).
//  - Interior generators are seeded with the target density and moved by
//    density-weighted Lloyd iterations (a centroidal Voronoi tessellation)
//    for the controlDict's number of time steps, stopping early once the
//    largest move is below 1% of the local size.
//  - Short Voronoi edges are collapsed (shortEdgeFilter factors), keeping
//    every cell convex.
#include "vela/utilities/foamy_quad_mesh.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "delaunay_2d.hpp"
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "meshed_surface_io.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runFoamyQuadMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela foamyQuadMesh):\nunsupported [foamyQuadMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "foamyQuadMesh";
using delaunay::P2;

inline P2 operator+(P2 a, P2 b) { return {a.x + b.x, a.y + b.y}; }
inline P2 operator-(P2 a, P2 b) { return {a.x - b.x, a.y - b.y}; }
inline P2 operator*(double s, P2 a) { return {s * a.x, s * a.y}; }
inline double dot(P2 a, P2 b) { return a.x * b.x + a.y * b.y; }
inline double cross(P2 a, P2 b) { return a.x * b.y - a.y * b.x; }
inline double norm(P2 a) { return std::sqrt(dot(a, a)); }

// splitmix64: a portable, seeded random sequence.
struct Rng {
    std::uint64_t s;
    explicit Rng(std::uint64_t seed) : s(seed) {}
    std::uint64_t next() {
        std::uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform() { return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0); }
};

Vec3 readVec(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& t = d.lookupStream(key);
    std::vector<double> v;
    for (const auto& tk : t)
        if (tk.isNumber()) v.push_back(tk.number());
    if (v.size() != 3) throw std::runtime_error("cannot read vector " + key + " in " + d.path());
    return Vec3{v[0], v[1], v[2]};
}

// ---------------------------------------------------------------------------
// Geometry: triangulated surfaces and boxes.

struct Segment {
    P2 a, b;
    int region = 0;  // local region of the surface
};

struct Geometry {
    std::string key, name, type;  // type: tri or box
    // tri
    std::vector<Vec3> pts;
    std::vector<std::array<int, 3> > tris;
    std::vector<int> triRegion;
    std::vector<std::string> regionNames;  // global names (patch names)
    octree::Tree tree;
    bool closed = false;
    bool inward = false;  // normals point into the closed volume
    // box
    Vec3 bmin{}, bmax{};
    // The cut by the plane: segments, and per segment the surface edges
    // its two ends lie on.
    std::vector<Segment> segs;
    std::vector<std::array<std::array<int, 2>, 2> > segEdges;
    // Row buckets for the parity test.
    double y0 = 0, dy = 1;
    std::vector<std::vector<int> > rows;

    bool hasVolumeType() const { return type == "box" || closed; }

    // Nearest point on the surface within sqrt(distSqr); false if none.
    bool nearest(const Vec3& p, double distSqr, Vec3& hit) const {
        if (type == "box") {
            Vec3 q{std::clamp(p.x, bmin.x, bmax.x), std::clamp(p.y, bmin.y, bmax.y), std::clamp(p.z, bmin.z, bmax.z)};
            const bool inside = q.x == p.x && q.y == p.y && q.z == p.z;
            if (inside) {
                // Nearest face.
                const double d[6] = {p.x - bmin.x, bmax.x - p.x, p.y - bmin.y,
                                     bmax.y - p.y, p.z - bmin.z, bmax.z - p.z};
                int k = 0;
                for (int i = 1; i < 6; ++i)
                    if (d[i] < d[k]) k = i;
                if (k == 0) q.x = bmin.x;
                if (k == 1) q.x = bmax.x;
                if (k == 2) q.y = bmin.y;
                if (k == 3) q.y = bmax.y;
                if (k == 4) q.z = bmin.z;
                if (k == 5) q.z = bmax.z;
            }
            const Vec3 dd = q - p;
            if (dot(dd, dd) > distSqr) return false;
            hit = q;
            return true;
        }
        Vec3 best{};
        const label t =
            tree.findNearest(p, distSqr, [&](const std::vector<label>& ids, const Vec3& smp, double& bd, label& bi) {
                for (label ti : ids) {
                    const auto& f = tris[static_cast<std::size_t>(ti)];
                    const Vec3 np =
                        trigeom::triNearest(pts[static_cast<std::size_t>(f[0])], pts[static_cast<std::size_t>(f[1])],
                                            pts[static_cast<std::size_t>(f[2])], smp);
                    const Vec3 dd = np - smp;
                    const double d2 = dot(dd, dd);
                    if (d2 < bd) {
                        bd = d2;
                        bi = ti;
                        best = np;
                    }
                }
            });
        if (t < 0) return false;
        hit = best;
        return true;
    }

    // Is the in-plane point inside the (closed) surface: parity of the cut.
    bool inside(const P2& p) const {
        if (type == "box") return p.x >= bmin.x && p.x <= bmax.x && p.y >= bmin.y && p.y <= bmax.y;
        if (rows.empty()) return inward;
        const long r = static_cast<long>(std::floor((p.y - y0) / dy));
        if (r < 0 || r >= static_cast<long>(rows.size())) return inward;
        bool in = false;
        for (int s : rows[static_cast<std::size_t>(r)]) {
            const Segment& g = segs[static_cast<std::size_t>(s)];
            // Half-open crossing rule in y.
            if ((g.a.y > p.y) != (g.b.y > p.y)) {
                const double x = g.a.x + (p.y - g.a.y) * (g.b.x - g.a.x) / (g.b.y - g.a.y);
                if (x > p.x) in = !in;
            }
        }
        return in != inward;
    }

    void buildRows() {
        rows.clear();
        if (segs.empty()) return;
        double ymin = 1e300, ymax = -1e300;
        for (const auto& s : segs) {
            ymin = std::min({ymin, s.a.y, s.b.y});
            ymax = std::max({ymax, s.a.y, s.b.y});
        }
        const std::size_t n = std::clamp<std::size_t>(segs.size() / 4, 1, 4096);
        y0 = ymin;
        dy = std::max((ymax - ymin) / static_cast<double>(n), 1e-300);
        rows.assign(n, {});
        for (std::size_t i = 0; i < segs.size(); ++i) {
            const double lo = std::min(segs[i].a.y, segs[i].b.y), hi = std::max(segs[i].a.y, segs[i].b.y);
            const long r0 =
                std::clamp<long>(static_cast<long>(std::floor((lo - y0) / dy)), 0, static_cast<long>(n) - 1);
            const long r1 =
                std::clamp<long>(static_cast<long>(std::floor((hi - y0) / dy)), 0, static_cast<long>(n) - 1);
            for (long r = r0; r <= r1; ++r) rows[static_cast<std::size_t>(r)].push_back(static_cast<int>(i));
        }
    }
};

// Cut a triangulated surface by z = z0. A vertex exactly on the plane
// counts as above it, so every cut point lies inside a surface edge.
void slice(Geometry& g, double z0) {
    g.segs.clear();
    g.segEdges.clear();
    auto above = [&](int v) { return g.pts[static_cast<std::size_t>(v)].z >= z0; };
    auto cutPoint = [&](int i, int j) {
        if (i > j) std::swap(i, j);
        const Vec3& a = g.pts[static_cast<std::size_t>(i)];
        const Vec3& b = g.pts[static_cast<std::size_t>(j)];
        const double t = (z0 - a.z) / (b.z - a.z);
        return P2{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
    };
    for (std::size_t t = 0; t < g.tris.size(); ++t) {
        const auto& f = g.tris[t];
        std::vector<std::array<int, 2> > cut;
        for (int k = 0; k < 3; ++k) {
            const int i = f[static_cast<std::size_t>(k)], j = f[static_cast<std::size_t>((k + 1) % 3)];
            if (above(i) != above(j)) cut.push_back({std::min(i, j), std::max(i, j)});
        }
        if (cut.size() != 2) continue;
        Segment s;
        s.a = cutPoint(cut[0][0], cut[0][1]);
        s.b = cutPoint(cut[1][0], cut[1][1]);
        s.region = g.triRegion[t];
        g.segs.push_back(s);
        g.segEdges.push_back({cut[0], cut[1]});
    }
    g.buildRows();
}

// ---------------------------------------------------------------------------
// Cell size controls (searchableSurfaceControl).

struct SizeFunction {
    const Geometry* geom = nullptr;
    enum class Kind { uniform, uniformDistance, linearDistance, surfaceOffsetLinearDistance } kind{};
    enum class Side { inside, outside, both } side = Side::both;
    int priority = 0;
    double surfaceSize = 0;
    double distance = 0, distanceCellSize = 0, surfaceOffset = 0, totalDistance = 0;

    double reach2() const {
        switch (kind) {
            case Kind::uniform:
                return 1e300;
            case Kind::uniformDistance:
            case Kind::linearDistance:
                return distance * distance;
            case Kind::surfaceOffsetLinearDistance:
                return totalDistance * totalDistance;
        }
        return 0;
    }
    double sizeAt(double d) const {
        switch (kind) {
            case Kind::uniform:
            case Kind::uniformDistance:
                return surfaceSize;
            case Kind::linearDistance:
                return (distanceCellSize - surfaceSize) / distance * d + surfaceSize;
            case Kind::surfaceOffsetLinearDistance: {
                if (d <= surfaceOffset) return surfaceSize;
                const double grad = (distanceCellSize - surfaceSize) / (totalDistance - surfaceOffset);
                return grad * d + (surfaceSize - grad * surfaceOffset);
            }
        }
        return surfaceSize;
    }
    bool cellSize(const Vec3& p, double& size) const {
        Vec3 hit;
        if (!geom->nearest(p, reach2(), hit)) return false;
        const Vec3 dd = p - hit;
        const double dist = std::sqrt(dot(dd, dd));
        if (side == Side::both) {
            size = sizeAt(dist);
            return true;
        }
        if (dist < 1e-10) {
            size = sizeAt(0);
            return true;
        }
        const bool in = geom->inside(P2{p.x, p.y});
        if ((side == Side::inside && in) || (side == Side::outside && !in)) {
            size = sizeAt(dist);
            return true;
        }
        return false;
    }
};

struct SizeField {
    double defaultSize = 1;
    std::vector<SizeFunction> functions;
    double z0 = 0;
    // Background grid.
    double gx0 = 0, gy0 = 0, gh = 1;
    long nx = 0, ny = 0;
    std::vector<float> grid;

    double evaluate(const P2& q) const {
        const Vec3 p{q.x, q.y, z0};
        double size = defaultSize;
        long prio = std::numeric_limits<long>::min();
        for (const SizeFunction& f : functions) {
            if (f.priority < prio) continue;
            double s = -1;
            if (!f.cellSize(p, s)) continue;
            if (f.priority == prio) {
                size = std::min(size, s);
            } else {
                size = s;
                prio = f.priority;
            }
        }
        return size;
    }
    void build(double xmin, double ymin, double xmax, double ymax, double hmin) {
        const double span = std::max(xmax - xmin, ymax - ymin);
        gh = std::max(0.5 * hmin, span / 2048.0);
        const double pad = 2 * gh;
        gx0 = xmin - pad;
        gy0 = ymin - pad;
        nx = static_cast<long>(std::ceil((xmax - xmin + 2 * pad) / gh)) + 1;
        ny = static_cast<long>(std::ceil((ymax - ymin + 2 * pad) / gh)) + 1;
        while (nx * ny > 6000000) {
            gh *= 1.25;
            nx = static_cast<long>(std::ceil((xmax - xmin + 2 * pad) / gh)) + 1;
            ny = static_cast<long>(std::ceil((ymax - ymin + 2 * pad) / gh)) + 1;
        }
        grid.assign(static_cast<std::size_t>(nx * ny), 0.f);
        std::vector<char> in(static_cast<std::size_t>(nx * ny), 0);
        for (long j = 0; j < ny; ++j)
            for (long i = 0; i < nx; ++i) {
                const P2 p{gx0 + static_cast<double>(i) * gh, gy0 + static_cast<double>(j) * gh};
                const std::size_t k = static_cast<std::size_t>(j * nx + i);
                in[k] = inDomain(p) ? 1 : 0;
                if (in[k]) grid[k] = static_cast<float>(evaluate(p));
            }
        // Outside the domain: the smallest value of the neighbouring nodes
        // inside (two layers), so interpolation next to the boundary sees
        // only the inside field (sizes may jump across the surface).
        for (int layer = 0; layer < 2; ++layer) {
            std::vector<std::size_t> setNow;
            std::vector<float> val;
            for (long j = 0; j < ny; ++j)
                for (long i = 0; i < nx; ++i) {
                    const std::size_t k = static_cast<std::size_t>(j * nx + i);
                    if (in[k]) continue;
                    float best = 0;
                    bool any = false;
                    for (long b = std::max(0L, j - 1); b <= std::min(ny - 1, j + 1); ++b)
                        for (long a = std::max(0L, i - 1); a <= std::min(nx - 1, i + 1); ++a) {
                            const std::size_t q = static_cast<std::size_t>(b * nx + a);
                            if (!in[q]) continue;
                            if (!any || grid[q] < best) best = grid[q];
                            any = true;
                        }
                    if (any) {
                        setNow.push_back(k);
                        val.push_back(best);
                    }
                }
            for (std::size_t m = 0; m < setNow.size(); ++m) {
                grid[setNow[m]] = val[m];
                in[setNow[m]] = 1;
            }
        }
        for (long j = 0; j < ny; ++j)
            for (long i = 0; i < nx; ++i) {
                const std::size_t k = static_cast<std::size_t>(j * nx + i);
                if (!in[k])
                    grid[k] = static_cast<float>(
                        evaluate(P2{gx0 + static_cast<double>(i) * gh, gy0 + static_cast<double>(j) * gh}));
            }
    }
    std::function<bool(const P2&)> inDomain;
    double operator()(const P2& p) const {
        double fx = (p.x - gx0) / gh, fy = (p.y - gy0) / gh;
        fx = std::clamp(fx, 0.0, static_cast<double>(nx - 1) - 1e-9);
        fy = std::clamp(fy, 0.0, static_cast<double>(ny - 1) - 1e-9);
        const long i = static_cast<long>(fx), j = static_cast<long>(fy);
        const double u = fx - static_cast<double>(i), v = fy - static_cast<double>(j);
        auto at = [&](long a, long b) { return static_cast<double>(grid[static_cast<std::size_t>(b * nx + a)]); };
        return (1 - u) * (1 - v) * at(i, j) + u * (1 - v) * at(i + 1, j) + (1 - u) * v * at(i, j + 1) +
               u * v * at(i + 1, j + 1);
    }
};

// ---------------------------------------------------------------------------
// The domain boundary: oriented loops (domain on the left), corners.

struct Loop {
    std::vector<P2> pts;       // closed polyline, pts[i] -> pts[i+1]
    std::vector<int> patch;    // per polyline edge: global patch index
    std::vector<char> corner;  // per point
    std::vector<double> cum;   // arc length at each point (size n + 1)
    double length = 0;

    void measure() {
        cum.assign(pts.size() + 1, 0.0);
        for (std::size_t k = 0; k < pts.size(); ++k) cum[k + 1] = cum[k] + norm(pts[(k + 1) % pts.size()] - pts[k]);
        length = cum.back();
    }
    // The point at arc length s (taken modulo the length).
    P2 at(double sArc) const {
        sArc = std::fmod(sArc, length);
        if (sArc < 0) sArc += length;
        const std::size_t k = std::min<std::size_t>(
            static_cast<std::size_t>(std::upper_bound(cum.begin(), cum.end(), sArc) - cum.begin()) - 1, pts.size() - 1);
        const double l = cum[k + 1] - cum[k];
        const double f = l > 0 ? (sArc - cum[k]) / l : 0.0;
        return pts[k] + f * (pts[(k + 1) % pts.size()] - pts[k]);
    }
};

struct BoundaryNode {
    P2 p;
    double r = 0;
    double scale = 1;  // radius reduction near acute corners
    double s = 0;      // arc length along its loop
    bool corner = false;
};

// A boundary edge between nodes k and k+1 of a chain, and its patch.
struct Chain {
    std::vector<BoundaryNode> nodes;  // closed: last edge goes back to node 0
    std::vector<int> patch;           // per edge
    const Loop* loop = nullptr;
};

// Point lookup by grid hashing for merging near-coincident points.
struct PointGrid {
    double cell;
    std::map<std::pair<long, long>, std::vector<int> > bins;
    explicit PointGrid(double c) : cell(c) {}
    std::pair<long, long> key(const P2& p) const {
        return {static_cast<long>(std::floor(p.x / cell)), static_cast<long>(std::floor(p.y / cell))};
    }
    int find(const std::vector<P2>& pts, const P2& p, double tol) const {
        const auto [kx, ky] = key(p);
        for (long a = kx - 1; a <= kx + 1; ++a)
            for (long b = ky - 1; b <= ky + 1; ++b) {
                const auto it = bins.find({a, b});
                if (it == bins.end()) continue;
                for (int i : it->second)
                    if (norm(pts[static_cast<std::size_t>(i)] - p) <= tol) return i;
            }
        return -1;
    }
    void add(const P2& p, int i) { bins[key(p)].push_back(i); }
};

// Spatial hash of boundary circles: is a point inside any circle.
struct CircleGrid {
    double cell = 1;
    std::map<std::pair<long, long>, std::vector<int> > bins;
    const std::vector<std::pair<P2, double> >* circles = nullptr;
    void build(const std::vector<std::pair<P2, double> >& c) {
        circles = &c;
        double rmax = 0;
        for (const auto& x : c) rmax = std::max(rmax, x.second);
        cell = std::max(rmax, 1e-300);
        bins.clear();
        for (std::size_t i = 0; i < c.size(); ++i) {
            const P2& p = c[i].first;
            bins[{static_cast<long>(std::floor(p.x / cell)), static_cast<long>(std::floor(p.y / cell))}].push_back(
                static_cast<int>(i));
        }
    }
    // The circle that contains p deepest (largest r - dist), or -1.
    int inside(const P2& p, double margin) const {
        const long kx = static_cast<long>(std::floor(p.x / cell)), ky = static_cast<long>(std::floor(p.y / cell));
        int best = -1;
        double depth = 0;
        for (long a = kx - 1; a <= kx + 1; ++a)
            for (long b = ky - 1; b <= ky + 1; ++b) {
                const auto it = bins.find({a, b});
                if (it == bins.end()) continue;
                for (int i : it->second) {
                    const auto& c = (*circles)[static_cast<std::size_t>(i)];
                    const double d = c.second * (1 + margin) - norm(p - c.first);
                    if (d > depth) {
                        depth = d;
                        best = i;
                    }
                }
            }
        return best;
    }
};

// ---------------------------------------------------------------------------

struct Options {
    std::string caseDir = ".";
    bool overwrite = false;
};

int run(const Options& opt) {
    const auto tStart = std::chrono::steady_clock::now();
    const fs::path root(opt.caseDir);
    const io::ControlDict control = io::readControlDict(opt.caseDir);
    io::ParseOptions po;
    po.caseDir = opt.caseDir;
    const io::Dictionary dict = io::readDictionary((root / "system" / "foamyQuadMeshDict").string(), po);
    std::cout << "Create time\n\n";

    const io::Dictionary& sefDict = dict.subDict("shortEdgeFilter");
    const io::Dictionary& extrusionDict = dict.subDict("extrusion");
    if (extrusionDict.get<bool>("extrude"))
        io::refuse(kTool, "extrusion { extrude on; } (extrude with vela extrude2DMesh afterwards)");
    const io::Dictionary& conf = dict.subDict("surfaceConformation");
    const io::Dictionary& motion = dict.subDict("motionControl");
    if (motion.getOrDefault<bool>("objOutput", false)) io::refuse(kTool, "objOutput yes (debug OBJ dumps)");
    const bool meshedSurfaceOutput = motion.getOrDefault<bool>("meshedSurfaceOutput", false);
    const double minCellSize = motion.get<double>("minCellSize");
    const Vec3 locationInMesh = readVec(conf, "locationInMesh");
    const double z0 = locationInMesh.z;
    if (conf.found("additionalFeatures") && !conf.subDict("additionalFeatures").empty())
        io::refuse(kTool, "additionalFeatures");

    // Geometry.
    const io::Dictionary& geomDict = dict.subDict("geometry");
    const bool singleRegionName = dict.getOrDefault<bool>("singleRegionName", true);
    std::vector<std::unique_ptr<Geometry> > geoms;
    for (const io::Entry* e : geomDict.entries()) {
        if (!e->isDict()) throw std::runtime_error("Found non-dictionary entry " + e->keyword() + " in geometry");
        const io::Dictionary& gd = e->dict();
        auto g = std::make_unique<Geometry>();
        g->key = e->keyword();
        g->name = gd.getOrDefault<std::string>("name", g->key);
        const std::string type = gd.get<std::string>("type");
        std::vector<std::string> localNames;
        if (type == "triSurfaceMesh" || type == "closedTriSurfaceMesh") {
            g->type = "tri";
            const std::string path = (root / "constant" / "triSurface" / g->key).string();
            const TriSurfaceData d = readTriSurface(path, kTool);
            for (const auto& p : d.points) g->pts.push_back(Vec3{p[0], p[1], p[2]});
            g->tris = d.faces;
            g->triRegion = d.region;
            localNames = patchNames(d);
            // Closed: every edge has exactly two triangles.
            std::map<std::pair<int, int>, int> ec;
            for (const auto& f : g->tris)
                for (int k = 0; k < 3; ++k) {
                    int a = f[static_cast<std::size_t>(k)], b = f[static_cast<std::size_t>((k + 1) % 3)];
                    if (a > b) std::swap(a, b);
                    ++ec[{a, b}];
                }
            g->closed = type == "closedTriSurfaceMesh" || !ec.empty();
            for (const auto& kv : ec)
                if (kv.second != 2 && type != "closedTriSurfaceMesh") g->closed = false;
            // Side by the triangle normals, as getVolumeType: a closed
            // surface with negative enclosed volume has inward normals.
            if (g->closed) {
                double vol = 0;
                for (const auto& f : g->tris) {
                    const Vec3& a = g->pts[static_cast<std::size_t>(f[0])];
                    const Vec3& b = g->pts[static_cast<std::size_t>(f[1])];
                    const Vec3& c = g->pts[static_cast<std::size_t>(f[2])];
                    vol += dot(a, vela::cross(b, c));
                }
                g->inward = vol < 0;
            }
            Geometry* gp = g.get();
            std::vector<Vec3> used;
            for (const auto& f : g->tris)
                for (int v : f) used.push_back(g->pts[static_cast<std::size_t>(v)]);
            if (!g->tris.empty())
                g->tree.build(
                    octree::searchDomain(used), static_cast<label>(g->tris.size()),
                    [gp](label t, const octree::Box& b) {
                        const auto& f = gp->tris[static_cast<std::size_t>(t)];
                        return trigeom::triOverlapsBox(gp->pts[static_cast<std::size_t>(f[0])],
                                                       gp->pts[static_cast<std::size_t>(f[1])],
                                                       gp->pts[static_cast<std::size_t>(f[2])], b);
                    },
                    10);
            slice(*g, z0);
        } else if (type == "searchableBox" || type == "box") {
            g->type = "box";
            g->bmin = readVec(gd, "min");
            g->bmax = readVec(gd, "max");
            localNames = {"region0"};
        } else {
            io::refuse(kTool, "geometry '" + g->name + "' of type " + type +
                                  " (triSurfaceMesh, closedTriSurfaceMesh and box are supported)");
        }
        g->regionNames.resize(localNames.size());
        if (singleRegionName && localNames.size() == 1) {
            g->regionNames[0] = g->name;
        } else {
            for (std::size_t r = 0; r < localNames.size(); ++r) g->regionNames[r] = g->name + "_" + localNames[r];
        }
        if (const io::Dictionary* rd = gd.findDict("regions")) {
            for (const io::Entry* re : rd->entries()) {
                if (!re->isDict()) continue;
                const auto it = std::find(localNames.begin(), localNames.end(), re->keyword());
                if (it == localNames.end())
                    throw std::runtime_error("Unknown region name " + re->keyword() + " for surface " + g->name);
                g->regionNames[static_cast<std::size_t>(it - localNames.begin())] = re->dict().get<std::string>("name");
            }
        }
        geoms.push_back(std::move(g));
    }
    auto findGeom = [&](const std::string& name) -> Geometry* {
        for (auto& g : geoms)
            if (g->name == name) return g.get();
        return nullptr;
    };

    // Conformation surfaces (geometry order), their patches and sides.
    const io::Dictionary& conformDict = conf.subDict("geometryToConformTo");
    struct Conform {
        Geometry* g;
        bool meshInside = true;
        int patchStart = 0;
        std::set<std::pair<int, int> > featureEdges;  // surface vertex pairs
    };
    std::vector<Conform> conforms;
    std::vector<std::string> patchNames;
    for (auto& g : geoms) {
        const io::Entry* ce = conformDict.findEntry(g->name, false, true);
        if (!ce || !ce->isDict()) continue;
        const io::Dictionary& cd = ce->dict();
        Conform c;
        c.g = g.get();
        if (g->type != "tri") io::refuse(kTool, "conforming to a " + g->type + " (triangulated surfaces only)");
        if (cd.found("faceZone")) io::refuse(kTool, "faceZone in geometryToConformTo");
        if (cd.found("regions")) io::refuse(kTool, "per-region settings in geometryToConformTo");
        if (cd.found("patchInfo")) io::refuse(kTool, "patchInfo in geometryToConformTo");
        const std::string side = cd.getOrDefault<std::string>("meshableSide", "inside");
        if (side == "inside")
            c.meshInside = true;
        else if (side == "outside")
            c.meshInside = false;
        else
            io::refuse(kTool, "meshableSide " + side + " (inside and outside are supported)");
        if (!g->closed) io::refuse(kTool, "conforming to the open surface " + g->name);
        const std::string method = cd.getOrDefault<std::string>("featureMethod", "none");
        if (method == "extendedFeatureEdgeMesh") {
            const std::string file = cd.get<std::string>("extendedFeatureEdgeMesh");
            const fs::path path = root / "constant" / "extendedFeatureEdgeMesh" / file;
            if (!fs::exists(path))
                throw std::runtime_error("cannot find " + path.string() + " (run surfaceFeatureExtract first)");
            const std::string raw = io::readFileContents(path.string());
            std::size_t pos = 0;
            const std::size_t h = raw.find("FoamFile");
            if (h != std::string::npos) {
                const std::size_t close = raw.find('}', h);
                if (raw.substr(h, close - h).find("binary") != std::string::npos)
                    io::refuse(kTool, "binary extendedFeatureEdgeMesh files");
                pos = close + 1;
            }
            const io::TokenList tk = io::tokenize(std::string_view(raw).substr(pos), path.string());
            std::size_t i = 0;
            auto num = [&]() {
                if (i >= tk.size() || !tk[i].isNumber()) throw std::runtime_error("cannot read " + path.string());
                return tk[i++].number();
            };
            auto expect = [&](char ch) {
                if (i >= tk.size() || !tk[i].isPunct(ch)) throw std::runtime_error("cannot read " + path.string());
                ++i;
            };
            std::vector<Vec3> fp;
            const long np = static_cast<long>(num());
            expect('(');
            for (long k = 0; k < np; ++k) {
                expect('(');
                const double x = num(), y = num(), z = num();
                expect(')');
                fp.push_back(Vec3{x, y, z});
            }
            expect(')');
            const long ne = static_cast<long>(num());
            expect('(');
            // Feature points matched to surface vertices.
            double span = 0;
            for (const Vec3& p : g->pts) span = std::max({span, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
            const double tol = 1e-5 * std::max(span, 1e-300);
            std::vector<int> toSurf(fp.size(), -1);
            for (std::size_t k = 0; k < fp.size(); ++k) {
                double best = tol * tol;
                for (std::size_t v = 0; v < g->pts.size(); ++v) {
                    const Vec3 d = g->pts[v] - fp[k];
                    const double d2 = dot(d, d);
                    if (d2 <= best) {
                        best = d2;
                        toSurf[k] = static_cast<int>(v);
                    }
                }
            }
            for (long k = 0; k < ne; ++k) {
                expect('(');
                const long a = static_cast<long>(num()), b = static_cast<long>(num());
                expect(')');
                int sa = toSurf[static_cast<std::size_t>(a)], sb = toSurf[static_cast<std::size_t>(b)];
                if (sa < 0 || sb < 0) continue;
                if (sa > sb) std::swap(sa, sb);
                c.featureEdges.insert({sa, sb});
            }
        } else if (method != "none") {
            io::refuse(kTool, "featureMethod " + method + " (extendedFeatureEdgeMesh and none are supported)");
        }
        c.patchStart = static_cast<int>(patchNames.size());
        for (const auto& n : g->regionNames) patchNames.push_back(n);
        conforms.push_back(std::move(c));
    }
    for (const io::Entry* e : conformDict.entries()) {
        bool known = false;
        for (const auto& c : conforms)
            if (e->matches(c.g->name)) known = true;
        if (!known)
            throw std::runtime_error("Not all entries in conformationSurfaces dictionary were used: " + e->keyword());
    }
    if (conforms.empty()) throw std::runtime_error("No surfaces to conform to in geometryToConformTo");
    const int defaultPatch = static_cast<int>(patchNames.size());
    patchNames.push_back("CV2D_default_patch");

    auto inDomain = [&](const P2& p) {
        for (const auto& c : conforms)
            if (c.g->inside(p) != c.meshInside) return false;
        return true;
    };

    // Sizes.
    SizeField size;
    size.defaultSize = minCellSize;
    size.z0 = z0;
    double hmin = minCellSize;
    if (const io::Dictionary* scf = motion.findDict("shapeControlFunctions")) {
        for (const io::Entry* e : scf->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& fd = e->dict();
            const std::string type = fd.get<std::string>("type");
            if (type != "searchableSurfaceControl")
                io::refuse(kTool, "shape control function type " + type + " (searchableSurfaceControl only)");
            Geometry* g = findGeom(e->keyword());
            if (!g) throw std::runtime_error("shapeControlFunctions entry " + e->keyword() + " is not a geometry");
            if (fd.found("regions")) io::refuse(kTool, "per-region shape control functions");
            SizeFunction f;
            f.geom = g;
            f.priority = fd.get<int>("priority");
            const std::string mode = fd.get<std::string>("mode");
            if (g->hasVolumeType()) {
                if (mode == "inside")
                    f.side = SizeFunction::Side::inside;
                else if (mode == "outside")
                    f.side = SizeFunction::Side::outside;
                else if (mode == "bothSides")
                    f.side = SizeFunction::Side::both;
                else
                    throw std::runtime_error("Unknown mode, expected: inside, outside or bothSides");
            } else {
                if (mode != "bothSides")
                    std::cout << "--> FOAM Warning : surface does not support volumeType, defaulting mode to "
                                 "bothSides.\n";
                f.side = SizeFunction::Side::both;
            }
            const std::string sfun = fd.get<std::string>("surfaceCellSizeFunction");
            if (sfun != "uniformValue") io::refuse(kTool, "surfaceCellSizeFunction " + sfun + " (uniformValue only)");
            const io::Dictionary* uv = fd.findDict("uniformValueCoeffs");
            const io::Dictionary& uvd = uv ? *uv : fd;
            f.surfaceSize = uvd.get<double>("surfaceCellSizeCoeff") * minCellSize;
            const std::string cfun = fd.get<std::string>("cellSizeFunction");
            const io::Dictionary* cc = fd.findDict(cfun + "Coeffs");
            const io::Dictionary& ccd = cc ? *cc : fd;
            if (cfun == "uniform") {
                f.kind = SizeFunction::Kind::uniform;
            } else if (cfun == "uniformDistance") {
                f.kind = SizeFunction::Kind::uniformDistance;
                f.distance = ccd.get<double>("distanceCoeff") * minCellSize;
            } else if (cfun == "linearDistance") {
                f.kind = SizeFunction::Kind::linearDistance;
                f.distanceCellSize = ccd.get<double>("distanceCellSizeCoeff") * minCellSize;
                f.distance = ccd.get<double>("distanceCoeff") * minCellSize;
            } else if (cfun == "surfaceOffsetLinearDistance") {
                f.kind = SizeFunction::Kind::surfaceOffsetLinearDistance;
                f.distanceCellSize = ccd.get<double>("distanceCellSizeCoeff") * minCellSize;
                f.surfaceOffset = ccd.get<double>("surfaceOffsetCoeff") * minCellSize;
                if (ccd.found("totalDistanceCoeff")) {
                    if (ccd.found("linearDistanceCoeff"))
                        throw std::runtime_error(
                            "totalDistanceCoeff and linearDistanceCoeff found, specify one or "
                            "other, not both.");
                    f.totalDistance = ccd.get<double>("totalDistanceCoeff") * minCellSize;
                } else if (ccd.found("linearDistanceCoeff")) {
                    f.totalDistance = ccd.get<double>("linearDistanceCoeff") * minCellSize + f.surfaceOffset;
                } else {
                    throw std::runtime_error("totalDistanceCoeff or linearDistanceCoeff not found.");
                }
            } else {
                io::refuse(kTool, "cellSizeFunction " + cfun +
                                      " (uniform, uniformDistance, linearDistance, surfaceOffsetLinearDistance)");
            }
            hmin = std::min(hmin, f.surfaceSize);
            if (f.distanceCellSize > 0) hmin = std::min(hmin, f.distanceCellSize);
            size.functions.push_back(f);
        }
    }
    if (hmin <= 0) throw std::runtime_error("cell sizes must be positive");

    // ---- The boundary: segments of every conformation surface whose two
    // sides differ in "in domain"; chained into loops with the domain on
    // the left.
    double xmin = 1e300, ymin = 1e300, xmax = -1e300, ymax = -1e300;
    for (const auto& c : conforms)
        for (const auto& s : c.g->segs) {
            xmin = std::min({xmin, s.a.x, s.b.x});
            xmax = std::max({xmax, s.a.x, s.b.x});
            ymin = std::min({ymin, s.a.y, s.b.y});
            ymax = std::max({ymax, s.a.y, s.b.y});
        }
    if (xmin > xmax) throw std::runtime_error("the plane z = " + std::to_string(z0) + " does not cut the surfaces");
    const double span = std::max(xmax - xmin, ymax - ymin);

    std::cout << "Cutting the surfaces at z = " << z0 << "\n";
    std::vector<Loop> loops;
    for (const auto& c : conforms) {
        const Geometry& g = *c.g;
        // Chain segments through their shared surface edges.
        std::map<std::array<int, 2>, std::vector<int> > byEdge;
        for (std::size_t s = 0; s < g.segs.size(); ++s)
            for (int e = 0; e < 2; ++e)
                byEdge[g.segEdges[s][static_cast<std::size_t>(e)]].push_back(static_cast<int>(s));
        for (const auto& kv : byEdge)
            if (kv.second.size() != 2) io::refuse(kTool, "a non-manifold cut of surface " + g.name + " by the plane");
        std::vector<char> used(g.segs.size(), 0);
        for (std::size_t s0 = 0; s0 < g.segs.size(); ++s0) {
            if (used[s0]) continue;
            // Walk: start at segment s0, end 0 -> end 1.
            std::vector<P2> pts;
            std::vector<std::array<int, 2> > ptEdge;
            std::vector<int> segOf;
            int s = static_cast<int>(s0);
            int entry = 0;  // the end we enter at
            for (std::size_t guard = 0; guard <= g.segs.size(); ++guard) {
                used[static_cast<std::size_t>(s)] = 1;
                const auto& se = g.segEdges[static_cast<std::size_t>(s)];
                const Segment& sg = g.segs[static_cast<std::size_t>(s)];
                pts.push_back(entry == 0 ? sg.a : sg.b);
                ptEdge.push_back(se[static_cast<std::size_t>(entry)]);
                segOf.push_back(s);
                const auto& exitEdge = se[static_cast<std::size_t>(1 - entry)];
                const auto& two = byEdge[exitEdge];
                const int nxt = two[0] == s ? two[1] : two[0];
                if (nxt == static_cast<int>(s0)) break;
                const auto& ne = g.segEdges[static_cast<std::size_t>(nxt)];
                entry = ne[0] == exitEdge ? 0 : 1;
                s = nxt;
            }
            // Drop zero-length edges (cut points that coincide).
            Loop L;
            const std::size_t n = pts.size();
            for (std::size_t k = 0; k < n; ++k) {
                if (norm(pts[(k + 1) % n] - pts[k]) <= 1e-12 * span) continue;
                L.pts.push_back(pts[k]);
                L.patch.push_back(c.patchStart + g.segs[static_cast<std::size_t>(segOf[k])].region);
                L.corner.push_back(c.featureEdges.count({ptEdge[k][0], ptEdge[k][1]}) ? 1 : 0);
            }
            if (L.pts.size() < 3) continue;
            // Domain side of the loop: test both sides of its longest edge.
            std::size_t kl = 0;
            double ll = 0;
            for (std::size_t k = 0; k < L.pts.size(); ++k) {
                const double l = norm(L.pts[(k + 1) % L.pts.size()] - L.pts[k]);
                if (l > ll) {
                    ll = l;
                    kl = k;
                }
            }
            const P2 a = L.pts[kl], b = L.pts[(kl + 1) % L.pts.size()];
            const P2 m = 0.5 * (a + b);
            const P2 t = (1.0 / ll) * (b - a);
            const P2 nl{-t.y, t.x};
            const double eps = std::min(1e-6 * span, 1e-3 * ll);
            const bool left = inDomain(m + eps * nl), right = inDomain(m - eps * nl);
            if (left == right) continue;  // not a domain boundary
            if (right) {
                // Reverse: points reversed, edge k becomes the old edge n-2-k.
                const std::size_t nn = L.pts.size();
                Loop R;
                for (std::size_t k = 0; k < nn; ++k) {
                    R.pts.push_back(L.pts[nn - 1 - k]);
                    R.corner.push_back(L.corner[nn - 1 - k]);
                    R.patch.push_back(L.patch[(2 * nn - 2 - k) % nn]);
                }
                L = std::move(R);
            }
            loops.push_back(std::move(L));
        }
    }
    if (loops.empty()) throw std::runtime_error("the cut of the surfaces encloses no domain");
    std::size_t nCorner = 0;
    for (const auto& L : loops)
        for (char c : L.corner) nCorner += static_cast<std::size_t>(c);
    std::cout << "    " << loops.size() << " boundary loop(s), " << nCorner << " feature corner(s)\n";

    std::cout << "Building the cell size field\n";
    size.inDomain = inDomain;
    size.build(xmin, ymin, xmax, ymax, hmin);

    // ---- Divide the loops into boundary edges of the local size.
    std::vector<Chain> chains;
    for (Loop& L : loops) L.measure();
    for (const Loop& L : loops) {
        const std::size_t n = L.pts.size();
        // Pieces between corners (the whole loop when it has none).
        std::vector<std::size_t> starts;
        for (std::size_t k = 0; k < n; ++k)
            if (L.corner[k]) starts.push_back(k);
        const bool smooth = starts.empty();
        if (smooth) starts.push_back(0);
        Chain C;
        for (std::size_t pc = 0; pc < starts.size(); ++pc) {
            const std::size_t k0 = starts[pc];
            const std::size_t k1 = smooth ? k0 + n : (pc + 1 < starts.size() ? starts[pc + 1] : starts[0] + n);
            // Sub-sample the piece: cumulative integral of 1/h along it.
            std::vector<P2> sp;
            std::vector<int> spPatch;  // patch of the step sp[i] -> sp[i+1]
            std::vector<double> spS;   // arc length of sp[i]
            std::vector<double> integ{0.0};
            for (std::size_t k = k0; k < k1; ++k) {
                const P2 a = L.pts[k % n], b = L.pts[(k + 1) % n];
                const double len = norm(b - a);
                const double ha = size.evaluate(a), hb = size.evaluate(b);
                const int ns = std::max(1, static_cast<int>(std::ceil(4 * len / std::min(ha, hb))));
                for (int j = 0; j < ns; ++j) {
                    const P2 p = a + (static_cast<double>(j) / ns) * (b - a);
                    const P2 q = a + (static_cast<double>(j + 1) / ns) * (b - a);
                    sp.push_back(p);
                    spS.push_back(L.cum[k % n] + (k >= n ? L.length : 0.0) + (static_cast<double>(j) / ns) * len);
                    spPatch.push_back(L.patch[k % n]);
                    const double hm = size.evaluate(0.5 * (p + q));
                    integ.push_back(integ.back() + norm(q - p) / hm);
                }
            }
            sp.push_back(L.pts[k1 % n]);
            spS.push_back(L.cum[k1 % n] + (k1 >= n ? L.length : 0.0));
            const double total = integ.back();
            std::size_t nEdges = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(total)));
            if (smooth) nEdges = std::max<std::size_t>(nEdges, 3);
            // Node positions at equal integral steps; patch of each edge
            // from the sub-step at its middle.
            std::size_t j = 0;
            std::vector<P2> nodes;
            std::vector<double> nodeS;
            for (std::size_t e = 0; e < nEdges; ++e) {
                const double target = total * static_cast<double>(e) / static_cast<double>(nEdges);
                while (j + 1 < integ.size() - 1 && integ[j + 1] <= target) ++j;
                const double f = std::clamp((target - integ[j]) / std::max(integ[j + 1] - integ[j], 1e-300), 0.0, 1.0);
                nodes.push_back(e == 0 ? sp[0] : sp[j] + f * (sp[j + 1] - sp[j]));
                nodeS.push_back(std::fmod(e == 0 ? spS[0] : spS[j] + f * (spS[j + 1] - spS[j]), L.length));
            }
            for (std::size_t e = 0; e < nEdges; ++e) {
                BoundaryNode bn;
                bn.p = nodes[e];
                bn.s = nodeS[e];
                bn.corner = e == 0 && !smooth;
                C.nodes.push_back(bn);
                const double mid = total * (static_cast<double>(e) + 0.5) / static_cast<double>(nEdges);
                const std::size_t pos =
                    static_cast<std::size_t>(std::upper_bound(integ.begin(), integ.end(), mid) - integ.begin());
                const std::size_t step = std::min(pos == 0 ? 0 : pos - 1, spPatch.size() - 1);
                C.patch.push_back(spPatch[step]);
            }
        }
        C.loop = &L;
        chains.push_back(std::move(C));
    }

    // ---- Circles at the boundary nodes and the generator pairs.
    // Radius: 0.7 of the shorter neighbouring edge (less at acute corners).
    // A circle must hold no generator but the four of its two edges, and
    // neighbouring circles must cross; edges are halved until that holds.
    struct PairGen {
        P2 in, out;
        int patch;
    };
    std::vector<PairGen> pairs;
    std::vector<std::pair<P2, double> > circles;
    std::vector<P2> nodesAll;
    std::size_t nBoundaryEdges = 0;
    auto radii = [&](Chain& C) {
        // Interior angles; the neighbours of a sharp corner (convex or
        // reflex, within 85 degrees of folding back) get half radii.
        const std::size_t n = C.nodes.size();
        std::vector<char> sharp(n, 0);
        for (std::size_t k = 0; k < n; ++k) {
            const P2 a = C.nodes[(k + n - 1) % n].p, b = C.nodes[k].p, c = C.nodes[(k + 1) % n].p;
            const P2 u = a - b, v = c - b;
            double ang = std::atan2(cross(v, u), dot(v, u));
            if (ang < 0) ang += 2 * M_PI;
            const double fold = std::min(ang, 2 * M_PI - ang);
            if (fold < 85.0 * M_PI / 180.0) sharp[k] = 1;
        }
        // Equal first edges on both sides of a sharp node.
        for (std::size_t k = 0; k < n; ++k) {
            if (!sharp[k]) continue;
            BoundaryNode& A = C.nodes[(k + n - 1) % n];
            BoundaryNode& B = C.nodes[(k + 1) % n];
            if (sharp[(k + n - 1) % n] || sharp[(k + 1) % n]) continue;
            const P2 c = C.nodes[k].p;
            const double la = norm(A.p - c), lb = norm(B.p - c);
            const double len = C.loop->length, sc = C.nodes[k].s;
            auto toward = [&](double sFrom, double f) {  // arc fraction f from the corner towards sFrom
                double d = sFrom - sc;
                if (d > 0.5 * len) d -= len;
                if (d < -0.5 * len) d += len;
                const double sn = std::fmod(sc + f * d + len, len);
                return sn;
            };
            if (la > lb * 1.001) {
                A.s = toward(A.s, lb / la);
                A.p = C.loop->at(A.s);
            } else if (lb > la * 1.001) {
                B.s = toward(B.s, la / lb);
                B.p = C.loop->at(B.s);
            }
        }
        for (std::size_t k = 0; k < n; ++k) {
            const double lp = norm(C.nodes[(k + n - 1) % n].p - C.nodes[k].p);
            const double ln = norm(C.nodes[(k + 1) % n].p - C.nodes[k].p);
            double r = 0.7 * std::min(lp, ln);
            if (!sharp[k] && sharp[(k + n - 1) % n] && !sharp[(k + 1) % n]) r = 0.35 * lp;
            if (!sharp[k] && sharp[(k + 1) % n] && !sharp[(k + n - 1) % n]) r = 0.35 * ln;
            if (!sharp[k] && sharp[(k + 1) % n] && sharp[(k + n - 1) % n]) r = 0.35 * std::min(lp, ln);
            C.nodes[k].r = r * C.nodes[k].scale;
        }
    };
    auto pairOf = [&](const Chain& C, std::size_t k) {
        const std::size_t n = C.nodes.size();
        const BoundaryNode& A = C.nodes[k];
        const BoundaryNode& B = C.nodes[(k + 1) % n];
        const double l = norm(B.p - A.p);
        const double along = (l * l + A.r * A.r - B.r * B.r) / (2 * l);
        const double h = std::sqrt(std::max(A.r * A.r - along * along, 0.0));
        const P2 t = (1.0 / l) * (B.p - A.p);
        const P2 nl{-t.y, t.x};  // into the domain
        const P2 base = A.p + along * t;
        return PairGen{base + h * nl, base - h * nl, C.patch[k]};
    };
    for (int round = 0;; ++round) {
        if (round == 40) throw std::runtime_error("cannot place boundary generators (features too close?)");
        for (Chain& C : chains) radii(C);
        std::vector<std::vector<char> > split(chains.size());
        bool tooFew = false;
        for (std::size_t ci = 0; ci < chains.size(); ++ci) split[ci].assign(chains[ci].nodes.size(), 0);
        for (std::size_t ci = 0; ci < chains.size(); ++ci)
            if (chains[ci].nodes.size() < 4) {
                split[ci].assign(chains[ci].nodes.size(), 1);
                tooFew = true;
            }
        std::vector<P2> pp;                                // all pair points
        std::vector<std::array<std::size_t, 2> > ppOwner;  // chain, edge
        for (std::size_t ci = 0; ci < chains.size(); ++ci) {
            const Chain& C = chains[ci];
            const std::size_t n = C.nodes.size();
            if (tooFew) continue;
            for (std::size_t k = 0; k < n; ++k) {
                const double l = norm(C.nodes[(k + 1) % n].p - C.nodes[k].p);
                if (C.nodes[k].r + C.nodes[(k + 1) % n].r <= 1.02 * l) {
                    split[ci][k] = 1;
                    continue;
                }
                const PairGen pg = pairOf(C, k);
                if (!inDomain(pg.in) || inDomain(pg.out)) {
                    split[ci][k] = split[ci][(k + 1) % n] = split[ci][(k + n - 1) % n] = 1;
                }
                pp.push_back(pg.in);
                ppOwner.push_back({ci, k});
                pp.push_back(pg.out);
                ppOwner.push_back({ci, k});
            }
        }
        std::vector<std::array<std::size_t, 2> > shrink;
        double rmax = 0;
        for (const Chain& C : chains)
            for (const auto& bn : C.nodes) rmax = std::max(rmax, bn.r);
        PointGrid grid(std::max(rmax, 1e-300));
        for (std::size_t i = 0; i < pp.size(); ++i) grid.add(pp[i], static_cast<int>(i));
        for (std::size_t ci = 0; ci < chains.size() && !tooFew; ++ci) {
            const Chain& C = chains[ci];
            const std::size_t n = C.nodes.size();
            for (std::size_t k = 0; k < n; ++k) {
                const BoundaryNode& N = C.nodes[k];
                const auto [kx, ky] = grid.key(N.p);
                for (long a = kx - 1; a <= kx + 1; ++a)
                    for (long b = ky - 1; b <= ky + 1; ++b) {
                        const auto it = grid.bins.find({a, b});
                        if (it == grid.bins.end()) continue;
                        for (int i : it->second) {
                            const auto& ow = ppOwner[static_cast<std::size_t>(i)];
                            if (ow[0] == ci && (ow[1] == k || ow[1] == (k + n - 1) % n)) continue;
                            if (norm(pp[static_cast<std::size_t>(i)] - N.p) < N.r * (1 - 1e-9)) {
                                // The next edge on either side: shrink this circle.
                                if (ow[0] == ci && (ow[1] == (k + 1) % n || ow[1] == (k + n - 2) % n) &&
                                    N.scale > 0.3) {
                                    shrink.push_back({ci, k});
                                    continue;
                                }
                                split[ci][k] = split[ci][(k + n - 1) % n] = 1;
                                split[ow[0]][ow[1]] = 1;
                            }
                        }
                    }
            }
        }
        std::size_t nSplit = 0;
        for (const auto& sv : split)
            for (char c : sv) nSplit += static_cast<std::size_t>(c);
        for (const auto& sk : shrink) {
            double& sc = chains[sk[0]].nodes[sk[1]].scale;
            sc = std::max(0.3, sc * 0.85);
        }
        if (nSplit == 0 && shrink.empty()) break;
        for (std::size_t ci = 0; ci < chains.size(); ++ci) {
            Chain& C = chains[ci];
            const std::size_t n = C.nodes.size();
            Chain D;
            D.loop = C.loop;
            for (std::size_t k = 0; k < n; ++k) {
                D.nodes.push_back(C.nodes[k]);
                D.patch.push_back(C.patch[k]);
                if (split[ci][k]) {
                    BoundaryNode m;
                    const double len = C.loop->length;
                    double s0 = C.nodes[k].s, s1 = C.nodes[(k + 1) % n].s;
                    if (s1 <= s0) s1 += len;
                    m.s = std::fmod(0.5 * (s0 + s1), len);
                    m.p = C.loop->at(m.s);
                    D.nodes.push_back(m);
                    D.patch.push_back(C.patch[k]);
                }
            }
            C = std::move(D);
        }
    }
    for (Chain& C : chains) {
        const std::size_t n = C.nodes.size();
        nBoundaryEdges += n;
        for (std::size_t k = 0; k < n; ++k) {
            pairs.push_back(pairOf(C, k));
            circles.emplace_back(C.nodes[k].p, C.nodes[k].r);
            nodesAll.push_back(C.nodes[k].p);
        }
    }
    CircleGrid circleGrid;
    circleGrid.build(circles);
    std::cout << "Boundary: " << nBoundaryEdges << " edges\n";

    // ---- Generators: the fixed pairs first (inner ones merged when they
    // coincide at corners), then the interior seeds.
    std::vector<P2> gen;
    std::vector<int> genKind;   // 0 interior, 1 inner pair, 2 outer pair
    std::vector<int> genPatch;  // outer pair: patch
    {
        PointGrid pg(std::max(span * 1e-3, 1e-300));
        for (const PairGen& pr : pairs) {
            for (int side = 0; side < 2; ++side) {
                const P2 p = side == 0 ? pr.in : pr.out;
                const double tol = 1e-6 * size(p);
                const int found = pg.find(gen, p, tol);
                if (found >= 0) continue;
                pg.add(p, static_cast<int>(gen.size()));
                gen.push_back(p);
                genKind.push_back(side == 0 ? 1 : 2);
                genPatch.push_back(pr.patch);
            }
        }
    }
    const std::size_t nFixed = gen.size();

    // Seeding: a quadtree down to cells of half the local size, a point per
    // cell with probability area / (sqrt(3)/2 h^2), kept when inside the
    // domain and outside the boundary circles.
    Rng rng(1234567);
    {
        struct QCell {
            double x, y, s;
        };
        std::vector<QCell> stack;
        const double s0 = span * 1.02;
        stack.push_back({xmin - 0.01 * span, ymin - 0.01 * span, s0});
        while (!stack.empty()) {
            const QCell q = stack.back();
            stack.pop_back();
            const P2 c{q.x + 0.5 * q.s, q.y + 0.5 * q.s};
            double h = size(c);
            for (int k = 0; k < 4; ++k) h = std::min(h, size(P2{q.x + (k & 1 ? q.s : 0), q.y + (k & 2 ? q.s : 0)}));
            if (q.s > 0.5 * h) {
                const double hs = 0.5 * q.s;
                stack.push_back({q.x + hs, q.y + hs, hs});
                stack.push_back({q.x, q.y + hs, hs});
                stack.push_back({q.x + hs, q.y, hs});
                stack.push_back({q.x, q.y, hs});
                continue;
            }
            const double expect = q.s * q.s / (0.8660254037844386 * h * h);
            const double u = rng.uniform();
            const P2 p{q.x + rng.uniform() * q.s, q.y + rng.uniform() * q.s};
            if (u >= expect) continue;
            if (p.x < xmin || p.x > xmax || p.y < ymin || p.y > ymax) continue;
            if (!inDomain(p)) continue;
            if (circleGrid.inside(p, 0.05) >= 0) continue;
            gen.push_back(p);
            genKind.push_back(0);
            genPatch.push_back(-1);
        }
    }
    std::cout << "Initial points: " << gen.size() - nFixed << " interior, " << nFixed << " on the boundary\n";

    // ---- Lloyd iterations.
    const long nIter =
        std::max(0L, static_cast<long>(std::llround((control.endTime - control.startTime) / control.deltaT)));
    delaunay::Triangulation dt;
    std::vector<int> ring;
    long iter = 0;
    for (iter = 1; iter <= nIter; ++iter) {
        dt.build(gen);
        const auto& T = dt.triangles();
        const auto& P = dt.points();
        std::vector<P2> cc(T.size());
        for (std::size_t t = 0; t < T.size(); ++t)
            if (T[t].alive)
                cc[t] = delaunay::circumcentre(P[static_cast<std::size_t>(T[t].v[0])],
                                               P[static_cast<std::size_t>(T[t].v[1])],
                                               P[static_cast<std::size_t>(T[t].v[2])]);
        double maxMove = 0;
        std::vector<P2> moved;
        moved.reserve(gen.size());
        std::vector<int> movedKind, movedPatch;
        for (std::size_t i = 0; i < nFixed; ++i) {
            moved.push_back(gen[i]);
            movedKind.push_back(genKind[i]);
            movedPatch.push_back(genPatch[i]);
        }
        for (std::size_t i = nFixed; i < gen.size(); ++i) {
            const int v = static_cast<int>(i) + 3;
            if (!dt.inserted(v)) continue;  // duplicate: dropped
            dt.ring(v, ring);
            const P2 g = gen[i];
            double wsum = 0;
            P2 acc{0, 0};
            bool open = false;
            for (std::size_t k = 0; k < ring.size(); ++k) {
                const auto& tr = T[static_cast<std::size_t>(ring[k])];
                for (int w : tr.v)
                    if (delaunay::Triangulation::isSuper(w)) open = true;
                const P2 a = cc[static_cast<std::size_t>(ring[k])];
                const P2 b = cc[static_cast<std::size_t>(ring[(k + 1) % ring.size()])];
                const double area = 0.5 * cross(a - g, b - g);
                const P2 cen = (1.0 / 3.0) * (g + a + b);
                const double h = size(cen);
                const double w = area / (h * h * h * h);
                wsum += w;
                acc = acc + w * cen;
            }
            if (open || wsum <= 0) continue;  // escaped: drop
            P2 np = (1.0 / wsum) * acc;
            // Keep out of the boundary circles and inside the domain.
            const int ci = circleGrid.inside(np, 0.02);
            if (ci >= 0) {
                const auto& c = circles[static_cast<std::size_t>(ci)];
                P2 d = np - c.first;
                const double dn = norm(d);
                if (dn < 1e-12 * c.second) continue;
                np = c.first + (c.second * 1.03 / dn) * d;
                if (circleGrid.inside(np, 0.02) >= 0) continue;
            }
            if (!inDomain(np)) continue;
            const double h = size(np);
            maxMove = std::max(maxMove, norm(np - g) / h);
            moved.push_back(np);
            movedKind.push_back(0);
            movedPatch.push_back(-1);
        }
        const std::size_t before = gen.size();
        gen = std::move(moved);
        genKind = std::move(movedKind);
        genPatch = std::move(movedPatch);
        if (iter == 1 || iter % 10 == 0 || iter == nIter)
            std::cout << "Iteration " << iter << ": " << gen.size() - nFixed << " interior points, largest move "
                      << std::setprecision(3) << maxMove << " of the local size"
                      << (before != gen.size() ? " (" + std::to_string(before - gen.size()) + " removed)" : "")
                      << std::setprecision(6) << "\n";
        if (maxMove < 1e-2) {
            std::cout << "Converged at iteration " << iter << ": largest move below 1% of the local size\n";
            break;
        }
    }

    // ---- The Voronoi mesh.
    dt.build(gen);
    const auto& T = dt.triangles();
    const auto& P = dt.points();
    // Voronoi vertices: circumcentres, snapped to the boundary nodes and
    // merged when they coincide.
    std::vector<P2> vpts;
    std::vector<char> vOnBoundary, vCorner;
    std::vector<int> triVert(T.size(), -1);
    PointGrid vg(std::max(hmin, 1e-300));
    PointGrid nodeGrid(std::max(hmin, 1e-300));
    std::vector<char> nodeCorner;
    for (const Chain& C : chains)
        for (const auto& bn : C.nodes) nodeCorner.push_back(bn.corner ? 1 : 0);
    for (std::size_t k = 0; k < nodesAll.size(); ++k) nodeGrid.add(nodesAll[k], static_cast<int>(k));
    std::vector<int> nodeVert(nodesAll.size(), -1);
    auto isCell = [&](int v) { return v >= 3 && genKind[static_cast<std::size_t>(v - 3)] != 2; };
    for (std::size_t t = 0; t < T.size(); ++t) {
        if (!T[t].alive) continue;
        bool touches = false;
        for (int v : T[t].v)
            if (isCell(v)) touches = true;
        if (!touches) continue;
        for (int v : T[t].v)
            if (delaunay::Triangulation::isSuper(v))
                throw std::runtime_error("a cell reaches outside the domain (boundary not closed)");
        P2 c = delaunay::circumcentre(P[static_cast<std::size_t>(T[t].v[0])], P[static_cast<std::size_t>(T[t].v[1])],
                                      P[static_cast<std::size_t>(T[t].v[2])]);
        const double h = size(c);
        const int nd = nodeGrid.find(nodesAll, c, 1e-6 * h);
        if (nd >= 0) {
            if (nodeVert[static_cast<std::size_t>(nd)] < 0) {
                nodeVert[static_cast<std::size_t>(nd)] = static_cast<int>(vpts.size());
                vpts.push_back(nodesAll[static_cast<std::size_t>(nd)]);
                vOnBoundary.push_back(1);
                vCorner.push_back(nodeCorner[static_cast<std::size_t>(nd)]);
            }
            triVert[t] = nodeVert[static_cast<std::size_t>(nd)];
            continue;
        }
        const int found = vg.find(vpts, c, 1e-9 * h);
        if (found >= 0 && !vOnBoundary[static_cast<std::size_t>(found)]) {
            triVert[t] = found;
            continue;
        }
        triVert[t] = static_cast<int>(vpts.size());
        vg.add(c, triVert[t]);
        vpts.push_back(c);
        vOnBoundary.push_back(0);
        vCorner.push_back(0);
    }
    // Cells: polygons of vertex ids; per polygon edge the generator across it.
    std::vector<int> cellGen;
    std::vector<std::vector<int> > cellVerts;
    std::vector<std::vector<int> > cellAcross;
    std::vector<int> genCell(gen.size() + 3, -1);
    for (std::size_t i = 0; i < gen.size(); ++i) {
        const int v = static_cast<int>(i) + 3;
        if (!isCell(v) || !dt.inserted(v)) continue;
        dt.ring(v, ring);
        std::vector<int> verts, across;
        for (std::size_t k = 0; k < ring.size(); ++k) {
            const int t0 = ring[k], t1 = ring[(k + 1) % ring.size()];
            const int a = triVert[static_cast<std::size_t>(t0)], b = triVert[static_cast<std::size_t>(t1)];
            // Shared vertex of t0 and t1 other than v.
            int w = -1;
            for (int x : T[static_cast<std::size_t>(t0)].v)
                if (x != v)
                    for (int y : T[static_cast<std::size_t>(t1)].v)
                        if (x == y) w = x;
            verts.push_back(a);
            across.push_back(a == b ? -2 : w);  // -2: degenerate edge
        }
        // Remove degenerate edges (merged vertices).
        std::vector<int> pv, pa;
        for (std::size_t k = 0; k < verts.size(); ++k) {
            if (across[k] == -2) continue;
            pv.push_back(verts[k]);
            pa.push_back(across[k]);
        }
        if (pv.size() < 3) throw std::runtime_error("a degenerate Voronoi cell");
        genCell[static_cast<std::size_t>(v)] = static_cast<int>(cellGen.size());
        cellGen.push_back(v);
        cellVerts.push_back(pv);
        cellAcross.push_back(pa);
    }
    const std::size_t nCells0 = cellGen.size();
    std::cout << "Voronoi mesh: " << nCells0 << " cells, " << vpts.size() << " points\n";

    // Boundary edge patches by vertex pair.
    std::map<std::pair<int, int>, int> edgePatch;
    for (std::size_t c = 0; c < nCells0; ++c) {
        const auto& pv = cellVerts[c];
        for (std::size_t k = 0; k < pv.size(); ++k) {
            const int w = cellAcross[c][k];
            if (isCell(w)) continue;
            const int a = pv[k], b = pv[(k + 1) % pv.size()];
            const int patch = w >= 3 ? genPatch[static_cast<std::size_t>(w - 3)] : defaultPatch;
            edgePatch[{std::min(a, b), std::max(a, b)}] = patch;
        }
    }

    // ---- Short edge filter: collapse edges shorter than
    // shortEdgeFilterFactor x size (x edgeAttachedToBoundaryFactor when one
    // end is on the boundary, that end kept); boundary edges are kept.
    const double sefFactor = sefDict.get<double>("shortEdgeFilterFactor");
    const double attachFactor = sefDict.get<double>("edgeAttachedToBoundaryFactor");
    std::vector<int> rep(vpts.size());
    for (std::size_t i = 0; i < rep.size(); ++i) rep[i] = static_cast<int>(i);
    // No path compression: a rejected trial collapse is undone by resetting
    // one entry.
    auto find = [&](int x) {
        while (rep[static_cast<std::size_t>(x)] != x) x = rep[static_cast<std::size_t>(x)];
        return x;
    };
    std::vector<std::vector<int> > vertCells(vpts.size());
    for (std::size_t c = 0; c < nCells0; ++c)
        for (int v : cellVerts[c]) vertCells[static_cast<std::size_t>(v)].push_back(static_cast<int>(c));
    auto polygon = [&](std::size_t c) {
        std::vector<int> out;
        for (int v : cellVerts[c]) {
            const int r = find(v);
            if (out.empty() || out.back() != r) out.push_back(r);
        }
        while (out.size() > 1 && out.front() == out.back()) out.pop_back();
        return out;
    };
    auto convexOk = [&](const std::vector<int>& poly, const std::vector<P2>& pos) {
        if (poly.size() < 3) return false;
        {
            std::vector<int> sorted(poly);
            std::sort(sorted.begin(), sorted.end());
            if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) return false;
        }
        double area = 0;
        for (std::size_t k = 0; k < poly.size(); ++k) {
            const P2 a = pos[static_cast<std::size_t>(poly[k])];
            const P2 b = pos[static_cast<std::size_t>(poly[(k + 1) % poly.size()])];
            const P2 c = pos[static_cast<std::size_t>(poly[(k + 2) % poly.size()])];
            area += cross(a, b);
            if (cross(b - a, c - b) <= 0.01 * norm(b - a) * norm(c - b)) return false;
        }
        return area > 0;
    };
    struct Cand {
        double ratio;
        int a, b;
    };
    std::vector<Cand> cands;
    {
        std::set<std::pair<int, int> > seen;
        for (std::size_t c = 0; c < nCells0; ++c) {
            const auto& pv = cellVerts[c];
            for (std::size_t k = 0; k < pv.size(); ++k) {
                int a = pv[k], b = pv[(k + 1) % pv.size()];
                if (a > b) std::swap(a, b);
                if (!seen.insert({a, b}).second) continue;
                const bool ba = vOnBoundary[static_cast<std::size_t>(a)], bb = vOnBoundary[static_cast<std::size_t>(b)];
                if (ba && bb) continue;
                const P2 m = 0.5 * (vpts[static_cast<std::size_t>(a)] + vpts[static_cast<std::size_t>(b)]);
                const double thr = sefFactor * size(m) * (ba || bb ? attachFactor : 1.0);
                const double len = norm(vpts[static_cast<std::size_t>(a)] - vpts[static_cast<std::size_t>(b)]);
                if (len < thr) cands.push_back({len / thr, a, b});
            }
        }
    }
    std::sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) {
        return x.ratio != y.ratio ? x.ratio < y.ratio : std::make_pair(x.a, x.b) < std::make_pair(y.a, y.b);
    });
    std::size_t nCollapsed = 0;
    for (const Cand& cd : cands) {
        const int a = find(cd.a), b = find(cd.b);
        if (a == b) continue;
        const bool ba = vOnBoundary[static_cast<std::size_t>(a)], bb = vOnBoundary[static_cast<std::size_t>(b)];
        if (ba && bb) continue;
        const P2 pa = vpts[static_cast<std::size_t>(a)], pb = vpts[static_cast<std::size_t>(b)];
        const double len = norm(pa - pb);
        const P2 m = 0.5 * (pa + pb);
        if (len >= sefFactor * size(m) * (ba || bb ? attachFactor : 1.0)) continue;
        // Link condition: a and b adjacent, no common neighbour.
        {
            std::set<int> na, nb;
            bool adjacent = false;
            for (int pass = 0; pass < 2; ++pass) {
                const int x = pass == 0 ? a : b;
                for (int c : vertCells[static_cast<std::size_t>(x)]) {
                    const std::vector<int> pl = polygon(static_cast<std::size_t>(c));
                    for (std::size_t k = 0; k < pl.size(); ++k) {
                        if (pl[k] != x) continue;
                        const int p0 = pl[(k + pl.size() - 1) % pl.size()], p1 = pl[(k + 1) % pl.size()];
                        (pass == 0 ? na : nb).insert(p0);
                        (pass == 0 ? na : nb).insert(p1);
                    }
                }
            }
            adjacent = na.count(b) > 0;
            na.erase(b);
            nb.erase(a);
            bool common = false;
            for (int x : na)
                if (nb.count(x)) common = true;
            if (!adjacent || common) continue;
        }
        const int keep = bb ? b : a, drop = bb ? a : b;
        const P2 newPos = (ba || bb) ? vpts[static_cast<std::size_t>(keep)] : m;
        // Trial.
        std::set<int> affected;
        for (int v : {a, b})
            for (int c : vertCells[static_cast<std::size_t>(v)]) affected.insert(c);
        const P2 oldKeep = vpts[static_cast<std::size_t>(keep)];
        rep[static_cast<std::size_t>(drop)] = keep;
        vpts[static_cast<std::size_t>(keep)] = newPos;
        bool ok = true;
        for (int c : affected)
            if (!convexOk(polygon(static_cast<std::size_t>(c)), vpts)) {
                ok = false;
                break;
            }
        if (!ok) {
            rep[static_cast<std::size_t>(drop)] = drop;
            vpts[static_cast<std::size_t>(keep)] = oldKeep;
            continue;
        }
        for (int c : vertCells[static_cast<std::size_t>(drop)]) vertCells[static_cast<std::size_t>(keep)].push_back(c);
        ++nCollapsed;
    }
    std::cout << "Short edge filter: " << nCollapsed << " edges collapsed\n";

    // ---- Final cells, points, faces.
    std::vector<std::vector<int> > polys(nCells0);
    for (std::size_t c = 0; c < nCells0; ++c) polys[c] = polygon(c);
    // Cell order along a Hilbert-like sort of the generators (spatial locality).
    std::vector<std::size_t> corder(nCells0);
    for (std::size_t c = 0; c < nCells0; ++c) corder[c] = c;
    {
        std::vector<std::pair<double, double> > key(nCells0);
        const double cellH = std::max(span / 256.0, 1e-300);
        for (std::size_t c = 0; c < nCells0; ++c) {
            const P2 g = gen[static_cast<std::size_t>(cellGen[c] - 3)];
            const double row = std::floor((g.y - ymin) / cellH);
            key[c] = {row, static_cast<long>(row) % 2 == 0 ? g.x : -g.x};
        }
        std::stable_sort(corder.begin(), corder.end(), [&](std::size_t x, std::size_t y) { return key[x] < key[y]; });
    }
    std::vector<int> newCell(nCells0);
    for (std::size_t k = 0; k < nCells0; ++k) newCell[corder[k]] = static_cast<int>(k);
    std::vector<int> newPoint(vpts.size(), -1);
    std::vector<P2> outPts;
    std::vector<std::vector<int> > outPolys(nCells0);
    for (std::size_t k = 0; k < nCells0; ++k) {
        for (int v : polys[corder[k]]) {
            if (newPoint[static_cast<std::size_t>(v)] < 0) {
                newPoint[static_cast<std::size_t>(v)] = static_cast<int>(outPts.size());
                outPts.push_back(vpts[static_cast<std::size_t>(v)]);
            }
            outPolys[k].push_back(newPoint[static_cast<std::size_t>(v)]);
        }
    }
    // Edges -> faces.
    struct Face {
        int a, b, own, nei, patch;
    };
    std::map<std::pair<int, int>, std::vector<std::pair<int, std::pair<int, int> > > > edgeUse;
    for (std::size_t c = 0; c < nCells0; ++c) {
        const auto& p = outPolys[c];
        for (std::size_t k = 0; k < p.size(); ++k) {
            const int a = p[k], b = p[(k + 1) % p.size()];
            edgeUse[{std::min(a, b), std::max(a, b)}].push_back({static_cast<int>(c), {a, b}});
        }
    }
    // Old vertex ids for patch lookup.
    std::vector<int> oldOf(outPts.size(), -1);
    for (std::size_t v = 0; v < vpts.size(); ++v)
        if (newPoint[v] >= 0) oldOf[static_cast<std::size_t>(newPoint[v])] = static_cast<int>(v);
    std::vector<Face> internal, boundary;
    for (const auto& kv : edgeUse) {
        const auto& u = kv.second;
        if (u.size() == 2) {
            const auto& o = u[0].first < u[1].first ? u[0] : u[1];
            const auto& n = u[0].first < u[1].first ? u[1] : u[0];
            internal.push_back({o.second.first, o.second.second, o.first, n.first, -1});
        } else if (u.size() == 1) {
            const int oa = oldOf[static_cast<std::size_t>(kv.first.first)],
                      ob = oldOf[static_cast<std::size_t>(kv.first.second)];
            int patch = defaultPatch;
            const auto it = edgePatch.find({std::min(oa, ob), std::max(oa, ob)});
            if (it != edgePatch.end()) patch = it->second;
            boundary.push_back({u[0].second.first, u[0].second.second, u[0].first, -1, patch});
        } else {
            throw std::runtime_error("an edge shared by more than two cells");
        }
    }
    std::sort(internal.begin(), internal.end(),
              [](const Face& x, const Face& y) { return x.own != y.own ? x.own < y.own : x.nei < y.nei; });
    std::stable_sort(boundary.begin(), boundary.end(), [](const Face& x, const Face& y) {
        return x.patch != y.patch ? x.patch < y.patch : x.own < y.own;
    });

    // Stats as MeshedSurface::writeStats.
    std::size_t nTri = 0, nQuad = 0, nPoly = 0;
    for (const auto& p : outPolys) (p.size() == 3 ? nTri : p.size() == 4 ? nQuad : nPoly)++;
    double bx0 = 1e300, by0 = 1e300, bx1 = -1e300, by1 = -1e300;
    for (const P2& p : outPts) {
        bx0 = std::min(bx0, p.x);
        by0 = std::min(by0, p.y);
        bx1 = std::max(bx1, p.x);
        by1 = std::max(by1, p.y);
    }
    std::cout << "Meshed surface after edge filtering :\npoints      : " << outPts.size()
              << "\nfaces       : " << outPolys.size() << "  (tri:" << nTri << " quad:" << nQuad << " poly:" << nPoly
              << ")\nboundingBox : (" << bx0 << " " << by0 << " " << z0 << ") (" << bx1 << " " << by1 << " " << z0
              << ")\n";

    if (meshedSurfaceOutput) {
        std::cout << "Write .obj file of the 2D mesh: MeshedSurface.obj\n";
        msurf::MeshedSurface ms;
        for (const P2& p : outPts) ms.points.push_back({p.x, p.y, z0});
        for (const auto& p : outPolys) ms.faces.push_back(p);
        ms.zone.assign(ms.faces.size(), 0);
        ms.zoneNames = {""};
        msurf::writeMeshedObj("MeshedSurface.obj", ms, control.writePrecision);  // working directory, as OpenFOAM
    }

    // ---- polyMesh2D.
    std::cout << "Begin constructing a polyMesh:\n";
    PolyMesh mesh;
    for (const P2& p : outPts) mesh.points.push_back(Vec3{p.x, p.y, z0});
    mesh.faceOffsets.push_back(0);
    auto addFace = [&](const Face& f) {
        mesh.faceVertices.push_back(f.a);
        mesh.faceVertices.push_back(f.b);
        mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
        mesh.owner.push_back(f.own);
        if (f.nei >= 0) mesh.neighbour.push_back(f.nei);
    };
    for (const Face& f : internal) addFace(f);
    std::vector<label> pSize(patchNames.size(), 0);
    for (const Face& f : boundary) {
        addFace(f);
        ++pSize[static_cast<std::size_t>(f.patch)];
    }
    mesh.nCells = static_cast<label>(nCells0);
    io::MeshExtras ox;
    label start = static_cast<label>(internal.size());
    for (std::size_t p = 0; p < patchNames.size(); ++p) {
        if (pSize[p] == 0) continue;
        Patch pt;
        pt.name = patchNames[p];
        pt.type = "patch";
        pt.start = start;
        pt.size = pSize[p];
        start += pSize[p];
        mesh.patches.push_back(pt);
        io::PatchInfo info;
        info.name = pt.name;
        info.type = "patch";
        info.dict.setText("type", "patch");
        ox.patches.push_back(info);
    }
    io::WriteOptions wo = control.writeOptions();
    wo.pointsMinPrecision = 0;
    const std::string outTime =
        opt.overwrite ? std::string("constant") : io::timeName(control.endTime + control.deltaT, control);
    const fs::path outDir = opt.overwrite ? fs::path(io::polyMeshDir(opt.caseDir)) : root / outTime / "polyMesh";
    const std::string location = opt.overwrite ? "constant/polyMesh" : outTime + "/polyMesh";
    fs::create_directories(outDir);
    io::writePolyMesh(mesh, outDir.string(), wo, &ox, location);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count();
    std::cout << "Mesh written to " << location << ": " << nCells0 << " cells, " << internal.size()
              << " internal faces, " << mesh.patches.size() << " patches (" << std::setprecision(3) << secs
              << " s)\n\nEnd\n\n";
    return 0;
}

}  // namespace

int runFoamyQuadMesh(const std::vector<std::string>& argv) {
    Options opt;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                opt.caseDir = argv[++i];
            } else if (s == "-overwrite") {
                opt.overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamyQuadMesh [-case <dir>] [-overwrite]\n"
                             "Two-dimensional conformal Voronoi mesher (system/foamyQuadMeshDict): Vela's own "
                             "centroidal Voronoi algorithm, writing a polyMesh2D (and MeshedSurface.obj) for "
                             "extrude2DMesh.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        return run(opt);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamyQuadMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}
#endif

}  // namespace vela::utilities
