// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamyHexMesh`: a three-dimensional conformal Voronoi mesher that
// reads OpenFOAM's system/foamyHexMeshDict, with Vela's own algorithm.
// OpenFOAM's foamyHexMesh is built on CGAL and its result depends on
// CGAL's internal ordering and random sampling, so its cells cannot be
// reproduced; Vela's mesh is validated by quality (checkMesh) instead.
//
// The algorithm:
//  1. The domain is bounded by the conformation surfaces (closed
//     triangulated surfaces and boxes), each meshed on its meshableSide.
//     Sharp feature edges come from extractFeatures (an included angle)
//     and extendedFeatureEdgeMesh files.
//  2. The domain boundary is covered by protecting balls: at feature
//     corners, along feature edges, then on the faces (a maximal Poisson
//     disk sampling), with radii from the cell size field. Near a feature
//     a ball is kept small enough relative to its distance from the
//     feature that balls on two sides of a sharp edge never overlap.
//  3. Every three overlapping balls whose spheres meet at points not
//     covered by any other ball give a pair of generators mirrored across
//     the plane of the three centres. The Voronoi face between such a pair
//     is the triangle of the three centres, so the boundary of the Voronoi
//     cells of the inner generators is a triangulation of the ball centres,
//     which lie on the surface. A generator whose partner is covered by
//     another ball is kept alone.
//  4. The volume is filled with generators outside all balls, graded by
//     the size field, and smoothed by Lloyd iterations (centroidal Voronoi
//     with density 1/h^5) while the surface generators stay fixed.
//  5. The mesh is the Voronoi diagram of the inner generators: convex
//     polyhedral cells with planar faces.
//  6. Zone surfaces (meshableSide both with a faceZone) are sampled like
//     the boundary, but both generators of a pair across them are cells;
//     the zones follow OpenFOAM's addZones (cellZone by generator side,
//     faceZone between cells of different surfaces).
//  7. Cells failing checkMesh's quality tests (skewness, non-orthogonality,
//     concavity, determinant, non-manifold boundary edges) lose their
//     generator, or their generator pair, and the diagram is rebuilt.
#include "vela/utilities/foamy_hex_mesh.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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
#include <string>
#include <unordered_map>
#include <vector>

#include "delaunay_2d.hpp"
#include "delaunay_3d.hpp"
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runFoamyHexMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela foamyHexMesh):\nunsupported [foamyHexMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "foamyHexMesh";
using delaunay::P3;

// Protecting ball radius / cell size, face sampling cover factor, edge ball
// spacing / radius, the safety factor on the feature-separation rule, and
// the clearance of the volume generators outside the balls.
constexpr double kAlpha = 0.85;
constexpr double kBeta = 0.9;
constexpr double kEdgeSpacing = 1.0;
constexpr double kKappa = 1.0;
constexpr double kMargin = 0.1;
// Face-ball relaxation: rest length / mean radius, iterations.
constexpr double kSpacing = 1.35;
constexpr int kRelax = 30;
// Mesh repair passes.
constexpr int kMaxRepair = 30;

inline Vec3 toV(const P3& p) { return Vec3{p.x, p.y, p.z}; }
inline P3 toP(const Vec3& v) { return P3{v.x, v.y, v.z}; }
inline Vec3 unit(const Vec3& v) {
    const double m = mag(v);
    return m > 0 ? (1.0 / m) * v : Vec3{0, 0, 0};
}

struct Rng {
    std::uint64_t s;
    explicit Rng(std::uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ull + 1) {}
    std::uint64_t next() {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        return s;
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
// Geometry: a closed triangulated surface (boxes are triangulated too).

struct Surface {
    std::string key, name, type;  // type: tri or box
    std::vector<Vec3> pts;
    std::vector<std::array<int, 3> > tris;
    std::vector<int> triRegion;
    std::vector<std::string> localNames;   // region names in the file
    std::vector<std::string> regionNames;  // global (patch) names
    std::vector<Vec3> normal;              // unit, out of the inside
    std::vector<double> area;
    octree::Tree tree;
    bool closed = false;
    bool inward = false;  // file normals point into the enclosed volume
    Vec3 lo{}, hi{};
    // Ray-parity grid in the (y, z) projection.
    double gy0 = 0, gz0 = 0, gdy = 1, gdz = 1;
    long gny = 0, gnz = 0;
    std::vector<std::vector<int> > gcells;

    void finish() {
        // Closed: every edge has exactly two triangles.
        std::map<std::pair<int, int>, int> ec;
        for (const auto& f : tris)
            for (int k = 0; k < 3; ++k) {
                int a = f[static_cast<std::size_t>(k)], b = f[static_cast<std::size_t>((k + 1) % 3)];
                if (a > b) std::swap(a, b);
                ++ec[{a, b}];
            }
        closed = !ec.empty();
        for (const auto& kv : ec)
            if (kv.second != 2) closed = false;
        double vol = 0;
        lo = Vec3{1e300, 1e300, 1e300};
        hi = Vec3{-1e300, -1e300, -1e300};
        for (const Vec3& p : pts) {
            lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
        }
        normal.clear();
        area.clear();
        for (const auto& f : tris) {
            const Vec3& a = pts[static_cast<std::size_t>(f[0])];
            const Vec3& b = pts[static_cast<std::size_t>(f[1])];
            const Vec3& c = pts[static_cast<std::size_t>(f[2])];
            vol += dot(a, cross(b, c));
            const Vec3 n = cross(b - a, c - a);
            area.push_back(0.5 * mag(n));
            normal.push_back(unit(n));
        }
        // Normals stay as in the file: they point out of the "inside"
        // (OpenFOAM's getVolumeType sense), which for inward-facing files is
        // the unbounded region.
        inward = closed && vol < 0;
        Surface* sp = this;
        std::vector<Vec3> used;
        for (const auto& f : tris)
            for (int v : f) used.push_back(pts[static_cast<std::size_t>(v)]);
        tree.build(
            octree::searchDomain(used), static_cast<label>(tris.size()),
            [sp](label t, const octree::Box& b) {
                const auto& f = sp->tris[static_cast<std::size_t>(t)];
                return trigeom::triOverlapsBox(sp->pts[static_cast<std::size_t>(f[0])],
                                               sp->pts[static_cast<std::size_t>(f[1])],
                                               sp->pts[static_cast<std::size_t>(f[2])], b);
            },
            10);
        // Parity grid.
        const double sy = std::max(hi.y - lo.y, 1e-300), sz = std::max(hi.z - lo.z, 1e-300);
        const double n = std::clamp(std::sqrt(static_cast<double>(tris.size()) / 2.0), 1.0, 1024.0);
        gny = static_cast<long>(std::ceil(n));
        gnz = gny;
        gy0 = lo.y;
        gz0 = lo.z;
        gdy = sy / static_cast<double>(gny);
        gdz = sz / static_cast<double>(gnz);
        gcells.assign(static_cast<std::size_t>(gny * gnz), {});
        for (std::size_t t = 0; t < tris.size(); ++t) {
            double y0 = 1e300, y1 = -1e300, z0 = 1e300, z1 = -1e300;
            for (int v : tris[t]) {
                y0 = std::min(y0, pts[static_cast<std::size_t>(v)].y);
                y1 = std::max(y1, pts[static_cast<std::size_t>(v)].y);
                z0 = std::min(z0, pts[static_cast<std::size_t>(v)].z);
                z1 = std::max(z1, pts[static_cast<std::size_t>(v)].z);
            }
            const long a0 = std::clamp<long>(static_cast<long>(std::floor((y0 - gy0) / gdy)), 0, gny - 1);
            const long a1 = std::clamp<long>(static_cast<long>(std::floor((y1 - gy0) / gdy)), 0, gny - 1);
            const long b0 = std::clamp<long>(static_cast<long>(std::floor((z0 - gz0) / gdz)), 0, gnz - 1);
            const long b1 = std::clamp<long>(static_cast<long>(std::floor((z1 - gz0) / gdz)), 0, gnz - 1);
            for (long b = b0; b <= b1; ++b)
                for (long a = a0; a <= a1; ++a)
                    gcells[static_cast<std::size_t>(b * gny + a)].push_back(static_cast<int>(t));
        }
    }

    // Inside the enclosed volume (by the triangle normals, as OpenFOAM's
    // getVolumeType): parity of a +x ray, with a consistent tie rule on
    // shared edges.
    bool insideVolume(const Vec3& p) const {
        if (p.x < lo.x || p.x > hi.x || p.y < lo.y || p.y > hi.y || p.z < lo.z || p.z > hi.z) return inward;
        const long a = std::clamp<long>(static_cast<long>(std::floor((p.y - gy0) / gdy)), 0, gny - 1);
        const long b = std::clamp<long>(static_cast<long>(std::floor((p.z - gz0) / gdz)), 0, gnz - 1);
        bool in = false;
        const delaunay::P2 q{p.y, p.z};
        for (int t : gcells[static_cast<std::size_t>(b * gny + a)]) {
            const auto& f = tris[static_cast<std::size_t>(t)];
            delaunay::P2 v[3];
            for (int k = 0; k < 3; ++k)
                v[k] = delaunay::P2{pts[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])].y,
                                    pts[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])].z};
            const int o = delaunay::orient2d(v[0], v[1], v[2]);
            if (o == 0) continue;
            if (o < 0) std::swap(v[1], v[2]);
            bool hit = true;
            for (int k = 0; k < 3 && hit; ++k) {
                const delaunay::P2& e0 = v[k];
                const delaunay::P2& e1 = v[(k + 1) % 3];
                const int s = delaunay::orient2d(e0, e1, q);
                if (s > 0) continue;
                if (s < 0) {
                    hit = false;
                    continue;
                }
                // On the edge: it belongs to this triangle for "top-left" edges.
                const double dy = e1.y - e0.y, dx = e1.x - e0.x;
                if (!(dy > 0 || (dy == 0 && dx < 0))) hit = false;
            }
            if (!hit) continue;
            // x of the triangle plane at (p.y, p.z).
            const Vec3& A = pts[static_cast<std::size_t>(f[0])];
            const Vec3 n = cross(pts[static_cast<std::size_t>(f[1])] - A, pts[static_cast<std::size_t>(f[2])] - A);
            if (n.x == 0) continue;
            const double x = A.x - (n.y * (p.y - A.y) + n.z * (p.z - A.z)) / n.x;
            if (x > p.x) in = !in;
        }
        return in != inward;
    }

    // Nearest point within sqrt(distSqr): the triangle, or -1.
    int nearest(const Vec3& p, double distSqr, Vec3& hit) const {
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
        if (t >= 0) hit = best;
        return static_cast<int>(t);
    }
};

// ---------------------------------------------------------------------------
// Cell size controls (searchableSurfaceControl, optionally per region).

struct SizeRule {
    enum class Kind { uniform, uniformDistance, linearDistance, surfaceOffsetLinearDistance } kind{};
    int priority = 0;
    double surfaceSize = 0;
    double distance = 0, distanceCellSize = 0, surfaceOffset = 0, totalDistance = 0;

    double reach() const {
        switch (kind) {
            case Kind::uniform:
                return 1e150;
            case Kind::uniformDistance:
            case Kind::linearDistance:
                return distance;
            case Kind::surfaceOffsetLinearDistance:
                return totalDistance;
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
};

struct SizeFunction {
    const Surface* surf = nullptr;
    enum class Side { inside, outside, both } side = Side::both;
    SizeRule rule;
    std::vector<int> regionRule;  // per local region: index into regionRules, -1 = rule
    std::vector<SizeRule> regionRules;

    // Size and priority at p, false when the function does not apply.
    bool cellSize(const Vec3& p, double& size, int& priority) const {
        double reach = rule.reach();
        for (const SizeRule& r : regionRules) reach = std::max(reach, r.reach());
        Vec3 hit;
        const int t = surf->nearest(p, reach * reach, hit);
        if (t < 0) return false;
        const int rr = regionRule.empty()
                           ? -1
                           : regionRule[static_cast<std::size_t>(surf->triRegion[static_cast<std::size_t>(t)])];
        const SizeRule& r = rr < 0 ? rule : regionRules[static_cast<std::size_t>(rr)];
        const double dist = mag(p - hit);
        if (dist > r.reach()) return false;
        if (side != Side::both && dist > 1e-10) {
            const bool in = surf->insideVolume(p);
            if ((side == Side::inside) != in) return false;
        }
        size = r.sizeAt(dist);
        priority = r.priority;
        return true;
    }
};

struct SizeField {
    double defaultSize = 1;
    std::vector<SizeFunction> functions;
    // Background grid.
    Vec3 g0{};
    double gh = 1;
    long nx = 0, ny = 0, nz = 0;
    std::vector<float> grid;
    std::function<bool(const Vec3&)> inDomain;

    double evaluate(const Vec3& p) const {
        double size = defaultSize;
        long prio = std::numeric_limits<long>::min();
        for (const SizeFunction& f : functions) {
            double s = -1;
            int pr = 0;
            if (!f.cellSize(p, s, pr)) continue;
            if (pr < prio) continue;
            if (pr == prio) {
                size = std::min(size, s);
            } else {
                size = s;
                prio = pr;
            }
        }
        return size;
    }
    void build(const Vec3& lo, const Vec3& hi, double hmin) {
        const double span = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z});
        gh = std::max(0.5 * hmin, span / 256.0);
        auto dims = [&]() {
            const double pad = 2 * gh;
            g0 = Vec3{lo.x - pad, lo.y - pad, lo.z - pad};
            nx = static_cast<long>(std::ceil((hi.x - lo.x + 2 * pad) / gh)) + 1;
            ny = static_cast<long>(std::ceil((hi.y - lo.y + 2 * pad) / gh)) + 1;
            nz = static_cast<long>(std::ceil((hi.z - lo.z + 2 * pad) / gh)) + 1;
        };
        dims();
        while (nx * ny * nz > 3000000) {
            gh *= 1.2;
            dims();
        }
        const std::size_t n = static_cast<std::size_t>(nx * ny * nz);
        grid.assign(n, 0.f);
        std::vector<char> in(n, 0);
        auto node = [&](long i, long j, long k) {
            return Vec3{g0.x + static_cast<double>(i) * gh, g0.y + static_cast<double>(j) * gh,
                        g0.z + static_cast<double>(k) * gh};
        };
        auto idx = [&](long i, long j, long k) { return static_cast<std::size_t>((k * ny + j) * nx + i); };
        for (long k = 0; k < nz; ++k)
            for (long j = 0; j < ny; ++j)
                for (long i = 0; i < nx; ++i) {
                    const Vec3 p = node(i, j, k);
                    if (inDomain(p)) {
                        in[idx(i, j, k)] = 1;
                        grid[idx(i, j, k)] = static_cast<float>(evaluate(p));
                    }
                }
        // Outside the domain: the smallest inside neighbour (two layers), so
        // interpolation next to the boundary sees only the inside field.
        for (int layer = 0; layer < 2; ++layer) {
            std::vector<std::pair<std::size_t, float> > setNow;
            for (long k = 0; k < nz; ++k)
                for (long j = 0; j < ny; ++j)
                    for (long i = 0; i < nx; ++i) {
                        if (in[idx(i, j, k)]) continue;
                        float best = 0;
                        bool any = false;
                        for (long c = std::max(0L, k - 1); c <= std::min(nz - 1, k + 1); ++c)
                            for (long b = std::max(0L, j - 1); b <= std::min(ny - 1, j + 1); ++b)
                                for (long a = std::max(0L, i - 1); a <= std::min(nx - 1, i + 1); ++a) {
                                    const std::size_t q = idx(a, b, c);
                                    if (!in[q]) continue;
                                    if (!any || grid[q] < best) best = grid[q];
                                    any = true;
                                }
                        if (any) setNow.push_back({idx(i, j, k), best});
                    }
            for (const auto& sv : setNow) {
                grid[sv.first] = sv.second;
                in[sv.first] = 1;
            }
        }
        for (long k = 0; k < nz; ++k)
            for (long j = 0; j < ny; ++j)
                for (long i = 0; i < nx; ++i)
                    if (!in[idx(i, j, k)]) grid[idx(i, j, k)] = static_cast<float>(evaluate(node(i, j, k)));
        // Limit the gradient (sizes may jump between surface regions):
        // h_i <= h_j + lipschitz * |x_i - x_j|, by repeated sweeps.
        for (int sweep = 0; sweep < 64; ++sweep) {
            bool changed = false;
            for (int dir = 0; dir < 2; ++dir)
                for (long kk = 0; kk < nz; ++kk)
                    for (long jj = 0; jj < ny; ++jj)
                        for (long ii = 0; ii < nx; ++ii) {
                            const long i = dir ? nx - 1 - ii : ii, j = dir ? ny - 1 - jj : jj,
                                       k = dir ? nz - 1 - kk : kk;
                            float& g = grid[idx(i, j, k)];
                            for (long c = std::max(0L, k - 1); c <= std::min(nz - 1, k + 1); ++c)
                                for (long b = std::max(0L, j - 1); b <= std::min(ny - 1, j + 1); ++b)
                                    for (long a = std::max(0L, i - 1); a <= std::min(nx - 1, i + 1); ++a) {
                                        const double dist =
                                            gh * std::sqrt(static_cast<double>((a - i) * (a - i) + (b - j) * (b - j) +
                                                                               (c - k) * (c - k)));
                                        const float lim = static_cast<float>(grid[idx(a, b, c)] + lipschitz * dist);
                                        if (lim < g) {
                                            g = lim;
                                            changed = true;
                                        }
                                    }
                        }
            if (!changed) break;
        }
    }
    double lipschitz = 0.4;
    double operator()(const Vec3& p) const {
        double f[3] = {(p.x - g0.x) / gh, (p.y - g0.y) / gh, (p.z - g0.z) / gh};
        const long n[3] = {nx, ny, nz};
        long i[3];
        double u[3];
        for (int d = 0; d < 3; ++d) {
            f[d] = std::clamp(f[d], 0.0, static_cast<double>(n[d] - 1) - 1e-9);
            i[d] = static_cast<long>(f[d]);
            u[d] = f[d] - static_cast<double>(i[d]);
        }
        double s = 0;
        for (int c = 0; c < 8; ++c) {
            const long a = i[0] + (c & 1), b = i[1] + ((c >> 1) & 1), k = i[2] + ((c >> 2) & 1);
            const double w =
                ((c & 1) ? u[0] : 1 - u[0]) * (((c >> 1) & 1) ? u[1] : 1 - u[1]) * (((c >> 2) & 1) ? u[2] : 1 - u[2]);
            s += w * static_cast<double>(grid[static_cast<std::size_t>((k * ny + b) * nx + a)]);
        }
        return s;
    }
};

// ---------------------------------------------------------------------------
// A uniform hash grid of points (balls, generators) for radius queries.

struct PointGrid {
    double h = 1;
    std::unordered_map<std::uint64_t, std::vector<int> > cells;
    static std::uint64_t key(long i, long j, long k) {
        return (static_cast<std::uint64_t>(i + (1L << 20)) << 42) ^ (static_cast<std::uint64_t>(j + (1L << 20)) << 21) ^
               static_cast<std::uint64_t>(k + (1L << 20));
    }
    long cellOf(double v) const { return static_cast<long>(std::floor(v / h)); }
    void insert(const Vec3& p, int id) { cells[key(cellOf(p.x), cellOf(p.y), cellOf(p.z))].push_back(id); }
    template <class F>
    void query(const Vec3& p, double r, F&& f) const {
        const long i0 = cellOf(p.x - r), i1 = cellOf(p.x + r);
        const long j0 = cellOf(p.y - r), j1 = cellOf(p.y + r);
        const long k0 = cellOf(p.z - r), k1 = cellOf(p.z + r);
        for (long k = k0; k <= k1; ++k)
            for (long j = j0; j <= j1; ++j)
                for (long i = i0; i <= i1; ++i) {
                    const auto it = cells.find(key(i, j, k));
                    if (it == cells.end()) continue;
                    for (int id : it->second) f(id);
                }
    }
};

// ---------------------------------------------------------------------------
// Feature edges.

struct FeatureSeg {
    Vec3 a, b;
    double theta = 0.5 * M_PI;  // dihedral angle between the two faces
};

struct FeatureSet {
    std::vector<FeatureSeg> segs;
    PointGrid grid;  // segment midpoints
    double maxHalfLen = 0;

    void index(double h) {
        grid = PointGrid{};
        grid.h = h;
        maxHalfLen = 0;
        for (std::size_t i = 0; i < segs.size(); ++i) {
            grid.insert(0.5 * (segs[i].a + segs[i].b), static_cast<int>(i));
            maxHalfLen = std::max(maxHalfLen, 0.5 * mag(segs[i].b - segs[i].a));
        }
    }
    // Distance to the nearest feature segment within `range` (else range),
    // and that segment's dihedral angle.
    double nearest(const Vec3& p, double range, double& theta) const {
        double best = range;
        theta = M_PI;
        grid.query(p, range + maxHalfLen, [&](int i) {
            const FeatureSeg& s = segs[static_cast<std::size_t>(i)];
            const Vec3 ab = s.b - s.a;
            const double l2 = dot(ab, ab);
            const double t = l2 > 0 ? std::clamp(dot(p - s.a, ab) / l2, 0.0, 1.0) : 0.0;
            const double d = mag(p - (s.a + t * ab));
            if (d < best) {
                best = d;
                theta = s.theta;
            }
        });
        return best;
    }
};

// ---------------------------------------------------------------------------
// Protecting balls and generators.

struct Ball {
    Vec3 c;
    double r = 0;
    int kind = 2;  // 0 corner, 1 edge, 2 face
    int patch = -1;
    Vec3 n{};  // domain-outward surface normal (faces)
    int conform = -1, tri = -1;
    bool zone = false;  // on a zone (meshableSide both) surface
};

struct Seed {
    Vec3 p;
    bool inner = false;
    std::array<int, 3> balls{-1, -1, -1};
    int patch = -1;
};

// The two points where three spheres meet; false when they do not.
bool threeSpheres(const Vec3& c1, double r1, const Vec3& c2, double r2, const Vec3& c3, double r3, Vec3& p, Vec3& q) {
    const Vec3 d12 = c2 - c1;
    const double d = mag(d12);
    if (d <= 0) return false;
    const Vec3 ex = (1.0 / d) * d12;
    const Vec3 d13 = c3 - c1;
    const double i = dot(ex, d13);
    Vec3 eyv = d13 - i * ex;
    const double j = mag(eyv);
    if (j <= 1e-12 * d) return false;
    const Vec3 ey = (1.0 / j) * eyv;
    const Vec3 ez = cross(ex, ey);
    const double x = (r1 * r1 - r2 * r2 + d * d) / (2 * d);
    const double y = (r1 * r1 - r3 * r3 + i * i + j * j) / (2 * j) - i * x / j;
    const double z2 = r1 * r1 - x * x - y * y;
    if (z2 <= 0) return false;
    const double z = std::sqrt(z2);
    const Vec3 m = c1 + x * ex + y * ey;
    p = m + z * ez;
    q = m - z * ez;
    return true;
}

struct Options {
    std::string caseDir = ".";
};

int run(const Options& opt) {
    const auto tStart = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
    const fs::path root(opt.caseDir);
    const io::ControlDict control = io::readControlDict(opt.caseDir);
    io::ParseOptions po;
    po.caseDir = opt.caseDir;
    const io::Dictionary dict = io::readDictionary((root / "system" / "foamyHexMeshDict").string(), po);
    std::cout << "Create time\n\n";

    const io::Dictionary& conf = dict.subDict("surfaceConformation");
    const io::Dictionary& motion = dict.subDict("motionControl");
    if (motion.getOrDefault<bool>("objOutput", false)) io::refuse(kTool, "objOutput yes (debug OBJ dumps)");
    const double defaultCellSize = motion.get<double>("defaultCellSize");
    const int maxSmoothing = motion.getOrDefault<int>("maxSmoothingIterations", 100);
    if (const io::Dictionary* ip = dict.findDict("initialPoints")) {
        const std::string method = ip->getOrDefault<std::string>("initialPointsMethod", "autoDensity");
        if (method == "pointFile") io::refuse(kTool, "initialPointsMethod pointFile");
    }

    // Geometry.
    const io::Dictionary& geomDict = dict.subDict("geometry");
    const bool singleRegionName = dict.getOrDefault<bool>("singleRegionName", true);
    std::vector<std::unique_ptr<Surface> > geoms;
    for (const io::Entry* e : geomDict.entries()) {
        if (!e->isDict()) throw std::runtime_error("Found non-dictionary entry " + e->keyword() + " in geometry");
        const io::Dictionary& gd = e->dict();
        auto g = std::make_unique<Surface>();
        g->key = e->keyword();
        g->name = gd.getOrDefault<std::string>("name", g->key);
        const std::string type = gd.get<std::string>("type");
        if (type == "triSurfaceMesh" || type == "closedTriSurfaceMesh") {
            g->type = "tri";
            std::string path = (root / "constant" / "triSurface" / g->key).string();
            if (!fs::exists(path) && fs::exists(path + ".gz")) path += ".gz";
            const TriSurfaceData d = readTriSurface(path, kTool);
            for (const auto& p : d.points) g->pts.push_back(Vec3{p[0], p[1], p[2]});
            g->tris = d.faces;
            g->triRegion = d.region;
            g->localNames = patchNames(d);
        } else if (type == "searchableBox" || type == "box") {
            g->type = "box";
            const Vec3 a = readVec(gd, "min"), b = readVec(gd, "max");
            for (int k = 0; k < 8; ++k)
                g->pts.push_back(Vec3{(k & 1) ? b.x : a.x, (k & 2) ? b.y : a.y, (k & 4) ? b.z : a.z});
            // Outward quads (x-, x+, y-, y+, z-, z+), two triangles each.
            const int q[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
            for (const auto& f : q) {
                g->tris.push_back({f[0], f[1], f[2]});
                g->tris.push_back({f[0], f[2], f[3]});
                g->triRegion.push_back(0);
                g->triRegion.push_back(0);
            }
            g->localNames = {"region0"};
        } else {
            io::refuse(kTool, "geometry '" + g->name + "' of type " + type +
                                  " (triSurfaceMesh, closedTriSurfaceMesh and box are supported)");
        }
        if (g->tris.empty()) throw std::runtime_error("surface " + g->name + " has no triangles");
        g->finish();
        g->regionNames.resize(g->localNames.size());
        if (singleRegionName && g->localNames.size() == 1) {
            g->regionNames[0] = g->name;
        } else {
            for (std::size_t r = 0; r < g->localNames.size(); ++r) g->regionNames[r] = g->name + "_" + g->localNames[r];
        }
        if (const io::Dictionary* rd = gd.findDict("regions")) {
            for (const io::Entry* re : rd->entries()) {
                if (!re->isDict()) continue;
                const auto it = std::find(g->localNames.begin(), g->localNames.end(), re->keyword());
                if (it == g->localNames.end())
                    throw std::runtime_error("Unknown region name " + re->keyword() + " for surface " + g->name);
                g->regionNames[static_cast<std::size_t>(it - g->localNames.begin())] =
                    re->dict().get<std::string>("name");
            }
        }
        geoms.push_back(std::move(g));
    }
    auto findGeom = [&](const std::string& name) -> Surface* {
        for (auto& g : geoms)
            if (g->name == name) return g.get();
        return nullptr;
    };

    // Conformation surfaces (geometry order), their patches and sides.
    const io::Dictionary& conformDict = conf.subDict("geometryToConformTo");
    struct Conform {
        Surface* s;
        bool meshInside = true;
        int patchStart = 0;
        std::vector<Vec3> dn;  // domain-outward triangle normals
        // A zone surface (meshableSide both): inside the domain, meshed on
        // both sides, its Voronoi faces form a faceZone and the cells on
        // one side a cellZone.
        bool zone = false;
        std::string faceZone, cellZone;
        int zoneSide = 1;  // cells inside (1) or outside (0) the surface
    };
    std::vector<Conform> conforms;
    std::vector<std::string> patchNames;
    std::vector<io::PatchInfo> patchInfos;
    FeatureSet features;
    std::vector<FeatureSeg> rawSegs;
    auto readEMesh = [&](const std::string& file, std::vector<Vec3>& fp, std::vector<std::array<int, 2> >& fe) {
        const fs::path path = root / "constant" / "extendedFeatureEdgeMesh" / file;
        fs::path use = path;
        if (!fs::exists(use)) use = root / "constant" / "triSurface" / file;
        if (!fs::exists(use))
            throw std::runtime_error("cannot find " + path.string() + " (run surfaceFeatureExtract first)");
        const std::string raw = io::readFileContents(use.string());
        std::size_t pos = 0;
        const std::size_t h = raw.find("FoamFile");
        if (h != std::string::npos) {
            const std::size_t close = raw.find('}', h);
            if (raw.substr(h, close - h).find("binary") != std::string::npos)
                io::refuse(kTool, "binary extendedFeatureEdgeMesh files");
            pos = close + 1;
        }
        const io::TokenList tk = io::tokenize(std::string_view(raw).substr(pos), use.string());
        std::size_t i = 0;
        auto num = [&]() {
            if (i >= tk.size() || !tk[i].isNumber()) throw std::runtime_error("cannot read " + use.string());
            return tk[i++].number();
        };
        auto expect = [&](char ch) {
            if (i >= tk.size() || !tk[i].isPunct(ch)) throw std::runtime_error("cannot read " + use.string());
            ++i;
        };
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
        for (long k = 0; k < ne; ++k) {
            expect('(');
            const int a = static_cast<int>(num()), b = static_cast<int>(num());
            expect(')');
            fe.push_back({a, b});
        }
    };
    // Dihedral angle of a feature segment from the surfaces around its
    // midpoint (the smaller of the two angles between the planes, which is
    // the safe choice for an intersection of two surfaces).
    std::vector<FeatureSeg> pendingSegs;  // theta to be computed
    for (auto& g : geoms) {
        const io::Entry* ce = conformDict.findEntry(g->name, false, true);
        if (!ce || !ce->isDict()) continue;
        const io::Dictionary& cd = ce->dict();
        Conform c;
        c.s = g.get();
        const std::string side = cd.getOrDefault<std::string>("meshableSide", "inside");
        if (side == "inside")
            c.meshInside = true;
        else if (side == "outside")
            c.meshInside = false;
        else if (side == "both")
            c.zone = true;
        else
            io::refuse(kTool, "meshableSide " + side + " (inside, outside and both are supported)");
        if (!g->closed) io::refuse(kTool, "conforming to the open surface " + g->name);
        // surfaceZonesInfo: a faceZone, optionally a cellZone and the side
        // of its cells.
        if (cd.found("faceZone")) {
            if (!c.zone) io::refuse(kTool, "faceZone on a surface with meshableSide " + side + " (both only)");
            c.faceZone = cd.get<std::string>("faceZone");
            c.cellZone = cd.getOrDefault<std::string>("cellZone", "");
            std::string inside = "none";
            if (cd.found("cellZoneInside"))
                inside = cd.get<std::string>("cellZoneInside");
            else if (cd.found("zoneInside"))
                inside = cd.get<bool>("zoneInside") ? "inside" : "outside";
            if (inside == "inside") {
                c.zoneSide = 1;
            } else if (inside == "outside") {
                c.zoneSide = 0;
            } else if (inside == "insidePoint") {
                c.zoneSide = g->insideVolume(readVec(cd, "insidePoint")) ? 1 : 0;
            } else if (inside == "none") {
                throw std::runtime_error("Trying to use surface " + g->name +
                                         " which has non-geometric inside selection method none");
            } else {
                throw std::runtime_error(inside + " is not in enumeration: 4 ( inside outside insidePoint none )");
            }
        } else if (c.zone) {
            io::refuse(kTool, "meshableSide both without a faceZone (baffle surfaces)");
        }
        for (const Vec3& n : g->normal) c.dn.push_back(c.meshInside || c.zone ? n : -1.0 * n);
        // Features.
        const std::string method = cd.getOrDefault<std::string>("featureMethod", "none");
        // Surface edges -> triangles.
        std::map<std::pair<int, int>, std::vector<int> > edgeTris;
        for (std::size_t t = 0; t < g->tris.size(); ++t)
            for (int k = 0; k < 3; ++k) {
                int a = g->tris[t][static_cast<std::size_t>(k)], b = g->tris[t][static_cast<std::size_t>((k + 1) % 3)];
                if (a > b) std::swap(a, b);
                edgeTris[{a, b}].push_back(static_cast<int>(t));
            }
        auto dihedral = [&](int t0, int t1) {
            const double cs = std::clamp(
                dot(g->normal[static_cast<std::size_t>(t0)], g->normal[static_cast<std::size_t>(t1)]), -1.0, 1.0);
            return M_PI - std::acos(cs);
        };
        if (method == "extractFeatures") {
            const double included = cd.get<double>("includedAngle");
            const double minCos = std::cos((180.0 - included) * M_PI / 180.0);
            for (const auto& kv : edgeTris) {
                if (kv.second.size() != 2) continue;
                const int t0 = kv.second[0], t1 = kv.second[1];
                const bool regionEdge =
                    g->triRegion[static_cast<std::size_t>(t0)] != g->triRegion[static_cast<std::size_t>(t1)];
                if (dot(g->normal[static_cast<std::size_t>(t0)], g->normal[static_cast<std::size_t>(t1)]) < minCos ||
                    regionEdge)
                    rawSegs.push_back({g->pts[static_cast<std::size_t>(kv.first.first)],
                                       g->pts[static_cast<std::size_t>(kv.first.second)], dihedral(t0, t1)});
            }
        } else if (method == "extendedFeatureEdgeMesh") {
            std::vector<Vec3> fp;
            std::vector<std::array<int, 2> > fe;
            readEMesh(cd.get<std::string>("extendedFeatureEdgeMesh"), fp, fe);
            for (const auto& e : fe)
                pendingSegs.push_back({fp[static_cast<std::size_t>(e[0])], fp[static_cast<std::size_t>(e[1])], 0});
        } else if (method != "none") {
            io::refuse(kTool, "featureMethod " + method + " (extractFeatures, extendedFeatureEdgeMesh and none)");
        }
        // Patches (none from a zone surface).
        c.patchStart = static_cast<int>(patchNames.size());
        if (c.zone) {
            c.patchStart = -1;
            conforms.push_back(std::move(c));
            continue;
        }
        const io::Dictionary* regionsDict = cd.findDict("regions");
        for (std::size_t r = 0; r < g->regionNames.size(); ++r) {
            patchNames.push_back(g->regionNames[r]);
            io::PatchInfo info;
            info.name = g->regionNames[r];
            const io::Dictionary* pi = cd.findDict("patchInfo");
            if (regionsDict)
                if (const io::Dictionary* rd = regionsDict->findDict(g->localNames[r]))
                    if (const io::Dictionary* rpi = rd->findDict("patchInfo")) pi = rpi;
            info.type = pi ? pi->getOrDefault<std::string>("type", "wall") : "wall";
            info.dict.setText("type", info.type);
            if (pi && pi->found("inGroups")) {
                const std::vector<std::string> groups = pi->get<std::vector<std::string> >("inGroups");
                std::string text = std::to_string(groups.size()) + "(";
                for (std::size_t k = 0; k < groups.size(); ++k) text += (k ? " " : "") + groups[k];
                info.dict.setText("inGroups", text + ")");
            } else {
                info.dict.setText("inGroups", "0()");
            }
            patchInfos.push_back(info);
        }
        conforms.push_back(std::move(c));
    }
    for (const io::Entry* e : conformDict.entries()) {
        bool known = false;
        for (const auto& c : conforms)
            if (e->matches(c.s->name)) known = true;
        if (!known)
            throw std::runtime_error("Not all entries in conformationSurfaces dictionary were used: " + e->keyword());
    }
    if (conforms.empty()) throw std::runtime_error("No surfaces to conform to in geometryToConformTo");
    if (const io::Dictionary* af = conf.findDict("additionalFeatures")) {
        for (const io::Entry* e : af->entries()) {
            if (!e->isDict()) continue;
            const std::string method = e->dict().getOrDefault<std::string>("featureMethod", "none");
            if (method != "extendedFeatureEdgeMesh") io::refuse(kTool, "additionalFeatures featureMethod " + method);
            std::vector<Vec3> fp;
            std::vector<std::array<int, 2> > fe;
            readEMesh(e->dict().get<std::string>("extendedFeatureEdgeMesh"), fp, fe);
            for (const auto& ed : fe)
                pendingSegs.push_back({fp[static_cast<std::size_t>(ed[0])], fp[static_cast<std::size_t>(ed[1])], 0});
        }
    }

    Vec3 dlo{1e300, 1e300, 1e300}, dhi{-1e300, -1e300, -1e300};
    for (const auto& c : conforms) {
        dlo = Vec3{std::min(dlo.x, c.s->lo.x), std::min(dlo.y, c.s->lo.y), std::min(dlo.z, c.s->lo.z)};
        dhi = Vec3{std::max(dhi.x, c.s->hi.x), std::max(dhi.y, c.s->hi.y), std::max(dhi.z, c.s->hi.z)};
    }
    const double span = std::max({dhi.x - dlo.x, dhi.y - dlo.y, dhi.z - dlo.z});
    const double onTol = 1e-6 * span;

    auto inDomain = [&](const Vec3& p) {
        for (const auto& c : conforms)
            if (!c.zone && c.s->insideVolume(p) != c.meshInside) return false;
        return true;
    };
    // A point on conformation surface `own`: on the domain boundary when
    // every other surface (that it does not also lie on) has it on its
    // meshable side.
    auto onBoundary = [&](const Vec3& p, const Surface* own) {
        for (const auto& c : conforms) {
            if (c.s == own || c.zone) continue;
            Vec3 hit;
            if (c.s->nearest(p, onTol * onTol, hit) >= 0) continue;
            if (c.s->insideVolume(p) != c.meshInside) return false;
        }
        return true;
    };
    // Nearest conformation triangle: surface index, triangle.
    auto nearestConform = [&](const Vec3& p, double range, int& ci, int& ti, Vec3& hit, bool withZones = true) {
        double best = range * range;
        ci = -1;
        ti = -1;
        for (std::size_t k = 0; k < conforms.size(); ++k) {
            if (!withZones && conforms[k].zone) continue;
            Vec3 h;
            const int t = conforms[k].s->nearest(p, best, h);
            if (t < 0) continue;
            const double d2 = magSqr(h - p);
            if (d2 <= best) {
                best = d2;
                ci = static_cast<int>(k);
                ti = t;
                hit = h;
            }
        }
        return ci >= 0;
    };

    // Feature segments with their dihedral angles; only those on the
    // domain boundary.
    for (FeatureSeg s : pendingSegs) {
        const Vec3 m = 0.5 * (s.a + s.b);
        std::vector<Vec3> ns;
        for (const auto& c : conforms) {
            // Triangles touching the midpoint: probe the nearest triangle
            // from points just off the edge in several directions.
            const Vec3 t = unit(s.b - s.a);
            Vec3 u = std::abs(t.x) < 0.9 ? cross(t, Vec3{1, 0, 0}) : cross(t, Vec3{0, 1, 0});
            u = unit(u);
            const Vec3 w = cross(t, u);
            const double eps = 1e-3 * mag(s.b - s.a);
            for (int k = 0; k < 8; ++k) {
                const double ang = 2 * M_PI * k / 8;
                const Vec3 q = m + eps * (std::cos(ang) * u + std::sin(ang) * w);
                Vec3 hit;
                const int tri = c.s->nearest(q, 4 * eps * eps, hit);
                if (tri < 0 || magSqr(hit - m) > 4 * eps * eps) continue;
                const Vec3 n = c.dn[static_cast<std::size_t>(tri)];
                bool dup = false;
                for (const Vec3& o : ns)
                    if (dot(o, n) > 0.999) dup = true;
                if (!dup) ns.push_back(n);
            }
        }
        double theta = 0.5 * M_PI;
        if (ns.size() >= 2) {
            theta = M_PI;
            for (std::size_t i = 0; i < ns.size(); ++i)
                for (std::size_t j = i + 1; j < ns.size(); ++j) {
                    const double a = std::acos(std::clamp(dot(ns[i], ns[j]), -1.0, 1.0));
                    theta = std::min({theta, a, M_PI - a});
                }
            theta = std::max(theta, 0.05);
        }
        s.theta = theta;
        rawSegs.push_back(s);
    }
    for (const FeatureSeg& s : rawSegs) {
        const Vec3 m = 0.5 * (s.a + s.b);
        int ci, ti;
        Vec3 hit;
        if (!nearestConform(m, 1e-4 * span, ci, ti, hit)) continue;
        if (!onBoundary(m, conforms[static_cast<std::size_t>(ci)].s)) continue;
        // Nearly flat edges are no features for the ball sampling.
        if (s.theta > 0.97 * M_PI) continue;
        features.segs.push_back(s);
    }

    // Sizes.
    SizeField size;
    size.defaultSize = defaultCellSize;
    size.inDomain = inDomain;
    double hmin = defaultCellSize;
    auto readRule = [&](const io::Dictionary& fd, SizeRule& r) {
        r.priority = fd.get<int>("priority");
        const std::string sfun = fd.get<std::string>("surfaceCellSizeFunction");
        if (sfun != "uniformValue") io::refuse(kTool, "surfaceCellSizeFunction " + sfun + " (uniformValue only)");
        const io::Dictionary* uv = fd.findDict("uniformValueCoeffs");
        const io::Dictionary& uvd = uv ? *uv : fd;
        r.surfaceSize = uvd.get<double>("surfaceCellSizeCoeff") * defaultCellSize;
        const std::string cfun = fd.get<std::string>("cellSizeFunction");
        const io::Dictionary* cc = fd.findDict(cfun + "Coeffs");
        const io::Dictionary& ccd = cc ? *cc : fd;
        if (cfun == "uniform") {
            r.kind = SizeRule::Kind::uniform;
        } else if (cfun == "uniformDistance") {
            r.kind = SizeRule::Kind::uniformDistance;
            r.distance = ccd.get<double>("distanceCoeff") * defaultCellSize;
        } else if (cfun == "linearDistance") {
            r.kind = SizeRule::Kind::linearDistance;
            r.distanceCellSize = ccd.get<double>("distanceCellSizeCoeff") * defaultCellSize;
            r.distance = ccd.get<double>("distanceCoeff") * defaultCellSize;
        } else if (cfun == "surfaceOffsetLinearDistance") {
            r.kind = SizeRule::Kind::surfaceOffsetLinearDistance;
            r.distanceCellSize = ccd.get<double>("distanceCellSizeCoeff") * defaultCellSize;
            r.surfaceOffset = ccd.get<double>("surfaceOffsetCoeff") * defaultCellSize;
            if (ccd.found("totalDistanceCoeff")) {
                if (ccd.found("linearDistanceCoeff"))
                    throw std::runtime_error(
                        "totalDistanceCoeff and linearDistanceCoeff found, specify one or other, not both.");
                r.totalDistance = ccd.get<double>("totalDistanceCoeff") * defaultCellSize;
            } else if (ccd.found("linearDistanceCoeff")) {
                r.totalDistance = ccd.get<double>("linearDistanceCoeff") * defaultCellSize + r.surfaceOffset;
            } else {
                throw std::runtime_error("totalDistanceCoeff or linearDistanceCoeff not found.");
            }
        } else {
            io::refuse(kTool, "cellSizeFunction " + cfun +
                                  " (uniform, uniformDistance, linearDistance, surfaceOffsetLinearDistance)");
        }
        hmin = std::min(hmin, r.surfaceSize);
        if (r.distanceCellSize > 0) hmin = std::min(hmin, r.distanceCellSize);
    };
    if (const io::Dictionary* scf = motion.findDict("shapeControlFunctions")) {
        for (const io::Entry* e : scf->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& fd = e->dict();
            const std::string type = fd.get<std::string>("type");
            if (type != "searchableSurfaceControl")
                io::refuse(kTool, "shape control function type " + type + " (searchableSurfaceControl only)");
            Surface* g = findGeom(e->keyword());
            if (!g) throw std::runtime_error("shapeControlFunctions entry " + e->keyword() + " is not a geometry");
            SizeFunction f;
            f.surf = g;
            const std::string mode = fd.get<std::string>("mode");
            if (mode == "inside")
                f.side = SizeFunction::Side::inside;
            else if (mode == "outside")
                f.side = SizeFunction::Side::outside;
            else if (mode == "bothSides")
                f.side = SizeFunction::Side::both;
            else
                throw std::runtime_error("Unknown mode, expected: inside, outside or bothSides");
            readRule(fd, f.rule);
            if (const io::Dictionary* rd = fd.findDict("regions")) {
                f.regionRule.assign(g->localNames.size(), -1);
                for (const io::Entry* re : rd->entries()) {
                    if (!re->isDict()) continue;
                    const auto it = std::find(g->localNames.begin(), g->localNames.end(), re->keyword());
                    if (it == g->localNames.end()) continue;
                    SizeRule r;
                    readRule(re->dict(), r);
                    f.regionRule[static_cast<std::size_t>(it - g->localNames.begin())] =
                        static_cast<int>(f.regionRules.size());
                    f.regionRules.push_back(r);
                }
            }
            size.functions.push_back(f);
        }
    }
    if (hmin <= 0) throw std::runtime_error("cell sizes must be positive");
    size.build(dlo, dhi, hmin);
    double hmaxField = hmin;
    for (float g : size.grid) hmaxField = std::max(hmaxField, static_cast<double>(g));
    const double ballGridH = std::max(0.5 * kAlpha * hmaxField, span / 1024.0);
    features.index(2 * ballGridH);
    double minHalfSin = 1.0;
    for (const FeatureSeg& s : features.segs) minHalfSin = std::min(minHalfSin, std::sin(0.5 * s.theta));
    minHalfSin = std::max(minHalfSin, 0.02);
    std::cout << "Size field: " << size.nx << " x " << size.ny << " x " << size.nz << " nodes, " << features.segs.size()
              << " feature edges (" << std::setprecision(3) << elapsed() << " s)\n";

    // ---- Feature graph: nodes (merged segment ends), chains between corners.
    std::vector<Vec3> fnode;
    std::vector<std::array<int, 2> > fsegNodes;
    {
        PointGrid ng;
        ng.h = std::max(hmin, span / 512.0);
        const double mergeTol = 1e-7 * span;
        auto nodeOf = [&](const Vec3& p) {
            int found = -1;
            ng.query(p, mergeTol, [&](int i) {
                if (found < 0 && magSqr(fnode[static_cast<std::size_t>(i)] - p) <= mergeTol * mergeTol) found = i;
            });
            if (found >= 0) return found;
            fnode.push_back(p);
            ng.insert(p, static_cast<int>(fnode.size()) - 1);
            return static_cast<int>(fnode.size()) - 1;
        };
        for (const FeatureSeg& s : features.segs) fsegNodes.push_back({nodeOf(s.a), nodeOf(s.b)});
    }
    std::vector<std::vector<int> > nodeSegs(fnode.size());
    for (std::size_t s = 0; s < fsegNodes.size(); ++s)
        if (fsegNodes[s][0] != fsegNodes[s][1]) {
            nodeSegs[static_cast<std::size_t>(fsegNodes[s][0])].push_back(static_cast<int>(s));
            nodeSegs[static_cast<std::size_t>(fsegNodes[s][1])].push_back(static_cast<int>(s));
        }
    auto segDirFrom = [&](int s, int node) {
        const auto& sn = fsegNodes[static_cast<std::size_t>(s)];
        const int other = sn[0] == node ? sn[1] : sn[0];
        return unit(fnode[static_cast<std::size_t>(other)] - fnode[static_cast<std::size_t>(node)]);
    };
    std::vector<char> isCorner(fnode.size(), 0);
    for (std::size_t n = 0; n < fnode.size(); ++n) {
        const auto& ss = nodeSegs[n];
        if (ss.empty()) continue;
        if (ss.size() != 2) {
            isCorner[n] = 1;
            continue;
        }
        const Vec3 d0 = segDirFrom(ss[0], static_cast<int>(n)), d1 = segDirFrom(ss[1], static_cast<int>(n));
        if (dot(d0, d1) > -std::cos(M_PI / 4)) isCorner[n] = 1;  // turns by more than 45 degrees
    }
    // Corner angle: the smallest angle between two edges leaving it.
    std::vector<double> cornerAngle(fnode.size(), M_PI);
    for (std::size_t n = 0; n < fnode.size(); ++n) {
        if (!isCorner[n]) continue;
        const auto& ss = nodeSegs[n];
        for (std::size_t i = 0; i < ss.size(); ++i)
            for (std::size_t j = i + 1; j < ss.size(); ++j) {
                const double a = std::acos(std::clamp(
                    dot(segDirFrom(ss[i], static_cast<int>(n)), segDirFrom(ss[j], static_cast<int>(n))), -1.0, 1.0));
                cornerAngle[n] = std::min(cornerAngle[n], a);
            }
        cornerAngle[n] = std::max(cornerAngle[n], 0.05);
    }
    struct Chain {
        std::vector<int> nodes;  // polyline nodes; closed when front == back and no corner
        bool closed = false;
    };
    std::vector<Chain> chains;
    {
        std::vector<char> used(fsegNodes.size(), 0);
        auto walk = [&](int startNode, int firstSeg) {
            Chain ch;
            ch.nodes.push_back(startNode);
            int node = startNode, seg = firstSeg;
            while (true) {
                used[static_cast<std::size_t>(seg)] = 1;
                const auto& sn = fsegNodes[static_cast<std::size_t>(seg)];
                node = sn[0] == node ? sn[1] : sn[0];
                ch.nodes.push_back(node);
                if (isCorner[static_cast<std::size_t>(node)] || node == startNode) break;
                int next = -1;
                for (int s : nodeSegs[static_cast<std::size_t>(node)])
                    if (!used[static_cast<std::size_t>(s)]) next = s;
                if (next < 0) break;
                seg = next;
            }
            ch.closed = ch.nodes.front() == ch.nodes.back() && !isCorner[static_cast<std::size_t>(startNode)];
            chains.push_back(ch);
        };
        for (std::size_t n = 0; n < fnode.size(); ++n)
            if (isCorner[n])
                for (int s : nodeSegs[n])
                    if (!used[static_cast<std::size_t>(s)]) walk(static_cast<int>(n), s);
        for (std::size_t s = 0; s < fsegNodes.size(); ++s)
            if (!used[s] && fsegNodes[s][0] != fsegNodes[s][1]) walk(fsegNodes[s][0], static_cast<int>(s));
    }

    // ---- Protecting balls.
    auto exactSize = [&](const Vec3& p) { return std::min(size.evaluate(p), size(p)); };
    // Face ball radius: the cell size, limited near features.
    auto faceRadius = [&](const Vec3& p, double hloc) {
        double r = kAlpha * hloc;
        double theta;
        const double d = features.nearest(p, r / (kKappa * minHalfSin), theta);
        const double kappa = kKappa * std::sin(0.5 * theta);
        r = std::min(r, std::max(kappa * d, 0.15 * kAlpha * hloc));
        return r;
    };

    std::vector<Ball> balls;
    std::vector<Seed> seeds;
    {
        PointGrid bg;
        bg.h = ballGridH;
        double rmax = 0;
        auto addBall = [&](const Ball& b) {
            balls.push_back(b);
            bg.insert(b.c, static_cast<int>(balls.size()) - 1);
            rmax = std::max(rmax, b.r);
        };
        auto patchAt = [&](const Vec3& p, Vec3* n) {
            int ci, ti;
            Vec3 hit;
            if (!nearestConform(p, 1e-3 * span + hmin, ci, ti, hit, false)) return -1;
            const Conform& c = conforms[static_cast<std::size_t>(ci)];
            if (n) *n = c.dn[static_cast<std::size_t>(ti)];
            return c.patchStart + c.s->triRegion[static_cast<std::size_t>(ti)];
        };
        // Corners.
        std::vector<double> cornerR(fnode.size(), 0);
        for (std::size_t n = 0; n < fnode.size(); ++n) {
            if (!isCorner[n]) continue;
            Ball b;
            b.c = fnode[n];
            b.r = kAlpha * exactSize(b.c);
            b.kind = 0;
            b.patch = patchAt(b.c, &b.n);
            cornerR[n] = b.r;
            addBall(b);
        }
        // Edges: along each chain at equal steps of the integral of
        // 1 / spacing, between the corner balls.
        for (const Chain& ch : chains) {
            std::vector<double> s(ch.nodes.size(), 0);
            for (std::size_t k = 1; k < ch.nodes.size(); ++k)
                s[k] = s[k - 1] + mag(fnode[static_cast<std::size_t>(ch.nodes[k])] -
                                      fnode[static_cast<std::size_t>(ch.nodes[k - 1])]);
            const double L = s.back();
            if (L <= 0) continue;
            auto at = [&](double t) {
                const std::size_t k = std::min<std::size_t>(
                    static_cast<std::size_t>(std::upper_bound(s.begin(), s.end(), t) - s.begin()), s.size() - 1);
                const std::size_t k0 = k == 0 ? 0 : k - 1;
                const double seg = s[k] - s[k0];
                const double u = seg > 0 ? (t - s[k0]) / seg : 0;
                return fnode[static_cast<std::size_t>(ch.nodes[k0])] +
                       u * (fnode[static_cast<std::size_t>(ch.nodes[k])] -
                            fnode[static_cast<std::size_t>(ch.nodes[k0])]);
            };
            const int n0 = ch.nodes.front(), n1 = ch.nodes.back();
            const bool c0 = !ch.closed && isCorner[static_cast<std::size_t>(n0)];
            const bool c1 = !ch.closed && isCorner[static_cast<std::size_t>(n1)];
            const double k0 = kKappa * std::sin(0.5 * cornerAngle[static_cast<std::size_t>(n0)]);
            const double k1 = kKappa * std::sin(0.5 * cornerAngle[static_cast<std::size_t>(n1)]);
            // Start/end of the sampled stretch.
            const double a0 = c0 ? std::min(0.9 * cornerR[static_cast<std::size_t>(n0)], 0.45 * L) : 0.0;
            const double a1 = c1 ? L - std::min(0.9 * cornerR[static_cast<std::size_t>(n1)], 0.45 * L) : L;
            auto radius = [&](double t) {
                const Vec3 p = at(t);
                double r = kAlpha * size(p);
                if (c0) r = std::min(r, std::max(k0 * t, 0.05 * r));
                if (c1) r = std::min(r, std::max(k1 * (L - t), 0.05 * r));
                return r;
            };
            // Integrate 1/(spacing) over [a0, a1].
            const int nInt = 400;
            std::vector<double> cum(nInt + 1, 0);
            const double dt = (a1 - a0) / nInt;
            for (int i = 0; i < nInt; ++i) {
                const double tm = a0 + (i + 0.5) * dt;
                cum[static_cast<std::size_t>(i) + 1] =
                    cum[static_cast<std::size_t>(i)] + dt / (kEdgeSpacing * radius(tm));
            }
            const double total = cum.back();
            long nSteps = std::max(1L, static_cast<long>(std::ceil(total)));
            if (ch.closed) nSteps = std::max(nSteps, 4L);
            auto tOf = [&](double target) {
                const std::size_t k =
                    static_cast<std::size_t>(std::lower_bound(cum.begin(), cum.end(), target) - cum.begin());
                if (k == 0) return a0;
                const double f = (target - cum[k - 1]) / std::max(cum[k] - cum[k - 1], 1e-300);
                return a0 + (static_cast<double>(k - 1) + f) * dt;
            };
            const long first = c0 ? 0 : 0, last = ch.closed ? nSteps - 1 : (c1 ? nSteps : nSteps);
            for (long i = first; i <= last; ++i) {
                if (ch.closed && i == nSteps) break;
                const double t = tOf(total * static_cast<double>(i) / static_cast<double>(nSteps));
                Ball b;
                b.c = at(t);
                b.r = radius(t);
                b.kind = 1;
                b.patch = patchAt(b.c, &b.n);
                addBall(b);
            }
        }
        const std::size_t nFeatureBalls = balls.size();
        // Faces: maximal Poisson disk sampling of candidate points.
        struct Cand {
            Vec3 p;
            int conform, tri;
            std::uint64_t key;
        };
        std::vector<Cand> cands;
        Rng rng(12345);
        for (std::size_t ci = 0; ci < conforms.size(); ++ci) {
            const Surface& s = *conforms[ci].s;
            for (std::size_t t = 0; t < s.tris.size(); ++t) {
                const Vec3& A = s.pts[static_cast<std::size_t>(s.tris[t][0])];
                const Vec3& B = s.pts[static_cast<std::size_t>(s.tris[t][1])];
                const Vec3& C = s.pts[static_cast<std::size_t>(s.tris[t][2])];
                const Vec3 m = (1.0 / 3.0) * (A + B + C);
                double h = size(m);
                for (const Vec3* v : {&A, &B, &C}) h = std::min(h, size(*v));
                const double r = std::max(0.4 * kAlpha * h, std::min(faceRadius(m, h), kAlpha * h));
                const double eps = 0.25 * r;
                const long n = std::max(1L, static_cast<long>(std::ceil(2.0 * s.area[t] / (eps * eps))));
                for (long k = 0; k < n; ++k) {
                    double u = rng.uniform(), v = rng.uniform();
                    if (u + v > 1) {
                        u = 1 - u;
                        v = 1 - v;
                    }
                    cands.push_back(
                        {A + u * (B - A) + v * (C - A), static_cast<int>(ci), static_cast<int>(t), rng.next()});
                }
            }
        }
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.key < b.key; });
        std::size_t nOff = 0;
        for (const Cand& cd : cands) {
            bool covered = false;
            bg.query(cd.p, kBeta * rmax, [&](int j) {
                if (covered) return;
                const Ball& b = balls[static_cast<std::size_t>(j)];
                if (magSqr(cd.p - b.c) < kBeta * kBeta * b.r * b.r) covered = true;
            });
            if (covered) continue;
            const Conform& c = conforms[static_cast<std::size_t>(cd.conform)];
            if (!onBoundary(cd.p, c.s)) {
                ++nOff;
                continue;
            }
            Ball b;
            b.c = cd.p;
            b.r = faceRadius(cd.p, exactSize(cd.p));
            b.kind = 2;
            b.patch = c.zone ? -1 : c.patchStart + c.s->triRegion[static_cast<std::size_t>(cd.tri)];
            b.zone = c.zone;
            b.n = c.dn[static_cast<std::size_t>(cd.tri)];
            b.conform = cd.conform;
            b.tri = cd.tri;
            addBall(b);
        }
        (void)nOff;
        // Relax the face balls towards a regular spacing (repulsion only,
        // re-projected onto their surface), then fill the holes left.
        auto rebuildGrid = [&]() {
            bg = PointGrid{};
            bg.h = ballGridH;
            rmax = 0;
            for (std::size_t i = 0; i < balls.size(); ++i) {
                bg.insert(balls[i].c, static_cast<int>(i));
                rmax = std::max(rmax, balls[i].r);
            }
        };
        for (int it = 0; it < kRelax; ++it) {
            std::vector<Vec3> disp(balls.size(), Vec3{0, 0, 0});
            for (std::size_t i = nFeatureBalls; i < balls.size(); ++i) {
                const Ball& a = balls[i];
                bg.query(a.c, kSpacing * rmax, [&](int j) {
                    if (static_cast<std::size_t>(j) == i) return;
                    const Ball& b = balls[static_cast<std::size_t>(j)];
                    const double s = 0.5 * kSpacing * (a.r + b.r);
                    const Vec3 d = a.c - b.c;
                    const double l = mag(d);
                    if (l >= s || l <= 0) return;
                    const double f = b.kind == 2 ? 0.5 : 1.0;
                    disp[i] = disp[i] + (f * (s - l) / l) * d;
                });
            }
            double maxMove = 0;
            for (std::size_t i = nFeatureBalls; i < balls.size(); ++i) {
                Ball& b = balls[i];
                Vec3 m = disp[i];
                const double ml = mag(m);
                if (ml <= 0) continue;
                if (ml > 0.25 * b.r) m = (0.25 * b.r / ml) * m;
                const Conform& c = conforms[static_cast<std::size_t>(b.conform)];
                Vec3 hit;
                const int tri = c.s->nearest(b.c + m, 4 * b.r * b.r, hit);
                if (tri < 0 || !onBoundary(hit, c.s)) continue;
                maxMove = std::max(maxMove, mag(hit - b.c) / b.r);
                b.c = hit;
                b.tri = tri;
                b.n = c.dn[static_cast<std::size_t>(tri)];
                b.patch = c.zone ? -1 : c.patchStart + c.s->triRegion[static_cast<std::size_t>(tri)];
                b.zone = c.zone;
                b.r = faceRadius(hit, exactSize(hit));
            }
            rebuildGrid();
            if (maxMove < 0.01) break;
        }
        for (const Cand& cd : cands) {
            bool covered = false;
            bg.query(cd.p, kBeta * rmax, [&](int j) {
                if (covered) return;
                const Ball& b = balls[static_cast<std::size_t>(j)];
                if (magSqr(cd.p - b.c) < kBeta * kBeta * b.r * b.r) covered = true;
            });
            if (covered) continue;
            const Conform& c = conforms[static_cast<std::size_t>(cd.conform)];
            if (!onBoundary(cd.p, c.s)) continue;
            Ball b;
            b.c = cd.p;
            b.r = faceRadius(cd.p, exactSize(cd.p));
            b.kind = 2;
            b.patch = c.zone ? -1 : c.patchStart + c.s->triRegion[static_cast<std::size_t>(cd.tri)];
            b.zone = c.zone;
            b.n = c.dn[static_cast<std::size_t>(cd.tri)];
            b.conform = cd.conform;
            b.tri = cd.tri;
            addBall(b);
        }

        // ---- Generators: the uncovered meeting points of ball triples.
        std::vector<std::vector<int> > nb(balls.size());
        for (std::size_t i = 0; i < balls.size(); ++i)
            bg.query(balls[i].c, balls[i].r + rmax, [&](int j) {
                if (static_cast<std::size_t>(j) == i) return;
                const Ball& a = balls[i];
                const Ball& b = balls[static_cast<std::size_t>(j)];
                if (magSqr(a.c - b.c) < (a.r + b.r) * (a.r + b.r)) nb[i].push_back(j);
            });
        for (auto& v : nb) std::sort(v.begin(), v.end());
        auto covered = [&](const Vec3& p, int i, int j, int k) {
            bool cov = false;
            bg.query(p, rmax, [&](int l) {
                if (cov || l == i || l == j || l == k) return;
                const Ball& b = balls[static_cast<std::size_t>(l)];
                if (magSqr(p - b.c) < b.r * b.r * (1 - 1e-9)) cov = true;
            });
            return cov;
        };
        seeds.clear();
        std::vector<std::array<int, 3> > badTriples;
        for (std::size_t i = 0; i < balls.size(); ++i) {
            for (int j : nb[i]) {
                if (j <= static_cast<int>(i)) continue;
                for (int k : nb[static_cast<std::size_t>(j)]) {
                    if (k <= j) continue;
                    if (!std::binary_search(nb[i].begin(), nb[i].end(), k)) continue;
                    const Ball& A = balls[i];
                    const Ball& B = balls[static_cast<std::size_t>(j)];
                    const Ball& C = balls[static_cast<std::size_t>(k)];
                    Vec3 p, q;
                    if (!threeSpheres(A.c, A.r, B.c, B.r, C.c, C.r, p, q)) continue;
                    bool cp = covered(p, static_cast<int>(i), j, k), cq = covered(q, static_cast<int>(i), j, k);
                    if (cp && cq) continue;
                    if (cp != cq) badTriples.push_back({static_cast<int>(i), j, k});
                    // Outward: along the mean surface normal of the face balls.
                    Vec3 n{0, 0, 0};
                    for (const Ball* b : {&A, &B, &C}) n = n + b->n;
                    if (dot(p - q, n) < 0) {
                        std::swap(p, q);
                        std::swap(cp, cq);
                    }
                    // Patch: the most common face-ball patch.
                    int patch = -1;
                    {
                        const int pa[3] = {A.patch, B.patch, C.patch};
                        int best = 0;
                        for (int x = 0; x < 3; ++x) {
                            int cnt = 0;
                            for (int y = 0; y < 3; ++y) cnt += pa[y] == pa[x];
                            if (cnt > best && pa[x] >= 0) {
                                best = cnt;
                                patch = pa[x];
                            }
                        }
                    }
                    // On a zone surface both generators of the pair are cells
                    // (when inside the domain): their Voronoi face is an
                    // internal face on the surface.
                    if (A.zone || B.zone || C.zone) {
                        if (!cp && inDomain(p)) seeds.push_back({p, true, {static_cast<int>(i), j, k}, -1});
                        if (!cq && inDomain(q)) seeds.push_back({q, true, {static_cast<int>(i), j, k}, -1});
                        continue;
                    }
                    // An unpaired generator (its partner is covered) is kept on
                    // its side: the Voronoi boundary there runs over the faces of
                    // the flat tetrahedron of four nearly cospherical centres.
                    if (!cp) seeds.push_back({p, false, {static_cast<int>(i), j, k}, patch});
                    if (!cq) seeds.push_back({q, true, {static_cast<int>(i), j, k}, patch});
                }
            }
        }
        std::cout << "Surface sampling: " << nFeatureBalls << " feature and " << balls.size() - nFeatureBalls
                  << " face balls, " << seeds.size() / 2 << " generator pairs, " << badTriples.size() << " unpaired ("
                  << elapsed() << " s)\n";
    }

    // ---- Volume generators: octree leaves of about the local cell size,
    // outside all balls.
    PointGrid bgAll;
    bgAll.h = ballGridH;
    double rmaxAll = 0;
    for (std::size_t i = 0; i < balls.size(); ++i) {
        bgAll.insert(balls[i].c, static_cast<int>(i));
        rmaxAll = std::max(rmaxAll, balls[i].r);
    }
    auto inBall = [&](const Vec3& p, int& which) {
        which = -1;
        double worst = 0;
        bgAll.query(p, rmaxAll * (1 + kMargin), [&](int i) {
            const Ball& b = balls[static_cast<std::size_t>(i)];
            const double rr = b.r * (1 + kMargin);
            const double d2 = magSqr(p - b.c);
            if (d2 < rr * rr) {
                const double depth = rr - std::sqrt(d2);
                if (depth > worst) {
                    worst = depth;
                    which = i;
                }
            }
        });
        return which >= 0;
    };
    std::vector<Vec3> vol;
    {
        const double cube = span * 1.0001;
        const Vec3 c0 = 0.5 * (dlo + dhi);
        struct Node {
            Vec3 c;
            double h;
        };
        std::vector<Node> stack{{c0, cube}};
        Rng vrng(777);
        while (!stack.empty()) {
            const Node nd = stack.back();
            stack.pop_back();
            // Skip cells entirely outside the domain bounding box.
            const double hh = 0.5 * nd.h;
            if (nd.c.x + hh < dlo.x || nd.c.x - hh > dhi.x || nd.c.y + hh < dlo.y || nd.c.y - hh > dhi.y ||
                nd.c.z + hh < dlo.z || nd.c.z - hh > dhi.z)
                continue;
            double hl = size(nd.c);
            for (int k = 0; k < 8; ++k)
                hl = std::min(hl, size(nd.c + Vec3{(k & 1) ? hh : -hh, (k & 2) ? hh : -hh, (k & 4) ? hh : -hh}));
            if (nd.h > 2.0 * hl) {
                const double q = 0.25 * nd.h;
                for (int k = 0; k < 8; ++k)
                    stack.push_back({nd.c + Vec3{(k & 1) ? q : -q, (k & 2) ? q : -q, (k & 4) ? q : -q}, 0.5 * nd.h});
                continue;
            }
            // About one generator per 0.77 h^3 (generator spacing h on a
            // body-centred cubic packing), at random places in the leaf.
            const double expect = nd.h * nd.h * nd.h / (0.77 * hl * hl * hl);
            long n = static_cast<long>(expect);
            if (vrng.uniform() < expect - static_cast<double>(n)) ++n;
            for (long k = 0; k < n; ++k) {
                const Vec3 p = nd.c + Vec3{(vrng.uniform() - 0.5) * nd.h, (vrng.uniform() - 0.5) * nd.h,
                                           (vrng.uniform() - 0.5) * nd.h};
                int w;
                if (!inDomain(p) || inBall(p, w)) continue;
                vol.push_back(p);
            }
        }
    }
    std::cout << "Initial volume generators: " << vol.size() << " (" << elapsed() << " s)\n";

    // Surface generators (deduplicated).
    std::vector<Seed> surf;
    {
        PointGrid sg;
        sg.h = std::max(kAlpha * hmin, span / 1024.0);
        const double tol = 1e-9 * span;
        for (const Seed& s : seeds) {
            bool dup = false;
            sg.query(s.p, tol, [&](int i) {
                if (magSqr(surf[static_cast<std::size_t>(i)].p - s.p) <= tol * tol) dup = true;
            });
            if (dup) continue;
            sg.insert(s.p, static_cast<int>(surf.size()));
            surf.push_back(s);
        }
    }

    // ---- Lloyd iterations on the volume generators.
    delaunay::Tetrahedralisation dt;
    std::vector<P3> all;
    auto buildAll = [&]() {
        all.clear();
        for (const Seed& s : surf) all.push_back(toP(s.p));
        for (const Vec3& v : vol) all.push_back(toP(v));
        dt.build(all);
    };
    std::size_t nSurf = surf.size();
    std::vector<std::vector<int> > vTets;
    auto buildVertexTets = [&]() {
        vTets.assign(all.size() + 4, {});
        const auto& tets = dt.tets();
        for (std::size_t t = 0; t < tets.size(); ++t) {
            if (!tets[t].alive) continue;
            for (int v : tets[t].v) vTets[static_cast<std::size_t>(v)].push_back(static_cast<int>(t));
        }
    };
    std::vector<P3> cc;
    auto circumcentres = [&]() {
        const auto& tets = dt.tets();
        const auto& P = dt.points();
        cc.assign(tets.size(), P3{});
        std::vector<int> bad;
        for (std::size_t t = 0; t < tets.size(); ++t) {
            if (!tets[t].alive) continue;
            const P3& a = P[static_cast<std::size_t>(tets[t].v[0])];
            const P3& b = P[static_cast<std::size_t>(tets[t].v[1])];
            const P3& c = P[static_cast<std::size_t>(tets[t].v[2])];
            const P3& d = P[static_cast<std::size_t>(tets[t].v[3])];
            cc[t] = delaunay::circumcentre(a, b, c, d);
            // A nearly flat tetrahedron of (nearly) cospherical points has an
            // ill-conditioned circumcentre: take a face neighbour's instead.
            const double L = std::max({magSqr(toV(b) - toV(a)), magSqr(toV(c) - toV(a)), magSqr(toV(d) - toV(a)),
                                       magSqr(toV(c) - toV(b)), magSqr(toV(d) - toV(b)), magSqr(toV(d) - toV(c))});
            const double R2 = magSqr(toV(cc[t]) - toV(a));
            if (!std::isfinite(R2) || R2 > 2500.0 * L) bad.push_back(static_cast<int>(t));
        }
        std::vector<char> isBad(tets.size(), 0);
        for (int t : bad) isBad[static_cast<std::size_t>(t)] = 1;
        for (int pass = 0; pass < 8 && !bad.empty(); ++pass) {
            std::vector<int> still;
            for (int t : bad) {
                int src = -1;
                for (int nb : tets[static_cast<std::size_t>(t)].n)
                    if (nb >= 0 && tets[static_cast<std::size_t>(nb)].alive && !isBad[static_cast<std::size_t>(nb)]) {
                        bool super = false;
                        for (int v : tets[static_cast<std::size_t>(nb)].v)
                            super = super || delaunay::Tetrahedralisation::isSuper(v);
                        if (!super) {
                            src = nb;
                            break;
                        }
                    }
                if (src < 0) {
                    still.push_back(t);
                    continue;
                }
                cc[static_cast<std::size_t>(t)] = cc[static_cast<std::size_t>(src)];
            }
            for (int t : bad)
                if (std::find(still.begin(), still.end(), t) == still.end()) isBad[static_cast<std::size_t>(t)] = 0;
            bad.swap(still);
        }
    };
    int iter = 0;
    for (; iter < maxSmoothing; ++iter) {
        buildAll();
        buildVertexTets();
        circumcentres();
        const auto& P = dt.points();
        double maxMoveRel = 0, sumMoveRel = 0;
        std::vector<int> ring;
        std::vector<Vec3> next(vol.size());
        std::vector<char> keep(vol.size(), 1);
        for (std::size_t k = 0; k < vol.size(); ++k) {
            const int v = static_cast<int>(nSurf + k) + 4;
            if (!dt.inserted(v)) {
                keep[k] = 0;
                continue;
            }
            const Vec3 x = vol[k];
            // Voronoi cell: pyramids from x over each face (fan of circumcentres).
            double W = 0;
            Vec3 S{0, 0, 0};
            std::set<int> done;
            bool unbounded = false;
            for (int t : vTets[static_cast<std::size_t>(v)]) {
                for (int u : dt.tets()[static_cast<std::size_t>(t)].v) {
                    if (u == v || done.count(u)) continue;
                    done.insert(u);
                    if (delaunay::Tetrahedralisation::isSuper(u)) unbounded = true;
                    dt.edgeRing(t, v, u, ring);
                    const Vec3 a = toV(cc[static_cast<std::size_t>(ring[0])]);
                    for (std::size_t m = 1; m + 1 < ring.size(); ++m) {
                        const Vec3 b = toV(cc[static_cast<std::size_t>(ring[m])]);
                        const Vec3 c = toV(cc[static_cast<std::size_t>(ring[m + 1])]);
                        const double V = std::abs(dot(a - x, cross(b - x, c - x))) / 6.0;
                        const Vec3 g = 0.25 * (x + a + b + c);
                        const double h = size(g);
                        const double w = V / (h * h * h * h * h);
                        W += w;
                        S = S + w * g;
                    }
                }
            }
            if (unbounded || W <= 0) {
                next[k] = x;
                continue;
            }
            Vec3 y = (1.0 / W) * S;
            int which;
            for (int pass = 0; pass < 3 && inBall(y, which); ++pass) {
                const Ball& b = balls[static_cast<std::size_t>(which)];
                const Vec3 d = y - b.c;
                const double m = mag(d);
                y = b.c + (b.r * (1 + kMargin) * 1.0001 / std::max(m, 1e-300)) * (m > 0 ? d : Vec3{1, 0, 0});
            }
            if (inBall(y, which) || !inDomain(y)) y = x;
            const double h = size(x);
            maxMoveRel = std::max(maxMoveRel, mag(y - x) / h);
            sumMoveRel += mag(y - x) / h;
            next[k] = y;
        }
        (void)P;
        std::vector<Vec3> nv;
        for (std::size_t k = 0; k < vol.size(); ++k)
            if (keep[k]) nv.push_back(next[k]);
        vol.swap(nv);
        const double meanMoveRel = sumMoveRel / static_cast<double>(std::max<std::size_t>(vol.size(), 1));
        if (iter % 10 == 0)
            std::cout << "Smoothing iteration " << iter << ": mean move " << meanMoveRel << ", max " << maxMoveRel
                      << " cell sizes (" << elapsed() << " s)\n";
        // Converged when the generators move on average less than 0.3% of
        // the cell size (a few near the balls may keep oscillating).
        if (meanMoveRel < 0.003) {
            ++iter;
            break;
        }
    }
    std::cout << "Smoothing: " << iter << " iterations (" << elapsed() << " s)\n";

    struct Face {
        std::vector<int> v;
        int own, nei, patch;
    };
    std::vector<int> cellGen;
    std::vector<Face> internal, boundary;
    std::size_t nOffSurface = 0, nPinched = 0;
    PolyMesh mesh;
    std::vector<label> pSize;
    for (int repair = 0;; ++repair) {
        // ---- The Voronoi mesh of the inner generators.
        buildAll();
        buildVertexTets();
        circumcentres();
        const auto& tets = dt.tets();
        auto isInner = [&](int v) {
            if (delaunay::Tetrahedralisation::isSuper(v)) return false;
            const std::size_t i = static_cast<std::size_t>(v - 4);
            return i >= nSurf || surf[i].inner;
        };
        // Vertex of each tetrahedron touching an inner generator: a ball centre
        // when its four generators lie on one ball's sphere, else the
        // circumcentre.
        std::vector<int> tetVertex(tets.size(), -1);
        std::vector<Vec3> vpts;
        std::vector<int> ballVertex(balls.size(), -1);
        for (std::size_t t = 0; t < tets.size(); ++t) {
            if (!tets[t].alive) continue;
            bool any = false;
            for (int v : tets[t].v) any = any || isInner(v);
            if (!any) continue;
            int common = -1;
            bool allSurf = true;
            for (int v : tets[t].v)
                if (delaunay::Tetrahedralisation::isSuper(v) || static_cast<std::size_t>(v - 4) >= nSurf)
                    allSurf = false;
            if (allSurf) {
                const auto& b0 = surf[static_cast<std::size_t>(tets[t].v[0] - 4)].balls;
                double bestD = 1e300;
                for (int b : b0) {
                    bool inAll = true;
                    for (int m = 1; m < 4; ++m) {
                        const auto& bm =
                            surf[static_cast<std::size_t>(tets[t].v[static_cast<std::size_t>(m)] - 4)].balls;
                        if (std::find(bm.begin(), bm.end(), b) == bm.end()) inAll = false;
                    }
                    if (!inAll) continue;
                    const double d = magSqr(balls[static_cast<std::size_t>(b)].c - toV(cc[t]));
                    if (common < 0 || d < bestD) {
                        common = b;
                        bestD = d;
                    }
                }
            }
            if (common >= 0) {
                if (ballVertex[static_cast<std::size_t>(common)] < 0) {
                    ballVertex[static_cast<std::size_t>(common)] = static_cast<int>(vpts.size());
                    vpts.push_back(balls[static_cast<std::size_t>(common)].c);
                }
                tetVertex[t] = ballVertex[static_cast<std::size_t>(common)];
            } else {
                tetVertex[t] = static_cast<int>(vpts.size());
                vpts.push_back(toV(cc[t]));
            }
        }
        // Merge Voronoi vertices closer than 1e-3 of the cell size (nearly
        // cospherical generators), keeping the ball centres where they are.
        {
            std::vector<char> isBallV(vpts.size(), 0);
            for (int bv : ballVertex)
                if (bv >= 0) isBallV[static_cast<std::size_t>(bv)] = 1;
            PointGrid mg;
            mg.h = std::max(hmin, span / 1024.0);
            std::vector<int> rep(vpts.size(), -1);
            for (int pass = 0; pass < 2; ++pass)
                for (std::size_t v = 0; v < vpts.size(); ++v) {
                    if ((pass == 0) != (isBallV[v] != 0)) continue;
                    const double tol = 1e-3 * size(vpts[v]);
                    int found = -1;
                    double best = tol * tol;
                    mg.query(vpts[v], tol, [&](int u) {
                        const double d2 = magSqr(vpts[static_cast<std::size_t>(u)] - vpts[v]);
                        if (d2 <= best && !(pass == 0 && isBallV[static_cast<std::size_t>(u)])) {
                            best = d2;
                            found = u;
                        }
                    });
                    if (found >= 0) {
                        rep[v] = found;
                    } else {
                        rep[v] = static_cast<int>(v);
                        mg.insert(vpts[v], static_cast<int>(v));
                    }
                }
            for (int& tv : tetVertex)
                if (tv >= 0) tv = rep[static_cast<std::size_t>(tv)];
        }
        // Cells: the inner generators, in Hilbert-like spatial order.
        cellGen.clear();
        for (std::size_t v = 4; v < all.size() + 4; ++v)
            if (dt.inserted(static_cast<int>(v)) && isInner(static_cast<int>(v)))
                cellGen.push_back(static_cast<int>(v));
        {
            const double cellH = std::max(span / 64.0, 1e-300);
            auto key = [&](int v) {
                const P3& p = all[static_cast<std::size_t>(v - 4)];
                const long a = static_cast<long>(std::floor((p.z - dlo.z) / cellH));
                const long b = static_cast<long>(std::floor((p.y - dlo.y) / cellH));
                return std::make_tuple(a, (a % 2 == 0) ? b : -b, ((a + b) % 2 == 0) ? p.x : -p.x);
            };
            std::stable_sort(cellGen.begin(), cellGen.end(), [&](int x, int y) { return key(x) < key(y); });
        }
        std::vector<int> cellOf(all.size() + 4, -1);
        for (std::size_t c = 0; c < cellGen.size(); ++c)
            cellOf[static_cast<std::size_t>(cellGen[c])] = static_cast<int>(c);
        internal.clear();
        boundary.clear();
        std::vector<int> ring;
        nOffSurface = 0;
        nPinched = 0;
        for (std::size_t c = 0; c < cellGen.size(); ++c) {
            const int g = cellGen[c];
            std::set<int> done;
            for (int t : vTets[static_cast<std::size_t>(g)]) {
                for (int u : tets[static_cast<std::size_t>(t)].v) {
                    if (u == g || done.count(u)) continue;
                    done.insert(u);
                    if (delaunay::Tetrahedralisation::isSuper(u))
                        throw std::runtime_error(
                            "the surface generators do not enclose the volume (a cell is unbounded)");
                    const int cu = cellOf[static_cast<std::size_t>(u)];
                    if (cu >= 0 && cu < static_cast<int>(c)) continue;  // internal face done from the other side
                    dt.edgeRing(t, g, u, ring);
                    std::vector<int> fv;
                    for (int rt : ring) {
                        const int vv = tetVertex[static_cast<std::size_t>(rt)];
                        if (fv.empty() || fv.back() != vv) fv.push_back(vv);
                    }
                    while (fv.size() > 1 && fv.front() == fv.back()) fv.pop_back();
                    if (fv.size() < 3) continue;
                    {
                        std::vector<int> sorted(fv);
                        std::sort(sorted.begin(), sorted.end());
                        if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) ++nPinched;
                    }
                    // Orientation: owner -> neighbour.
                    Vec3 n{0, 0, 0};
                    for (std::size_t k = 0; k < fv.size(); ++k) {
                        const Vec3& a = vpts[static_cast<std::size_t>(fv[k])];
                        const Vec3& b = vpts[static_cast<std::size_t>(fv[(k + 1) % fv.size()])];
                        n = n + cross(a, b);
                    }
                    const Vec3 d =
                        toV(all[static_cast<std::size_t>(u - 4)]) - toV(all[static_cast<std::size_t>(g - 4)]);
                    if (dot(n, d) < 0) std::reverse(fv.begin(), fv.end());
                    if (cu >= 0) {
                        internal.push_back({fv, static_cast<int>(c), cu, -1});
                    } else {
                        // Boundary: the patch of the generator pair, else of the
                        // nearest surface.
                        const std::size_t si = static_cast<std::size_t>(g - 4), su = static_cast<std::size_t>(u - 4);
                        int patch = -1;
                        if (si < nSurf && su < nSurf && surf[si].balls == surf[su].balls) patch = surf[si].patch;
                        if (patch < 0) {
                            ++nOffSurface;
                            Vec3 fc{0, 0, 0};
                            for (int vv : fv) fc = fc + vpts[static_cast<std::size_t>(vv)];
                            fc = (1.0 / static_cast<double>(fv.size())) * fc;
                            int ci, ti;
                            Vec3 hit;
                            if (nearestConform(fc, span, ci, ti, hit, false))
                                patch =
                                    conforms[static_cast<std::size_t>(ci)].patchStart +
                                    conforms[static_cast<std::size_t>(ci)].s->triRegion[static_cast<std::size_t>(ti)];
                            else
                                patch = 0;
                        }
                        boundary.push_back({fv, static_cast<int>(c), -1, patch});
                    }
                }
            }
        }
        std::sort(internal.begin(), internal.end(),
                  [](const Face& x, const Face& y) { return x.own != y.own ? x.own < y.own : x.nei < y.nei; });
        std::stable_sort(boundary.begin(), boundary.end(), [](const Face& x, const Face& y) {
            return x.patch != y.patch ? x.patch < y.patch : x.own < y.own;
        });
        // Points in order of first use.
        std::vector<int> newPoint(vpts.size(), -1);
        mesh = PolyMesh{};
        mesh.faceOffsets.push_back(0);
        auto addFace = [&](const Face& f) {
            for (int v : f.v) {
                int& np = newPoint[static_cast<std::size_t>(v)];
                if (np < 0) {
                    np = static_cast<int>(mesh.points.size());
                    mesh.points.push_back(vpts[static_cast<std::size_t>(v)]);
                }
                mesh.faceVertices.push_back(np);
            }
            mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
            mesh.owner.push_back(f.own);
            if (f.nei >= 0) mesh.neighbour.push_back(f.nei);
        };
        for (const Face& f : internal) addFace(f);
        pSize.assign(patchNames.size(), 0);
        for (const Face& f : boundary) {
            addFace(f);
            ++pSize[static_cast<std::size_t>(f.patch)];
        }
        mesh.nCells = static_cast<label>(cellGen.size());

        // ---- Repair: remove the generators of faces and cells that fail
        // OpenFOAM's checks (skewness, non-orthogonality, concave cells,
        // small determinant), then rebuild.
        // Points as they will be written.
        for (Vec3& q : mesh.points) {
            char buf[96];
            std::snprintf(buf, sizeof buf, "%.*g %.*g %.*g", control.writePrecision, q.x, control.writePrecision, q.y,
                          control.writePrecision, q.z);
            std::sscanf(buf, "%lf %lf %lf", &q.x, &q.y, &q.z);
        }
        const MeshGeometry geo = computeGeometry(mesh);
        const label nInt = static_cast<label>(mesh.neighbour.size());
        std::vector<std::vector<label> > cellFaces(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < mesh.nFaces(); ++f) {
            cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
            if (f < nInt) cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        }
        std::set<int> badCells;
        std::size_t nBadFaces = 0;
        for (label f = 0; f < nInt; ++f) {
            const Vec3& cf = geo.faceCentres[static_cast<std::size_t>(f)];
            const Vec3 sf = geo.faceAreas[static_cast<std::size_t>(f)];
            const Vec3 n = (1.0 / std::max(mag(sf), 1e-300)) * sf;
            const int o = mesh.owner[static_cast<std::size_t>(f)], nb = mesh.neighbour[static_cast<std::size_t>(f)];
            const Vec3& co = geo.cellCentres[static_cast<std::size_t>(o)];
            const Vec3 d = geo.cellCentres[static_cast<std::size_t>(nb)] - co;
            const double cosNo = dot(d, n) / std::max(mag(d), 1e-300);
            double sk = 0;
            if (std::abs(dot(d, n)) > 0) {
                const Vec3 xi = co + (dot(cf - co, n) / dot(d, n)) * d;
                const Vec3 sv = cf - xi;
                const double m = mag(sv);
                if (m > 0) {
                    const Vec3 ev = (1.0 / m) * sv;
                    double ext = 0;
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        ext = std::max(ext,
                                       std::abs(dot(mesh.points[static_cast<std::size_t>(mesh.face(f)[k])] - cf, ev)));
                    sk = m / std::max(ext, 0.2 * mag(d));
                }
            }
            if (sk > 3.5 || cosNo < std::cos(65.0 * M_PI / 180.0)) {
                ++nBadFaces;
                badCells.insert(o);
                badCells.insert(nb);
            }
        }
        for (label f = nInt; f < mesh.nFaces(); ++f) {
            const Vec3& cf = geo.faceCentres[static_cast<std::size_t>(f)];
            const Vec3 sf = geo.faceAreas[static_cast<std::size_t>(f)];
            const Vec3 n = (1.0 / std::max(mag(sf), 1e-300)) * sf;
            const int o = mesh.owner[static_cast<std::size_t>(f)];
            const Vec3& co = geo.cellCentres[static_cast<std::size_t>(o)];
            const double dn = dot(cf - co, n);
            const Vec3 sv = cf - (co + dn * n);
            const double m = mag(sv);
            if (m <= 0) continue;
            const Vec3 ev = (1.0 / m) * sv;
            double ext = 0;
            for (label k = 0; k < mesh.faceSize(f); ++k)
                ext = std::max(ext, std::abs(dot(mesh.points[static_cast<std::size_t>(mesh.face(f)[k])] - cf, ev)));
            if (m / std::max(ext, 0.4 * std::abs(dn)) > 3.5 || dn <= 0) {
                ++nBadFaces;
                badCells.insert(o);
            }
        }
        // Non-manifold boundary: an edge on more than two boundary faces.
        {
            std::map<std::pair<label, label>, std::vector<label> > be;
            for (label f = nInt; f < mesh.nFaces(); ++f) {
                const label nv = mesh.faceSize(f);
                for (label k = 0; k < nv; ++k) {
                    label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % nv];
                    if (a > b) std::swap(a, b);
                    be[{a, b}].push_back(f);
                }
            }
            for (const auto& kv : be)
                if (kv.second.size() > 2) {
                    ++nBadFaces;
                    for (label f : kv.second) badCells.insert(mesh.owner[static_cast<std::size_t>(f)]);
                }
        }
        std::size_t nConcave = 0, nDet = 0;
        for (label c = 0; c < mesh.nCells; ++c) {
            const auto& cfs = cellFaces[static_cast<std::size_t>(c)];
            bool concave = false;
            for (label fi : cfs) {
                Vec3 fn = geo.faceAreas[static_cast<std::size_t>(fi)];
                fn = (1.0 / std::max(mag(fn), 1e-300)) * fn;
                if (mesh.owner[static_cast<std::size_t>(fi)] != c) fn = -1.0 * fn;
                for (label fj : cfs) {
                    if (fj == fi) continue;
                    Vec3 pt =
                        geo.faceCentres[static_cast<std::size_t>(fj)] - geo.faceCentres[static_cast<std::size_t>(fi)];
                    pt = (1.0 / (mag(pt) + 1e-300)) * pt;
                    if (dot(pt, fn) > -1e-5) concave = true;
                }
            }
            double avg = 0;
            int nIn = 0;
            for (label fi : cfs)
                if (fi < nInt) {
                    avg += mag(geo.faceAreas[static_cast<std::size_t>(fi)]);
                    ++nIn;
                }
            double det = 0;
            if (nIn > 0) {
                avg /= nIn;
                double T[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
                for (label fi : cfs) {
                    if (fi >= nInt) continue;
                    const Vec3 a = (1.0 / avg) * geo.faceAreas[static_cast<std::size_t>(fi)];
                    const double v[3] = {a.x, a.y, a.z};
                    for (int i = 0; i < 3; ++i)
                        for (int j = 0; j < 3; ++j) T[i][j] += v[i] * v[j];
                }
                det = std::abs(T[0][0] * (T[1][1] * T[2][2] - T[1][2] * T[2][1]) -
                               T[0][1] * (T[1][0] * T[2][2] - T[1][2] * T[2][0]) +
                               T[0][2] * (T[1][0] * T[2][1] - T[1][1] * T[2][0])) /
                      8.0;  // checkMesh normalises by a cube's 8
            }
            for (label fi : cfs) {
                const Vec3& cc0 = geo.cellCentres[static_cast<std::size_t>(c)];
                const Vec3& fc = geo.faceCentres[static_cast<std::size_t>(fi)];
                const double sgn = mesh.owner[static_cast<std::size_t>(fi)] == c ? 1.0 : -1.0;
                const label nv = mesh.faceSize(fi);
                const double fa = mag(geo.faceAreas[static_cast<std::size_t>(fi)]);
                const double dd =
                    std::abs(dot(fc - cc0, geo.faceAreas[static_cast<std::size_t>(fi)])) / std::max(fa, 1e-300);
                for (label k = 0; k < nv; ++k) {
                    const Vec3& a = mesh.points[static_cast<std::size_t>(mesh.face(fi)[k])];
                    const Vec3& b = mesh.points[static_cast<std::size_t>(mesh.face(fi)[(k + 1) % nv])];
                    const double v = sgn * dot(cross(a - fc, b - fc), fc - cc0);
                    // relative to the triangle area times the cell-to-face distance
                    const double ta = mag(cross(a - fc, b - fc));
                    if (v < 1e-3 * ta * dd && ta > 1e-12 * fa) concave = true;
                }
            }
            if (concave) ++nConcave;
            if (det < 2e-3) ++nDet;
            if (concave || det < 2e-3) badCells.insert(static_cast<int>(c));
        }
        std::cout << "Mesh check pass " << repair << ": " << mesh.nCells << " cells, " << nBadFaces << " bad faces, "
                  << nConcave << " concave cells, " << nDet << " cells with small determinant (" << elapsed()
                  << " s)\n";
        if (badCells.empty() || repair >= kMaxRepair) break;
        // Remove: a volume generator, else the generator pair of the cell.
        std::vector<char> dropSurf(surf.size(), 0), dropVol(vol.size(), 0);
        std::set<std::array<int, 3> > dropTriples;
        for (int c : badCells) {
            const std::size_t gi = static_cast<std::size_t>(cellGen[static_cast<std::size_t>(c)] - 4);
            if (gi >= nSurf)
                dropVol[gi - nSurf] = 1;
            else
                dropTriples.insert(surf[gi].balls);
        }
        std::vector<Seed> ns;
        for (std::size_t i = 0; i < surf.size(); ++i)
            if (!dropTriples.count(surf[i].balls)) ns.push_back(surf[i]);
        std::vector<Vec3> nv;
        for (std::size_t i = 0; i < vol.size(); ++i)
            if (!dropVol[i]) nv.push_back(vol[i]);
        surf.swap(ns);
        vol.swap(nv);
        nSurf = surf.size();
    }
    io::MeshExtras ox;
    label start = static_cast<label>(internal.size());
    for (std::size_t p = 0; p < patchNames.size(); ++p) {
        if (pSize[p] == 0) continue;
        Patch pt;
        pt.name = patchNames[p];
        pt.type = patchInfos[p].type;
        pt.start = start;
        pt.size = pSize[p];
        start += pSize[p];
        mesh.patches.push_back(pt);
        ox.patches.push_back(patchInfos[p]);
    }
    // Zones (conformalVoronoiMesh::addZones): a cell belongs to the first
    // zone surface that has its generator on the zone's side; a faceZone
    // face is an internal face between cells of different surfaces, given
    // to the larger surface index, flipped when its owner is not in it.
    {
        auto findZone = [](std::vector<io::Zone>& zs, const std::string& name, const char* type) {
            for (std::size_t z = 0; z < zs.size(); ++z)
                if (zs[z].name == name) return z;
            io::Zone nz;
            nz.name = name;
            nz.type = type;
            zs.push_back(nz);
            return zs.size() - 1;
        };
        std::vector<int> cellSurf(cellGen.size(), -1);
        std::vector<std::size_t> surfFaceZone(conforms.size()), surfCellZone(conforms.size(), SIZE_MAX);
        bool anyZone = false;
        for (std::size_t k = 0; k < conforms.size(); ++k) {
            const Conform& c = conforms[k];
            if (!c.zone) continue;
            anyZone = true;
            surfFaceZone[k] = findZone(ox.faceZones, c.faceZone, "faceZone");
        }
        for (std::size_t k = 0; k < conforms.size(); ++k)
            if (conforms[k].zone && !conforms[k].cellZone.empty())
                surfCellZone[k] = findZone(ox.cellZones, conforms[k].cellZone, "cellZone");
        if (anyZone) {
            for (std::size_t c = 0; c < cellGen.size(); ++c) {
                const Vec3 g = toV(all[static_cast<std::size_t>(cellGen[c] - 4)]);
                for (std::size_t k = 0; k < conforms.size() && cellSurf[c] < 0; ++k) {
                    const Conform& cf = conforms[k];
                    if (cf.zone && cf.s->insideVolume(g) == (cf.zoneSide == 1)) cellSurf[c] = static_cast<int>(k);
                }
                if (cellSurf[c] >= 0 && surfCellZone[static_cast<std::size_t>(cellSurf[c])] != SIZE_MAX)
                    ox.cellZones[surfCellZone[static_cast<std::size_t>(cellSurf[c])]].labels.push_back(
                        static_cast<label>(c));
            }
            for (std::size_t f = 0; f < internal.size(); ++f) {
                const int so = cellSurf[static_cast<std::size_t>(mesh.owner[f])];
                const int sn = cellSurf[static_cast<std::size_t>(mesh.neighbour[f])];
                if ((so < 0 && sn < 0) || so == sn) continue;
                io::Zone& z = ox.faceZones[surfFaceZone[static_cast<std::size_t>(std::max(so, sn))]];
                z.labels.push_back(static_cast<label>(f));
                z.flipMap.push_back(so != std::max(so, sn));
            }
            for (const io::Zone& z : ox.faceZones)
                std::cout << "Zone " << z.name << ": " << z.labels.size() << " faces\n";
            for (const io::Zone& z : ox.cellZones)
                std::cout << "Zone " << z.name << ": " << z.labels.size() << " cells\n";
        }
    }
    io::WriteOptions wo = control.writeOptions();
    const std::string outTime = io::timeName(control.endTime, control);
    const fs::path outDir = root / outTime / "polyMesh";
    const std::string location = outTime + "/polyMesh";
    fs::create_directories(outDir / "sets");
    io::writePolyMesh(mesh, outDir.string(), wo, &ox, location);
    {
        io::WriteOptions ascii = wo;
        ascii.binary = false;
        io::writeFileContents((outDir / "sets" / "indirectPatchFaces").string(),
                              io::fileHeader("faceSet", location + "/sets", "indirectPatchFaces", ascii) +
                                  "\n0\n(\n)\n\n" + io::fileFooter(),
                              false);
    }
    std::cout << "Mesh written to " << location << ": " << cellGen.size() << " cells, " << internal.size()
              << " internal faces, " << boundary.size() << " boundary faces (" << nOffSurface
              << " not from generator pairs, " << nPinched << " pinched), " << mesh.patches.size() << " patches ("
              << std::setprecision(3) << elapsed() << " s)\n\nEnd\n\n";
    return 0;
}

}  // namespace

int runFoamyHexMesh(const std::vector<std::string>& argv) {
    Options opt;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                opt.caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamyHexMesh [-case <dir>]\n"
                             "Three-dimensional conformal Voronoi mesher (system/foamyHexMeshDict): Vela's own "
                             "algorithm (protecting balls on the surfaces, centroidal Voronoi volume), writing the "
                             "polyMesh to the end time.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        return run(opt);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamyHexMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}
#endif

}  // namespace vela::utilities
