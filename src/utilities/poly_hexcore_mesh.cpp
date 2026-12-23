// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela polyHexcoreMesh`: VelaCFD's own octree mesher (docs/meshing.md),
// driven by system/polyHexcoreMeshDict.
//  1. Octree hex core: the box of `domain` is cut into cubes of `cellSize`,
//     refined where the surfaces cross the cubes (levels per surface and
//     region, the higher level where the surface normals inside a cube
//     differ by more than resolveFeatureAngle) and inside refinement boxes,
//     with at most one level between face neighbours and
//     nCellsBetweenLevels cubes per level.
//  2. Cut cells (cutCells, default on): the cubes the surfaces cross are
//     cut along the surface (see cutCellMesh); points next to the surface
//     snap onto it. With cutCells off those cubes are removed instead,
//     leaving a staircase.
//  3. Agglomeration: small or inverted cut pieces merge into the neighbour
//     they share the largest face with.
// Cells not connected to locationInMesh are dropped. Wall faces take the
// patch of the nearest surface region (<surface>_<region>, or the surface
// name for a single region); the box faces are patches xMin ... zMax.
#include "vela/utilities/poly_hexcore_mesh.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "poly_hexcore_core.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/hexcore_octree.hpp"
#include "vela/mesh/layer_addition.hpp"
#include "vela/mesh/surface_offset.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "polyHexcoreMesh";
using D3 = std::array<double, 3>;

D3 sub(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
D3 add(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
D3 mul(double s, const D3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
D3 cross(const D3& a, const D3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
// A point entry read in double precision whatever the build's scalar.
D3 getPoint(const io::Dictionary& d, const std::string& key) {
    const std::vector<double> v = d.get<std::vector<double>>(key);
    if (v.size() != 3) throw std::runtime_error(key + ": expected (x y z)");
    return {v[0], v[1], v[2]};
}

// The sub-dictionary of `d` whose keyword is `key` or a pattern matching
// it (snappyHexMesh's refinement surfaces and regions take regexes).
const io::Dictionary* findMatching(const io::Dictionary* d, const std::string& key) {
    if (!d) return nullptr;
    if (const io::Dictionary* x = d->findDict(key)) return x;
    for (const io::Entry* e : d->entries())
        if (e->isDict() && e->isPattern() && e->matches(key)) return &e->dict();
    return nullptr;
}

// Analytic geometry as a triangulation whose edges are at most `edge`
// long (curved shapes) or exact (boxes): sphere/searchableSphere, box/
// searchableBox, cylinder/searchableCylinder, and
// searchableSurfaceCollection of those (each instance scaled, then placed
// by its coordinate system; one region per instance). Triangles face out.
bool isAnalytic(const std::string& t) {
    return t == "sphere" || t == "searchableSphere" || t == "box" || t == "searchableBox" || t == "cylinder" ||
           t == "searchableCylinder" || t == "searchableSurfaceCollection";
}
TriSurfaceData analyticSurface(const io::Dictionary& geom, const io::Dictionary& g, const std::string& key,
                               double edge) {
    TriSurfaceData s;
    const std::string t = g.get<std::string>("type");
    auto addPoint = [&](const D3& p) {
        s.points.push_back({p[0], p[1], p[2]});
        return static_cast<int>(s.points.size()) - 1;
    };
    if (t == "sphere" || t == "searchableSphere") {
        const D3 o = g.found("origin") ? getPoint(g, "origin") : getPoint(g, "centre");
        const double r = g.get<double>("radius");
        if (g.found("radii")) io::refuse(kTool, "geometry " + key + ": spheroids (radii)");
        // Icosahedron, each triangle split in four until short enough.
        const double a = (1 + std::sqrt(5.0)) / 2;
        std::vector<D3> v = {{-1, a, 0},  {1, a, 0},  {-1, -a, 0}, {1, -a, 0}, {0, -1, a},  {0, 1, a},
                             {0, -1, -a}, {0, 1, -a}, {a, 0, -1},  {a, 0, 1},  {-a, 0, -1}, {-a, 0, 1}};
        std::vector<std::array<int, 3>> f = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
                                             {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                                             {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
                                             {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};
        for (D3& x : v) x = mul(1.0 / std::sqrt(dot(x, x)), x);
        double len = 1.05 * r;
        for (int it = 0; it < 10 && len > edge; ++it, len *= 0.5) {
            std::map<std::pair<int, int>, int> mid;
            auto midpoint = [&](int i, int j) {
                const auto k = std::minmax(i, j);
                const auto found = mid.find(k);
                if (found != mid.end()) return found->second;
                D3 m = mul(0.5, add(v[static_cast<std::size_t>(i)], v[static_cast<std::size_t>(j)]));
                v.push_back(mul(1.0 / std::sqrt(dot(m, m)), m));
                return mid[k] = static_cast<int>(v.size()) - 1;
            };
            std::vector<std::array<int, 3>> f2;
            for (const auto& tr : f) {
                const int ab = midpoint(tr[0], tr[1]), bc = midpoint(tr[1], tr[2]), ca = midpoint(tr[2], tr[0]);
                f2.push_back({tr[0], ab, ca});
                f2.push_back({tr[1], bc, ab});
                f2.push_back({tr[2], ca, bc});
                f2.push_back({ab, bc, ca});
            }
            f.swap(f2);
        }
        for (const D3& x : v) addPoint(add(o, mul(r, x)));
        s.faces = f;
    } else if (t == "box" || t == "searchableBox") {
        const D3 lo = getPoint(g, "min"), hi = getPoint(g, "max");
        for (int k = 0; k < 8; ++k) addPoint({k & 1 ? hi[0] : lo[0], k & 2 ? hi[1] : lo[1], k & 4 ? hi[2] : lo[2]});
        // Quads (outward) split in two.
        const int q[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
        for (const auto& x : q) {
            s.faces.push_back({x[0], x[1], x[2]});
            s.faces.push_back({x[0], x[2], x[3]});
        }
    } else if (t == "cylinder" || t == "searchableCylinder") {
        const D3 p1 = getPoint(g, "point1"), p2 = getPoint(g, "point2");
        const double r = g.get<double>("radius");
        const D3 ax = sub(p2, p1);
        const double L = std::sqrt(dot(ax, ax));
        const D3 e3 = mul(1.0 / L, ax);
        D3 e1 = std::abs(e3[0]) < 0.9 ? cross(e3, D3{1, 0, 0}) : cross(e3, D3{0, 1, 0});
        e1 = mul(1.0 / std::sqrt(dot(e1, e1)), e1);
        const D3 e2 = cross(e3, e1);
        const int nTheta = std::max(12, static_cast<int>(std::ceil(2 * M_PI * r / edge)));
        const int nL = std::max(1, static_cast<int>(std::ceil(L / edge)));
        const int nR = std::max(1, static_cast<int>(std::ceil(r / edge)));
        auto ring = [&](const D3& c, double rr) {
            const int first = static_cast<int>(s.points.size());
            for (int i = 0; i < nTheta; ++i) {
                const double th = 2 * M_PI * i / nTheta;
                addPoint(add(c, add(mul(rr * std::cos(th), e1), mul(rr * std::sin(th), e2))));
            }
            return first;
        };
        std::vector<int> side;
        for (int j = 0; j <= nL; ++j) side.push_back(ring(add(p1, mul(L * j / nL, e3)), r));
        for (int j = 0; j < nL; ++j)
            for (int i = 0; i < nTheta; ++i) {
                const int a0 = side[j] + i, a1 = side[j] + (i + 1) % nTheta, b0 = side[j + 1] + i,
                          b1 = side[j + 1] + (i + 1) % nTheta;
                s.faces.push_back({a0, a1, b1});
                s.faces.push_back({a0, b1, b0});
            }
        // End caps: rings inwards to a centre point.
        for (int end = 0; end < 2; ++end) {
            const D3 c = end ? p2 : p1;
            int outer = end ? side[nL] : side[0];
            for (int k = nR - 1; k >= 0; --k) {
                if (k == 0) {
                    const int ci = addPoint(c);
                    for (int i = 0; i < nTheta; ++i) {
                        const int a = outer + i, b = outer + (i + 1) % nTheta;
                        s.faces.push_back(end ? std::array<int, 3>{a, b, ci} : std::array<int, 3>{b, a, ci});
                    }
                    break;
                }
                const int inner = ring(c, r * k / nR);
                for (int i = 0; i < nTheta; ++i) {
                    const int a0 = outer + i, a1 = outer + (i + 1) % nTheta, b0 = inner + i,
                              b1 = inner + (i + 1) % nTheta;
                    if (end) {
                        s.faces.push_back({a0, a1, b1});
                        s.faces.push_back({a0, b1, b0});
                    } else {
                        s.faces.push_back({a1, a0, b0});
                        s.faces.push_back({a1, b0, b1});
                    }
                }
                outer = inner;
            }
        }
    } else if (t == "searchableSurfaceCollection") {
        const bool merge = g.getOrDefault<bool>("mergeSubRegions", false);
        for (const io::Entry* e : g.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& inst = e->dict();
            const std::string member = inst.get<std::string>("surface");
            const io::Dictionary* md = geom.findDict(member);
            if (!md) throw std::runtime_error("geometry " + key + ": no geometry " + member);
            const std::string mt = md->get<std::string>("type");
            if (!isAnalytic(mt) || mt == "searchableSurfaceCollection")
                io::refuse(kTool, "geometry " + key + ": collection member of type " + mt);
            const D3 sc = inst.found("scale") ? getPoint(inst, "scale") : D3{1, 1, 1};
            // Coordinate system: origin, and e1/e3 (or e1/e2, e2/e3) given
            // directly or in a rotation { type axesRotation; } dictionary.
            D3 org{0, 0, 0}, ax[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
            if (const io::Dictionary* tr = inst.findDict("transform")) {
                if (tr->found("origin")) org = getPoint(*tr, "origin");
                const io::Dictionary* rot =
                    tr->findDict("rotation") ? tr->findDict("rotation") : tr->findDict("coordinateRotation");
                const io::Dictionary& rd = rot ? *rot : *tr;
                if (rot) {
                    const std::string rt = rd.getOrDefault<std::string>("type", "axesRotation");
                    if (rt != "axesRotation" && rt != "axes")
                        io::refuse(kTool, "geometry " + key + ": rotation type " + rt);
                }
                auto unit = [](D3 x) { return mul(1.0 / std::sqrt(dot(x, x)), x); };
                const bool h1 = rd.found("e1"), h2 = rd.found("e2"), h3 = rd.found("e3");
                if (h1 && h3) {
                    ax[0] = unit(getPoint(rd, "e1"));
                    ax[2] = unit(getPoint(rd, "e3"));
                    ax[1] = unit(cross(ax[2], ax[0]));
                    ax[2] = cross(ax[0], ax[1]);
                } else if (h1 && h2) {
                    ax[0] = unit(getPoint(rd, "e1"));
                    ax[1] = unit(getPoint(rd, "e2"));
                    ax[2] = unit(cross(ax[0], ax[1]));
                    ax[1] = cross(ax[2], ax[0]);
                } else if (h2 && h3) {
                    ax[1] = unit(getPoint(rd, "e2"));
                    ax[2] = unit(getPoint(rd, "e3"));
                    ax[0] = unit(cross(ax[1], ax[2]));
                    ax[2] = cross(ax[0], ax[1]);
                } else if (h1 || h2 || h3) {
                    throw std::runtime_error("geometry " + key + ": transform needs two of e1 e2 e3");
                }
            }
            const double scMin = std::min({std::abs(sc[0]), std::abs(sc[1]), std::abs(sc[2])});
            const TriSurfaceData m = analyticSurface(geom, *md, member, edge / std::max(scMin, 1e-300));
            const int first = static_cast<int>(s.points.size());
            for (const auto& p : m.points) {
                const D3 l{sc[0] * p[0], sc[1] * p[1], sc[2] * p[2]};
                addPoint(add(org, add(mul(l[0], ax[0]), add(mul(l[1], ax[1]), mul(l[2], ax[2])))));
            }
            const bool flip = sc[0] * sc[1] * sc[2] < 0;
            const int nReg0 = static_cast<int>(s.regionNames.size());
            const std::size_t mRegions = std::max<std::size_t>(1, m.regionNames.size());
            if (merge || mRegions == 1) {
                s.regionNames.push_back(e->keyword());
            } else {
                for (std::size_t r = 0; r < mRegions; ++r)
                    s.regionNames.push_back(e->keyword() + "_" + m.regionNames[r]);
            }
            for (std::size_t f = 0; f < m.faces.size(); ++f) {
                auto tri = m.faces[f];
                for (int& q : tri) q += first;
                if (flip) std::swap(tri[1], tri[2]);
                s.faces.push_back(tri);
                const int mr = f < m.region.size() ? m.region[f] : 0;
                s.region.push_back(nReg0 + (merge || mRegions == 1 ? 0 : mr));
            }
        }
        return s;
    } else {
        io::refuse(kTool, "geometry type " + t);
    }
    s.region.assign(s.faces.size(), 0);
    s.regionNames = {""};
    return s;
}

// Triangle / axis-aligned box overlap by separating axes (the box's 3
// axes, the triangle normal and the 9 edge cross products). Touching
// counts as overlapping.
bool triBoxOverlap(const D3& lo, const D3& hi, const D3& a0, const D3& b0, const D3& c0) {
    const D3 c = mul(0.5, add(lo, hi));
    const D3 h = mul(0.5, sub(hi, lo));
    const D3 v[3] = {sub(a0, c), sub(b0, c), sub(c0, c)};
    for (int k = 0; k < 3; ++k) {
        const double mn = std::min({v[0][k], v[1][k], v[2][k]}), mx = std::max({v[0][k], v[1][k], v[2][k]});
        if (mn > h[k] || mx < -h[k]) return false;
    }
    const D3 e[3] = {sub(v[1], v[0]), sub(v[2], v[1]), sub(v[0], v[2])};
    auto separated = [&](const D3& ax) {
        const double p0 = dot(v[0], ax), p1 = dot(v[1], ax), p2 = dot(v[2], ax);
        const double r = h[0] * std::abs(ax[0]) + h[1] * std::abs(ax[1]) + h[2] * std::abs(ax[2]);
        return std::min({p0, p1, p2}) > r || std::max({p0, p1, p2}) < -r;
    };
    for (const D3& ed : e)
        for (int k = 0; k < 3; ++k) {
            D3 u{0, 0, 0};
            u[k] = 1;
            const D3 ax = cross(u, ed);
            if (dot(ax, ax) > 0 && separated(ax)) return false;
        }
    return !separated(cross(e[0], e[1]));
}

// Closest point of triangle abc to p (Ericson, Real-Time Collision
// Detection, 5.1.5).
D3 closestOnTriangle(const D3& p, const D3& a, const D3& b, const D3& c) {
    const D3 ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const D3 bp = sub(p, b);
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return add(a, mul(d1 / (d1 - d3), ab));
    const D3 cp = sub(p, c);
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return add(a, mul(d2 / (d2 - d6), ac));
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return add(b, mul((d4 - d3) / ((d4 - d3) + (d5 - d6)), sub(c, b)));
    const double den = 1.0 / (va + vb + vc);
    return add(a, add(mul(vb * den, ab), mul(vc * den, ac)));
}

struct Triangle {
    D3 p[3];
    D3 lo, hi;
    D3 normal;  // unit
    int patch;  // output patch
    int minLevel, maxLevel;
    // Thin sheets: the index of this triangle's coincident, reversed
    // duplicate (a zero-thickness part given as a surface and its shadow),
    // or -1. Sheets have fluid on both sides: they take no part in the
    // inside/outside parity and are cut as walls on both sides.
    int twin = -1;
};

// Triangles binned on a uniform grid for box queries.
class TriangleGrid {
public:
    TriangleGrid(const std::vector<Triangle>& tris, const D3& lo, const D3& hi, double cell) : tris_(tris), lo_(lo) {
        for (int k = 0; k < 3; ++k) n_[k] = std::max(1, static_cast<int>(std::ceil((hi[k] - lo[k]) / cell)));
        h_ = cell;
        bins_.resize(static_cast<std::size_t>(n_[0]) * static_cast<std::size_t>(n_[1]) *
                     static_cast<std::size_t>(n_[2]));
        for (std::size_t t = 0; t < tris.size(); ++t) {
            std::array<int, 3> a{}, b{};
            range(tris[t].lo, tris[t].hi, a, b);
            for (int k = a[2]; k <= b[2]; ++k)
                for (int j = a[1]; j <= b[1]; ++j)
                    for (int i = a[0]; i <= b[0]; ++i) bins_[bin(i, j, k)].push_back(static_cast<int>(t));
        }
        mark_.assign(tris.size(), 0);
    }
    // Triangles overlapping the box.
    void query(const D3& lo, const D3& hi, std::vector<int>& out) {
        out.clear();
        ++stamp_;
        std::array<int, 3> a{}, b{};
        range(lo, hi, a, b);
        for (int k = a[2]; k <= b[2]; ++k)
            for (int j = a[1]; j <= b[1]; ++j)
                for (int i = a[0]; i <= b[0]; ++i)
                    for (int t : bins_[bin(i, j, k)]) {
                        if (mark_[static_cast<std::size_t>(t)] == stamp_) continue;
                        mark_[static_cast<std::size_t>(t)] = stamp_;
                        const Triangle& tr = tris_[static_cast<std::size_t>(t)];
                        bool apart = false;
                        for (int q = 0; q < 3; ++q) apart = apart || tr.lo[q] > hi[q] || tr.hi[q] < lo[q];
                        if (!apart && triBoxOverlap(lo, hi, tr.p[0], tr.p[1], tr.p[2])) out.push_back(t);
                    }
        std::sort(out.begin(), out.end());
    }

private:
    std::size_t bin(int i, int j, int k) const {
        return static_cast<std::size_t>(i) +
               static_cast<std::size_t>(n_[0]) *
                   (static_cast<std::size_t>(j) + static_cast<std::size_t>(n_[1]) * static_cast<std::size_t>(k));
    }
    void range(const D3& lo, const D3& hi, std::array<int, 3>& a, std::array<int, 3>& b) const {
        for (int q = 0; q < 3; ++q) {
            a[q] = std::clamp(static_cast<int>(std::floor((lo[q] - lo_[q]) / h_)), 0, n_[q] - 1);
            b[q] = std::clamp(static_cast<int>(std::floor((hi[q] - lo_[q]) / h_)), 0, n_[q] - 1);
        }
    }
    const std::vector<Triangle>& tris_;
    D3 lo_;
    double h_ = 1;
    std::array<int, 3> n_{};
    std::vector<std::vector<int>> bins_;
    std::vector<unsigned> mark_;
    unsigned stamp_ = 0;
};

struct RefinementBox {
    D3 lo, hi;
    int level;
    // Gap refinement (gapLevel (n min max), gapMode): cubes of level min
    // and up are split, to level max at most, until n of them span the
    // gap between two facing surfaces measured along the axes.
    int gapCells = 0, gapMin = 0, gapMax = 0;
    int gapMode = 0;  // 0 mixed, 1 inside, 2 outside
};

std::array<int, 2> readLevel(const io::Dictionary& d, const std::string& where) {
    const std::vector<double> l = d.get<std::vector<double>>("level");
    if (l.size() != 2) throw std::runtime_error(where + ": level must be (min max)");
    return {static_cast<int>(l[0]), static_cast<int>(l[1])};
}

// ---- Cut cells (stage 2) ---------------------------------------------------
//
// Every lattice point of the cubes the surface crosses is classified fluid
// or solid: points of uncut cubes take their cube's state (kept: fluid), and
// the class spreads along the cube edges, flipping wherever an edge crosses
// the surface an odd number of times. A face piece of a cut cube keeps its
// fluid runs: each maximal run of fluid points, with the crossing points on
// the edges where it enters and leaves, closed by a straight chord. The
// chords of a cube chain into the wall faces, and the runs and walls that
// share edges form one cell (a cube can hold several). The same lattice
// points and crossings give the same runs on both sides of a shared piece,
// so the mesh stays conformal.

struct LatticeKeyHash {
    std::size_t operator()(const mesher::Lattice& p) const {
        return static_cast<std::size_t>((static_cast<std::uint64_t>(p[0]) * 0x9E3779B97F4A7C15ULL) ^
                                        (static_cast<std::uint64_t>(p[1]) * 0xC2B2AE3D27D4EB4FULL) ^
                                        (static_cast<std::uint64_t>(p[2]) * 0x165667B19E3779F9ULL));
    }
};
using EdgeKey = std::pair<mesher::Lattice, mesher::Lattice>;  // sorted
struct EdgeKeyHash {
    std::size_t operator()(const EdgeKey& e) const {
        LatticeKeyHash h;
        return h(e.first) * 31 + h(e.second);
    }
};

struct CutStats {
    std::set<mesher::Lattice> unsnap;  // on points of cubes that could not be cut
    std::size_t pockets = 0, splitWalls = 0, cutCubes = 0, cutCells = 0, wallFaces = 0, dropped = 0, broken = 0,
                unmatched = 0, merged = 0, agglomerated = 0, joined = 0, sheetWalls = 0, sheetSnapped = 0,
                invertedWalls = 0, skewJoined = 0, skewMerged = 0;
};

// Crossings of the segment a-b with the surface: parameters t in (0, 1)
// from a, sorted, near-duplicates (shared triangle edges) merged. Thin
// sheets (Triangle::twin) go to `sheet` instead, once per pair, with the
// triangle of the pair that has the lower index.
void segmentCrossings(TriangleGrid& grid, const std::vector<Triangle>& tris, const D3& a, const D3& b,
                      std::vector<double>& ts, std::vector<int>& hits, std::vector<std::pair<double, int>>& sheet) {
    ts.clear();
    sheet.clear();
    D3 lo, hi;
    for (int k = 0; k < 3; ++k) {
        lo[k] = std::min(a[k], b[k]);
        hi[k] = std::max(a[k], b[k]);
    }
    grid.query(lo, hi, hits);
    const D3 d = sub(b, a);
    for (int t : hits) {
        const Triangle& tr = tris[static_cast<std::size_t>(t)];
        const D3 e1 = sub(tr.p[1], tr.p[0]), e2 = sub(tr.p[2], tr.p[0]);
        const D3 pv = cross(d, e2);
        const double det = dot(e1, pv);
        if (std::abs(det) < 1e-300) continue;
        const double inv = 1.0 / det;
        const D3 tv = sub(a, tr.p[0]);
        const double u = dot(tv, pv) * inv;
        if (u < -1e-12 || u > 1 + 1e-12) continue;
        const D3 qv = cross(tv, e1);
        const double v = dot(d, qv) * inv;
        if (v < -1e-12 || u + v > 1 + 1e-12) continue;
        const double s = dot(e2, qv) * inv;
        if (s <= 1e-12 || s >= 1 - 1e-12) continue;
        if (tr.twin < 0)
            ts.push_back(s);
        else if (t < tr.twin)
            sheet.emplace_back(s, t);
    }
    std::sort(ts.begin(), ts.end());
    ts.erase(std::unique(ts.begin(), ts.end(), [](double x, double y) { return std::abs(x - y) < 1e-10; }), ts.end());
    std::sort(sheet.begin(), sheet.end());
    sheet.erase(std::unique(sheet.begin(), sheet.end(),
                            [](const auto& x, const auto& y) { return std::abs(x.first - y.first) < 1e-10; }),
                sheet.end());
}

// The outline of faces (same orientation) as one polygon: edges shared by
// two of them (opposite directions) dropped, the rest chained. False if the
// outline is not a single simple loop.
template <class Face>
bool joinFaces(const std::vector<Face>& faces, const std::vector<std::size_t>& idx, std::vector<label>& out) {
    std::map<std::pair<label, label>, int> edges;
    for (std::size_t i : idx) {
        const auto& v = faces[i].v;
        for (std::size_t k = 0; k < v.size(); ++k) ++edges[{v[k], v[(k + 1) % v.size()]}];
    }
    std::map<label, label> next;
    for (const auto& [e, n] : edges) {
        if (n != 1) return false;
        if (edges.count({e.second, e.first})) continue;
        if (!next.emplace(e.first, e.second).second) return false;
    }
    if (next.size() < 3) return false;
    out.clear();
    label p = next.begin()->first;
    do {
        out.push_back(p);
        const auto it = next.find(p);
        if (it == next.end() || out.size() > next.size()) return false;
        p = it->second;
    } while (p != out.front());
    return out.size() == next.size();
}

PolyMesh cutCellMesh(const mesher::Octree& tree, const std::vector<char>& cut, long seed, TriangleGrid& grid,
                     const std::vector<Triangle>& tris, const std::vector<std::string>& patchNames,
                     const std::vector<std::string>& patchTypes, double clampFraction, double snapFraction,
                     double minVolumeFraction, int wallFanPoints, const std::set<mesher::Lattice>& noSnap,
                     CutStats& stats, std::vector<double>& cellSize) {
    static const bool timing = std::getenv("VELA_PHC_TIMING") != nullptr;
    auto tPrev = std::chrono::steady_clock::now();
    auto stage = [&](const char* name) {
        if (!timing) return;
        const auto t = std::chrono::steady_clock::now();
        std::cerr << "  [cut cells] " << name << " " << std::chrono::duration<double>(t - tPrev).count() << " s\n";
        tPrev = t;
    };
    using mesher::Lattice;
    const std::size_t nLeaves = tree.size();
    std::vector<int> hits;
    std::vector<double> ts;

    stage("before Pieces of the cut cubes");
    // Pieces of the cut cubes.
    std::vector<std::vector<mesher::Octree::Piece>> pieces(nLeaves);
    for (std::size_t l = 0; l < nLeaves; ++l)
        if (cut[l]) tree.facePieces(l, pieces[l]);

    stage("before Lattice classes");
    // Lattice classes. The uncut cubes form regions (face-connected); the
    // seed's region is fluid. A class spreads along the cut cubes' edges,
    // flipping wherever an edge crosses the surface an odd number of times,
    // so a region the octree flood could not reach (an uncut pocket behind
    // an open or thin surface) is fluid when most of its points are fluid
    // by that parity.
    std::vector<long> region(nLeaves, -1);
    std::vector<std::vector<std::size_t>> regionLeaves;
    {
        std::vector<std::size_t> stack, nb;
        for (std::size_t l0 = 0; l0 < nLeaves; ++l0) {
            if (cut[l0] || region[l0] >= 0) continue;
            const long r = static_cast<long>(regionLeaves.size());
            regionLeaves.emplace_back();
            region[l0] = r;
            stack.assign(1, l0);
            while (!stack.empty()) {
                const std::size_t l = stack.back();
                stack.pop_back();
                regionLeaves.back().push_back(l);
                for (int d = 0; d < 6; ++d) {
                    tree.neighbours(l, d, nb);
                    for (std::size_t n : nb)
                        if (!cut[n] && region[n] < 0) {
                            region[n] = r;
                            stack.push_back(n);
                        }
                }
            }
        }
    }
    std::unordered_map<Lattice, signed char, LatticeKeyHash> cls;
    std::unordered_map<Lattice, std::vector<Lattice>, LatticeKeyHash> adj;
    std::unordered_map<Lattice, std::vector<long>, LatticeKeyHash> pointRegions;  // regions a point bounds
    std::vector<std::vector<Lattice>> regionPoints(regionLeaves.size());
    std::unordered_map<EdgeKey, std::vector<double>, EdgeKeyHash> edgeT;  // from the smaller end
    // Edges a thin sheet crosses once: the crossing (from the smaller end)
    // and the sheet triangle.
    std::unordered_map<EdgeKey, std::pair<double, int>, EdgeKeyHash> edgeSheet;
    std::vector<std::pair<double, int>> sheetTs;
    auto ekey = [](const Lattice& a, const Lattice& b) { return a < b ? EdgeKey{a, b} : EdgeKey{b, a}; };
    for (std::size_t l = 0; l < nLeaves; ++l)
        for (const auto& pc : pieces[l]) {
            const std::size_t m = pc.v.size();
            for (std::size_t i = 0; i < m; ++i) {
                const Lattice& a = pc.v[i];
                const Lattice& b = pc.v[(i + 1) % m];
                const EdgeKey k = ekey(a, b);
                if (!edgeT.count(k)) {
                    segmentCrossings(grid, tris, tree.point(k.first), tree.point(k.second), ts, hits, sheetTs);
                    edgeT.emplace(k, ts);
                    if (sheetTs.size() == 1) edgeSheet.emplace(k, sheetTs.front());
                    adj[a].push_back(b);
                    adj[b].push_back(a);
                }
            }
            if (pc.nbr >= 0 && !cut[static_cast<std::size_t>(pc.nbr)]) {
                const long r = region[static_cast<std::size_t>(pc.nbr)];
                for (const Lattice& p : pc.v) {
                    std::vector<long>& rs = pointRegions[p];
                    if (std::find(rs.begin(), rs.end(), r) == rs.end()) {
                        rs.push_back(r);
                        regionPoints[static_cast<std::size_t>(r)].push_back(p);
                    }
                }
            }
        }
    // Two passes: the first spreads the class from the seed's region alone
    // and gives every other region the class most of its points got; the
    // second seeds all regions with their class and spreads again.
    std::vector<signed char> regionClass(regionLeaves.size(), 0);
    regionClass[static_cast<std::size_t>(region[static_cast<std::size_t>(seed)])] = 1;
    std::vector<Lattice> queue;
    auto spread = [&]() {
        for (std::size_t qi = 0; qi < queue.size(); ++qi) {
            const Lattice p = queue[qi];
            const signed char c = cls[p];
            for (const Lattice& q : adj[p]) {
                if (cls.count(q)) continue;
                const bool odd = edgeT[ekey(p, q)].size() % 2 == 1;
                cls[q] = odd ? static_cast<signed char>(1 - c) : c;
                queue.push_back(q);
            }
        }
    };
    for (const Lattice& p : regionPoints[static_cast<std::size_t>(region[static_cast<std::size_t>(seed)])])
        if (cls.emplace(p, 1).second) queue.push_back(p);
    spread();
    for (std::size_t r = 0; r < regionLeaves.size(); ++r) {
        if (static_cast<long>(r) == region[static_cast<std::size_t>(seed)]) continue;
        std::size_t fluid = 0, solid = 0;
        for (const Lattice& p : regionPoints[r]) {
            const auto it = cls.find(p);
            if (it == cls.end()) continue;
            ++(it->second == 1 ? fluid : solid);
        }
        if (fluid > solid) {
            regionClass[r] = 1;
            stats.pockets += regionLeaves[r].size();
        }
    }
    cls.clear();
    queue.clear();
    for (std::size_t r = 0; r < regionLeaves.size(); ++r)
        for (const Lattice& p : regionPoints[r]) {
            const auto [it, added] = cls.emplace(p, regionClass[r]);
            if (added)
                queue.push_back(p);
            else if (regionClass[r] == 1)
                it->second = 1;
        }
    spread();
    std::vector<char> keep(nLeaves, 0);
    for (std::size_t l = 0; l < nLeaves; ++l)
        if (!cut[l]) keep[l] = regionClass[static_cast<std::size_t>(region[l])] == 1;
    stage("before Snapping: a point whose crossi");
    // Snapping: a point whose crossings to points of the other class lie on
    // average within snapFraction of an edge from it (each within 0.45)
    // moves onto the surface
    // (the mean of those crossings) and becomes an "on" point (class 2), so
    // no tiny wall faces or slivers are cut next to it.
    std::unordered_map<Lattice, D3, LatticeKeyHash> snapped;
    if (snapFraction > 0)
        for (const auto& [p, nbrs] : adj) {
            const auto cp = cls.find(p);
            if (cp == cls.end() || noSnap.count(p)) continue;
            D3 sum{0, 0, 0};
            int n = 0;
            double meanFrom = 0;
            bool near = true;
            for (const Lattice& q : nbrs) {
                const auto cq = cls.find(q);
                if (cq == cls.end() || cq->second == cp->second) continue;
                const EdgeKey k = ekey(p, q);
                const std::vector<double>& t = edgeT.at(k);
                if (t.empty()) continue;
                const bool fluidFirst = (cp->second == 1) == (p == k.first);
                const double s = fluidFirst ? t.front() : t.back();  // from k.first
                const double fromP = p == k.first ? s : 1.0 - s;
                if (fromP >= 0.45) {
                    near = false;
                    break;
                }
                meanFrom += fromP;
                const D3 a = tree.point(k.first), b = tree.point(k.second);
                sum = add(sum, add(a, mul(s, sub(b, a))));
                ++n;
            }
            if (near && n > 0 && meanFrom < snapFraction * n) snapped.emplace(p, mul(1.0 / n, sum));
        }
    for (const auto& [p, x] : snapped) {
        (void)x;
        cls[p] = 2;
    }
    auto classOf = [&](const Lattice& p) {
        const auto it = cls.find(p);
        return it == cls.end() ? 0 : it->second;
    };
    // Sheet snapping: a fluid point whose sheet crossings all lie within
    // 0.45 of an edge from it, and on average within snapFraction, moves
    // onto the sheet (the mean of those crossings), so no sliver is cut off
    // next to it. An edge between two such points lies on the sheet and
    // counts as a chord.
    std::unordered_map<Lattice, D3, LatticeKeyHash> sheetSnapped;
    if (snapFraction > 0 && !edgeSheet.empty()) {
        for (const auto& [p, nbrs] : adj) {
            const auto cp = cls.find(p);
            if (cp == cls.end() || cp->second != 1 || noSnap.count(p)) continue;
            D3 sum{0, 0, 0};
            int n = 0;
            double meanFrom = 0;
            bool near = true;
            for (const Lattice& q : nbrs) {
                const EdgeKey k = ekey(p, q);
                const auto es = edgeSheet.find(k);
                if (es == edgeSheet.end()) continue;
                const auto cq = cls.find(q);
                if (cq != cls.end() && cq->second != 1) continue;
                const double fromP = p == k.first ? es->second.first : 1.0 - es->second.first;
                if (fromP >= 0.45) {
                    near = false;
                    break;
                }
                meanFrom += fromP;
                const D3 a = tree.point(k.first), b = tree.point(k.second);
                sum = add(sum, add(a, mul(es->second.first, sub(b, a))));
                ++n;
            }
            if (near && n > 0 && meanFrom < snapFraction * n) sheetSnapped.emplace(p, mul(1.0 / n, sum));
        }
        stats.sheetSnapped += sheetSnapped.size();
    }

    stage("before Points: lattice points, then c");
    // Points: lattice points, then crossings (keyed by their edge).
    std::vector<D3> points;
    std::vector<char> pointOn;  // per point: on the surface (snapped or a crossing)
    std::unordered_map<Lattice, label, LatticeKeyHash> latticeId;
    std::unordered_map<EdgeKey, label, EdgeKeyHash> crossId;
    std::unordered_map<label, Lattice> latOf;  // lattice point ids
    std::vector<char> isSheetPoint;            // on a sheet: crossings, sheet-snapped points
    auto latId = [&](const Lattice& p) {
        const auto [it, added] = latticeId.emplace(p, static_cast<label>(points.size()));
        if (added) {
            latOf.emplace(it->second, p);
            const auto sp = snapped.find(p);
            const auto ss = sheetSnapped.find(p);
            points.push_back(sp != snapped.end() ? sp->second : ss != sheetSnapped.end() ? ss->second : tree.point(p));
            pointOn.push_back(sp != snapped.end() || ss != sheetSnapped.end());
            if (ss != sheetSnapped.end()) {
                isSheetPoint.resize(points.size(), 0);
                isSheetPoint.back() = 1;
            }
        }
        return it->second;
    };
    auto xId = [&](const Lattice& fluid, const Lattice& solid) {
        const EdgeKey k = ekey(fluid, solid);
        const auto it = crossId.find(k);
        if (it != crossId.end()) return it->second;
        const std::vector<double>& t = edgeT.at(k);
        // The crossing nearest to the fluid end, kept off the end points.
        double s = t.empty() ? 0.5 : (fluid == k.first ? t.front() : 1.0 - t.back());
        s = std::clamp(s, clampFraction, 1.0 - clampFraction);
        const D3 a = tree.point(fluid), b = tree.point(solid);
        points.push_back(add(a, mul(s, sub(b, a))));
        pointOn.push_back(1);
        crossId.emplace(k, static_cast<label>(points.size()) - 1);
        return static_cast<label>(points.size()) - 1;
    };
    // Thin sheets. A sheet crossing on an edge between two fluid points
    // splits every polygon with that edge; a polygon with two such points
    // is cut along the chord between them, and the chords of a cube that
    // close into loops separate its fluid into the two sides of the sheet.
    std::unordered_map<EdgeKey, label, EdgeKeyHash> sheetId;
    auto sheetPoint = [&](label q) {
        return static_cast<std::size_t>(q) < isSheetPoint.size() && isSheetPoint[static_cast<std::size_t>(q)];
    };
    auto sheetOn = [&](label a, label b) -> label {
        if (edgeSheet.empty()) return -1;
        const auto ia = latOf.find(a), ib = latOf.find(b);
        if (ia == latOf.end() || ib == latOf.end()) return -1;
        if (sheetSnapped.count(ia->second) || sheetSnapped.count(ib->second)) return -1;
        const EdgeKey k = ekey(ia->second, ib->second);
        const auto es = edgeSheet.find(k);
        if (es == edgeSheet.end()) return -1;
        auto fluidPoint = [&](const Lattice& q) {
            const auto it = cls.find(q);
            return it == cls.end() || it->second == 1;
        };
        if (!fluidPoint(k.first) || !fluidPoint(k.second)) return -1;
        const auto it = sheetId.find(k);
        if (it != sheetId.end()) return it->second;
        const double t = std::clamp(es->second.first, clampFraction, 1.0 - clampFraction);
        const D3 pa = tree.point(k.first), pb = tree.point(k.second);
        points.push_back(add(pa, mul(t, sub(pb, pa))));
        pointOn.push_back(1);
        const label id = static_cast<label>(points.size()) - 1;
        isSheetPoint.resize(points.size(), 0);
        isSheetPoint[static_cast<std::size_t>(id)] = 1;
        sheetId.emplace(k, id);
        return id;
    };
    // The run with its sheet points inserted, cut in two along the chord
    // when it has exactly two.
    auto sheetSplit = [&](const std::vector<label>& r, std::vector<std::vector<label>>& out) {
        std::vector<label> v;
        std::vector<std::size_t> at;
        for (std::size_t i = 0; i < r.size(); ++i) {
            if (sheetPoint(r[i])) at.push_back(v.size());
            v.push_back(r[i]);
            const label q = sheetOn(r[i], r[(i + 1) % r.size()]);
            if (q >= 0) {
                at.push_back(v.size());
                v.push_back(q);
            }
        }
        // Both halves need three points (two sheet points next to each
        // other: the polygon only touches the sheet).
        if (at.size() != 2 || at[1] - at[0] < 2 || v.size() - (at[1] - at[0]) < 2) {
            out.push_back(std::move(v));
            return;
        }
        out.emplace_back(v.begin() + static_cast<std::ptrdiff_t>(at[0]),
                         v.begin() + static_cast<std::ptrdiff_t>(at[1]) + 1);
        std::vector<label> b(v.begin() + static_cast<std::ptrdiff_t>(at[1]), v.end());
        b.insert(b.end(), v.begin(), v.begin() + static_cast<std::ptrdiff_t>(at[0]) + 1);
        out.push_back(std::move(b));
    };
    // A run's key point: its smallest point that is not a sheet point (the
    // two halves of a cut run share their sheet points).
    auto keyPoint = [&](const std::vector<label>& r) {
        label mn = std::numeric_limits<label>::max();
        for (label q : r)
            if (!sheetPoint(q)) mn = std::min(mn, q);
        return mn;
    };

    stage("before Cells");
    // Cells. A run is known by its piece (the two leaves, or the leaf and a
    // box face) and its smallest point id.
    struct RunKey {
        long a, b;
        label minPoint;
        bool operator==(const RunKey& o) const { return a == o.a && b == o.b && minPoint == o.minPoint; }
    };
    struct RunKeyHash {
        std::size_t operator()(const RunKey& k) const {
            return static_cast<std::size_t>(k.a) * 1000003u ^ static_cast<std::size_t>(k.b) * 7919u ^
                   static_cast<std::size_t>(k.minPoint);
        }
    };
    struct CellFace {
        std::vector<label> v;  // outward
        RunKey key;
        int boxFace;         // >= 0: on the box
        bool wall;           // a wall loop
        bool partial;        // a run from a crossing to a crossing
        bool fluid = true;   // holds a fluid point (not wholly on the surface)
        std::size_t leaf;    // for the wall patch
        bool sheet = false;  // a wall on a thin sheet
    };
    std::vector<std::vector<CellFace>> cellFaces;
    std::unordered_map<RunKey, std::array<label, 2>, RunKeyHash> runCells;  // up to 2 cells (-1: none)
    auto pieceKey = [](std::size_t l, const mesher::Octree::Piece& pc) {
        if (pc.nbr < 0) return std::pair<long, long>{static_cast<long>(l), -1 - pc.boxFace};
        return std::pair<long, long>{std::min(static_cast<long>(l), pc.nbr), std::max(static_cast<long>(l), pc.nbr)};
    };
    std::vector<label> cellLeaf;
    std::vector<label> cellOfLeaf(nLeaves, -1);  // uncut leaves
    // Runs of uncut cells next to cut leaves: those of cell c are
    // uncutRuns[runBegin[c] .. runBegin[c + 1]).
    std::vector<RunKey> uncutRuns;
    std::vector<std::size_t> runBegin;
    std::vector<mesher::Octree::Piece> pcs;
    // The polygons of a leaf's pieces (runs of fluid and on points).
    auto leafPolys = [&](std::size_t l, std::vector<CellFace>& polys) {
        polys.clear();
        const std::vector<mesher::Octree::Piece>* lp = &pcs;
        if (cut[l])
            lp = &pieces[l];
        else
            tree.facePieces(l, pcs);
        for (const auto& pc : *lp) {
            const auto [ka, kb] = pieceKey(l, pc);
            const std::size_t m = pc.v.size();
            std::vector<signed char> c(m);
            bool anyFluid = false, anySolid = false, anyOn = false;
            for (std::size_t i = 0; i < m; ++i) {
                c[i] = cut[l] ? classOf(pc.v[i]) : 1;
                if (c[i] == 1) anyFluid = true;
                if (c[i] == 0) anySolid = true;
                if (c[i] == 2) anyOn = true;
            }
            // A piece wholly on the surface is kept (it is a wall unless the
            // other side keeps it too); one without fluid points otherwise
            // is not.
            if (!anyFluid && (anySolid || !anyOn)) continue;
            std::vector<std::vector<label>> runs;
            const bool partial = anySolid;
            if (!anySolid) {
                std::vector<label> r;
                for (const Lattice& p : pc.v) r.push_back(latId(p));
                runs.push_back(std::move(r));
            } else {
                // Runs: maximal stretches without solid points that hold a
                // fluid point; they start and end at a crossing (fluid to
                // solid edge) or at an on point.
                std::size_t i0 = 0;
                while (!(c[i0] == 0 && c[(i0 + 1) % m] != 0)) ++i0;
                std::vector<label> r;
                bool hasFluid = false;
                for (std::size_t k = 0; k < m; ++k) {
                    const std::size_t i = (i0 + k) % m, j = (i + 1) % m, jn = (j + 1) % m;
                    if (c[i] == 0 && c[j] != 0) {
                        r.clear();
                        hasFluid = false;
                        if (c[j] == 1) r.push_back(xId(pc.v[j], pc.v[i]));
                    }
                    if (c[j] == 0) continue;
                    r.push_back(latId(pc.v[j]));
                    hasFluid = hasFluid || c[j] == 1;
                    if (c[jn] == 0) {
                        if (c[j] == 1) r.push_back(xId(pc.v[j], pc.v[jn]));
                        if (hasFluid && r.size() >= 3) runs.push_back(r);
                    }
                }
            }
            std::vector<std::vector<label>> split;
            for (const auto& r : runs) sheetSplit(r, split);
            for (auto& r : split) {
                const label mn = keyPoint(r);
                polys.push_back(
                    {std::move(r), {ka, kb, mn}, pc.nbr < 0 ? pc.boxFace : -1, false, partial, anyFluid, l});
            }
        }
    };
    // Uncut leaves keep no polygons (they are rebuilt when needed); only
    // their runs next to cut leaves are registered for matching.
    auto registerRun = [&](const RunKey& k, label c) {
        auto& rc = runCells.try_emplace(k, std::array<label, 2>{-1, -1}).first->second;
        if (rc[0] < 0)
            rc[0] = c;
        else if (rc[1] < 0)
            rc[1] = c;
    };
    auto addCell = [&](std::vector<CellFace> faces) {
        const label c = static_cast<label>(cellFaces.size());
        for (const CellFace& f : faces)
            if (!f.wall) registerRun(f.key, c);
        cellFaces.push_back(std::move(faces));
        return c;
    };
    auto otherLeaf = [](const RunKey& k, long l) { return k.b < 0 ? -1L : (k.a == l ? k.b : k.a); };
    for (std::size_t l = 0; l < nLeaves; ++l) {
        if (!cut[l] && !keep[l]) continue;
        if (!cut[l]) {
            // An uncut cube with no cut neighbour registers nothing.
            tree.facePieces(l, pcs);
            bool nextToCut = false;
            for (const auto& pc : pcs) nextToCut = nextToCut || (pc.nbr >= 0 && cut[static_cast<std::size_t>(pc.nbr)]);
            if (!nextToCut) {
                const label c = static_cast<label>(cellFaces.size());
                cellLeaf.push_back(static_cast<label>(l));
                cellOfLeaf[l] = c;
                cellFaces.emplace_back();
                runBegin.resize(static_cast<std::size_t>(c) + 1, uncutRuns.size());
                continue;
            }
        }
        std::vector<CellFace> polys;
        leafPolys(l, polys);
        if (polys.empty()) continue;
        if (!cut[l]) {
            const label c = static_cast<label>(cellFaces.size());
            cellLeaf.push_back(static_cast<label>(l));
            cellOfLeaf[l] = c;
            cellFaces.emplace_back();
            runBegin.resize(static_cast<std::size_t>(c) + 1, uncutRuns.size());
            for (const CellFace& f : polys) {
                const long o = otherLeaf(f.key, static_cast<long>(l));
                if (!f.wall && f.boxFace < 0 && o >= 0 && cut[static_cast<std::size_t>(o)]) {
                    registerRun(f.key, c);
                    uncutRuns.push_back(f.key);
                }
            }
            continue;
        }
        ++stats.cutCubes;
        // Wall loops: the open edges of the cube's polygons, reversed, chained.
        // Where several chords leave one point (an on point the wall
        // touches more than once) the loop is split at the repeated point,
        // so each wall face is a simple polygon.
        // The wall's edges are the polygon edges without a reversed twin in
        // the cube: the runs' closing chords, and edges between on points
        // whose other piece has no fluid.
        std::multimap<label, label> next;
        std::map<label, int> balance;
        {
            std::map<std::pair<label, label>, int> edges;
            for (const CellFace& f : polys)
                for (std::size_t k = 0; k < f.v.size(); ++k) ++edges[{f.v[k], f.v[(k + 1) % f.v.size()]}];
            for (const auto& [e, n] : edges) {
                const auto tw = edges.find({e.second, e.first});
                const int twins = tw == edges.end() ? 0 : tw->second;
                for (int k = twins; k < n; ++k) {
                    next.emplace(e.second, e.first);
                    ++balance[e.second];
                    --balance[e.first];
                }
            }
        }
        bool broken = false;
        for (const auto& [p, b] : balance) broken = broken || b != 0;
        std::vector<CellFace> all = polys;
        // A wall loop of more than wallFanPoints points is split into a fan
        // of triangles around its centre moved onto the surface, which
        // follows the surface inside the cube and keeps the faces planar.
        auto addWall = [&](const std::vector<label>& loop) {
            if (loop.size() < 3) return;
            if (static_cast<int>(loop.size()) <= wallFanPoints) {
                all.push_back({loop, {0, 0, 0}, -1, true, false, false, l});
                return;
            }
            D3 c{0, 0, 0};
            for (label q : loop) c = add(c, points[static_cast<std::size_t>(q)]);
            c = mul(1.0 / static_cast<double>(loop.size()), c);
            grid.query(tree.lower(l), tree.upper(l), hits);
            double best = std::numeric_limits<double>::max();
            D3 onSurface = c;
            for (int t : hits) {
                const Triangle& tr = tris[static_cast<std::size_t>(t)];
                const D3 q = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
                const double d2 = dot(sub(q, c), sub(q, c));
                if (d2 < best) {
                    best = d2;
                    onSurface = q;
                }
            }
            points.push_back(onSurface);
            pointOn.push_back(1);
            const label centre = static_cast<label>(points.size()) - 1;
            for (std::size_t k = 0; k < loop.size(); ++k)
                all.push_back({{loop[k], loop[(k + 1) % loop.size()], centre}, {0, 0, 0}, -1, true, false, false, l});
        };
        while (!broken && !next.empty()) {
            std::vector<label> walk{next.begin()->first};
            for (;;) {
                const auto it = next.find(walk.back());
                if (it == next.end()) {
                    broken = true;
                    break;
                }
                const label q = it->second;
                next.erase(it);
                if (q == walk.front()) break;
                walk.push_back(q);
            }
            if (broken) break;
            // Split at repeated points.
            std::vector<label> stack;
            std::map<label, std::size_t> at;
            for (label q : walk) {
                const auto f = at.find(q);
                if (f != at.end()) {
                    std::vector<label> loop(stack.begin() + static_cast<std::ptrdiff_t>(f->second), stack.end());
                    stack.resize(f->second);
                    for (label r : loop) at.erase(r);
                    addWall(loop);
                }
                at[q] = stack.size();
                stack.push_back(q);
            }
            addWall(stack);
        }
        if (broken) {
            // Usually an on point where several runs meet: the caller
            // retries without snapping the cube's on points.
            ++stats.broken;
            for (const auto& pc : pieces[l])
                for (const Lattice& q : pc.v)
                    if (classOf(q) == 2) stats.unsnap.insert(q);
            continue;
        }
        // Components: polygons sharing an edge (a sheet chord joins nothing
        // when the sheet cuts the cube through).
        auto components = [&](bool splitSheets) {
            std::vector<std::size_t> parent(all.size());
            for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = i;
            std::function<std::size_t(std::size_t)> root = [&](std::size_t i) {
                while (parent[i] != i) i = parent[i] = parent[parent[i]];
                return i;
            };
            std::unordered_map<std::uint64_t, std::size_t> edgeOwner;
            for (std::size_t i = 0; i < all.size(); ++i) {
                const auto& v = all[i].v;
                for (std::size_t k = 0; k < v.size(); ++k) {
                    const label p0 = v[k], p1 = v[(k + 1) % v.size()];
                    if (splitSheets && sheetPoint(p0) && sheetPoint(p1)) continue;
                    const auto a0 = static_cast<std::uint64_t>(std::min(p0, p1));
                    const auto b0 = static_cast<std::uint64_t>(std::max(p0, p1));
                    const auto [it, added] = edgeOwner.emplace((a0 << 32) | b0, i);
                    if (!added) parent[root(i)] = root(it->second);
                }
            }
            std::map<std::size_t, std::vector<CellFace>> comps;
            for (std::size_t i = 0; i < all.size(); ++i) comps[root(i)].push_back(all[i]);
            return comps;
        };
        // The sheet walls of a component: its chords without a reversed twin
        // in it, reversed and chained into loops. False if they do not chain.
        auto sheetWalls = [&](std::vector<CellFace>& faces) {
            std::set<std::pair<label, label>> chords;
            for (const CellFace& f : faces) {
                if (f.wall) continue;
                for (std::size_t k = 0; k < f.v.size(); ++k) {
                    const label p0 = f.v[k], p1 = f.v[(k + 1) % f.v.size()];
                    if (sheetPoint(p0) && sheetPoint(p1)) chords.emplace(p0, p1);
                }
            }
            std::map<label, label> next;
            for (const auto& [a, b] : chords)
                if (!chords.count({b, a}) && !next.emplace(b, a).second) return false;
            std::vector<std::vector<label>> loops;
            while (!next.empty()) {
                std::vector<label> loop{next.begin()->first};
                for (;;) {
                    const auto it = next.find(loop.back());
                    if (it == next.end()) return false;
                    const label q = it->second;
                    next.erase(it);
                    if (q == loop.front()) break;
                    loop.push_back(q);
                }
                if (loop.size() < 3) return false;
                loops.push_back(std::move(loop));
            }
            for (auto& loop : loops) {
                CellFace w{std::move(loop), {0, 0, 0}, -1, true, false, false, l};
                w.sheet = true;
                faces.push_back(std::move(w));
            }
            return true;
        };
        std::map<std::size_t, std::vector<CellFace>> comps;
        if (!sheetId.empty()) {
            comps = components(true);
            bool ok = true;
            std::size_t walls = 0;
            for (auto& [r, faces] : comps) {
                const std::size_t before = faces.size();
                if (!sheetWalls(faces)) {
                    ok = false;
                    break;
                }
                walls += faces.size() - before;
            }
            if (!ok)
                comps.clear();
            else
                stats.sheetWalls += walls;
        }
        if (comps.empty()) comps = components(false);
        for (auto& [r, faces] : comps) {
            (void)r;
            bool fluid = false;
            for (const CellFace& f : faces) fluid = fluid || (!f.wall && f.fluid);
            if (!fluid) continue;
            cellLeaf.push_back(static_cast<label>(l));
            addCell(std::move(faces));
            ++stats.cutCells;
        }
    }

    std::vector<std::vector<mesher::Octree::Piece>>().swap(pieces);
    runBegin.resize(cellFaces.size() + 1, uncutRuns.size());
    stage("before Cells connected to the seed's ");
    // Cells connected to the seed's cell.
    const label nAll = static_cast<label>(cellFaces.size());
    label seedCell = -1;
    for (label c = 0; c < nAll; ++c)
        if (cellLeaf[static_cast<std::size_t>(c)] == static_cast<label>(seed)) seedCell = c;
    if (seedCell < 0) throw std::runtime_error("cut cells: no cell at locationInMesh");
    auto otherCell = [&](const CellFace& f, label c) -> label {
        if (f.wall || f.boxFace >= 0) return -1;
        const long l = cellLeaf[static_cast<std::size_t>(c)];
        const long o = otherLeaf(f.key, l);
        if (o >= 0 && !cut[static_cast<std::size_t>(l)] && !cut[static_cast<std::size_t>(o)])
            return cellOfLeaf[static_cast<std::size_t>(o)];
        const auto it = runCells.find(f.key);
        if (it == runCells.end()) return -1;
        for (label o : it->second)
            if (o >= 0 && o != c) return o;
        return -1;
    };
    std::vector<CellFace> tmpFaces;
    auto facesOf = [&](label c) -> std::vector<CellFace>& {
        const auto l = static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)]);
        if (cut[l]) return cellFaces[static_cast<std::size_t>(c)];
        leafPolys(l, tmpFaces);
        return tmpFaces;
    };
    std::vector<label> newCell(static_cast<std::size_t>(nAll), -1);
    {
        std::vector<char> reached(static_cast<std::size_t>(nAll), 0);
        std::vector<label> stack{seedCell};
        reached[static_cast<std::size_t>(seedCell)] = 1;
        while (!stack.empty()) {
            const label c = stack.back();
            stack.pop_back();
            auto visit = [&](label o) {
                if (o >= 0 && !reached[static_cast<std::size_t>(o)]) {
                    reached[static_cast<std::size_t>(o)] = 1;
                    stack.push_back(o);
                }
            };
            const auto l = static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)]);
            if (cut[l]) {
                for (const CellFace& f : cellFaces[static_cast<std::size_t>(c)]) visit(otherCell(f, c));
                continue;
            }
            // An uncut cell: uncut neighbours from the octree, cut ones
            // through its registered runs.
            tree.facePieces(l, pcs);
            for (const auto& pc : pcs)
                if (pc.nbr >= 0 && !cut[static_cast<std::size_t>(pc.nbr)])
                    visit(cellOfLeaf[static_cast<std::size_t>(pc.nbr)]);
            for (std::size_t k = runBegin[static_cast<std::size_t>(c)]; k < runBegin[static_cast<std::size_t>(c) + 1];
                 ++k) {
                const auto it = runCells.find(uncutRuns[k]);
                if (it == runCells.end()) continue;
                for (label o : it->second)
                    if (o != c) visit(o);
            }
        }
        label n = 0;
        for (label c = 0; c < nAll; ++c)
            if (reached[static_cast<std::size_t>(c)])
                newCell[static_cast<std::size_t>(c)] = n++;
            else
                ++stats.dropped;
    }

    stage("before Faces");
    // Faces.
    // A wall's patch: that of the nearest triangle near its leaf, solid
    // surfaces first. A sheet wall takes the triangle of the nearest sheet
    // pair whose normal points into its cell.
    // Triangles near a cube: its box grown a little, so that a surface on
    // a cube face is found from both cubes; grown more until something is
    // found.
    auto queryNear = [&](std::size_t leaf, std::vector<int>& out) {
        const D3 lo = tree.lower(leaf), hi = tree.upper(leaf);
        const double h = hi[0] - lo[0];
        for (double g : {1e-6, 0.5, 2.0}) {
            const D3 a{lo[0] - g * h, lo[1] - g * h, lo[2] - g * h}, b{hi[0] + g * h, hi[1] + g * h, hi[2] + g * h};
            grid.query(a, b, out);
            if (!out.empty()) return;
        }
    };
    auto wallPatch = [&](const std::vector<label>& v, std::size_t leaf) -> label {
        D3 c{0, 0, 0};
        for (label p : v) c = add(c, points[static_cast<std::size_t>(p)]);
        c = mul(1.0 / static_cast<double>(v.size()), c);
        queryNear(leaf, hits);
        double best = std::numeric_limits<double>::max();
        label patch = 6;
        for (int pass = 0; pass < 2 && best == std::numeric_limits<double>::max(); ++pass)
            for (int t : hits) {
                const Triangle& tr = tris[static_cast<std::size_t>(t)];
                if (pass == 0 && tr.twin >= 0) continue;
                const D3 q = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
                const double d2 = dot(sub(q, c), sub(q, c));
                if (d2 < best) {
                    best = d2;
                    patch = tr.patch;
                }
            }
        return patch;
    };
    auto sheetPatch = [&](const std::vector<label>& v, std::size_t leaf) -> label {
        D3 c{0, 0, 0}, n{0, 0, 0};
        for (label p : v) c = add(c, points[static_cast<std::size_t>(p)]);
        c = mul(1.0 / static_cast<double>(v.size()), c);
        for (std::size_t k = 0; k < v.size(); ++k)
            n = add(n, cross(sub(points[static_cast<std::size_t>(v[k])], c),
                             sub(points[static_cast<std::size_t>(v[(k + 1) % v.size()])], c)));
        queryNear(leaf, hits);
        double best = std::numeric_limits<double>::max();
        int tBest = -1;
        for (int t : hits) {
            const Triangle& tr = tris[static_cast<std::size_t>(t)];
            if (tr.twin < 0) continue;
            const D3 q = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
            const double d2 = dot(sub(q, c), sub(q, c));
            if (d2 < best) {
                best = d2;
                tBest = t;
            }
        }
        if (tBest < 0) return wallPatch(v, leaf);
        const Triangle& tr = tris[static_cast<std::size_t>(tBest)];
        // The wall's normal points out of its cell, into the sheet.
        return dot(tr.normal, n) < 0 ? tr.patch : tris[static_cast<std::size_t>(tr.twin)].patch;
    };
    struct OutFace {
        std::vector<label> v;
        label own, nei, patch;
    };
    std::vector<OutFace> out;
    for (label c = 0; c < nAll; ++c) {
        const label nc = newCell[static_cast<std::size_t>(c)];
        if (nc < 0) continue;
        // An uncut cube with only uncut neighbours: its faces straight from
        // the octree, each internal one once (from the lower cell).
        if (const auto l = static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)]); !cut[l]) {
            tree.facePieces(l, pcs);
            bool simple = true;  // no cut and no dropped neighbour
            for (const auto& pc : pcs)
                if (pc.nbr >= 0) {
                    const auto n = static_cast<std::size_t>(pc.nbr);
                    simple = simple && !cut[n] && cellOfLeaf[n] >= 0 &&
                             newCell[static_cast<std::size_t>(cellOfLeaf[n])] >= 0;
                }
            if (simple) {
                for (const auto& pc : pcs) {
                    label no = -1;
                    if (pc.nbr >= 0) {
                        const label o = cellOfLeaf[static_cast<std::size_t>(pc.nbr)];
                        no = o >= 0 ? newCell[static_cast<std::size_t>(o)] : -1;
                        if (no >= 0 && nc > no) continue;
                    }
                    std::vector<label> v;
                    v.reserve(pc.v.size());
                    for (const Lattice& q : pc.v) v.push_back(latId(q));
                    if (pc.nbr < 0)
                        out.push_back({std::move(v), nc, -1, pc.boxFace});
                    else
                        out.push_back({std::move(v), nc, no, -1});
                }
                continue;
            }
        }
        for (CellFace& f : facesOf(c)) {
            if (f.wall) {
                const label wp = f.sheet ? sheetPatch(f.v, f.leaf) : wallPatch(f.v, f.leaf);
                out.push_back({std::move(f.v), nc, -1, wp});
                ++stats.wallFaces;
                continue;
            }
            if (f.boxFace >= 0) {
                out.push_back({std::move(f.v), nc, -1, f.boxFace});
                continue;
            }
            const label o = otherCell(f, c);
            const label no = o >= 0 ? newCell[static_cast<std::size_t>(o)] : -1;
            if (no < 0) {
                // A piece wholly on the surface next to a removed cube is a
                // wall; anything else unmatched is a fault of the cut.
                bool on = true;
                for (label q : f.v) on = on && pointOn[static_cast<std::size_t>(q)];
                const label wp = wallPatch(f.v, f.leaf);
                out.push_back({std::move(f.v), nc, -1, wp});
                ++(on ? stats.wallFaces : stats.unmatched);
                continue;
            }
            if (nc < no) out.push_back({std::move(f.v), nc, no, -1});
        }
        std::vector<CellFace>().swap(cellFaces[static_cast<std::size_t>(c)]);
    }
    decltype(cellFaces)().swap(cellFaces);
    decltype(runCells)().swap(runCells);
    stage("before Agglomeration");
    // Agglomeration. Per cell: whether it is a cut piece, and the volume of
    // a whole cube of its level.
    label nCellsOut = 0;
    for (label v : newCell) nCellsOut = std::max(nCellsOut, v + 1);
    std::vector<char> isCut(static_cast<std::size_t>(nCellsOut), 0);
    std::vector<double> refVol(static_cast<std::size_t>(nCellsOut), 0.0);
    for (label c = 0; c < nAll; ++c) {
        const label nc = newCell[static_cast<std::size_t>(c)];
        if (nc < 0) continue;
        const auto leaf = static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)]);
        isCut[static_cast<std::size_t>(nc)] = cut[leaf];
        const double h = tree.cellSize(tree.leaves()[leaf].level);
        refVol[static_cast<std::size_t>(nc)] = h * h * h;
    }
    // Merges groups of cells (rep: union-find parents, rep[c] <= c).
    auto applyMerge = [&](std::vector<label>& rep) {
        std::function<label(label)> find = [&](label c) {
            while (rep[static_cast<std::size_t>(c)] != c) c = rep[static_cast<std::size_t>(c)];
            return c;
        };
        std::vector<label> renum(static_cast<std::size_t>(nCellsOut), -1);
        label n = 0;
        for (label c = 0; c < nCellsOut; ++c)
            if (find(c) == c) renum[static_cast<std::size_t>(c)] = n++;
        std::vector<char> cut2(static_cast<std::size_t>(n), 0);
        std::vector<double> ref2(static_cast<std::size_t>(n), 0.0);
        for (label c = 0; c < nCellsOut; ++c) {
            const auto r = static_cast<std::size_t>(renum[static_cast<std::size_t>(find(c))]);
            cut2[r] = cut2[r] || isCut[static_cast<std::size_t>(c)];
            ref2[r] = std::max(ref2[r], refVol[static_cast<std::size_t>(c)]);
        }
        std::size_t w = 0;
        for (std::size_t i = 0; i < out.size(); ++i) {
            OutFace& f = out[i];
            const label o = renum[static_cast<std::size_t>(find(f.own))];
            if (f.nei >= 0) {
                const label q = renum[static_cast<std::size_t>(find(f.nei))];
                if (o == q) continue;  // now inside a merged cell
                if (o > q) std::reverse(f.v.begin() + 1, f.v.end());
                f.own = std::min(o, q);
                f.nei = std::max(o, q);
            } else {
                f.own = o;
            }
            if (w != i) out[w] = std::move(f);
            ++w;
        }
        out.resize(w);
        isCut.swap(cut2);
        refVol.swap(ref2);
        nCellsOut = n;
    };
    auto unite = [&](std::vector<label>& rep, label a, label b) {
        while (rep[static_cast<std::size_t>(a)] != a) a = rep[static_cast<std::size_t>(a)];
        while (rep[static_cast<std::size_t>(b)] != b) b = rep[static_cast<std::size_t>(b)];
        if (a == b) return false;
        rep[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        return true;
    };
    for (int pass = 0; pass < 30; ++pass) {
        std::vector<label> rep(static_cast<std::size_t>(nCellsOut));
        for (label c = 0; c < nCellsOut; ++c) rep[static_cast<std::size_t>(c)] = c;
        std::size_t nMerge = 0;
        // Only faces of cut cells take part (two uncut cubes share one
        // face, and an uncut cell is a whole cube).
        auto active = [&](const OutFace& f) {
            return isCut[static_cast<std::size_t>(f.own)] || (f.nei >= 0 && isCut[static_cast<std::size_t>(f.nei)]);
        };
        // Cells sharing more than one face: faces joined into one polygon
        // where they form one (they share edges and their outline is a
        // single loop), else the cells merge (a saddle split one piece into
        // two runs between the same cells).
        {
            std::vector<std::pair<std::uint64_t, std::size_t>> keys;
            for (std::size_t i = 0; i < out.size(); ++i)
                if (out[i].nei >= 0 && active(out[i]))
                    keys.emplace_back((static_cast<std::uint64_t>(out[i].own) << 32) |
                                          static_cast<std::uint64_t>(static_cast<std::uint32_t>(out[i].nei)),
                                      i);
            std::sort(keys.begin(), keys.end());
            std::vector<char> drop(out.size(), 0);
            std::vector<std::size_t> idx;
            for (std::size_t j = 0; j < keys.size();) {
                std::size_t k = j;
                idx.clear();
                while (k < keys.size() && keys[k].first == keys[j].first) idx.push_back(keys[k++].second);
                j = k;
                if (idx.size() < 2) continue;
                const label pa = out[idx[0]].own, pb = out[idx[0]].nei;
                std::vector<label> joined;
                if (joinFaces(out, idx, joined)) {
                    out[idx[0]].v = std::move(joined);
                    for (std::size_t q = 1; q < idx.size(); ++q) drop[idx[q]] = 1;
                    ++stats.joined;
                } else if (unite(rep, pa, pb)) {
                    ++nMerge;
                    ++stats.merged;
                }
            }
            std::size_t w = 0;
            for (std::size_t i = 0; i < out.size(); ++i)
                if (!drop[i]) {
                    if (w != i) out[w] = std::move(out[i]);
                    ++w;
                }
            out.resize(w);
        }
        // Small or inverted cut pieces merge into the neighbour they share
        // the largest face with.
        std::vector<std::size_t> act;
        for (std::size_t i = 0; i < out.size(); ++i)
            if (active(out[i])) act.push_back(i);
        std::vector<D3> fc(act.size()), fa(act.size());
        std::vector<D3> cEst(static_cast<std::size_t>(nCellsOut), D3{0, 0, 0});
        std::vector<int> nf(static_cast<std::size_t>(nCellsOut), 0);
        for (std::size_t j = 0; j < act.size(); ++j) {
            const OutFace& f = out[act[j]];
            const auto& v = f.v;
            D3 avg{0, 0, 0};
            for (label q : v) avg = add(avg, points[static_cast<std::size_t>(q)]);
            avg = mul(1.0 / static_cast<double>(v.size()), avg);
            D3 area{0, 0, 0}, cen{0, 0, 0};
            double wsum = 0;
            for (std::size_t k = 0; k < v.size(); ++k) {
                const D3& p0 = points[static_cast<std::size_t>(v[k])];
                const D3& p1 = points[static_cast<std::size_t>(v[(k + 1) % v.size()])];
                const D3 n = cross(sub(p0, avg), sub(p1, avg));
                const double wt = std::sqrt(dot(n, n));
                area = add(area, mul(0.5, n));
                cen = add(cen, mul(wt, mul(1.0 / 3.0, add(add(p0, p1), avg))));
                wsum += wt;
            }
            fc[j] = wsum > 0 ? mul(1.0 / wsum, cen) : avg;
            fa[j] = area;
            for (label c : {f.own, f.nei})
                if (c >= 0) {
                    cEst[static_cast<std::size_t>(c)] = add(cEst[static_cast<std::size_t>(c)], fc[j]);
                    ++nf[static_cast<std::size_t>(c)];
                }
        }
        for (label c = 0; c < nCellsOut; ++c)
            cEst[static_cast<std::size_t>(c)] =
                mul(1.0 / std::max(1, nf[static_cast<std::size_t>(c)]), cEst[static_cast<std::size_t>(c)]);
        // Volume-weighted centres, as checkMesh's: the face pyramids are
        // tested from them (cut cells only: all their faces are active).
        {
            std::vector<D3> cc(static_cast<std::size_t>(nCellsOut), D3{0, 0, 0});
            std::vector<double> cv(static_cast<std::size_t>(nCellsOut), 0.0);
            for (std::size_t j = 0; j < act.size(); ++j) {
                const OutFace& f = out[act[j]];
                for (int side = 0; side < 2; ++side) {
                    const label c = side ? f.nei : f.own;
                    if (c < 0 || !isCut[static_cast<std::size_t>(c)]) continue;
                    const auto k = static_cast<std::size_t>(c);
                    const double pv = (side ? -1.0 : 1.0) * dot(fa[j], sub(fc[j], cEst[k])) / 3.0;
                    cv[k] += pv;
                    cc[k] = add(cc[k], mul(pv, add(mul(0.75, fc[j]), mul(0.25, cEst[k]))));
                }
            }
            for (std::size_t k = 0; k < cc.size(); ++k)
                if (cv[k] > 0) cEst[k] = mul(1.0 / cv[k], cc[k]);
        }
        // Uncut cells are whole cubes.
        std::vector<double> vol(static_cast<std::size_t>(nCellsOut), 0.0);
        for (label c = 0; c < nCellsOut; ++c)
            if (!isCut[static_cast<std::size_t>(c)])
                vol[static_cast<std::size_t>(c)] = refVol[static_cast<std::size_t>(c)];
        std::vector<char> inverted(static_cast<std::size_t>(nCellsOut), 0);
        for (std::size_t j = 0; j < act.size(); ++j) {
            const OutFace& f = out[act[j]];
            for (int side = 0; side < 2; ++side) {
                const label c = side ? f.nei : f.own;
                if (c < 0 || !isCut[static_cast<std::size_t>(c)]) continue;
                const double pv = (side ? -1.0 : 1.0) * dot(fa[j], sub(fc[j], cEst[static_cast<std::size_t>(c)])) / 3.0;
                vol[static_cast<std::size_t>(c)] += pv;
                if (pv <= 0) inverted[static_cast<std::size_t>(c)] = 1;
            }
        }
        std::vector<label> bestNbr(static_cast<std::size_t>(nCellsOut), -1);
        std::vector<double> bestArea(static_cast<std::size_t>(nCellsOut), -1.0);
        for (std::size_t j = 0; j < act.size(); ++j) {
            const OutFace& f = out[act[j]];
            if (f.nei < 0) continue;
            const double ar = std::sqrt(dot(fa[j], fa[j]));
            for (int side = 0; side < 2; ++side) {
                const label c = side ? f.nei : f.own, o = side ? f.own : f.nei;
                if (ar > bestArea[static_cast<std::size_t>(c)]) {
                    bestArea[static_cast<std::size_t>(c)] = ar;
                    bestNbr[static_cast<std::size_t>(c)] = o;
                }
            }
        }
        std::vector<label> order;
        for (label c = 0; c < nCellsOut; ++c) {
            const auto k = static_cast<std::size_t>(c);
            // Inverted pieces merge in the first passes only: a merged cell
            // can stay non-convex, and must not keep growing.
            const bool small = vol[k] < minVolumeFraction * refVol[k];
            const bool grow = inverted[k] && bestNbr[k] >= 0 &&
                              (pass < 3 || vol[k] + vol[static_cast<std::size_t>(bestNbr[k])] < 1.5 * refVol[k]);
            if (isCut[k] && bestNbr[k] >= 0 && (grow || small)) order.push_back(c);
        }
        std::sort(order.begin(), order.end(), [&](label x, label y) {
            return std::tie(vol[static_cast<std::size_t>(x)], x) < std::tie(vol[static_cast<std::size_t>(y)], y);
        });
        std::vector<char> touched(static_cast<std::size_t>(nCellsOut), 0);
        for (label c : order) {
            const label o = bestNbr[static_cast<std::size_t>(c)];
            // One merge per cell and pass, so that pieces do not chain into
            // long cells; the next pass sees the merged shapes.
            if (touched[static_cast<std::size_t>(c)] || touched[static_cast<std::size_t>(o)]) continue;
            if (unite(rep, c, o)) {
                touched[static_cast<std::size_t>(c)] = touched[static_cast<std::size_t>(o)] = 1;
                ++nMerge;
                ++stats.agglomerated;
            }
        }
        if (nMerge == 0) break;
        applyMerge(rep);
    }
    stage("before A wall face whose pyramid from");
    // A wall face whose pyramid from the cell centre is inverted (a wall
    // loop folding around a thin part of the surface) is split along a
    // diagonal into two faces whose pyramids are not, recursively.
    {
        auto faceGeom = [&](const std::vector<label>& v, D3& fcOut, D3& faOut) {
            D3 avg{0, 0, 0};
            for (label q : v) avg = add(avg, points[static_cast<std::size_t>(q)]);
            avg = mul(1.0 / static_cast<double>(v.size()), avg);
            D3 area{0, 0, 0}, cen{0, 0, 0};
            double wsum = 0;
            for (std::size_t k = 0; k < v.size(); ++k) {
                const D3& p0 = points[static_cast<std::size_t>(v[k])];
                const D3& p1 = points[static_cast<std::size_t>(v[(k + 1) % v.size()])];
                const D3 n = cross(sub(p0, avg), sub(p1, avg));
                const double w = std::sqrt(dot(n, n));
                area = add(area, mul(0.5, n));
                cen = add(cen, mul(w, mul(1.0 / 3.0, add(add(p0, p1), avg))));
                wsum += w;
            }
            fcOut = wsum > 0 ? mul(1.0 / wsum, cen) : avg;
            faOut = area;
        };
        std::vector<D3> fc, fa, cc;
        auto centres = [&]() {
            fc.assign(out.size(), D3{0, 0, 0});
            fa.assign(out.size(), D3{0, 0, 0});
            std::vector<D3> cEst(static_cast<std::size_t>(nCellsOut), D3{0, 0, 0});
            std::vector<int> nf(static_cast<std::size_t>(nCellsOut), 0);
            for (std::size_t i = 0; i < out.size(); ++i) {
                faceGeom(out[i].v, fc[i], fa[i]);
                for (label c : {out[i].own, out[i].nei})
                    if (c >= 0) {
                        cEst[static_cast<std::size_t>(c)] = add(cEst[static_cast<std::size_t>(c)], fc[i]);
                        ++nf[static_cast<std::size_t>(c)];
                    }
            }
            for (std::size_t k = 0; k < cEst.size(); ++k) cEst[k] = mul(1.0 / std::max(1, nf[k]), cEst[k]);
            cc.assign(cEst.size(), D3{0, 0, 0});
            std::vector<double> cv(cEst.size(), 0.0);
            for (std::size_t i = 0; i < out.size(); ++i)
                for (int side = 0; side < 2; ++side) {
                    const label c = side ? out[i].nei : out[i].own;
                    if (c < 0) continue;
                    const auto k = static_cast<std::size_t>(c);
                    const double pv = (side ? -1.0 : 1.0) * dot(fa[i], sub(fc[i], cEst[k])) / 3.0;
                    cv[k] += pv;
                    cc[k] = add(cc[k], mul(pv, add(mul(0.75, fc[i]), mul(0.25, cEst[k]))));
                }
            for (std::size_t k = 0; k < cc.size(); ++k) cc[k] = cv[k] > 0 ? mul(1.0 / cv[k], cc[k]) : cEst[k];
        };
        centres();
        bool fresh = true;  // centres match out
        auto positive = [&](const std::vector<label>& v, const D3& centre) {
            D3 c, a;
            faceGeom(v, c, a);
            return dot(a, sub(c, centre)) > 0;
        };
        // Splits v into pieces with positive pyramids; false if it cannot.
        std::function<bool(const std::vector<label>&, const D3&, std::vector<std::vector<label>>&)> split =
            [&](const std::vector<label>& v, const D3& centre, std::vector<std::vector<label>>& parts) {
                if (positive(v, centre)) {
                    parts.push_back(v);
                    return true;
                }
                const std::size_t n = v.size();
                if (n < 4) return false;
                for (std::size_t a = 0; a < n; ++a)
                    for (std::size_t b = a + 2; b < n; ++b) {
                        if (a == 0 && b == n - 1) continue;
                        std::vector<label> p1(v.begin() + static_cast<long>(a), v.begin() + static_cast<long>(b) + 1);
                        std::vector<label> p2(v.begin() + static_cast<long>(b), v.end());
                        p2.insert(p2.end(), v.begin(), v.begin() + static_cast<long>(a) + 1);
                        std::vector<std::vector<label>> trial;
                        if (split(p1, centre, trial) && split(p2, centre, trial)) {
                            parts.insert(parts.end(), trial.begin(), trial.end());
                            return true;
                        }
                    }
                return false;
            };
        const std::size_t n0 = out.size();
        // Cells left with an inverted wall face (a triangle, or a face no
        // diagonal fixes) are dropped below. (Retrying them without snapping
        // saved a third of them on motorBike at three times the meshing time.)
        std::set<label> badWallCells;
        for (std::size_t i = 0; i < n0; ++i) {
            if (out[i].nei >= 0 || out[i].patch < 6) continue;
            const D3& centre = cc[static_cast<std::size_t>(out[i].own)];
            if (dot(fa[i], sub(fc[i], centre)) > 0) continue;
            if (out[i].v.size() < 4) {
                badWallCells.insert(out[i].own);
                continue;
            }
            std::vector<std::vector<label>> parts;
            if (!split(out[i].v, centre, parts)) {
                badWallCells.insert(out[i].own);
                continue;
            }
            const OutFace f = out[i];
            for (std::size_t k = 0; k < parts.size(); ++k) {
                OutFace t{parts[k], f.own, -1, f.patch};
                if (k == 0)
                    out[i] = std::move(t);
                else
                    out.push_back(std::move(t));
            }
            ++stats.splitWalls;
        }
        // Rounds: cells with an inverted face pyramid (from either side,
        // after the splits and after each round of drops) are dropped.
        for (int round = 0; round < 4; ++round) {
            centres();
            fresh = true;
            // Cells with fewer than four faces or not closed (faces joined
            // across a fold) go too.
            {
                std::vector<int> nFace(static_cast<std::size_t>(nCellsOut), 0);
                std::vector<D3> sumA(static_cast<std::size_t>(nCellsOut), D3{0, 0, 0});
                std::vector<double> magA(static_cast<std::size_t>(nCellsOut), 0.0);
                std::vector<D3> absA(static_cast<std::size_t>(nCellsOut), D3{0, 0, 0});
                for (std::size_t i = 0; i < out.size(); ++i)
                    for (int side = 0; side < 2; ++side) {
                        const label c = side ? out[i].nei : out[i].own;
                        if (c < 0) continue;
                        const auto k = static_cast<std::size_t>(c);
                        ++nFace[k];
                        sumA[k] = add(sumA[k], mul(side ? -1.0 : 1.0, fa[i]));
                        magA[k] += std::sqrt(dot(fa[i], fa[i]));
                        for (int q = 0; q < 3; ++q) absA[k][q] += std::abs(fa[i][q]);
                    }
                for (label c = 0; c < nCellsOut; ++c) {
                    const auto k = static_cast<std::size_t>(c);
                    // A real cell's faces project onto every axis (no
                    // faces across one axis: the cell lacks its ends).
                    const double minAbs = std::min({absA[k][0], absA[k][1], absA[k][2]});
                    if (nFace[k] < 4 || std::sqrt(dot(sumA[k], sumA[k])) > 1e-6 * magA[k] || minAbs < 1e-9 * magA[k])
                        badWallCells.insert(c);
                }
            }
            for (std::size_t i = 0; i < out.size(); ++i) {
                if (dot(fa[i], sub(fc[i], cc[static_cast<std::size_t>(out[i].own)])) <= 0)
                    badWallCells.insert(out[i].own);
                if (out[i].nei >= 0 && dot(fa[i], sub(fc[i], cc[static_cast<std::size_t>(out[i].nei)])) >= 0)
                    badWallCells.insert(out[i].nei);
            }
            if (badWallCells.empty()) break;
            stats.invertedWalls += badWallCells.size();
            // The cells are dropped (as snappyHexMesh drops cells that fail
            // its checks): their faces with kept cells become walls of the
            // kept cells, of the patch of the dropped cell's largest wall.
            std::map<label, std::pair<double, label>> wallOf;
            for (const OutFace& f : out)
                if (f.nei < 0 && badWallCells.count(f.own)) {
                    D3 c, a;
                    faceGeom(f.v, c, a);
                    const double m = std::sqrt(dot(a, a));
                    auto& w = wallOf.try_emplace(f.own, -1.0, f.patch).first->second;
                    if (m > w.first) w = {m, f.patch};
                }
            std::vector<label> renum(static_cast<std::size_t>(nCellsOut), -1);
            label n = 0;
            for (label c = 0; c < nCellsOut; ++c)
                if (!badWallCells.count(c)) renum[static_cast<std::size_t>(c)] = n++;
            std::vector<OutFace> kept;
            for (OutFace& f : out) {
                const bool ob = badWallCells.count(f.own) != 0, nb = f.nei >= 0 && badWallCells.count(f.nei) != 0;
                if (ob && (f.nei < 0 || nb)) continue;
                if (ob || nb) {
                    const label keep = ob ? f.nei : f.own, gone = ob ? f.own : f.nei;
                    if (ob) std::reverse(f.v.begin(), f.v.end());
                    f.own = renum[static_cast<std::size_t>(keep)];
                    f.nei = -1;
                    f.patch = wallOf.count(gone) ? wallOf[gone].second : 6;
                } else {
                    f.own = renum[static_cast<std::size_t>(f.own)];
                    if (f.nei >= 0) f.nei = renum[static_cast<std::size_t>(f.nei)];
                }
                kept.push_back(std::move(f));
            }
            out.swap(kept);
            fresh = false;
            std::vector<char> cut2;
            std::vector<double> ref2;
            for (label c = 0; c < nCellsOut; ++c)
                if (renum[static_cast<std::size_t>(c)] >= 0) {
                    cut2.push_back(isCut[static_cast<std::size_t>(c)]);
                    ref2.push_back(refVol[static_cast<std::size_t>(c)]);
                }
            isCut.swap(cut2);
            refVol.swap(ref2);
            nCellsOut = n;
            badWallCells.clear();
        }
        stage("inverted walls");
        // Skewed wall faces (checkMesh's boundary skewness above 4): a small
        // wall face of a cell, off to the side of the cell centre, joins an
        // adjacent wall face of the same cell (sharing an edge, normals
        // within 45 degrees) when the joined face has a positive pyramid
        // and a lower skewness.
        {
            auto wallSkew = [&](const std::vector<label>& v, const D3& centre) {
                D3 c, a;
                faceGeom(v, c, a);
                const double ma = std::sqrt(dot(a, a));
                if (ma <= 0) return 1e300;
                const D3 n = mul(1.0 / ma, a), cpf = sub(c, centre);
                const D3 d = mul(dot(n, cpf), n), sv = sub(cpf, d);
                const double msv = std::sqrt(dot(sv, sv));
                const D3 svh = mul(1.0 / (msv + 1e-300), sv);
                double fd = 0.4 * std::sqrt(dot(d, d)) + 1e-300;
                for (label q : v) fd = std::max(fd, std::abs(dot(svh, sub(points[static_cast<std::size_t>(q)], c))));
                return msv / fd;
            };
            for (int pass = 0; pass < 3; ++pass) {
                if (!fresh) centres();
                fresh = true;
                std::map<label, std::vector<std::size_t>> wallsOf;
                for (std::size_t i = 0; i < out.size(); ++i)
                    if (out[i].nei < 0 && out[i].patch >= 6) wallsOf[out[i].own].push_back(i);
                std::vector<char> gone(out.size(), 0);
                std::vector<OutFace> added;
                std::size_t nJoin = 0;
                for (const auto& [cell, ws] : wallsOf) {
                    if (ws.size() < 2) continue;
                    const D3& centre = cc[static_cast<std::size_t>(cell)];
                    for (std::size_t i : ws) {
                        if (gone[i]) continue;
                        const double si = wallSkew(out[i].v, centre);
                        if (si <= 4) continue;
                        std::set<std::pair<label, label>> ei;
                        for (std::size_t k = 0; k < out[i].v.size(); ++k)
                            ei.emplace(out[i].v[(k + 1) % out[i].v.size()], out[i].v[k]);
                        const double mi = std::sqrt(dot(fa[i], fa[i]));
                        double best = std::min(si, 1e300);
                        std::size_t bestJ = out.size();
                        std::vector<label> bestV;
                        for (std::size_t j : ws) {
                            if (j == i || gone[j]) continue;
                            bool shares = false;
                            for (std::size_t k = 0; k < out[j].v.size() && !shares; ++k)
                                shares = ei.count({out[j].v[k], out[j].v[(k + 1) % out[j].v.size()]}) != 0;
                            if (!shares) continue;
                            const double mj = std::sqrt(dot(fa[j], fa[j]));
                            if (dot(fa[i], fa[j]) < std::cos(M_PI / 4) * mi * mj) continue;
                            std::vector<label> joined;
                            if (!joinFaces(out, std::vector<std::size_t>{i, j}, joined)) continue;
                            D3 jc, ja;
                            faceGeom(joined, jc, ja);
                            if (dot(ja, sub(jc, centre)) <= 0) continue;
                            const double sj = wallSkew(joined, centre);
                            if (sj < best && sj <= std::max(4.0, wallSkew(out[j].v, centre))) {
                                best = sj;
                                bestJ = j;
                                bestV = std::move(joined);
                            }
                        }
                        if (bestJ == out.size()) continue;
                        const double mj = std::sqrt(dot(fa[bestJ], fa[bestJ]));
                        added.push_back({std::move(bestV), cell, -1, mj >= mi ? out[bestJ].patch : out[i].patch});
                        gone[i] = gone[bestJ] = 1;
                        ++nJoin;
                    }
                }
                if (nJoin == 0) break;
                std::vector<OutFace> kept;
                for (std::size_t i = 0; i < out.size(); ++i)
                    if (!gone[i]) kept.push_back(std::move(out[i]));
                for (OutFace& f : added) kept.push_back(std::move(f));
                out.swap(kept);
                fresh = false;
                stats.skewJoined += nJoin;
            }
            // Skewed wall faces the join left (mostly a cell's only wall
            // face, a small triangle at one side of it): the cell merges with
            // the neighbour cell, sharing a point with the face, that moves
            // the centre over it, when every face of the merged cell keeps a
            // positive pyramid and no face gets more skewed than it was or
            // than checkMesh allows.
            auto intSkew = [&](const std::vector<label>& v, const D3& c, const D3& a, const D3& co, const D3& cn) {
                const D3 d = sub(cn, co), cpf = sub(c, co);
                const double ad = dot(a, d);
                if (std::abs(ad) <= 0) return 1e300;
                const D3 sv = sub(cpf, mul(dot(a, cpf) / ad, d));
                const double msv = std::sqrt(dot(sv, sv));
                const D3 svh = mul(1.0 / (msv + 1e-300), sv);
                double fd = 0.2 * std::sqrt(dot(d, d)) + 1e-300;
                for (label q : v) fd = std::max(fd, std::abs(dot(svh, sub(points[static_cast<std::size_t>(q)], c))));
                return msv / fd;
            };
            for (int pass = 0; pass < 3; ++pass) {
                if (!fresh) centres();
                fresh = true;
                // Faces of each cell (compressed rows).
                std::vector<std::size_t> cfStart(static_cast<std::size_t>(nCellsOut) + 1, 0), cfList;
                for (const OutFace& f : out) {
                    ++cfStart[static_cast<std::size_t>(f.own) + 1];
                    if (f.nei >= 0) ++cfStart[static_cast<std::size_t>(f.nei) + 1];
                }
                for (std::size_t c = 0; c + 1 < cfStart.size(); ++c) cfStart[c + 1] += cfStart[c];
                cfList.resize(cfStart.back());
                {
                    std::vector<std::size_t> fill(cfStart.begin(), cfStart.end() - 1);
                    for (std::size_t i = 0; i < out.size(); ++i) {
                        cfList[fill[static_cast<std::size_t>(out[i].own)]++] = i;
                        if (out[i].nei >= 0) cfList[fill[static_cast<std::size_t>(out[i].nei)]++] = i;
                    }
                }
                struct Range {
                    const std::size_t *b, *e;
                    const std::size_t* begin() const { return b; }
                    const std::size_t* end() const { return e; }
                };
                const auto facesOf = [&](std::size_t c) {
                    return Range{cfList.data() + cfStart[c], cfList.data() + cfStart[c + 1]};
                };
                auto other = [&](std::size_t i, label c) { return out[i].own == c ? out[i].nei : out[i].own; };
                auto skewOf = [&](std::size_t k, label c, const D3& centre) {
                    if (out[k].nei < 0) return wallSkew(out[k].v, centre);
                    const label o = other(k, c);
                    const D3& co = cc[static_cast<std::size_t>(o)];
                    return out[k].own == c ? intSkew(out[k].v, fc[k], fa[k], centre, co)
                                           : intSkew(out[k].v, fc[k], fa[k], co, centre);
                };
                std::vector<label> into(static_cast<std::size_t>(nCellsOut), -1);
                std::vector<char> touched(static_cast<std::size_t>(nCellsOut), 0);
                std::size_t nMerge = 0;
                for (std::size_t i = 0; i < out.size(); ++i) {
                    if (out[i].nei >= 0 || out[i].patch < 6) continue;
                    const label c = out[i].own;
                    if (touched[static_cast<std::size_t>(c)]) continue;
                    const double si = wallSkew(out[i].v, cc[static_cast<std::size_t>(c)]);
                    if (si <= 4) continue;
                    const std::set<label> vi(out[i].v.begin(), out[i].v.end());
                    double best = si;
                    label bestN = -1;
                    for (std::size_t h : facesOf(static_cast<std::size_t>(c))) {
                        if (out[h].nei < 0) continue;
                        const label n = other(h, c);
                        if (touched[static_cast<std::size_t>(n)]) continue;
                        bool sharesPoint = false;
                        for (label q : out[h].v) sharesPoint = sharesPoint || vi.count(q);
                        if (!sharesPoint) continue;
                        // Faces of the merged cell, and its centre.
                        std::vector<std::pair<std::size_t, label>> fs;  // face, its old cell
                        for (label x : {c, n})
                            for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                                if (other(k, x) != (x == c ? n : c)) fs.emplace_back(k, x);
                        D3 est{0, 0, 0};
                        for (const auto& [k, x] : fs) est = add(est, fc[k]);
                        est = mul(1.0 / static_cast<double>(fs.size()), est);
                        double vol = 0;
                        D3 m{0, 0, 0};
                        for (const auto& [k, x] : fs) {
                            const double pv = (out[k].own == x ? 1.0 : -1.0) * dot(fa[k], sub(fc[k], est)) / 3.0;
                            vol += pv;
                            m = add(m, mul(pv, add(mul(0.75, fc[k]), mul(0.25, est))));
                        }
                        if (vol <= 0) continue;
                        m = mul(1.0 / vol, m);
                        const double sm = wallSkew(out[i].v, m);
                        if (sm >= best) continue;
                        bool ok = true;
                        for (const auto& [k, x] : fs) {
                            const double sign = out[k].own == x ? 1.0 : -1.0;
                            // With a margin: later point moves (layers) must
                            // not turn the merged cell inside out.
                            if (sign * dot(fa[k], sub(fc[k], m)) <=
                                0.1 * std::sqrt(dot(fa[k], fa[k])) * std::cbrt(vol)) {
                                ok = false;
                                break;
                            }
                            if (k == i) continue;
                            const double sNew = skewOf(k, x, m);
                            if (sNew > std::max(4.0, skewOf(k, x, cc[static_cast<std::size_t>(x)]))) {
                                ok = false;
                                break;
                            }
                        }
                        if (!ok) continue;
                        best = sm;
                        bestN = n;
                    }
                    if (bestN < 0) continue;
                    // Cells next to the pair keep their centres this pass.
                    for (label x : {c, bestN})
                        for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                            if (out[k].nei >= 0) touched[static_cast<std::size_t>(other(k, x))] = 1;
                    into[static_cast<std::size_t>(bestN)] = c;
                    ++nMerge;
                }
                if (nMerge == 0) break;
                std::vector<label> renum(static_cast<std::size_t>(nCellsOut), -1);
                label nNew = 0;
                for (label c = 0; c < nCellsOut; ++c)
                    if (into[static_cast<std::size_t>(c)] < 0) renum[static_cast<std::size_t>(c)] = nNew++;
                for (label c = 0; c < nCellsOut; ++c)
                    if (into[static_cast<std::size_t>(c)] >= 0)
                        renum[static_cast<std::size_t>(c)] =
                            renum[static_cast<std::size_t>(into[static_cast<std::size_t>(c)])];
                std::vector<OutFace> kept;
                for (OutFace& f : out) {
                    f.own = renum[static_cast<std::size_t>(f.own)];
                    if (f.nei >= 0) {
                        f.nei = renum[static_cast<std::size_t>(f.nei)];
                        if (f.nei == f.own) continue;  // between the merged pair
                        if (f.nei < f.own) {
                            std::swap(f.own, f.nei);
                            std::reverse(f.v.begin(), f.v.end());
                        }
                    }
                    kept.push_back(std::move(f));
                }
                out.swap(kept);
                fresh = false;
                std::vector<char> cut2(static_cast<std::size_t>(nNew), 0);
                std::vector<double> ref2(static_cast<std::size_t>(nNew), 0.0);
                for (label c = 0; c < nCellsOut; ++c) {
                    const auto r = static_cast<std::size_t>(renum[static_cast<std::size_t>(c)]);
                    cut2[r] = cut2[r] || isCut[static_cast<std::size_t>(c)];
                    ref2[r] = std::max(ref2[r], refVol[static_cast<std::size_t>(c)]);
                }
                isCut.swap(cut2);
                refVol.swap(ref2);
                nCellsOut = nNew;
                stats.skewMerged += nMerge;
            }
        }
    }
    stage("skew join and merge");
    std::sort(out.begin(), out.end(), [](const OutFace& p, const OutFace& q) {
        const bool pi = p.nei >= 0, qi = q.nei >= 0;
        if (pi != qi) return pi;
        if (pi) return std::tie(p.own, p.nei) < std::tie(q.own, q.nei);
        return std::tie(p.patch, p.own) < std::tie(q.patch, q.own);
    });
    PolyMesh m;
    m.nCells = nCellsOut;
    std::vector<label> pointNew(points.size(), -1);
    m.faceOffsets.push_back(0);
    for (const OutFace& f : out) {
        for (label p : f.v) {
            label& np = pointNew[static_cast<std::size_t>(p)];
            if (np < 0) {
                np = static_cast<label>(m.points.size());
                const D3& x = points[static_cast<std::size_t>(p)];
                m.points.push_back(
                    Vec3{static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])});
            }
            m.faceVertices.push_back(np);
        }
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(f.own);
        if (f.nei >= 0) m.neighbour.push_back(f.nei);
    }
    label start = static_cast<label>(m.neighbour.size());
    for (std::size_t p = 0; p < patchNames.size(); ++p) {
        Patch pp;
        pp.name = patchNames[p];
        pp.type = patchTypes[p];
        pp.start = start;
        for (const OutFace& f : out)
            if (f.nei < 0 && f.patch == static_cast<label>(p)) ++pp.size;
        start += pp.size;
        m.patches.push_back(pp);
    }
    cellSize.resize(refVol.size());
    for (std::size_t c = 0; c < refVol.size(); ++c) cellSize[c] = std::cbrt(refVol[c]);
    return m;
}

// Barycentric weights of point q (in the plane of abc) in triangle abc.
std::array<double, 3> barycentric(const D3& q, const D3& a, const D3& b, const D3& c) {
    const D3 v0 = sub(b, a), v1 = sub(c, a), v2 = sub(q, a);
    const double d00 = dot(v0, v0), d01 = dot(v0, v1), d11 = dot(v1, v1);
    const double d20 = dot(v2, v0), d21 = dot(v2, v1);
    const double den = d00 * d11 - d01 * d01;
    if (den <= 0) return {1, 0, 0};
    const double v = (d11 * d20 - d01 * d21) / den, w = (d00 * d21 - d01 * d20) / den;
    return {1 - v - w, v, w};
}

// Moves the layered triangles to the offset surface (layers grown from the
// surface, docs/meshing.md). The side of each triangle that is fluid comes
// from the cubes kept by the flood fill: per consistently oriented
// component of the triangulation, the majority of its triangles decides;
// components with no clear side (baffles) get no layers. The thickness is
// that of the layer stack on the cube size at the surface.
void offsetTriangles(const mesher::Octree& tree, const std::vector<char>& keep, const std::vector<char>& layeredPatch,
                     const mesher::LayerSettings& ls, const mesher::OffsetSettings& os, std::vector<Triangle>& tris) {
    const std::size_t nTris = tris.size();
    std::map<D3, int> index;
    std::vector<D3> points;
    std::vector<std::array<int, 3>> tv(nTris);
    for (std::size_t t = 0; t < nTris; ++t)
        for (int k = 0; k < 3; ++k) {
            const auto it = index.emplace(tris[t].p[k], static_cast<int>(points.size()));
            if (it.second) points.push_back(tris[t].p[k]);
            tv[t][static_cast<std::size_t>(k)] = it.first->second;
        }
    // Components joined across manifold edges that both triangles walk in
    // opposite directions.
    std::vector<int> parent(nTris);
    for (std::size_t t = 0; t < nTris; ++t) parent[t] = static_cast<int>(t);
    std::function<int(int)> root = [&](int x) {
        while (parent[static_cast<std::size_t>(x)] != x)
            x = parent[static_cast<std::size_t>(x)] =
                parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
        return x;
    };
    std::map<std::pair<int, int>, std::vector<std::size_t>> edges;  // directed edge -> triangles
    for (std::size_t t = 0; t < nTris; ++t)
        for (int k = 0; k < 3; ++k)
            edges[{tv[t][static_cast<std::size_t>(k)], tv[t][static_cast<std::size_t>((k + 1) % 3)]}].push_back(t);
    for (const auto& [e, ts] : edges) {
        if (ts.size() != 1 || e.first > e.second) continue;
        const auto it = edges.find({e.second, e.first});
        if (it == edges.end() || it->second.size() != 1) continue;
        parent[static_cast<std::size_t>(root(static_cast<int>(ts[0])))] = root(static_cast<int>(it->second[0]));
    }
    // Votes: +1 where the normal points into kept cubes, or reaches them
    // sooner than the other side does (thin closed parts).
    auto stepsToKept = [&](const D3& c, const D3& n, double h) -> int {
        for (int step = 1; step <= 8; ++step) {
            const long l = tree.findLeaf(add(c, mul(0.5 * h * step, n)));
            if (l < 0) return 99;  // left the domain
            if (keep[static_cast<std::size_t>(l)]) return step;
        }
        return 99;
    };
    std::vector<double> hTri(nTris, 0.0);
    std::map<int, long> vote;
    // The domain box: a triangle whose centre lies outside it (a surface
    // running through the domain's sides, as a 2-D wing through a slab) is
    // sampled at its point closest to the centre pulled into the box.
    D3 dLo{1e300, 1e300, 1e300}, dHi{-1e300, -1e300, -1e300};
    for (std::size_t l = 0; l < tree.size(); ++l) {
        const D3 a = tree.lower(l), b = tree.upper(l);
        for (int k = 0; k < 3; ++k) {
            dLo[k] = std::min(dLo[k], a[k]);
            dHi[k] = std::max(dHi[k], b[k]);
        }
    }
    for (std::size_t t = 0; t < nTris; ++t) {
        const Triangle& tr = tris[t];
        D3 c = mul(1.0 / 3.0, add(tr.p[0], add(tr.p[1], tr.p[2])));
        long l = tree.findLeaf(c);
        if (l < 0) {
            D3 in;
            for (int k = 0; k < 3; ++k) {
                const double m = 1e-9 * (dHi[k] - dLo[k]);
                in[k] = std::clamp(c[k], dLo[k] + m, dHi[k] - m);
            }
            c = closestOnTriangle(in, tr.p[0], tr.p[1], tr.p[2]);
            l = tree.findLeaf(c);
        }
        if (l < 0) continue;
        hTri[t] = tree.cellSize(tree.leaves()[static_cast<std::size_t>(l)].level);
        if (!layeredPatch[static_cast<std::size_t>(tr.patch)]) continue;
        const int plus = stepsToKept(c, tr.normal, hTri[t]), minus = stepsToKept(c, mul(-1.0, tr.normal), hTri[t]);
        vote[root(static_cast<int>(t))] += (plus < minus) - (minus < plus);
    }
    // Thickness of the layer stack on the local cube size.
    const int N = ls.nLayers;
    double geo = 0;
    for (int k = 1; k <= N; ++k) geo += std::pow(ls.expansionRatio, k - 1);
    const double totalRel = ls.finalLayerThickness / std::pow(ls.expansionRatio, N - 1) * geo;
    std::vector<double> thickness(points.size(), std::numeric_limits<double>::max());
    std::vector<char> layered(nTris, 0);
    std::vector<std::array<int, 3>> oriented = tv;
    std::size_t nFlipped = 0, nNoSide = 0;
    for (std::size_t t = 0; t < nTris; ++t) {
        if (!layeredPatch[static_cast<std::size_t>(tris[t].patch)] || hTri[t] <= 0) continue;
        const long v = vote[root(static_cast<int>(t))];
        if (v == 0) {
            ++nNoSide;
            continue;
        }
        layered[t] = 1;
        if (v < 0) {
            std::swap(oriented[t][1], oriented[t][2]);
            ++nFlipped;
        }
        for (int q : tv[t])
            thickness[static_cast<std::size_t>(q)] =
                std::min(thickness[static_cast<std::size_t>(q)], totalRel * hTri[t]);
    }
    for (double& x : thickness)
        if (x == std::numeric_limits<double>::max()) x = 0;
    mesher::OffsetStats st;
    mesher::OffsetSettings osBox = os;
    osBox.domainLo = dLo;
    osBox.domainHi = dHi;
    const std::vector<D3> moved = mesher::offsetSurface(points, oriented, layered, thickness, osBox, st);
    for (std::size_t t = 0; t < nTris; ++t) {
        Triangle& tr = tris[t];
        for (int k = 0; k < 3; ++k) tr.p[k] = moved[static_cast<std::size_t>(tv[t][static_cast<std::size_t>(k)])];
        for (int q = 0; q < 3; ++q) {
            tr.lo[q] = std::min({tr.p[0][q], tr.p[1][q], tr.p[2][q]});
            tr.hi[q] = std::max({tr.p[0][q], tr.p[1][q], tr.p[2][q]});
        }
        D3 n = cross(sub(tr.p[1], tr.p[0]), sub(tr.p[2], tr.p[0]));
        const double mag = std::sqrt(dot(n, n));
        tr.normal = mag > 0 ? mul(1.0 / mag, n) : D3{0, 0, 0};
    }
    std::cout << "Offset surface: " << st.layeredVertices << " layered vertices, " << st.stopped << " stopped, "
              << st.gapLimited << " limited by gaps, " << st.flipPasses << " unfold passes";
    if (nFlipped) std::cout << ", " << nFlipped << " triangles facing away from the fluid";
    if (nNoSide) std::cout << ", " << nNoSide << " triangles with fluid on both or no sides left without layers";
    std::cout << "\n";
}

// Where each wall point of the layered patches lies on the real surface:
// the closest point on the offset triangles, mapped by its barycentric
// weights onto the same triangle of the real surface. NaN elsewhere.
std::vector<std::array<double, 3>> wallOnSurface(const PolyMesh& mesh, const std::vector<char>& layered,
                                                 const std::vector<Triangle>& tris, TriangleGrid& grid,
                                                 const std::vector<Triangle>& tris0,
                                                 const std::vector<double>& cellSize) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::array<double, 3>> bottom(static_cast<std::size_t>(mesh.nPoints()), D3{nan, nan, nan});
    std::vector<int> hits;
    std::size_t missed = 0;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        if (!layered[p]) continue;
        for (label i = 0; i < mesh.patches[p].size; ++i) {
            const label f = mesh.patches[p].start + i;
            const double h = cellSize[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const auto q = static_cast<std::size_t>(v[k]);
                if (std::isfinite(bottom[q][0])) continue;
                const D3 x{static_cast<double>(mesh.points[q].x), static_cast<double>(mesh.points[q].y),
                           static_cast<double>(mesh.points[q].z)};
                double best = std::numeric_limits<double>::max();
                D3 b{nan, nan, nan};
                for (double r : {1e-3, 0.05, 0.3}) {
                    const D3 e{r * h, r * h, r * h};
                    grid.query(sub(x, e), add(x, e), hits);
                    for (int t : hits) {
                        const Triangle& tr = tris[static_cast<std::size_t>(t)];
                        const D3 c = closestOnTriangle(x, tr.p[0], tr.p[1], tr.p[2]);
                        const double d2 = dot(sub(c, x), sub(c, x));
                        if (d2 >= best) continue;
                        best = d2;
                        const std::array<double, 3> w = barycentric(c, tr.p[0], tr.p[1], tr.p[2]);
                        const Triangle& t0 = tris0[static_cast<std::size_t>(t)];
                        b = add(mul(w[0], t0.p[0]), add(mul(w[1], t0.p[1]), mul(w[2], t0.p[2])));
                    }
                    if (!hits.empty()) break;
                }
                if (!std::isfinite(b[0])) ++missed;
                bottom[q] = b;
            }
        }
    }
    if (missed) std::cout << "Layers: " << missed << " wall points far from the offset surface keep their place\n";
    return bottom;
}

// Skewed wall faces of the finished mesh (after layers, whose point moves
// skew faces next to them): a cell with a wall face of checkMesh boundary
// skewness above 4 merges with the neighbour cell, sharing a point with the
// face, that brings the centre over the face, when every face of the merged
// cell keeps a positive pyramid and no face gets more skewed than it was or
// than checkMesh allows. Geometry as OpenFOAM computes it. Returns the
// merges made.
std::size_t mergeSkewedWallCells(PolyMesh& m, label firstWallPatch) {
    std::size_t total = 0;
    for (int pass = 0; pass < 4; ++pass) {
        const auto nF = static_cast<std::size_t>(m.nFaces());
        const auto nC = static_cast<std::size_t>(m.nCells);
        const std::size_t nInt = m.neighbour.size();
        std::vector<D3> P(m.points.size());
        for (std::size_t i = 0; i < P.size(); ++i)
            P[i] = {static_cast<double>(m.points[i].x), static_cast<double>(m.points[i].y),
                    static_cast<double>(m.points[i].z)};
        auto pts = [&](std::size_t f) {
            const label* v = m.face(static_cast<label>(f));
            return std::vector<label>(v, v + m.faceSize(static_cast<label>(f)));
        };
        // Geometry computed when first needed (most of the mesh is not).
        std::vector<D3> fcv(nF), fav(nF);
        std::vector<char> fDone(nF, 0);
        auto geom = [&](std::size_t f) {
            if (fDone[f]) return;
            fDone[f] = 1;
            const std::vector<label> v = pts(f);
            if (v.size() == 3) {
                fcv[f] = mul(1.0 / 3.0, add(add(P[static_cast<std::size_t>(v[0])], P[static_cast<std::size_t>(v[1])]),
                                            P[static_cast<std::size_t>(v[2])]));
                fav[f] = mul(0.5, cross(sub(P[static_cast<std::size_t>(v[1])], P[static_cast<std::size_t>(v[0])]),
                                        sub(P[static_cast<std::size_t>(v[2])], P[static_cast<std::size_t>(v[0])])));
                return;
            }
            D3 pc{0, 0, 0};
            for (label q : v) pc = add(pc, P[static_cast<std::size_t>(q)]);
            pc = mul(1.0 / static_cast<double>(v.size()), pc);
            D3 sumN{0, 0, 0}, sumNc{0, 0, 0};
            double sumA = 0;
            for (std::size_t k = 0; k < v.size(); ++k) {
                const D3& a = P[static_cast<std::size_t>(v[k])];
                const D3& b = P[static_cast<std::size_t>(v[(k + 1) % v.size()])];
                const D3 c = add(add(a, b), pc);
                const D3 n = cross(sub(b, a), sub(pc, a));
                const double an = std::sqrt(dot(n, n));
                sumN = add(sumN, n);
                sumA += an;
                sumNc = add(sumNc, mul(an, c));
            }
            fcv[f] = sumA < 1e-300 ? pc : mul(1.0 / (3.0 * sumA), sumNc);
            fav[f] = mul(0.5, sumN);
        };
        auto FC = [&](std::size_t f) -> const D3& {
            geom(f);
            return fcv[f];
        };
        auto FA = [&](std::size_t f) -> const D3& {
            geom(f);
            return fav[f];
        };
        // Faces of each cell (compressed rows).
        std::vector<std::size_t> cfStart(nC + 1, 0), cfList(nF + nInt);
        for (std::size_t f = 0; f < nF; ++f) {
            ++cfStart[static_cast<std::size_t>(m.owner[f]) + 1];
            if (f < nInt) ++cfStart[static_cast<std::size_t>(m.neighbour[f]) + 1];
        }
        for (std::size_t c = 0; c < nC; ++c) cfStart[c + 1] += cfStart[c];
        {
            std::vector<std::size_t> fill(cfStart.begin(), cfStart.end() - 1);
            for (std::size_t f = 0; f < nF; ++f) {
                cfList[fill[static_cast<std::size_t>(m.owner[f])]++] = f;
                if (f < nInt) cfList[fill[static_cast<std::size_t>(m.neighbour[f])]++] = f;
            }
        }
        struct Range {
            const std::size_t *b, *e;
            const std::size_t* begin() const { return b; }
            const std::size_t* end() const { return e; }
        };
        auto facesOf = [&](std::size_t c) { return Range{cfList.data() + cfStart[c], cfList.data() + cfStart[c + 1]}; };
        auto own = [&](std::size_t f) { return m.owner[f]; };
        auto other = [&](std::size_t f, label c) { return m.owner[f] == c ? m.neighbour[f] : m.owner[f]; };
        // Centre and volume of the cell made of faces fs (face, its side).
        auto centreOf = [&](const std::vector<std::pair<std::size_t, label>>& fs, D3& centre, double& vol) {
            D3 est{0, 0, 0};
            for (const auto& [k, x] : fs) est = add(est, FC(k));
            est = mul(1.0 / static_cast<double>(fs.size()), est);
            vol = 0;
            D3 mm{0, 0, 0};
            for (const auto& [k, x] : fs) {
                const double pv = (own(k) == x ? 1.0 : -1.0) * dot(FA(k), sub(FC(k), est)) / 3.0;
                vol += pv;
                mm = add(mm, mul(pv, add(mul(0.75, FC(k)), mul(0.25, est))));
            }
            centre = std::abs(vol) > 1e-300 ? mul(1.0 / vol, mm) : est;
        };
        std::vector<D3> ccv(nC);
        std::vector<char> cDone(nC, 0);
        auto CC = [&](std::size_t c) -> const D3& {
            if (!cDone[c]) {
                cDone[c] = 1;
                std::vector<std::pair<std::size_t, label>> fs;
                for (std::size_t k : facesOf(c)) fs.emplace_back(k, static_cast<label>(c));
                double v;
                centreOf(fs, ccv[c], v);
            }
            return ccv[c];
        };
        auto skewNorm = [&](std::size_t f, const D3& sv, double fd) {
            const double msv = std::sqrt(dot(sv, sv));
            const D3 svh = mul(1.0 / (msv + 1e-300), sv);
            for (label q : pts(f)) fd = std::max(fd, std::abs(dot(svh, sub(P[static_cast<std::size_t>(q)], FC(f)))));
            return msv / fd;
        };
        auto wallSkew = [&](std::size_t f, const D3& centre) {
            const double ma = std::sqrt(dot(FA(f), FA(f)));
            if (ma <= 0) return 1e300;
            const D3 n = mul(1.0 / ma, FA(f)), cpf = sub(FC(f), centre);
            const D3 d = mul(dot(n, cpf), n);
            return skewNorm(f, sub(cpf, d), 0.4 * std::sqrt(dot(d, d)) + 1e-300);
        };
        auto intSkew = [&](std::size_t f, const D3& co, const D3& cn) {
            const D3 d = sub(cn, co), cpf = sub(FC(f), co);
            const double ad = dot(FA(f), d);
            if (std::abs(ad) <= 0) return 1e300;
            return skewNorm(f, sub(cpf, mul(dot(FA(f), cpf) / ad, d)), 0.2 * std::sqrt(dot(d, d)) + 1e-300);
        };
        auto skewOf = [&](std::size_t k, label c, const D3& centre) {
            if (k >= nInt) return wallSkew(k, centre);
            const D3& co = CC(static_cast<std::size_t>(other(k, c)));
            return own(k) == c ? intSkew(k, centre, co) : intSkew(k, co, centre);
        };
        std::vector<label> into(nC, -1);
        std::vector<char> touched(nC, 0);
        std::size_t nMerge = 0;
        label wallStart = m.nFaces();
        for (std::size_t p = static_cast<std::size_t>(firstWallPatch); p < m.patches.size(); ++p)
            wallStart = std::min(wallStart, m.patches[p].start);
        // First, a skewed wall face joins an adjacent wall face of its cell
        // (normals within 70 degrees) when the joined face has a positive
        // pyramid and a lower skewness.
        std::vector<char> goneFace(nF, 0);
        struct Joined {
            std::vector<label> v;
            label own, patch;
        };
        std::vector<Joined> joinedFaces;
        {
            struct V {
                std::vector<label> v;
            };
            std::vector<V> two(2);
            for (std::size_t i = static_cast<std::size_t>(wallStart); i < nF; ++i) {
                const label c = own(i);
                if (touched[static_cast<std::size_t>(c)] || goneFace[i]) continue;
                const D3& centre = CC(static_cast<std::size_t>(c));
                const double si = wallSkew(i, centre);
                if (si <= 4) continue;
                const double mi = std::sqrt(dot(FA(i), FA(i)));
                double best = si;
                std::size_t bestJ = nF;
                std::vector<label> bestV;
                for (std::size_t j : facesOf(static_cast<std::size_t>(c))) {
                    if (j == i || j < static_cast<std::size_t>(wallStart) || goneFace[j]) continue;
                    const double mj = std::sqrt(dot(FA(j), FA(j)));
                    if (dot(FA(i), FA(j)) < std::cos(70.0 * M_PI / 180.0) * mi * mj) continue;
                    two[0].v = pts(i);
                    two[1].v = pts(j);
                    std::vector<label> jv;
                    if (!joinFaces(two, std::vector<std::size_t>{0, 1}, jv)) continue;
                    // Geometry of the joined face (OpenFOAM's decomposition).
                    D3 pc{0, 0, 0};
                    for (label q : jv) pc = add(pc, P[static_cast<std::size_t>(q)]);
                    pc = mul(1.0 / static_cast<double>(jv.size()), pc);
                    D3 sumN{0, 0, 0}, sumNc{0, 0, 0};
                    double sumA = 0;
                    bool flat = true;
                    std::vector<D3> tn;
                    for (std::size_t k = 0; k < jv.size(); ++k) {
                        const D3& a = P[static_cast<std::size_t>(jv[k])];
                        const D3& b = P[static_cast<std::size_t>(jv[(k + 1) % jv.size()])];
                        const D3 n = cross(sub(b, a), sub(pc, a));
                        const double an = std::sqrt(dot(n, n));
                        sumN = add(sumN, n);
                        sumA += an;
                        sumNc = add(sumNc, mul(an, add(add(a, b), pc)));
                        tn.push_back(n);
                    }
                    const D3 jc = mul(1.0 / (3.0 * sumA), sumNc), ja = mul(0.5, sumN);
                    // Every triangle of the fan faces the same way.
                    for (const D3& n : tn) flat = flat && dot(n, sumN) > 0;
                    if (!flat) continue;
                    const double mja = std::sqrt(dot(ja, ja));
                    if (dot(ja, sub(jc, centre)) <= 1e-3 * mja * std::cbrt(mja * std::sqrt(mja))) continue;
                    // Skewness of the joined face.
                    const D3 n = mul(1.0 / mja, ja), cpf = sub(jc, centre);
                    const D3 d = mul(dot(n, cpf), n), sv = sub(cpf, d);
                    const double msv = std::sqrt(dot(sv, sv));
                    const D3 svh = mul(1.0 / (msv + 1e-300), sv);
                    double fd = 0.4 * std::sqrt(dot(d, d)) + 1e-300;
                    for (label q : jv) fd = std::max(fd, std::abs(dot(svh, sub(P[static_cast<std::size_t>(q)], jc))));
                    const double sj = msv / fd;
                    if (sj < best && sj <= std::max(4.0, wallSkew(j, centre))) {
                        best = sj;
                        bestJ = j;
                        bestV = std::move(jv);
                    }
                }
                if (bestJ == nF) continue;
                const double mj = std::sqrt(dot(FA(bestJ), FA(bestJ)));
                joinedFaces.push_back({std::move(bestV), c, m.whichPatch(static_cast<label>(mj >= mi ? bestJ : i))});
                goneFace[i] = goneFace[bestJ] = 1;
                touched[static_cast<std::size_t>(c)] = 1;
                for (std::size_t k : facesOf(static_cast<std::size_t>(c)))
                    if (k < nInt) touched[static_cast<std::size_t>(other(k, c))] = 1;
                ++nMerge;
            }
        }
        for (std::size_t i = static_cast<std::size_t>(wallStart); i < nF; ++i) {
            const label c = own(i);
            if (touched[static_cast<std::size_t>(c)]) continue;
            const double si = wallSkew(i, CC(static_cast<std::size_t>(c)));
            if (si <= 4) continue;
            const std::vector<label> vi = pts(i);
            double best = si;
            std::vector<label> bestG;
            // The merged cell of group g (c first) if it is valid: the skew
            // of face i from its centre, else infinity.
            auto tryGroup = [&](const std::vector<label>& g) {
                auto inG = [&](label x) { return std::find(g.begin(), g.end(), x) != g.end(); };
                std::vector<std::pair<std::size_t, label>> fs;
                for (label x : g)
                    for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                        if (k >= nInt || !inG(other(k, x))) fs.emplace_back(k, x);
                D3 mc;
                double vol;
                centreOf(fs, mc, vol);
                if (vol <= 0) return 1e300;
                const double sm = wallSkew(i, mc);
                if (sm >= best) return 1e300;
                for (const auto& [k, x] : fs) {
                    const double sign = own(k) == x ? 1.0 : -1.0;
                    if (sign * dot(FA(k), sub(FC(k), mc)) <= 1e-3 * std::sqrt(dot(FA(k), FA(k))) * std::cbrt(vol))
                        return 1e300;
                    if (k == i) continue;
                    const double s1 = skewOf(k, x, mc), s0 = skewOf(k, x, CC(static_cast<std::size_t>(x)));
                    if (s1 > std::max(4.0, s0)) return 1e300;
                }
                return sm;
            };
            // Neighbours sharing a point with the face.
            std::vector<label> cand;
            for (std::size_t h : facesOf(static_cast<std::size_t>(c))) {
                if (h >= nInt) continue;
                const label n = other(h, c);
                if (touched[static_cast<std::size_t>(n)] || std::find(cand.begin(), cand.end(), n) != cand.end())
                    continue;
                bool sharesPoint = false;
                for (label q : pts(h)) sharesPoint = sharesPoint || std::find(vi.begin(), vi.end(), q) != vi.end();
                if (sharesPoint) cand.push_back(n);
            }
            for (label n : cand) {
                const double sm = tryGroup({c, n});
                if (sm < best) {
                    best = sm;
                    bestG = {c, n};
                }
            }
            // Where one neighbour is not enough (the merged cell would be
            // concave), two.
            if (bestG.empty())
                for (std::size_t x = 0; x < cand.size(); ++x)
                    for (std::size_t y = x + 1; y < cand.size(); ++y) {
                        const double sm = tryGroup({c, cand[x], cand[y]});
                        if (sm < best) {
                            best = sm;
                            bestG = {c, cand[x], cand[y]};
                        }
                    }
            if (bestG.empty()) continue;
            for (label x : bestG)
                for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                    if (k < nInt) touched[static_cast<std::size_t>(other(k, x))] = 1;
            for (label x : bestG) touched[static_cast<std::size_t>(x)] = 1;
            for (std::size_t k = 1; k < bestG.size(); ++k) into[static_cast<std::size_t>(bestG[k])] = c;
            ++nMerge;
        }
        if (nMerge == 0) break;
        total += nMerge;
        // The merged mesh: cells renumbered, faces between a merged pair
        // gone, internal faces in upper-triangular order, unused points
        // dropped.
        std::vector<label> renum(nC, -1);
        label nNew = 0;
        for (std::size_t c = 0; c < nC; ++c)
            if (into[c] < 0) renum[c] = nNew++;
        for (std::size_t c = 0; c < nC; ++c)
            if (into[c] >= 0) renum[c] = renum[static_cast<std::size_t>(into[c])];
        // Faces by reference: src >= 0 a face of m (rev: reversed), else
        // joined face -1 - src.
        struct F {
            long src;
            label own, nei, patch;
            bool rev;
        };
        std::vector<F> faces;
        faces.reserve(nF);
        for (std::size_t j = 0; j < joinedFaces.size(); ++j)
            faces.push_back({-1 - static_cast<long>(j), renum[static_cast<std::size_t>(joinedFaces[j].own)], -1,
                             joinedFaces[j].patch, false});
        std::vector<label> patchOfFace(nF - nInt, -1);
        for (std::size_t p = 0; p < m.patches.size(); ++p)
            for (label i = 0; i < m.patches[p].size; ++i)
                patchOfFace[static_cast<std::size_t>(m.patches[p].start + i) - nInt] = static_cast<label>(p);
        for (std::size_t f = 0; f < nF; ++f) {
            if (goneFace[f]) continue;
            F g{static_cast<long>(f), renum[static_cast<std::size_t>(m.owner[f])], -1, -1, false};
            if (f < nInt) {
                g.nei = renum[static_cast<std::size_t>(m.neighbour[f])];
                if (g.nei == g.own) continue;
                if (g.nei < g.own) {
                    std::swap(g.own, g.nei);
                    g.rev = true;
                }
            } else {
                g.patch = patchOfFace[f - nInt];
            }
            faces.push_back(g);
        }
        std::stable_sort(faces.begin(), faces.end(), [](const F& a, const F& b) {
            const bool ai = a.nei >= 0, bi = b.nei >= 0;
            if (ai != bi) return ai;
            if (ai) return std::tie(a.own, a.nei) < std::tie(b.own, b.nei);
            return std::tie(a.patch, a.own) < std::tie(b.patch, b.own);
        });
        PolyMesh r;
        r.nCells = nNew;
        std::vector<label> pointNew(m.points.size(), -1);
        r.faceOffsets.reserve(faces.size() + 1);
        r.faceVertices.reserve(m.faceVertices.size());
        r.owner.reserve(faces.size());
        r.neighbour.reserve(nInt);
        r.faceOffsets.push_back(0);
        std::vector<label> v;
        for (const F& f : faces) {
            if (f.src >= 0) {
                const label* x = m.face(static_cast<label>(f.src));
                v.assign(x, x + m.faceSize(static_cast<label>(f.src)));
                if (f.rev) std::reverse(v.begin(), v.end());
            } else {
                v = joinedFaces[static_cast<std::size_t>(-1 - f.src)].v;
            }
            for (label q : v) {
                label& np = pointNew[static_cast<std::size_t>(q)];
                if (np < 0) {
                    np = static_cast<label>(r.points.size());
                    r.points.push_back(m.points[static_cast<std::size_t>(q)]);
                }
                r.faceVertices.push_back(np);
            }
            r.faceOffsets.push_back(static_cast<label>(r.faceVertices.size()));
            r.owner.push_back(f.own);
            if (f.nei >= 0) r.neighbour.push_back(f.nei);
        }
        std::vector<label> patchSize(m.patches.size(), 0);
        for (const F& f : faces)
            if (f.nei < 0) ++patchSize[static_cast<std::size_t>(f.patch)];
        label start = static_cast<label>(r.neighbour.size());
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            Patch pp = m.patches[p];
            pp.start = start;
            pp.size = patchSize[p];
            start += pp.size;
            r.patches.push_back(pp);
        }
        r.validate();
        m = std::move(r);
    }
    return total;
}

}  // namespace

PolyMesh buildPolyHexcoreMesh(const std::string& caseDir, const io::Dictionary& dict,
                              const std::map<std::string, SurfaceOverride>* surfaces) {
    {
        const fs::path root(caseDir);
        // Geometry.
        std::vector<Triangle> tris;
        std::vector<std::string> patchNames = {"xMin", "xMax", "yMin", "yMax", "zMin", "zMax"};
        std::vector<std::string> patchTypes(6, "patch");
        // domain { patches { zMin { name ground; type wall; } } } names and
        // types the sides of the box.
        if (const io::Dictionary* dp = dict.subDict("domain").findDict("patches"))
            for (std::size_t k = 0; k < 6; ++k)
                if (const io::Dictionary* side = dp->findDict(patchNames[k])) {
                    const std::string n = side->getOrDefault<std::string>("name", patchNames[k]);
                    patchTypes[k] = side->getOrDefault<std::string>("type", patchTypes[k]);
                    patchNames[k] = n;
                }
        std::map<std::string, RefinementBox> boxes;
        std::map<std::string, std::pair<std::size_t, std::size_t>> surfaceTris;  // name -> range
        const io::Dictionary& geom = dict.subDict("geometry");
        const io::Dictionary& refinement = dict.subDict("refinement");
        const io::Dictionary* surfLevels = refinement.findDict("surfaces");
        const double featureAngle = refinement.getOrDefault<double>("resolveFeatureAngle", 30.0);
        for (const io::Entry* e : geom.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            const std::string type = g.get<std::string>("type");
            const std::string name = g.getOrDefault<std::string>("name", e->keyword());
            const io::Dictionary* sl = findMatching(surfLevels, name);
            std::array<int, 2> level{0, 0};
            if (sl) level = readLevel(*sl, "refinement surfaces " + name);
            TriSurfaceData s;
            if (isAnalytic(type)) {
                // Analytic shapes are walls when listed under refinement
                // surfaces (as in snappyHexMesh); otherwise a box is a
                // refinement region and the rest serve collections.
                if (!sl) {
                    if (type == "searchableBox" || type == "box")
                        boxes[name] = {getPoint(g, "min"), getPoint(g, "max"), -1};
                    continue;
                }
                double h0 = 0;
                const io::Dictionary& dom = dict.subDict("domain");
                try {
                    h0 = dom.get<double>("cellSize");
                } catch (const std::exception&) {
                    const std::vector<double> v = dom.get<std::vector<double>>("cellSize");
                    h0 = *std::min_element(v.begin(), v.end());
                }
                const double edge = h0 / std::pow(2.0, std::max(level[1], 0)) / 3.0;
                s = analyticSurface(geom, g, e->keyword(), edge);
            } else if (surfaces && surfaces->count(e->keyword())) {
                s = surfaces->at(e->keyword()).surface;
            } else {
                if (type != "triSurfaceMesh") io::refuse(kTool, "geometry type " + type);
                // `file` names the surface file (snappyHexMesh), else the keyword.
                fs::path file = root / "constant" / "triSurface" / g.getOrDefault<std::string>("file", e->keyword());
                std::error_code ec;
                if (!fs::exists(file, ec) && fs::exists(fs::path(file.string() + ".gz"), ec))
                    file = fs::path(file.string() + ".gz");
                const std::string raw = io::readFileContents(file.string());
                std::string ext = file.extension().string();
                if (ext == ".gz") ext = fs::path(file.stem()).extension().string();
                for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
                s = ext == ".obj" ? readObjSurface(raw, e->keyword(), kTool) : readStlSurface(raw, e->keyword(), kTool);
            }
            const std::size_t nRegions = std::max<std::size_t>(1, s.regionNames.size());
            std::vector<int> regionPatch(nRegions);
            std::vector<std::array<int, 2>> regionLevel(nRegions, level);
            for (std::size_t r = 0; r < nRegions; ++r) {
                const std::string rn = r < s.regionNames.size() && !s.regionNames[r].empty()
                                           ? s.regionNames[r]
                                           : "patch" + std::to_string(r);
                regionPatch[r] = static_cast<int>(patchNames.size());
                // geometry regions { <region> { name <patch>; } } renames a
                // region's patch, as in snappyHexMesh.
                std::string pn = nRegions == 1 ? name : name + "_" + rn;
                if (const io::Dictionary* gr = g.findDict("regions"))
                    if (const io::Dictionary* r1 = gr->findDict(rn)) pn = r1->getOrDefault<std::string>("name", pn);
                patchNames.push_back(pn);
                {
                    const auto ov = surfaces ? surfaces->find(e->keyword()) : decltype(surfaces->end()){};
                    const bool typed = surfaces && ov != surfaces->end() && r < ov->second.types.size();
                    patchTypes.push_back(typed ? ov->second.types[r] : "wall");
                }
                if (sl)
                    if (const io::Dictionary* rd = sl->findDict("regions"))
                        if (const io::Dictionary* rr = findMatching(rd, rn))
                            regionLevel[r] = readLevel(*rr, "refinement surfaces " + name + " regions " + rn);
            }
            const std::size_t first = tris.size();
            for (std::size_t f = 0; f < s.faces.size(); ++f) {
                Triangle t;
                for (int k = 0; k < 3; ++k) {
                    const auto& p = s.points[static_cast<std::size_t>(s.faces[f][static_cast<std::size_t>(k)])];
                    t.p[k] = {p[0], p[1], p[2]};
                }
                for (int q = 0; q < 3; ++q) {
                    t.lo[q] = std::min({t.p[0][q], t.p[1][q], t.p[2][q]});
                    t.hi[q] = std::max({t.p[0][q], t.p[1][q], t.p[2][q]});
                }
                D3 n = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                const double mag = std::sqrt(dot(n, n));
                t.normal = mag > 0 ? mul(1.0 / mag, n) : D3{0, 0, 0};
                const std::size_t r = f < s.region.size() ? static_cast<std::size_t>(s.region[f]) : 0;
                t.patch = regionPatch[std::min(r, nRegions - 1)];
                t.minLevel = regionLevel[std::min(r, nRegions - 1)][0];
                t.maxLevel = regionLevel[std::min(r, nRegions - 1)][1];
                tris.push_back(t);
            }
            surfaceTris[name] = {first, tris.size()};
            std::cout << "Surface " << name << ": " << s.faces.size() << " triangles, " << nRegions << " region(s)\n";
        }
        // Thin sheets: triangles with a coincident reversed duplicate.
        std::vector<char> sheetPatchFlag(patchNames.size(), 0);
        {
            std::map<std::array<D3, 3>, std::vector<int>> byCorners;
            for (std::size_t t = 0; t < tris.size(); ++t) {
                std::array<D3, 3> k{tris[t].p[0], tris[t].p[1], tris[t].p[2]};
                std::sort(k.begin(), k.end());
                byCorners[k].push_back(static_cast<int>(t));
            }
            std::size_t nSheet = 0;
            for (const auto& [k, ts] : byCorners) {
                (void)k;
                if (ts.size() != 2) continue;
                Triangle& a = tris[static_cast<std::size_t>(ts[0])];
                Triangle& b = tris[static_cast<std::size_t>(ts[1])];
                if (dot(a.normal, b.normal) >= 0) continue;
                a.twin = ts[1];
                b.twin = ts[0];
                sheetPatchFlag[static_cast<std::size_t>(a.patch)] = 1;
                sheetPatchFlag[static_cast<std::size_t>(b.patch)] = 1;
                ++nSheet;
            }
            if (nSheet) {
                std::size_t nPatches = 0;
                for (char f : sheetPatchFlag) nPatches += f != 0;
                std::cout << "Thin sheets: " << nSheet << " double-sided triangles on " << nPatches
                          << " patches, meshed with fluid on both sides\n";
            }
        }
        if (const io::Dictionary* rb = refinement.findDict("regions"))
            for (const io::Entry* e : rb->entries()) {
                if (!e->isDict()) continue;
                const auto it = boxes.find(e->keyword());
                if (it == boxes.end()) throw std::runtime_error("refinement region " + e->keyword() + " is not a box");
                const io::Dictionary& d = e->dict();
                if (d.getOrDefault<std::string>("mode", "inside") != "inside")
                    io::refuse(kTool, "refinement region mode other than inside");
                it->second.level = static_cast<int>(d.get<double>("level"));
                if (d.found("gapLevel")) {
                    const std::vector<double> g = d.get<std::vector<double>>("gapLevel");
                    if (g.size() != 3)
                        throw std::runtime_error("refinement region " + e->keyword() + ": gapLevel (n min max)");
                    it->second.gapCells = static_cast<int>(g[0]);
                    it->second.gapMin = static_cast<int>(g[1]);
                    // A large max (snappy tutorials use 100) means no limit
                    // beyond the octree's deepest level.
                    it->second.gapMax = std::min(static_cast<int>(g[2]), mesher::Octree::kMaxLevel);
                    const std::string m = d.getOrDefault<std::string>("gapMode", "mixed");
                    if (m != "mixed" && m != "inside" && m != "outside")
                        throw std::runtime_error("refinement region " + e->keyword() +
                                                 ": gapMode mixed, inside or outside");
                    it->second.gapMode = m == "mixed" ? 0 : m == "inside" ? 1 : 2;
                }
            }
        const int nBetween = static_cast<int>(refinement.getOrDefault<double>("nCellsBetweenLevels", 1.0));

        // Prism layer settings (used after the cut cells, and before them
        // when the layers grow from the surface).
        const bool addLayersOn = dict.getOrDefault<bool>("addLayers", false);
        const bool cutCellsOn = dict.getOrDefault<bool>("cutCells", true);
        mesher::LayerSettings ls;
        std::vector<char> layered(patchNames.size(), 0);
        int nLayers = 0;
        bool fromSurface = false;
        mesher::OffsetSettings os;
        if (addLayersOn) {
            const io::Dictionary& layers = dict.subDict("layers");
            const io::Dictionary* controls = dict.findDict("layerControls");
            for (const io::Entry* e : layers.entries()) {
                if (!e->isDict()) continue;
                const int n = static_cast<int>(e->dict().get<double>("nSurfaceLayers"));
                bool matched = false;
                for (std::size_t p = 0; p < patchNames.size(); ++p) {
                    const std::string& pn = patchNames[p];
                    // A surface, a patch, or a quoted regular expression
                    // for patch names (snappyHexMesh's "(.*)" style).
                    if (e->isPattern() ? e->matches(pn) : pn == e->keyword() || pn.rfind(e->keyword() + "_", 0) == 0) {
                        if (n > 0) layered[p] = 1;
                        matched = true;
                    }
                }
                if (!matched && !e->isPattern())
                    throw std::runtime_error("layers: no surface or patch " + e->keyword());
                if (n > 0 && nLayers > 0 && n != nLayers)
                    io::refuse(kTool, "different nSurfaceLayers per surface (" + std::to_string(nLayers) + " and " +
                                          std::to_string(n) + ")");
                if (n > 0) nLayers = n;
            }
            ls.nLayers = std::max(nLayers, 1);
            // Sheet walls get no layers (both sides would need them).
            std::size_t nSheetPatches = 0;
            for (std::size_t p = 0; p < layered.size(); ++p)
                if (layered[p] && sheetPatchFlag[p]) {
                    layered[p] = 0;
                    ++nSheetPatches;
                }
            if (nSheetPatches) std::cout << "Layers: none on " << nSheetPatches << " patches with thin sheets\n";
            if (controls) {
                ls.expansionRatio = controls->getOrDefault<double>("expansionRatio", ls.expansionRatio);
                ls.finalLayerThickness = controls->getOrDefault<double>("finalLayerThickness", ls.finalLayerThickness);
                ls.minThickness = controls->getOrDefault<double>("minThickness", ls.minThickness);
                ls.nSmoothThickness =
                    static_cast<int>(controls->getOrDefault<double>("nSmoothThickness", ls.nSmoothThickness));
                ls.maxEdgeFraction = controls->getOrDefault<double>("maxEdgeFraction", ls.maxEdgeFraction);
                ls.maxNonOrtho = controls->getOrDefault<double>("maxNonOrtho", ls.maxNonOrtho);
                ls.maxVolumeRatio = controls->getOrDefault<double>("maxVolumeRatio", ls.maxVolumeRatio);
                ls.minFaceWeight = controls->getOrDefault<double>("minFaceWeight", ls.minFaceWeight);
                ls.mixedFaceLayers = controls->getOrDefault<int>("mixedFaceLayers", ls.mixedFaceLayers);
                os.featureAngle = controls->getOrDefault<double>("featureAngle", os.featureAngle);
                os.maxGapFraction = controls->getOrDefault<double>("maxGapFraction", os.maxGapFraction);
                os.nSmoothNormals =
                    static_cast<int>(controls->getOrDefault<double>("nSmoothNormals", os.nSmoothNormals));
                os.nSmoothThickness = ls.nSmoothThickness;
                os.maxSlope = controls->getOrDefault<double>("maxSlope", os.maxSlope);
            }
            // Layers grow from the surface (default with cut cells) or out
            // of the cells at the wall.
            const std::string method =
                controls ? controls->getOrDefault<std::string>("layerMethod", cutCellsOn ? "surface" : "cells")
                         : (cutCellsOn ? "surface" : "cells");
            if (method != "cells" && method != "surface")
                throw std::runtime_error("layerControls layerMethod must be cells or surface, not " + method);
            if (method == "surface" && !cutCellsOn)
                io::refuse(kTool, "layerMethod surface without cut cells (cutCells false)");
            fromSurface = nLayers > 0 && method == "surface";
        }

        // The octree.
        const io::Dictionary& dom = dict.subDict("domain");
        const D3 dlo = getPoint(dom, "min");
        D3 dhi = getPoint(dom, "max");
        // cellSize h or (hx hy hz). Box-shaped (non-cubic) cells: the mesh
        // is made in coordinates stretched by h/hk per axis, in which the
        // cells are cubes of h = hx, and the points stretched back at the
        // end. Cut-cell crossings and snapping are relative to cube edges,
        // so they do not change; refinement compares the real normals.
        // Prism layers grow in the stretched coordinates too: their
        // thickness is relative to the cell's extent along the wall normal.
        D3 hk;
        {
            std::vector<double> v;
            try {
                v = {dom.get<double>("cellSize")};
            } catch (const std::exception&) {
                v = dom.get<std::vector<double>>("cellSize");
            }
            if (v.size() == 1)
                hk = {v[0], v[0], v[0]};
            else if (v.size() == 3)
                hk = {v[0], v[1], v[2]};
            else
                throw std::runtime_error("domain cellSize: expected h or (hx hy hz)");
            for (int k = 0; k < 3; ++k)
                if (!(hk[k] > 0)) throw std::runtime_error("domain cellSize must be positive");
        }
        const double h0 = hk[0];
        // Spacings equal to 1e-9 (blockMesh round-off) count as cubes.
        for (int k = 1; k < 3; ++k)
            if (std::abs(hk[k] - h0) <= 1e-9 * h0) hk[k] = h0;
        const D3 stretch{1.0, h0 / hk[1], h0 / hk[2]};
        const bool boxCells = stretch[1] != 1.0 || stretch[2] != 1.0;
        auto toCube = [&](const D3& x) {
            return D3{dlo[0] + (x[0] - dlo[0]) * stretch[0], dlo[1] + (x[1] - dlo[1]) * stretch[1],
                      dlo[2] + (x[2] - dlo[2]) * stretch[2]};
        };
        std::vector<D3> realNormal;
        if (boxCells) {
            dhi = toCube(dhi);
            realNormal.reserve(tris.size());
            for (Triangle& t : tris) {
                realNormal.push_back(t.normal);
                for (D3& q : t.p) q = toCube(q);
                for (int d = 0; d < 3; ++d) {
                    t.lo[d] = std::min({t.p[0][d], t.p[1][d], t.p[2][d]});
                    t.hi[d] = std::max({t.p[0][d], t.p[1][d], t.p[2][d]});
                }
                const D3 n = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                const double mag = std::sqrt(dot(n, n));
                t.normal = mag > 0 ? mul(1.0 / mag, n) : D3{0, 0, 0};
            }
            for (auto& [n, b] : boxes) {
                (void)n;
                b.lo = toCube(b.lo);
                b.hi = toCube(b.hi);
            }
            std::cout << "Cells of " << hk[0] << " x " << hk[1] << " x " << hk[2]
                      << ": meshed as cubes in stretched coordinates\n";
        }
        std::array<int, 3> n0{};
        {
            double total = 1;
            for (int k = 0; k < 3; ++k) total *= std::max(1.0, std::ceil((dhi[k] - dlo[k]) / h0 - 1e-9));
            // About 1 kB a cube while meshing: more than 1e8 cubes before
            // any refinement would not fit in memory.
            if (total > 1e8)
                io::refuse(kTool, "a domain of " + std::to_string(static_cast<long long>(total)) +
                                      " cubes before refinement (more than 1e8); use a larger domain cellSize");
        }
        for (int k = 0; k < 3; ++k) n0[k] = std::max(1, static_cast<int>(std::ceil((dhi[k] - dlo[k]) / h0 - 1e-9)));
        // Surfaces lying exactly on lattice planes (a box-shaped part whose
        // faces sit at whole cube multiples from the domain's min, as
        // gap_detection's) put lattice points on the surface, where the
        // inside/outside parity breaks. The surfaces are moved by 1e-9 of a
        // level-0 cube (a millionth of a level-10 cube), off every plane.
        {
            const D3 shift{1e-9 * h0, 0.6180339887 * 1e-9 * h0, 0.3819660113 * 1e-9 * h0};
            for (Triangle& t : tris) {
                for (D3& q : t.p) q = add(q, shift);
                t.lo = add(t.lo, shift);
                t.hi = add(t.hi, shift);
            }
        }
        // Free edges of thin sheets. The cubes a sheet's free edge ends in
        // cannot hold a wall (the sheet does not cut them through), so a
        // meshed sheet stops on average half a cube short of its edge, and
        // slots and holes in a sheet open up by a cube. The sheets are
        // extended past their free edges by sheetEdgeExtension (a fraction
        // of the edge's finest cube), in their own plane, so the lost and
        // the added strips balance.
        {
            const double ext = dict.getOrDefault<double>("sheetEdgeExtension", 0.5);
            if (ext < 0 || ext > 1) throw std::runtime_error("sheetEdgeExtension must be in [0, 1]");
            std::map<std::pair<D3, D3>, std::vector<std::pair<int, int>>> edgeUse;  // sorted corners -> (tri, k)
            const std::size_t nTris = tris.size();
            for (std::size_t t = 0; t < nTris; ++t) {
                if (tris[t].twin < static_cast<int>(t)) continue;  // one of each pair (twin > t)
                for (int k = 0; k < 3; ++k) {
                    D3 a = tris[t].p[k], b = tris[t].p[(k + 1) % 3];
                    if (b < a) std::swap(a, b);
                    edgeUse[{a, b}].emplace_back(static_cast<int>(t), k);
                }
            }
            std::size_t nEdges = 0;
            double length = 0;
            if (ext > 0)
                for (const auto& [e, uses] : edgeUse) {
                    if (uses.size() != 1) continue;
                    const auto [t, k] = uses.front();
                    const Triangle src = tris[static_cast<std::size_t>(t)];
                    const D3 a = src.p[k], b = src.p[(k + 1) % 3], c = src.p[(k + 2) % 3];
                    const D3 ab = sub(b, a);
                    const double lab = std::sqrt(dot(ab, ab));
                    if (lab <= 0) continue;
                    const D3 u = mul(1.0 / lab, ab);
                    D3 out = sub(sub(a, c), mul(dot(sub(a, c), u), u));  // in plane, away from c
                    const double lo = std::sqrt(dot(out, out));
                    if (lo <= 0) continue;
                    const double w = ext * h0 / static_cast<double>(1 << src.maxLevel);
                    out = mul(w / lo, out);
                    const D3 a2 = add(a, out), b2 = add(b, out);
                    // The strip a b b2 a2 as two triangles, each with a
                    // twin, oriented like the source triangle and its twin.
                    const std::array<std::array<D3, 3>, 2> quads{{{a, b2, b}, {a, a2, b2}}};
                    for (const auto& q : quads) {
                        Triangle t1 = src, t2 = tris[static_cast<std::size_t>(src.twin)];
                        t1.p[0] = q[0];
                        t1.p[1] = q[1];
                        t1.p[2] = q[2];
                        t2.p[0] = q[0];
                        t2.p[1] = q[2];
                        t2.p[2] = q[1];
                        for (Triangle* tp : {&t1, &t2})
                            for (int d = 0; d < 3; ++d) {
                                tp->lo[d] = std::min({tp->p[0][d], tp->p[1][d], tp->p[2][d]});
                                tp->hi[d] = std::max({tp->p[0][d], tp->p[1][d], tp->p[2][d]});
                            }
                        D3 n1 = cross(sub(t1.p[1], t1.p[0]), sub(t1.p[2], t1.p[0]));
                        const double m1 = std::sqrt(dot(n1, n1));
                        if (m1 <= 0) continue;
                        t1.normal = mul(1.0 / m1, n1);
                        t2.normal = mul(-1.0 / m1, n1);
                        if (dot(t1.normal, src.normal) < 0) {  // keep each copy's side
                            std::swap(t1.p[1], t1.p[2]);
                            std::swap(t2.p[1], t2.p[2]);
                            t1.normal = mul(-1.0, t1.normal);
                            t2.normal = mul(-1.0, t2.normal);
                        }
                        const int i1 = static_cast<int>(tris.size());
                        t1.twin = i1 + 1;
                        t2.twin = i1;
                        tris.push_back(t1);
                        tris.push_back(t2);
                    }
                    ++nEdges;
                    length += lab;
                }
            if (nEdges)
                std::cout << "Thin sheets: " << nEdges << " free edges (length " << length << ") extended by " << ext
                          << " of their finest cube\n";
        }
        mesher::Octree tree(dlo, h0, n0);
        int maxWanted = 0;
        for (const Triangle& t : tris) maxWanted = std::max(maxWanted, t.maxLevel);
        for (const auto& [n, b] : boxes) maxWanted = std::max({maxWanted, b.level, b.gapCells > 0 ? b.gapMax : 0});
        if (maxWanted > mesher::Octree::kMaxLevel) throw std::runtime_error("refinement level above 12");
        D3 tlo = dlo, thi = dhi;
        const double binSize = h0 / static_cast<double>(1 << std::min(maxWanted, 4));
        auto gridPtr = std::make_unique<TriangleGrid>(tris, tlo, thi, binSize);
        std::cout << "Domain " << n0[0] << " x " << n0[1] << " x " << n0[2] << " cubes of " << h0 << "\n";

        std::vector<int> hits;
        const double cosFeature = std::cos(featureAngle * M_PI / 180.0);
        for (int iter = 0; iter < 2 * mesher::Octree::kMaxLevel + 4; ++iter) {
            std::vector<char> flags(tree.size(), 0);
            std::size_t nFlag = 0;
            for (std::size_t l = 0; l < tree.size(); ++l) {
                const int level = tree.leaves()[l].level;
                int want = 0;
                gridPtr->query(tree.lower(l), tree.upper(l), hits);
                if (!hits.empty()) {
                    bool curved = false;
                    for (int t : hits) {
                        const Triangle& tr = tris[static_cast<std::size_t>(t)];
                        want = std::max(want, tr.minLevel);
                        const auto nrm = [&](int i) -> const D3& {
                            const auto u = static_cast<std::size_t>(i);
                            return u < realNormal.size() ? realNormal[u] : tris[u].normal;
                        };
                        if (!curved && dot(nrm(t), nrm(hits[0])) < cosFeature) curved = true;
                    }
                    if (curved)
                        for (int t : hits) want = std::max(want, tris[static_cast<std::size_t>(t)].maxLevel);
                }
                const D3 c = tree.centre(l);
                for (const auto& [n, b] : boxes)
                    if (b.level > want && c[0] >= b.lo[0] && c[0] <= b.hi[0] && c[1] >= b.lo[1] && c[1] <= b.hi[1] &&
                        c[2] >= b.lo[2] && c[2] <= b.hi[2])
                        want = b.level;
                // Gap refinement: the nearest surface hit along each axis
                // both ways, within n cubes; a gap is two hits whose
                // surfaces face each other (normals toward the cube centre
                // for outside, away for inside, either for mixed).
                for (const auto& nameAndBox : boxes) {
                    const auto& b = nameAndBox.second;
                    if (b.gapCells <= 0 || level < b.gapMin || level >= b.gapMax || want > level) continue;
                    if (c[0] < b.lo[0] || c[0] > b.hi[0] || c[1] < b.lo[1] || c[1] > b.hi[1] || c[2] < b.lo[2] ||
                        c[2] > b.hi[2])
                        continue;
                    const double reach = b.gapCells * tree.cellSize(level);
                    auto nearestHit = [&](int axis, double sign, double& dist, D3& normal) {
                        D3 e = c;
                        e[axis] += sign * reach;
                        D3 lo, hi;
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(c[k], e[k]);
                            hi[k] = std::max(c[k], e[k]);
                        }
                        gridPtr->query(lo, hi, hits);
                        dist = 1e300;
                        const D3 dv = sub(e, c);
                        for (int t : hits) {
                            const Triangle& tr = tris[static_cast<std::size_t>(t)];
                            const D3 e1 = sub(tr.p[1], tr.p[0]), e2 = sub(tr.p[2], tr.p[0]);
                            const D3 pv = cross(dv, e2);
                            const double det = dot(e1, pv);
                            if (std::abs(det) < 1e-300) continue;
                            const double inv = 1.0 / det;
                            const D3 tv = sub(c, tr.p[0]);
                            const double u = dot(tv, pv) * inv;
                            if (u < 0 || u > 1) continue;
                            const D3 qv = cross(tv, e1);
                            const double v = dot(dv, qv) * inv;
                            if (v < 0 || u + v > 1) continue;
                            const double sp = dot(e2, qv) * inv;
                            if (sp <= 0 || sp >= 1 || sp * reach >= dist) continue;
                            dist = sp * reach;
                            // A sheet faces both ways: take the side facing the ray.
                            normal = tr.normal;
                            if (tr.twin >= 0 && dot(normal, dv) > 0) normal = mul(-1.0, normal);
                        }
                        return dist < 1e300;
                    };
                    // Probed at the centre, then at the centres of the
                    // eight octants (a centre on a surface sees no gap).
                    auto gapAt = [&](const D3& c) {
                        bool gap = false;
                        // From the nearest surface point p1 (normal n1) through
                        // the centre to the next hit p2 (as snappyHexMesh).
                        {
                            D3 lo, hi;
                            for (int k = 0; k < 3; ++k) {
                                lo[k] = c[k] - reach;
                                hi[k] = c[k] + reach;
                            }
                            gridPtr->query(lo, hi, hits);
                            double best = 1e300;
                            D3 p1{0, 0, 0}, n1{0, 0, 0};
                            for (int t : hits) {
                                const Triangle& tr = tris[static_cast<std::size_t>(t)];
                                const D3 q = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
                                const D3 dq = sub(q, c);
                                const double d2 = dot(dq, dq);
                                if (d2 < best) {
                                    best = d2;
                                    p1 = q;
                                    n1 = tr.normal;
                                    if (tr.twin >= 0 && dot(n1, dq) > 0) n1 = mul(-1.0, n1);
                                }
                            }
                            if (best < reach * reach) {
                                const double d1 = std::sqrt(best);
                                // A centre on the surface looks along the
                                // normal (into the side the mode measures).
                                const D3 dir = d1 > 1e-12 * reach ? mul(1.0 / d1, sub(c, p1))
                                                                  : mul(b.gapMode == 1 ? -1.0 : 1.0, n1);
                                const D3 e = add(c, mul(reach, dir));
                                double d2 = 1e300;
                                D3 n2{0, 0, 0};
                                for (int k = 0; k < 3; ++k) {
                                    lo[k] = std::min(c[k], e[k]);
                                    hi[k] = std::max(c[k], e[k]);
                                }
                                gridPtr->query(lo, hi, hits);
                                const D3 dv = sub(e, c);
                                for (int t : hits) {
                                    const Triangle& tr = tris[static_cast<std::size_t>(t)];
                                    const D3 e1 = sub(tr.p[1], tr.p[0]), e2 = sub(tr.p[2], tr.p[0]);
                                    const D3 pv = cross(dv, e2);
                                    const double det = dot(e1, pv);
                                    if (std::abs(det) < 1e-300) continue;
                                    const double inv = 1.0 / det;
                                    const D3 tv = sub(c, tr.p[0]);
                                    const double u = dot(tv, pv) * inv;
                                    if (u < 0 || u > 1) continue;
                                    const D3 qv = cross(tv, e1);
                                    const double v = dot(dv, qv) * inv;
                                    if (v < 0 || u + v > 1) continue;
                                    const double sp = dot(e2, qv) * inv;
                                    if (sp <= 0 || sp >= 1 || sp * reach >= d2) continue;
                                    d2 = sp * reach;
                                    n2 = tr.normal;
                                    if (tr.twin >= 0 && dot(n2, dv) > 0) n2 = mul(-1.0, n2);
                                }
                                if (d2 < 1e300 && d1 + d2 < reach) {
                                    // dir points from p1 to p2: facing toward the
                                    // centre means n1 along dir, n2 against it.
                                    const bool towards = dot(n1, dir) > 0 && dot(n2, dir) < 0;
                                    const bool away = dot(n1, dir) < 0 && dot(n2, dir) > 0;
                                    gap = b.gapMode == 0 ? (towards || away) : b.gapMode == 1 ? away : towards;
                                }
                            }
                        }
                        for (int axis = 0; axis < 3 && !gap; ++axis) {
                            double dp, dm;
                            D3 np, nm;
                            if (!nearestHit(axis, 1.0, dp, np) || !nearestHit(axis, -1.0, dm, nm)) continue;
                            if (dp + dm >= reach) continue;
                            // Normals toward the centre: np along -axis, nm along +axis.
                            const bool towards = np[axis] < 0 && nm[axis] > 0, away = np[axis] > 0 && nm[axis] < 0;
                            gap = b.gapMode == 0 ? (towards || away) : b.gapMode == 1 ? away : towards;
                        }
                        return gap;
                    };
                    // From the surface in the cube (as snappyHexMesh's
                    // small-feature refinement): along each crossing
                    // triangle's normal, into the measured side, to the
                    // next surface facing back.
                    bool gap = false;
                    {
                        const D3 lo = tree.lower(l), hi = tree.upper(l);
                        gridPtr->query(lo, hi, hits);
                        const std::vector<int> own(hits.begin(), hits.begin() + std::min<std::size_t>(hits.size(), 64));
                        std::vector<int> h2;
                        for (int t : own) {
                            if (gap) break;
                            const Triangle& tr = tris[static_cast<std::size_t>(t)];
                            const D3 p0 = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
                            for (int side = 0; side < 2 && !gap; ++side) {
                                const double sg = side ? -1.0 : 1.0;  // along / against the normal
                                if ((b.gapMode == 2 && side == 1 && tr.twin < 0) ||
                                    (b.gapMode == 1 && side == 0 && tr.twin < 0))
                                    continue;
                                const D3 dir = mul(sg, tr.normal), e = add(p0, mul(reach, dir));
                                D3 qlo, qhi;
                                for (int k = 0; k < 3; ++k) {
                                    qlo[k] = std::min(p0[k], e[k]);
                                    qhi[k] = std::max(p0[k], e[k]);
                                }
                                gridPtr->query(qlo, qhi, h2);
                                const D3 dv = sub(e, p0);
                                double dist = 1e300;
                                D3 n2{0, 0, 0};
                                for (int u2 : h2) {
                                    if (u2 == t || u2 == tr.twin) continue;
                                    const Triangle& q = tris[static_cast<std::size_t>(u2)];
                                    const D3 e1 = sub(q.p[1], q.p[0]), e2 = sub(q.p[2], q.p[0]);
                                    const D3 pv = cross(dv, e2);
                                    const double det = dot(e1, pv);
                                    if (std::abs(det) < 1e-300) continue;
                                    const double inv = 1.0 / det;
                                    const D3 tv = sub(p0, q.p[0]);
                                    const double uu = dot(tv, pv) * inv;
                                    if (uu < 0 || uu > 1) continue;
                                    const D3 qv = cross(tv, e1);
                                    const double vv = dot(dv, qv) * inv;
                                    if (vv < 0 || uu + vv > 1) continue;
                                    const double sp = dot(e2, qv) * inv;
                                    if (sp <= 1e-9 || sp >= 1 || sp * reach >= dist) continue;
                                    dist = sp * reach;
                                    n2 = q.normal;
                                    if (q.twin >= 0 && dot(n2, dv) > 0) n2 = mul(-1.0, n2);
                                }
                                // Facing back: the far surface's normal opposes
                                // the ray (outside) or follows it (inside).
                                if (dist < reach)
                                    gap = b.gapMode == 2 ? dot(n2, dir) < 0 : b.gapMode == 1 ? dot(n2, dir) > 0 : true;
                            }
                        }
                    }
                    if (!gap) gap = gapAt(c);
                    for (int o = 0; o < 8 && !gap; ++o) {
                        D3 q = c;
                        for (int k = 0; k < 3; ++k) q[k] += ((o >> k) & 1 ? 0.25 : -0.25) * tree.cellSize(level);
                        gap = gapAt(q);
                    }
                    if (gap) want = std::max(want, level + 1);
                }
                if (level < want) {
                    flags[l] = 1;
                    ++nFlag;
                }
            }
            if (nFlag == 0) break;
            const std::size_t nSplit = tree.refine(flags, std::max(0, nBetween - 1));
            std::cout << "Refinement iteration " << iter << ": " << nFlag << " cubes marked, " << nSplit << " split, "
                      << tree.size() << " cubes\n";
        }

        // Cubes the surfaces cross are removed; the rest is kept if it is
        // connected to locationInMesh.
        const std::size_t nLeaves = tree.size();
        std::vector<char> cut(nLeaves, 0), keep(nLeaves, 0);
        const D3 loc = toCube(getPoint(dict, "locationInMesh"));
        long seed = tree.findLeaf(loc);
        if (seed < 0) throw std::runtime_error("locationInMesh is outside the domain");
        const long seedLeaf = seed;
        auto cutAndKeep = [&]() {
            for (std::size_t l = 0; l < nLeaves; ++l) {
                gridPtr->query(tree.lower(l), tree.upper(l), hits);
                cut[l] = !hits.empty();
            }
            // locationInMesh in a cube a surface crosses: the seed is the
            // nearest uncut cube (by centre) within a few cubes that a
            // straight segment from locationInMesh reaches without crossing
            // any surface, so it is on locationInMesh's side.
            seed = seedLeaf;
            if (cut[static_cast<std::size_t>(seed)]) {
                std::map<std::size_t, int> depth{{static_cast<std::size_t>(seed), 0}};
                std::vector<std::size_t> front{static_cast<std::size_t>(seed)}, nb2;
                for (int d = 1; d <= 4; ++d) {
                    std::vector<std::size_t> next;
                    for (std::size_t l : front)
                        for (int dir = 0; dir < 6; ++dir) {
                            tree.neighbours(l, dir, nb2);
                            for (std::size_t q : nb2)
                                if (depth.emplace(q, d).second) next.push_back(q);
                        }
                    front.swap(next);
                }
                std::vector<std::pair<double, std::size_t>> cand;
                for (const auto& [l, d] : depth) {
                    (void)d;
                    if (cut[l]) continue;
                    const D3 c = tree.centre(l), dv = sub(c, loc);
                    cand.emplace_back(dot(dv, dv), l);
                }
                std::sort(cand.begin(), cand.end());
                std::vector<double> ts;
                std::vector<std::pair<double, int>> sh;
                std::vector<int> hits2;
                long found = -1;
                // Three segments from points jittered around
                // locationInMesh, so that one through a surface edge (where
                // a crossing can be missed) does not pass.
                const double jit = 1e-3 * tree.cellSize(tree.leaves()[static_cast<std::size_t>(seedLeaf)].level);
                const std::array<D3, 3> from{loc, add(loc, D3{jit, 0.7 * jit, 0.3 * jit}),
                                             add(loc, D3{-0.4 * jit, jit, -0.8 * jit})};
                for (const auto& [d2, l] : cand) {
                    (void)d2;
                    bool clear = true;
                    for (const D3& a : from) {
                        segmentCrossings(*gridPtr, tris, a, tree.centre(l), ts, hits2, sh);
                        clear = clear && ts.empty() && sh.empty();
                    }
                    if (clear) {
                        found = static_cast<long>(l);
                        break;
                    }
                }
                if (found < 0)
                    throw std::runtime_error(
                        "locationInMesh is in a cube that a surface crosses, with no uncut cube in reach: move it "
                        "away from the surfaces");
                seed = found;
            }
            std::fill(keep.begin(), keep.end(), 0);
            std::vector<std::size_t> stack{static_cast<std::size_t>(seed)}, nb;
            keep[static_cast<std::size_t>(seed)] = 1;
            while (!stack.empty()) {
                const std::size_t l = stack.back();
                stack.pop_back();
                for (int d = 0; d < 6; ++d) {
                    tree.neighbours(l, d, nb);
                    for (std::size_t n : nb)
                        if (!keep[n] && !cut[n]) {
                            keep[n] = 1;
                            stack.push_back(n);
                        }
                }
            }
            std::size_t nKept = 0;
            for (char k : keep) nKept += k != 0;
            std::cout << "Kept " << nKept << " of " << nLeaves << " cubes\n";
        };
        cutAndKeep();

        // Layers grown from the surface: the core is meshed against the
        // offset surface, and the layers fill the gap to the real one.
        std::vector<Triangle> tris0;
        std::unique_ptr<TriangleGrid> grid0;
        if (fromSurface) {
            tris0 = tris;
            offsetTriangles(tree, keep, layered, ls, os, tris);
            grid0 = std::move(gridPtr);
            gridPtr = std::make_unique<TriangleGrid>(tris, tlo, thi, binSize);
            cutAndKeep();
        }

        // Exposed faces take the patch of the nearest triangle in the
        // removed cube.
        auto patchOf = [&](std::size_t cell, int dir, int boxFace, long nbr) -> label {
            if (boxFace >= 0) return boxFace;
            gridPtr->query(tree.lower(static_cast<std::size_t>(nbr)), tree.upper(static_cast<std::size_t>(nbr)), hits);
            if (hits.empty()) return 0;
            const D3 lo = tree.lower(cell), hi = tree.upper(cell);
            D3 fc = mul(0.5, add(lo, hi));
            const int a = dir / 2;
            fc[a] = dir % 2 ? hi[a] : lo[a];
            double best = std::numeric_limits<double>::max();
            label patch = 0;
            for (int t : hits) {
                const Triangle& tr = tris[static_cast<std::size_t>(t)];
                const D3 q = closestOnTriangle(fc, tr.p[0], tr.p[1], tr.p[2]);
                const double d2 = dot(sub(q, fc), sub(q, fc));
                if (d2 < best) {
                    best = d2;
                    patch = tr.patch;
                }
            }
            return patch;
        };
        tree.indexCorners();
        PolyMesh mesh;
        std::vector<double> cellSize;  // cube edge of each cell
        if (cutCellsOn) {
            CutStats st;
            std::set<mesher::Lattice> noSnap;
            const int wallFan = static_cast<int>(dict.getOrDefault<double>("wallFanPoints", 1000));
            const double clamp = dict.getOrDefault<double>("crossingClamp", 0.02);
            const double minVolumeFraction = dict.getOrDefault<double>("minVolumeFraction", 0.2);
            const double snap = dict.getOrDefault<double>("snapFraction", 0.3);
            for (int attempt = 0;; ++attempt) {
                st = CutStats{};
                mesh = cutCellMesh(tree, cut, seed, *gridPtr, tris, patchNames, patchTypes, clamp, snap,
                                   minVolumeFraction, wallFan, noSnap, st, cellSize);
                std::size_t added = 0;
                for (const auto& q : st.unsnap) added += noSnap.insert(q).second;
                if (added == 0 || attempt == 4) break;
                std::cout << "Retrying without snapping " << added << " points\n";
            }
            std::cout << "Cut cells: " << st.cutCubes << " cut cubes -> " << st.cutCells << " cells, " << st.wallFaces
                      << " wall faces, " << st.dropped << " cells not connected dropped";
            if (st.broken) std::cout << ", " << st.broken << " cubes with inconsistent cuts dropped";
            if (st.agglomerated) std::cout << ", " << st.agglomerated << " small or inverted pieces merged";
            if (st.joined) std::cout << ", " << st.joined << " face pairs joined";
            if (st.merged) std::cout << ", " << st.merged << " merges of cells sharing two faces";
            if (st.pockets) std::cout << ", " << st.pockets << " uncut cubes kept behind the surfaces";
            if (st.splitWalls) std::cout << ", " << st.splitWalls << " folded wall faces split";
            if (st.skewJoined) std::cout << ", " << st.skewJoined << " skewed wall faces joined to a neighbour";
            if (st.skewMerged)
                std::cout << ", " << st.skewMerged << " cells with a skewed wall face merged with a neighbour";
            if (st.unmatched) std::cout << ", " << st.unmatched << " unmatched faces made walls";
            if (st.invertedWalls)
                std::cout << ", " << st.invertedWalls << " cells with an inverted face pyramid or not closed dropped";
            if (st.sheetWalls)
                std::cout << ", " << st.sheetWalls << " thin-sheet wall faces (" << st.sheetSnapped
                          << " points snapped to sheets)";
            std::cout << "\n";
        } else {
            std::vector<long> cellOfLeaf;
            mesh = tree.toPolyMesh(keep, patchNames, patchOf, &cellOfLeaf);
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) mesh.patches[p].type = patchTypes[p];
            cellSize.assign(static_cast<std::size_t>(mesh.nCells), 0.0);
            for (std::size_t l = 0; l < cellOfLeaf.size(); ++l)
                if (cellOfLeaf[l] >= 0)
                    cellSize[static_cast<std::size_t>(cellOfLeaf[l])] = tree.cellSize(tree.leaves()[l].level);
        }
        mesh.validate();

        // Prism layers (addLayers): on the wall patches of the surfaces (or
        // patches) named in `layers`.
        if (addLayersOn && nLayers > 0) {
            std::vector<std::array<double, 3>> bottom;
            if (fromSurface) {
                bottom = wallOnSurface(mesh, layered, tris, *gridPtr, tris0, cellSize);
            }
            mesher::LayerStats lst;
            // layerControls slidePatches (zMin zMax): layers slide along
            // these box sides (2-D meshes one cell thick).
            ls.slidePatches.assign(mesh.patches.size(), 0);
            if (const io::Dictionary* lc = dict.findDict("layerControls"))
                if (lc->found("slidePatches"))
                    for (const std::string& n : lc->get<std::vector<std::string>>("slidePatches"))
                        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                            if (mesh.patches[p].name == n) ls.slidePatches[p] = 1;
            mesh = mesher::addLayers(mesh, layered, cellSize, ls, lst, fromSurface ? &bottom : nullptr);
            mesh.validate();
            std::cout << "Layers: " << nLayers << " on " << lst.layeredFaces << " of " << lst.wallFaces
                      << " wall faces ("
                      << 100.0 * static_cast<double>(lst.layeredFaces) /
                             static_cast<double>(std::max<std::size_t>(1, lst.wallFaces))
                      << "%), " << lst.layerCells << " prism cells, mean total thickness " << lst.meanThickness
                      << " of the local cell size, " << lst.collapsedPoints << " wall points without layers, "
                      << lst.shrinkPasses << " shrink passes\n";
        }

        // Box sides given the same name (one blockMesh patch on two sides)
        // become one patch.
        {
            std::vector<std::size_t> order;
            std::map<std::string, std::size_t> firstOf;
            std::vector<std::vector<std::size_t>> groups;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const auto it = firstOf.emplace(mesh.patches[p].name, groups.size());
                if (it.second) groups.emplace_back();
                groups[it.first->second].push_back(p);
            }
            if (groups.size() < mesh.patches.size()) {
                const label nInt = static_cast<label>(mesh.neighbour.size());
                std::vector<label> offs{0}, verts, own;
                std::vector<Patch> patches;
                for (label f = 0; f < nInt; ++f) {
                    verts.insert(verts.end(), mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                    offs.push_back(static_cast<label>(verts.size()));
                    own.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                }
                for (const auto& g : groups) {
                    Patch pp = mesh.patches[g[0]];
                    pp.start = static_cast<label>(own.size());
                    pp.size = 0;
                    for (std::size_t p : g)
                        for (label i = 0; i < mesh.patches[p].size; ++i) {
                            const label f = mesh.patches[p].start + i;
                            verts.insert(verts.end(), mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                            offs.push_back(static_cast<label>(verts.size()));
                            own.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                            ++pp.size;
                        }
                    patches.push_back(pp);
                }
                mesh.faceOffsets.swap(offs);
                mesh.faceVertices.swap(verts);
                mesh.owner.swap(own);
                mesh.patches.swap(patches);
            }
        }

        if (boxCells)
            for (auto& q : mesh.points) {
                q.x = static_cast<scalar>(dlo[0] + (static_cast<double>(q.x) - dlo[0]) / stretch[0]);
                q.y = static_cast<scalar>(dlo[1] + (static_cast<double>(q.y) - dlo[1]) / stretch[1]);
                q.z = static_cast<scalar>(dlo[2] + (static_cast<double>(q.z) - dlo[2]) / stretch[2]);
            }

        // Wall faces still skewed (most made by the layers' point moves):
        // joined to a wall face of their cell, or their cell merged. The
        // surfaces' patches follow the box sides.
        {
            const auto firstWall = static_cast<label>(mesh.patches.size() - (patchNames.size() - 6));
            if (const std::size_t nm = mergeSkewedWallCells(mesh, firstWall))
                std::cout << "Skewed wall faces: " << nm << " joined to a neighbour face or cell\n";
        }
        return mesh;
    }
}

int runPolyHexcoreMesh(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        if (s == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << "Usage: vela polyHexcoreMesh [-case <dir>]\n"
                         "VelaCFD's octree mesher (hexahedral core, cut cells at the surface, optional prism layers), "
                         "driven by system/polyHexcoreMeshDict. Writes constant/polyMesh.\n";
            return 0;
        } else {
            std::cerr << "vela polyHexcoreMesh: unknown option " << s << " (see -help)\n";
            return 1;
        }
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const fs::path root(caseDir);
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "polyHexcoreMeshDict").string(), po);
        const io::ControlDict control = io::readControlDict(caseDir);
        const PolyMesh mesh = buildPolyHexcoreMesh(caseDir, dict, nullptr);
        const fs::path out = root / "constant" / "polyMesh";
        fs::create_directories(out);
        const io::WriteOptions wo = control.writeOptions();
        io::writePolyMesh(mesh, out.string(), wo, nullptr, "constant/polyMesh");
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "Mesh: " << mesh.nCells << " cells, " << mesh.nFaces() << " faces, " << mesh.nPoints()
                  << " points (" << secs << " s)\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela polyHexcoreMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
