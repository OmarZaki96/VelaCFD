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
#include "vela/core/env.hpp"
#include "vela/utilities/poly_hexcore_mesh.hpp"

#if __has_include(<malloc.h>)
#include <malloc.h>
#endif
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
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
#include <unordered_set>
#include <vector>

#include "mesh_cleanup.hpp"
#include "meshed_surface_io.hpp"
#include "poly_hexcore_core.hpp"
#include "poly_hexcore_from_snappy.hpp"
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

// Surface repair for CAD exports: corners closer than tol (1e-6 of the
// surface's size: float32 STL round-off, solids exported one by one) are
// merged, triangles that collapse are dropped, and a corner lying on another
// triangle's free edge (a T-junction where one side of a seam was split
// finer) splits that edge. The surface is then watertight where it was only
// meant to be. Returns {points merged, triangles dropped, edges split}.
std::array<std::size_t, 3> repairSurface(TriSurfaceData& s) {
    std::array<std::size_t, 3> stats{0, 0, 0};
    if (s.points.empty()) return stats;
    std::array<double, 3> lo = s.points[0], hi = s.points[0];
    for (const auto& p : s.points)
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], p[k]);
            hi[k] = std::max(hi[k], p[k]);
        }
    double diag = 0;
    for (int k = 0; k < 3; ++k) diag += (hi[k] - lo[k]) * (hi[k] - lo[k]);
    const double tol = 1e-6 * std::sqrt(diag);
    if (!(tol > 0)) return stats;
    using Key = std::array<long long, 3>;
    struct KeyHash {
        std::size_t operator()(const Key& k) const {
            return static_cast<std::size_t>(k[0] * 73856093LL ^ k[1] * 19349663LL ^ k[2] * 83492791LL);
        }
    };
    auto keyOf = [&](const std::array<double, 3>& p) {
        return Key{static_cast<long long>(std::floor((p[0] - lo[0]) / tol)),
                   static_cast<long long>(std::floor((p[1] - lo[1]) / tol)),
                   static_cast<long long>(std::floor((p[2] - lo[2]) / tol))};
    };
    auto dist2 = [](const std::array<double, 3>& a, const std::array<double, 3>& b) {
        double d = 0;
        for (int k = 0; k < 3; ++k) d += (a[k] - b[k]) * (a[k] - b[k]);
        return d;
    };
    // Merge: each point to the first earlier point within tol (in point order).
    std::vector<int> rep(s.points.size());
    {
        std::unordered_map<Key, std::vector<int>, KeyHash> grid;
        for (std::size_t i = 0; i < s.points.size(); ++i) {
            const Key c = keyOf(s.points[i]);
            int found = -1;
            for (long long dx = -1; dx <= 1 && found < 0; ++dx)
                for (long long dy = -1; dy <= 1 && found < 0; ++dy)
                    for (long long dz = -1; dz <= 1 && found < 0; ++dz) {
                        const auto it = grid.find(Key{c[0] + dx, c[1] + dy, c[2] + dz});
                        if (it == grid.end()) continue;
                        for (int j : it->second)
                            if (dist2(s.points[i], s.points[static_cast<std::size_t>(j)]) <= tol * tol &&
                                (found < 0 || j < found))
                                found = j;
                    }
            if (found >= 0 && s.points[static_cast<std::size_t>(found)] != s.points[i]) ++stats[0];
            if (found >= 0) {
                rep[i] = found;
            } else {
                rep[i] = static_cast<int>(i);
                grid[c].push_back(static_cast<int>(i));
            }
        }
    }
    std::vector<std::array<int, 3>> faces;
    std::vector<int> region;
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        std::array<int, 3> t;
        for (int k = 0; k < 3; ++k)
            t[static_cast<std::size_t>(k)] = rep[static_cast<std::size_t>(s.faces[f][static_cast<std::size_t>(k)])];
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
            ++stats[1];
            continue;
        }
        faces.push_back(t);
        region.push_back(f < s.region.size() ? s.region[f] : 0);
    }
    // T-junctions: corners of free edges lying inside another free edge.
    for (int pass = 0; pass < 4; ++pass) {
        std::map<std::pair<int, int>, std::vector<std::size_t>> edges;
        for (std::size_t f = 0; f < faces.size(); ++f)
            for (int k = 0; k < 3; ++k) {
                const int a = faces[f][static_cast<std::size_t>(k)],
                          b = faces[f][static_cast<std::size_t>((k + 1) % 3)];
                edges[std::minmax(a, b)].push_back(f);
            }
        std::unordered_map<Key, std::vector<int>, KeyHash> freeCorners;
        std::vector<std::pair<int, int>> freeEdges;
        double maxLen = 0;
        for (const auto& [e, fs] : edges) {
            if (fs.size() != 1) continue;
            freeEdges.push_back(e);
            maxLen = std::max(maxLen, std::sqrt(dist2(s.points[static_cast<std::size_t>(e.first)],
                                                      s.points[static_cast<std::size_t>(e.second)])));
        }
        if (freeEdges.empty()) break;
        // Corners binned at the longest free edge's length / 4 (bounded).
        const double cell = std::max(tol, std::min(maxLen, std::sqrt(diag)) / 4);
        auto cKey = [&](const std::array<double, 3>& p) {
            return Key{static_cast<long long>(std::floor((p[0] - lo[0]) / cell)),
                       static_cast<long long>(std::floor((p[1] - lo[1]) / cell)),
                       static_cast<long long>(std::floor((p[2] - lo[2]) / cell))};
        };
        {
            std::set<int> seen;
            for (const auto& e : freeEdges)
                for (int v : {e.first, e.second})
                    if (seen.insert(v).second) freeCorners[cKey(s.points[static_cast<std::size_t>(v)])].push_back(v);
        }
        std::map<std::size_t, std::vector<std::pair<int, std::vector<int>>>> splits;  // face -> (edge start, corners)
        for (const auto& e : freeEdges) {
            const auto& A = s.points[static_cast<std::size_t>(e.first)];
            const auto& B = s.points[static_cast<std::size_t>(e.second)];
            std::array<double, 3> d;
            for (int k = 0; k < 3; ++k)
                d[static_cast<std::size_t>(k)] = B[static_cast<std::size_t>(k)] - A[static_cast<std::size_t>(k)];
            const double L2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            if (!(L2 > 0)) continue;
            Key klo = cKey(A), khi = cKey(B);
            for (int k = 0; k < 3; ++k)
                if (klo[static_cast<std::size_t>(k)] > khi[static_cast<std::size_t>(k)])
                    std::swap(klo[static_cast<std::size_t>(k)], khi[static_cast<std::size_t>(k)]);
            std::vector<std::pair<double, int>> on;
            for (long long x = klo[0] - 1; x <= khi[0] + 1; ++x)
                for (long long y = klo[1] - 1; y <= khi[1] + 1; ++y)
                    for (long long z = klo[2] - 1; z <= khi[2] + 1; ++z) {
                        const auto it = freeCorners.find(Key{x, y, z});
                        if (it == freeCorners.end()) continue;
                        for (int v : it->second) {
                            if (v == e.first || v == e.second) continue;
                            const auto& P = s.points[static_cast<std::size_t>(v)];
                            double t = 0;
                            for (int k = 0; k < 3; ++k)
                                t += (P[static_cast<std::size_t>(k)] - A[static_cast<std::size_t>(k)]) *
                                     d[static_cast<std::size_t>(k)];
                            t /= L2;
                            if (t <= 1e-9 || t >= 1 - 1e-9) continue;
                            std::array<double, 3> q;
                            for (int k = 0; k < 3; ++k)
                                q[static_cast<std::size_t>(k)] =
                                    A[static_cast<std::size_t>(k)] + t * d[static_cast<std::size_t>(k)];
                            if (dist2(P, q) <= tol * tol) on.emplace_back(t, v);
                        }
                    }
            if (on.empty()) continue;
            std::sort(on.begin(), on.end());
            const std::size_t f = edges.at(e)[0];
            // The edge as it runs in its face.
            int start = e.first;
            for (int k = 0; k < 3; ++k)
                if (faces[f][static_cast<std::size_t>(k)] == e.second &&
                    faces[f][static_cast<std::size_t>((k + 1) % 3)] == e.first)
                    start = e.second;
            std::vector<int> vs;
            for (const auto& [t, v] : on) vs.push_back(v);
            if (start == e.second) std::reverse(vs.begin(), vs.end());
            splits[f].emplace_back(start, vs);
        }
        if (splits.empty()) break;
        std::vector<std::array<int, 3>> nf;
        std::vector<int> nr;
        for (std::size_t f = 0; f < faces.size(); ++f) {
            const auto it = splits.find(f);
            if (it == splits.end()) {
                nf.push_back(faces[f]);
                nr.push_back(region[f]);
                continue;
            }
            // The face's corners with the split points inserted along its
            // edges, fanned from its centre-most corner: a polygon whose
            // corners all lie on the triangle, fanned from a corner with no
            // inserted points next to it where there is one.
            std::vector<int> poly;
            for (int k = 0; k < 3; ++k) {
                const int a = faces[f][static_cast<std::size_t>(k)];
                poly.push_back(a);
                for (const auto& [st, vs] : it->second)
                    if (st == a) poly.insert(poly.end(), vs.begin(), vs.end());
            }
            // Fanned from the corner with no split on its two edges (all
            // splits on the opposite edge), else from a new centre point.
            std::size_t apex = poly.size();
            {
                std::size_t idx = 0;
                for (int k = 0; k < 3; ++k) {
                    const int a = faces[f][static_cast<std::size_t>(k)];
                    while (poly[idx] != a) ++idx;
                    const int prev = faces[f][static_cast<std::size_t>((k + 2) % 3)];
                    std::size_t score = 0;
                    for (const auto& [st, vs] : it->second)
                        if (st == a || st == prev) score += vs.size();
                    if (score == 0) apex = idx;
                }
            }
            const std::size_t n = poly.size();
            if (apex < n) {
                for (std::size_t j = 1; j + 1 < n; ++j) {
                    nf.push_back({poly[apex], poly[(apex + j) % n], poly[(apex + j + 1) % n]});
                    nr.push_back(region[f]);
                }
            } else {
                std::array<double, 3> c{0, 0, 0};
                for (int k = 0; k < 3; ++k)
                    for (int q = 0; q < 3; ++q)
                        c[static_cast<std::size_t>(q)] +=
                            s.points[static_cast<std::size_t>(faces[f][static_cast<std::size_t>(k)])]
                                    [static_cast<std::size_t>(q)] /
                            3;
                const int ci = static_cast<int>(s.points.size());
                s.points.push_back(c);
                for (std::size_t j = 0; j < n; ++j) {
                    nf.push_back({poly[j], poly[(j + 1) % n], ci});
                    nr.push_back(region[f]);
                }
            }
            stats[2] += it->second.size();
        }
        faces.swap(nf);
        region.swap(nr);
    }
    s.faces.swap(faces);
    if (!s.region.empty()) s.region.swap(region);
    return stats;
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
// `clip` (lo, hi), if given: a cylinder's length is cut to the part whose
// cross-sections can reach that box (its caps beyond it), so that a long
// cylinder through a thin domain is not sampled where it is not meshed.
// `edges`, if given: the triangle size wanted along each axis (cells that
// are not cubes); a cylinder's sides, straight along its axis, are cut
// along it at the size there.
TriSurfaceData analyticSurface(const io::Dictionary& geom, const io::Dictionary& g, const std::string& key, double edge,
                               const std::array<D3, 2>* clip = nullptr, const D3* edges = nullptr) {
    TriSurfaceData s;
    const std::string t = g.get<std::string>("type");
    auto addPoint = [&](const D3& p) {
        s.points.push_back({p[0], p[1], p[2]});
        return static_cast<int>(s.points.size()) - 1;
    };
    if (t == "sphere" || t == "searchableSphere") {
        const D3 o = g.found("origin") ? getPoint(g, "origin") : getPoint(g, "centre");
        // radius r, or (rx ry rz) for a spheroid (OpenFOAM v2412).
        D3 rk{0, 0, 0};
        if (g.found("radii")) {
            rk = getPoint(g, "radii");
        } else {
            const io::TokenList& rt = g.lookupStream("radius");
            if (rt.size() == 1) {
                const double r1 = g.get<double>("radius");
                rk = {r1, r1, r1};
            } else {
                rk = getPoint(g, "radius");
            }
        }
        const double r = std::max({rk[0], rk[1], rk[2]});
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
        for (const D3& x : v) addPoint(add(o, D3{rk[0] * x[0], rk[1] * x[1], rk[2] * x[2]}));
        s.faces = f;
    } else if (t == "box" || t == "searchableBox") {
        const D3 lo = getPoint(g, "min"), hi = getPoint(g, "max");
        // Each side a grid of quads (outward, split in two) about `edge`
        // across, sharing the points along the box's edges: layers grown
        // from the surface need points away from its corners (a box of
        // only corner points gets none).
        int n[3];
        for (int k = 0; k < 3; ++k) {
            const double L = hi[k] - lo[k];
            n[k] = edge > 0 && edge < 1e299
                       ? static_cast<int>(std::min(256.0, std::max(1.0, std::ceil(L / edge - 1e-9))))
                       : 1;
        }
        std::map<std::array<int, 3>, int> at;
        auto pt = [&](int i, int j, int k) {
            const std::array<int, 3> key{i, j, k};
            const auto it = at.find(key);
            if (it != at.end()) return it->second;
            const int id = addPoint({lo[0] + (hi[0] - lo[0]) * i / n[0], lo[1] + (hi[1] - lo[1]) * j / n[1],
                                     lo[2] + (hi[2] - lo[2]) * k / n[2]});
            at.emplace(key, id);
            return id;
        };
        // Side normal to axis a at index 0 or n[a]; u, v the other axes,
        // ordered so that the quads face out.
        for (int a = 0; a < 3; ++a)
            for (int side = 0; side < 2; ++side) {
                const int u = (a + 1) % 3, v = (a + 2) % 3;
                for (int i = 0; i < n[u]; ++i)
                    for (int j = 0; j < n[v]; ++j) {
                        int c[4][3];
                        const int du[4] = {0, 1, 1, 0}, dv[4] = {0, 0, 1, 1};
                        for (int q = 0; q < 4; ++q) {
                            c[q][a] = side ? n[a] : 0;
                            c[q][u] = i + du[q];
                            c[q][v] = j + dv[q];
                        }
                        int id[4];
                        for (int q = 0; q < 4; ++q) id[q] = pt(c[q][0], c[q][1], c[q][2]);
                        // (u, v, a) is right-handed: (u x v) = +a, out on the
                        // high side.
                        if (side) {
                            s.faces.push_back({id[0], id[1], id[2]});
                            s.faces.push_back({id[0], id[2], id[3]});
                        } else {
                            s.faces.push_back({id[0], id[2], id[1]});
                            s.faces.push_back({id[0], id[3], id[2]});
                        }
                    }
            }
    } else if (t == "cylinder" || t == "searchableCylinder") {
        D3 p1 = getPoint(g, "point1");
        const D3 p2 = getPoint(g, "point2");
        const double r = g.get<double>("radius");
        const D3 ax = sub(p2, p1);
        double L = std::sqrt(dot(ax, ax));
        const D3 e3 = mul(1.0 / L, ax);
        if (clip) {
            double t0 = 1e300, t1 = -1e300;
            for (int k = 0; k < 8; ++k) {
                const D3 c{(*clip)[k & 1 ? 1 : 0][0], (*clip)[k & 2 ? 1 : 0][1], (*clip)[k & 4 ? 1 : 0][2]};
                const double t = dot(sub(c, p1), e3);
                t0 = std::min(t0, t);
                t1 = std::max(t1, t);
            }
            t0 = std::max(t0, 0.0);
            t1 = std::min(t1, L);
            if (t1 > t0 && (t0 > 0 || t1 < L)) {
                p1 = add(p1, mul(t0, e3));
                L = t1 - t0;
            }
        }
        D3 e1 = std::abs(e3[0]) < 0.9 ? cross(e3, D3{1, 0, 0}) : cross(e3, D3{0, 1, 0});
        e1 = mul(1.0 / std::sqrt(dot(e1, e1)), e1);
        const D3 e2 = cross(e3, e1);
        const int nTheta = std::max(12, static_cast<int>(std::ceil(2 * M_PI * r / edge)));
        const double edgeL =
            edges ? std::abs(e3[0]) * (*edges)[0] + std::abs(e3[1]) * (*edges)[1] + std::abs(e3[2]) * (*edges)[2]
                  : edge;
        const int nL = std::max(1, static_cast<int>(std::ceil(L / std::max(edgeL, edge))));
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
            const D3 c = end ? add(p1, mul(L, e3)) : p1;
            int outer = end ? side[nL] : side[0];
            // A cap beyond the clip box is never meshed: one fan.
            bool beyond = false;
            // (On the box's side counts: clipped caps end there.)
            if (clip)
                for (int k = 0; k < 3; ++k)
                    beyond = beyond || c[k] <= (*clip)[0][k] + 1e-9 * L || c[k] >= (*clip)[1][k] - 1e-9 * L;
            for (int k = (beyond ? 1 : nR) - 1; k >= 0; --k) {
                if (k == 0) {
                    const int ci = addPoint(c);
                    for (int i = 0; i < nTheta; ++i) {
                        const int a = outer + i, b = outer + (i + 1) % nTheta;
                        s.faces.push_back(end ? std::array<int, 3>{a, b, ci} : std::array<int, 3>{b, a, ci});
                    }
                    break;
                }
                const int inner = ring(c, r * k / (beyond ? 1 : nR));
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
        int nInstance = 0;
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
            if (const io::Dictionary* tr0 = inst.findDict("transform")) {
                // OpenFOAM 13 nests it: transform { coordinateSystem { ... } }.
                const io::Dictionary* tr = tr0->findDict("coordinateSystem") ? tr0->findDict("coordinateSystem") : tr0;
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
            // Region names as OpenFOAM's collection gives them: merged, the
            // instance and its index ("seal_0"); otherwise the instance and
            // each member region ("seal_region0").
            if (merge) {
                s.regionNames.push_back(e->keyword() + "_" + std::to_string(nInstance));
            } else {
                for (std::size_t r = 0; r < mRegions; ++r) {
                    const std::string rn =
                        r < m.regionNames.size() && !m.regionNames[r].empty() ? m.regionNames[r] : "region0";
                    s.regionNames.push_back(e->keyword() + "_" + rn);
                }
            }
            ++nInstance;
            for (std::size_t f = 0; f < m.faces.size(); ++f) {
                auto tri = m.faces[f];
                for (int& q : tri) q += first;
                if (flip) std::swap(tri[1], tri[2]);
                s.faces.push_back(tri);
                const int mr = f < m.region.size() ? m.region[f] : 0;
                s.region.push_back(nReg0 + (merge ? 0 : mr));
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
    // On a zone surface (faceZone / cellZone): meshed as a sheet, its two
    // sides joined back into internal faces at the end.
    bool zone = false;
    // Layered triangles of the offset surface: +1 / -1 where the fluid is
    // on the side the normal points to / away from (0: unknown).
    signed char fluidSide = 0;
    // Layered with mitred corners (layerControls mitreEdges): its convex
    // edges stay sharp in the cut.
    bool mitred = false;
    // With mitreFlatSpan: bit k set where corner p[k] was mitred; then only
    // edges with both ends mitred stay sharp.
    unsigned char mitredCorners = 0;
    bool mitreByCorner = false;
    // The refinement surface it came from (its first triangle's index), or -1.
    int surface = -1;
    // Closed parts (triangles joined by shared corners, every edge used
    // twice): +1 / -1 where the normal points out of / into the part; 0 for
    // open parts, sheets and zones. Crossings of a closed part count in
    // and out, so a point inside two overlapping parts (a blade pushed
    // into a hub) stays solid; the rest flip the inside/outside parity.
    signed char outward = 0;
    int part = -1;
};

// Triangles binned on a uniform grid for box queries.
class TriangleGrid {
public:
    TriangleGrid(const std::vector<Triangle>& tris, const D3& lo, const D3& hi, double cell) : tris_(tris), lo_(lo) {
        for (int k = 0; k < 3; ++k) n_[k] = std::max(1, static_cast<int>(std::ceil((hi[k] - lo[k]) / cell)));
        h_ = cell;
        // Only the bins a triangle meets are stored (a dense list per bin
        // over the domain took 24 bytes a bin: 240 MB on motorBike, twice
        // over with layers): (bin, triangle) pairs, sorted by bin into one
        // list, and a hash table from bin to its range.
        std::vector<std::pair<std::uint64_t, int>> pairs;
        for (std::size_t t = 0; t < tris.size(); ++t) {
            // Triangles more than a bin beyond the grid are never found.
            bool beyond = false;
            for (int q = 0; q < 3; ++q)
                beyond = beyond || tris[t].hi[q] < lo[q] - cell || tris[t].lo[q] > lo[q] + n_[q] * cell + cell;
            if (beyond) continue;
            std::array<int, 3> a{}, b{};
            range(tris[t].lo, tris[t].hi, a, b);
            // A triangle across many bins (long and slanted) goes only to
            // the bins it meets, not to all of its bounding box's.
            const long nb = static_cast<long>(b[0] - a[0] + 1) * (b[1] - a[1] + 1) * (b[2] - a[2] + 1);
            for (int k = a[2]; k <= b[2]; ++k)
                for (int j = a[1]; j <= b[1]; ++j)
                    for (int i = a[0]; i <= b[0]; ++i) {
                        if (nb > 64) {
                            const double e = 1e-6 * cell;
                            const D3 bl{lo[0] + i * cell - e, lo[1] + j * cell - e, lo[2] + k * cell - e};
                            const D3 bh{lo[0] + (i + 1) * cell + e, lo[1] + (j + 1) * cell + e,
                                        lo[2] + (k + 1) * cell + e};
                            // Edge bins reach out to everything beyond.
                            D3 ql = bl, qh = bh;
                            const std::array<int, 3> ijk{i, j, k};
                            for (int q = 0; q < 3; ++q) {
                                if (ijk[static_cast<std::size_t>(q)] == 0) ql[q] = std::min(ql[q], tris[t].lo[q] - e);
                                if (ijk[static_cast<std::size_t>(q)] == n_[q] - 1)
                                    qh[q] = std::max(qh[q], tris[t].hi[q] + e);
                            }
                            if (!triBoxOverlap(ql, qh, tris[t].p[0], tris[t].p[1], tris[t].p[2])) continue;
                        }
                        pairs.emplace_back(bin(i, j, k), static_cast<int>(t));
                    }
        }
        std::stable_sort(pairs.begin(), pairs.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        tri_.resize(pairs.size());
        std::size_t nKeys = 0;
        for (std::size_t q = 0; q < pairs.size(); ++q) {
            tri_[q] = pairs[q].second;
            nKeys += q == 0 || pairs[q].first != pairs[q - 1].first;
        }
        std::size_t cap = 16;
        while (cap < 2 * nKeys) cap *= 2;
        mask_ = cap - 1;
        key_.assign(cap, kEmpty);
        begin_.assign(cap, 0);
        end_.assign(cap, 0);
        for (std::size_t q = 0; q < pairs.size();) {
            std::size_t r = q;
            while (r < pairs.size() && pairs[r].first == pairs[q].first) ++r;
            std::size_t h = slot(pairs[q].first);
            while (key_[h] != kEmpty) h = (h + 1) & mask_;
            key_[h] = pairs[q].first;
            begin_[h] = q;
            end_[h] = r;
            q = r;
        }
    }
    // Triangles overlapping the box, in increasing order. Safe to call
    // from several threads at once.
    void query(const D3& lo, const D3& hi, std::vector<int>& out) const {
        out.clear();
        std::array<int, 3> a{}, b{};
        range(lo, hi, a, b);
        // Triangles whose bounding box misses the box are dropped as they
        // are gathered, so that only the few left are sorted. A bin's list
        // is in increasing order already, so one bin needs no sort.
        int nBins = 0;
        for (int k = a[2]; k <= b[2]; ++k)
            for (int j = a[1]; j <= b[1]; ++j)
                for (int i = a[0]; i <= b[0]; ++i) {
                    const std::uint64_t key = bin(i, j, k);
                    for (std::size_t h = slot(key); key_[h] != kEmpty; h = (h + 1) & mask_)
                        if (key_[h] == key) {
                            const std::size_t n0 = out.size();
                            for (std::size_t q = begin_[h]; q < end_[h]; ++q) {
                                const Triangle& tr = tris_[static_cast<std::size_t>(tri_[q])];
                                bool apart = false;
                                for (int r = 0; r < 3; ++r) apart = apart || tr.lo[r] > hi[r] || tr.hi[r] < lo[r];
                                if (!apart) out.push_back(tri_[q]);
                            }
                            nBins += out.size() > n0;
                            break;
                        }
                }
        if (nBins > 1) {
            std::sort(out.begin(), out.end());
            out.erase(std::unique(out.begin(), out.end()), out.end());
        }
        std::size_t n = 0;
        for (int t : out) {
            const Triangle& tr = tris_[static_cast<std::size_t>(t)];
            if (triBoxOverlap(lo, hi, tr.p[0], tr.p[1], tr.p[2])) out[n++] = t;
        }
        out.resize(n);
    }
    // Those of cand (a query's result over a box holding this one) that
    // overlap the box: the same as query over it, without the bins.
    void filter(const std::vector<int>& cand, const D3& lo, const D3& hi, std::vector<int>& out) const {
        out.clear();
        for (int t : cand) {
            const Triangle& tr = tris_[static_cast<std::size_t>(t)];
            bool apart = false;
            for (int q = 0; q < 3; ++q) apart = apart || tr.lo[q] > hi[q] || tr.hi[q] < lo[q];
            if (!apart && triBoxOverlap(lo, hi, tr.p[0], tr.p[1], tr.p[2])) out.push_back(t);
        }
    }

private:
    static constexpr std::uint64_t kEmpty = ~std::uint64_t{0};
    std::size_t slot(std::uint64_t key) const {
        return static_cast<std::size_t>((key * 0x9E3779B97F4A7C15ULL) >> 17) & mask_;
    }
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
    std::vector<int> tri_;  // triangles of every stored bin, bin after bin
    std::vector<std::uint64_t> key_;
    std::vector<std::size_t> begin_, end_;
    std::size_t mask_ = 0;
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

// A refinement region on any closed shape, or any region in mode outside or
// distance (snappyHexMesh's shells): cubes whose centre is inside (outside)
// the shape go to `levels[0].second`; in mode distance, to the level of
// the nearest distance band (distance, level) holding the centre.
struct RefinementShell {
    std::string name;
    int mode = 0;                                // 0 inside, 1 outside, 2 distance
    std::vector<std::pair<double, int>> levels;  // by distance, increasing
    std::vector<Triangle> tris;
    D3 lo{0, 0, 0}, hi{0, 0, 0};
    std::unique_ptr<TriangleGrid> grid;
    int maxLevel() const {
        int m = 0;
        for (const auto& dl : levels) m = std::max(m, dl.second);
        return m;
    }
    // Inside by the parity of crossings along a ray towards +x (slightly
    // tilted, off lattice planes and triangle edges).
    bool inside(const D3& c, std::vector<int>& hits) const {
        for (int k = 0; k < 3; ++k)
            if (c[k] < lo[k] || c[k] > hi[k]) return false;
        const double len = hi[0] - c[0] + 1e-6 * (hi[0] - lo[0]) + 1e-300;
        const D3 dv{len, 3.7e-4 * len, 1.9e-4 * len};
        const D3 e = add(c, dv);
        D3 ql, qh;
        for (int k = 0; k < 3; ++k) {
            ql[k] = std::min(c[k], e[k]);
            qh[k] = std::max(c[k], e[k]);
        }
        grid->query(ql, qh, hits);
        int n = 0;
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
            if (sp > 0 && sp <= 1) ++n;
        }
        return n % 2 == 1;
    }
    // Distance from c to the surface, if below `reach` (else `reach`).
    double distance(const D3& c, double reach, std::vector<int>& hits) const {
        D3 ql, qh;
        for (int k = 0; k < 3; ++k) {
            if (c[k] < lo[k] - reach || c[k] > hi[k] + reach) return reach;
            ql[k] = c[k] - reach;
            qh[k] = c[k] + reach;
        }
        grid->query(ql, qh, hits);
        double best = reach * reach;
        for (int t : hits) {
            const Triangle& tr = tris[static_cast<std::size_t>(t)];
            const D3 d = sub(closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]), c);
            best = std::min(best, dot(d, d));
        }
        return std::sqrt(best);
    }
};

// A refinement region's (distance, level) bands: `levels ((d l) ...)`, or
// `level l` (mode inside or outside: any distance).
std::vector<std::pair<double, int>> shellLevels(const io::Dictionary& d, const std::string& where) {
    std::vector<std::pair<double, int>> out;
    if (d.found("levels")) {
        std::vector<double> v;
        for (const io::Token& t : d.lookupStream("levels"))
            if (t.isNumber()) v.push_back(t.number());
        if (v.empty() || v.size() % 2) throw std::runtime_error(where + ": levels must be ((distance level) ...)");
        for (std::size_t i = 0; i + 1 < v.size(); i += 2)
            out.emplace_back(v[i], static_cast<int>(std::lround(v[i + 1])));
    } else {
        out.emplace_back(1e300, static_cast<int>(std::lround(d.get<double>("level"))));
    }
    std::sort(out.begin(), out.end());
    return out;
}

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

// A face's point loop with room for six points in place: the cut makes
// tens of millions of faces, nearly all with six points or fewer, and a
// heap block for each (with the gaps freeing them leaves) was most of the
// cut's memory.
class FaceLoop {
public:
    static constexpr std::uint32_t kInline = 6;
    FaceLoop() = default;
    FaceLoop(const std::vector<label>& v) { assign(v.data(), v.data() + v.size()); }
    FaceLoop(std::initializer_list<label> v) { assign(v.begin(), v.end()); }
    FaceLoop(const FaceLoop& o) { assign(o.begin(), o.end()); }
    FaceLoop(FaceLoop&& o) noexcept { take(o); }
    FaceLoop& operator=(const FaceLoop& o) {
        if (this != &o) assign(o.begin(), o.end());
        return *this;
    }
    FaceLoop& operator=(FaceLoop&& o) noexcept {
        if (this != &o) {
            release();
            take(o);
        }
        return *this;
    }
    FaceLoop& operator=(const std::vector<label>& v) {
        assign(v.data(), v.data() + v.size());
        return *this;
    }
    ~FaceLoop() { release(); }
    explicit operator std::vector<label>() const { return std::vector<label>(begin(), end()); }
    std::size_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    label* data() { return heap_ ? heap_ : buf_; }
    const label* data() const { return heap_ ? heap_ : buf_; }
    label* begin() { return data(); }
    label* end() { return data() + n_; }
    const label* begin() const { return data(); }
    const label* end() const { return data() + n_; }
    label& operator[](std::size_t i) { return data()[i]; }
    const label& operator[](std::size_t i) const { return data()[i]; }
    label& front() { return data()[0]; }
    const label& front() const { return data()[0]; }
    label& back() { return data()[n_ - 1]; }
    const label& back() const { return data()[n_ - 1]; }
    void clear() { n_ = 0; }
    void reserve(std::size_t n) {
        if (n <= cap()) return;
        label* h = new label[n];
        std::copy(begin(), end(), h);
        delete[] heap_;
        heap_ = h;
        cap_ = static_cast<std::uint32_t>(n);
    }
    void push_back(label x) {
        if (n_ == cap()) reserve(2 * cap());
        data()[n_++] = x;
    }
    template <class It>
    void assign(It b, It e) {
        n_ = 0;
        reserve(static_cast<std::size_t>(std::distance(b, e)));
        for (; b != e; ++b) data()[n_++] = *b;
    }

private:
    std::size_t cap() const { return heap_ ? cap_ : kInline; }
    void release() {
        delete[] heap_;
        heap_ = nullptr;
        cap_ = 0;
        n_ = 0;
    }
    void take(FaceLoop& o) {
        n_ = o.n_;
        cap_ = o.cap_;
        heap_ = o.heap_;
        if (!heap_) std::copy(o.buf_, o.buf_ + n_, buf_);
        o.heap_ = nullptr;
        o.cap_ = 0;
        o.n_ = 0;
    }
    label buf_[kInline];
    std::uint32_t n_ = 0, cap_ = 0;
    label* heap_ = nullptr;
};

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
                invertedWalls = 0, cornerSnapped = 0, cornerCells = 0, skewJoined = 0, skewMerged = 0,
                sheetFallback = 0, sheetWallSplits = 0, featurePoints = 0, featureSplits = 0, tangentSides = 0,
                zoneMerged = 0;
    std::vector<long> splitLeaves;  // cubes split in two along a corner
};

// Crossings of the segment a-b with the surface: parameters t in (0, 1)
// from a, sorted, near-duplicates (shared triangle edges) merged. Thin
// sheets (Triangle::twin) go to `sheet` instead, once per pair, with the
// triangle of the pair that has the lower index.
void segmentCrossings(const TriangleGrid& grid, const std::vector<Triangle>& tris, const D3& a, const D3& b,
                      std::vector<double>& ts, std::vector<int>& hits, std::vector<std::pair<double, int>>& sheet,
                      int* depth = nullptr, bool* openOdd = nullptr) {
    ts.clear();
    sheet.clear();
    // Closed-part crossings from a to b: (position, +1 in / -1 out),
    // coincident ones of one part counted once.
    std::vector<std::array<double, 3>> inOut;  // position, part, +1 / -1
    std::vector<double> openTs;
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
        if (tr.twin < 0) {
            ts.push_back(s);
            if (depth) {
                if (tr.outward != 0)
                    inOut.push_back({s, static_cast<double>(tr.part), dot(tr.normal, d) * tr.outward < 0 ? 1.0 : -1.0});
                else
                    openTs.push_back(s);
            }
        } else if (t < tr.twin)
            sheet.emplace_back(s, t);
    }
    if (depth) {
        // Coincident crossings of one part (a ray through a shared edge)
        // count once.
        std::sort(inOut.begin(), inOut.end(),
                  [](const auto& x, const auto& y) { return x[1] != y[1] ? x[1] < y[1] : x[0] < y[0]; });
        *depth = 0;
        for (std::size_t i = 0; i < inOut.size(); ++i)
            if (i == 0 || inOut[i][1] != inOut[i - 1][1] || inOut[i][0] - inOut[i - 1][0] >= 1e-10 ||
                inOut[i][2] != inOut[i - 1][2])
                *depth += static_cast<int>(inOut[i][2]);
        std::sort(openTs.begin(), openTs.end());
        openTs.erase(
            std::unique(openTs.begin(), openTs.end(), [](double x, double y) { return std::abs(x - y) < 1e-10; }),
            openTs.end());
        if (openOdd) *openOdd = openTs.size() % 2 == 1;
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

// The uncut face neighbours of each uncut cube (none for a cut one):
// those of cube l are nbList[nbBegin[l] .. nbBegin[l + 1]). The octree
// lookups are most of a flood's work, so they are made on all threads.
void uncutNeighbours(const mesher::Octree& tree, const std::vector<char>& cut, std::vector<std::uint32_t>& nbBegin,
                     std::vector<std::uint32_t>& nbList) {
    const std::size_t nLeaves = tree.size();
    nbBegin.assign(nLeaves + 1, 0);
    nbList.clear();
    {
        constexpr std::size_t kChunks = 64;
        std::vector<std::vector<std::uint32_t>> part(kChunks);
#pragma omp parallel for schedule(dynamic, 1)
        for (long long ch = 0; ch < static_cast<long long>(kChunks); ++ch) {
            const std::size_t l0 = nLeaves * static_cast<std::size_t>(ch) / kChunks;
            const std::size_t l1 = nLeaves * static_cast<std::size_t>(ch + 1) / kChunks;
            std::vector<std::size_t> nb;
            auto& mine = part[static_cast<std::size_t>(ch)];
            for (std::size_t l = l0; l < l1; ++l) {
                if (!cut[l])
                    for (int d = 0; d < 6; ++d) {
                        tree.neighbours(l, d, nb);
                        for (std::size_t n : nb)
                            if (!cut[n]) mine.push_back(static_cast<std::uint32_t>(n));
                    }
                nbBegin[l + 1] = static_cast<std::uint32_t>(mine.size());
            }
        }
        std::vector<std::size_t> start(kChunks + 1, 0);
        for (std::size_t ch = 0; ch < kChunks; ++ch) start[ch + 1] = start[ch] + part[ch].size();
        nbList.resize(start[kChunks]);
#pragma omp parallel for schedule(dynamic, 1)
        for (long long ch = 0; ch < static_cast<long long>(kChunks); ++ch) {
            const auto c = static_cast<std::size_t>(ch);
            const std::size_t l0 = nLeaves * c / kChunks, l1 = nLeaves * (c + 1) / kChunks;
            for (std::size_t l = l0; l < l1; ++l) nbBegin[l + 1] += static_cast<std::uint32_t>(start[c]);
            std::copy(part[c].begin(), part[c].end(), nbList.begin() + static_cast<std::ptrdiff_t>(start[c]));
            std::vector<std::uint32_t>().swap(part[c]);
        }
    }
}

PolyMesh cutCellMesh(const mesher::Octree& tree, const std::vector<char>& cut, long seed, TriangleGrid& grid,
                     const std::vector<Triangle>& tris, const std::vector<std::string>& patchNames,
                     const std::vector<std::string>& patchTypes, double clampFraction, double snapFraction,
                     double minVolumeFraction, int wallFanPoints, const std::set<mesher::Lattice>& noSnap,
                     CutStats& stats, std::vector<double>& cellSize, double featureAngle,
                     const std::set<long>& noCornerSplit) {
    static const bool timing = env::flag("VELA_PHC_TIMING", false);
    auto tPrev = std::chrono::steady_clock::now();
    // Patches of zone surfaces: their walls are joined in pairs at the end,
    // so no pass may change one side alone.
    std::vector<char> zonePatch(patchNames.size(), 0);
    for (const Triangle& t : tris)
        if (t.zone) zonePatch[static_cast<std::size_t>(t.patch)] = 1;
    // Sharp edges: triangle edges shared by two triangles of one surface
    // (sheets: of one side) whose normals turn by more than featureAngle,
    // or whose patches differ. Where one crosses a cube face, the face's
    // chord is bent through the crossing, and the wall is split there, so
    // the cut keeps the edge instead of cutting across it.
    struct FeatureEdge {
        D3 a, b;
        bool sheet;
        D3 n1, n2;  // unit normals of the two triangles (planes through a)
    };
    std::vector<FeatureEdge> features;
    std::vector<std::vector<int>> triFeatures;
    if (featureAngle > 0) {
        const double cosF = std::cos(featureAngle * 3.14159265358979323846 / 180.0);
        struct EdgeAt {
            std::array<double, 6> k;
            int group;
            bool operator==(const EdgeAt& o) const { return k == o.k && group == o.group; }
        };
        struct EdgeAtHash {
            std::size_t operator()(const EdgeAt& e) const {
                std::size_t h = std::hash<int>()(e.group);
                for (double x : e.k) h = h * 1000003u ^ std::hash<double>()(x);
                return h;
            }
        };
        std::unordered_map<EdgeAt, std::vector<std::pair<int, bool>>, EdgeAtHash> edgeTris;
        edgeTris.reserve(tris.size() * 2);
        for (std::size_t t = 0; t < tris.size(); ++t) {
            const Triangle& tr = tris[t];
            if (tr.twin >= 0 && static_cast<std::size_t>(tr.twin) < t) continue;  // one side of a sheet
            const int group = tr.twin >= 0 ? tr.patch : -1;
            for (int k = 0; k < 3; ++k) {
                const D3& a = tr.p[k];
                const D3& b = tr.p[(k + 1) % 3];
                const bool fwd = a < b;
                const D3& lo = fwd ? a : b;
                const D3& hi = fwd ? b : a;
                edgeTris[EdgeAt{{lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]}, group}].emplace_back(static_cast<int>(t),
                                                                                                 fwd);
            }
        }
        triFeatures.resize(tris.size());
        auto unitNormal = [&](const Triangle& tr) {
            const D3 n = cross(sub(tr.p[1], tr.p[0]), sub(tr.p[2], tr.p[0]));
            const double m = std::sqrt(dot(n, n));
            return m > 0 ? mul(1.0 / m, n) : D3{0, 0, 0};
        };
        for (const auto& [e, ts] : edgeTris) {
            if (ts.size() != 2) continue;
            const Triangle& t1 = tris[static_cast<std::size_t>(ts[0].first)];
            const Triangle& t2 = tris[static_cast<std::size_t>(ts[1].first)];
            if (t1.zone != t2.zone) continue;
            D3 n2 = unitNormal(t2);
            if (ts[0].second == ts[1].second) n2 = mul(-1.0, n2);  // opposite orientations
            if (t1.patch == t2.patch && dot(unitNormal(t1), n2) >= cosF) continue;
            // On a layered offset surface, not where the solid is convex
            // (the fluid wraps round the edge): the wall there stays one
            // face, and a bent one keeps the layer columns from forming.
            const auto& ek = e.k;  // (a lambda cannot capture a structured binding before C++20)
            auto mitredEdge = [&](const Triangle& tr) {
                if (!tr.mitred) return false;
                if (!tr.mitreByCorner) return true;
                int n = 0;
                for (int k = 0; k < 3; ++k)
                    if ((tr.mitredCorners >> k & 1u) &&
                        (tr.p[k] == D3{ek[0], ek[1], ek[2]} || tr.p[k] == D3{ek[3], ek[4], ek[5]}))
                        ++n;
                return n == 2;
            };
            // With mitreFlatSpan only the mitred (flat-sided) edges of the
            // offset surface stay sharp, convex or not.
            if (t1.fluidSide != 0 && t2.fluidSide != 0 && t1.mitreByCorner && t2.mitreByCorner &&
                !(mitredEdge(t1) && mitredEdge(t2)))
                continue;
            if (t1.fluidSide != 0 && t2.fluidSide != 0 && !(mitredEdge(t1) && mitredEdge(t2))) {
                const D3 n1f = mul(static_cast<double>(t1.fluidSide), unitNormal(t1));
                D3 far = t2.p[0];
                for (const D3& q : t2.p)
                    if (q != D3{e.k[0], e.k[1], e.k[2]} && q != D3{e.k[3], e.k[4], e.k[5]}) far = q;
                if (dot(sub(far, D3{e.k[0], e.k[1], e.k[2]}), n1f) < 0) continue;
            }
            const int f = static_cast<int>(features.size());
            features.push_back(
                {{e.k[0], e.k[1], e.k[2]}, {e.k[3], e.k[4], e.k[5]}, t1.twin >= 0, unitNormal(t1), unitNormal(t2)});
            triFeatures[static_cast<std::size_t>(ts[0].first)].push_back(f);
            triFeatures[static_cast<std::size_t>(ts[1].first)].push_back(f);
        }
    }
    auto stage = [&](const char* name) {
        if (!timing) return;
        const auto t = std::chrono::steady_clock::now();
        long rssKb = 0;  // resident memory (Linux)
        if (std::FILE* f = std::fopen("/proc/self/status", "r")) {
            char line[256];
            while (std::fgets(line, sizeof line, f))
                if (std::sscanf(line, "VmRSS: %ld", &rssKb) == 1) break;
            std::fclose(f);
        }
        std::cerr << "  [cut cells] " << name << " " << std::chrono::duration<double>(t - tPrev).count() << " s, "
                  << rssKb / 1024 << " MB resident\n";
        tPrev = t;
    };
    using mesher::Lattice;
    const std::size_t nLeaves = tree.size();
    std::vector<int> hits;
    std::vector<double> ts;

    stage("before Pieces of the cut cubes");
    // Pieces of the cut cubes.
    std::vector<std::vector<mesher::Octree::Piece>> pieces(nLeaves);
#pragma omp parallel for schedule(dynamic, 256)
    for (long long li = 0; li < static_cast<long long>(nLeaves); ++li) {
        const auto l = static_cast<std::size_t>(li);
        if (cut[l]) tree.facePieces(l, pieces[l]);
    }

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
        // Uncut neighbours of each uncut cube, found on all threads, then
        // the flood in order.
        std::vector<std::uint32_t> nbBegin, nbList;
        uncutNeighbours(tree, cut, nbBegin, nbList);
        std::vector<std::size_t> stack;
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
                for (std::uint32_t i = nbBegin[l]; i < nbBegin[l + 1]; ++i) {
                    const std::size_t n = nbList[i];
                    if (region[n] < 0) {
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
    // Closed parts entered (+) / left (-) from the smaller end to the
    // larger, and whether open surfaces are crossed an odd number of times.
    std::unordered_map<EdgeKey, std::pair<int, bool>, EdgeKeyHash> edgeDepth;
    // Edges a thin sheet crosses once: the crossing (from the smaller end)
    // and the sheet triangle.
    std::unordered_map<EdgeKey, std::pair<double, int>, EdgeKeyHash> edgeSheet;
    std::vector<std::pair<double, int>> sheetTs;
    auto ekey = [](const Lattice& a, const Lattice& b) { return a < b ? EdgeKey{a, b} : EdgeKey{b, a}; };
    // The edges in first-seen order; their crossings are found on all
    // threads, then stored in that order.
    std::vector<EdgeKey> edgeOrder;
    std::vector<char> edgeFromFirst;  // the edge was first seen from k.first
    {
        std::unordered_set<EdgeKey, EdgeKeyHash> seen;
        std::size_t nSides = 0;
        for (std::size_t l = 0; l < nLeaves; ++l)
            for (const auto& pc : pieces[l]) nSides += pc.v.size();
        seen.reserve(nSides / 2 + 1);  // most edges are on two pieces
        edgeOrder.reserve(nSides / 2 + 1);
        edgeFromFirst.reserve(nSides / 2 + 1);
        for (std::size_t l = 0; l < nLeaves; ++l)
            for (const auto& pc : pieces[l]) {
                const std::size_t m = pc.v.size();
                for (std::size_t i = 0; i < m; ++i) {
                    const EdgeKey k = ekey(pc.v[i], pc.v[(i + 1) % m]);
                    if (seen.insert(k).second) {
                        edgeOrder.push_back(k);
                        edgeFromFirst.push_back(pc.v[i] == k.first);
                    }
                }
            }
    }
    {
        const std::size_t nE = edgeOrder.size();
        std::vector<std::vector<double>> edgeTs(nE);
        std::vector<std::pair<double, int>> edgeOneSheet(nE, {0.0, -1});
        std::vector<int> edgeIn(nE, 0);
        std::vector<char> edgeOpenOdd(nE, 0);
#pragma omp parallel
        {
            std::vector<int> hitsHere;
            std::vector<std::pair<double, int>> sheetHere;
#pragma omp for schedule(dynamic, 1024)
            for (long long ei = 0; ei < static_cast<long long>(nE); ++ei) {
                const auto e = static_cast<std::size_t>(ei);
                const EdgeKey& k = edgeOrder[e];
                bool odd = false;
                segmentCrossings(grid, tris, tree.point(k.first), tree.point(k.second), edgeTs[e], hitsHere, sheetHere,
                                 &edgeIn[e], &odd);
                edgeOpenOdd[e] = odd;
                if (sheetHere.size() == 1) edgeOneSheet[e] = sheetHere.front();
            }
        }
        edgeT.reserve(nE);
        for (std::size_t e = 0; e < nE; ++e) {
            const EdgeKey& k = edgeOrder[e];
            edgeT.emplace(k, std::move(edgeTs[e]));
            if (edgeIn[e] != 0 || edgeOpenOdd[e]) edgeDepth.emplace(k, std::make_pair(edgeIn[e], edgeOpenOdd[e] != 0));
            if (edgeOneSheet[e].second >= 0) edgeSheet.emplace(k, edgeOneSheet[e]);
            const Lattice& a = edgeFromFirst[e] ? k.first : k.second;
            const Lattice& b = edgeFromFirst[e] ? k.second : k.first;
            adj[a].push_back(b);
            adj[b].push_back(a);
        }
    }
    for (std::size_t l = 0; l < nLeaves; ++l)
        for (const auto& pc : pieces[l]) {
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
    cls.reserve(adj.size());  // a class per point of the cut cubes
    std::vector<Lattice> queue;
    // Points spread from a fluid seed keep how many closed parts they are
    // inside (relative to the seed) and the parity of the open surfaces
    // crossed: fluid when both are 0. Points spread from a solid seed only
    // know their class, which flips on an odd number of crossings.
    std::unordered_map<Lattice, std::pair<int, bool>, LatticeKeyHash> depthOf;  // parts inside, open parity
    auto spread = [&]() {
        for (std::size_t qi = 0; qi < queue.size(); ++qi) {
            const Lattice p = queue[qi];
            const signed char c = cls[p];
            const auto dp = depthOf.find(p);
            const bool known = dp != depthOf.end() || c == 1;
            const std::pair<int, bool> sp = dp != depthOf.end() ? dp->second : std::make_pair(0, false);
            for (const Lattice& q : adj[p]) {
                if (cls.count(q)) continue;
                const EdgeKey k = ekey(p, q);
                if (!known) {
                    const bool odd = edgeT[k].size() % 2 == 1;
                    cls[q] = odd ? static_cast<signed char>(1 - c) : c;
                } else {
                    std::pair<int, bool> sq = sp;
                    if (const auto it = edgeDepth.find(k); it != edgeDepth.end()) {
                        sq.first += k.first == p ? it->second.first : -it->second.first;
                        sq.second = sq.second != it->second.second;
                    }
                    // (0, even) is a fluid point's, known from its class.
                    if (sq.first != 0 || sq.second) depthOf[q] = sq;
                    cls[q] = sq.first == 0 && !sq.second ? 1 : 0;
                }
                queue.push_back(q);
            }
        }
    };
    for (const Lattice& p : regionPoints[static_cast<std::size_t>(region[static_cast<std::size_t>(seed)])])
        if (cls.emplace(p, 1).second) queue.push_back(p);
    spread();
    // Regions the spread reached get their class; a region behind them
    // (inside a zone surface inside another) is reached by spreading again
    // from the points of the regions found, until none is new.
    std::vector<char> decided(regionLeaves.size(), 0);
    decided[static_cast<std::size_t>(region[static_cast<std::size_t>(seed)])] = 1;
    for (bool grew = true; grew;) {
        grew = false;
        std::vector<std::size_t> found;
        for (std::size_t r = 0; r < regionLeaves.size(); ++r) {
            if (decided[r]) continue;
            std::size_t fluid = 0, solid = 0;
            for (const Lattice& p : regionPoints[r]) {
                const auto it = cls.find(p);
                if (it == cls.end()) continue;
                ++(it->second == 1 ? fluid : solid);
            }
            if (fluid + solid == 0) continue;
            decided[r] = 1;
            found.push_back(r);
            if (fluid > solid) {
                regionClass[r] = 1;
                stats.pockets += regionLeaves[r].size();
            }
        }
        queue.clear();
        for (std::size_t r : found)
            if (regionClass[r] == 1)
                for (const Lattice& p : regionPoints[r])
                    if (cls.emplace(p, 1).second) queue.push_back(p);
        if (!queue.empty()) {
            spread();
            grew = true;
        }
    }
    cls.clear();
    depthOf.clear();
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
    const bool splitCorners = featureAngle > 0;  // with sharp edges: corner cubes split in two
    if (snapFraction > 0)
        for (const auto& [p, nbrs] : adj) {
            const auto cp = cls.find(p);
            if (cp == cls.end() || noSnap.count(p)) continue;
            D3 sum{0, 0, 0};
            int n = 0;
            double meanFrom = 0;
            bool near = true;
            std::vector<D3> xs;  // the crossings (for snapping onto a sharp corner)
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
                xs.push_back(add(a, mul(s, sub(b, a))));
                sum = add(sum, xs.back());
                ++n;
            }
            if (!(near && n > 0 && meanFrom < snapFraction * n)) continue;
            D3 target = mul(1.0 / n, sum);
            // Crossings on surfaces that meet at a sharp edge (a box's roof
            // and side, for the point beside the corner): their mean lies on
            // neither, and the walls through it lean across the corner.
            // Snap onto the corner instead: the point nearest the mean on
            // all the crossings' planes (least squares, the mean as a weak
            // tie-break along the edge), if it is within half an edge.
            if (featureAngle > 0 && n >= 2) {
                const D3 p0 = tree.point(p);
                const D3 d0 = sub(tree.point(nbrs.front()), p0);
                const double hEdge = std::sqrt(dot(d0, d0));
                std::vector<D3> nrm(xs.size(), D3{0, 0, 0});
                std::vector<int> near3;
                bool zoneNear = false;  // zone surfaces keep the mean (their walls are joined in pairs)
                for (std::size_t i = 0; i < xs.size(); ++i) {
                    const D3 e{1e-6 * hEdge, 1e-6 * hEdge, 1e-6 * hEdge};
                    grid.query(sub(xs[i], e), add(xs[i], e), near3);
                    double best = std::numeric_limits<double>::max();
                    for (int t : near3) {
                        const Triangle& tr = tris[static_cast<std::size_t>(t)];
                        const D3 c = closestOnTriangle(xs[i], tr.p[0], tr.p[1], tr.p[2]);
                        const double d2 = dot(sub(c, xs[i]), sub(c, xs[i]));
                        if (d2 < 1e-12 * hEdge * hEdge) zoneNear = zoneNear || tr.zone;
                        if (d2 < best) {
                            best = d2;
                            const D3 nn = cross(sub(tr.p[1], tr.p[0]), sub(tr.p[2], tr.p[0]));
                            nrm[i] = mul(1.0 / std::max(1e-300, std::sqrt(dot(nn, nn))), nn);
                        }
                    }
                }
                const double cosF = std::cos(featureAngle * 3.14159265358979323846 / 180.0);
                bool sharp = false;
                for (std::size_t i = 0; i < xs.size() && !sharp && !zoneNear; ++i)
                    for (std::size_t j = i + 1; j < xs.size() && !sharp; ++j)
                        sharp = dot(nrm[i], nrm[i]) > 0.5 && dot(nrm[j], nrm[j]) > 0.5 &&
                                std::abs(dot(nrm[i], nrm[j])) < cosF;
                if (sharp) {
                    // (sum n n^T + w I) x = sum n (n.c) + w mean
                    const double w = 1e-6;
                    std::array<std::array<double, 3>, 3> M{{{w, 0, 0}, {0, w, 0}, {0, 0, w}}};
                    D3 r = mul(w, target);
                    for (std::size_t i = 0; i < xs.size(); ++i) {
                        const double nc = dot(nrm[i], xs[i]);
                        for (int u = 0; u < 3; ++u) {
                            r[u] += nrm[i][u] * nc;
                            for (int v = 0; v < 3; ++v) M[u][v] += nrm[i][u] * nrm[i][v];
                        }
                    }
                    auto det3 = [](const std::array<std::array<double, 3>, 3>& A) {
                        return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
                               A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
                               A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
                    };
                    const double det = det3(M);
                    if (std::abs(det) > 1e-300) {
                        D3 x;
                        for (int u = 0; u < 3; ++u) {
                            auto Mu = M;
                            for (int a2 = 0; a2 < 3; ++a2) Mu[a2][u] = r[a2];
                            x[u] = det3(Mu) / det;
                        }
                        if (dot(sub(x, p0), sub(x, p0)) < 0.25 * hEdge * hEdge) {
                            target = x;
                            ++stats.cornerSnapped;
                        }
                    }
                }
            }
            snapped.emplace(p, target);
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
    latticeId.reserve(nLeaves + nLeaves / 4);  // about one corner point per cube
    std::vector<char> isSheetPoint;            // on a sheet: crossings, sheet-snapped points
    std::vector<char> isZoneCrossing;          // a sheet crossing of a zone surface
    // Where a point not yet numbered goes, and whether it is snapped (1)
    // or a sheet point (2), looked up with blockIds.
    struct NewPoint {
        D3 x;
        char kind;
    };
    auto latId = [&](const Lattice& p) {
        // Looked up first: emplace builds a node even when the key exists.
        if (const auto found = latticeId.find(p); found != latticeId.end()) return found->second;
        const auto [it, added] = latticeId.emplace(p, static_cast<label>(points.size()));
        if (added) {
            if (!edgeSheet.empty()) latOf.emplace(it->second, p);  // read by sheetOn alone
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
    // latId for a point whose place was looked up beforehand.
    auto latIdKnown = [&](const Lattice& p, const NewPoint& np) {
        const auto [it, added] = latticeId.try_emplace(p, static_cast<label>(points.size()));
        if (added) {
            if (!edgeSheet.empty()) latOf.emplace(it->second, p);
            points.push_back(np.x);
            pointOn.push_back(np.kind != 0);
            if (np.kind == 2) {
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
    // Per point id: 1 if it is a lattice point at an end of a sheet-crossed
    // edge, 0 if not, -1 not yet known (edgeSheet is final by now).
    std::unordered_set<Lattice, LatticeKeyHash> sheetEnds;
    for (const auto& [k, v] : edgeSheet) {
        sheetEnds.insert(k.first);
        sheetEnds.insert(k.second);
    }
    std::vector<signed char> sheetEndOf;
    auto maybeSheetEnd = [&](label q) {
        const auto i = static_cast<std::size_t>(q);
        if (i >= sheetEndOf.size()) sheetEndOf.resize(std::max(i + 1, points.size()), -1);
        if (sheetEndOf[i] < 0) {
            const auto it = latOf.find(q);
            sheetEndOf[i] = it != latOf.end() && sheetEnds.count(it->second) ? 1 : 0;
        }
        return sheetEndOf[i] == 1;
    };
    auto sheetOn = [&](label a, label b) -> label {
        if (edgeSheet.empty()) return -1;
        if (!maybeSheetEnd(a) || !maybeSheetEnd(b)) return -1;
        const auto ia = latOf.find(a), ib = latOf.find(b);
        if (ia == latOf.end() || ib == latOf.end()) return -1;
        if (sheetSnapped.count(ia->second) || sheetSnapped.count(ib->second)) return -1;
        const EdgeKey k = ekey(ia->second, ib->second);
        const auto es = edgeSheet.find(k);
        if (es == edgeSheet.end()) return -1;
        // Fluid, or for a zone surface also on the surface (a zone that
        // ends on a wall crosses edges whose ends snapped onto the wall).
        const bool zoneSheet = tris[static_cast<std::size_t>(es->second.second)].zone;
        auto fluidPoint = [&](const Lattice& q) {
            const auto it = cls.find(q);
            return it == cls.end() || it->second == 1 || (zoneSheet && it->second == 2);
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
        if (zoneSheet) {
            isZoneCrossing.resize(points.size(), 0);
            isZoneCrossing[static_cast<std::size_t>(id)] = 1;
        }
        sheetId.emplace(k, id);
        return id;
    };
    // The run with its sheet points inserted, cut in two along the chord
    // when it has exactly two.
    std::map<std::pair<label, label>, label> chordSheetId;
    std::vector<char> isChordSheet;  // sheet points on a run's closing chord (see sheetSplit)
    auto chordSheetPoint = [&](label q) {
        return static_cast<std::size_t>(q) < isChordSheet.size() && isChordSheet[static_cast<std::size_t>(q)];
    };
    std::vector<double> chordTs;
    std::vector<int> chordHits;
    std::vector<std::pair<double, int>> chordSheet;
    // The sheet point where a sheet crosses the segment between two points
    // (once), keyed by the two points; -1 if none.
    auto chordSheetOn = [&](label a, label b) -> label {
        const std::pair<label, label> key{std::min(a, b), std::max(a, b)};
        auto it = chordSheetId.find(key);
        if (it != chordSheetId.end()) return it->second;
        label id = -1;
        segmentCrossings(grid, tris, points[static_cast<std::size_t>(key.first)],
                         points[static_cast<std::size_t>(key.second)], chordTs, chordHits, chordSheet);
        // Zone surfaces only (a thin wall sheet keeps its cut as before).
        if (chordSheet.size() == 1 && tris[static_cast<std::size_t>(chordSheet.front().second)].zone) {
            const double t = std::clamp(chordSheet.front().first, clampFraction, 1.0 - clampFraction);
            const D3 pa = points[static_cast<std::size_t>(key.first)];
            const D3 pb = points[static_cast<std::size_t>(key.second)];
            points.push_back(add(pa, mul(t, sub(pb, pa))));
            pointOn.push_back(1);
            id = static_cast<label>(points.size()) - 1;
            isSheetPoint.resize(points.size(), 0);
            isSheetPoint[static_cast<std::size_t>(id)] = 1;
            isChordSheet.resize(points.size(), 0);
            isChordSheet[static_cast<std::size_t>(id)] = 1;
        }
        chordSheetId.emplace(key, id);
        return id;
    };
    auto sheetSplit = [&](const std::vector<label>& r, std::vector<std::vector<label>>& out) {
        std::vector<label> v;
        std::vector<std::size_t> at;
        for (std::size_t i = 0; i < r.size(); ++i) {
            if (sheetPoint(r[i])) at.push_back(v.size());
            v.push_back(r[i]);
            const label nx = r[(i + 1) % r.size()];
            label q = sheetOn(r[i], nx);
            // A lattice edge whose ends both snapped onto a wall (it runs
            // along the wall) crossed by a sheet at its snapped position.
            if (q < 0 && !edgeSheet.empty() && pointOn[static_cast<std::size_t>(r[i])] &&
                pointOn[static_cast<std::size_t>(nx)] && !sheetPoint(r[i]) && !sheetPoint(nx) &&
                (maybeSheetEnd(r[i]) || maybeSheetEnd(nx)) && latOf.count(r[i]) && latOf.count(nx))
                q = chordSheetOn(r[i], nx);
            if (q >= 0) {
                at.push_back(v.size());
                v.push_back(q);
            }
        }
        // One sheet point: where a wall also crosses the cube face (a zone
        // surface that crosses a wall), the sheet leaves through the run's
        // closing chord along the wall. That crossing becomes a sheet point
        // too, keyed by the chord's ends so both cubes insert the same one.
        if (at.size() < 2 && !edgeSheet.empty()) {
            std::vector<label> w;
            std::vector<std::size_t> atW;
            for (std::size_t i = 0; i < v.size(); ++i) {
                const label a = v[i], b = v[(i + 1) % v.size()];
                if (sheetPoint(a)) atW.push_back(w.size());
                w.push_back(a);
                if (sheetPoint(a) || sheetPoint(b)) continue;
                if (latOf.count(a) && latOf.count(b)) continue;  // a lattice edge: above
                const label q = chordSheetOn(a, b);
                if (q < 0) continue;
                atW.push_back(w.size());
                w.push_back(q);
            }
            if (atW.size() == 2) {
                v = std::move(w);
                at = std::move(atW);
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

    // Sharp edges in a piece: where one crosses the piece, the chord of
    // the run nearest to the crossing (when that run has no other) is bent
    // through it. The crossing's point is keyed by the piece and the
    // edge, so both cubes of a piece insert the same point.
    std::map<std::tuple<long, long, int>, label> featureId;
    std::vector<char> isFeaturePoint;
    auto featurePoint = [&](label q) {
        return static_cast<std::size_t>(q) < isFeaturePoint.size() && isFeaturePoint[static_cast<std::size_t>(q)];
    };
    std::vector<int> featureHits, featureCand;
    // Surface triangles near the leaf being cut, found once per leaf; the
    // pieces' queries filter them (same result as a grid query).
    std::vector<int> leafHits;
    D3 leafLo{0, 0, 0}, leafHi{-1, -1, -1};
    const std::vector<mesher::Octree::Piece>* leafPieces = nullptr;
    bool leafReady = false;
    auto leafQuery = [&](const D3& lo, const D3& hi, std::vector<int>& out) {
        if (!leafReady) {
            leafReady = true;
            leafLo = {0, 0, 0};
            leafHi = {-1, -1, -1};
            if (leafPieces && !leafPieces->empty()) {
                D3 a{1e300, 1e300, 1e300}, b{-1e300, -1e300, -1e300};
                for (const auto& pc : *leafPieces)
                    for (const Lattice& q : pc.v) {
                        const D3 x = tree.point(q);
                        for (int k = 0; k < 3; ++k) {
                            a[k] = std::min(a[k], x[k]);
                            b[k] = std::max(b[k], x[k]);
                        }
                    }
                const double g = 1e-5 * std::max({b[0] - a[0], b[1] - a[1], b[2] - a[2]});
                for (int k = 0; k < 3; ++k) {
                    a[k] -= g;
                    b[k] += g;
                }
                grid.query(a, b, leafHits);
                leafLo = a;
                leafHi = b;
            }
        }
        bool inLeaf = true;
        for (int k = 0; k < 3; ++k) inLeaf = inLeaf && lo[k] >= leafLo[k] && hi[k] <= leafHi[k];
        if (inLeaf)
            grid.filter(leafHits, lo, hi, out);
        else
            grid.query(lo, hi, out);
    };
    auto insertFeatures = [&](long ka, long kb, const mesher::Octree::Piece& pc,
                              std::vector<std::vector<label>>& runs) {
        if (features.empty() || runs.empty()) return;
        const std::size_t m = pc.v.size();
        std::vector<D3> P(m);
        D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (std::size_t i = 0; i < m; ++i) {
            P[i] = tree.point(pc.v[i]);
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], P[i][k]);
                hi[k] = std::max(hi[k], P[i][k]);
            }
        }
        int ax = 0;
        for (int k = 1; k < 3; ++k)
            if (hi[k] - lo[k] < hi[ax] - lo[ax]) ax = k;
        const int u = (ax + 1) % 3, w = (ax + 2) % 3;
        const double plane = P[0][ax];
        const double h = std::max(hi[u] - lo[u], hi[w] - lo[w]);
        const double g = 1e-6 * h;
        leafQuery({lo[0] - g, lo[1] - g, lo[2] - g}, {hi[0] + g, hi[1] + g, hi[2] + g}, featureHits);
        featureCand.clear();
        for (int t : featureHits)
            for (int f : triFeatures[static_cast<std::size_t>(t)])
                if (!features[static_cast<std::size_t>(f)].sheet) featureCand.push_back(f);
        if (featureCand.empty()) return;
        std::sort(featureCand.begin(), featureCand.end());
        featureCand.erase(std::unique(featureCand.begin(), featureCand.end()), featureCand.end());
        auto inside = [&](double x, double y) {  // strictly inside the piece, by g
            bool in = false;
            for (std::size_t i = 0, j = m - 1; i < m; j = i++) {
                const double xi = P[i][u], yi = P[i][w], xj = P[j][u], yj = P[j][w];
                // Distance to the edge: too close counts as outside.
                const double ex = xi - xj, ey = yi - yj, l2 = ex * ex + ey * ey;
                const double t = l2 > 0 ? std::clamp(((x - xj) * ex + (y - yj) * ey) / l2, 0.0, 1.0) : 0.0;
                const double dx = x - (xj + t * ex), dy = y - (yj + t * ey);
                if (dx * dx + dy * dy < 1e-6 * h * h) return false;
                if ((yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) in = !in;
            }
            return in;
        };
        auto segDist = [](double px, double py, double ax0, double ay0, double bx, double by) {
            const double ex = bx - ax0, ey = by - ay0, l2 = ex * ex + ey * ey;
            const double t = l2 > 0 ? std::clamp(((px - ax0) * ex + (py - ay0) * ey) / l2, 0.0, 1.0) : 0.0;
            const double dx = px - (ax0 + t * ex), dy = py - (ay0 + t * ey);
            return std::sqrt(dx * dx + dy * dy);
        };
        auto cross2 = [](double ax0, double ay0, double bx, double by, double cx, double cy) {
            return (bx - ax0) * (cy - ay0) - (by - ay0) * (cx - ax0);
        };
        auto properCross = [&](const D3& a, const D3& b, const D3& c, const D3& d) {
            const double d1 = cross2(a[u], a[w], b[u], b[w], c[u], c[w]);
            const double d2 = cross2(a[u], a[w], b[u], b[w], d[u], d[w]);
            const double d3 = cross2(c[u], c[w], d[u], d[w], a[u], a[w]);
            const double d4 = cross2(c[u], c[w], d[u], d[w], b[u], b[w]);
            return ((d1 > 0) != (d2 > 0)) && ((d3 > 0) != (d4 > 0)) && d1 != 0 && d2 != 0 && d3 != 0 && d4 != 0;
        };
        std::vector<int> count(runs.size(), 0), bestF(runs.size(), -1);
        std::vector<D3> bestX(runs.size());
        for (int f : featureCand) {
            const FeatureEdge& fe = features[static_cast<std::size_t>(f)];
            const double da = fe.a[ax] - plane, db = fe.b[ax] - plane;
            if (!((da < 0 && db > 0) || (da > 0 && db < 0))) continue;
            const double t = da / (da - db);
            D3 x = add(fe.a, mul(t, sub(fe.b, fe.a)));
            x[ax] = plane;
            if (!inside(x[u], x[w])) continue;
            std::size_t br = 0;
            double bd = std::numeric_limits<double>::max();
            for (std::size_t r = 0; r < runs.size(); ++r) {
                if (runs[r].size() < 2) continue;
                const D3& a = points[static_cast<std::size_t>(runs[r].back())];
                const D3& b = points[static_cast<std::size_t>(runs[r].front())];
                const double d = segDist(x[u], x[w], a[u], a[w], b[u], b[w]);
                if (d < bd) {
                    bd = d;
                    br = r;
                }
            }
            if (bd > h) continue;
            // The chord's ends must lie one on each side's plane: the
            // edge is then where the surface turns between them.
            {
                const D3& a = points[static_cast<std::size_t>(runs[br].back())];
                const D3& b = points[static_cast<std::size_t>(runs[br].front())];
                const double tol = 0.05 * h;
                auto onPlane = [&](const D3& q, const D3& n) { return std::abs(dot(sub(q, fe.a), n)) < tol; };
                const bool a1 = onPlane(a, fe.n1), a2 = onPlane(a, fe.n2), b1 = onPlane(b, fe.n1),
                           b2 = onPlane(b, fe.n2);
                if (!((a1 && b2) || (a2 && b1))) continue;
                if ((a1 && a2) || (b1 && b2)) continue;  // an end at the edge itself
            }
            ++count[br];
            if (bd < 1e-3 * h) continue;  // on the chord already
            bestF[br] = f;
            bestX[br] = x;
        }
        for (std::size_t r = 0; r < runs.size(); ++r) {
            if (count[r] != 1 || bestF[r] < 0) continue;
            std::vector<label>& run = runs[r];
            const D3& x = bestX[r];
            const D3& a = points[static_cast<std::size_t>(run.back())];
            const D3& b = points[static_cast<std::size_t>(run.front())];
            bool ok = true;
            for (std::size_t i = 0; ok && i + 1 < run.size(); ++i) {
                const D3& p = points[static_cast<std::size_t>(run[i])];
                const D3& q = points[static_cast<std::size_t>(run[i + 1])];
                ok = !properCross(a, x, p, q) && !properCross(x, b, p, q);
            }
            if (!ok) continue;
            const auto key = std::make_tuple(ka, kb, bestF[r]);
            auto it = featureId.find(key);
            if (it == featureId.end()) {
                points.push_back(x);
                pointOn.push_back(1);
                isFeaturePoint.resize(points.size(), 0);
                isFeaturePoint.back() = 1;
                it = featureId.emplace(key, static_cast<label>(points.size()) - 1).first;
                ++stats.featurePoints;
            }
            run.push_back(it->second);
        }
    };

    // Sharp edges of sheets (zone surfaces' rims): a piece the sheet
    // splits has two parts closed by the same chord between sheet points;
    // where a sharp edge of the sheet crosses the piece by that chord, both
    // parts are bent through the crossing (a sheet point too).
    auto insertSheetFeatures = [&](long ka, long kb, const mesher::Octree::Piece& pc,
                                   std::vector<std::vector<label>>& parts) {
        if (features.empty() || parts.empty()) return;
        // Edges between sheet points (not along a cube edge, which another
        // piece shares), by their ends.
        std::map<std::pair<label, label>, std::vector<std::pair<std::size_t, std::size_t>>> byChord;
        for (std::size_t i = 0; i < parts.size(); ++i) {
            const auto& v = parts[i];
            if (v.size() < 3) continue;
            for (std::size_t k = 0; k < v.size(); ++k) {
                const label p0 = v[k], p1 = v[(k + 1) % v.size()];
                if (!sheetPoint(p0) || !sheetPoint(p1)) continue;
                {
                    const auto l0 = latOf.find(p0), l1 = latOf.find(p1);
                    if (l0 != latOf.end() && l1 != latOf.end()) {
                        int differ = 0;
                        for (int k = 0; k < 3; ++k)
                            differ +=
                                l0->second[static_cast<std::size_t>(k)] != l1->second[static_cast<std::size_t>(k)];
                        if (differ <= 1) continue;  // along a cube edge
                    }
                }
                byChord[std::minmax(p0, p1)].emplace_back(i, k);
            }
        }
        if (byChord.empty()) return;
        const std::size_t m = pc.v.size();
        std::vector<D3> P(m);
        D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (std::size_t i = 0; i < m; ++i) {
            P[i] = tree.point(pc.v[i]);
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], P[i][k]);
                hi[k] = std::max(hi[k], P[i][k]);
            }
        }
        int ax = 0;
        for (int k = 1; k < 3; ++k)
            if (hi[k] - lo[k] < hi[ax] - lo[ax]) ax = k;
        const int u = (ax + 1) % 3, w = (ax + 2) % 3;
        const double plane = P[0][ax];
        const double h = std::max(hi[u] - lo[u], hi[w] - lo[w]);
        const double g = 1e-6 * h;
        leafQuery({lo[0] - g, lo[1] - g, lo[2] - g}, {hi[0] + g, hi[1] + g, hi[2] + g}, featureHits);
        featureCand.clear();
        for (int t : featureHits)
            for (int f : triFeatures[static_cast<std::size_t>(t)])
                if (features[static_cast<std::size_t>(f)].sheet) featureCand.push_back(f);
        if (featureCand.empty()) return;
        std::sort(featureCand.begin(), featureCand.end());
        featureCand.erase(std::unique(featureCand.begin(), featureCand.end()), featureCand.end());
        auto cross2 = [&](const D3& a, const D3& b, const D3& c) {
            return (b[u] - a[u]) * (c[w] - a[w]) - (b[w] - a[w]) * (c[u] - a[u]);
        };
        auto properCross = [&](const D3& a, const D3& b, const D3& c, const D3& d) {
            const double d1 = cross2(a, b, c), d2 = cross2(a, b, d), d3 = cross2(c, d, a), d4 = cross2(c, d, b);
            return ((d1 > 0) != (d2 > 0)) && ((d3 > 0) != (d4 > 0)) && d1 != 0 && d2 != 0 && d3 != 0 && d4 != 0;
        };
        auto inside = [&](double x, double y) {
            bool in = false;
            for (std::size_t i = 0, j = m - 1; i < m; j = i++) {
                const double xi = P[i][u], yi = P[i][w], xj = P[j][u], yj = P[j][w];
                const double ex = xi - xj, ey = yi - yj, l2 = ex * ex + ey * ey;
                const double t = l2 > 0 ? std::clamp(((x - xj) * ex + (y - yj) * ey) / l2, 0.0, 1.0) : 0.0;
                const double dx = x - (xj + t * ex), dy = y - (yj + t * ey);
                if (dx * dx + dy * dy < 1e-6 * h * h) return false;
                if ((yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) in = !in;
            }
            return in;
        };
        std::vector<std::vector<std::pair<std::size_t, label>>> inserts(parts.size());  // (after k, point)
        for (const auto& [ch, uses] : byChord) {
            const D3& a = points[static_cast<std::size_t>(ch.first)];
            const D3& b = points[static_cast<std::size_t>(ch.second)];
            int found = -1, nFound = 0;
            D3 fx{};
            for (int f : featureCand) {
                const FeatureEdge& fe = features[static_cast<std::size_t>(f)];
                const double da = fe.a[ax] - plane, db = fe.b[ax] - plane;
                if (!((da < 0 && db > 0) || (da > 0 && db < 0))) continue;
                D3 x = add(fe.a, mul(da / (da - db), sub(fe.b, fe.a)));
                x[ax] = plane;
                if (!inside(x[u], x[w])) continue;
                const double ex = b[u] - a[u], ey = b[w] - a[w], l2 = ex * ex + ey * ey;
                const double t = l2 > 0 ? std::clamp(((x[u] - a[u]) * ex + (x[w] - a[w]) * ey) / l2, 0.0, 1.0) : 0.0;
                const double d = std::hypot(x[u] - (a[u] + t * ex), x[w] - (a[w] + t * ey));
                if (d > h) continue;
                const double tol = 0.05 * h;
                auto onPlane = [&](const D3& q, const D3& n) { return std::abs(dot(sub(q, fe.a), n)) < tol; };
                const bool a1 = onPlane(a, fe.n1), a2 = onPlane(a, fe.n2), b1 = onPlane(b, fe.n1),
                           b2 = onPlane(b, fe.n2);
                if (!((a1 && b2) || (a2 && b1)) || (a1 && a2) || (b1 && b2)) continue;
                ++nFound;
                if (d < 1e-3 * h) continue;
                found = f;
                fx = x;
            }
            if (nFound != 1 || found < 0) continue;
            bool ok = true;
            for (const auto& [i, k0] : uses) {
                (void)k0;
                const auto& v = parts[i];
                for (std::size_t k = 0; ok && k < v.size(); ++k) {
                    const D3& p = points[static_cast<std::size_t>(v[k])];
                    const D3& q = points[static_cast<std::size_t>(v[(k + 1) % v.size()])];
                    ok = !properCross(a, fx, p, q) && !properCross(fx, b, p, q);
                }
            }
            if (!ok) continue;
            const auto key = std::make_tuple(ka, kb, found);
            auto it = featureId.find(key);
            if (it == featureId.end()) {
                points.push_back(fx);
                pointOn.push_back(1);
                isSheetPoint.resize(points.size(), 0);
                isSheetPoint.back() = 1;
                isFeaturePoint.resize(points.size(), 0);
                isFeaturePoint.back() = 1;
                it = featureId.emplace(key, static_cast<label>(points.size()) - 1).first;
                ++stats.featurePoints;
            }
            for (const auto& [i, k] : uses) inserts[i].emplace_back(k, it->second);
        }
        for (std::size_t i = 0; i < parts.size(); ++i) {
            if (inserts[i].empty()) continue;
            std::sort(inserts[i].begin(), inserts[i].end());
            std::vector<label> v;
            std::size_t j = 0;
            for (std::size_t k = 0; k < parts[i].size(); ++k) {
                v.push_back(parts[i][k]);
                while (j < inserts[i].size() && inserts[i][j].first == k) v.push_back(inserts[i][j++].second);
            }
            parts[i] = std::move(v);
        }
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
    // Corner splits of the leaf being built: on a whole cube face with one
    // solid corner whose run bends through a sharp-edge point F (a convex
    // corner of the solid crossing the face), the run is split from F to
    // the face's opposite corner O, so the cube's cell can be split in two
    // along the edge (two convex cells, each with a flat wall) instead of
    // one cell with a wall bent across it.
    struct CornerSplit {
        label f, o;
        Lattice oLat;
    };
    std::vector<CornerSplit> cornerSplits;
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
    auto leafPolys = [&](std::size_t l, std::vector<CellFace>& polys, bool pcsReady = false) {
        polys.clear();
        const std::vector<mesher::Octree::Piece>* lp = &pcs;
        if (cut[l])
            lp = &pieces[l];
        else if (!pcsReady)
            tree.facePieces(l, pcs);
        leafPieces = cut[l] ? lp : nullptr;
        leafReady = false;
        cornerSplits.clear();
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
            if (anySolid) insertFeatures(ka, kb, pc, runs);
            std::vector<std::vector<label>> split;
            for (const auto& r : runs) sheetSplit(r, split);
            if (!edgeSheet.empty()) insertSheetFeatures(ka, kb, pc, split);
            if (splitCorners && split.size() == 1 && m == 4 && edgeSheet.empty()) {
                int nSolid = 0, sAt = -1;
                for (std::size_t i = 0; i < 4; ++i)
                    if (c[i] == 0) {
                        ++nSolid;
                        sAt = static_cast<int>(i);
                    }
                std::vector<label>& r = split[0];
                const std::size_t oAt4 = (static_cast<std::size_t>(sAt) + 2) % 4;
                if (nSolid == 1 && c[oAt4] == 1 && r.size() >= 4 && featurePoint(r.back())) {
                    const Lattice& oLat = pc.v[oAt4];
                    const label o = latId(oLat);
                    const auto oIt = std::find(r.begin(), r.end() - 1, o);
                    const auto k = static_cast<std::size_t>(oIt - r.begin());
                    // Both halves: O, F and at least one more point.
                    if (oIt != r.end() - 1 && k >= 1 && r.size() - 1 - k >= 2) {
                        const label f = r.back();
                        std::vector<label> a(r.begin(), r.begin() + static_cast<std::ptrdiff_t>(k) + 1);
                        a.push_back(f);
                        std::vector<label> b(r.begin() + static_cast<std::ptrdiff_t>(k), r.end());
                        auto keyOf = [&](const std::vector<label>& v) {
                            label mn = std::numeric_limits<label>::max();
                            for (label q : v)
                                if (q != o && q != f) mn = std::min(mn, q);
                            return mn;
                        };
                        const label ka2 = keyOf(a), kb2 = keyOf(b);
                        polys.push_back(
                            {std::move(a), {ka, kb, ka2}, pc.nbr < 0 ? pc.boxFace : -1, false, partial, anyFluid, l});
                        polys.push_back(
                            {std::move(b), {ka, kb, kb2}, pc.nbr < 0 ? pc.boxFace : -1, false, partial, anyFluid, l});
                        if (cut[l]) cornerSplits.push_back({f, o, oLat});
                        continue;
                    }
                }
            }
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
    // The pieces of uncut kept cubes, found on all threads a block at a
    // time (the cells are then built in order).
    constexpr std::size_t kBlock = 1 << 16;
    std::vector<std::vector<mesher::Octree::Piece>> blockPcs(kBlock);
    std::vector<std::vector<label>> blockIds(kBlock);  // see the faces loop
    std::vector<std::vector<NewPoint>> blockNew(kBlock);
    for (std::size_t l = 0; l < nLeaves; ++l) {
        if (l % kBlock == 0) {
            const std::size_t l0 = l, l1 = std::min(nLeaves, l + kBlock);
#pragma omp parallel for schedule(dynamic, 256)
            for (long long li = static_cast<long long>(l0); li < static_cast<long long>(l1); ++li) {
                const auto q = static_cast<std::size_t>(li);
                if (!cut[q] && keep[q]) tree.facePieces(q, blockPcs[q - l0]);
            }
        }
        if (!cut[l] && !keep[l]) continue;
        if (!cut[l]) {
            // An uncut cube with no cut neighbour registers nothing.
            pcs.swap(blockPcs[l % kBlock]);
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
        leafPolys(l, polys, !cut[l]);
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
        // A corner split on two opposite faces whose corners O are the two
        // ends of one cube edge: the cell is split by the quad F F' O' O.
        std::array<label, 4> quad{-1, -1, -1, -1};  // F_a, F_b, O_b, O_a
        if (cornerSplits.size() == 2) {
            const CornerSplit& sa = cornerSplits[0];
            const CornerSplit& sb = cornerSplits[1];
            int diff = 0;
            for (int k = 0; k < 3; ++k) diff += sa.oLat[k] != sb.oLat[k];
            if (diff == 1 && sa.f != sb.f && !noCornerSplit.count(static_cast<long>(l)))
                quad = {sa.f, sb.f, sb.o, sa.o};
        }
        bool quadSplit = false;
        // Wall lines where a zone surface ends on the wall (addWallSplit).
        std::set<std::pair<label, label>> zoneWallLines;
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
        // A wall loop through two sharp-edge points is split along the
        // edge between them, one face on each side.
        auto addWallSplit = [&](const std::vector<label>& loop) {
            std::vector<std::size_t> at;
            // Two sheet points, one of them on a closing chord: the sheet
            // crosses the wall face; it is split along the line between
            // them, one face each side.
            bool anyChord = false;
            for (std::size_t i = 0; i < loop.size(); ++i)
                if (sheetPoint(loop[i])) {
                    at.push_back(i);
                    anyChord = anyChord || chordSheetPoint(loop[i]);
                }
            // Or two crossings of a zone surface on the cube's edges: the
            // zone ends on this wall (propeller's cylinder cap on the
            // stem) and is closed along the same line.
            auto zoneCrossing = [&](label q) {
                return static_cast<std::size_t>(q) < isZoneCrossing.size() &&
                       isZoneCrossing[static_cast<std::size_t>(q)];
            };
            const bool zoneEnds = at.size() == 2 && zoneCrossing(loop[at[0]]) && zoneCrossing(loop[at[1]]);
            if ((anyChord || zoneEnds) && at.size() == 2 && at[1] - at[0] >= 2 && loop.size() - (at[1] - at[0]) >= 2) {
                std::vector<label> a(loop.begin() + static_cast<std::ptrdiff_t>(at[0]),
                                     loop.begin() + static_cast<std::ptrdiff_t>(at[1]) + 1);
                std::vector<label> b(loop.begin() + static_cast<std::ptrdiff_t>(at[1]), loop.end());
                b.insert(b.end(), loop.begin(), loop.begin() + static_cast<std::ptrdiff_t>(at[0]) + 1);
                if (!anyChord) zoneWallLines.insert(std::minmax(loop[at[0]], loop[at[1]]));
                ++stats.sheetWallSplits;
                addWall(a);
                addWall(b);
                return;
            }
            at.clear();
            for (std::size_t i = 0; i < loop.size(); ++i)
                if (featurePoint(loop[i])) at.push_back(i);
            if (at.size() != 2 || at[1] - at[0] < 2 || loop.size() - (at[1] - at[0]) < 2) {
                addWall(loop);
                return;
            }
            std::vector<label> a(loop.begin() + static_cast<std::ptrdiff_t>(at[0]),
                                 loop.begin() + static_cast<std::ptrdiff_t>(at[1]) + 1);
            std::vector<label> b(loop.begin() + static_cast<std::ptrdiff_t>(at[1]), loop.end());
            b.insert(b.end(), loop.begin(), loop.begin() + static_cast<std::ptrdiff_t>(at[0]) + 1);
            // Only where the cell is convex across the edge (the surface
            // turns away from the fluid): a split at a reflex edge leaves
            // a cell whose face pyramids invert.
            auto centreNormal = [&](const std::vector<label>& v, D3& c, D3& n) {
                c = {0, 0, 0};
                n = {0, 0, 0};
                for (label q : v) c = add(c, points[static_cast<std::size_t>(q)]);
                c = mul(1.0 / static_cast<double>(v.size()), c);
                for (std::size_t k = 0; k < v.size(); ++k)
                    n = add(n, cross(sub(points[static_cast<std::size_t>(v[k])], c),
                                     sub(points[static_cast<std::size_t>(v[(k + 1) % v.size()])], c)));
            };
            D3 ca, na, cb, nb;
            centreNormal(a, ca, na);
            centreNormal(b, cb, nb);
            const bool byQuad = quad[0] >= 0 && !quadSplit &&
                                ((loop[at[0]] == quad[0] && loop[at[1]] == quad[1]) ||
                                 (loop[at[0]] == quad[1] && loop[at[1]] == quad[0]));
            if (byQuad) {
                quadSplit = true;  // the cell is split along the edge: both halves convex
                addWall(a);
                addWall(b);
                return;
            } else if (dot(na, sub(cb, ca)) >= 0 || dot(nb, sub(ca, cb)) >= 0) {
                addWall(loop);
                return;
            }
            ++stats.featureSplits;
            addWall(a);
            addWall(b);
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
                    addWallSplit(loop);
                }
                at[q] = stack.size();
                stack.push_back(q);
            }
            addWallSplit(stack);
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
        std::set<std::pair<label, label>> blocked;  // edges that join no polygons (the corner split)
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
                    if (!blocked.empty() && blocked.count({std::min(p0, p1), std::max(p0, p1)})) continue;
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
                for (std::size_t k = 0; k < f.v.size(); ++k) {
                    const label p0 = f.v[k], p1 = f.v[(k + 1) % f.v.size()];
                    // On a wall face only the line across it that ends at a
                    // chord sheet point (addWallSplit).
                    if (f.wall && !(chordSheetPoint(p0) || chordSheetPoint(p1)) &&
                        !zoneWallLines.count(std::minmax(p0, p1)))
                        continue;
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
                // Not split along a sharp edge of the sheet: one of its two
                // sides is reflex there, and those cells' face pyramids
                // invert (they were dropped, leaving the zone open). The
                // wall bends through the edge's points instead.
                std::vector<std::vector<label>> pieces2;
                pieces2.push_back(std::move(loop));
                for (auto& pv : pieces2) {
                    CellFace w{std::move(pv), {0, 0, 0}, -1, true, false, false, l};
                    w.sheet = true;
                    faces.push_back(std::move(w));
                }
            }
            return true;
        };
        // Split along sheets where the cube has sheet points (crossings or
        // points snapped onto a sheet; a cube whose sheet points are all
        // snapped ones adds no crossing of its own).
        bool hasSheet = false;
        for (const CellFace& f : all)
            for (label q : f.v) hasSheet = hasSheet || sheetPoint(q);
        std::map<std::size_t, std::vector<CellFace>> comps;
        if (hasSheet) {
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
            if (!ok) {
                comps.clear();
                ++stats.sheetFallback;
            } else
                stats.sheetWalls += walls;
        }
        if (comps.empty() && quadSplit) {
            // Two cells, each closed by the quad.
            auto edge = [](label a, label b) { return std::pair<label, label>{std::min(a, b), std::max(a, b)}; };
            blocked = {edge(quad[0], quad[1]), edge(quad[1], quad[2]), edge(quad[2], quad[3]), edge(quad[3], quad[0])};
            comps = components(false);
            blocked.clear();
            std::size_t nFluid = 0;
            for (auto& [r, faces] : comps) {
                (void)r;
                bool fluid = false;
                for (const CellFace& f : faces) fluid = fluid || (!f.wall && f.fluid);
                nFluid += fluid;
            }
            if (comps.size() == 2 && nFluid == 2) {
                const label mnq = *std::min_element(quad.begin(), quad.end());
                for (auto& [r, faces] : comps) {
                    (void)r;
                    D3 cc{0, 0, 0};
                    std::size_t n = 0;
                    for (const CellFace& f : faces)
                        for (label q : f.v) {
                            cc = add(cc, points[static_cast<std::size_t>(q)]);
                            ++n;
                        }
                    cc = mul(1.0 / static_cast<double>(n), cc);
                    std::vector<label> qv(quad.begin(), quad.end());
                    D3 qc{0, 0, 0}, qn{0, 0, 0};
                    for (label q : qv) qc = add(qc, mul(0.25, points[static_cast<std::size_t>(q)]));
                    for (std::size_t k = 0; k < 4; ++k)
                        qn = add(qn, cross(sub(points[static_cast<std::size_t>(qv[k])], qc),
                                           sub(points[static_cast<std::size_t>(qv[(k + 1) % 4])], qc)));
                    if (dot(qn, sub(qc, cc)) < 0) std::reverse(qv.begin(), qv.end());
                    faces.push_back(
                        {std::move(qv), {static_cast<long>(l), static_cast<long>(l), mnq}, -1, false, false, true, l});
                }
                ++stats.cornerCells;
                stats.splitLeaves.push_back(static_cast<long>(l));
            } else
                comps.clear();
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
    // With zone surfaces, the two cells on either side of a sheet wall are
    // connected (the walls become one internal face at the end): the
    // walls of both sides have the same points.
    std::map<std::vector<label>, std::vector<label>> sheetWallCells;
    if (std::any_of(tris.begin(), tris.end(), [](const Triangle& t) { return t.zone; }))
        for (label c = 0; c < nAll; ++c) {
            if (!cut[static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)])]) continue;
            for (const CellFace& f : cellFaces[static_cast<std::size_t>(c)])
                if (f.wall && f.sheet) {
                    std::vector<label> k = f.v;
                    std::sort(k.begin(), k.end());
                    sheetWallCells[k].push_back(c);
                }
        }
    {
        // The uncut neighbours of each uncut cell, from the octree, in
        // parallel (the flood below only reads them).
        std::vector<std::vector<label>> uncutNbr(static_cast<std::size_t>(nAll));
#pragma omp parallel
        {
            std::vector<mesher::Octree::Piece> pcsHere;
#pragma omp for schedule(dynamic, 1024)
            for (long long cc = 0; cc < static_cast<long long>(nAll); ++cc) {
                const auto c = static_cast<std::size_t>(cc);
                const auto l = static_cast<std::size_t>(cellLeaf[c]);
                if (cut[l]) continue;
                tree.facePieces(l, pcsHere);
                for (const auto& pc : pcsHere)
                    if (pc.nbr >= 0 && !cut[static_cast<std::size_t>(pc.nbr)])
                        uncutNbr[c].push_back(cellOfLeaf[static_cast<std::size_t>(pc.nbr)]);
            }
        }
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
                for (const CellFace& f : cellFaces[static_cast<std::size_t>(c)]) {
                    visit(otherCell(f, c));
                    if (f.wall && f.sheet && !sheetWallCells.empty()) {
                        std::vector<label> k = f.v;
                        std::sort(k.begin(), k.end());
                        const auto it = sheetWallCells.find(k);
                        if (it != sheetWallCells.end())
                            for (label o : it->second) visit(o);
                    }
                }
                continue;
            }
            // An uncut cell: uncut neighbours from the octree, cut ones
            // through its registered runs.
            for (label o : uncutNbr[static_cast<std::size_t>(c)]) visit(o);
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
    auto wallPatch = [&](const std::vector<label>& v, std::size_t leaf, std::vector<int>& hits) -> label {
        D3 c{0, 0, 0}, n{0, 0, 0};
        for (label p : v) c = add(c, points[static_cast<std::size_t>(p)]);
        c = mul(1.0 / static_cast<double>(v.size()), c);
        for (std::size_t k = 0; k < v.size(); ++k)
            n = add(n, cross(sub(points[static_cast<std::size_t>(v[k])], c),
                             sub(points[static_cast<std::size_t>(v[(k + 1) % v.size()])], c)));
        const double mn = std::sqrt(dot(n, n));
        if (mn > 0) n = mul(1.0 / mn, n);
        // Solid surfaces are looked for farther out before a sheet is taken
        // (a wall next to a cube removed where a sheet ends on a solid
        // surface is on the solid surface, which may lie outside the cube).
        auto aligned = [&](const Triangle& tr) { return mn > 0 && std::abs(dot(tr.normal, n)) >= 0.5; };
        {
            const D3 lo = tree.lower(leaf), hi = tree.upper(leaf);
            const double h = hi[0] - lo[0];
            for (double g : {1e-6, 0.5, 2.0}) {
                const D3 a{lo[0] - g * h, lo[1] - g * h, lo[2] - g * h}, b{hi[0] + g * h, hi[1] + g * h, hi[2] + g * h};
                grid.query(a, b, hits);
                bool solid = false;
                for (int t : hits) solid = solid || tris[static_cast<std::size_t>(t)].twin < 0;
                if (solid) break;
            }
        }
        double best = std::numeric_limits<double>::max();
        label patch = 6;
        int tBest = -1;
        for (int pass = 0; pass < 2 && best == std::numeric_limits<double>::max(); ++pass)
            for (int t : hits) {
                const Triangle& tr = tris[static_cast<std::size_t>(t)];
                if (pass == 0 && tr.twin >= 0) continue;
                const D3 q = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
                const double d2 = dot(sub(q, c), sub(q, c));
                if (d2 < best) {
                    best = d2;
                    patch = tr.patch;
                    tBest = t;
                }
            }
        // The solid surface found lies across the wall (an inlet disc closing
        // a thin-walled pipe, seen from the pipe's wall): the nearest sheet
        // (not a zone's) in the wall's plane gives the patch instead.
        if (tBest >= 0 && tris[static_cast<std::size_t>(tBest)].twin < 0 &&
            !aligned(tris[static_cast<std::size_t>(tBest)])) {
            double bs = std::numeric_limits<double>::max();
            for (int t : hits) {
                const Triangle& tr = tris[static_cast<std::size_t>(t)];
                if (tr.twin < 0 || tr.zone || !aligned(tr)) continue;
                const D3 q = closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]);
                const double d2 = dot(sub(q, c), sub(q, c));
                if (d2 < bs) {
                    bs = d2;
                    patch = tr.patch;
                }
            }
        }
        return patch;
    };
    auto sheetPatch = [&](const std::vector<label>& v, std::size_t leaf, std::vector<int>& hits) -> label {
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
        if (tBest < 0) return wallPatch(v, leaf, hits);
        const Triangle& tr = tris[static_cast<std::size_t>(tBest)];
        // The wall's normal points out of its cell, into the sheet.
        return dot(tr.normal, n) < 0 ? tr.patch : tris[static_cast<std::size_t>(tr.twin)].patch;
    };
    struct OutFace {
        FaceLoop v;
        label own, nei, patch;
    };
    std::vector<OutFace> out;
    std::vector<std::vector<label>> blockWp(kBlock);
    for (label c = 0; c < nAll; ++c) {
        if (static_cast<std::size_t>(c) % kBlock == 0) {
            const auto c0 = static_cast<std::size_t>(c), c1 = std::min(static_cast<std::size_t>(nAll), c0 + kBlock);
#pragma omp parallel for schedule(dynamic, 256)
            for (long long ci = static_cast<long long>(c0); ci < static_cast<long long>(c1); ++ci) {
                const auto q = static_cast<std::size_t>(ci);
                const auto l = static_cast<std::size_t>(cellLeaf[q]);
                // Patches of a cut cell's walls, looked up here in parallel.
                if (newCell[q] >= 0 && cut[l]) {
                    thread_local std::vector<int> hitsHere;
                    auto& wp = blockWp[q - c0];
                    wp.clear();
                    for (const CellFace& f : cellFaces[q])
                        if (f.wall)
                            wp.push_back(f.sheet ? sheetPatch(f.v, f.leaf, hitsHere)
                                                 : wallPatch(f.v, f.leaf, hitsHere));
                }
                if (newCell[q] >= 0 && !cut[l]) {
                    tree.facePieces(l, blockPcs[q - c0]);
                    // Ids of points already numbered, looked up here in
                    // parallel (-1: numbered below, in order).
                    auto& ids = blockIds[q - c0];
                    auto& nw = blockNew[q - c0];
                    ids.clear();
                    nw.clear();
                    for (const auto& pc : blockPcs[q - c0])
                        for (const Lattice& x : pc.v) {
                            const auto it = latticeId.find(x);
                            ids.push_back(it != latticeId.end() ? it->second : -1);
                            if (it != latticeId.end()) continue;
                            const auto sp = snapped.find(x);
                            const auto ss = sheetSnapped.find(x);
                            nw.push_back(sp != snapped.end()        ? NewPoint{sp->second, 1}
                                         : ss != sheetSnapped.end() ? NewPoint{ss->second, 2}
                                                                    : NewPoint{tree.point(x), 0});
                        }
                }
            }
        }
        const label nc = newCell[static_cast<std::size_t>(c)];
        if (nc < 0) continue;
        // An uncut cube with only uncut neighbours: its faces straight from
        // the octree, each internal one once (from the lower cell).
        if (const auto l = static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)]); !cut[l]) {
            pcs.swap(blockPcs[static_cast<std::size_t>(c) % kBlock]);
            bool simple = true;  // no cut and no dropped neighbour
            for (const auto& pc : pcs)
                if (pc.nbr >= 0) {
                    const auto n = static_cast<std::size_t>(pc.nbr);
                    simple = simple && !cut[n] && cellOfLeaf[n] >= 0 &&
                             newCell[static_cast<std::size_t>(cellOfLeaf[n])] >= 0;
                }
            if (simple) {
                const auto& ids = blockIds[static_cast<std::size_t>(c) % kBlock];
                const auto& nw = blockNew[static_cast<std::size_t>(c) % kBlock];
                std::size_t at = 0, atNew = 0;
                for (const auto& pc : pcs) {
                    const std::size_t at0 = at;
                    at += pc.v.size();
                    label no = -1;
                    if (pc.nbr >= 0) {
                        const label o = cellOfLeaf[static_cast<std::size_t>(pc.nbr)];
                        no = o >= 0 ? newCell[static_cast<std::size_t>(o)] : -1;
                        if (no >= 0 && nc > no) {
                            for (std::size_t i = 0; i < pc.v.size(); ++i) atNew += ids[at0 + i] < 0 ? 1 : 0;
                            continue;
                        }
                    }
                    FaceLoop v;
                    v.reserve(pc.v.size());
                    for (std::size_t i = 0; i < pc.v.size(); ++i)
                        v.push_back(ids[at0 + i] >= 0 ? ids[at0 + i] : latIdKnown(pc.v[i], nw[atNew++]));
                    if (pc.nbr < 0)
                        out.push_back({std::move(v), nc, -1, pc.boxFace});
                    else
                        out.push_back({std::move(v), nc, no, -1});
                }
                continue;
            }
        }
        std::size_t wallAt = 0;
        const auto& blockWall = blockWp[static_cast<std::size_t>(c) % kBlock];
        for (CellFace& f : facesOf(c)) {
            if (f.wall) {
                const label wp = cut[static_cast<std::size_t>(cellLeaf[static_cast<std::size_t>(c)])]
                                     ? blockWall[wallAt++]
                                     : (f.sheet ? sheetPatch(f.v, f.leaf, hits) : wallPatch(f.v, f.leaf, hits));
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
                const label wp = wallPatch(f.v, f.leaf, hits);
                out.push_back({std::move(f.v), nc, -1, wp});
                ++(on ? stats.wallFaces : stats.unmatched);
                continue;
            }
            if (nc < no) out.push_back({std::move(f.v), nc, no, -1});
        }
        std::vector<CellFace>().swap(cellFaces[static_cast<std::size_t>(c)]);
    }
    // The lattice tables are not needed past the faces: freed here, so they
    // do not add to the peak of the stages below. Freeing millions of hash
    // nodes is slow, so the tables are freed side by side.
    auto release = [](auto& x) { std::decay_t<decltype(x)>().swap(x); };
#pragma omp parallel sections
    {
#pragma omp section
        release(cellFaces);
#pragma omp section
        release(runCells);
#pragma omp section
        release(pieces);
#pragma omp section
        release(blockPcs);
#pragma omp section
        release(cls);
#pragma omp section
        release(adj);
#pragma omp section
        release(edgeT);
#pragma omp section
        release(edgeSheet);
#pragma omp section
        release(edgeOrder);
#pragma omp section
        release(edgeFromFirst);
#pragma omp section
        release(pointRegions);
#pragma omp section
        release(regionPoints);
#pragma omp section
        release(regionLeaves);
#pragma omp section
        release(region);
#pragma omp section
        release(latticeId);
#pragma omp section
        release(crossId);
#pragma omp section
        release(latOf);
#pragma omp section
        release(snapped);
#pragma omp section
        release(sheetSnapped);
#pragma omp section
        release(uncutRuns);
#pragma omp section
        release(runBegin);
    }
#if defined(__GLIBC__)
    malloc_trim(0);  // the tables above and the cells' face lists
#endif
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
        // New number of each old cell (the parents are only read, so the
        // faces are renumbered in parallel).
        std::vector<label> renum(static_cast<std::size_t>(nCellsOut), -1);
        label n = 0;
        for (label c = 0; c < nCellsOut; ++c)
            if (rep[static_cast<std::size_t>(c)] == c) renum[static_cast<std::size_t>(c)] = n++;
#pragma omp parallel for schedule(static)
        for (long long cc = 0; cc < static_cast<long long>(nCellsOut); ++cc)
            if (rep[static_cast<std::size_t>(cc)] != cc)
                renum[static_cast<std::size_t>(cc)] = renum[static_cast<std::size_t>(find(static_cast<label>(cc)))];
        std::vector<char> cut2(static_cast<std::size_t>(n), 0);
        std::vector<double> ref2(static_cast<std::size_t>(n), 0.0);
        for (label c = 0; c < nCellsOut; ++c) {
            const auto r = static_cast<std::size_t>(renum[static_cast<std::size_t>(c)]);
            cut2[r] = cut2[r] || isCut[static_cast<std::size_t>(c)];
            ref2[r] = std::max(ref2[r], refVol[static_cast<std::size_t>(c)]);
        }
        std::vector<char> inside(out.size(), 0);
#pragma omp parallel for schedule(static)
        for (long long ii = 0; ii < static_cast<long long>(out.size()); ++ii) {
            OutFace& f = out[static_cast<std::size_t>(ii)];
            const label o = renum[static_cast<std::size_t>(f.own)];
            if (f.nei >= 0) {
                const label q = renum[static_cast<std::size_t>(f.nei)];
                if (o == q) {  // now inside a merged cell
                    inside[static_cast<std::size_t>(ii)] = 1;
                    continue;
                }
                if (o > q) std::reverse(f.v.begin() + 1, f.v.end());
                f.own = std::min(o, q);
                f.nei = std::max(o, q);
            } else {
                f.own = o;
            }
        }
        std::size_t w = 0;
        for (std::size_t i = 0; i < out.size(); ++i) {
            if (inside[i]) continue;
            if (w != i) out[w] = std::move(out[i]);
            ++w;
        }
        out.resize(w);
        std::vector<char>().swap(inside);
        // A merged cell's faces on one box side become one polygon where
        // they share an edge, so a 2-D mesh keeps one face per cell on
        // each empty side.
        {
            std::vector<int> nOld(static_cast<std::size_t>(n), 0);
            for (label c = 0; c < nCellsOut; ++c) ++nOld[static_cast<std::size_t>(renum[static_cast<std::size_t>(c)])];
            std::map<std::pair<label, label>, std::vector<std::size_t>> sides;
            for (std::size_t i = 0; i < out.size(); ++i)
                if (out[i].nei < 0 && out[i].patch < 6 && nOld[static_cast<std::size_t>(out[i].own)] > 1)
                    sides[{out[i].own, out[i].patch}].push_back(i);
            std::vector<char> gone(out.size(), 0);
            std::size_t nGone = 0;
            for (auto& [key, ids] : sides) {
                for (bool joined = true; joined && ids.size() > 1;) {
                    joined = false;
                    for (std::size_t a = 0; a < ids.size() && !joined; ++a)
                        for (std::size_t b = a + 1; b < ids.size() && !joined; ++b) {
                            std::vector<label> jv;
                            if (!joinFaces(out, std::vector<std::size_t>{ids[a], ids[b]}, jv)) continue;
                            out[ids[a]].v = std::move(jv);
                            gone[ids[b]] = 1;
                            ++nGone;
                            ids.erase(ids.begin() + static_cast<std::ptrdiff_t>(b));
                            joined = true;
                        }
                }
            }
            if (nGone) {
                std::size_t w2 = 0;
                for (std::size_t i = 0; i < out.size(); ++i)
                    if (!gone[i]) {
                        if (w2 != i) out[w2] = std::move(out[i]);
                        ++w2;
                    }
                out.resize(w2);
            }
        }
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
    std::vector<char> isActive;  // per face of out, this pass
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
            isActive.assign(out.size(), 0);
#pragma omp parallel for schedule(static)
            for (long long ii = 0; ii < static_cast<long long>(out.size()); ++ii)
                isActive[static_cast<std::size_t>(ii)] = active(out[static_cast<std::size_t>(ii)]) ? 1 : 0;
            std::vector<std::pair<std::uint64_t, std::size_t>> keys;
            for (std::size_t i = 0; i < out.size(); ++i)
                if (isActive[i] && out[i].nei >= 0)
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
                    if (w != i) {
                        out[w] = std::move(out[i]);
                        isActive[w] = isActive[i];
                    }
                    ++w;
                }
            out.resize(w);
            isActive.resize(w);
        }
        // Small or inverted cut pieces merge into the neighbour they share
        // the largest face with.
        std::vector<std::size_t> act;
        for (std::size_t i = 0; i < out.size(); ++i)
            if (isActive[i]) act.push_back(i);
        std::vector<D3> fc(act.size()), fa(act.size());
        std::vector<D3> cEst(static_cast<std::size_t>(nCellsOut), D3{0, 0, 0});
        std::vector<int> nf(static_cast<std::size_t>(nCellsOut), 0);
#pragma omp parallel for schedule(static)
        for (long long jj = 0; jj < static_cast<long long>(act.size()); ++jj) {
            const auto j = static_cast<std::size_t>(jj);
            const auto& v = out[act[j]].v;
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
        }
        for (std::size_t j = 0; j < act.size(); ++j) {
            const OutFace& f = out[act[j]];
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
        auto faceGeom = [&](const auto& v, D3& fcOut, D3& faOut) {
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
            if (!split(std::vector<label>(out[i].v), centre, parts)) {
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
            // A cell whose only inverted faces are zone-surface walls (a
            // merged piece along a sharp edge of a box zone, its tiny wall
            // triangle facing back) is not dropped, which would leave a hole
            // walled by the zone's faces: it merges with the cell across
            // those walls, the walls going. (The zone then has a cell on
            // both of its sides there, as where the cut kept a piece of it
            // inside a cell.)
            if (round < 3) {
                std::map<label, std::vector<std::size_t>> invertedOf;
                std::set<label> otherBad;
                for (std::size_t i = 0; i < out.size(); ++i) {
                    const bool ownBad = dot(fa[i], sub(fc[i], cc[static_cast<std::size_t>(out[i].own)])) <= 0;
                    const bool neiBad =
                        out[i].nei >= 0 && dot(fa[i], sub(fc[i], cc[static_cast<std::size_t>(out[i].nei)])) >= 0;
                    const bool zoneWall = out[i].nei < 0 && zonePatch[static_cast<std::size_t>(out[i].patch)];
                    if (ownBad) {
                        if (zoneWall)
                            invertedOf[out[i].own].push_back(i);
                        else
                            otherBad.insert(out[i].own);
                    }
                    if (neiBad) otherBad.insert(out[i].nei);
                }
                std::multimap<std::vector<label>, std::size_t> zoneFaceAt;
                for (std::size_t i = 0; i < out.size(); ++i)
                    if (out[i].nei < 0 && zonePatch[static_cast<std::size_t>(out[i].patch)]) {
                        std::vector<label> key(out[i].v.begin(), out[i].v.end());
                        std::sort(key.begin(), key.end());
                        zoneFaceAt.emplace(std::move(key), i);
                    }
                std::vector<label> rep(static_cast<std::size_t>(nCellsOut));
                for (label c = 0; c < nCellsOut; ++c) rep[static_cast<std::size_t>(c)] = c;
                std::vector<char> gone(out.size(), 0), touched(static_cast<std::size_t>(nCellsOut), 0);
                std::size_t nAcross = 0;
                for (const auto& [c, faces] : invertedOf) {
                    if (otherBad.count(c) || !badWallCells.count(c) || touched[static_cast<std::size_t>(c)]) continue;
                    std::vector<std::pair<std::size_t, std::size_t>> pairs;
                    for (std::size_t i : faces) {
                        std::vector<label> key(out[i].v.begin(), out[i].v.end());
                        std::sort(key.begin(), key.end());
                        // The partner: the other side's wall on the same
                        // points (sheet walls share their points).
                        std::size_t partner = out.size();
                        const auto range = zoneFaceAt.equal_range(key);
                        for (auto it = range.first; it != range.second; ++it)
                            if (it->second != i) partner = it->second;
                        if (partner == out.size() || out[partner].own == c) {
                            pairs.clear();
                            break;
                        }
                        pairs.emplace_back(i, partner);
                    }
                    if (pairs.empty()) continue;
                    bool free = true;
                    for (const auto& [i, j] : pairs) free = free && !touched[static_cast<std::size_t>(out[j].own)];
                    if (!free) continue;
                    for (const auto& [i, j] : pairs) {
                        gone[i] = gone[j] = 1;
                        touched[static_cast<std::size_t>(out[j].own)] = 1;
                        unite(rep, c, out[j].own);
                    }
                    touched[static_cast<std::size_t>(c)] = 1;
                    ++nAcross;
                }
                if (nAcross) {
                    std::size_t w = 0;
                    for (std::size_t i = 0; i < out.size(); ++i)
                        if (!gone[i]) {
                            if (w != i) out[w] = std::move(out[i]);
                            ++w;
                        }
                    out.resize(w);
                    stats.zoneMerged += nAcross;
                    applyMerge(rep);
                    badWallCells.clear();
                    continue;
                }
            }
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
            // Compacted in place (a second face list would add to the peak).
            std::size_t w = 0;
            for (std::size_t i = 0; i < out.size(); ++i) {
                OutFace& f = out[i];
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
                if (w != i) out[w] = std::move(f);
                ++w;
            }
            out.resize(w);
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
            auto wallSkew = [&](const auto& v, const D3& centre) {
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
                    if (out[i].nei < 0 && out[i].patch >= 6 && !zonePatch[static_cast<std::size_t>(out[i].patch)])
                        wallsOf[out[i].own].push_back(i);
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
                std::size_t w = 0;
                for (std::size_t i = 0; i < out.size(); ++i)
                    if (!gone[i]) {
                        if (w != i) out[w] = std::move(out[i]);
                        ++w;
                    }
                out.resize(w);
                for (OutFace& f : added) out.push_back(std::move(f));
                fresh = false;
                stats.skewJoined += nJoin;
            }
            // Skewed wall faces the join left (mostly a cell's only wall
            // face, a small triangle at one side of it): the cell merges with
            // the neighbour cell, sharing a point with the face, that moves
            // the centre over it, when every face of the merged cell keeps a
            // positive pyramid and no face gets more skewed than it was or
            // than checkMesh allows.
            auto intSkew = [&](const auto& v, const D3& c, const D3& a, const D3& co, const D3& cn) {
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
                std::size_t w = 0;
                for (std::size_t i = 0; i < out.size(); ++i) {
                    OutFace& f = out[i];
                    f.own = renum[static_cast<std::size_t>(f.own)];
                    if (f.nei >= 0) {
                        f.nei = renum[static_cast<std::size_t>(f.nei)];
                        if (f.nei == f.own) continue;  // between the merged pair
                        if (f.nei < f.own) {
                            std::swap(f.own, f.nei);
                            std::reverse(f.v.begin(), f.v.end());
                        }
                    }
                    if (w != i) out[w] = std::move(f);
                    ++w;
                }
                out.resize(w);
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
    // A surface tangent to a side of the box (propeller's outer cylinder
    // touches the blockMesh box along a line) leaves slivers of box face
    // lying on the surface. They take the surface's patch, as snappyHexMesh's
    // snap gives them, so the box patch is not left with a few stray faces.
    {
        std::vector<int> near;
        for (OutFace& f : out) {
            if (f.nei >= 0 || f.patch >= 6) continue;
            // Slivers only (area under 5% of the longest edge squared); a
            // whole box face on a coplanar surface keeps the box patch.
            D3 lo = points[static_cast<std::size_t>(f.v[0])], hi = lo, an{0, 0, 0};
            double longest = 0;
            for (std::size_t k = 0; k < f.v.size(); ++k) {
                const D3& a = points[static_cast<std::size_t>(f.v[k])];
                const D3& b = points[static_cast<std::size_t>(f.v[(k + 1) % f.v.size()])];
                an = add(an, cross(a, b));
                const D3 e = sub(b, a);
                longest = std::max(longest, dot(e, e));
                for (int d = 0; d < 3; ++d) {
                    lo[d] = std::min(lo[d], a[d]);
                    hi[d] = std::max(hi[d], a[d]);
                }
            }
            if (0.5 * std::sqrt(dot(an, an)) > 0.05 * longest) continue;
            // Within a hundredth of the sliver's length of the surface (the
            // facets of a tangent cylinder sit a little inside the box).
            const double tol = 0.01 * std::sqrt(longest);
            grid.query(sub(lo, D3{tol, tol, tol}), add(hi, D3{tol, tol, tol}), near);
            if (near.empty()) continue;
            int patch = -1;
            bool onSurface = true;
            for (label pv : f.v) {
                const D3& q = points[static_cast<std::size_t>(pv)];
                double best = tol;
                int bestPatch = -1;
                for (int t : near) {
                    const Triangle& tr = tris[static_cast<std::size_t>(t)];
                    if (tr.zone || tr.twin >= 0 || tr.patch < 6) continue;
                    const D3 d = sub(closestOnTriangle(q, tr.p[0], tr.p[1], tr.p[2]), q);
                    const double dd = std::sqrt(dot(d, d));
                    if (dd <= best) {
                        best = dd;
                        bestPatch = tr.patch;
                    }
                }
                if (bestPatch < 0) {
                    onSurface = false;
                    break;
                }
                if (patch < 0) patch = bestPatch;
            }
            if (onSurface && patch >= 0) {
                f.patch = patch;
                ++stats.tangentSides;
            }
        }
    }
    // Sorted through small keys: std::sort makes the same comparisons and
    // moves whatever the element type, so the order (ties included) is the
    // one sorting the faces themselves gives, without moving their lists.
    {
        struct Key {
            label own, nei, patch;
            std::uint32_t at;
        };
        std::vector<Key> keys(out.size());
        for (std::size_t i = 0; i < out.size(); ++i)
            keys[i] = {out[i].own, out[i].nei, out[i].patch, static_cast<std::uint32_t>(i)};
        std::sort(keys.begin(), keys.end(), [](const Key& p, const Key& q) {
            const bool pi = p.nei >= 0, qi = q.nei >= 0;
            if (pi != qi) return pi;
            if (pi) return std::tie(p.own, p.nei) < std::tie(q.own, q.nei);
            return std::tie(p.patch, p.own) < std::tie(q.patch, q.own);
        });
        std::vector<OutFace> sorted;
        sorted.reserve(out.size());
        for (const Key& k : keys) sorted.push_back(std::move(out[k.at]));
        out.swap(sorted);
    }
    PolyMesh m;
    m.nCells = nCellsOut;
    std::vector<label> pointNew(points.size(), -1);
    {
        std::size_t nv = 0, ni = 0;
        for (const OutFace& f : out) {
            nv += f.v.size();
            ni += f.nei >= 0;
        }
        m.faceVertices.reserve(nv);
        m.faceOffsets.reserve(out.size() + 1);
        m.owner.reserve(out.size());
        m.neighbour.reserve(ni);
    }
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
    std::vector<label> patchSize(patchNames.size(), 0);
    for (const OutFace& f : out)
        if (f.nei < 0 && f.patch >= 0 && static_cast<std::size_t>(f.patch) < patchNames.size())
            ++patchSize[static_cast<std::size_t>(f.patch)];
    for (std::size_t p = 0; p < patchNames.size(); ++p) {
        Patch pp;
        pp.name = patchNames[p];
        pp.type = patchTypes[p];
        pp.start = start;
        pp.size = patchSize[p];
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

// Layered triangles larger than their cubes are split (edges longer than
// two cubes at their midpoint, at the midpoint; conforming, so the welded
// offset surface stays closed) before the offset: a vertex at a sharp
// edge stops its layers, and a box face given as two triangles has only
// such vertices, so without interior ones it would get none. Sheet and
// zone triangles, and edges they share, stay whole. Split triangles keep
// their index for the first piece; the others are appended.
std::size_t splitForLayers(const mesher::Octree& tree, const std::vector<char>& layeredPatch,
                           std::vector<Triangle>& tris) {
    std::size_t nAdded = 0;
    auto edgeLen = [](const D3& a, const D3& b) { return std::sqrt(dot(sub(a, b), sub(a, b))); };
    auto finish = [](Triangle& t) {
        for (int q = 0; q < 3; ++q) {
            t.lo[q] = std::min({t.p[0][q], t.p[1][q], t.p[2][q]});
            t.hi[q] = std::max({t.p[0][q], t.p[1][q], t.p[2][q]});
        }
    };
    struct EdgeHash {
        std::size_t operator()(const std::pair<D3, D3>& e) const {
            std::size_t h = 1469598103934665603ull;
            for (const D3* p : {&e.first, &e.second})
                for (double x : *p) h = (h ^ std::hash<double>()(x)) * 1099511628211ull;
            return h;
        }
    };
    auto key = [](const D3& a, const D3& b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); };
    // Only triangles with an edge longer than its cube are looked at;
    // each round halves those edges.
    std::vector<char> cand(tris.size(), 0);
    for (std::size_t t = 0; t < tris.size(); ++t)
        cand[t] = tris[t].twin < 0 && !tris[t].zone && layeredPatch[static_cast<std::size_t>(tris[t].patch)];
    for (int round = 0; round < 12; ++round) {
        std::unordered_set<std::pair<D3, D3>, EdgeHash> split;
        for (std::size_t t = 0; t < tris.size(); ++t) {
            if (!cand[t]) continue;
            bool any = false;
            for (int k = 0; k < 3; ++k) {
                const D3 &a = tris[t].p[k], &b = tris[t].p[(k + 1) % 3];
                const long l = tree.findLeaf(mul(0.5, add(a, b)));
                if (l < 0) continue;
                if (edgeLen(a, b) > 2 * tree.cellSize(tree.leaves()[static_cast<std::size_t>(l)].level)) {
                    split.insert(key(a, b));
                    any = true;
                }
            }
            cand[t] = any;
        }
        if (split.empty()) break;
        // Edges that a sheet or zone triangle uses stay whole.
        for (const Triangle& tr : tris)
            if (tr.twin >= 0 || tr.zone)
                for (int k = 0; k < 3; ++k) split.erase(key(tr.p[k], tr.p[(k + 1) % 3]));
        if (split.empty()) break;
        const std::size_t n0 = tris.size();
        for (std::size_t t = 0; t < n0; ++t) {
            const Triangle tr = tris[t];
            std::array<bool, 3> cut{};
            int nCut = 0;
            for (int k = 0; k < 3; ++k) {
                cut[static_cast<std::size_t>(k)] = split.count(key(tr.p[k], tr.p[(k + 1) % 3])) != 0;
                nCut += cut[static_cast<std::size_t>(k)];
            }
            if (nCut == 0) continue;
            std::vector<std::array<D3, 3>> pieces;
            pieces.reserve(4);
            auto mid = [&](int k) { return mul(0.5, add(tr.p[k], tr.p[(k + 1) % 3])); };
            if (nCut == 3) {
                const D3 a = mid(0), b = mid(1), c = mid(2);
                pieces.push_back({tr.p[0], a, c});
                pieces.push_back({a, tr.p[1], b});
                pieces.push_back({c, b, tr.p[2]});
                pieces.push_back({a, b, c});
            } else if (nCut == 1) {
                int k = 0;
                while (!cut[static_cast<std::size_t>(k)]) ++k;
                const D3 m = mid(k);
                const D3 &p0 = tr.p[k], &p1 = tr.p[(k + 1) % 3], &p2 = tr.p[(k + 2) % 3];
                pieces.push_back({p0, m, p2});
                pieces.push_back({m, p1, p2});
            } else {
                int k = 0;  // the edge not cut
                while (cut[static_cast<std::size_t>(k)]) ++k;
                // Edges k (p0 p1, whole), k+1 (p1 p2) and k+2 (p2 p0) cut.
                const D3 &p0 = tr.p[k], &p1 = tr.p[(k + 1) % 3], &p2 = tr.p[(k + 2) % 3];
                const D3 m1 = mid((k + 1) % 3), m2 = mid((k + 2) % 3);
                pieces.push_back({m1, p2, m2});
                // The quad p0 p1 m1 m2 by its shorter diagonal.
                if (edgeLen(p0, m1) <= edgeLen(p1, m2)) {
                    pieces.push_back({p0, p1, m1});
                    pieces.push_back({p0, m1, m2});
                } else {
                    pieces.push_back({p0, p1, m2});
                    pieces.push_back({p1, m1, m2});
                }
            }
            for (std::size_t i = 0; i < pieces.size(); ++i) {
                Triangle c = tr;
                for (int q = 0; q < 3; ++q) c.p[q] = pieces[i][static_cast<std::size_t>(q)];
                finish(c);
                if (i == 0)
                    tris[t] = c;
                else {
                    tris.push_back(c);
                    cand.push_back(cand[t]);
                    ++nAdded;
                }
            }
        }
    }
    return nAdded;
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
    struct PointHash {
        std::size_t operator()(const D3& p) const {
            std::size_t h = 1469598103934665603ull;
            for (double x : p) h = (h ^ std::hash<double>()(x)) * 1099511628211ull;
            return h;
        }
    };
    std::unordered_map<D3, int, PointHash> index;
    index.reserve(nTris);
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
    struct PairHash {
        std::size_t operator()(const std::pair<int, int>& e) const {
            return std::hash<long long>()((static_cast<long long>(e.first) << 32) ^ static_cast<unsigned>(e.second));
        }
    };
    // Directed edge -> triangles (only the components it joins matter, not
    // the order they are joined in).
    std::unordered_map<std::pair<int, int>, std::vector<std::size_t>, PairHash> edges;
    edges.reserve(3 * nTris);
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
        if (!layeredPatch[static_cast<std::size_t>(tr.patch)] || tr.twin >= 0) continue;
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
        if (!layeredPatch[static_cast<std::size_t>(tris[t].patch)] || hTri[t] <= 0 || tris[t].twin >= 0) continue;
        const long v = vote[root(static_cast<int>(t))];
        if (v == 0) {
            ++nNoSide;
            continue;
        }
        layered[t] = 1;
        tris[t].fluidSide = v < 0 ? -1 : 1;
        tris[t].mitred = os.mitre;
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
        if (tr.mitred && os.mitreFlatSpan > 0) {
            tr.mitreByCorner = true;
            for (int k = 0; k < 3; ++k)
                if (st.mitredVertex[static_cast<std::size_t>(tv[t][static_cast<std::size_t>(k)])])
                    tr.mitredCorners |= static_cast<unsigned char>(1u << k);
        }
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
    if (os.mitre) std::cout << ", " << st.mitred << " mitred";
    if (!os.mitre && st.sharpConvexLength > 0)
        std::cout << ", sharp convex edges " << st.sharpConvexLength << " long (" << st.flatSharpLength
                  << " between flat faces)";
    if (nFlipped) std::cout << ", " << nFlipped << " triangles facing away from the fluid";
    if (nNoSide) std::cout << ", " << nNoSide << " triangles with fluid on both or no sides left without layers";
    std::cout << "\n";
    // Bodies whose sharp convex edges are mostly between flat faces (boxes,
    // buildings): layers that taper to nothing at those edges lower the
    // drag and can make the solver diverge (windAroundBuildings, in OpenFOAM
    // as well); flat mitring keeps them sharp.
    if (!os.mitre && st.flatSharpLength > 0.5 * st.sharpConvexLength)
        std::cout << "Note: most sharp edges here are between flat faces (" << st.flatSharpLength << " of "
                  << st.sharpConvexLength
                  << " long). Default layers taper to nothing at such edges, which lowers the drag and can make "
                     "the solver diverge; layerControls { mitreEdges true; mitreFlatSpan 2; mitreFlatAngle 1; } "
                     "keeps them sharp (docs/poly-hexcore-guide.md)\n";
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
// `keepPatch`: patches whose faces this leaves as they are (zone sides).
// Faces of patches from firstWallPatch on are handled; those before
// firstSurfacePatch (the domain box's sides) only join faces of their own
// patch.
// Centres of the cells on faces whose skewness (checkMesh's measure)
// exceeds limit.
// Points, face centres and area vectors, and cell centres as OpenFOAM computes them.
struct MeshCentres {
    std::vector<D3> P, fc, fa, cc;
};
MeshCentres meshCentres(const PolyMesh& m) {
    const auto nF = static_cast<std::size_t>(m.nFaces());
    const auto nC = static_cast<std::size_t>(m.nCells);
    const std::size_t nInt = m.neighbour.size();
    std::vector<D3> P(m.points.size());
    for (std::size_t i = 0; i < P.size(); ++i)
        P[i] = {static_cast<double>(m.points[i].x), static_cast<double>(m.points[i].y),
                static_cast<double>(m.points[i].z)};
    std::vector<D3> fc(nF), fa(nF);
    for (std::size_t f = 0; f < nF; ++f) {
        const label* v = m.face(static_cast<label>(f));
        const auto n = static_cast<std::size_t>(m.faceSize(static_cast<label>(f)));
        D3 pc{0, 0, 0};
        for (std::size_t k = 0; k < n; ++k) pc = add(pc, P[static_cast<std::size_t>(v[k])]);
        pc = mul(1.0 / static_cast<double>(n), pc);
        D3 sumN{0, 0, 0}, sumNc{0, 0, 0};
        double sumA = 0;
        for (std::size_t k = 0; k < n; ++k) {
            const D3& a = P[static_cast<std::size_t>(v[k])];
            const D3& b = P[static_cast<std::size_t>(v[(k + 1) % n])];
            const D3 nn = cross(sub(b, a), sub(pc, a));
            const double an = std::sqrt(dot(nn, nn));
            sumN = add(sumN, nn);
            sumA += an;
            sumNc = add(sumNc, mul(an, add(add(a, b), pc)));
        }
        fc[f] = sumA < 1e-300 ? pc : mul(1.0 / (3.0 * sumA), sumNc);
        fa[f] = mul(0.5, sumN);
    }
    std::vector<D3> est(nC, D3{0, 0, 0}), cc(nC, D3{0, 0, 0});
    std::vector<double> nFc(nC, 0.0), vol(nC, 0.0);
    for (std::size_t f = 0; f < nF; ++f) {
        const auto o = static_cast<std::size_t>(m.owner[f]);
        est[o] = add(est[o], fc[f]);
        nFc[o] += 1;
        if (f < nInt) {
            const auto q = static_cast<std::size_t>(m.neighbour[f]);
            est[q] = add(est[q], fc[f]);
            nFc[q] += 1;
        }
    }
    for (std::size_t c = 0; c < nC; ++c) est[c] = mul(1.0 / std::max(1.0, nFc[c]), est[c]);
    auto addPyr = [&](std::size_t c, std::size_t f, double sign) {
        const double pv = sign * dot(fa[f], sub(fc[f], est[c])) / 3.0;
        vol[c] += pv;
        cc[c] = add(cc[c], mul(pv, add(mul(0.75, fc[f]), mul(0.25, est[c]))));
    };
    for (std::size_t f = 0; f < nF; ++f) {
        addPyr(static_cast<std::size_t>(m.owner[f]), f, 1.0);
        if (f < nInt) addPyr(static_cast<std::size_t>(m.neighbour[f]), f, -1.0);
    }
    for (std::size_t c = 0; c < nC; ++c) cc[c] = std::abs(vol[c]) > 1e-300 ? mul(1.0 / vol[c], cc[c]) : est[c];
    return {std::move(P), std::move(fc), std::move(fa), std::move(cc)};
}

std::vector<D3> skewedCellCentres(const PolyMesh& m, double limit) {
    const auto nF = static_cast<std::size_t>(m.nFaces());
    const std::size_t nInt = m.neighbour.size();
    MeshCentres g = meshCentres(m);
    const std::vector<D3>& P = g.P;
    const std::vector<D3>& fc = g.fc;
    const std::vector<D3>& fa = g.fa;
    const std::vector<D3>& cc = g.cc;
    auto skewNorm = [&](std::size_t f, const D3& sv, double fd) {
        const double msv = std::sqrt(dot(sv, sv));
        const D3 svh = mul(1.0 / (msv + 1e-300), sv);
        const label* v = m.face(static_cast<label>(f));
        for (label k = 0; k < m.faceSize(static_cast<label>(f)); ++k)
            fd = std::max(fd, std::abs(dot(svh, sub(P[static_cast<std::size_t>(v[k])], fc[f]))));
        return msv / fd;
    };
    std::vector<D3> outC;
    for (std::size_t f = 0; f < nF; ++f) {
        const D3& co = cc[static_cast<std::size_t>(m.owner[f])];
        double sk;
        if (f < nInt) {
            const D3& cn = cc[static_cast<std::size_t>(m.neighbour[f])];
            const D3 d = sub(cn, co), cpf = sub(fc[f], co);
            const double ad = dot(fa[f], d);
            sk = std::abs(ad) <= 0
                     ? 1e300
                     : skewNorm(f, sub(cpf, mul(dot(fa[f], cpf) / ad, d)), 0.2 * std::sqrt(dot(d, d)) + 1e-300);
        } else {
            const double ma = std::sqrt(dot(fa[f], fa[f]));
            if (ma <= 0) continue;
            const D3 n = mul(1.0 / ma, fa[f]), cpf = sub(fc[f], co);
            const D3 d = mul(dot(n, cpf), n);
            sk = skewNorm(f, sub(cpf, d), 0.4 * std::sqrt(dot(d, d)) + 1e-300);
        }
        if (sk <= limit) continue;
        outC.push_back(co);
        if (f < nInt) outC.push_back(cc[static_cast<std::size_t>(m.neighbour[f])]);
    }
    return outC;
}

std::size_t mergeSkewedWallCells(PolyMesh& m, label firstWallPatch, const std::vector<char>& keepPatch = {},
                                 label firstSurfacePatch = -1, bool internalToo = false) {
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
        auto patchAt = [&](std::size_t f) -> label {
            for (std::size_t p = 0; p < m.patches.size(); ++p)
                if (static_cast<label>(f) >= m.patches[p].start &&
                    static_cast<label>(f) < m.patches[p].start + m.patches[p].size)
                    return static_cast<label>(p);
            return -1;
        };
        std::vector<char> keepFace(nF, 0);
        for (std::size_t p = 0; p < keepPatch.size() && p < m.patches.size(); ++p)
            if (keepPatch[p])
                for (label i = 0; i < m.patches[p].size; ++i)
                    keepFace[static_cast<std::size_t>(m.patches[p].start + i)] = 1;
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
                if (touched[static_cast<std::size_t>(c)] || goneFace[i] || keepFace[i]) continue;
                const D3& centre = CC(static_cast<std::size_t>(c));
                const double si = wallSkew(i, centre);
                if (si <= 4) continue;
                const double mi = std::sqrt(dot(FA(i), FA(i)));
                double best = si;
                std::size_t bestJ = nF;
                std::vector<label> bestV;
                for (std::size_t j : facesOf(static_cast<std::size_t>(c))) {
                    if (j == i || j < static_cast<std::size_t>(wallStart) || goneFace[j] || keepFace[j]) continue;
                    if (firstSurfacePatch >= 0) {
                        const label pi = patchAt(i), pj = patchAt(j);
                        if (pi != pj && (pi < firstSurfacePatch || pj < firstSurfacePatch)) continue;
                    }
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
            if (touched[static_cast<std::size_t>(c)] || keepFace[i]) continue;
            const double si = wallSkew(i, CC(static_cast<std::size_t>(c)));
            if (si <= 4) continue;
            const std::vector<label> vi = pts(i);
            double best = si;
            std::vector<label> bestG;
            // The merged cell of group g (c first) if it is valid: the skew
            // of face i from its centre, else infinity.
            std::string why;
            auto tryGroup = [&](const std::vector<label>& g) {
                auto inG = [&](label x) { return std::find(g.begin(), g.end(), x) != g.end(); };
                std::vector<std::pair<std::size_t, label>> fs;
                for (label x : g)
                    for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                        if (k >= nInt || !inG(other(k, x))) fs.emplace_back(k, x);
                D3 mc;
                double vol;
                centreOf(fs, mc, vol);
                if (vol <= 0) {
                    why = "vol";
                    return 1e300;
                }
                const double sm = wallSkew(i, mc);
                if (sm >= best) {
                    why = "skew " + std::to_string(sm);
                    return 1e300;
                }
                for (const auto& [k, x] : fs) {
                    const double sign = own(k) == x ? 1.0 : -1.0;
                    if (sign * dot(FA(k), sub(FC(k), mc)) <= 1e-3 * std::sqrt(dot(FA(k), FA(k))) * std::cbrt(vol)) {
                        why = "pyramid (skew " + std::to_string(sm) + ")";
                        return 1e300;
                    }
                    if (k == i) continue;
                    const double s1 = skewOf(k, x, mc), s0 = skewOf(k, x, CC(static_cast<std::size_t>(x)));
                    if (s1 > std::max(4.0, s0)) {
                        why = "other face skew " + std::to_string(s1) + " (skew " + std::to_string(sm) + ")";
                        return 1e300;
                    }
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
                const label* hv = m.face(static_cast<label>(h));
                const label hn = m.faceSize(static_cast<label>(h));
                for (label k = 0; k < hn; ++k)
                    sharesPoint = sharesPoint || std::find(vi.begin(), vi.end(), hv[k]) != vi.end();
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
            if (bestG.empty()) {
                if (std::getenv("VELA_PHC_SKEWDBG")) {
                    std::cerr << "skewed wall face " << i << " at " << FC(i)[0] << " " << FC(i)[1] << " " << FC(i)[2]
                              << " skew " << si << " candidates " << cand.size();
                    for (label n : cand) {
                        why.clear();
                        tryGroup({c, n});
                        std::cerr << " | " << why;
                    }
                    std::cerr << '\n';
                }
                continue;
            }
            for (label x : bestG)
                for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                    if (k < nInt) touched[static_cast<std::size_t>(other(k, x))] = 1;
            for (label x : bestG) touched[static_cast<std::size_t>(x)] = 1;
            for (std::size_t k = 1; k < bestG.size(); ++k) into[static_cast<std::size_t>(bestG[k])] = c;
            ++nMerge;
        }
        // Skewed internal faces (a small cell beside a cut cell, a layer
        // cell under one): the two cells merge when the merged cell is
        // valid as above (positive pyramids, no face more skewed than it
        // was or than checkMesh allows).
        // Every internal face's skewness first, in parallel (the geometry
        // does not change within a pass, so the values are the ones the
        // loop below would compute).
        std::vector<double> siPre;
        if (internalToo) {
#pragma omp parallel for schedule(dynamic, 4096)
            for (long long ff = 0; ff < static_cast<long long>(nF); ++ff) geom(static_cast<std::size_t>(ff));
#pragma omp parallel for schedule(dynamic, 1024)
            for (long long cc = 0; cc < static_cast<long long>(nC); ++cc) {
                const auto c = static_cast<std::size_t>(cc);
                if (cDone[c]) continue;
                std::vector<std::pair<std::size_t, label>> fs;
                for (std::size_t k : facesOf(c)) fs.emplace_back(k, static_cast<label>(c));
                double v;
                centreOf(fs, ccv[c], v);
                cDone[c] = 1;
            }
            siPre.resize(nInt);
#pragma omp parallel for schedule(dynamic, 4096)
            for (long long ii = 0; ii < static_cast<long long>(nInt); ++ii) {
                const auto i = static_cast<std::size_t>(ii);
                const D3& co = ccv[static_cast<std::size_t>(m.owner[i])];
                const D3& cn = ccv[static_cast<std::size_t>(m.neighbour[i])];
                siPre[i] = intSkew(i, co, cn);
                // A face whose pyramid from either cell's centre is inverted
                // (a concave merged cell, checkMesh's face-pyramid error)
                // goes in as the most skewed.
                if (dot(fav[i], sub(fcv[i], co)) <= 0 || dot(fav[i], sub(cn, fcv[i])) <= 0) siPre[i] = 1e299;
            }
        }
        if (internalToo)
            for (std::size_t i = 0; i < nInt; ++i) {
                const label c = m.owner[i], n = m.neighbour[i];
                if (touched[static_cast<std::size_t>(c)] || touched[static_cast<std::size_t>(n)]) continue;
                const double si = siPre[i];
                if (si <= 4) continue;
                // Merged cell of group g valid: positive pyramids, no face
                // more skewed than before or than 4. Returns face i's new
                // skewness (0 when it is inside the group), else infinity.
                auto tryInternal = [&](const std::vector<label>& g) {
                    auto inG = [&](label x) { return std::find(g.begin(), g.end(), x) != g.end(); };
                    for (label x : g)
                        if (touched[static_cast<std::size_t>(x)]) return 1e300;
                    std::vector<std::pair<std::size_t, label>> fs;
                    for (label x : g)
                        for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                            if (k >= nInt || !inG(other(k, x))) fs.emplace_back(k, x);
                    D3 mc;
                    double vol;
                    centreOf(fs, mc, vol);
                    if (vol <= 0) return 1e300;
                    double sNew = 0;
                    for (const auto& [k, x] : fs) {
                        const double sign = own(k) == x ? 1.0 : -1.0;
                        if (sign * dot(FA(k), sub(FC(k), mc)) <= 1e-3 * std::sqrt(dot(FA(k), FA(k))) * std::cbrt(vol))
                            return 1e300;
                        if (k < nInt && touched[static_cast<std::size_t>(other(k, x))]) return 1e300;
                        const double s1 = skewOf(k, x, mc);
                        if (k == i) {
                            sNew = s1;
                            continue;
                        }
                        if (s1 > std::max(4.0, skewOf(k, x, CC(static_cast<std::size_t>(x))))) return 1e300;
                    }
                    return sNew;
                };
                // The pair itself, else either cell with one of its other
                // neighbours (a thin layer cell with the cell above it).
                std::vector<std::vector<label>> groups{{c, n}};
                for (label a : {c, n})
                    for (std::size_t h : facesOf(static_cast<std::size_t>(a))) {
                        if (h >= nInt || h == i) continue;
                        const label x = other(h, a);
                        if (x == c || x == n) continue;
                        groups.push_back({std::min(a, x), std::max(a, x)});
                    }
                double best = std::min(si, 4.0);
                std::vector<label> bestG;
                for (const auto& g : groups) {
                    const double sm = tryInternal(g);
                    if (sm < best ||
                        (sm <= best && bestG.empty() && sm < 1e300 && g.size() == 2 &&
                         std::find(g.begin(), g.end(), c) != g.end() && std::find(g.begin(), g.end(), n) != g.end())) {
                        best = sm;
                        bestG = g;
                    }
                }
                if (bestG.empty()) {
                    if (std::getenv("VELA_PHC_SKEWDBG"))
                        std::cerr << "skewed internal face " << i << " at " << FC(i)[0] << " " << FC(i)[1] << " "
                                  << FC(i)[2] << " skew " << si << " not merged (" << groups.size() << " groups)\n";
                    continue;
                }
                for (label x : bestG)
                    for (std::size_t k : facesOf(static_cast<std::size_t>(x)))
                        if (k < nInt) touched[static_cast<std::size_t>(other(k, x))] = 1;
                for (label x : bestG) touched[static_cast<std::size_t>(x)] = 1;
                into[static_cast<std::size_t>(bestG[1])] = bestG[0];
                ++nMerge;
            }
        if (nMerge == 0) break;
        total += nMerge;
        // The geometry and the cells' face lists are not needed past here:
        // freed, so that they do not add to the peak of the rebuild.
        {
            auto release = [](auto& x) { std::decay_t<decltype(x)>().swap(x); };
            release(P);
            release(fcv);
            release(fav);
            release(fDone);
            release(cfStart);
            release(cfList);
            release(ccv);
            release(cDone);
            release(siPre);
            release(keepFace);
            release(touched);
        }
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
        // Internal faces by (owner, neighbour), then boundary faces by
        // (patch, owner), each stably: two counting passes per part (the
        // order a stable comparison sort gives, in linear time).
        {
            std::vector<F> tmp(faces.size());
            auto pass = [&](const F* b, const F* e, F* to, std::size_t nKeys, auto key) {
                std::vector<std::size_t> at(nKeys + 1, 0);
                for (const F* f = b; f != e; ++f) ++at[static_cast<std::size_t>(key(*f)) + 1];
                for (std::size_t k = 0; k < nKeys; ++k) at[k + 1] += at[k];
                for (const F* f = b; f != e; ++f) to[at[static_cast<std::size_t>(key(*f))]++] = *f;
            };
            const auto mid = std::stable_partition(faces.begin(), faces.end(), [](const F& f) { return f.nei >= 0; });
            const auto nI = static_cast<std::size_t>(mid - faces.begin());
            const auto nCk = static_cast<std::size_t>(nNew), nPk = m.patches.size();
            pass(faces.data(), faces.data() + nI, tmp.data(), nCk, [](const F& f) { return f.nei; });
            pass(tmp.data(), tmp.data() + nI, faces.data(), nCk, [](const F& f) { return f.own; });
            pass(faces.data() + nI, faces.data() + faces.size(), tmp.data() + nI, nCk,
                 [](const F& f) { return f.own; });
            pass(tmp.data() + nI, tmp.data() + faces.size(), faces.data() + nI, nPk,
                 [](const F& f) { return f.patch; });
        }
        PolyMesh r;
        r.nCells = nNew;
        // Offsets first; points numbered in order of first use (one pass
        // over the vertex lists), then the lists filled in parallel.
        const std::size_t nOut = faces.size();
        auto vertsOf = [&](const F& f, std::size_t k) {
            if (f.src < 0) return joinedFaces[static_cast<std::size_t>(-1 - f.src)].v[k];
            const label n = m.faceSize(static_cast<label>(f.src));
            const label* x = m.face(static_cast<label>(f.src));
            return f.rev ? x[n - 1 - static_cast<label>(k)] : x[k];
        };
        auto sizeOf = [&](const F& f) {
            return f.src < 0 ? joinedFaces[static_cast<std::size_t>(-1 - f.src)].v.size()
                             : static_cast<std::size_t>(m.faceSize(static_cast<label>(f.src)));
        };
        r.faceOffsets.resize(nOut + 1);
        r.faceOffsets[0] = 0;
        for (std::size_t i = 0; i < nOut; ++i)
            r.faceOffsets[i + 1] = r.faceOffsets[i] + static_cast<label>(sizeOf(faces[i]));
        std::vector<label> pointNew(m.points.size(), -1);
        label nPts = 0;
        for (std::size_t i = 0; i < nOut; ++i) {
            const std::size_t n = sizeOf(faces[i]);
            for (std::size_t k = 0; k < n; ++k) {
                label& np = pointNew[static_cast<std::size_t>(vertsOf(faces[i], k))];
                if (np < 0) np = nPts++;
            }
        }
        r.points.resize(static_cast<std::size_t>(nPts));
        r.faceVertices.resize(static_cast<std::size_t>(r.faceOffsets[nOut]));
        r.owner.resize(nOut);
        std::size_t nIntOut = 0;
        while (nIntOut < nOut && faces[nIntOut].nei >= 0) ++nIntOut;
        r.neighbour.resize(nIntOut);
#pragma omp parallel for schedule(static)
        for (long long qq = 0; qq < static_cast<long long>(m.points.size()); ++qq)
            if (const label np = pointNew[static_cast<std::size_t>(qq)]; np >= 0)
                r.points[static_cast<std::size_t>(np)] = m.points[static_cast<std::size_t>(qq)];
#pragma omp parallel for schedule(static)
        for (long long ii = 0; ii < static_cast<long long>(nOut); ++ii) {
            const auto i = static_cast<std::size_t>(ii);
            const F& f = faces[i];
            const std::size_t n = sizeOf(f);
            label* to = r.faceVertices.data() + r.faceOffsets[i];
            for (std::size_t k = 0; k < n; ++k) to[k] = pointNew[static_cast<std::size_t>(vertsOf(f, k))];
            r.owner[i] = f.own;
            if (i < nIntOut) r.neighbour[i] = f.nei;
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

// Cells left with an inverted face pyramid (seen from the cell's centre,
// checkMesh's test) by the stages after the cut's own drops (the cut
// against a mitred offset surface can leave one where a part is thinner
// than the layers): dropped, their faces to kept cells becoming wall faces
// of the dropped cell's wall patch. Cells with no wall face stay. Returns
// the number dropped; cellData (one value per cell) follows the
// renumbering.
std::size_t dropInvertedCells(PolyMesh& m, std::vector<double>* cellData) {
    std::size_t total = 0;
    for (int round = 0; round < 3; ++round) {
        const auto nF = static_cast<std::size_t>(m.nFaces());
        const auto nC = static_cast<std::size_t>(m.nCells);
        const std::size_t nInt = m.neighbour.size();
        std::vector<D3> fc(nF), fa(nF);
#pragma omp parallel
        {
            std::vector<D3> x;
#pragma omp for schedule(static)
            for (std::size_t f = 0; f < nF; ++f) {
                const label* v = m.face(static_cast<label>(f));
                x.clear();
                for (label k = 0; k < m.faceSize(static_cast<label>(f)); ++k) {
                    const Vec3& q = m.points[static_cast<std::size_t>(v[k])];
                    x.push_back({q.x, q.y, q.z});
                }
                D3 pc{0, 0, 0};
                for (const D3& q : x) pc = add(pc, q);
                pc = mul(1.0 / static_cast<double>(x.size()), pc);
                if (x.size() == 3) {
                    fc[f] = pc;
                    fa[f] = mul(0.5, cross(sub(x[1], x[0]), sub(x[2], x[0])));
                    continue;
                }
                D3 sumN{0, 0, 0}, sumNc{0, 0, 0};
                double sumA = 0;
                for (std::size_t k = 0; k < x.size(); ++k) {
                    const D3& p0 = x[k];
                    const D3& p1 = x[(k + 1) % x.size()];
                    const D3 n = cross(sub(p1, p0), sub(pc, p0));
                    const double an = std::sqrt(dot(n, n));
                    sumN = add(sumN, n);
                    sumA += an;
                    sumNc = add(sumNc, mul(an, add(add(p0, p1), pc)));
                }
                fc[f] = sumA < 1e-300 ? pc : mul(1.0 / (3.0 * sumA), sumNc);
                fa[f] = mul(0.5, sumN);
            }
        }
        // Cell centres (face-centre estimate, then pyramid-volume weighted),
        // sums in face order.
        std::vector<D3> est(nC, D3{0, 0, 0}), cc(nC, D3{0, 0, 0});
        std::vector<int> nfc(nC, 0);
        std::vector<double> cv(nC, 0.0);
        for (std::size_t f = 0; f < nF; ++f)
            for (int side = 0; side < (f < nInt ? 2 : 1); ++side) {
                const auto c = static_cast<std::size_t>(side ? m.neighbour[f] : m.owner[f]);
                est[c] = add(est[c], fc[f]);
                ++nfc[c];
            }
        for (std::size_t c = 0; c < nC; ++c) est[c] = mul(1.0 / std::max(1, nfc[c]), est[c]);
        for (std::size_t f = 0; f < nF; ++f)
            for (int side = 0; side < (f < nInt ? 2 : 1); ++side) {
                const auto c = static_cast<std::size_t>(side ? m.neighbour[f] : m.owner[f]);
                const double pv = (side ? -1.0 : 1.0) * dot(fa[f], sub(fc[f], est[c])) / 3.0;
                cv[c] += pv;
                cc[c] = add(cc[c], mul(pv, add(mul(0.75, fc[f]), mul(0.25, est[c]))));
            }
        for (std::size_t c = 0; c < nC; ++c) cc[c] = cv[c] > 0 ? mul(1.0 / cv[c], cc[c]) : est[c];
        std::vector<char> bad(nC, 0);
        for (std::size_t f = 0; f < nF; ++f) {
            const auto o = static_cast<std::size_t>(m.owner[f]);
            if (!(dot(fa[f], sub(fc[f], cc[o])) > 0)) bad[o] = 1;
            if (f < nInt) {
                const auto n = static_cast<std::size_t>(m.neighbour[f]);
                if (!(dot(fa[f], sub(fc[f], cc[n])) < 0)) bad[n] = 1;
            }
        }
        // The wall patch each bad cell's faces go to: that of its largest
        // wall face.
        std::vector<label> wallPatch(nC, -1);
        std::vector<double> wallArea(nC, 0.0);
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (!isWallPatchType(m.patches[p].type)) continue;
            for (label f = m.patches[p].start; f < m.patches[p].start + m.patches[p].size; ++f) {
                const auto o = static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)]);
                const double a = std::sqrt(dot(fa[static_cast<std::size_t>(f)], fa[static_cast<std::size_t>(f)]));
                if (bad[o] && a > wallArea[o]) {
                    wallArea[o] = a;
                    wallPatch[o] = static_cast<label>(p);
                }
            }
        }
        std::size_t nDrop = 0;
        for (std::size_t c = 0; c < nC; ++c) {
            if (bad[c] && wallPatch[c] < 0) bad[c] = 0;
            if (bad[c]) ++nDrop;
        }
        if (nDrop == 0) break;
        // Never drop two neighbours in one round (the face between them
        // would have no side left); the other goes next round.
        for (std::size_t f = 0; f < nInt; ++f) {
            const auto o = static_cast<std::size_t>(m.owner[f]), n = static_cast<std::size_t>(m.neighbour[f]);
            if (bad[o] && bad[n]) {
                bad[n] = 0;
                --nDrop;
            }
        }
        total += nDrop;
        std::vector<label> renum(nC, -1);
        label nNew = 0;
        for (std::size_t c = 0; c < nC; ++c)
            if (!bad[c]) renum[c] = nNew++;
        struct F {
            std::size_t src;
            label own, nei, patch;
            bool rev;
        };
        std::vector<F> faces;
        faces.reserve(nF);
        for (std::size_t f = 0; f < nF; ++f) {
            const auto o = static_cast<std::size_t>(m.owner[f]);
            if (f < nInt) {
                const auto n = static_cast<std::size_t>(m.neighbour[f]);
                if (bad[o])
                    faces.push_back({f, renum[n], -1, wallPatch[o], true});
                else if (bad[n])
                    faces.push_back({f, renum[o], -1, wallPatch[n], false});
                else
                    faces.push_back({f, renum[o], renum[n], -1, false});
            } else if (!bad[o]) {
                faces.push_back({f, renum[o], -1, m.whichPatch(static_cast<label>(f)), false});
            }
        }
        std::stable_sort(faces.begin(), faces.end(), [](const F& a, const F& b) {
            const bool ia = a.nei >= 0, ib = b.nei >= 0;
            if (ia != ib) return ia;
            if (ia) return std::tie(a.own, a.nei) < std::tie(b.own, b.nei);
            return std::tie(a.patch, a.src) < std::tie(b.patch, b.src);
        });
        PolyMesh r;
        r.nCells = nNew;
        std::vector<label> pointNew(m.points.size(), -1);
        r.faceOffsets.push_back(0);
        std::vector<label> patchSize(m.patches.size(), 0);
        std::vector<label> v;
        for (const F& f : faces) {
            const label* x = m.face(static_cast<label>(f.src));
            v.assign(x, x + m.faceSize(static_cast<label>(f.src)));
            if (f.rev) std::reverse(v.begin(), v.end());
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
            if (f.nei >= 0)
                r.neighbour.push_back(f.nei);
            else
                ++patchSize[static_cast<std::size_t>(f.patch)];
        }
        label start = static_cast<label>(r.neighbour.size());
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            Patch pp = m.patches[p];
            pp.start = start;
            pp.size = patchSize[p];
            start += pp.size;
            r.patches.push_back(pp);
        }
        r.validate();
        if (cellData && cellData->size() == nC) {
            std::vector<double> d(static_cast<std::size_t>(nNew));
            for (std::size_t c = 0; c < nC; ++c)
                if (renum[c] >= 0) d[static_cast<std::size_t>(renum[c])] = (*cellData)[c];
            *cellData = std::move(d);
        }
        m = std::move(r);
    }
    return total;
}

// Skewed faces left after the merges: most are tiny strips and triangles
// cut where a thin sheet's edge or a sharp edge crosses a cube. Their
// short edges (one, or a thin strip's two ends at once; or a short edge of
// their cells) are collapsed to a point when every face of the cells
// around gets no more skewed than the limit (or than it was), no more
// non-orthogonal than 70 degrees (or than it was), and every cell keeps a
// positive volume and positive face pyramids. Faces left with fewer than
// three points go. Points on the pinned patches (the box sides, zone
// surfaces) do not move. The collapses are kept as a point map and applied
// in one rebuild at the end; after the first pass only the cells around
// earlier collapses are looked at again.
std::size_t collapseSkewedFaceEdges(PolyMesh& m, const std::vector<char>& pinnedPatch, double maxSkew = 4.0) {
    const auto nF = static_cast<std::size_t>(m.nFaces());
    const auto nC = static_cast<std::size_t>(m.nCells);
    const std::size_t nInt = m.neighbour.size();
    const std::size_t nP = m.points.size();
    std::vector<D3> P(nP);
    for (std::size_t i = 0; i < nP; ++i)
        P[i] = {static_cast<double>(m.points[i].x), static_cast<double>(m.points[i].y),
                static_cast<double>(m.points[i].z)};
    // Point map: each point's survivor (itself unless collapsed); members
    // of each survivor.
    std::vector<label> mapTo(nP);
    for (std::size_t p = 0; p < nP; ++p) mapTo[p] = static_cast<label>(p);
    std::map<label, std::vector<label>> members;
    auto root = [&](label q) {
        while (mapTo[static_cast<std::size_t>(q)] != q) q = mapTo[static_cast<std::size_t>(q)];
        return q;
    };
    // A face's vertices after the collapses so far (empty: gone).
    auto vertsOf = [&](std::size_t f) {
        const label* x = m.face(static_cast<label>(f));
        const label n = m.faceSize(static_cast<label>(f));
        std::vector<label> v;
        v.reserve(static_cast<std::size_t>(n));
        for (label k = 0; k < n; ++k) {
            const label r = root(x[k]);
            if (v.empty() || v.back() != r) v.push_back(r);
        }
        while (v.size() > 1 && v.front() == v.back()) v.pop_back();
        if (v.size() < 3) v.clear();
        return v;
    };
    // Face centre and area vector of a vertex list (OpenFOAM's way).
    auto faceGeom = [](const std::vector<D3>& x, D3& c, D3& a) {
        if (x.size() == 3) {
            c = mul(1.0 / 3.0, add(add(x[0], x[1]), x[2]));
            a = mul(0.5, cross(sub(x[1], x[0]), sub(x[2], x[0])));
            return;
        }
        D3 pc{0, 0, 0};
        for (const D3& q : x) pc = add(pc, q);
        pc = mul(1.0 / static_cast<double>(x.size()), pc);
        D3 sumN{0, 0, 0}, sumNc{0, 0, 0};
        double sumA = 0;
        for (std::size_t k = 0; k < x.size(); ++k) {
            const D3& p0 = x[k];
            const D3& p1 = x[(k + 1) % x.size()];
            const D3 n = cross(sub(p1, p0), sub(pc, p0));
            const double an = std::sqrt(dot(n, n));
            sumN = add(sumN, n);
            sumA += an;
            sumNc = add(sumNc, mul(an, add(add(p0, p1), pc)));
        }
        c = sumA < 1e-300 ? pc : mul(1.0 / (3.0 * sumA), sumNc);
        a = mul(0.5, sumN);
    };
    // Cell centre and volume from its faces (centre, area, sign).
    struct CF {
        D3 c, a;
        double s;
    };
    auto cellGeom = [](const std::vector<CF>& fs, D3& centre, double& vol) {
        D3 est{0, 0, 0};
        for (const CF& q : fs) est = add(est, q.c);
        est = mul(1.0 / static_cast<double>(fs.size()), est);
        vol = 0;
        D3 mm{0, 0, 0};
        for (const CF& q : fs) {
            const double pv = q.s * dot(q.a, sub(q.c, est)) / 3.0;
            vol += pv;
            mm = add(mm, mul(pv, add(mul(0.75, q.c), mul(0.25, est))));
        }
        centre = std::abs(vol) > 1e-300 ? mul(1.0 / vol, mm) : est;
    };
    // OpenFOAM's face skewness (checkMesh's).
    auto skewOf = [](const std::vector<D3>& x, const D3& c, const D3& a, const D3& co, const D3* cn) {
        const double ma = std::sqrt(dot(a, a));
        if (ma <= 0) return 1e300;
        D3 sv;
        double ref;
        if (cn) {
            const D3 d = sub(*cn, co), cpf = sub(c, co);
            const double ad = dot(a, d);
            if (std::abs(ad) <= 0) return 1e300;
            sv = sub(cpf, mul(dot(a, cpf) / ad, d));
            ref = 0.2 * std::sqrt(dot(d, d)) + 1e-300;
        } else {
            const D3 n = mul(1.0 / ma, a), cpf = sub(c, co);
            const D3 d = mul(dot(n, cpf), n);
            sv = sub(cpf, d);
            ref = 0.4 * std::sqrt(dot(d, d)) + 1e-300;
        }
        const double msv = std::sqrt(dot(sv, sv));
        const D3 svh = mul(1.0 / (msv + 1e-300), sv);
        double fd = ref;
        for (const D3& q : x) fd = std::max(fd, std::abs(dot(svh, sub(q, c))));
        return msv / fd;
    };
    auto nonOrthCos = [](const D3& a, const D3& co, const D3& cn) {
        const D3 d = sub(cn, co);
        return dot(a, d) / (std::sqrt(dot(a, a) * dot(d, d)) + 1e-300);
    };
    // Faces of each cell, faces of each point (of the mesh as given).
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
    std::vector<std::size_t> pfStart(nP + 1, 0), pfList(m.faceVertices.size());
    for (label q : m.faceVertices) ++pfStart[static_cast<std::size_t>(q) + 1];
    for (std::size_t p = 0; p < nP; ++p) pfStart[p + 1] += pfStart[p];
    {
        std::vector<std::size_t> fill(pfStart.begin(), pfStart.end() - 1);
        for (std::size_t f = 0; f < nF; ++f)
            for (label k = 0; k < m.faceSize(static_cast<label>(f)); ++k)
                pfList[fill[static_cast<std::size_t>(m.face(static_cast<label>(f))[k])]++] = f;
    }
    std::vector<char> pinned(nP, 0);
    for (std::size_t p = 0; p < m.patches.size() && p < pinnedPatch.size(); ++p)
        if (pinnedPatch[p])
            for (label f = m.patches[p].start; f < m.patches[p].start + m.patches[p].size; ++f)
                for (label k = 0; k < m.faceSize(f); ++k) pinned[static_cast<std::size_t>(m.face(f)[k])] = 1;
    // Geometry of the collapsed mesh, worked out when first needed
    // (the first pass fills it all, in parallel).
    std::vector<D3> fc(nF), fa(nF), cc(nC);
    std::vector<double> cv(nC);
    std::vector<char> fOk(nF, 0), cOk(nC, 0);
    auto FG = [&](std::size_t f) {
        if (!fOk[f]) {
            std::vector<D3> x;
            for (label q : vertsOf(f)) x.push_back(P[static_cast<std::size_t>(q)]);
            if (x.empty()) {
                fc[f] = fa[f] = {0, 0, 0};
            } else {
                faceGeom(x, fc[f], fa[f]);
            }
            fOk[f] = 1;
        }
    };
    auto cellFaces = [&](std::size_t c, std::vector<CF>& fs) {
        fs.clear();
        for (std::size_t k = cfStart[c]; k < cfStart[c + 1]; ++k) {
            const std::size_t f = cfList[k];
            FG(f);
            if (dot(fa[f], fa[f]) > 0 || !vertsOf(f).empty())
                fs.push_back({fc[f], fa[f], m.owner[f] == static_cast<label>(c) ? 1.0 : -1.0});
        }
    };
    auto CG = [&](std::size_t c) {
        if (!cOk[c]) {
            std::vector<CF> fs;
            cellFaces(c, fs);
            cellGeom(fs, cc[c], cv[c]);
            cOk[c] = 1;
        }
    };
    auto faceSkew = [&](std::size_t f) {
        const std::vector<label> v = vertsOf(f);
        if (v.empty()) return 0.0;
        std::vector<D3> x;
        for (label q : v) x.push_back(P[static_cast<std::size_t>(q)]);
        FG(f);
        const auto o = static_cast<std::size_t>(m.owner[f]);
        CG(o);
        if (f < nInt) {
            const auto n = static_cast<std::size_t>(m.neighbour[f]);
            CG(n);
            return skewOf(x, fc[f], fa[f], cc[o], &cc[n]);
        }
        return skewOf(x, fc[f], fa[f], cc[o], nullptr);
    };
    {
#pragma omp parallel
        {
            std::vector<D3> x;
#pragma omp for schedule(static)
            for (std::size_t f = 0; f < nF; ++f) {
                const label* v = m.face(static_cast<label>(f));
                x.clear();
                for (label k = 0; k < m.faceSize(static_cast<label>(f)); ++k)
                    x.push_back(P[static_cast<std::size_t>(v[k])]);
                faceGeom(x, fc[f], fa[f]);
                fOk[f] = 1;
            }
#pragma omp barrier
            std::vector<CF> fs;
#pragma omp for schedule(static)
            for (std::size_t c = 0; c < nC; ++c) {
                fs.clear();
                for (std::size_t k = cfStart[c]; k < cfStart[c + 1]; ++k) {
                    const std::size_t f = cfList[k];
                    fs.push_back({fc[f], fa[f], m.owner[f] == static_cast<label>(c) ? 1.0 : -1.0});
                }
                cellGeom(fs, cc[c], cv[c]);
                cOk[c] = 1;
            }
        }
    }
    std::vector<double> skew(nF);
#pragma omp parallel
    {
        std::vector<D3> x;
#pragma omp for schedule(static)
        for (std::size_t f = 0; f < nF; ++f) {
            const label* v = m.face(static_cast<label>(f));
            x.clear();
            for (label k = 0; k < m.faceSize(static_cast<label>(f)); ++k)
                x.push_back(P[static_cast<std::size_t>(v[k])]);
            const auto o = static_cast<std::size_t>(m.owner[f]);
            skew[f] =
                skewOf(x, fc[f], fa[f], cc[o], f < nInt ? &cc[static_cast<std::size_t>(m.neighbour[f])] : nullptr);
        }
    }
    std::vector<std::size_t> skewed;
    for (std::size_t f = 0; f < nF; ++f)
        if (skew[f] > maxSkew) skewed.push_back(f);
    const double cosLimit = std::cos(70.0 * M_PI / 180.0);
    // A collapse: point `from` joins point `to`, which moves to `at`.
    struct Move {
        label from, to;
        D3 at;
    };
    // Faces holding point q (or a point collapsed into it).
    auto facesAt = [&](label q, std::vector<std::size_t>& out) {
        auto add1 = [&](label r) {
            for (std::size_t k = pfStart[static_cast<std::size_t>(r)]; k < pfStart[static_cast<std::size_t>(r) + 1];
                 ++k)
                out.push_back(pfList[k]);
        };
        add1(q);
        if (const auto it = members.find(q); it != members.end())
            for (label r : it->second) add1(r);
    };
    // True when the cells around stay valid; worst skew of the faces
    // around in `worst`, the cells around in `cellsOut`.
    auto trial = [&](const std::vector<Move>& mv, double& worst, std::vector<std::size_t>& cellsOut) {
        std::vector<std::size_t> af;
        for (const Move& x : mv) {
            facesAt(x.from, af);
            facesAt(x.to, af);
        }
        std::sort(af.begin(), af.end());
        af.erase(std::unique(af.begin(), af.end()), af.end());
        auto pos = [&](label q) {
            for (const Move& x : mv)
                if (q == x.to) return x.at;
            return P[static_cast<std::size_t>(q)];
        };
        auto target = [&](label q) {
            for (const Move& x : mv)
                if (q == x.from) return x.to;
            return q;
        };
        std::map<std::size_t, std::vector<label>> nv;  // new vertex lists (empty: face gone)
        std::map<std::size_t, std::pair<D3, D3>> ng;
        std::set<std::vector<label>> seen;
        for (std::size_t f : af) {
            const std::vector<label> v0 = vertsOf(f);
            if (v0.empty()) continue;
            std::vector<label> v;
            for (label q : v0) {
                const label r = target(q);
                if (v.empty() || v.back() != r) v.push_back(r);
            }
            while (v.size() > 1 && v.front() == v.back()) v.pop_back();
            for (const Move& x : mv)
                if (std::count(v.begin(), v.end(), x.to) > 1) return false;  // pinched face
            if (v.size() < 3) v.clear();
            if (!v.empty()) {
                // Two faces of one cell made one (the two sides of a sheet
                // share their points, but not a cell).
                std::vector<label> key(v);
                std::sort(key.begin(), key.end());
                key.push_back(m.owner[f]);
                bool dup = !seen.insert(key).second;
                if (f < nInt) {
                    key.back() = m.neighbour[f];
                    dup = dup || !seen.insert(key).second;
                }
                if (dup) return false;
                std::vector<D3> x;
                for (label q : v) x.push_back(pos(q));
                D3 c, ar;
                faceGeom(x, c, ar);
                if (dot(ar, ar) < 1e-28) return false;
                ng[f] = {c, ar};
            }
            nv[f] = std::move(v);
        }
        std::vector<std::size_t> cells;
        for (std::size_t f : af) {
            cells.push_back(static_cast<std::size_t>(m.owner[f]));
            if (f < nInt) cells.push_back(static_cast<std::size_t>(m.neighbour[f]));
        }
        std::sort(cells.begin(), cells.end());
        cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        std::map<std::size_t, D3> ncc;
        for (std::size_t c : cells) {
            std::vector<CF> fs;
            for (std::size_t k = cfStart[c]; k < cfStart[c + 1]; ++k) {
                const std::size_t f = cfList[k];
                const double s = m.owner[f] == static_cast<label>(c) ? 1.0 : -1.0;
                const auto it = nv.find(f);
                if (it == nv.end()) {
                    if (vertsOf(f).empty()) continue;
                    FG(f);
                    fs.push_back({fc[f], fa[f], s});
                } else if (!it->second.empty()) {
                    const auto& g = ng[f];
                    fs.push_back({g.first, g.second, s});
                }
            }
            if (fs.size() < 4) return false;
            D3 centre;
            double vol;
            cellGeom(fs, centre, vol);
            if (!(vol > 0)) return false;
            for (const CF& q : fs)
                if (!(q.s * dot(q.a, sub(q.c, centre)) > 0)) return false;
            ncc[c] = centre;
        }
        auto centreOf = [&](std::size_t c) -> const D3& {
            const auto it = ncc.find(c);
            if (it != ncc.end()) return it->second;
            CG(c);
            return cc[c];
        };
        worst = 0;
        for (std::size_t c : cells)
            for (std::size_t k = cfStart[c]; k < cfStart[c + 1]; ++k) {
                const std::size_t f = cfList[k];
                const auto it = nv.find(f);
                if (it != nv.end() && it->second.empty()) continue;
                std::vector<label> v = it != nv.end() ? it->second : vertsOf(f);
                if (v.empty()) continue;
                std::vector<D3> x;
                for (label q : v) x.push_back(pos(q));
                FG(f);
                const D3 fcN = it != nv.end() ? ng[f].first : fc[f];
                const D3 faN = it != nv.end() ? ng[f].second : fa[f];
                const auto o = static_cast<std::size_t>(m.owner[f]);
                const D3* cn = nullptr;
                D3 cnv;
                if (f < nInt) {
                    const auto n = static_cast<std::size_t>(m.neighbour[f]);
                    cnv = centreOf(n);
                    cn = &cnv;
                    CG(o);
                    CG(n);
                    const double cNew = nonOrthCos(faN, centreOf(o), cnv);
                    const double cOld = nonOrthCos(fa[f], cc[o], cc[n]);
                    if (cNew < std::min(cosLimit, cOld) - 1e-9) return false;
                }
                const double s = skewOf(x, fcN, faN, centreOf(o), cn);
                if (s > std::max(maxSkew, skew[f])) return false;
                worst = std::max(worst, s);
            }
        cellsOut = std::move(cells);
        return true;
    };
    std::size_t total = 0;
    for (int pass = 0; pass < 6 && !skewed.empty(); ++pass) {
        std::vector<char> lockedCell(nC, 0);
        std::vector<std::size_t> touchedCells;
        std::size_t done = 0;
        for (std::size_t f : skewed) {
            if (vertsOf(f).empty()) continue;
            std::vector<std::size_t> fcells{static_cast<std::size_t>(m.owner[f])};
            if (f < nInt) fcells.push_back(static_cast<std::size_t>(m.neighbour[f]));
            bool locked = false;
            for (std::size_t c : fcells) locked = locked || lockedCell[c];
            if (locked) continue;
            // Candidate edges: of the skewed face and of its cells' faces,
            // shorter than a quarter of the cell's size, shortest first.
            double L = 0;
            for (std::size_t c : fcells) {
                CG(c);
                L = std::max(L, std::cbrt(std::max(cv[c], 0.0)));
            }
            std::vector<std::pair<double, std::pair<label, label>>> edges;
            for (std::size_t c : fcells)
                for (std::size_t k = cfStart[c]; k < cfStart[c + 1]; ++k) {
                    const std::vector<label> v = vertsOf(cfList[k]);
                    for (std::size_t i = 0; i < v.size(); ++i) {
                        label p0 = v[i], p1 = v[(i + 1) % v.size()];
                        if (p0 > p1) std::swap(p0, p1);
                        const D3 e = sub(P[static_cast<std::size_t>(p1)], P[static_cast<std::size_t>(p0)]);
                        const double len = std::sqrt(dot(e, e));
                        if (len < 0.25 * L) edges.push_back({len, {p0, p1}});
                    }
                }
            std::sort(edges.begin(), edges.end());
            edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
            if (edges.size() > 12) edges.resize(12);
            // Ways to collapse an edge: into either end (not a pinned one)
            // or its midpoint.
            auto ways = [&](label p0, label p1) {
                std::vector<Move> w;
                const bool pin0 = pinned[static_cast<std::size_t>(p0)], pin1 = pinned[static_cast<std::size_t>(p1)];
                if (pin0 && pin1) return w;
                if (!pin1) w.push_back({p1, p0, P[static_cast<std::size_t>(p0)]});
                if (!pin0) w.push_back({p0, p1, P[static_cast<std::size_t>(p1)]});
                if (!pin0 && !pin1)
                    w.push_back(
                        {p1, p0, mul(0.5, add(P[static_cast<std::size_t>(p0)], P[static_cast<std::size_t>(p1)]))});
                return w;
            };
            std::vector<std::vector<Move>> tries;
            for (const auto& [len, e] : edges)
                for (const Move& x : ways(e.first, e.second)) tries.push_back({x});
            // A thin strip: two of its three shortest edges, apart, at once.
            {
                const std::vector<label> v = vertsOf(f);
                std::vector<std::pair<double, std::pair<label, label>>> fe;
                for (std::size_t i = 0; i < v.size(); ++i) {
                    const label p0 = v[i], p1 = v[(i + 1) % v.size()];
                    const D3 e = sub(P[static_cast<std::size_t>(p1)], P[static_cast<std::size_t>(p0)]);
                    fe.push_back({std::sqrt(dot(e, e)), {p0, p1}});
                }
                std::sort(fe.begin(), fe.end());
                for (std::size_t i = 0; i < fe.size() && i < 3; ++i)
                    for (std::size_t j = i + 1; j < fe.size() && j < 3; ++j) {
                        const auto [a0, a1] = fe[i].second;
                        const auto [b0, b1] = fe[j].second;
                        if (a0 == b0 || a0 == b1 || a1 == b0 || a1 == b1) continue;
                        if (fe[j].first > 0.25 * L) continue;
                        for (const Move& x : ways(a0, a1))
                            for (const Move& y : ways(b0, b1)) tries.push_back({x, y});
                    }
            }
            double best = 1e300;
            std::vector<Move> bMoves;
            std::vector<std::size_t> bCells;
            for (const std::vector<Move>& mv : tries) {
                double worst;
                std::vector<std::size_t> cells;
                if (!trial(mv, worst, cells)) continue;
                bool clash = false;
                for (std::size_t c : cells) clash = clash || lockedCell[c];
                if (clash) continue;
                if (worst < best) {
                    best = worst;
                    bMoves = mv;
                    bCells = cells;
                }
            }
            if (bMoves.empty()) continue;
            // Apply: the faces and cells around get their geometry again.
            std::vector<std::size_t> af;
            for (const Move& x : bMoves) {
                facesAt(x.from, af);
                facesAt(x.to, af);
            }
            for (const Move& x : bMoves) {
                mapTo[static_cast<std::size_t>(x.from)] = x.to;
                P[static_cast<std::size_t>(x.to)] = x.at;
                auto& mt = members[x.to];
                mt.push_back(x.from);
                if (const auto it = members.find(x.from); it != members.end()) {
                    mt.insert(mt.end(), it->second.begin(), it->second.end());
                    members.erase(it);
                }
            }
            for (std::size_t g : af) fOk[g] = 0;
            for (std::size_t c : bCells) {
                lockedCell[c] = 1;
                cOk[c] = 0;
                touchedCells.push_back(c);
            }
            ++done;
        }
        if (done == 0) break;
        total += done;
        // Next pass: the faces of the cells around the collapses.
        std::vector<std::size_t> next;
        for (std::size_t c : touchedCells)
            for (std::size_t k = cfStart[c]; k < cfStart[c + 1]; ++k) next.push_back(cfList[k]);
        std::sort(next.begin(), next.end());
        next.erase(std::unique(next.begin(), next.end()), next.end());
        skewed.clear();
        for (std::size_t f : next) {
            skew[f] = faceSkew(f);
            if (skew[f] > maxSkew) skewed.push_back(f);
        }
    }
    if (total == 0) return 0;
    // Rebuild: faces with the collapsed points, those left with fewer than
    // three points dropped, unused points dropped.
    PolyMesh r;
    r.nCells = m.nCells;
    std::vector<label> pointNew(nP, -1);
    r.faceOffsets.reserve(nF + 1);
    r.faceVertices.reserve(m.faceVertices.size());
    r.owner.reserve(nF);
    r.neighbour.reserve(nInt);
    r.points.reserve(nP);
    r.faceOffsets.push_back(0);
    std::vector<label> patchSize(m.patches.size(), 0);
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        const Patch& pp = m.patches[p];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            if (!vertsOf(static_cast<std::size_t>(f)).empty()) ++patchSize[p];
    }
    for (std::size_t f = 0; f < nF; ++f) {
        const std::vector<label> v = vertsOf(f);
        if (v.empty()) continue;
        for (label q : v) {
            label& np = pointNew[static_cast<std::size_t>(q)];
            if (np < 0) {
                np = static_cast<label>(r.points.size());
                const D3& x = P[static_cast<std::size_t>(q)];
                r.points.push_back({static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])});
            }
            r.faceVertices.push_back(np);
        }
        r.faceOffsets.push_back(static_cast<label>(r.faceVertices.size()));
        r.owner.push_back(m.owner[f]);
        if (f < nInt) r.neighbour.push_back(m.neighbour[f]);
    }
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
    return total;
}

}  // namespace

namespace {
struct ZoneSurface {
    std::string faceZone, cellZone;
    bool inside = true;                   // the cell zone is inside the surface (its normals point out)
    int patchOut = -1;                    // walls facing along the surface normals (outside cells)
    int patchIn = -1;                     // walls facing against them (inside cells)
    std::set<std::string> regionPatches;  // the surface's own patches (left empty)
    bool hasPoint = false;                // cellZoneInside insidePoint: the side holding `point`
    D3 point{0, 0, 0};
    // faceType: internal (one internal face per surface face), baffle (two
    // walls, `master` on the inside cells and `master`_slave outside, points
    // shared) or boundary (the same with the two sides' points apart).
    std::string faceType = "internal";
    std::string master, masterType;
    // An open surface (allowed for a face zone alone, or with insidePoint:
    // the cell zone is then the cells reached from it without crossing
    // the surface, which with the walls must close it off).
    bool closed = true;
};

// Internal faces `split` (face, cell on the master side) become a face of
// patch `pm` (owned by that cell) and one of `ps` (owned by the other),
// added at the patches' ends. Returns the old-to-new face numbers (-1 for
// the split faces).
std::vector<label> splitToBaffles(PolyMesh& m, const std::vector<std::pair<label, label>>& split, label pm, label ps) {
    const label nF = m.nFaces(), nInt = m.nInternalFaces();
    std::vector<char> gone(static_cast<std::size_t>(nF), 0);
    for (const auto& fc : split) gone[static_cast<std::size_t>(fc.first)] = 1;
    PolyMesh r;
    r.points = m.points;
    r.nCells = m.nCells;
    r.faceOffsets.push_back(0);
    std::vector<label> o2n(static_cast<std::size_t>(nF), -1);
    auto emit = [&](const std::vector<label>& v, label own, label nei) {
        r.faceVertices.insert(r.faceVertices.end(), v.begin(), v.end());
        r.faceOffsets.push_back(static_cast<label>(r.faceVertices.size()));
        r.owner.push_back(own);
        if (nei >= 0) r.neighbour.push_back(nei);
    };
    auto verts = [&](label f) { return std::vector<label>(m.face(f), m.face(f) + m.faceSize(f)); };
    for (label f = 0; f < nInt; ++f)
        if (!gone[static_cast<std::size_t>(f)]) {
            o2n[static_cast<std::size_t>(f)] = r.nFaces();
            emit(verts(f), m.owner[static_cast<std::size_t>(f)], m.neighbour[static_cast<std::size_t>(f)]);
        }
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        Patch P = m.patches[p];
        P.start = r.nFaces();
        for (label f = m.patches[p].start; f < m.patches[p].start + m.patches[p].size; ++f) {
            o2n[static_cast<std::size_t>(f)] = r.nFaces();
            emit(verts(f), m.owner[static_cast<std::size_t>(f)], -1);
        }
        if (static_cast<label>(p) == pm || static_cast<label>(p) == ps)
            for (const auto& [f, c] : split) {
                std::vector<label> v = verts(f);
                const label o = m.owner[static_cast<std::size_t>(f)], n = m.neighbour[static_cast<std::size_t>(f)];
                const label cell = static_cast<label>(p) == pm ? c : (c == o ? n : o);
                if (cell != o) std::reverse(v.begin() + 1, v.end());
                emit(v, cell, -1);
            }
        P.size = r.nFaces() - P.start;
        r.patches.push_back(P);
    }
    m = std::move(r);
    return o2n;
}

// Boundary faces moved to other patches (`to[f - nInternalFaces]`, -1:
// stays), each patch's faces kept in order with the moved ones appended.
void movePatchFaces(PolyMesh& m, const std::vector<label>& to) {
    const label nInt = m.nInternalFaces();
    std::vector<label> patchOf(static_cast<std::size_t>(m.nFaces() - nInt), -1);
    for (std::size_t p = 0; p < m.patches.size(); ++p)
        for (label f = m.patches[p].start; f < m.patches[p].start + m.patches[p].size; ++f)
            patchOf[static_cast<std::size_t>(f - nInt)] = static_cast<label>(p);
    std::vector<std::vector<label>> faces(m.patches.size());
    for (std::size_t p = 0; p < m.patches.size(); ++p)
        for (label f = m.patches[p].start; f < m.patches[p].start + m.patches[p].size; ++f)
            if (to[static_cast<std::size_t>(f - nInt)] < 0) faces[p].push_back(f);
    for (label f = nInt; f < m.nFaces(); ++f)
        if (to[static_cast<std::size_t>(f - nInt)] >= 0)
            faces[static_cast<std::size_t>(to[static_cast<std::size_t>(f - nInt)])].push_back(f);
    std::vector<label> fo(m.faceOffsets.begin(), m.faceOffsets.begin() + nInt + 1);
    std::vector<label> fv(m.faceVertices.begin(),
                          m.faceVertices.begin() + m.faceOffsets[static_cast<std::size_t>(nInt)]);
    std::vector<label> own(m.owner.begin(), m.owner.begin() + nInt);
    label at = nInt;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        m.patches[p].start = at;
        m.patches[p].size = static_cast<label>(faces[p].size());
        for (label f : faces[p]) {
            fv.insert(fv.end(), m.face(f), m.face(f) + m.faceSize(f));
            fo.push_back(static_cast<label>(fv.size()));
            own.push_back(m.owner[static_cast<std::size_t>(f)]);
            ++at;
        }
    }
    m.faceOffsets = std::move(fo);
    m.faceVertices = std::move(fv);
    m.owner = std::move(own);
}

// faceType boundary: the points of the zone's two patches get one copy per
// group of cells around them that internal faces holding the point connect
// (the cells on the two sides), so the sides share no point.
std::size_t splitZonePoints(PolyMesh& m, label pa, label pb) {
    const Patch& A = m.patches[static_cast<std::size_t>(pa)];
    const Patch& B = m.patches[static_cast<std::size_t>(pb)];
    const auto np = static_cast<std::size_t>(m.nPoints());
    std::vector<char> on(np, 0);
    for (const Patch* P : {&A, &B})
        for (label f = P->start; f < P->start + P->size; ++f)
            for (label k = 0; k < m.faceSize(f); ++k) on[static_cast<std::size_t>(m.face(f)[k])] = 1;
    // Faces holding each marked point.
    std::vector<label> off(np + 1, 0);
    for (label f = 0; f < m.nFaces(); ++f)
        for (label k = 0; k < m.faceSize(f); ++k)
            if (on[static_cast<std::size_t>(m.face(f)[k])]) ++off[static_cast<std::size_t>(m.face(f)[k]) + 1];
    for (std::size_t i = 0; i < np; ++i) off[i + 1] += off[i];
    std::vector<label> pf(static_cast<std::size_t>(off[np])), fill(off.begin(), off.end() - 1);
    for (label f = 0; f < m.nFaces(); ++f)
        for (label k = 0; k < m.faceSize(f); ++k) {
            const auto q = static_cast<std::size_t>(m.face(f)[k]);
            if (on[q]) pf[static_cast<std::size_t>(fill[q]++)] = f;
        }
    const label nInt = m.nInternalFaces();
    std::size_t nNew = 0;
    std::unordered_map<label, label> parent;
    std::function<label(label)> root = [&](label c) {
        label r = c;
        while (parent[r] != r) r = parent[r];
        while (parent[c] != r) {
            const label n = parent[c];
            parent[c] = r;
            c = n;
        }
        return r;
    };
    for (std::size_t q = 0; q < np; ++q) {
        if (!on[q]) continue;
        parent.clear();
        for (label i = off[q]; i < off[q + 1]; ++i) {
            const label f = pf[static_cast<std::size_t>(i)];
            const label o = m.owner[static_cast<std::size_t>(f)];
            parent.try_emplace(o, o);
            if (f < nInt) {
                const label n = m.neighbour[static_cast<std::size_t>(f)];
                parent.try_emplace(n, n);
                const label ro = root(o), rn = root(n);
                if (ro != rn) parent[std::max(ro, rn)] = std::min(ro, rn);
            }
        }
        // The group of the lowest cell keeps the point; each other group
        // gets a copy.
        std::map<label, label> copyOf;
        label keep = std::numeric_limits<label>::max();
        for (const auto& [c, r] : parent) {
            (void)r;
            keep = std::min(keep, root(c));
        }
        for (label i = off[q]; i < off[q + 1]; ++i) {
            const label f = pf[static_cast<std::size_t>(i)];
            const label g = root(m.owner[static_cast<std::size_t>(f)]);
            if (g == keep) continue;
            auto [it, fresh] = copyOf.try_emplace(g, -1);
            if (fresh) {
                it->second = static_cast<label>(m.points.size());
                const Vec3 x = m.points[q];
                m.points.push_back(x);
                ++nNew;
            }
            for (label k = m.faceOffsets[static_cast<std::size_t>(f)];
                 k < m.faceOffsets[static_cast<std::size_t>(f) + 1]; ++k)
                if (m.faceVertices[static_cast<std::size_t>(k)] == static_cast<label>(q))
                    m.faceVertices[static_cast<std::size_t>(k)] = it->second;
        }
    }
    return nNew;
}
}  // namespace

PolyMesh buildPolyHexcoreMesh(const std::string& caseDir, const io::Dictionary& dict,
                              const std::map<std::string, SurfaceOverride>* surfaces, io::MeshExtras* zones) {
    {
        const fs::path root(caseDir);
        // Geometry.
        std::vector<Triangle> tris;
        std::vector<std::string> patchNames = {"xMin", "xMax", "yMin", "yMax", "zMin", "zMax"};
        // patchInfo inGroups, by patch name (written into the boundary file).
        std::map<std::string, std::vector<std::string>> patchGroups;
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
        std::vector<ZoneSurface> zoneSurfaces;
        const io::Dictionary& geom = dict.subDict("geometry");
        const io::Dictionary& refinement = dict.subDict("refinement");
        const io::Dictionary* surfLevels = refinement.findDict("surfaces");
        const double featureAngle = refinement.getOrDefault<double>("resolveFeatureAngle", 30.0);
        // Refinement regions: the mode and finest level each asks for. A
        // box in mode inside is a RefinementBox; every other region keeps
        // its shape's triangles (shellSurfaces) to test cube centres with.
        std::map<std::string, std::pair<std::string, int>> regionSpec;
        std::map<std::string, TriSurfaceData> shellSurfaces;
        if (const io::Dictionary* rb = refinement.findDict("regions"))
            for (const io::Entry* e : rb->entries()) {
                if (!e->isDict()) continue;
                const auto lv = shellLevels(e->dict(), "refinement region " + e->keyword());
                int m = 0;
                for (const auto& dl : lv) m = std::max(m, dl.second);
                regionSpec[e->keyword()] = {e->dict().getOrDefault<std::string>("mode", "inside"), m};
            }
        for (const io::Entry* e : geom.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            const std::string type = g.get<std::string>("type");
            const std::string name = g.getOrDefault<std::string>("name", e->keyword());
            const io::Dictionary* sl = findMatching(surfLevels, name);
            std::array<int, 2> level{0, 0};
            if (sl) level = readLevel(*sl, "refinement surfaces " + name);
            auto rs = regionSpec.find(name);
            if (rs == regionSpec.end()) rs = regionSpec.find(e->keyword());
            const bool isBox = type == "searchableBox" || type == "box";
            // Shapes that only refine (named by a region, not a surface)
            // are not walls, as in snappyHexMesh.
            const bool shell = rs != regionSpec.end() && !(isBox && rs->second.first == "inside");
            const bool shellOnly = shell && !sl;
            TriSurfaceData s;
            if (isAnalytic(type)) {
                // Analytic shapes are walls when listed under refinement
                // surfaces (as in snappyHexMesh); otherwise a box is a
                // refinement region and the rest serve collections.
                if (!sl) {
                    if (isBox) boxes[name] = {getPoint(g, "min"), getPoint(g, "max"), -1};
                    if (!shell) continue;
                    level = {rs->second.second, rs->second.second};
                }
                double h0 = 0, hMax = 0;
                D3 hk{0, 0, 0};
                const io::Dictionary& dom = dict.subDict("domain");
                try {
                    h0 = hMax = dom.get<double>("cellSize");
                    hk = {h0, h0, h0};
                } catch (const std::exception&) {
                    const std::vector<double> v = dom.get<std::vector<double>>("cellSize");
                    if (v.size() != 3) throw std::runtime_error("domain cellSize: one size or (hx hy hz)");
                    h0 = *std::min_element(v.begin(), v.end());
                    hMax = *std::max_element(v.begin(), v.end());
                    hk = {v[0], v[1], v[2]};
                }
                const double edge = h0 / std::pow(2.0, std::max(level[1], 0)) / 3.0;
                const D3 edges = mul(edge / h0, hk);
                std::array<D3, 2> clip{};
                const bool clipped =
                    dom.found("min") && dom.found("max") && !dom.getOrDefault<bool>("background", false);
                if (clipped) {
                    clip[0] = getPoint(dom, "min");
                    clip[1] = getPoint(dom, "max");
                    for (int k = 0; k < 3; ++k) {
                        clip[0][k] -= 2 * hMax;
                        clip[1][k] += 2 * hMax;
                    }
                }
                s = analyticSurface(geom, g, e->keyword(), edge, clipped ? &clip : nullptr, &edges);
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
                if (ext == ".vtk") {
                    // Legacy VTK polydata (as snappyHexMesh reads it):
                    // polygons fanned into triangles.
                    const msurf::MeshedSurface m = msurf::readMeshedVtk(raw, e->keyword(), kTool, true);
                    s = TriSurfaceData{};
                    s.points = m.points;
                    for (std::size_t f = 0; f < m.faces.size(); ++f)
                        for (std::size_t k = 1; k + 1 < m.faces[f].size(); ++k) {
                            s.faces.push_back({m.faces[f][0], m.faces[f][k], m.faces[f][k + 1]});
                            s.region.push_back(f < m.zone.size() ? m.zone[f] : 0);
                        }
                    s.regionNames = m.zoneNames;
                    int nr = 0;
                    for (int r : s.region) nr = std::max(nr, r + 1);
                    if (static_cast<int>(s.regionNames.size()) < nr) s.regionNames.resize(static_cast<std::size_t>(nr));
                    if (s.faces.empty())
                        io::refuse(kTool, "surface " + e->keyword() + ": no polygons (lines only?) in the VTK file");
                } else
                    s = ext == ".obj" ? readObjSurface(raw, e->keyword(), kTool)
                                      : readStlSurface(raw, e->keyword(), kTool);
                const auto fixed = repairSurface(s);
                if (fixed[0] + fixed[1] + fixed[2])
                    std::cout << "Surface " << e->keyword() << " repaired: " << fixed[0]
                              << " corners merged (closer than 1e-6 of its size), " << fixed[1]
                              << " collapsed triangles dropped, " << fixed[2] << " T-junction edges split\n";
            }
            if (shell) shellSurfaces[rs->first] = s;
            if (shellOnly) continue;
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
                // patchInfo { type <t>; } on the surface or its region, as
                // in snappyHexMesh (other patchInfo entries are not kept).
                auto readInfo = [&](const io::Dictionary& pi) {
                    patchTypes.back() = pi.getOrDefault<std::string>("type", patchTypes.back());
                    if (pi.found("inGroups")) patchGroups[pn] = pi.get<std::vector<std::string>>("inGroups");
                };
                if (sl)
                    if (const io::Dictionary* pi = sl->findDict("patchInfo")) readInfo(*pi);
                if (sl)
                    if (const io::Dictionary* rd = sl->findDict("regions"))
                        if (const io::Dictionary* rr = findMatching(rd, rn)) {
                            if (rr->found("level"))
                                regionLevel[r] = readLevel(*rr, "refinement surfaces " + name + " regions " + rn);
                            if (const io::Dictionary* pi = rr->findDict("patchInfo")) readInfo(*pi);
                        }
                if (patchTypes.back().rfind("cyclic", 0) == 0 || patchTypes.back() == "processor")
                    io::refuse(kTool, "surface patch type " + patchTypes.back());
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
                t.surface = static_cast<int>(first);
                t.minLevel = regionLevel[std::min(r, nRegions - 1)][0];
                t.maxLevel = regionLevel[std::min(r, nRegions - 1)][1];
                tris.push_back(t);
            }
            // curvatureLevel (nCells start maxLevel ignoreLevel), as in
            // snappyHexMesh: cubes on the surface are refined until there are
            // nCells across its radius of curvature, up to maxLevel; radii
            // smaller than a cube of ignoreLevel are not counted (-1: none).
            // The radius at an edge between two triangles is the distance
            // between their centres over the angle between their normals.
            if (sl && sl->found("curvatureLevel")) {
                const std::vector<double> cv = sl->get<std::vector<double>>("curvatureLevel");
                if (cv.size() != 4 || cv[0] <= 0)
                    throw std::runtime_error("refinement surfaces " + name +
                                             " curvatureLevel: (cellsPerRadius startLevel maxLevel ignoreLevel)");
                const double perRadius = cv[0];
                const int maxCurv = static_cast<int>(cv[2]);
                const int ignoreLevel = static_cast<int>(cv[3]);
                double h0 = 0;
                {
                    const io::Dictionary& dom = dict.subDict("domain");
                    const std::vector<io::Token>& ct = dom.lookupStream("cellSize");
                    for (const io::Token& tk : ct)
                        if (tk.isNumber()) h0 = h0 > 0 ? std::min(h0, tk.number()) : tk.number();
                }
                // Curvature at each point: the mean over its edges of
                // 2 |n.e| / |e|^2 (n the point's area-weighted normal);
                // points on a sharp edge (a face turned by more than
                // resolveFeatureAngle from the point's normal) have none:
                // sharp edges are features, refined by the surface's level.
                const double cosFeature = std::cos(featureAngle * M_PI / 180.0);
                const std::size_t nPts = s.points.size();
                std::vector<D3> pn(nPts, D3{0, 0, 0});
                std::vector<std::vector<label>> nbr(nPts);
                for (std::size_t f = 0; f < s.faces.size(); ++f) {
                    const Triangle& t = tris[first + f];
                    const D3 a2 = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                    for (int k = 0; k < 3; ++k) {
                        const auto pk = static_cast<std::size_t>(s.faces[f][static_cast<std::size_t>(k)]);
                        pn[pk] = add(pn[pk], a2);
                        nbr[pk].push_back(s.faces[f][static_cast<std::size_t>((k + 1) % 3)]);
                        nbr[pk].push_back(s.faces[f][static_cast<std::size_t>((k + 2) % 3)]);
                    }
                }
                for (std::size_t i = 0; i < nPts; ++i) {
                    const double m = std::sqrt(dot(pn[i], pn[i]));
                    if (m > 0) pn[i] = mul(1.0 / m, pn[i]);
                }
                std::vector<char> sharp(nPts, 0);
                for (std::size_t f = 0; f < s.faces.size(); ++f)
                    for (int k = 0; k < 3; ++k) {
                        const auto pk = static_cast<std::size_t>(s.faces[f][static_cast<std::size_t>(k)]);
                        if (dot(tris[first + f].normal, pn[pk]) < cosFeature) sharp[pk] = 1;
                    }
                std::vector<int> pointLevel(nPts, -1);
                for (std::size_t i = 0; i < nPts; ++i) {
                    if (sharp[i] || nbr[i].empty()) continue;
                    std::sort(nbr[i].begin(), nbr[i].end());
                    nbr[i].erase(std::unique(nbr[i].begin(), nbr[i].end()), nbr[i].end());
                    double sum = 0;
                    const auto& pi = s.points[i];
                    for (label q : nbr[i]) {
                        const auto& pq = s.points[static_cast<std::size_t>(q)];
                        const D3 e{pq[0] - pi[0], pq[1] - pi[1], pq[2] - pi[2]};
                        const double ee = dot(e, e);
                        if (ee > 0) sum += 2.0 * std::abs(dot(pn[i], e)) / ee;
                    }
                    const double kappa = sum / static_cast<double>(nbr[i].size());
                    if (kappa <= 0) continue;
                    const double radius = 1.0 / kappa;
                    if (ignoreLevel >= 0 && radius < h0 / std::pow(2.0, ignoreLevel)) continue;
                    pointLevel[i] = std::min(
                        maxCurv, static_cast<int>(std::ceil(std::log2(std::max(1.0, h0 * perRadius / radius)))));
                }
                std::size_t nRaised = 0;
                int deepest = 0;
                for (std::size_t f = 0; f < s.faces.size(); ++f) {
                    int want = -1;
                    for (int k = 0; k < 3; ++k)
                        want = std::max(want,
                                        pointLevel[static_cast<std::size_t>(s.faces[f][static_cast<std::size_t>(k)])]);
                    Triangle& t = tris[first + f];
                    if (want > t.minLevel) {
                        ++nRaised;
                        t.minLevel = want;
                        t.maxLevel = std::max(t.maxLevel, want);
                    }
                    deepest = std::max(deepest, want);
                }
                std::cout << "Surface " << name << ": curvatureLevel raises " << nRaised << " of " << s.faces.size()
                          << " triangles, up to level " << deepest << "\n";
            }
            // A zone surface (snappyHexMesh's faceZone / cellZone keys):
            // one patch per side for now, the reversed copy making it a
            // sheet with fluid on both sides.
            if (sl && (sl->found("faceZone") || sl->found("cellZone"))) {
                ZoneSurface z;
                z.faceZone = sl->getOrDefault<std::string>("faceZone", name);
                z.cellZone = sl->getOrDefault<std::string>("cellZone", "");
                const std::string side = sl->getOrDefault<std::string>("cellZoneInside", "inside");
                if (!z.cellZone.empty() && side != "inside" && side != "outside" && side != "insidePoint")
                    io::refuse(kTool, "cellZoneInside " + side + " (only inside, outside and insidePoint)");
                z.inside = side == "inside";
                if (!z.cellZone.empty() && side == "insidePoint") {
                    if (!sl->found("insidePoint")) io::refuse(kTool, "cellZoneInside insidePoint without insidePoint");
                    z.hasPoint = true;
                    z.point = getPoint(*sl, "insidePoint");
                }
                z.faceType = sl->getOrDefault<std::string>("faceType", "internal");
                if (z.faceType != "internal" && z.faceType != "baffle" && z.faceType != "boundary")
                    io::refuse(kTool, "zone faceType " + z.faceType + " (only internal, baffle and boundary)");
                if (z.faceType != "internal") {
                    if (regionPatch.size() != 1)
                        io::refuse(kTool, "zone faceType " + z.faceType + " on a surface of several regions");
                    z.master = patchNames[static_cast<std::size_t>(regionPatch[0])];
                    z.masterType = patchTypes[static_cast<std::size_t>(regionPatch[0])];
                }
                for (int rp : regionPatch) z.regionPatches.insert(patchNames[static_cast<std::size_t>(rp)]);
                z.patchOut = static_cast<int>(patchNames.size());
                patchNames.push_back(name + "_zoneOut");
                patchTypes.push_back("wall");
                z.patchIn = static_cast<int>(patchNames.size());
                patchNames.push_back(name + "_zoneIn");
                patchTypes.push_back("wall");
                const std::size_t last = tris.size();
                {
                    // Closed: every edge on two triangles (else the inside
                    // is not defined).
                    std::map<std::pair<D3, D3>, int> edges;
                    for (std::size_t t = first; t < last; ++t)
                        for (std::size_t k = 0; k < 3; ++k) ++edges[std::minmax(tris[t].p[k], tris[t].p[(k + 1) % 3])];
                    for (const auto& [e, n] : edges) z.closed = z.closed && n == 2;
                    // Open with inside / outside and no insidePoint: the
                    // side comes from the surface normals (against them for
                    // inside), as OpenFOAM decides it for an open surface.
                    if (!z.closed && !z.cellZone.empty() && !z.hasPoint)
                        std::cout << "Zone " << z.cellZone << ": surface " << name
                                  << " is open; its cells are those reached from the " << side
                                  << " of it (by its normals) without crossing it\n";
                }
                for (std::size_t t = first; t < last; ++t) {
                    tris[t].patch = z.patchOut;
                    tris[t].zone = true;
                    Triangle r = tris[t];
                    std::swap(r.p[1], r.p[2]);
                    r.normal = mul(-1.0, r.normal);
                    r.patch = z.patchIn;
                    tris.push_back(r);
                }
                zoneSurfaces.push_back(std::move(z));
            }
            surfaceTris[name] = {first, tris.size()};
            std::cout << "Surface " << name << ": " << s.faces.size() << " triangles, " << nRegions << " region(s)\n";
        }
        // domain { background true; }: the domain is the existing mesh in
        // constant/polyMesh (blockMesh's, of any shape): its boundary is a
        // surface whose faces keep their patch names and types, meshed at
        // `level` (default (0 0)); the box around it is found from it.
        const io::Dictionary& domD = dict.subDict("domain");
        const bool background = domD.getOrDefault<bool>("background", false);
        // Surface patches (not the domain's, not zones'): their triangles'
        // centres and areas, to compare with the meshed patches' areas.
        const std::size_t nSurfacePatches = patchNames.size();
        std::vector<std::pair<D3, double>> surfaceArea0;
        std::vector<int> surfaceArea0Patch;
        std::vector<char> surfaceArea0Hidden;
        std::vector<std::array<D3, 3>> surfaceArea0Tri;
        for (const Triangle& t : tris) {
            if (t.patch < 6 || static_cast<std::size_t>(t.patch) >= nSurfacePatches || t.zone) continue;
            const D3 c = mul(1.0 / 3.0, add(add(t.p[0], t.p[1]), t.p[2]));
            const D3 n = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
            surfaceArea0.emplace_back(c, 0.5 * std::sqrt(dot(n, n)));
            surfaceArea0Patch.push_back(t.patch);
            surfaceArea0Tri.push_back({t.p[0], t.p[1], t.p[2]});
        }
        // Gaps in closed bodies: a surface part (triangles joined by shared
        // edges) whose free edges are short against its size (a missing
        // triangle, a crack between two solids of one STL) is a closed body
        // with a hole in its triangulation. Its free edges, where they form
        // loops away from other surfaces and the domain's box, are closed
        // with fans, so the body counts as closed (else the inside/outside
        // parity leaks through the hole and the body vanishes). Filler
        // triangles are not in the area check.
        if (!background && domD.found("min") && domD.found("max")) {
            const D3 bl = getPoint(domD, "min"), bh = getPoint(domD, "max");
            double ext = 0;
            for (int k = 0; k < 3; ++k) ext = std::max(ext, bh[k] - bl[k]);
            const double touch = 1e-4 * ext;
            std::map<int, std::vector<std::size_t>> bySurface;
            for (std::size_t t = 0; t < tris.size(); ++t)
                if (tris[t].surface >= 0 && !tris[t].zone) bySurface[tris[t].surface].push_back(t);
            D3 glo{1e300, 1e300, 1e300}, ghi{-1e300, -1e300, -1e300};
            for (const Triangle& t : tris)
                for (int k = 0; k < 3; ++k) {
                    glo[k] = std::min(glo[k], t.lo[k]);
                    ghi[k] = std::max(ghi[k], t.hi[k]);
                }
            std::unique_ptr<TriangleGrid> allGrid;
            const std::size_t nTris0 = tris.size();
            std::size_t nLoops = 0, nParts = 0;
            for (const auto& bs : bySurface) {
                const int sid = bs.first;
                const std::vector<std::size_t>& ts = bs.second;
                // Edges as they appear in their triangles (a -> b).
                std::map<std::pair<D3, D3>, std::vector<std::size_t>> edges;  // sorted key -> triangles (local)
                for (std::size_t i = 0; i < ts.size(); ++i)
                    for (int k = 0; k < 3; ++k)
                        edges[std::minmax(tris[ts[i]].p[k], tris[ts[i]].p[(k + 1) % 3])].push_back(i);
                std::vector<std::size_t> parent(ts.size());
                for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = i;
                auto root = [&](std::size_t i) {
                    while (parent[i] != i) i = parent[i] = parent[parent[i]];
                    return i;
                };
                for (const auto& [e, us] : edges)
                    for (std::size_t j = 1; j < us.size(); ++j) parent[root(us[j])] = root(us[0]);
                struct PartInfo {
                    double area = 0;
                    bool ok = true;
                    std::vector<std::pair<D3, D3>> free;  // directed as in the triangle
                    std::vector<std::size_t> owner;       // local triangle of each free edge
                };
                std::map<std::size_t, PartInfo> parts;
                for (std::size_t i = 0; i < ts.size(); ++i) {
                    const Triangle& t = tris[ts[i]];
                    const D3 n = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                    parts[root(i)].area += 0.5 * std::sqrt(dot(n, n));
                }
                for (const auto& [e, us] : edges) {
                    PartInfo& pi = parts[root(us[0])];
                    // Edges on more than two triangles (solids of one STL
                    // touching) do not bound a hole.
                    if (us.size() != 1) continue;
                    const Triangle& t = tris[ts[us[0]]];
                    for (int k = 0; k < 3; ++k)
                        if (std::pair<D3, D3>(std::minmax(t.p[k], t.p[(k + 1) % 3])) == e) {
                            pi.free.emplace_back(t.p[k], t.p[(k + 1) % 3]);
                            pi.owner.push_back(us[0]);
                        }
                }
                for (auto& kv : parts) {
                    const std::size_t r = kv.first;
                    PartInfo& pi = kv.second;
                    if (pi.free.empty()) continue;
                    // Loops: one free edge out of and one into every corner.
                    std::map<D3, std::size_t> out;
                    std::map<D3, int> in;
                    for (std::size_t j = 0; j < pi.free.size() && pi.ok; ++j) {
                        if (!out.emplace(pi.free[j].first, j).second) pi.ok = false;
                        if (++in[pi.free[j].second] > 1) pi.ok = false;
                    }
                    for (const auto& [q, j] : out)
                        if (!in.count(q)) pi.ok = false;
                    if (!pi.ok) continue;
                    // A free edge on the domain's box or another surface is
                    // closed by it (tyres cut flat on the ground, a pipe whose
                    // ends are inlet discs).
                    auto closedByOther = [&](std::size_t j) {
                        const D3 m = mul(0.5, add(pi.free[j].first, pi.free[j].second));
                        for (int k = 0; k < 3; ++k)
                            if (m[k] <= bl[k] + touch || m[k] >= bh[k] - touch) return true;
                        if (!allGrid) allGrid = std::make_unique<TriangleGrid>(tris, glo, ghi, ext / 64);
                        std::vector<int> near;
                        allGrid->query(sub(m, D3{touch, touch, touch}), add(m, D3{touch, touch, touch}), near);
                        for (int u : near) {
                            if (static_cast<std::size_t>(u) >= nTris0) continue;
                            const Triangle& tr = tris[static_cast<std::size_t>(u)];
                            if (tr.zone) continue;
                            if (tr.surface == sid) {
                                // Same surface: only another part counts.
                                const auto it = std::lower_bound(ts.begin(), ts.end(), static_cast<std::size_t>(u));
                                if (it != ts.end() && *it == static_cast<std::size_t>(u) &&
                                    root(static_cast<std::size_t>(it - ts.begin())) == r)
                                    continue;
                            }
                            const D3 d = sub(m, closestOnTriangle(m, tr.p[0], tr.p[1], tr.p[2]));
                            if (dot(d, d) <= touch * touch) return true;
                        }
                        return false;
                    };
                    // Holes: loops with no edge closed by something else.
                    // Loops partly closed by something else (a sheet ending
                    // on a wall) leave the part alone.
                    std::vector<std::vector<std::size_t>> holes;
                    double holeLen = 0;
                    {
                        std::vector<char> used(pi.free.size(), 0);
                        for (std::size_t j0 = 0; j0 < pi.free.size() && pi.ok; ++j0) {
                            if (used[j0]) continue;
                            std::vector<std::size_t> loop;
                            for (std::size_t j = j0; !used[j]; j = out.at(pi.free[j].second)) {
                                used[j] = 1;
                                loop.push_back(j);
                            }
                            std::size_t nOther = 0;
                            double len = 0;
                            for (std::size_t j : loop) {
                                nOther += closedByOther(j) ? 1 : 0;
                                const D3 d = sub(pi.free[j].second, pi.free[j].first);
                                len += std::sqrt(dot(d, d));
                            }
                            // A hole continues the surface around it: the
                            // triangles on its rim face about the way the
                            // loop does. The open end of a duct (a fan
                            // shroud) has its walls along the loop's normal:
                            // left open.
                            D3 nl{0, 0, 0};
                            for (std::size_t j : loop) nl = add(nl, cross(pi.free[j].first, pi.free[j].second));
                            double along = 0;
                            if (dot(nl, nl) > 0) {
                                nl = mul(1.0 / std::sqrt(dot(nl, nl)), nl);
                                for (std::size_t j : loop) {
                                    const D3 d = sub(pi.free[j].second, pi.free[j].first);
                                    along += std::sqrt(dot(d, d)) * std::abs(dot(nl, tris[ts[pi.owner[j]]].normal));
                                }
                            }
                            const bool continues = along > 0.3 * len;
                            if (nOther == 0 && continues) {
                                holes.push_back(std::move(loop));
                                holeLen += len;
                            } else if (nOther != loop.size())
                                pi.ok = false;
                        }
                    }
                    if (!pi.ok || holes.empty() || !(holeLen < std::sqrt(pi.area))) continue;
                    for (const std::vector<std::size_t>& loop : holes) {
                        D3 c{0, 0, 0};
                        for (std::size_t j : loop) c = add(c, pi.free[j].first);
                        c = mul(1.0 / static_cast<double>(loop.size()), c);
                        for (std::size_t j : loop) {
                            Triangle t = tris[ts[pi.owner[j]]];
                            // Reversed edge, so the filler faces the way its
                            // neighbour does.
                            t.p[0] = pi.free[j].second;
                            t.p[1] = pi.free[j].first;
                            t.p[2] = c;
                            if (loop.size() == 3)
                                t.p[2] = pi.free[loop[(std::find(loop.begin(), loop.end(), j) - loop.begin() + 2) % 3]]
                                             .first;
                            for (int q = 0; q < 3; ++q) {
                                t.lo[q] = std::min({t.p[0][q], t.p[1][q], t.p[2][q]});
                                t.hi[q] = std::max({t.p[0][q], t.p[1][q], t.p[2][q]});
                            }
                            const D3 nn = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                            const double mag = std::sqrt(dot(nn, nn));
                            if (mag <= 0) continue;
                            t.normal = mul(1.0 / mag, nn);
                            tris.push_back(t);
                            if (loop.size() == 3) break;
                        }
                        ++nLoops;
                    }
                    ++nParts;
                }
            }
            if (nLoops)
                std::cout << "Gaps closed: " << nLoops << " holes in " << nParts
                          << " closed parts (free edges shorter than the square root of the part's area)\n";
        }
        // Triangles inside another closed part (a blade's root inside the
        // hub it is pushed into) are wetted by nothing: left out of the
        // area check. Parts: triangles joined by shared corners; closed:
        // every edge used twice; inside: odd crossings of a ray.
        {
            std::vector<int> part(tris.size(), -1);
            {
                std::vector<std::size_t> parent(tris.size());
                for (std::size_t t = 0; t < tris.size(); ++t) parent[t] = t;
                auto find = [&](std::size_t x) {
                    while (parent[x] != x) x = parent[x] = parent[parent[x]];
                    return x;
                };
                std::map<D3, std::size_t> corner;
                for (std::size_t t = 0; t < tris.size(); ++t) {
                    if (tris[t].zone || tris[t].twin >= 0) continue;
                    for (const D3& q : tris[t].p) {
                        const auto [it, fresh] = corner.emplace(q, t);
                        if (!fresh) parent[find(t)] = find(it->second);
                    }
                }
                std::map<std::size_t, int> id;
                for (std::size_t t = 0; t < tris.size(); ++t)
                    if (!tris[t].zone && tris[t].twin < 0)
                        part[t] = id.emplace(find(t), static_cast<int>(id.size())).first->second;
            }
            int nParts = 0;
            for (int q : part) nParts = std::max(nParts, q + 1);
            std::vector<char> closed(static_cast<std::size_t>(nParts), 1);
            {
                std::map<std::pair<D3, D3>, int> uses;
                for (std::size_t t = 0; t < tris.size(); ++t) {
                    if (part[t] < 0) continue;
                    for (int k = 0; k < 3; ++k) {
                        D3 a = tris[t].p[k], b = tris[t].p[(k + 1) % 3];
                        if (b < a) std::swap(a, b);
                        ++uses[{a, b}];
                    }
                }
                for (std::size_t t = 0; t < tris.size(); ++t) {
                    if (part[t] < 0) continue;
                    for (int k = 0; k < 3; ++k) {
                        D3 a = tris[t].p[k], b = tris[t].p[(k + 1) % 3];
                        if (b < a) std::swap(a, b);
                        if (uses[{a, b}] != 2) closed[static_cast<std::size_t>(part[t])] = 0;
                    }
                }
            }
            {
                std::vector<double> volume(static_cast<std::size_t>(nParts), 0.0);
                for (std::size_t t = 0; t < tris.size(); ++t)
                    if (part[t] >= 0)
                        volume[static_cast<std::size_t>(part[t])] +=
                            dot(tris[t].p[0], cross(tris[t].p[1], tris[t].p[2])) / 6;
                for (std::size_t t = 0; t < tris.size(); ++t) {
                    if (part[t] < 0 || !closed[static_cast<std::size_t>(part[t])]) continue;
                    const double v = volume[static_cast<std::size_t>(part[t])];
                    if (v != 0) tris[t].outward = v > 0 ? 1 : -1;
                    tris[t].part = part[t];
                }
            }
            if (nParts > 1) {
                D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (const Triangle& t : tris)
                    for (int k = 0; k < 3; ++k) {
                        lo[k] = std::min(lo[k], t.lo[k]);
                        hi[k] = std::max(hi[k], t.hi[k]);
                    }
                double ext = 0;
                for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo[k]);
                const TriangleGrid all(tris, lo, hi, ext / 128);
                // Odd crossings per part of the ray from a along x to past the box.
                auto crossings = [&](const D3& a, std::vector<int>& hits, std::vector<int>& count, int skip) {
                    const D3 b{hi[0] + 0.01 * ext, a[1] + 1.234567e-3 * ext, a[2] + 0.7654321e-3 * ext};
                    D3 qlo, qhi;
                    for (int k = 0; k < 3; ++k) {
                        qlo[k] = std::min(a[k], b[k]);
                        qhi[k] = std::max(a[k], b[k]);
                    }
                    all.query(qlo, qhi, hits);
                    std::fill(count.begin(), count.end(), 0);
                    const D3 d = sub(b, a);
                    for (int u : hits) {
                        const Triangle& q = tris[static_cast<std::size_t>(u)];
                        const int pq = part[static_cast<std::size_t>(u)];
                        if (pq < 0 || pq == skip || !closed[static_cast<std::size_t>(pq)]) continue;
                        const D3 e1 = sub(q.p[1], q.p[0]), e2 = sub(q.p[2], q.p[0]);
                        const D3 pv = cross(d, e2);
                        const double det = dot(e1, pv);
                        if (std::abs(det) < 1e-300) continue;
                        const double inv = 1.0 / det;
                        const D3 tv = sub(a, q.p[0]);
                        const double uu = dot(tv, pv) * inv;
                        if (uu < 0 || uu > 1) continue;
                        const D3 qv = cross(tv, e1);
                        const double vv = dot(d, qv) * inv;
                        if (vv < 0 || uu + vv > 1) continue;
                        const double sp = dot(e2, qv) * inv;
                        if (sp > 0 && sp < 1) ++count[static_cast<std::size_t>(pq)];
                    }
                };
                // A part around locationInMesh (a room) holds the fluid: not a solid.
                {
                    std::vector<int> hits, count(static_cast<std::size_t>(nParts), 0);
                    crossings(getPoint(dict, "locationInMesh"), hits, count, -1);
                    for (std::size_t q = 0; q < count.size(); ++q)
                        if (count[q] % 2) closed[q] = 0;
                }
                surfaceArea0Hidden.assign(surfaceArea0.size(), 0);
                std::vector<std::size_t> triOf;
                for (std::size_t t = 0; t < tris.size(); ++t) {
                    const Triangle& tr = tris[t];
                    if (tr.patch < 6 || static_cast<std::size_t>(tr.patch) >= nSurfacePatches || tr.zone) continue;
                    triOf.push_back(t);
                }
                const auto nA = static_cast<long long>(triOf.size());
                // A point inside another closed part is inside its bounding
                // box: per part, the closed parts whose boxes meet its box
                // (the ray test runs only for points in one of them).
                std::vector<D3> pLo(static_cast<std::size_t>(nParts), D3{1e300, 1e300, 1e300}),
                    pHi(static_cast<std::size_t>(nParts), D3{-1e300, -1e300, -1e300});
                for (std::size_t t = 0; t < tris.size(); ++t)
                    if (part[t] >= 0)
                        for (int k = 0; k < 3; ++k) {
                            auto& l = pLo[static_cast<std::size_t>(part[t])];
                            auto& h = pHi[static_cast<std::size_t>(part[t])];
                            l[k] = std::min(l[k], tris[t].lo[k]);
                            h[k] = std::max(h[k], tris[t].hi[k]);
                        }
                std::vector<std::vector<int>> boxNear(static_cast<std::size_t>(nParts));
                {
                    std::vector<int> order;
                    for (int q = 0; q < nParts; ++q)
                        if (closed[static_cast<std::size_t>(q)]) order.push_back(q);
                    std::sort(order.begin(), order.end(), [&](int a, int b) {
                        return pLo[static_cast<std::size_t>(a)][0] < pLo[static_cast<std::size_t>(b)][0];
                    });
                    for (int p = 0; p < nParts; ++p) {
                        const auto ip = static_cast<std::size_t>(p);
                        for (int q : order) {
                            const auto iq = static_cast<std::size_t>(q);
                            if (pLo[iq][0] > pHi[ip][0]) break;
                            if (q == p) continue;
                            bool meet = true;
                            for (int k = 0; k < 3; ++k)
                                meet = meet && pLo[iq][k] <= pHi[ip][k] && pHi[iq][k] >= pLo[ip][k];
                            if (meet) boxNear[ip].push_back(q);
                        }
                    }
                }
#pragma omp parallel
                {
                    std::vector<int> hits;
                    std::vector<int> count(static_cast<std::size_t>(nParts), 0);
#pragma omp for schedule(dynamic, 256)
                    for (long long ii = 0; ii < nA; ++ii) {
                        const std::size_t t = triOf[static_cast<std::size_t>(ii)];
                        const D3& a = surfaceArea0[static_cast<std::size_t>(ii)].first;
                        if (part[t] >= 0) {
                            bool inBox = false;
                            for (int q : boxNear[static_cast<std::size_t>(part[t])]) {
                                bool in = true;
                                for (int k = 0; k < 3; ++k)
                                    in = in && a[k] >= pLo[static_cast<std::size_t>(q)][k] &&
                                         a[k] <= pHi[static_cast<std::size_t>(q)][k];
                                if (in) {
                                    inBox = true;
                                    break;
                                }
                            }
                            if (!inBox) continue;
                        }
                        crossings(a, hits, count, part[t]);
                        for (int c : count)
                            if (c % 2) {
                                surfaceArea0Hidden[static_cast<std::size_t>(ii)] = 1;
                                break;
                            }
                    }
                }
                std::size_t nHidden = 0;
                for (char h : surfaceArea0Hidden) nHidden += h != 0;
                if (nHidden)
                    std::cout << "Area check: " << nHidden
                              << " surface triangles inside another closed part left out (wetted by nothing)\n";
            }
        }
        D3 bgLo{1e300, 1e300, 1e300}, bgHi{-1e300, -1e300, -1e300};
        if (background) {
            const PolyMesh bg = io::readPolyMesh((root / "constant" / "polyMesh").string());
            std::array<int, 2> level{0, 0};
            if (domD.found("level")) level = readLevel(domD, "domain");
            for (const Patch& p : bg.patches) {
                if (p.size == 0) continue;
                if (p.type != "patch" && p.type != "wall" && p.type != "symmetryPlane" && p.type != "symmetry")
                    io::refuse(kTool, "domain background with a " + p.type + " patch (" + p.name + ")");
                const int patch = static_cast<int>(patchNames.size());
                patchNames.push_back(p.name);
                patchTypes.push_back(p.type);
                for (label i = 0; i < p.size; ++i) {
                    const label f = p.start + i;
                    const label n = bg.faceSize(f);
                    // Fan triangles from the face centre, normals pointing
                    // out of the domain as the face's.
                    D3 c{0, 0, 0};
                    for (label k = 0; k < n; ++k) {
                        const Vec3& q = bg.points[static_cast<std::size_t>(bg.face(f)[k])];
                        c = add(c, D3{q.x, q.y, q.z});
                    }
                    c = mul(1.0 / static_cast<double>(n), c);
                    for (label k = 0; k < n; ++k) {
                        const Vec3& qa = bg.points[static_cast<std::size_t>(bg.face(f)[k])];
                        const Vec3& qb = bg.points[static_cast<std::size_t>(bg.face(f)[(k + 1) % n])];
                        Triangle t;
                        t.p[0] = {qa.x, qa.y, qa.z};
                        t.p[1] = {qb.x, qb.y, qb.z};
                        t.p[2] = c;
                        for (int q = 0; q < 3; ++q) {
                            t.lo[q] = std::min({t.p[0][q], t.p[1][q], t.p[2][q]});
                            t.hi[q] = std::max({t.p[0][q], t.p[1][q], t.p[2][q]});
                            bgLo[q] = std::min(bgLo[q], t.lo[q]);
                            bgHi[q] = std::max(bgHi[q], t.hi[q]);
                        }
                        const D3 nn = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                        const double mag = std::sqrt(dot(nn, nn));
                        if (mag <= 0) continue;
                        t.normal = mul(1.0 / mag, nn);
                        t.patch = patch;
                        t.minLevel = level[0];
                        t.maxLevel = level[1];
                        tris.push_back(t);
                    }
                }
            }
            std::cout << "Domain: the boundary of constant/polyMesh (" << bg.patches.size() << " patches)\n";
        }
        // Thin sheets: triangles with a coincident reversed duplicate.
        std::vector<char> sheetPatchFlag(patchNames.size(), 0);
        // Patches whose every triangle is double-sided (with surface-grown
        // layers the others keep theirs; only the sheet triangles go bare).
        std::vector<char> allSheetPatch(patchNames.size(), 0);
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
            {
                std::vector<std::size_t> nTri(patchNames.size(), 0), nTwin(patchNames.size(), 0);
                for (const Triangle& tr : tris) {
                    ++nTri[static_cast<std::size_t>(tr.patch)];
                    if (tr.twin >= 0) ++nTwin[static_cast<std::size_t>(tr.patch)];
                }
                for (std::size_t p = 0; p < patchNames.size(); ++p)
                    allSheetPatch[p] = nTri[p] > 0 && nTwin[p] == nTri[p];
            }
            if (nSheet) {
                std::size_t nPatches = 0;
                for (char f : sheetPatchFlag) nPatches += f != 0;
                std::cout << "Thin sheets: " << nSheet << " double-sided triangles on " << nPatches
                          << " patches, meshed with fluid on both sides\n";
            }
        }
        std::vector<RefinementShell> shells;
        if (const io::Dictionary* rb = refinement.findDict("regions"))
            for (const io::Entry* e : rb->entries()) {
                if (!e->isDict()) continue;
                const io::Dictionary& d = e->dict();
                const std::string mode = d.getOrDefault<std::string>("mode", "inside");
                const auto it = boxes.find(e->keyword());
                if (it == boxes.end() || mode != "inside") {
                    // Any other shape, or mode outside / distance.
                    if (mode != "inside" && mode != "outside" && mode != "distance")
                        io::refuse(kTool, "refinement region " + e->keyword() + " mode " + mode +
                                              " (inside, outside and distance only)");
                    if (d.found("gapLevel"))
                        io::refuse(kTool, "refinement region " + e->keyword() +
                                              ": gapLevel on a region other than a box in mode inside");
                    const auto ss = shellSurfaces.find(e->keyword());
                    if (ss == shellSurfaces.end())
                        throw std::runtime_error("refinement region " + e->keyword() + ": no geometry of that name");
                    RefinementShell sh;
                    sh.name = e->keyword();
                    sh.mode = mode == "inside" ? 0 : mode == "outside" ? 1 : 2;
                    sh.levels = shellLevels(d, "refinement region " + e->keyword());
                    sh.lo = {1e300, 1e300, 1e300};
                    sh.hi = {-1e300, -1e300, -1e300};
                    const TriSurfaceData& ts = ss->second;
                    for (const auto& f : ts.faces) {
                        Triangle t;
                        for (int k = 0; k < 3; ++k) {
                            const auto& q = ts.points[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])];
                            t.p[k] = {q[0], q[1], q[2]};
                        }
                        for (int q = 0; q < 3; ++q) {
                            t.lo[q] = std::min({t.p[0][q], t.p[1][q], t.p[2][q]});
                            t.hi[q] = std::max({t.p[0][q], t.p[1][q], t.p[2][q]});
                            sh.lo[q] = std::min(sh.lo[q], t.lo[q]);
                            sh.hi[q] = std::max(sh.hi[q], t.hi[q]);
                        }
                        t.patch = -1;
                        t.minLevel = t.maxLevel = 0;
                        sh.tris.push_back(t);
                    }
                    if (sh.tris.empty())
                        throw std::runtime_error("refinement region " + e->keyword() +
                                                 ": its surface has no triangles");
                    std::cout << "Refinement region " << sh.name << ": " << mode << ", level " << sh.maxLevel() << " ("
                              << sh.tris.size() << " triangles)\n";
                    shells.push_back(std::move(sh));
                    continue;
                }
                it->second.level = regionSpec[e->keyword()].second;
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
        // limits { <box> { mode inside; level <n>; } } (snappyHexMesh's
        // limitRegions): surface triangles whose centre is inside (or
        // outside) the box refine their cubes no deeper than the level.
        if (const io::Dictionary* lim = refinement.findDict("limits"))
            for (const io::Entry* e : lim->entries()) {
                if (!e->isDict()) continue;
                const io::Dictionary& d = e->dict();
                const auto b = boxes.find(e->keyword());
                if (b == boxes.end())
                    io::refuse(kTool, "refinement limit " + e->keyword() + " (only boxes limit refinement)");
                const std::string mode = d.getOrDefault<std::string>("mode", "inside");
                if (mode != "inside" && mode != "outside")
                    io::refuse(kTool, "refinement limit " + e->keyword() + " mode " + mode + " (inside or outside)");
                const int cap = static_cast<int>(d.get<double>("level"));
                std::size_t n = 0;
                for (Triangle& t : tris) {
                    if (t.patch < 6) continue;
                    bool in = true;
                    for (int k = 0; k < 3; ++k) {
                        const double c = (t.p[0][k] + t.p[1][k] + t.p[2][k]) / 3.0;
                        in = in && c >= b->second.lo[k] && c <= b->second.hi[k];
                    }
                    if (in != (mode == "inside")) continue;
                    if (t.minLevel > cap || t.maxLevel > cap) ++n;
                    t.minLevel = std::min(t.minLevel, cap);
                    t.maxLevel = std::min(t.maxLevel, cap);
                }
                std::cout << "Refinement limit " << e->keyword() << ": " << n << " surface triangles held to level "
                          << cap << "\n";
            }
        const int nBetween = static_cast<int>(refinement.getOrDefault<double>("nCellsBetweenLevels", 1.0));
        // Which cubes a surface refines: those it crosses (crossed), or also,
        // as snappyHexMesh does, both cubes of every face whose
        // centre-to-centre line it crosses (centreLines: the three lines
        // through a cube's centre reaching its neighbours' centres).
        const std::string surfaceMarking = refinement.getOrDefault<std::string>("surfaceMarking", "crossed");
        if (surfaceMarking != "crossed" && surfaceMarking != "centreLines")
            throw std::runtime_error("surfaceMarking: crossed or centreLines");
        const bool centreLines = surfaceMarking == "centreLines";
        // snappyHexMesh's second curvature test: face-neighbour cubes whose
        // surface normals differ by more than resolveFeatureAngle are both
        // refined to the surfaces' finest level (a smooth surface curving
        // over a few cubes, which no single cube sees).
        const bool curvatureNeighbours = refinement.getOrDefault<bool>("curvatureNeighbours", false);
        // Thin parts and other places the cut loses: where the surface next
        // to the fluid has no wall within half a cube after the cut (a
        // plate thinner than the cubes, a narrow slot), those cubes are
        // refined and the cut is redone, up to thinRefinement levels times
        // (on with `thinRefinement { levels 2; }`; off, a patch that lost
        // more than minLostFraction of its area this way is warned about).
        int thinLevels = 0;
        double thinFraction = 0.1;
        if (const io::Dictionary* th = refinement.findDict("thinRefinement")) {
            thinLevels = static_cast<int>(th->getOrDefault<double>("levels", 2.0));
            thinFraction = th->getOrDefault<double>("minLostFraction", 0.1);
            if (thinLevels < 0 || thinFraction < 0)
                throw std::runtime_error("thinRefinement: levels >= 0, minLostFraction >= 0");
        }
        // Sharp edges the cut could not keep (two edges in one cube, such
        // as a ledge narrower than the cube): a wall face turned by more
        // than edgeRefinement's angle from the surface under it marks its
        // cube, which is refined once and the cut redone, up to `levels` times.
        // Cells left with a skewed face (checkMesh's measure above 4, such
        // as parts smaller than the cubes) mark their cubes, which are
        // refined once and the cut redone, up to `levels` times. Off by
        // default: on the tutorials it cleared most skewed faces (LES
        // motorBike 23 to 0) but meshed up to 4x slower, and simpleFoam's
        // motorBike went from 2 to 3 (docs/meshing.md).
        int skewLevels = 0;
        if (const io::Dictionary* sr = refinement.findDict("skewRefinement")) {
            skewLevels = static_cast<int>(sr->getOrDefault<double>("levels", 4.0));
            if (skewLevels < 0) throw std::runtime_error("skewRefinement: levels >= 0");
        }
        int edgeLevels = 0;
        double edgeCos = std::cos(30.0 * M_PI / 180.0);
        if (const io::Dictionary* er = refinement.findDict("edgeRefinement")) {
            edgeLevels = static_cast<int>(er->getOrDefault<double>("levels", 1.0));
            const double angle = er->getOrDefault<double>("angle", 30.0);
            if (edgeLevels < 0 || angle <= 0 || angle >= 90)
                throw std::runtime_error("edgeRefinement: levels >= 0, 0 < angle < 90");
            edgeCos = std::cos(angle * M_PI / 180.0);
        }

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
                // snappyHexMesh skips a layers entry naming no patch; so
                // does a translated snappyHexMeshDict (layerControls
                // unmatchedLayers ignore). Written by hand, it is a typo.
                if (!matched && !e->isPattern()) {
                    if (controls && controls->getOrDefault<std::string>("unmatchedLayers", "error") == "ignore") {
                        io::notices().ignored("system/snappyHexMeshDict", "addLayersControls/layers/" + e->keyword(),
                                              "no surface or patch of that name");
                        continue;
                    }
                    throw std::runtime_error("layers: no surface or patch " + e->keyword());
                }
                if (n > 0 && nLayers > 0 && n != nLayers)
                    io::refuse(kTool, "different nSurfaceLayers per surface (" + std::to_string(nLayers) + " and " +
                                          std::to_string(n) + ")");
                if (n > 0) nLayers = n;
            }
            ls.nLayers = std::max(nLayers, 1);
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
                os.convexFeatureAngle = controls->getOrDefault<double>("convexFeatureAngle", os.convexFeatureAngle);
                os.maxGapFraction = controls->getOrDefault<double>("maxGapFraction", os.maxGapFraction);
                os.nSmoothNormals =
                    static_cast<int>(controls->getOrDefault<double>("nSmoothNormals", os.nSmoothNormals));
                os.maxSlope = controls->getOrDefault<double>("maxSlope", os.maxSlope);
                os.mitre = controls->getOrDefault<bool>("mitreEdges", os.mitre);
                ls.mitreEdges = os.mitre;
                os.mitreAngle = controls->getOrDefault<double>("mitreAngle", os.mitreAngle);
                os.mitreFlatSpan = controls->getOrDefault<double>("mitreFlatSpan", os.mitreFlatSpan);
                os.mitreFlatAngle = controls->getOrDefault<double>("mitreFlatAngle", os.mitreFlatAngle);
            }
            // Unless set, the volume-ratio limit allows what the layers
            // themselves ask for: ten times a cube over the first layer
            // (20 layers expanding 1.5 make a first layer 1/7400 of the
            // cube; the limit of 1000 refused every column).
            // The offset surface smooths its thickness as the layers do
            // (also without layerControls).
            os.nSmoothThickness = ls.nSmoothThickness;
            // Mitred corners (layerControls mitreEdges, off by default: on
            // the motorBike starter dictionary they raised Cd from 0.4165
            // to 0.4254, though they fix boxes and buildings) bend the
            // columns at convex edges round 120 degrees unless set.
            if (os.mitre && !(controls && controls->found("convexFeatureAngle"))) os.convexFeatureAngle = 120;
            if (!(controls && controls->found("maxVolumeRatio"))) {
                const double first = ls.finalLayerThickness / std::pow(ls.expansionRatio, std::max(ls.nLayers - 1, 0));
                if (first > 0) ls.maxVolumeRatio = std::max(ls.maxVolumeRatio, 10.0 / first);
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
            // (Layers that match no patch, as a tutorial's "blade." on a
            // pipe, grow nothing: the mesh is cut as without layers.)
            // Sheet walls get no layers (both sides would need them). Grown
            // from the surface, that is decided per triangle, so a patch
            // with a few double-sided triangles keeps layers on the rest.
            const bool perTriangle = nLayers > 0 && method == "surface";
            std::size_t nSheetPatches = 0, nPartSheet = 0;
            for (std::size_t p = 0; p < layered.size(); ++p)
                if (layered[p] && sheetPatchFlag[p]) {
                    if (perTriangle && !allSheetPatch[p]) {
                        ++nPartSheet;
                        continue;
                    }
                    layered[p] = 0;
                    ++nSheetPatches;
                }
            if (nSheetPatches) std::cout << "Layers: none on " << nSheetPatches << " patches with thin sheets\n";
            if (nPartSheet)
                std::cout << "Layers: none on the double-sided triangles of " << nPartSheet << " more patches\n";
            fromSurface = nLayers > 0 && method == "surface" &&
                          std::find(layered.begin(), layered.end(), char(1)) != layered.end();
        }

        // The octree.
        const io::Dictionary& dom = dict.subDict("domain");
        // With a background mesh: its bounding box, grown by 0.6 of a cell
        // (box points beyond the reach of snapping, so no cube face of the
        // box ends up on the mesh's boundary).
        D3 dlo, dhi;
        if (background) {
            double hMin = 0;
            try {
                hMin = dom.get<double>("cellSize");
            } catch (const std::exception&) {
                const std::vector<double> v = dom.get<std::vector<double>>("cellSize");
                hMin = *std::min_element(v.begin(), v.end());
            }
            for (int k = 0; k < 3; ++k) {
                dlo[k] = bgLo[k] - 0.6 * hMin;
                dhi[k] = bgHi[k] + 0.6 * hMin;
            }
        } else if (dom.found("min") && dom.found("max")) {
            dlo = getPoint(dom, "min");
            dhi = getPoint(dom, "max");
        } else {
            // No box given: the surfaces' bounding box grown by a cell and a
            // half (for a mesh inside the surfaces, as foamyHexMesh makes).
            if (tris.empty())
                throw std::runtime_error("polyHexcoreMesh: domain has no min/max and there are no surfaces");
            double hMax = 0;
            try {
                hMax = dom.get<double>("cellSize");
            } catch (const std::exception&) {
                const std::vector<double> v = dom.get<std::vector<double>>("cellSize");
                hMax = *std::max_element(v.begin(), v.end());
            }
            dlo = {1e300, 1e300, 1e300};
            dhi = {-1e300, -1e300, -1e300};
            for (const Triangle& t : tris)
                for (int k = 0; k < 3; ++k) {
                    dlo[k] = std::min(dlo[k], t.lo[k]);
                    dhi[k] = std::max(dhi[k], t.hi[k]);
                }
            for (int k = 0; k < 3; ++k) {
                dlo[k] -= 1.5 * hMax;
                dhi[k] += 1.5 * hMax;
            }
            std::cout << "Domain: the surfaces' bounding box grown by 1.5 cells, (" << dlo[0] << " " << dlo[1] << " "
                      << dlo[2] << ") (" << dhi[0] << " " << dhi[1] << " " << dhi[2] << ")\n";
        }
        // An open surface (not a zone, not already a sheet) whose free edges
        // reach into the domain cannot divide it: fluid lies on both of its
        // sides around its edges. It is meshed as a sheet (a baffle, as in
        // snappyHexMesh), its reversed copy keeping its patch. An open
        // surface whose free edges all lie on or beyond the domain's sides
        // (terrain, a ground plane) still bounds the fluid.
        {
            std::map<int, std::vector<std::size_t>> bySurface;
            for (std::size_t t = 0; t < tris.size(); ++t)
                if (tris[t].surface >= 0 && !tris[t].zone && tris[t].twin < 0) bySurface[tris[t].surface].push_back(t);
            double ext = 0;
            for (int k = 0; k < 3; ++k) ext = std::max(ext, dhi[k] - dlo[k]);
            const double tol = 1e-6 * ext;
            auto inside = [&](const D3& x) {
                for (int k = 0; k < 3; ++k)
                    if (x[k] <= dlo[k] + tol || x[k] >= dhi[k] - tol) return false;
                return true;
            };
            std::size_t nBaffle = 0;
            const double touch = 1e-4 * ext;
            D3 glo = dlo, ghi = dhi;
            for (const Triangle& t : tris)
                for (int k = 0; k < 3; ++k) {
                    glo[k] = std::min(glo[k], t.lo[k]);
                    ghi[k] = std::max(ghi[k], t.hi[k]);
                }
            std::unique_ptr<TriangleGrid> allGrid;  // built when a free edge needs it
            for (const auto& [sid, ts] : bySurface) {
                (void)sid;
                // Per connected part (triangles sharing edges).
                std::map<std::pair<D3, D3>, std::vector<std::size_t>> edges;
                for (std::size_t i = 0; i < ts.size(); ++i)
                    for (int k = 0; k < 3; ++k)
                        edges[std::minmax(tris[ts[i]].p[k], tris[ts[i]].p[(k + 1) % 3])].push_back(i);
                std::unordered_map<std::size_t, std::size_t> partIdx;
                for (std::size_t i = 0; i < ts.size(); ++i) partIdx[ts[i]] = i;
                auto partOfFn = [&](std::size_t t) { return partIdx.at(t); };
                std::vector<std::size_t> parent(ts.size());
                for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = i;
                auto root = [&](std::size_t i) {
                    while (parent[i] != i) i = parent[i] = parent[parent[i]];
                    return i;
                };
                // Joined across edges of two triangles only: a sheet joined
                // to a body along an edge of three (a fan shroud on a
                // cabinet wall) is a part of its own.
                for (const auto& [e, us] : edges)
                    if (us.size() == 2) parent[root(us[1])] = root(us[0]);
                // A free edge counts where it lies inside the domain and on no
                // other surface (an inlet disc whose rim meets the pipe wall
                // closes the fluid with it).
                std::set<std::size_t> open;
                std::vector<int> near;
                for (const auto& [e, us] : edges) {
                    if (us.size() != 1 || !(inside(e.first) || inside(e.second))) continue;
                    if (open.count(root(us[0]))) continue;
                    const D3 m = mul(0.5, add(e.first, e.second));
                    if (!allGrid) allGrid = std::make_unique<TriangleGrid>(tris, glo, ghi, ext / 64);
                    allGrid->query(sub(m, D3{touch, touch, touch}), add(m, D3{touch, touch, touch}), near);
                    bool onOther = false;
                    for (int t : near) {
                        const Triangle& tr = tris[static_cast<std::size_t>(t)];
                        if (tr.surface == sid && partIdx.count(static_cast<std::size_t>(t)) &&
                            root(partOfFn(static_cast<std::size_t>(t))) == root(us[0]))
                            continue;
                        const D3 d = sub(m, closestOnTriangle(m, tr.p[0], tr.p[1], tr.p[2]));
                        if (dot(d, d) <= touch * touch) {
                            onOther = true;
                            break;
                        }
                    }
                    if (!onOther) open.insert(root(us[0]));
                }
                // A part whose free edges are short against its size is a
                // closed body with a gap in its triangulation: kept closed.
                {
                    std::map<std::size_t, double> freeLen, area;
                    for (const auto& [e, us] : edges)
                        if (us.size() == 1) {
                            const D3 d = sub(e.second, e.first);
                            freeLen[root(us[0])] += std::sqrt(dot(d, d));
                        }
                    for (std::size_t i = 0; i < ts.size(); ++i) {
                        const Triangle& t = tris[ts[i]];
                        const D3 n = cross(sub(t.p[1], t.p[0]), sub(t.p[2], t.p[0]));
                        area[root(i)] += 0.5 * std::sqrt(dot(n, n));
                    }
                    for (auto it = open.begin(); it != open.end();) {
                        if (freeLen[*it] < std::sqrt(area[*it]))
                            it = open.erase(it);
                        else
                            ++it;
                    }
                }
                if (open.empty()) continue;
                for (std::size_t i = 0; i < ts.size(); ++i) {
                    if (!open.count(root(i))) continue;
                    const std::size_t t = ts[i];
                    Triangle r = tris[t];
                    std::swap(r.p[1], r.p[2]);
                    r.normal = mul(-1.0, r.normal);
                    r.twin = static_cast<int>(t);
                    tris[t].twin = static_cast<int>(tris.size());
                    // Its area is not added to the patch's in the area check:
                    // a baffle can be wetted on one side only (a pipe end).
                    tris.push_back(r);
                }
                nBaffle += open.size();
            }
            if (nBaffle)
                std::cout << "Open surfaces: " << nBaffle
                          << " parts with free edges inside the domain meshed as baffles (fluid on both sides)\n";
        }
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
            // Shells too (distance bands stay in metres: approximate on
            // stretched cells).
            for (RefinementShell& sh : shells) {
                for (Triangle& t : sh.tris)
                    for (D3& q : t.p) q = toCube(q);
                sh.lo = toCube(sh.lo);
                sh.hi = toCube(sh.hi);
                for (Triangle& t : sh.tris)
                    for (int d = 0; d < 3; ++d) {
                        t.lo[d] = std::min({t.p[0][d], t.p[1][d], t.p[2][d]});
                        t.hi[d] = std::max({t.p[0][d], t.p[1][d], t.p[2][d]});
                    }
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
        // Surface points on a side of the domain box (an inlet given on the
        // block's side) first move just outside it, so that the shift does
        // not take them inside on the low sides: walls that end there would
        // stop short of the side and the cubes along it lose their corner.
        {
            const double tol = 1e-7 * h0, out = 3e-9 * h0;
            for (Triangle& t : tris) {
                bool moved = false;
                for (D3& q : t.p)
                    for (int k = 0; k < 3; ++k) {
                        if (std::abs(q[k] - dlo[k]) <= tol && q[k] != dlo[k] - out) {
                            q[k] = dlo[k] - out;
                            moved = true;
                        } else if (std::abs(q[k] - dhi[k]) <= tol && q[k] != dhi[k] + out) {
                            q[k] = dhi[k] + out;
                            moved = true;
                        }
                    }
                if (!moved) continue;
                for (int d = 0; d < 3; ++d) {
                    t.lo[d] = std::min({t.p[0][d], t.p[1][d], t.p[2][d]});
                    t.hi[d] = std::max({t.p[0][d], t.p[1][d], t.p[2][d]});
                }
            }
        }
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
        for (const RefinementShell& sh : shells) maxWanted = std::max(maxWanted, sh.maxLevel());
        if (maxWanted > mesher::Octree::kMaxLevel) throw std::runtime_error("refinement level above 12");
        D3 tlo = dlo, thi = dhi;
        const double binSize = h0 / static_cast<double>(1 << std::min(maxWanted, 4));
        auto gridPtr = std::make_unique<TriangleGrid>(tris, tlo, thi, binSize);
        for (RefinementShell& sh : shells) {
            double ext = 0;
            for (int k = 0; k < 3; ++k) ext = std::max(ext, sh.hi[k] - sh.lo[k]);
            const double cell = std::max(h0 / static_cast<double>(1 << std::min(sh.maxLevel(), 6)), ext / 256);
            sh.grid = std::make_unique<TriangleGrid>(sh.tris, sh.lo, sh.hi, cell);
        }
        std::cout << "Domain " << n0[0] << " x " << n0[1] << " x " << n0[2] << " cubes of " << h0 << "\n";

        std::vector<int> hits;
        const double cosFeature = std::cos(featureAngle * M_PI / 180.0);
        std::size_t nCurvNeighbour = 0;
        // Per cube: the level it had when last tested (-1: not yet; a split
        // cube's first child keeps its index at a finer level), its wanted
        // level and its curvature data.
        std::vector<int> cacheLevel, cacheWant, cacheMax;
        std::vector<D3> cacheNormal;
        for (int iter = 0; iter < 2 * mesher::Octree::kMaxLevel + 4; ++iter) {
            std::vector<char> flags(tree.size(), 0);
            std::size_t nFlag = 0;
            const auto nLeavesNow = static_cast<long long>(tree.size());
            cacheLevel.resize(tree.size(), -1);
            cacheWant.resize(tree.size(), 0);
            if (curvatureNeighbours) {
                cacheMax.resize(tree.size(), -1);
                cacheNormal.resize(tree.size());
            }
            // Per cube for the neighbour curvature test: the normal of its
            // first surface hit and the finest level its hits ask for (-1:
            // none, or already marked by the within-cube test).
            std::vector<D3> cubeNormal(curvatureNeighbours ? tree.size() : 0);
            std::vector<int> cubeMax(curvatureNeighbours ? tree.size() : 0, -1);
#pragma omp parallel for schedule(dynamic, 256) reduction(+ : nFlag)
            for (long long li = 0; li < nLeavesNow; ++li) {
                const auto l = static_cast<std::size_t>(li);
                std::vector<int> hits;
                const int level = tree.leaves()[l].level;
                int want = 0;
                // What a cube asks for depends on it alone (its surfaces, boxes,
                // regions and gaps), so a cube left whole keeps last pass's answer.
                if (cacheLevel[l] == level) {
                    want = cacheWant[l];
                    if (curvatureNeighbours) {
                        cubeNormal[l] = cacheNormal[l];
                        cubeMax[l] = cacheMax[l];
                    }
                } else {
                    if (centreLines) {
                        const D3 cc = tree.centre(l);
                        const double h = tree.cellSize(level);
                        D3 qlo = cc, qhi = cc;
                        for (int k = 0; k < 3; ++k) {
                            qlo[k] -= h;
                            qhi[k] += h;
                        }
                        gridPtr->query(qlo, qhi, hits);
                        std::size_t nk = 0;
                        const D3 blo = tree.lower(l), bhi = tree.upper(l);
                        for (int t : hits) {
                            const Triangle& tr = tris[static_cast<std::size_t>(t)];
                            // The cubes it crosses too: their wall faces need the level.
                            bool on = triBoxOverlap(blo, bhi, tr.p[0], tr.p[1], tr.p[2]);
                            for (int axis = 0; axis < 3 && !on; ++axis) {
                                // Segment cc - h e_axis .. cc + h e_axis.
                                D3 a = cc, dv{0, 0, 0};
                                a[axis] -= h;
                                dv[axis] = 2 * h;
                                const D3 e1 = sub(tr.p[1], tr.p[0]), e2 = sub(tr.p[2], tr.p[0]);
                                const D3 pv = cross(dv, e2);
                                const double det = dot(e1, pv);
                                if (std::abs(det) < 1e-300) continue;
                                const double inv = 1.0 / det;
                                const D3 tv = sub(a, tr.p[0]);
                                const double u = dot(tv, pv) * inv;
                                if (u < 0 || u > 1) continue;
                                const D3 qv = cross(tv, e1);
                                const double v = dot(dv, qv) * inv;
                                if (v < 0 || u + v > 1) continue;
                                const double sp = dot(e2, qv) * inv;
                                on = sp >= 0 && sp <= 1;
                            }
                            if (on) hits[nk++] = t;
                        }
                        hits.resize(nk);
                    } else {
                        gridPtr->query(tree.lower(l), tree.upper(l), hits);
                    }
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
                        if (curvatureNeighbours && !curved) {
                            int mx = -1;
                            for (int t : hits) mx = std::max(mx, tris[static_cast<std::size_t>(t)].maxLevel);
                            if (mx > level) {
                                // A sheet and its shadow are one surface: one normal for both.
                                const auto t0 = static_cast<std::size_t>(hits[0]);
                                const int tw = tris[t0].twin;
                                const D3 n0 = t0 < realNormal.size() ? realNormal[t0] : tris[t0].normal;
                                cubeNormal[l] = tw >= 0 && static_cast<std::size_t>(tw) < t0 ? mul(-1.0, n0) : n0;
                                cubeMax[l] = mx;
                            }
                        }
                    }
                    const D3 c = tree.centre(l);
                    for (const auto& nameAndBox : boxes) {
                        const auto& b = nameAndBox.second;
                        if (b.level > want && c[0] >= b.lo[0] && c[0] <= b.hi[0] && c[1] >= b.lo[1] &&
                            c[1] <= b.hi[1] && c[2] >= b.lo[2] && c[2] <= b.hi[2])
                            want = b.level;
                    }
                    for (const RefinementShell& sh : shells) {
                        const int floor = std::max(want, level);
                        if (sh.maxLevel() <= floor) continue;
                        if (sh.mode == 2) {
                            double reach = 0;
                            for (const auto& dl : sh.levels)
                                if (dl.second > floor) reach = std::max(reach, dl.first);
                            const double dist = sh.distance(c, reach, hits);
                            for (const auto& dl : sh.levels)
                                if (dist < dl.first) want = std::max(want, dl.second);
                        } else if (sh.inside(c, hits) == (sh.mode == 0)) {
                            want = std::max(want, sh.maxLevel());
                        }
                    }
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
                            const std::vector<int> own(hits.begin(),
                                                       hits.begin() + std::min<std::size_t>(hits.size(), 64));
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
                                        gap = b.gapMode == 2   ? dot(n2, dir) < 0
                                              : b.gapMode == 1 ? dot(n2, dir) > 0
                                                               : true;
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
                    cacheWant[l] = want;
                    cacheLevel[l] = level;
                    if (curvatureNeighbours) {
                        cacheNormal[l] = cubeNormal[l];
                        cacheMax[l] = cubeMax[l];
                    }
                }
                if (level < want) {
                    flags[l] = 1;
                    ++nFlag;
                }
            }
            if (curvatureNeighbours) {
                std::vector<std::size_t> nb;
                for (std::size_t l = 0; l < static_cast<std::size_t>(nLeavesNow); ++l) {
                    if (cubeMax[l] < 0) continue;
                    for (int dir = 1; dir < 6; dir += 2) {  // +x +y +z: each pair once
                        tree.neighbours(l, dir, nb);
                        for (std::size_t q : nb) {
                            if (cubeMax[q] < 0 || dot(cubeNormal[l], cubeNormal[q]) >= cosFeature) continue;
                            for (std::size_t a : {l, q})
                                if (!flags[a]) {
                                    flags[a] = 1;
                                    ++nFlag;
                                    ++nCurvNeighbour;
                                }
                        }
                    }
                }
            }
            if (nFlag == 0) break;
            const std::size_t nSplit = tree.refine(flags, std::max(0, nBetween - 1));
            std::cout << "Refinement iteration " << iter << ": " << nFlag << " cubes marked, " << nSplit << " split, "
                      << tree.size() << " cubes\n";
        }
        std::vector<int>().swap(cacheLevel);
        std::vector<int>().swap(cacheWant);
        std::vector<int>().swap(cacheMax);
        std::vector<D3>().swap(cacheNormal);
        if (curvatureNeighbours)
            std::cout << "Curvature between neighbouring cubes: " << nCurvNeighbour
                      << " cubes marked (resolveFeatureAngle " << featureAngle << ")\n";

        const D3 loc = toCube(getPoint(dict, "locationInMesh"));
        std::size_t nLeaves = 0;
        std::vector<char> cut, keep;
        long seed = -1;
        std::vector<Triangle> tris0;
        std::unique_ptr<TriangleGrid> grid0;
        PolyMesh mesh;
        std::vector<double> cellSize;  // cube edge of each cell
        for (int thinPass = 0;; ++thinPass) {
            // Cubes the surfaces cross are removed; the rest is kept if it is
            // connected to locationInMesh.
            nLeaves = tree.size();
            cut.assign(nLeaves, 0);
            keep.assign(nLeaves, 0);
            seed = tree.findLeaf(loc);
            if (seed < 0) throw std::runtime_error("locationInMesh is outside the domain");
            const long seedLeaf = seed;
            auto cutAndKeep = [&]() {
#pragma omp parallel
                {
                    std::vector<int> hitsHere;
#pragma omp for schedule(dynamic, 1024)
                    for (long long li = 0; li < static_cast<long long>(nLeaves); ++li) {
                        const auto l = static_cast<std::size_t>(li);
                        gridPtr->query(tree.lower(l), tree.upper(l), hitsHere);
                        cut[l] = !hitsHere.empty();
                    }
                }
                // locationInMesh in a cube a surface crosses: the seed is the
                // nearest uncut cube (by centre) within 8 cube steps that a
                // straight segment from locationInMesh reaches without crossing
                // any surface, so it is on locationInMesh's side.
                seed = seedLeaf;
                if (cut[static_cast<std::size_t>(seed)]) {
                    std::map<std::size_t, int> depth{{static_cast<std::size_t>(seed), 0}};
                    std::vector<std::size_t> front{static_cast<std::size_t>(seed)}, nb2;
                    // 8 steps: inside a sharp corner the nearest whole cube can
                    // be several cubes away along the diagonal.
                    for (int d = 1; d <= 8; ++d) {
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
                    // All three clear first. A locationInMesh exactly on a
                    // surface (rotated_block's lies on an edge of its block)
                    // has no such cube: then two, then one of the three.
                    for (int need = 3; need >= 1 && found < 0; --need) {
                        for (const auto& [d2, l] : cand) {
                            (void)d2;
                            int nClear = 0;
                            for (const D3& a : from) {
                                segmentCrossings(*gridPtr, tris, a, tree.centre(l), ts, hits2, sh);
                                // Zone surfaces have the same region on both
                                // sides (rotorDisk's point is inside a disc
                                // thinner than a cube): crossing them is fine.
                                bool wallSheet = false;
                                for (const auto& [st, ti] : sh)
                                    wallSheet = wallSheet || !tris[static_cast<std::size_t>(ti)].zone;
                                nClear += ts.empty() && !wallSheet;
                            }
                            if (nClear >= need) {
                                found = static_cast<long>(l);
                                break;
                            }
                        }
                        if (found >= 0 && need < 3)
                            std::cout << "Warning: locationInMesh lies on or within 1e-3 cubes of a surface; the "
                                         "region on one side of it is kept\n";
                    }
                    if (found < 0)
                        throw std::runtime_error(
                            "locationInMesh is in a cube that a surface crosses, with no uncut cube in reach: move it "
                            "away from the surfaces");
                    seed = found;
                }
                std::fill(keep.begin(), keep.end(), 0);
                std::vector<std::uint32_t> nbBegin, nbList;
                uncutNeighbours(tree, cut, nbBegin, nbList);
                std::vector<std::size_t> stack{static_cast<std::size_t>(seed)};
                keep[static_cast<std::size_t>(seed)] = 1;
                while (!stack.empty()) {
                    const std::size_t l = stack.back();
                    stack.pop_back();
                    for (std::uint32_t i = nbBegin[l]; i < nbBegin[l + 1]; ++i) {
                        const std::size_t n = nbList[i];
                        if (!keep[n]) {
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
            if (fromSurface) {
                if (const std::size_t nSplit = splitForLayers(tree, layered, tris)) {
                    std::cout << "Layers: " << nSplit << " triangles added splitting those larger than their cubes\n";
                    gridPtr = std::make_unique<TriangleGrid>(tris, tlo, thi, binSize);
                }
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
                gridPtr->query(tree.lower(static_cast<std::size_t>(nbr)), tree.upper(static_cast<std::size_t>(nbr)),
                               hits);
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
            if (cutCellsOn) {
                CutStats st;
                std::set<mesher::Lattice> noSnap;
                std::set<long> noCornerSplit;
                const int wallFan = static_cast<int>(dict.getOrDefault<double>("wallFanPoints", 1000));
                const double clamp = dict.getOrDefault<double>("crossingClamp", 0.02);
                const double minVolumeFraction = dict.getOrDefault<double>("minVolumeFraction", 0.2);
                const double snap = dict.getOrDefault<double>("snapFraction", 0.3);
                // Sharp edges kept in the cut (0: off). Off by default with
                // layers grown from the surface without mitred corners: on
                // motorBike it raised the drag from 0.425 to 0.444 (snappy:
                // 0.414) and the skewed faces from 2 to 6 (docs/meshing.md).
                // With mitred corners (the default) the offset surface keeps
                // the edges, and the cut keeps them too.
                const double sharpAngle =
                    dict.getOrDefault<double>("sharpEdgeAngle", fromSurface && !os.mitre ? 0.0 : 45.0);
                for (int attempt = 0;; ++attempt) {
                    st = CutStats{};
                    mesh = cutCellMesh(tree, cut, seed, *gridPtr, tris, patchNames, patchTypes, clamp, snap,
                                       minVolumeFraction, wallFan, noSnap, st, cellSize, sharpAngle, noCornerSplit);
#if defined(__GLIBC__)
                    // The cut frees tens of millions of small blocks; handed
                    // back here, they do not add to the stages below.
                    malloc_trim(0);
#endif
                    std::size_t added = 0, addedC = 0;
                    for (const auto& q : st.unsnap) added += noSnap.insert(q).second;
                    // Corner cubes split in two next to a cell with a
                    // skewed face (a thin half merged into a long cell)
                    // are left whole in the next attempt.
                    if (!st.splitLeaves.empty())
                        for (const D3& x : skewedCellCentres(mesh, 4.0))
                            for (const long r : st.splitLeaves) {
                                const D3 lo = tree.lower(static_cast<std::size_t>(r));
                                const D3 hi = tree.upper(static_cast<std::size_t>(r));
                                bool in = true;
                                for (int d = 0; d < 3 && in; ++d) {
                                    const double g = 1.5 * (hi[d] - lo[d]);
                                    in = x[d] >= lo[d] - g && x[d] <= hi[d] + g;
                                }
                                if (in) addedC += noCornerSplit.insert(r).second;
                            }
                    if ((added == 0 && addedC == 0) || attempt == 4) break;
                    if (added) std::cout << "Retrying without snapping " << added << " points\n";
                    if (addedC) std::cout << "Retrying with " << addedC << " corner cubes left whole\n";
                }
                std::cout << "Cut cells: " << st.cutCubes << " cut cubes -> " << st.cutCells << " cells, "
                          << st.wallFaces << " wall faces, " << st.dropped << " cells not connected dropped";
                if (st.broken) std::cout << ", " << st.broken << " cubes with inconsistent cuts dropped";
                if (st.agglomerated) std::cout << ", " << st.agglomerated << " small or inverted pieces merged";
                if (st.zoneMerged)
                    std::cout << ", " << st.zoneMerged
                              << " cells with an inverted zone-surface face merged across the surface";
                if (st.tangentSides)
                    std::cout << ", " << st.tangentSides << " slivers of box side on a tangent surface given its patch";
                if (st.joined) std::cout << ", " << st.joined << " face pairs joined";
                if (st.merged) std::cout << ", " << st.merged << " merges of cells sharing two faces";
                if (st.pockets) std::cout << ", " << st.pockets << " uncut cubes kept behind the surfaces";
                if (st.splitWalls) std::cout << ", " << st.splitWalls << " folded wall faces split";
                if (st.sheetFallback)
                    std::cout << ", " << st.sheetFallback
                              << " cut cubes a sheet crosses left whole (its walls did not close)";
                if (st.sheetWallSplits)
                    std::cout << ", " << st.sheetWallSplits << " wall faces split where a sheet crosses them";
                if (st.skewJoined) std::cout << ", " << st.skewJoined << " skewed wall faces joined to a neighbour";
                if (st.cornerCells) std::cout << ", " << st.cornerCells << " cubes split in two along a corner";
                if (st.featurePoints)
                    std::cout << ", " << st.featurePoints << " sharp-edge points (" << st.featureSplits
                              << " walls split along an edge)";
                if (st.cornerSnapped) std::cout << ", " << st.cornerSnapped << " points snapped onto a sharp corner";
                if (st.skewMerged)
                    std::cout << ", " << st.skewMerged << " cells with a skewed wall face merged with a neighbour";
                if (st.unmatched) std::cout << ", " << st.unmatched << " unmatched faces made walls";
                if (st.invertedWalls)
                    std::cout << ", " << st.invertedWalls
                              << " cells with an inverted face pyramid or not closed dropped";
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
            // One redo for thin parts; one per edgeRefinement level for
            // sharp edges (each finds the faces still cut across an edge).
            if (!cutCellsOn || thinPass >= std::max({1, edgeLevels, skewLevels})) break;
            // Surface points next to the fluid with no wall within half a
            // cube: the cubes they are in are refined thinLevels times over,
            // and the cut redone once.
            std::vector<Triangle> walls;
            const auto nSurfacePatchesNow = static_cast<label>(nSurfacePatches);
            for (const Patch& pp : mesh.patches) {
                const auto pi = static_cast<label>(&pp - mesh.patches.data());
                if (pi < 6 || pi >= nSurfacePatchesNow) continue;
                for (label f = pp.start; f < pp.start + pp.size; ++f) {
                    const label* fv = mesh.face(f);
                    const auto nv = static_cast<std::size_t>(mesh.faceSize(f));
                    D3 fc{0, 0, 0};
                    for (std::size_t k = 0; k < nv; ++k) {
                        const label v = fv[k];
                        const Vec3& q = mesh.points[static_cast<std::size_t>(v)];
                        fc = add(fc, D3{q.x, q.y, q.z});
                    }
                    fc = mul(1.0 / static_cast<double>(nv), fc);
                    for (std::size_t k = 0; k < nv; ++k) {
                        const Vec3& q0 = mesh.points[static_cast<std::size_t>(fv[k])];
                        const Vec3& q1 = mesh.points[static_cast<std::size_t>(fv[(k + 1) % nv])];
                        Triangle w;
                        w.p[0] = fc;
                        w.p[1] = D3{q0.x, q0.y, q0.z};
                        w.p[2] = D3{q1.x, q1.y, q1.z};
                        for (int c = 0; c < 3; ++c) {
                            w.lo[c] = std::min({w.p[0][c], w.p[1][c], w.p[2][c]});
                            w.hi[c] = std::max({w.p[0][c], w.p[1][c], w.p[2][c]});
                        }
                        walls.push_back(w);
                    }
                }
            }
            int finest = 0;
            for (const Triangle& t : tris) finest = std::max(finest, t.maxLevel);
            double wallBin = 2 * tree.cellSize(finest);
            for (int k = 0; k < 3; ++k) wallBin = std::max(wallBin, (thi[k] - tlo[k]) / 512);
            const TriangleGrid wallGrid(walls, tlo, thi, wallBin);
            std::vector<std::pair<int, D3>> lostAt;
            std::vector<double> patchArea(patchNames.size(), 0.0), lostArea(patchNames.size(), 0.0);
            const auto nTris = static_cast<long long>(tris.size());
#pragma omp parallel
            {
                std::vector<int> near;
                std::vector<std::size_t> nbs;
                std::vector<std::pair<int, D3>> lostHere;
                std::vector<char> beside(tree.size(), 0);  // 1: beside a kept cube, 2: not
                std::map<std::array<long long, 3>, bool> memo;
                std::vector<double> areaHere(patchNames.size(), 0.0), lostAreaHere(patchNames.size(), 0.0);
#pragma omp for schedule(dynamic, 256)
                for (long long ti = 0; ti < nTris; ++ti) {
                    const Triangle& tr = tris[static_cast<std::size_t>(ti)];
                    if (tr.zone || tr.patch < 6 || tr.patch >= nSurfacePatchesNow) continue;
                    // Sheets keep both sides already (their free edges are
                    // extended by a fraction of the finest cube).
                    if (tr.twin >= 0) continue;
                    // Samples about half a cube apart (of the finest cube
                    // its corners and centre are in).
                    double edge = 0;
                    for (int k = 0; k < 3; ++k) {
                        const D3 e = sub(tr.p[(k + 1) % 3], tr.p[k]);
                        edge = std::max(edge, std::sqrt(dot(e, e)));
                    }
                    int levelHere = tr.maxLevel;
                    for (const D3& q :
                         {tr.p[0], tr.p[1], tr.p[2], mul(1.0 / 3.0, add(add(tr.p[0], tr.p[1]), tr.p[2]))}) {
                        const long lq = tree.findLeaf(q);
                        if (lq >= 0)
                            levelHere = std::max(levelHere, int(tree.leaves()[static_cast<std::size_t>(lq)].level));
                    }
                    const double hTri = tree.cellSize(levelHere);
                    const int n = std::clamp(static_cast<int>(std::ceil(edge / (0.5 * hTri))), 1, 32);
                    const D3 nrm = cross(sub(tr.p[1], tr.p[0]), sub(tr.p[2], tr.p[0]));
                    const double wSample = 0.5 * std::sqrt(dot(nrm, nrm)) / (0.5 * n * (n + 1));
                    const auto pt = static_cast<std::size_t>(tr.patch);
                    memo.clear();
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; i + j < n; ++j) {
                            const double u = (i + 1.0 / 3.0) / n, v = (j + 1.0 / 3.0) / n;
                            const D3 q =
                                add(tr.p[0], add(mul(u, sub(tr.p[1], tr.p[0])), mul(v, sub(tr.p[2], tr.p[0]))));
                            const long lq = tree.findLeaf(q);
                            if (lq < 0) continue;
                            areaHere[pt] += wSample;
                            const auto l = static_cast<std::size_t>(lq);
                            const int level = tree.leaves()[l].level;
                            if (level >= int(mesher::Octree::kMaxLevel)) continue;
                            // Samples closer than a quarter cube on one
                            // triangle (a long sliver's many) share one test.
                            const std::array<long long, 3> cellKey{
                                static_cast<long long>(std::floor((q[0] - tr.p[0][0]) / (0.25 * hTri))),
                                static_cast<long long>(std::floor((q[1] - tr.p[0][1]) / (0.25 * hTri))),
                                static_cast<long long>(std::floor((q[2] - tr.p[0][2]) / (0.25 * hTri)))};
                            auto memoIt = memo.find(cellKey);
                            if (memoIt == memo.end()) {
                                const bool thinHere = [&]() {
                                    // Next to the fluid: an uncut kept cube beside it.
                                    if (beside[l] == 0) {
                                        bool fluid = false;
                                        for (int d = 0; d < 6 && !fluid; ++d) {
                                            tree.neighbours(l, d, nbs);
                                            for (std::size_t m : nbs) fluid = fluid || keep[m];
                                        }
                                        beside[l] = fluid ? 1 : 2;
                                    }
                                    if (beside[l] != 1) return false;
                                    const double r = 0.5 * tree.cellSize(level);
                                    const D3 lo{q[0] - r, q[1] - r, q[2] - r}, hi{q[0] + r, q[1] + r, q[2] + r};
                                    wallGrid.query(lo, hi, near);
                                    bool covered = false;
                                    for (int w : near) {
                                        const Triangle& wt = walls[static_cast<std::size_t>(w)];
                                        const D3 c = closestOnTriangle(q, wt.p[0], wt.p[1], wt.p[2]);
                                        if (dot(sub(c, q), sub(c, q)) <= r * r) {
                                            covered = true;
                                            break;
                                        }
                                    }
                                    if (covered) return false;
                                    // Thin only if another part of the surface faces
                                    // it across, within a cube: a plate thinner than
                                    // the cubes. A wall lost for another reason (a
                                    // body filled with fluid through a leak) is not
                                    // made finer.
                                    const double h2 = 2 * r;
                                    const D3 tlo2{q[0] - h2, q[1] - h2, q[2] - h2},
                                        thi2{q[0] + h2, q[1] + h2, q[2] + h2};
                                    gridPtr->query(tlo2, thi2, near);
                                    const double mn = std::sqrt(dot(nrm, nrm));
                                    bool thin = false;
                                    for (int w : near) {
                                        if (w == static_cast<int>(ti)) continue;
                                        const Triangle& ot = tris[static_cast<std::size_t>(w)];
                                        const D3 on = cross(sub(ot.p[1], ot.p[0]), sub(ot.p[2], ot.p[0]));
                                        const double mo = std::sqrt(dot(on, on));
                                        if (mo <= 0 || std::abs(dot(on, nrm)) < 0.5 * mo * mn) continue;
                                        const D3 c = closestOnTriangle(q, ot.p[0], ot.p[1], ot.p[2]);
                                        const D3 d = sub(c, q);
                                        const double dd = dot(d, d);
                                        if (dd > h2 * h2 || dd <= 0) continue;
                                        if (std::abs(dot(d, nrm)) < 0.7 * std::sqrt(dd) * mn) continue;  // across it
                                        thin = true;
                                        break;
                                    }
                                    return thin;
                                }();
                                memoIt = memo.emplace(cellKey, thinHere).first;
                            }
                            if (!memoIt->second) continue;
                            lostAreaHere[pt] += wSample;
                            lostHere.emplace_back(tr.patch, q);
                        }
                }
#pragma omp critical
                {
                    lostAt.insert(lostAt.end(), lostHere.begin(), lostHere.end());
                    for (std::size_t q = 0; q < patchArea.size(); ++q) {
                        patchArea[q] += areaHere[q];
                        lostArea[q] += lostAreaHere[q];
                    }
                }
            }
            // Only patches that lost a real share of their area (a plate
            // gone): scattered small losses are not worth a second cut.
            // Wall faces cut across a sharp edge (edgeRefinement).
            std::vector<D3> edgeLost;
            // Off, the check still runs once without layers (with layers
            // the refinement costs coverage) and names the setting when
            // many faces are cut across an edge.
            const bool edgeWarn = edgeLevels == 0 && thinPass == 0 && !(addLayersOn && nLayers > 0);
            if ((edgeLevels > 0 && thinPass < edgeLevels) || edgeWarn) {
                std::vector<label> wallFaces;
                // Zone surfaces' sides are not walls: refining at their
                // edges (a rotating zone's rim) only adds slivers there.
                std::vector<char> zonePatch(mesh.patches.size(), 0);
                for (const Triangle& tr : tris)
                    if (tr.zone && tr.patch >= 0 && static_cast<std::size_t>(tr.patch) < zonePatch.size())
                        zonePatch[static_cast<std::size_t>(tr.patch)] = 1;
                for (const Patch& pp : mesh.patches) {
                    const auto pi = static_cast<label>(&pp - mesh.patches.data());
                    if (pi < 6 || pi >= nSurfacePatchesNow || zonePatch[static_cast<std::size_t>(pi)]) continue;
                    for (label f = pp.start; f < pp.start + pp.size; ++f) wallFaces.push_back(f);
                }
                std::vector<char> across(wallFaces.size(), 0);
                std::vector<D3> centre(wallFaces.size());
#pragma omp parallel
                {
                    std::vector<int> near;
#pragma omp for schedule(dynamic, 1024)
                    for (long long i = 0; i < static_cast<long long>(wallFaces.size()); ++i) {
                        const label f = wallFaces[static_cast<std::size_t>(i)];
                        const label* fv = mesh.face(f);
                        const auto nv = static_cast<std::size_t>(mesh.faceSize(f));
                        D3 fc{0, 0, 0}, n{0, 0, 0};
                        for (std::size_t k = 0; k < nv; ++k) {
                            const Vec3& q = mesh.points[static_cast<std::size_t>(fv[k])];
                            fc = add(fc, D3{q.x, q.y, q.z});
                        }
                        fc = mul(1.0 / static_cast<double>(nv), fc);
                        double r2 = 0;
                        for (std::size_t k = 0; k < nv; ++k) {
                            const Vec3& q0 = mesh.points[static_cast<std::size_t>(fv[k])];
                            const Vec3& q1 = mesh.points[static_cast<std::size_t>(fv[(k + 1) % nv])];
                            const D3 e0 = sub(D3{q0.x, q0.y, q0.z}, fc), e1 = sub(D3{q1.x, q1.y, q1.z}, fc);
                            n = add(n, cross(e0, e1));
                            r2 = std::max(r2, dot(e0, e0));
                        }
                        const double mn = std::sqrt(dot(n, n));
                        if (mn <= 0) continue;
                        n = mul(1.0 / mn, n);
                        // The triangle nearest the face's centre, and its
                        // normal (either orientation).
                        const double r = std::sqrt(r2);
                        gridPtr->query(sub(fc, D3{r, r, r}), add(fc, D3{r, r, r}), near);
                        double best = std::numeric_limits<double>::max();
                        D3 tn{0, 0, 0};
                        for (int t : near) {
                            const Triangle& tr = tris[static_cast<std::size_t>(t)];
                            if (tr.zone) continue;
                            const D3 c = closestOnTriangle(fc, tr.p[0], tr.p[1], tr.p[2]);
                            const double d2 = dot(sub(c, fc), sub(c, fc));
                            if (d2 < best) {
                                best = d2;
                                tn = tr.normal;
                            }
                        }
                        if (best == std::numeric_limits<double>::max()) continue;
                        const double mt = std::sqrt(dot(tn, tn));
                        if (mt <= 0 || std::abs(dot(n, tn)) >= edgeCos * mt) continue;
                        across[static_cast<std::size_t>(i)] = 1;
                        centre[static_cast<std::size_t>(i)] = fc;
                    }
                }
                for (std::size_t i = 0; i < wallFaces.size(); ++i)
                    if (across[i]) edgeLost.push_back(centre[i]);
                if (edgeWarn) {
                    if (edgeLost.size() >= 20 && 200 * edgeLost.size() >= wallFaces.size())
                        std::cout << "Warning: " << edgeLost.size() << " of " << wallFaces.size()
                                  << " wall faces are cut across a sharp edge (steps smaller than the cubes): "
                                     "refinement { edgeRefinement { levels 1; } } refines there (docs/meshing.md)\n";
                    edgeLost.clear();
                }
            }
            std::vector<D3> lost;
            std::size_t nThinPatches = 0;
            for (std::size_t q = 0; q < patchArea.size(); ++q)
                nThinPatches += lostArea[q] > thinFraction * patchArea[q] && lostArea[q] > 0;
            for (const auto& [pt, q] : lostAt)
                if (lostArea[static_cast<std::size_t>(pt)] > thinFraction * patchArea[static_cast<std::size_t>(pt)])
                    lost.push_back(q);
            if (thinPass > 0) lost.clear();  // thin parts: refined on the first pass only
            if (!lost.empty() && thinLevels == 0) {
                std::cout << "Warning: " << nThinPatches << " patch(es) lost more than " << 100 * thinFraction
                          << "% of their area in the cut where parts are thinner than the cubes: "
                             "refinement { thinRefinement { levels 2; } } refines there (docs/meshing.md)\n";
                lost.clear();
            }
            // Skewed cells (skewRefinement).
            std::vector<D3> skewAt;
            if (thinPass < skewLevels) skewAt = skewedCellCentres(mesh, 4.0);
            if (!skewAt.empty())
                std::cout << "Skewed faces: " << skewAt.size() << " cells next to them; refining there\n";
            if (lost.empty() && edgeLost.empty() && skewAt.empty()) break;
            if (!lost.empty())
                std::cout << "Thin parts: " << nThinPatches << " patch(es) lost more than " << 100 * thinFraction
                          << "% of their area in the cut; refining there\n";
            if (!edgeLost.empty())
                std::cout << "Sharp edges: " << edgeLost.size() << " wall faces cut across an edge; refining there\n";
            std::sort(lost.begin(), lost.end());
            for (int k = 0;
                 k < std::max({lost.empty() ? 0 : thinLevels, edgeLost.empty() ? 0 : 1, skewAt.empty() ? 0 : 1}); ++k) {
                std::vector<char> flags(tree.size(), 0);
                std::size_t nFlag = 0;
                std::vector<D3> marks;
                if (k < thinLevels) marks.insert(marks.end(), lost.begin(), lost.end());
                if (k == 0) marks.insert(marks.end(), edgeLost.begin(), edgeLost.end());
                if (k == 0) marks.insert(marks.end(), skewAt.begin(), skewAt.end());
                for (const D3& q : marks) {
                    const long lq = tree.findLeaf(q);
                    if (lq < 0 || flags[static_cast<std::size_t>(lq)] ||
                        tree.leaves()[static_cast<std::size_t>(lq)].level >= int(mesher::Octree::kMaxLevel))
                        continue;
                    flags[static_cast<std::size_t>(lq)] = 1;
                    ++nFlag;
                }
                if (nFlag == 0) break;
                // Only the 2:1 balance around them, not nCellsBetweenLevels.
                const std::size_t nSplit = tree.refine(flags, 0);
                std::cout << "Thin-part / edge refinement " << k + 1 << ": " << nFlag << " cubes marked, " << nSplit
                          << " split, " << tree.size() << " cubes\n";
            }
            if (fromSurface) {
                tris = tris0;
                gridPtr = std::move(grid0);
            }
        }

        if (const std::size_t nd = dropInvertedCells(mesh, &cellSize))
            std::cout << "Cells with an inverted face pyramid: " << nd << " dropped\n";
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
            std::vector<char> keepPatch(mesh.patches.size(), 0);
            for (const ZoneSurface& z : zoneSurfaces)
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    if (mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchOut)] ||
                        mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchIn)])
                        keepPatch[p] = 1;
            // The box's sides too (a baffle ending on one cuts small faces there).
            if (const std::size_t nm = mergeSkewedWallCells(mesh, 0, keepPatch, firstWall, true))
                std::cout << "Skewed faces: " << nm << " joined to a neighbour face or cell\n";
            // Those left: their short edges collapsed. Box sides keep their
            // points; zone surfaces may lose a point, since both their sides
            // share it and change together.
            std::vector<char> pinnedPatch(keepPatch.size(), 0);
            for (label p = 0; p < firstWall && p < static_cast<label>(pinnedPatch.size()); ++p)
                pinnedPatch[static_cast<std::size_t>(p)] = 1;
            if (dict.getOrDefault<bool>("collapseSkewedEdges", true))
                if (const std::size_t nc = collapseSkewedFaceEdges(mesh, pinnedPatch))
                    std::cout << "Skewed faces: " << nc << " short edges collapsed\n";
        }
        // Box side faces lying on a surface (an inlet given as a surface on
        // the block's side, as snappyHexMesh cases do) take that
        // surface's patch, as snappyHexMesh gives them.
        {
            const std::size_t nDomain = mesh.patches.size() - (patchNames.size() - 6);
            std::vector<Triangle> other;
            D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
            for (const Triangle& t : tris)
                if (!t.zone && t.patch >= 6) {
                    other.push_back(t);
                    for (int k = 0; k < 3; ++k) {
                        lo[k] = std::min(lo[k], t.lo[k]);
                        hi[k] = std::max(hi[k], t.hi[k]);
                    }
                }
            if (!other.empty()) {
                const double tol = 1e-6 * h0;
                double ext = 0;
                for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo[k]);
                const TriangleGrid og(other, lo, hi, std::max(ext / 128, h0 / 64));
                std::map<std::string, label> patchIndex;
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    patchIndex[mesh.patches[p].name] = static_cast<label>(p);
                std::vector<label> to(static_cast<std::size_t>(mesh.nFaces() - mesh.nInternalFaces()), -1);
                std::vector<int> near;
                std::size_t moved = 0;
                // On a surface lying in the face's plane, or (where the face
                // reaches past the polygon of such a surface's edge, as an
                // inlet disc's) within half the face's size of one.
                auto onSurface = [&](const D3& c, double r, const D3& nf) {
                    og.query(D3{c[0] - r, c[1] - r, c[2] - r}, D3{c[0] + r, c[1] + r, c[2] + r}, near);
                    double best = r * r;
                    int bt = -1;
                    for (int t : near) {
                        const Triangle& tr = other[static_cast<std::size_t>(t)];
                        // (Nearly in its plane: a box side snapped onto a
                        // curved wall lies on the wall's chords.)
                        if (dot(nf, nf) > 0 && (std::abs(dot(tr.normal, nf)) < 0.99 ||
                                                std::abs(dot(sub(c, tr.p[0]), tr.normal)) > std::max(tol, 0.02 * r)))
                            continue;
                        const D3 d = sub(c, closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]));
                        if (dot(d, d) <= best) {
                            best = dot(d, d);
                            bt = t;
                        }
                    }
                    return bt;
                };
                for (std::size_t p = 0; p < nDomain; ++p)
                    for (label f = mesh.patches[p].start; f < mesh.patches[p].start + mesh.patches[p].size; ++f) {
                        D3 c{0, 0, 0};
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const Vec3& x = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                            c = add(c, D3{x.x, x.y, x.z});
                        }
                        c = toCube(mul(1.0 / static_cast<double>(mesh.faceSize(f)), c));
                        D3 S{0, 0, 0};
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const Vec3& a = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                            const Vec3& b =
                                mesh.points[static_cast<std::size_t>(mesh.face(f)[(k + 1) % mesh.faceSize(f)])];
                            S = add(S, cross(sub(toCube(D3{a.x, a.y, a.z}), c), sub(toCube(D3{b.x, b.y, b.z}), c)));
                        }
                        const double mS = std::sqrt(dot(S, S));
                        if (mS <= 0) continue;
                        const double r = std::max(tol, 0.5 * std::sqrt(0.5 * mS));
                        // A box side face that snapping moved off the box
                        // (onto a wall just inside it) lies on that wall.
                        bool onBox = false;
                        const D3 chi = toCube(dhi);
                        for (int k = 0; k < 3; ++k)
                            onBox = onBox || std::abs(c[k] - dlo[k]) <= tol || std::abs(c[k] - chi[k]) <= tol;
                        // Off the box, the face must lie on the wall (within a
                        // tenth of its size): a ground face that layers lifted a
                        // little at a dome's foot is not on the dome.
                        const int t = onSurface(c, onBox ? r : std::min(0.5 * h0, 0.2 * r),
                                                onBox ? mul(1.0 / mS, S) : D3{0, 0, 0});
                        if (t < 0) continue;
                        // A closed body standing on the side (a car's floor on
                        // the ground) covers no fluid there: the side faces
                        // round its foot stay on the side's patch, as
                        // snappyHexMesh leaves them. Only a face whose every
                        // point lies on such a body's patch (a pipe's inlet
                        // disc) moves.
                        if (onBox && other[static_cast<std::size_t>(t)].outward != 0) {
                            const int pt = other[static_cast<std::size_t>(t)].patch;
                            bool all = true;
                            for (label k = 0; all && k < mesh.faceSize(f); ++k) {
                                const Vec3& a = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                                const D3 x = toCube(D3{a.x, a.y, a.z});
                                const double rr = std::max(tol, 1e-3 * r);
                                og.query(D3{x[0] - rr, x[1] - rr, x[2] - rr}, D3{x[0] + rr, x[1] + rr, x[2] + rr},
                                         near);
                                bool on = false;
                                for (int q : near) {
                                    const Triangle& tq = other[static_cast<std::size_t>(q)];
                                    if (tq.patch != pt) continue;
                                    const D3 e = sub(x, closestOnTriangle(x, tq.p[0], tq.p[1], tq.p[2]));
                                    on = on || dot(e, e) <= rr * rr;
                                }
                                all = on;
                            }
                            if (!all) continue;
                        }
                        const auto it = patchIndex.find(
                            patchNames[static_cast<std::size_t>(other[static_cast<std::size_t>(t)].patch)]);
                        if (it == patchIndex.end() || it->second == static_cast<label>(p)) continue;
                        to[static_cast<std::size_t>(f - mesh.nInternalFaces())] = it->second;
                        ++moved;
                    }
                if (moved) {
                    movePatchFaces(mesh, to);
                    std::cout << "Domain sides: " << moved << " faces on a surface given its patch\n";
                }
            }
        }
        // A surface patch whose meshed area falls well short of its
        // triangles' (inside the mesh's bounding box) lost area where the
        // cut crosses sharp edges or thin parts: warn (docs/meshing.md).
        {
            D3 mlo{1e300, 1e300, 1e300}, mhi{-1e300, -1e300, -1e300};
            for (const Vec3& q : mesh.points) {
                const D3 x{q.x, q.y, q.z};
                for (int k = 0; k < 3; ++k) {
                    mlo[k] = std::min(mlo[k], x[k]);
                    mhi[k] = std::max(mhi[k], x[k]);
                }
            }
            std::map<std::string, double> want, got;
            for (std::size_t i = 0; i < surfaceArea0.size(); ++i) {
                const D3& c = surfaceArea0[i].first;
                // The part inside the box (a surface running out through
                // the domain's sides, as a 2-D wing's span, counts only its
                // piece inside), and not on one of its sides (a car's
                // bottom on the ground is wetted by nothing).
                // (1e-3 of the extent: cut points can sit a little past a
                // side, so the mesh box is that much larger.)
                bool side = false;
                for (int k = 0; k < 3; ++k) {
                    const double tol = 1e-3 * (mhi[k] - mlo[k]);
                    side = side || std::abs(c[k] - mlo[k]) <= tol || std::abs(c[k] - mhi[k]) <= tol;
                }
                if (side || (i < surfaceArea0Hidden.size() && surfaceArea0Hidden[i])) continue;
                std::vector<D3> poly(surfaceArea0Tri[i].begin(), surfaceArea0Tri[i].end());
                bool clipped = false;
                for (int k = 0; k < 3 && !poly.empty(); ++k)
                    for (int sgn = 0; sgn < 2 && !poly.empty(); ++sgn) {
                        const double tol = 1e-6 * (mhi[k] - mlo[k]);
                        // inside: x[k] >= lo - tol, or x[k] <= hi + tol
                        auto dist = [&](const D3& x) { return sgn ? mhi[k] + tol - x[k] : x[k] - (mlo[k] - tol); };
                        std::vector<D3> outp;
                        for (std::size_t a = 0; a < poly.size(); ++a) {
                            const D3& pa = poly[a];
                            const D3& pb = poly[(a + 1) % poly.size()];
                            const double da = dist(pa), db = dist(pb);
                            if (da >= 0) outp.push_back(pa);
                            if ((da >= 0) != (db >= 0)) {
                                outp.push_back(add(pa, mul(da / (da - db), sub(pb, pa))));
                                clipped = true;
                            }
                        }
                        poly.swap(outp);
                    }
                double area = surfaceArea0[i].second;
                if (clipped || poly.size() < 3) {
                    D3 sum{0, 0, 0};
                    for (std::size_t a = 1; a + 1 < poly.size(); ++a)
                        sum = add(sum, cross(sub(poly[a], poly[0]), sub(poly[a + 1], poly[0])));
                    area = poly.size() < 3 ? 0.0 : 0.5 * std::sqrt(dot(sum, sum));
                }
                if (area > 0) want[patchNames[static_cast<std::size_t>(surfaceArea0Patch[i])]] += area;
            }
            for (const Patch& pp : mesh.patches) {
                if (!want.count(pp.name)) continue;
                double area = 0;
                for (label f = pp.start; f < pp.start + pp.size; ++f) {
                    const auto b0 = static_cast<std::size_t>(mesh.faceOffsets[static_cast<std::size_t>(f)]);
                    const auto b1 = static_cast<std::size_t>(mesh.faceOffsets[static_cast<std::size_t>(f) + 1]);
                    const Vec3& o = mesh.points[static_cast<std::size_t>(mesh.faceVertices[b0])];
                    double nx = 0, ny = 0, nz = 0;
                    for (std::size_t k = b0 + 1; k + 1 < b1; ++k) {
                        const Vec3& u = mesh.points[static_cast<std::size_t>(mesh.faceVertices[k])];
                        const Vec3& v = mesh.points[static_cast<std::size_t>(mesh.faceVertices[k + 1])];
                        const double ax = u.x - o.x, ay = u.y - o.y, az = u.z - o.z;
                        const double bx = v.x - o.x, by = v.y - o.y, bz = v.z - o.z;
                        nx += ay * bz - az * by;
                        ny += az * bx - ax * bz;
                        nz += ax * by - ay * bx;
                    }
                    area += 0.5 * std::sqrt(nx * nx + ny * ny + nz * nz);
                }
                got[pp.name] += area;
            }
            std::vector<std::tuple<double, std::string, double, double>> shortOf;
            for (const auto& [name, w] : want) {
                const double g = got.count(name) ? got[name] : 0.0;
                if (w > 0 && g < 0.9 * w) shortOf.emplace_back(1.0 - g / w, name, g, w);
            }
            std::sort(shortOf.rbegin(), shortOf.rend());
            for (std::size_t i = 0; i < shortOf.size() && i < 5; ++i) {
                const auto& [frac, name, g, w] = shortOf[i];
                std::cout << "Warning: patch " << name << " has " << g << " area against its surface's " << w << " ("
                          << std::lround(100.0 * frac) << "% short)\n";
            }
            if (!shortOf.empty())
                std::cout << "Warning: " << shortOf.size()
                          << " patch(es) more than 10% short of their surface's area: thin parts and sharp edges "
                             "smaller than the cells are lost; refine there (docs/meshing.md)\n";
        }
        // Domain box sides left without faces (all outside a background
        // mesh, or behind the surfaces, as snappyHexMesh's background
        // blocks' defaultFaces): their patches go, as snappyHexMesh drops
        // them, so that 0/ files need no entry for them.
        {
            const std::size_t nDomain = mesh.patches.size() - (patchNames.size() - 6);
            for (std::size_t p = nDomain; p-- > 0;)
                if (mesh.patches[p].size == 0) mesh.patches.erase(mesh.patches.begin() + static_cast<long>(p));
        }
        // Zone surfaces: the two walls on each of their faces become one
        // internal face; `inSide` keeps, per joined face, the cell inside.
        std::vector<std::vector<std::pair<label, label>>> inSide(zoneSurfaces.size());
        for (std::size_t zi = 0; zi < zoneSurfaces.size(); ++zi) {
            const ZoneSurface& z = zoneSurfaces[zi];
            label a = -1, b = -1;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                if (mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchOut)]) a = static_cast<label>(p);
                if (mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchIn)]) b = static_cast<label>(p);
            }
            if (a < 0 || b < 0) throw std::runtime_error("zone " + z.faceZone + ": the surface cuts no cell");
            std::size_t unmatched = 0;
            std::vector<std::pair<label, label>> joinedNow;
            std::vector<label> o2n;
            const std::size_t nj = meshing::joinBafflePairs(mesh, a, b, unmatched, &joinedNow, &o2n);
            // Walls left without a partner that lie on or within their own
            // size of another surface (where the zone surface ends on or
            // crosses a wall or the domain's side: a face there may have
            // taken the zone's patch) go to that surface's patch.
            std::size_t moved = 0;
            if (unmatched) {
                std::vector<Triangle> other;
                D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (const Triangle& t : tris)
                    if (!t.zone) {
                        other.push_back(t);
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], t.lo[k]);
                            hi[k] = std::max(hi[k], t.hi[k]);
                        }
                    }
                if (!other.empty()) {
                    const double tol = 1e-6 * h0;
                    double ext = 0;
                    for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo[k]);
                    const TriangleGrid og(other, lo, hi, std::max(ext / 128, h0 / 64));
                    std::map<std::string, label> patchIndex;
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                        patchIndex[mesh.patches[p].name] = static_cast<label>(p);
                    std::vector<label> to(static_cast<std::size_t>(mesh.nFaces() - mesh.nInternalFaces()), -1);
                    std::vector<int> near;
                    // The join drops a side's patch once it is empty, so
                    // a and b may now name other patches: find the zone's
                    // two by name.
                    std::vector<label> sides;
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                        if (mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchOut)] ||
                            mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchIn)])
                            sides.push_back(static_cast<label>(p));
                    for (label p : sides)
                        for (label f = mesh.patches[static_cast<std::size_t>(p)].start;
                             f < mesh.patches[static_cast<std::size_t>(p)].start +
                                     mesh.patches[static_cast<std::size_t>(p)].size;
                             ++f) {
                            D3 c{0, 0, 0};
                            for (label k = 0; k < mesh.faceSize(f); ++k) {
                                const Vec3& x = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                                c = add(c, D3{x.x, x.y, x.z});
                            }
                            c = toCube(mul(1.0 / static_cast<double>(mesh.faceSize(f)), c));
                            // Within the face's own size: where the zone
                            // surface crosses a wall (propeller's cylinder cap
                            // through the shaft), the faces at the crossing
                            // lose their partner to the solid side.
                            double rf = tol;
                            for (label k = 0; k < mesh.faceSize(f); ++k) {
                                const Vec3& x = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                                const D3 d = sub(toCube(D3{x.x, x.y, x.z}), c);
                                rf = std::max(rf, std::sqrt(dot(d, d)));
                            }
                            og.query(D3{c[0] - rf, c[1] - rf, c[2] - rf}, D3{c[0] + rf, c[1] + rf, c[2] + rf}, near);
                            double best = rf * rf;
                            int bt = -1;
                            for (int t : near) {
                                const Triangle& tr = other[static_cast<std::size_t>(t)];
                                const D3 d = sub(c, closestOnTriangle(c, tr.p[0], tr.p[1], tr.p[2]));
                                if (dot(d, d) <= best) {
                                    best = dot(d, d);
                                    bt = t;
                                }
                            }
                            if (bt < 0) continue;
                            const auto it = patchIndex.find(
                                patchNames[static_cast<std::size_t>(other[static_cast<std::size_t>(bt)].patch)]);
                            if (it == patchIndex.end()) continue;
                            to[static_cast<std::size_t>(f - mesh.nInternalFaces())] = it->second;
                            ++moved;
                        }
                    if (moved) movePatchFaces(mesh, to);
                }
            }
            // Faces of the zones joined before: renumbered by this join.
            for (std::size_t zj = 0; zj < zi; ++zj)
                for (auto& fc : inSide[zj]) fc.first = o2n[static_cast<std::size_t>(fc.first)];
            inSide[zi] = std::move(joinedNow);
            // Faces wholly on the surface (cube faces it runs along, kept as
            // internal faces by the cut, as where a flat surface snapped
            // onto a lattice plane) belong to the zone too: internal faces
            // whose points and centre lie on it. Their inside cell is the
            // one the surface normal points out of.
            std::size_t onSurface = 0;
            {
                std::vector<Triangle> zt;
                D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (const Triangle& t : tris)
                    if (t.zone && t.patch == z.patchOut) {
                        zt.push_back(t);
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], t.lo[k]);
                            hi[k] = std::max(hi[k], t.hi[k]);
                        }
                    }
                double ext = 0;
                for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo[k]);
                const TriangleGrid zg(zt, lo, hi, std::max(ext / 128, h0 / 64));
                const double tol = 1e-6 * h0;
                std::vector<int> near;
                // The nearest triangle within tol of x (-1: none).
                auto onZone = [&](const D3& x, double tl = -1) {
                    if (tl < 0) tl = tol;
                    zg.query(D3{x[0] - tl, x[1] - tl, x[2] - tl}, D3{x[0] + tl, x[1] + tl, x[2] + tl}, near);
                    double best = tl * tl;
                    int bt = -1;
                    for (int t : near) {
                        const Triangle& tr = zt[static_cast<std::size_t>(t)];
                        const D3 d = sub(x, closestOnTriangle(x, tr.p[0], tr.p[1], tr.p[2]));
                        if (dot(d, d) <= best) {
                            best = dot(d, d);
                            bt = t;
                        }
                    }
                    return bt;
                };
                auto at = [&](label q) {
                    const Vec3& x = mesh.points[static_cast<std::size_t>(q)];
                    return toCube(D3{x.x, x.y, x.z});
                };
                std::vector<signed char> onPt(static_cast<std::size_t>(mesh.nPoints()), -1);
                std::vector<char> isJoined(static_cast<std::size_t>(mesh.nInternalFaces()), 0);
                for (const auto& [f, c] : inSide[zi]) {
                    (void)c;
                    isJoined[static_cast<std::size_t>(f)] = 1;
                    for (label k = 0; k < mesh.faceSize(f); ++k) onPt[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                }
                // Cell centres (mean of their faces' centres), for the
                // looser test below.
                std::vector<D3> cellC(static_cast<std::size_t>(mesh.nCells), D3{0, 0, 0});
                {
                    std::vector<int> nfc(static_cast<std::size_t>(mesh.nCells), 0);
                    for (label f = 0; f < mesh.nFaces(); ++f) {
                        D3 c{0, 0, 0};
                        for (label k = 0; k < mesh.faceSize(f); ++k) c = add(c, at(mesh.face(f)[k]));
                        c = mul(1.0 / static_cast<double>(mesh.faceSize(f)), c);
                        const auto o = static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]);
                        cellC[o] = add(cellC[o], c);
                        ++nfc[o];
                        if (f < mesh.nInternalFaces()) {
                            const auto n = static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)]);
                            cellC[n] = add(cellC[n], c);
                            ++nfc[n];
                        }
                    }
                    for (std::size_t c = 0; c < cellC.size(); ++c)
                        if (nfc[c]) cellC[c] = mul(1.0 / nfc[c], cellC[c]);
                }
                // Near the surface, not on it: a face the cut left a little
                // off the surface where it meets a wall (its points on the
                // wall's crossings of the next lattice plane): all its points
                // within a tenth of its size of the surface, between cells on
                // the surface's two sides.
                // Points on walls (boundary faces of patches other than the
                // zone's own sides): for a cell zone (a rotating zone, whose
                // interface weights suffer from stray faces at its rim), a
                // near face must touch one. Face zones alone (sheets between
                // regions, meeting at T junctions) take every near face.
                std::vector<char> onWall(static_cast<std::size_t>(mesh.nPoints()), 0);
                for (const Patch& pp : mesh.patches) {
                    if (pp.name == patchNames[static_cast<std::size_t>(z.patchOut)] ||
                        pp.name == patchNames[static_cast<std::size_t>(z.patchIn)])
                        continue;
                    for (label f = pp.start; f < pp.start + pp.size; ++f)
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            onWall[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                }
                auto nearZone = [&](label f) -> int {
                    const label n = mesh.faceSize(f);
                    if (!z.cellZone.empty()) {
                        bool touches = false;
                        for (label k = 0; k < n && !touches; ++k)
                            touches = onWall[static_cast<std::size_t>(mesh.face(f)[k])] != 0;
                        if (!touches) return -1;
                    }
                    D3 c{0, 0, 0};
                    double edge = 0;
                    for (label k = 0; k < n; ++k) {
                        const D3 a = at(mesh.face(f)[k]), b = at(mesh.face(f)[(k + 1) % n]);
                        c = add(c, a);
                        edge = std::max(edge, std::sqrt(dot(sub(b, a), sub(b, a))));
                    }
                    c = mul(1.0 / static_cast<double>(n), c);
                    const double tl = 0.1 * edge;
                    const int t = onZone(c, tl);
                    if (t < 0) return -1;
                    for (label k = 0; k < n; ++k)
                        if (onZone(at(mesh.face(f)[k]), tl) < 0) return -1;
                    const D3& nt = zt[static_cast<std::size_t>(t)].normal;
                    const D3& p0 = zt[static_cast<std::size_t>(t)].p[0];
                    const double so =
                        dot(sub(cellC[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])], p0), nt);
                    const double sn =
                        dot(sub(cellC[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])], p0), nt);
                    return so * sn < 0 ? t : -1;
                };
                for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                    if (isJoined[static_cast<std::size_t>(f)]) continue;
                    if (const int t = nearZone(f); t >= 0) {
                        D3 c{0, 0, 0};
                        for (label k = 0; k < mesh.faceSize(f); ++k) c = add(c, at(mesh.face(f)[k]));
                        c = mul(1.0 / static_cast<double>(mesh.faceSize(f)), c);
                        D3 S{0, 0, 0};
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            S = add(S, cross(sub(at(mesh.face(f)[k]), c),
                                             sub(at(mesh.face(f)[(k + 1) % mesh.faceSize(f)]), c)));
                        const bool ownIn = dot(S, zt[static_cast<std::size_t>(t)].normal) > 0;
                        inSide[zi].emplace_back(f, ownIn ? mesh.owner[static_cast<std::size_t>(f)]
                                                         : mesh.neighbour[static_cast<std::size_t>(f)]);
                        ++onSurface;
                        continue;
                    }
                    bool all = true;
                    for (label k = 0; k < mesh.faceSize(f) && all; ++k) {
                        signed char& o = onPt[static_cast<std::size_t>(mesh.face(f)[k])];
                        if (o < 0) o = onZone(at(mesh.face(f)[k])) >= 0 ? 1 : 0;
                        all = o != 0;
                    }
                    if (!all) continue;
                    D3 c{0, 0, 0};
                    for (label k = 0; k < mesh.faceSize(f); ++k) c = add(c, at(mesh.face(f)[k]));
                    c = mul(1.0 / static_cast<double>(mesh.faceSize(f)), c);
                    const int t = onZone(c);
                    if (t < 0) continue;
                    D3 S{0, 0, 0};
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        S = add(S, cross(sub(at(mesh.face(f)[k]), c),
                                         sub(at(mesh.face(f)[(k + 1) % mesh.faceSize(f)]), c)));
                    const bool ownIn = dot(S, zt[static_cast<std::size_t>(t)].normal) > 0;
                    inSide[zi].emplace_back(f, ownIn ? mesh.owner[static_cast<std::size_t>(f)]
                                                     : mesh.neighbour[static_cast<std::size_t>(f)]);
                    ++onSurface;
                }
            }
            std::cout << "Zone " << z.faceZone << ": " << nj << " face pairs joined";
            if (onSurface) std::cout << ", " << onSurface << " faces lying on the surface";
            if (unmatched)
                std::cout << ", " << unmatched << " wall faces without a partner (" << moved
                          << " of them on another surface, moved to its patch)";
            std::cout << "\n";
            for (std::size_t p = mesh.patches.size(); p-- > 0;)
                if (mesh.patches[p].size == 0 &&
                    (z.regionPatches.count(mesh.patches[p].name) ||
                     mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchOut)] ||
                     mesh.patches[p].name == patchNames[static_cast<std::size_t>(z.patchIn)]))
                    mesh.patches.erase(mesh.patches.begin() + static_cast<long>(p));
        }
        std::vector<label> cellMap, faceMap;
        if (const std::size_t nd = meshing::dropCutOffCells(mesh, &cellMap, &faceMap))
            std::cout << "Cells cut off from the rest of the fluid: " << nd << " dropped\n";
        // Zones: the cells whose centre the zone surface encloses (a ray to
        // beyond it crosses it an odd number of times); the face zone is the
        // faces between them and the rest, oriented along the surface's
        // normals (out of the inside). Its faces are the joined ones but
        // where the cut left a cube the surface crosses whole (a sheet
        // crossing an edge twice): there the zone follows the cells.
        if (!zoneSurfaces.empty()) {
            // Cell centres (pyramids from the mean of the face centres).
            std::vector<D3> fcen(static_cast<std::size_t>(mesh.nFaces())), farea(fcen.size());
            for (label f = 0; f < mesh.nFaces(); ++f) {
                std::vector<label> v(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                D3 c{0, 0, 0};
                for (label q : v) {
                    const Vec3& x = mesh.points[static_cast<std::size_t>(q)];
                    c = add(c, D3{x.x, x.y, x.z});
                }
                c = mul(1.0 / static_cast<double>(v.size()), c);
                D3 ar{0, 0, 0}, ce{0, 0, 0};
                double w = 0;
                for (std::size_t k = 0; k < v.size(); ++k) {
                    const Vec3& p0 = mesh.points[static_cast<std::size_t>(v[k])];
                    const Vec3& p1 = mesh.points[static_cast<std::size_t>(v[(k + 1) % v.size()])];
                    const D3 a0{p0.x, p0.y, p0.z}, a1{p1.x, p1.y, p1.z};
                    const D3 n = cross(sub(a0, c), sub(a1, c));
                    const double mn = std::sqrt(dot(n, n));
                    ar = add(ar, mul(0.5, n));
                    ce = add(ce, mul(mn / 3.0, add(add(a0, a1), c)));
                    w += mn;
                }
                fcen[static_cast<std::size_t>(f)] = w > 0 ? mul(1.0 / w, ce) : c;
                farea[static_cast<std::size_t>(f)] = ar;
            }
            std::vector<D3> est(static_cast<std::size_t>(mesh.nCells), D3{0, 0, 0});
            std::vector<double> cnt(est.size(), 0);
            auto cellsOf = [&](label f) {
                return std::array<label, 2>{
                    mesh.owner[static_cast<std::size_t>(f)],
                    f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1};
            };
            for (label f = 0; f < mesh.nFaces(); ++f)
                for (label c : cellsOf(f))
                    if (c >= 0) {
                        est[static_cast<std::size_t>(c)] =
                            add(est[static_cast<std::size_t>(c)], fcen[static_cast<std::size_t>(f)]);
                        cnt[static_cast<std::size_t>(c)] += 1;
                    }
            for (std::size_t c = 0; c < est.size(); ++c) est[c] = mul(1.0 / cnt[c], est[c]);
            std::vector<D3> cen(est.size(), D3{0, 0, 0});
            std::vector<double> vol(est.size(), 0);
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const auto cs = cellsOf(f);
                for (int side = 0; side < 2; ++side) {
                    const label c = cs[static_cast<std::size_t>(side)];
                    if (c < 0) continue;
                    const auto ci = static_cast<std::size_t>(c);
                    const double pv =
                        (side == 0 ? 1.0 : -1.0) *
                        dot(farea[static_cast<std::size_t>(f)], sub(fcen[static_cast<std::size_t>(f)], est[ci])) / 3.0;
                    vol[ci] += pv;
                    cen[ci] =
                        add(cen[ci], mul(pv, add(mul(0.75, fcen[static_cast<std::size_t>(f)]), mul(0.25, est[ci]))));
                }
            }
            for (std::size_t c = 0; c < cen.size(); ++c)
                cen[c] = toCube(vol[c] > 0 ? mul(1.0 / vol[c], cen[c]) : est[c]);
            for (std::size_t zi = 0; zi < zoneSurfaces.size(); ++zi) {
                const ZoneSurface& z = zoneSurfaces[zi];
                std::vector<Triangle> zt;
                D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (const Triangle& t : tris)
                    if (t.zone && t.patch == z.patchOut) {
                        zt.push_back(t);
                        zt.back().twin = -1;
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], t.lo[k]);
                            hi[k] = std::max(hi[k], t.hi[k]);
                        }
                    }
                double ext = 0;
                for (int k = 0; k < 3; ++k) ext = std::max(ext, hi[k] - lo[k]);
                const TriangleGrid zg(zt, lo, hi, ext / 64);
                std::vector<char> in(cen.size(), 0);
                {
                    std::vector<double> ts;
                    std::vector<int> hz;
                    std::vector<std::pair<double, int>> sh;
                    for (std::size_t c = 0; c < cen.size(); ++c) {
                        const D3& x = cen[c];
                        bool inBox = true;
                        for (int k = 0; k < 3; ++k) inBox = inBox && x[k] >= lo[k] && x[k] <= hi[k];
                        if (!inBox) continue;
                        // Along +x, slightly off the lattice axes, to beyond the
                        // surface (a thin box of bins to search).
                        const double run = hi[0] - x[0] + 1e-3 * ext;
                        const D3 far{hi[0] + 1e-3 * ext, x[1] + 0.0618 * run, x[2] + 0.0382 * run};
                        segmentCrossings(zg, zt, x, far, ts, hz, sh);
                        in[c] = ts.size() % 2 == 1;
                    }
                }
                bool zoneInside = z.inside;
                // Closed: the centre test can put a cut cell on the wrong
                // side of the surface, and the faces between it and its
                // neighbours then join the zone off the surface (slivers on
                // cube planes, which break AMI overlaps). The two sides are
                // instead flooded from the cells on either side of the joined
                // faces, without crossing them; where the floods do not meet,
                // their cells take the side most of their centres are on.
                if (z.closed) {
                    std::vector<char> block(static_cast<std::size_t>(mesh.nInternalFaces()), 0);
                    std::vector<label> seedA, seedB;
                    for (const auto& [f0, c0] : inSide[zi]) {
                        const label f = faceMap[static_cast<std::size_t>(f0)];
                        if (f < 0 || f >= mesh.nInternalFaces()) continue;
                        block[static_cast<std::size_t>(f)] = 1;
                        const label c = c0 >= 0 ? cellMap[static_cast<std::size_t>(c0)] : -1;
                        if (c < 0) continue;
                        const label own = mesh.owner[static_cast<std::size_t>(f)];
                        const label nei = mesh.neighbour[static_cast<std::size_t>(f)];
                        seedA.push_back(c);
                        seedB.push_back(c == own ? nei : own);
                    }
                    std::vector<std::vector<label>> nbr(in.size());
                    // side: 0 none, 1/2 reached from the inside / outside cells.
                    std::vector<char> side(in.size(), 0);
                    bool meet = false;
                    std::vector<label> st;
                    // Where the floods meet, the way one took is followed
                    // back and the faces on it between cells whose centres
                    // are on opposite sides are blocked too (a cut that lost
                    // a piece of the surface, where it meets a wall), and the
                    // floods are redone; up to a few rounds.
                    std::vector<label> parent(in.size(), -1), parentFace(in.size(), -1);
                    std::vector<std::vector<label>> cellNbr(in.size()), cellIntFaces(in.size());
                    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                        const label a = mesh.owner[static_cast<std::size_t>(f)];
                        const label b = mesh.neighbour[static_cast<std::size_t>(f)];
                        cellNbr[static_cast<std::size_t>(a)].push_back(b);
                        cellNbr[static_cast<std::size_t>(b)].push_back(a);
                        cellIntFaces[static_cast<std::size_t>(a)].push_back(f);
                        cellIntFaces[static_cast<std::size_t>(b)].push_back(f);
                    }
                    std::size_t nLeakBlocked = 0;
                    for (int round = 0; round < 100; ++round) {
                        for (auto& v : nbr) v.clear();
                        std::vector<std::vector<label>> nbrFace(in.size());
                        for (label f = 0; f < mesh.nInternalFaces(); ++f)
                            if (!block[static_cast<std::size_t>(f)]) {
                                const label a = mesh.owner[static_cast<std::size_t>(f)];
                                const label b = mesh.neighbour[static_cast<std::size_t>(f)];
                                nbr[static_cast<std::size_t>(a)].push_back(b);
                                nbr[static_cast<std::size_t>(b)].push_back(a);
                                nbrFace[static_cast<std::size_t>(a)].push_back(f);
                                nbrFace[static_cast<std::size_t>(b)].push_back(f);
                            }
                        std::fill(side.begin(), side.end(), 0);
                        std::fill(parent.begin(), parent.end(), -1);
                        std::fill(parentFace.begin(), parentFace.end(), -1);
                        meet = false;
                        label meetAt = -1;
                        for (label c : seedA) side[static_cast<std::size_t>(c)] = 1;
                        for (label c : seedB)
                            if (side[static_cast<std::size_t>(c)] == 1) side[static_cast<std::size_t>(c)] = 3;
                        for (label c : seedA)
                            if (side[static_cast<std::size_t>(c)] == 1) side[static_cast<std::size_t>(c)] = 0;
                        for (int pass = 1; pass <= 2 && !meet; ++pass) {
                            // A cell on both sides of joined faces (the cut
                            // kept a piece of the surface inside it) is left
                            // to its centre, and the floods do not pass it.
                            for (label c : pass == 1 ? seedA : seedB)
                                if (side[static_cast<std::size_t>(c)] == 0) {
                                    side[static_cast<std::size_t>(c)] = static_cast<char>(pass);
                                    st.push_back(c);
                                } else if (side[static_cast<std::size_t>(c)] != pass &&
                                           side[static_cast<std::size_t>(c)] != 3) {
                                    meet = true;
                                    meetAt = c;
                                    break;
                                }
                            while (!st.empty() && !meet) {
                                const label c = st.back();
                                st.pop_back();
                                if (side[static_cast<std::size_t>(c)] == 3) continue;
                                const auto& nc = nbr[static_cast<std::size_t>(c)];
                                for (std::size_t k = 0; k < nc.size(); ++k) {
                                    const label n = nc[k];
                                    char& sn = side[static_cast<std::size_t>(n)];
                                    if (sn == 3) continue;
                                    if (sn == 0) {
                                        sn = static_cast<char>(pass);
                                        parent[static_cast<std::size_t>(n)] = c;
                                        parentFace[static_cast<std::size_t>(n)] =
                                            nbrFace[static_cast<std::size_t>(c)][k];
                                        st.push_back(n);
                                    } else if (sn != pass) {
                                        meet = true;
                                        meetAt = n;
                                    }
                                }
                            }
                            st.clear();
                        }
                        if (!meet) break;
                        // The cells on the path where it crosses, and the
                        // cells around them two faces deep: the faces among
                        // these between opposite sides are blocked (the lost
                        // piece is usually a ring of cut cells).
                        std::vector<label> around;
                        for (label q = meetAt; q >= 0 && parent[static_cast<std::size_t>(q)] >= 0;
                             q = parent[static_cast<std::size_t>(q)]) {
                            const label pq = parent[static_cast<std::size_t>(q)];
                            if (in[static_cast<std::size_t>(q)] != in[static_cast<std::size_t>(pq)]) {
                                around.push_back(q);
                                around.push_back(pq);
                            }
                        }
                        for (int depth = 0; depth < 2; ++depth) {
                            const std::size_t n0 = around.size();
                            for (std::size_t i = 0; i < n0; ++i)
                                for (label n : cellNbr[static_cast<std::size_t>(around[i])]) around.push_back(n);
                            std::sort(around.begin(), around.end());
                            around.erase(std::unique(around.begin(), around.end()), around.end());
                        }
                        std::size_t blockedNow = 0;
                        for (label c : around)
                            for (label f : cellIntFaces[static_cast<std::size_t>(c)]) {
                                const label a = mesh.owner[static_cast<std::size_t>(f)];
                                const label b = mesh.neighbour[static_cast<std::size_t>(f)];
                                if (!block[static_cast<std::size_t>(f)] &&
                                    in[static_cast<std::size_t>(a)] != in[static_cast<std::size_t>(b)]) {
                                    block[static_cast<std::size_t>(f)] = 1;
                                    ++blockedNow;
                                }
                            }
                        if (blockedNow == 0) break;
                        nLeakBlocked += blockedNow;
                    }
                    if (nLeakBlocked && !meet)
                        std::cout << "Zone " << z.faceZone << ": " << nLeakBlocked
                                  << " faces between cells on opposite sides closed where the surface was lost\n";
                    if (meet) std::cout << "Zone " << z.faceZone << ": its two sides meet past the joined faces\n";
                    if (!meet && !seedA.empty()) {
                        // Each connected region takes the side most of its
                        // centres are on.
                        std::vector<long> region(in.size(), -1);
                        std::vector<std::array<std::size_t, 2>> votes;
                        for (std::size_t c0 = 0; c0 < in.size(); ++c0) {
                            if (side[c0] == 0 || side[c0] == 3 || region[c0] >= 0) continue;
                            const long r = static_cast<long>(votes.size());
                            votes.push_back({0, 0});
                            region[c0] = r;
                            st.assign(1, static_cast<label>(c0));
                            while (!st.empty()) {
                                const label c = st.back();
                                st.pop_back();
                                ++votes.back()[in[static_cast<std::size_t>(c)] ? 1 : 0];
                                for (label n : nbr[static_cast<std::size_t>(c)])
                                    if (region[static_cast<std::size_t>(n)] < 0 &&
                                        side[static_cast<std::size_t>(n)] != 3) {
                                        region[static_cast<std::size_t>(n)] = r;
                                        st.push_back(n);
                                    }
                            }
                        }
                        std::size_t moved = 0;
                        for (std::size_t c = 0; c < in.size(); ++c) {
                            if (region[c] < 0) continue;
                            const auto& v = votes[static_cast<std::size_t>(region[c])];
                            const char want = v[1] > v[0] ? 1 : 0;
                            moved += in[c] != want;
                            in[c] = want;
                        }
                        if (moved)
                            std::cout << "Zone " << z.faceZone << ": " << moved
                                      << " cells next to the surface moved to the side their neighbours are on\n";
                    }
                }
                if (!z.closed) {
                    // Open: the cells reached from the one nearest insidePoint
                    // without crossing the surface (its joined faces, or for
                    // baffles its walls).
                    std::fill(in.begin(), in.end(), 0);
                    zoneInside = true;
                    if (!z.cellZone.empty()) {
                        std::vector<char> block(static_cast<std::size_t>(mesh.nInternalFaces()), 0);
                        for (const auto& [f0, c0] : inSide[zi]) {
                            (void)c0;
                            const label f = faceMap[static_cast<std::size_t>(f0)];
                            if (f >= 0 && f < mesh.nInternalFaces()) block[static_cast<std::size_t>(f)] = 1;
                        }
                        // Cells the surface passes near: the side of their
                        // centre (along the nearest triangle's normal). A
                        // step between cells on opposite sides is blocked
                        // too: the cut leaves cubes the surface's edge ends
                        // in whole (where it meets a wall), and those would
                        // let the flood through.
                        std::vector<signed char> sgn(in.size(), 0);
                        {
                            std::vector<int> near;
                            for (std::size_t c = 0; c < cen.size(); ++c) {
                                const double r = std::cbrt(std::fabs(vol[c]));
                                const D3 a{cen[c][0] - r, cen[c][1] - r, cen[c][2] - r};
                                const D3 b{cen[c][0] + r, cen[c][1] + r, cen[c][2] + r};
                                zg.query(a, b, near);
                                double best = 1e300, side = 0;
                                for (int t : near) {
                                    const Triangle& tr = zt[static_cast<std::size_t>(t)];
                                    const D3 q = closestOnTriangle(cen[c], tr.p[0], tr.p[1], tr.p[2]);
                                    const D3 d = sub(cen[c], q);
                                    if (dot(d, d) < best) {
                                        best = dot(d, d);
                                        side = dot(d, tr.normal);
                                    }
                                }
                                if (side > 1e-9 * r) sgn[c] = 1;
                                if (side < -1e-9 * r) sgn[c] = -1;
                            }
                        }
                        std::vector<std::vector<label>> cellFaces(in.size());
                        for (label f = 0; f < mesh.nInternalFaces(); ++f)
                            if (!block[static_cast<std::size_t>(f)] &&
                                sgn[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] *
                                        sgn[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])] >=
                                    0) {
                                cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(
                                    mesh.neighbour[static_cast<std::size_t>(f)]);
                                cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]
                                    .push_back(mesh.owner[static_cast<std::size_t>(f)]);
                            }
                        std::vector<std::size_t> st;
                        if (z.hasPoint) {
                            const D3 x = toCube(z.point);
                            std::size_t seed = 0;
                            double best = 1e300;
                            for (std::size_t c = 0; c < cen.size(); ++c) {
                                const D3 d = sub(cen[c], x);
                                if (dot(d, d) < best) {
                                    best = dot(d, d);
                                    seed = c;
                                }
                            }
                            st.push_back(seed);
                            in[seed] = 1;
                        } else {
                            // Every cell beside the surface on the wanted side.
                            const signed char want = z.inside ? -1 : 1;
                            for (std::size_t c = 0; c < cen.size(); ++c)
                                if (sgn[c] == want) {
                                    st.push_back(c);
                                    in[c] = 1;
                                }
                            if (st.empty())
                                throw std::runtime_error("zone " + z.cellZone + ": no cell beside the open surface " +
                                                         z.faceZone + " on its " + (z.inside ? "inside" : "outside"));
                        }
                        while (!st.empty()) {
                            const std::size_t c = st.back();
                            st.pop_back();
                            for (label n : cellFaces[c])
                                if (!in[static_cast<std::size_t>(n)]) {
                                    in[static_cast<std::size_t>(n)] = 1;
                                    st.push_back(static_cast<std::size_t>(n));
                                }
                        }
                        std::size_t nIn = 0;
                        for (char v : in) nIn += v != 0;
                        if (nIn == in.size())
                            throw std::runtime_error("zone " + z.cellZone + ": the open surface " + z.faceZone +
                                                     " and the walls do not close off " +
                                                     (z.hasPoint ? "insidePoint's side" : "one side"));
                    }
                } else if (z.hasPoint) {
                    const D3 x = toCube(z.point);
                    bool inBox = true;
                    for (int k = 0; k < 3; ++k) inBox = inBox && x[k] >= lo[k] && x[k] <= hi[k];
                    zoneInside = false;
                    if (inBox) {
                        std::vector<double> ts;
                        std::vector<int> hz;
                        std::vector<std::pair<double, int>> sh;
                        const double run = hi[0] - x[0] + 1e-3 * ext;
                        const D3 far{hi[0] + 1e-3 * ext, x[1] + 0.0618 * run, x[2] + 0.0382 * run};
                        segmentCrossings(zg, zt, x, far, ts, hz, sh);
                        zoneInside = ts.size() % 2 == 1;
                    }
                    std::cout << "Zone " << z.cellZone << ": insidePoint is " << (zoneInside ? "inside" : "outside")
                              << " the surface\n";
                }
                // The joined faces, for the count of faces off the surface.
                std::vector<char> joinedFace(static_cast<std::size_t>(mesh.nInternalFaces()), 0);
                for (const auto& [f0, c0] : inSide[zi]) {
                    (void)c0;
                    const label f = faceMap[static_cast<std::size_t>(f0)];
                    if (f >= 0 && f < mesh.nInternalFaces()) joinedFace[static_cast<std::size_t>(f)] = 1;
                }
                io::Zone fz;
                fz.name = z.faceZone;
                fz.type = "faceZone";
                std::size_t off = 0, joinedInside = 0;
                if (!z.closed) {
                    // Open: the joined faces themselves, oriented along the
                    // surface normals (out of the cell the reversed copy's
                    // wall was on).
                    std::vector<std::pair<label, bool>> fl;
                    for (const auto& [f0, c0] : inSide[zi]) {
                        const label f = faceMap[static_cast<std::size_t>(f0)];
                        if (f < 0 || f >= mesh.nInternalFaces()) continue;
                        const label own = mesh.owner[static_cast<std::size_t>(f)];
                        const label c = c0 >= 0 ? cellMap[static_cast<std::size_t>(c0)] : -1;
                        const bool ownerIn = c >= 0 ? own == c : in[static_cast<std::size_t>(own)] != 0;
                        fl.emplace_back(f, !ownerIn);
                    }
                    std::sort(fl.begin(), fl.end());
                    fl.erase(std::unique(fl.begin(), fl.end(),
                                         [](const auto& x, const auto& y) { return x.first == y.first; }),
                             fl.end());
                    // With a cell zone, faces between its cells and the rest
                    // that the surface missed (where it ends on a wall, the
                    // cut can leave a cell on both sides of its end) join
                    // too, so the zone is closed off.
                    if (!z.cellZone.empty()) {
                        std::vector<char> inZone(static_cast<std::size_t>(mesh.nInternalFaces()), 0);
                        for (const auto& [f, flip] : fl) {
                            (void)flip;
                            inZone[static_cast<std::size_t>(f)] = 1;
                        }
                        const std::size_t before = fl.size();
                        for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                            if (inZone[static_cast<std::size_t>(f)]) continue;
                            const bool io = in[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] != 0;
                            const bool in2 =
                                in[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])] != 0;
                            if (io != in2) fl.emplace_back(f, !io);
                        }
                        off += fl.size() - before;
                        std::sort(fl.begin(), fl.end());
                    }
                    for (const auto& [f, flip] : fl) {
                        fz.labels.push_back(f);
                        fz.flipMap.push_back(flip);
                    }
                }
                for (label f = 0; f < mesh.nInternalFaces() && z.closed; ++f) {
                    const bool io = in[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] != 0;
                    const bool in2 = in[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])] != 0;
                    if (io == in2) {
                        joinedInside += joinedFace[static_cast<std::size_t>(f)];
                        continue;
                    }
                    fz.labels.push_back(f);
                    fz.flipMap.push_back(!io);
                    off += !joinedFace[static_cast<std::size_t>(f)];
                }
                if (!z.cellZone.empty()) {
                    io::Zone cz;
                    cz.name = z.cellZone;
                    cz.type = "cellZone";
                    for (std::size_t c = 0; c < in.size(); ++c)
                        if ((in[c] != 0) == zoneInside) cz.labels.push_back(static_cast<label>(c));
                    std::cout << "Zone " << z.cellZone << ": " << cz.labels.size() << " cells\n";
                    if (zones) zones->cellZones.push_back(std::move(cz));
                }
                std::cout << "Zone " << z.faceZone << ": " << fz.labels.size() << " faces";
                if (off || joinedInside)
                    std::cout << " (" << off << " not on the surface, " << joinedInside
                              << " surface faces between cells on one side)";
                std::cout << "\n";
                if (z.faceType != "internal") {
                    // Baffles, as snappyHexMesh makes them: each zone face
                    // becomes a face of <master> on the cell the surface
                    // normals point out of and one of <master>_slave on the
                    // other (exact copies); boundary also splits the points.
                    const auto pmI = static_cast<label>(mesh.patches.size());
                    for (const std::string& pn : {z.master, z.master + "_slave"}) {
                        Patch P;
                        P.name = pn;
                        P.type = z.masterType;
                        P.start = mesh.nFaces();
                        mesh.patches.push_back(P);
                    }
                    std::vector<std::pair<label, label>> split;
                    for (std::size_t i = 0; i < fz.labels.size(); ++i) {
                        const auto f = static_cast<std::size_t>(fz.labels[i]);
                        split.emplace_back(fz.labels[i], fz.flipMap[i] ? mesh.neighbour[f] : mesh.owner[f]);
                    }
                    const std::vector<label> o2n = splitToBaffles(mesh, split, pmI, pmI + 1);
                    for (label& f : faceMap)
                        if (f >= 0) f = o2n[static_cast<std::size_t>(f)];
                    if (zones)
                        for (io::Zone& fz0 : zones->faceZones)
                            for (label& f : fz0.labels) f = o2n[static_cast<std::size_t>(f)];
                    fz.labels.clear();
                    fz.flipMap.clear();
                    for (label p : {pmI, pmI + 1}) {
                        const Patch& P = mesh.patches[static_cast<std::size_t>(p)];
                        for (label f = P.start; f < P.start + P.size; ++f) {
                            fz.labels.push_back(f);
                            fz.flipMap.push_back(p != pmI);
                        }
                    }
                    std::cout << "Zone " << z.faceZone << ": baffles " << z.master << " and " << z.master << "_slave, "
                              << split.size() << " faces each";
                    if (z.faceType == "boundary")
                        std::cout << ", " << splitZonePoints(mesh, pmI, pmI + 1) << " points split";
                    std::cout << "\n";
                }
                if (zones) zones->faceZones.push_back(std::move(fz));
            }
            // A cell in several zones (a zone surface inside another) stays
            // in the smallest only, the inner one, as each cell has one
            // zone in snappyHexMesh.
            if (zones && zones->cellZones.size() > 1) {
                std::vector<int> owner(static_cast<std::size_t>(mesh.nCells), -1);
                std::vector<std::size_t> order(zones->cellZones.size());
                for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
                std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) {
                    return zones->cellZones[x].labels.size() < zones->cellZones[y].labels.size();
                });
                for (std::size_t i : order) {
                    io::Zone& cz = zones->cellZones[i];
                    std::vector<label> kept;
                    for (label c : cz.labels)
                        if (owner[static_cast<std::size_t>(c)] < 0) {
                            owner[static_cast<std::size_t>(c)] = static_cast<int>(i);
                            kept.push_back(c);
                        }
                    if (kept.size() != cz.labels.size())
                        std::cout << "Zone " << cz.name << ": " << cz.labels.size() - kept.size()
                                  << " cells left to the zones inside it\n";
                    cz.labels = std::move(kept);
                }
            }
        }
        // Patches left without faces go, as snappyHexMesh removes zero-sized
        // patches, so that 0/ files need no entry for them (a car floor on
        // the ground; a surface outside the domain). Coupled patches stay.
        for (std::size_t p = mesh.patches.size(); p-- > 0;) {
            const std::string& ty = mesh.patches[p].type;
            if (mesh.patches[p].size == 0 && ty.rfind("cyclic", 0) != 0 && ty != "processor")
                mesh.patches.erase(mesh.patches.begin() + static_cast<long>(p));
        }
        // Patch groups (patchInfo inGroups): the boundary file's entries
        // for every patch.
        if (zones && !patchGroups.empty()) {
            zones->patches.clear();
            for (const Patch& P : mesh.patches) {
                io::PatchInfo info;
                info.name = P.name;
                info.type = P.type;
                std::string base = P.name;
                if (base.size() > 6 && base.compare(base.size() - 6, 6, "_slave") == 0) base.resize(base.size() - 6);
                const auto g = patchGroups.find(base);
                if (g != patchGroups.end() && !g->second.empty()) {
                    info.groups = g->second;
                    std::string text = std::to_string(g->second.size()) + "(";
                    for (std::size_t i = 0; i < g->second.size(); ++i) text += (i ? " " : "") + g->second[i];
                    info.dict.setText("inGroups", text + ")");
                }
                zones->patches.push_back(std::move(info));
            }
        }
        if (cutCellsOn && skewLevels == 0) {
            const std::size_t nSkew = skewedCellCentres(mesh, 4.0).size();
            if (nSkew)
                std::cout << "Note: " << nSkew
                          << " cells next to skewed faces (often parts smaller than the cubes): "
                             "refinement { skewRefinement { levels 4; } } refines there and recuts (docs/meshing.md)\n";
        }
        return mesh;
    }
}

// Several locationsInMesh ((point name) ...): a multi-region mesh, as
// snappyHexMesh makes it for splitMeshRegions -cellZones. The surfaces
// between the regions were meshed as internal zone sheets (regionSheets,
// added by the snappyHexMeshDict reader): the cells reached from each point
// without crossing a face zone become the cell zone of that point's name,
// cells reached from no point go (their faces to kept cells joining a wall
// patch named after the sheet), the sheet face zones are replaced by one
// zone per pair of regions, <first>_to_<second> in the order of the list,
// and two points in one region are refused, as snappyHexMesh does.
static void applyLocationRegions(PolyMesh& m, io::MeshExtras& zones, const io::Dictionary& dict) {
    if (!dict.found("locationsInMesh")) return;
    std::vector<D3> locPts;
    std::vector<std::string> locNames;
    {
        std::vector<double> num;
        for (const io::Token& t : dict.lookupStream("locationsInMesh")) {
            if (t.isNumber()) num.push_back(t.number());
            if (t.isStringOrWord()) {
                if (num.size() != 3) throw std::runtime_error("locationsInMesh: expected ((x y z) name) entries");
                locPts.push_back({num[0], num[1], num[2]});
                locNames.push_back(t.text);
                num.clear();
            }
        }
        if (!num.empty() || locPts.empty())
            throw std::runtime_error("locationsInMesh: expected ((x y z) name) entries");
    }
    std::set<std::string> sheets;
    if (dict.found("regionSheets"))
        for (const io::Token& t : dict.lookupStream("regionSheets"))
            if (t.isStringOrWord()) sheets.insert(t.text);

    const auto nF = static_cast<std::size_t>(m.nFaces());
    const auto nC = static_cast<std::size_t>(m.nCells);
    const std::size_t nInt = m.neighbour.size();
    // Faces of any face zone stop the flood; sheet faces remember their sheet.
    std::vector<char> barrier(nInt, 0);
    std::vector<int> sheetOf(nF, -1);
    std::vector<std::string> sheetNames;
    for (const io::Zone& z : zones.faceZones) {
        const bool sheet = sheets.count(z.name) != 0;
        if (sheet) sheetNames.push_back(z.name);
        for (label f : z.labels) {
            if (static_cast<std::size_t>(f) < nInt) barrier[static_cast<std::size_t>(f)] = 1;
            if (sheet) sheetOf[static_cast<std::size_t>(f)] = static_cast<int>(sheetNames.size()) - 1;
        }
    }
    // Regions: cells joined across faces that are not barriers.
    std::vector<label> parent(nC);
    for (std::size_t c = 0; c < nC; ++c) parent[c] = static_cast<label>(c);
    auto find = [&](label c) {
        while (parent[static_cast<std::size_t>(c)] != c) {
            parent[static_cast<std::size_t>(c)] = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(c)])];
            c = parent[static_cast<std::size_t>(c)];
        }
        return c;
    };
    for (std::size_t f = 0; f < nInt; ++f) {
        if (barrier[f]) continue;
        const label a = find(m.owner[f]), b = find(m.neighbour[f]);
        if (a != b) parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
    }
    // Face centres and area vectors, cell centres (face-centre mean).
    std::vector<D3> fc(nF), fa(nF), cc(nC, D3{0, 0, 0});
    std::vector<int> nfc(nC, 0);
    for (std::size_t f = 0; f < nF; ++f) {
        const label* v = m.face(static_cast<label>(f));
        const label n = m.faceSize(static_cast<label>(f));
        D3 pc{0, 0, 0};
        for (label k = 0; k < n; ++k) {
            const Vec3& q = m.points[static_cast<std::size_t>(v[k])];
            pc = add(pc, D3{q.x, q.y, q.z});
        }
        pc = mul(1.0 / static_cast<double>(n), pc);
        D3 s{0, 0, 0};
        for (label k = 0; k < n; ++k) {
            const Vec3& a = m.points[static_cast<std::size_t>(v[k])];
            const Vec3& b = m.points[static_cast<std::size_t>(v[(k + 1) % n])];
            s = add(s, cross(sub(D3{a.x, a.y, a.z}, pc), sub(D3{b.x, b.y, b.z}, pc)));
        }
        fc[f] = pc;
        fa[f] = mul(0.5, s);
        for (int side = 0; side < (f < nInt ? 2 : 1); ++side) {
            const auto c = static_cast<std::size_t>(side ? m.neighbour[f] : m.owner[f]);
            cc[c] = add(cc[c], pc);
            ++nfc[c];
        }
    }
    for (std::size_t c = 0; c < nC; ++c) cc[c] = mul(1.0 / std::max(1, nfc[c]), cc[c]);
    std::vector<std::vector<label>> cellFaces(nC);
    for (std::size_t f = 0; f < nF; ++f) {
        cellFaces[static_cast<std::size_t>(m.owner[f])].push_back(static_cast<label>(f));
        if (f < nInt) cellFaces[static_cast<std::size_t>(m.neighbour[f])].push_back(static_cast<label>(f));
    }
    // The cell holding each point: of the 32 nearest centres, the first
    // with the point behind every face; else the nearest.
    std::vector<label> regionLoc(nC, -1);
    for (std::size_t i = 0; i < locPts.size(); ++i) {
        const D3 p = locPts[i];
        std::vector<std::pair<double, label>> near;
        near.reserve(nC);
        for (std::size_t c = 0; c < nC; ++c) {
            const D3 d = sub(cc[c], p);
            near.emplace_back(dot(d, d), static_cast<label>(c));
        }
        const std::size_t k = std::min<std::size_t>(32, near.size());
        std::partial_sort(near.begin(), near.begin() + static_cast<long>(k), near.end());
        label cell = near.empty() ? -1 : near[0].second;
        for (std::size_t j = 0; j < k; ++j) {
            const label c = near[j].second;
            bool inside = true;
            for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                const double sgn = m.owner[static_cast<std::size_t>(f)] == c ? 1.0 : -1.0;
                if (sgn * dot(fa[static_cast<std::size_t>(f)], sub(fc[static_cast<std::size_t>(f)], p)) < 0) {
                    inside = false;
                    break;
                }
            }
            if (inside) {
                cell = c;
                break;
            }
        }
        if (cell < 0) throw std::runtime_error("locationsInMesh: no cell for " + locNames[i]);
        const label r = find(cell);
        if (regionLoc[static_cast<std::size_t>(r)] >= 0 && std::getenv("VELA_REGION_DEBUG")) {
            std::cout << "Region debug: " << locNames[i] << " shares a region (cell " << cell << ")\n";
            continue;
        }
        if (regionLoc[static_cast<std::size_t>(r)] >= 0)
            throw std::runtime_error(
                "locationsInMesh: " + locNames[static_cast<std::size_t>(regionLoc[static_cast<std::size_t>(r)])] +
                " and " + locNames[i] + " are in the same region");
        regionLoc[static_cast<std::size_t>(r)] = static_cast<label>(i);
    }
    std::vector<int> zoneOf(nC, -1);
    for (std::size_t c = 0; c < nC; ++c)
        zoneOf[c] = static_cast<int>(regionLoc[static_cast<std::size_t>(find(static_cast<label>(c)))]);

    // Drop the cells of no region; their faces to kept cells go to a wall
    // patch named after the sheet (or wall).
    std::vector<label> renum(nC, -1);
    label nNew = 0;
    for (std::size_t c = 0; c < nC; ++c)
        if (zoneOf[c] >= 0) renum[c] = nNew++;
    std::size_t nDropped = nC - static_cast<std::size_t>(nNew);
    std::map<std::string, label> extraPatch;
    auto patchFor = [&](std::size_t f) {
        const std::string name = sheetOf[f] >= 0 ? sheetNames[static_cast<std::size_t>(sheetOf[f])] : "walls";
        for (std::size_t p = 0; p < m.patches.size(); ++p)
            if (m.patches[p].name == name) return static_cast<label>(p);
        auto it = extraPatch.find(name);
        if (it != extraPatch.end()) return it->second;
        const auto p = static_cast<label>(m.patches.size() + extraPatch.size());
        extraPatch[name] = p;
        return p;
    };
    struct F {
        std::size_t src;
        label own, nei, patch;
        bool rev;
    };
    std::vector<F> faces;
    faces.reserve(nF);
    for (std::size_t f = 0; f < nF; ++f) {
        const auto o = static_cast<std::size_t>(m.owner[f]);
        if (f < nInt) {
            const auto n = static_cast<std::size_t>(m.neighbour[f]);
            if (renum[o] < 0 && renum[n] < 0) continue;
            if (renum[o] < 0)
                faces.push_back({f, renum[n], -1, patchFor(f), true});
            else if (renum[n] < 0)
                faces.push_back({f, renum[o], -1, patchFor(f), false});
            else
                faces.push_back({f, renum[o], renum[n], -1, false});
        } else if (renum[o] >= 0) {
            faces.push_back({f, renum[o], -1, m.whichPatch(static_cast<label>(f)), false});
        }
    }
    std::stable_sort(faces.begin(), faces.end(), [](const F& a, const F& b) {
        const bool ia = a.nei >= 0, ib = b.nei >= 0;
        if (ia != ib) return ia;
        if (ia) return std::tie(a.own, a.nei) < std::tie(b.own, b.nei);
        return std::tie(a.patch, a.src) < std::tie(b.patch, b.src);
    });
    std::vector<Patch> patches = m.patches;
    std::vector<std::pair<label, std::string>> extras;
    for (const auto& [name, p] : extraPatch) extras.emplace_back(p, name);
    std::sort(extras.begin(), extras.end());
    for (const auto& [p, name] : extras) {
        (void)p;
        Patch P;
        P.name = name;
        P.type = "wall";
        patches.push_back(P);
        if (!zones.patches.empty()) {
            io::PatchInfo info;
            info.name = name;
            info.type = "wall";
            zones.patches.push_back(info);
        }
    }
    PolyMesh r;
    r.nCells = nNew;
    std::vector<label> pointNew(m.points.size(), -1), faceNew(nF, -1);
    r.faceOffsets.push_back(0);
    std::vector<label> patchSize(patches.size(), 0);
    std::vector<label> v;
    for (const F& f : faces) {
        faceNew[f.src] = static_cast<label>(r.owner.size());
        const label* x = m.face(static_cast<label>(f.src));
        v.assign(x, x + m.faceSize(static_cast<label>(f.src)));
        if (f.rev) std::reverse(v.begin(), v.end());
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
        if (f.nei >= 0)
            r.neighbour.push_back(f.nei);
        else
            ++patchSize[static_cast<std::size_t>(f.patch)];
    }
    label start = static_cast<label>(r.neighbour.size());
    for (std::size_t p = 0; p < patches.size(); ++p) {
        Patch pp = patches[p];
        pp.start = start;
        pp.size = patchSize[p];
        start += pp.size;
        r.patches.push_back(pp);
    }
    r.validate();

    // Zones: the user's own face and cell zones follow the renumbering; the
    // sheets give way to the region pairs.
    std::vector<io::Zone> fzs, czs;
    for (io::Zone& z : zones.faceZones) {
        if (sheets.count(z.name) && !std::getenv("VELA_REGION_DEBUG")) continue;
        io::Zone n = z;
        n.labels.clear();
        n.flipMap.clear();
        for (std::size_t i = 0; i < z.labels.size(); ++i) {
            const label f = faceNew[static_cast<std::size_t>(z.labels[i])];
            if (f < 0) continue;
            n.labels.push_back(f);
            if (i < z.flipMap.size()) n.flipMap.push_back(z.flipMap[i]);
        }
        fzs.push_back(std::move(n));
    }
    for (std::size_t i = 0; i < locNames.size(); ++i) {
        io::Zone z;
        z.name = locNames[i];
        z.type = "cellZone";
        for (std::size_t c = 0; c < nC; ++c)
            if (zoneOf[c] == static_cast<int>(i)) z.labels.push_back(renum[c]);
        std::cout << "Region " << z.name << ": " << z.labels.size() << " cells\n";
        czs.push_back(std::move(z));
    }
    for (io::Zone& z : zones.cellZones) {
        io::Zone n = z;
        n.labels.clear();
        for (label c : z.labels)
            if (renum[static_cast<std::size_t>(c)] >= 0) n.labels.push_back(renum[static_cast<std::size_t>(c)]);
        czs.push_back(std::move(n));
    }
    std::map<std::pair<int, int>, io::Zone> pairs;
    std::vector<int> newZone(static_cast<std::size_t>(nNew), -1);
    for (std::size_t c = 0; c < nC; ++c)
        if (renum[c] >= 0) newZone[static_cast<std::size_t>(renum[c])] = zoneOf[c];
    for (std::size_t f = 0; f < r.neighbour.size(); ++f) {
        const int a = newZone[static_cast<std::size_t>(r.owner[f])],
                  b = newZone[static_cast<std::size_t>(r.neighbour[f])];
        if (a == b) continue;
        io::Zone& z = pairs[std::minmax(a, b)];
        z.labels.push_back(static_cast<label>(f));
        z.flipMap.push_back(a != std::min(a, b));
    }
    for (auto& [ab, z] : pairs) {
        z.name = locNames[static_cast<std::size_t>(ab.first)] + "_to_" + locNames[static_cast<std::size_t>(ab.second)];
        z.type = "faceZone";
        std::cout << "Region faces " << z.name << ": " << z.labels.size() << "\n";
        fzs.push_back(std::move(z));
    }
    // Patches left without faces (the sheets' sides) go.
    for (std::size_t p = r.patches.size(); p-- > 0;) {
        const std::string& ty = r.patches[p].type;
        if (r.patches[p].size == 0 && ty.rfind("cyclic", 0) != 0 && ty != "processor") {
            r.patches.erase(r.patches.begin() + static_cast<long>(p));
            if (p < zones.patches.size()) zones.patches.erase(zones.patches.begin() + static_cast<long>(p));
        }
    }
    zones.faceZones = std::move(fzs);
    zones.cellZones = std::move(czs);
    if (nDropped) {
        D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (std::size_t c = 0; c < nC; ++c)
            if (zoneOf[c] < 0)
                for (int k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], cc[c][k]);
                    hi[k] = std::max(hi[k], cc[c][k]);
                }
        std::cout << "Regions: " << nDropped << " cells reached from no location dropped (centres between (" << lo[0]
                  << " " << lo[1] << " " << lo[2] << ") and (" << hi[0] << " " << hi[1] << " " << hi[2] << "))\n";
    }
    m = std::move(r);
}

int runPolyHexcoreMesh(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    bool fromSnappy = false;
    std::string writeDict;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        if (s == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (s == "-fromSnappy") {
            fromSnappy = true;
        } else if (s == "-writeDict" && i + 1 < args.size()) {
            writeDict = args[++i];
        } else if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << "Usage: vela polyHexcoreMesh [-case <dir>] [-fromSnappy] [-writeDict <file>]\n"
                         "VelaCFD's octree mesher (hexahedral core, cut cells at the surface, optional prism layers), "
                         "driven by system/polyHexcoreMeshDict. Writes constant/polyMesh.\n"
                         "  -fromSnappy        read system/snappyHexMeshDict (and the blockMesh background) instead;\n"
                         "                     also the default when there is no polyHexcoreMeshDict\n"
                         "  -writeDict <file>  write the dictionary translated from snappyHexMeshDict to <file>\n"
                         "                     (relative to the case) and stop, to edit it\n";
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
        const fs::path own = root / "system" / "polyHexcoreMeshDict";
        if (!writeDict.empty()) fromSnappy = true;
        if (!fromSnappy && !io::fileExists(own.string()) &&
            io::fileExists((root / "system" / "snappyHexMeshDict").string())) {
            std::cout << "No system/polyHexcoreMeshDict: reading system/snappyHexMeshDict\n";
            fromSnappy = true;
        }
        io::Dictionary dict;
        if (fromSnappy) {
            io::notices().setCaseDir(caseDir);
            const std::string text = polyHexcoreDictFromSnappy(caseDir);
            io::notices().print(std::cerr, false);
            if (!writeDict.empty()) {
                const fs::path file = fs::path(writeDict).is_absolute() ? fs::path(writeDict) : root / writeDict;
                std::ofstream os(file);
                if (!(os << text)) throw std::runtime_error("cannot write " + file.string());
                std::cout << "Wrote " << file.string() << " (translated from system/snappyHexMeshDict)\nEnd\n";
                return 0;
            }
            dict = io::parseDictionary(text, (root / "system" / "snappyHexMeshDict").string(), po);
        } else {
            dict = io::readDictionary(own.string(), po);
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::MeshExtras zones;
        PolyMesh mesh = buildPolyHexcoreMesh(caseDir, dict, nullptr, &zones);
        applyLocationRegions(mesh, zones, dict);
        if (fromSnappy) io::notices().print(std::cerr, false);
        const fs::path out = root / "constant" / "polyMesh";
        fs::create_directories(out);
        // Zones of the mesh this one replaces (blockMesh's block zones, an
        // earlier run's) no longer fit it.
        for (const char* z : {"cellZones", "faceZones", "pointZones"}) {
            std::error_code ec;
            fs::remove(out / z, ec);
            fs::remove(out / (std::string(z) + ".gz"), ec);
        }
        const io::WriteOptions wo = control.writeOptions();
        io::writePolyMesh(mesh, out.string(), wo, &zones, "constant/polyMesh");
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
