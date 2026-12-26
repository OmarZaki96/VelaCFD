// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineMesh`: OpenFOAM v1912's refineMesh (multiDirRefinement with
// cell loopers), reproduced from its observed output:
//
//  - Directions are applied one at a time, in the order normal, tan1, tan2
//    (whatever order the dictionary lists them in). Each pass splits every
//    cell of the current set in two; the set then grows by the new cells.
//  - Topological cuts (useHexTopology, or neither option): the cut is the ring
//    of the four hex edges parallel to the edge best aligned with the
//    direction, cut at their middle. The loop starts at the first cut edge met
//    walking the cell's faces (owned faces, then neighbour faces, each in
//    label order) and their edges, and leaves it through the higher-labelled
//    of its two faces.
//  - Geometric cuts (geometricCut): the plane through the OpenFOAM cell centre
//    normal to the direction, meeting edge (a, b) at
//    w = d.(c - a) / d.(b - a); the loop is sorted by angle about the
//    direction from the coordinate axis most normal to it. An edge shared by
//    several cells takes the weight of the last one visited.
//  - Cells are visited in the iteration order of the label hash set the
//    cellSet is read into (twice the set's size, rounded up to a power of
//    two); each pass appends the cells it split off, ordered by their
//    parents' iteration order in a hash set of the pass's cells sized the
//    same way.
//  - The old cell keeps the side behind the loop's normal; the added cell
//    (numbered after all cells, in cell order) takes the other side. The new
//    face is the loop, owner the old cell.
//  - New points: cut edges in edge order, internal edges joining two boundary
//    points first.
//  - Split faces: the half on the added cell's side keeps the face's label;
//    the other half is a new face. New faces are numbered in the iteration
//    order of a label hash table (sized to the cell set) filled cell by
//    cell in visiting order, each loop's faces backwards from its last.
//  - Faces are then sorted: internal faces by (owner, neighbour), boundary
//    faces by patch, then label. Zones follow their cells and faces (face
//    zone flips are not changed when a face turns round).
//  - Writes the mesh, sets/refinedCells and <time>/polyMesh/cellMap.
//
// Three directions with useHexTopology (and all cells of a 3-D mesh) go to
// hexRef8 (the HexRefinement engine, everything at level 0).
//
// OpenFOAM 13 cases go to runRefineMesh13 (zone generators, e1/e2/e3,
// OpenFOAM 13 geometry and log).
//
// A loop that conflicts with an earlier cut (an edge cut elsewhere, a face
// split along other cuts) is dropped and its cell cut again on the refined
// mesh, as OpenFOAM's refinementIterator does; the geometric looper cuts
// through points within 1e-3 of their shortest edge of the plane and snaps
// edge cuts within 0.1 of an end to it. Non-hexahedra in a hexRef8
// refinement and patchLocal coordinate systems are refused.

#include "vela/utilities/refine_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include "coupled_order13.hpp"
#include "field_files.hpp"
#include "hex_refinement_faces.hpp"
#include "mesh_cutter.hpp"
#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/hex_refinement.hpp"
#include "vela/utilities/create_zones.hpp"
#include "vela/utilities/refine_hex_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

// OpenFOAM's refineMesh printEdgeStats: every edge of the mesh sorted into
// x/y/z aligned (unit vector within 1e-3 of the axis) or other, with the
// shortest and longest of each (+-GREAT when there are none). Printed at
// the controlDict writePrecision, as Info is.
void printEdgeStats(const PolyMesh& m, int precision) {
    std::vector<std::pair<label, label>> edges;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label* v = m.face(f);
        const label n = m.faceSize(f);
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            edges.emplace_back(std::min(a, b), std::max(a, b));
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    constexpr double great = 1e15, edgeTol = 1e-3;
    long n[3] = {0, 0, 0};
    double mn[4] = {great, great, great, great}, mx[4] = {-great, -great, -great, -great};
    for (const auto& e : edges) {
        const Vec3& p0 = m.points[static_cast<std::size_t>(e.first)];
        const Vec3& p1 = m.points[static_cast<std::size_t>(e.second)];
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
    const auto old = std::cout.precision(precision);
    const long nOther = static_cast<long>(edges.size()) - n[0] - n[1] - n[2];
    std::cout << "Mesh edge statistics:\n";
    const char* names[3] = {"x", "y", "z"};
    for (int a = 0; a < 3; ++a)
        std::cout << "    " << names[a] << " aligned :  number:" << n[a] << "\tminLen:" << mn[a] << "\tmaxLen:" << mx[a]
                  << "\n";
    std::cout << "    other     :  number:" << nOther << "\tminLen:" << mn[3] << "\tmaxLen:" << mx[3] << "\n\n";
    std::cout.precision(old);
}

constexpr const char* kTool = "refineMesh";

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
D3 operator/(D3 a, double s) { return {a.x / s, a.y / s, a.z / s}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(D3 a) { return std::sqrt(dot(a, a)); }

using Edge = std::pair<label, label>;
Edge edgeOf(label a, label b) { return a < b ? Edge{a, b} : Edge{b, a}; }

// The mesh being refined, in a form that is easy to change.
struct Work {
    std::vector<D3> points;
    std::vector<std::vector<label>> faces;
    std::vector<label> owner, neighbour;           // neighbour -1 on boundary faces
    std::vector<label> patch;                      // -1 for internal faces
    std::vector<std::pair<label, bool>> faceZone;  // (zone, flip), zone -1 if none
    std::vector<label> cellZone;                   // -1 if none
    std::vector<label> cellOrigin;                 // cell of the starting mesh
    label nCells = 0;
    label nPatches = 0;
};

// Foam::HashTable<label> iteration order: power-of-two buckets indexed by the
// label, new entries at the head of their bucket, doubling once more than 80%
// full (entries moved bucket by bucket, each to the head of its new bucket).
// v1912 tables have at least 8 buckets; OpenFOAM 13's take the size asked
// for (a power of two, at least 1).
class LabelHashOrder {
public:
    explicit LabelHashOrder(std::size_t capacity, std::size_t minimum = 8)
        : buckets_(std::max<std::size_t>(std::max<std::size_t>(capacity, minimum), 1)) {}
    void insert(label k) {
        if (!seen_.insert(k).second) return;
        auto& b = buckets_[static_cast<std::size_t>(k) & (buckets_.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen_.size()) / static_cast<double>(buckets_.size()) > 0.8) {
            std::vector<std::vector<label>> nb(2 * buckets_.size());
            for (const auto& ob : buckets_)
                for (label x : ob) {
                    auto& t = nb[static_cast<std::size_t>(x) & (nb.size() - 1)];
                    t.insert(t.begin(), x);
                }
            buckets_ = std::move(nb);
        }
    }
    std::vector<label> order() const {
        std::vector<label> out;
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    std::vector<std::vector<label>> buckets_;
    std::set<label> seen_;
};

// An OpenFOAM (v1912/v2412) HashTable<label> as a model of its iteration
// order: canonical capacities (powers of two, at least 8; 0 allowed until
// the first insert, which imposes 128), new keys at the head of their
// bucket, doubling past 80% fill, a rehash moving entries bucket by bucket
// (each chain from its head) to the head of their new bucket; clear keeps
// the capacity.
class FoamLabelHash {
public:
    explicit FoamLabelHash(std::size_t initialCapacity = 0) : cap_(canonical(initialCapacity)) {
        buckets_.resize(cap_);
    }
    static std::size_t canonical(std::size_t n) {
        if (n < 1) return 0;
        std::size_t c = 8;
        while (c < n) c *= 2;
        return c;
    }
    std::size_t size() const { return size_; }
    bool insert(label k) {
        if (!seen_.insert(k).second) return false;
        if (cap_ == 0) setCapacity(128);
        auto& b = buckets_[static_cast<std::size_t>(k) & (cap_ - 1)];
        b.insert(b.begin(), k);
        ++size_;
        if (0.8 * static_cast<double>(cap_) < static_cast<double>(size_)) setCapacity(2 * cap_);
        return true;
    }
    void setCapacity(std::size_t n) {  // v2412 setCapacity / v1912 resize
        n = canonical(n);
        if (n == cap_ || n == 0) return;
        std::vector<std::vector<label>> nb(n);
        for (const auto& ob : buckets_)
            for (label x : ob) {
                auto& t = nb[static_cast<std::size_t>(x) & (n - 1)];
                t.insert(t.begin(), x);
            }
        buckets_ = std::move(nb);
        cap_ = n;
    }
    void reserve(std::size_t n) {  // v2412
        if (n > size_ && 2 * n > cap_) setCapacity(2 * n);
    }
    void clear() {
        for (auto& b : buckets_) b.clear();
        seen_.clear();
        size_ = 0;
    }
    std::vector<label> order() const {
        std::vector<label> out;
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    std::size_t cap_ = 0, size_ = 0;
    std::vector<std::vector<label>> buckets_;
    std::set<label> seen_;
};

// Geometry as OpenFOAM 13 computes it (set by the OpenFOAM 13 driver).
bool gGeometry13 = false;

// OpenFOAM's face centre and area vector (v1912: triangles weighted by
// their area magnitude; OpenFOAM 13: by their area projected on the face
// normal).
void faceCentreArea(const std::vector<D3>& p, const std::vector<label>& f, D3& centre, D3& area) {
    const std::size_t n = f.size();
    if (n != 3 && gGeometry13) {
        D3 avg;
        for (label v : f) avg = avg + p[static_cast<std::size_t>(v)];
        avg = avg / static_cast<double>(n);
        D3 sumA;
        for (std::size_t k = 0; k < n; ++k) {
            const D3& a = p[static_cast<std::size_t>(f[k])];
            const D3& b = p[static_cast<std::size_t>(f[(k + 1) % n])];
            sumA = sumA + cross(b - a, avg - a);
        }
        const double ms = mag(sumA);
        const D3 hat = ms > 0 ? sumA / ms : D3{};
        double sumAn = 0;
        D3 sumAnc;
        for (std::size_t k = 0; k < n; ++k) {
            const D3& a = p[static_cast<std::size_t>(f[k])];
            const D3& b = p[static_cast<std::size_t>(f[(k + 1) % n])];
            const double an = dot(cross(b - a, avg - a), hat);
            sumAn += an;
            sumAnc = sumAnc + an * (a + b + avg);
        }
        area = 0.5 * sumA;
        centre = sumAn > 1e-300 ? (1.0 / 3.0) * sumAnc / sumAn : avg;
        return;
    }
    if (n == 3) {
        const D3 &a = p[static_cast<std::size_t>(f[0])], &b = p[static_cast<std::size_t>(f[1])],
                 &c = p[static_cast<std::size_t>(f[2])];
        centre = (1.0 / 3.0) * (a + b + c);
        area = 0.5 * cross(b - a, c - a);
        return;
    }
    D3 est = p[static_cast<std::size_t>(f[0])];
    for (std::size_t k = 1; k < n; ++k) est = est + p[static_cast<std::size_t>(f[k])];
    est = est / static_cast<double>(n);
    D3 sumN, sumAc;
    double sumA = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const D3& a = p[static_cast<std::size_t>(f[k])];
        const D3& b = p[static_cast<std::size_t>(f[(k + 1) % n])];
        const D3 c = a + b + est;
        const D3 nt = cross(b - a, est - a);
        const double m = mag(nt);
        sumN = sumN + nt;
        sumA += m;
        sumAc = sumAc + m * c;
    }
    if (sumA < 1e-150) {
        centre = est;
        area = D3{};
    } else {
        centre = ((1.0 / 3.0) * sumAc) / sumA;
        area = 0.5 * sumN;
    }
}

// OpenFOAM's cell centre of cell c whose faces (owned faces first, then
// neighbour faces, each ascending) are `cf`.
D3 cellCentre(const Work& m, label c, const std::vector<label>& cf) {
    std::vector<D3> fc(cf.size()), fa(cf.size());
    for (std::size_t i = 0; i < cf.size(); ++i)
        faceCentreArea(m.points, m.faces[static_cast<std::size_t>(cf[i])], fc[i], fa[i]);
    D3 est;
    for (const D3& x : fc) est = est + x;
    est = est / static_cast<double>(cf.size());
    D3 cen;
    double vol = 0;
    for (std::size_t i = 0; i < cf.size(); ++i) {
        const double pv =
            m.owner[static_cast<std::size_t>(cf[i])] == c ? dot(fa[i], fc[i] - est) : dot(fa[i], est - fc[i]);
        cen = cen + pv * (0.75 * fc[i] + 0.25 * est);
        vol += pv;
    }
    if (std::abs(vol) <= 1e-300) return est;
    return cen / vol;
}

struct Loop {
    std::vector<Edge> edges;     // cut edges in loop order
    std::vector<label> crossed;  // crossed[i]: face between edges[i] and edges[i+1]
};

// Thrown by refinePass when a cutting plane passes near a vertex: the pass
// then goes through the cell cutter, which cuts through vertices too.
struct NeedsVertexCuts {};

// One refinement pass in direction d. Returns new -> old cell (within the
// pass) and fills `added` with the added cells.
void refinePass(Work& m, const std::vector<label>& set, const std::vector<label>& visit, const std::vector<D3>& dirOf,
                bool geometric, std::vector<label>& addedCells, bool of13 = false) {
    const label nC = m.nCells;
    const label nF = static_cast<label>(m.faces.size());
    const label nP0 = static_cast<label>(m.points.size());
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nC));
    for (label f = 0; f < nF; ++f)
        cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
    for (label f = 0; f < nF; ++f)
        if (m.neighbour[static_cast<std::size_t>(f)] >= 0)
            cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    auto faceEdges = [&](label f) {
        const auto& v = m.faces[static_cast<std::size_t>(f)];
        std::vector<Edge> e;
        for (std::size_t i = 0; i < v.size(); ++i) e.push_back(edgeOf(v[i], v[(i + 1) % v.size()]));
        return e;
    };

    // Shortest mesh edge at each point (geomCellLooper's point tolerance).
    std::vector<double> minLen(static_cast<std::size_t>(nP0), 1e300);
    for (label f = 0; f < nF; ++f)
        for (const Edge& e : faceEdges(f)) {
            const double l = mag(m.points[static_cast<std::size_t>(e.second)] - m.points[static_cast<std::size_t>(e.first)]);
            for (label v : {e.first, e.second})
                minLen[static_cast<std::size_t>(v)] = std::min(minLen[static_cast<std::size_t>(v)], l);
        }
    auto minEdgeLen = [&](label v) { return minLen[static_cast<std::size_t>(v)]; };

    std::map<label, Loop> loops;
    std::set<label> rejected;  // cells whose loop OpenFOAM's validLoop rejects
    std::map<Edge, double> weight;
    std::map<label, std::vector<std::pair<Edge, double>>> cellWeights;
    for (label c : set) {
        // refineCell: the cell's direction (one for all, or per cell),
        // divided by its magnitude.
        D3 d = dirOf.size() == 1 ? dirOf[0] : dirOf[static_cast<std::size_t>(c)];
        {
            const double md = mag(d);
            if (md < 1e-15)
                throw std::runtime_error("refineMesh: cell " + std::to_string(c) + ": zero refinement direction");
            d = D3{d.x / md, d.y / md, d.z / md};
        }
        const auto& cf = cellFaces[static_cast<std::size_t>(c)];
        // Edges of the cell and their faces (in cell face order).
        std::map<Edge, std::vector<label>> edgeFaces;
        std::set<label> cellPoints;
        for (label f : cf) {
            for (const Edge& e : faceEdges(f)) edgeFaces[e].push_back(f);
            for (label v : m.faces[static_cast<std::size_t>(f)]) cellPoints.insert(v);
        }
        for (const auto& [e, fs] : edgeFaces)
            if (fs.size() != 2) io::refuse(kTool, "cell " + std::to_string(c) + " is not closed");
        Loop L;
        // hexCellLooper cuts other shapes as geomCellLooper does.
        bool hex = cf.size() == 6 && cellPoints.size() == 8 && edgeFaces.size() == 12;
        for (label f : cf) hex = hex && m.faces[static_cast<std::size_t>(f)].size() == 4;
        if (!geometric && hex) {
            // The three rings of parallel edges.
            auto opposite = [&](const Edge& e, label f) {
                const auto& q = m.faces[static_cast<std::size_t>(f)];
                for (std::size_t i = 0; i < 4; ++i)
                    if (edgeOf(q[i], q[(i + 1) % 4]) == e) return edgeOf(q[(i + 2) % 4], q[(i + 3) % 4]);
                throw std::logic_error("refineMesh: edge not in face");
            };
            auto ring = [&](const Edge& e0) {
                std::vector<Edge> g{e0};
                for (;;) {
                    const Edge cur = g.back();
                    bool more = false;
                    for (label f : edgeFaces[cur]) {
                        const Edge o = opposite(cur, f);
                        if (std::find(g.begin(), g.end(), o) == g.end()) {
                            g.push_back(o);
                            more = true;
                            break;
                        }
                    }
                    if (!more) return g;
                }
            };
            // Best aligned edge (first of equals), and the best of the
            // other rings to refuse near ties.
            Edge best{-1, -1};
            double bestCos = -1;
            for (label f : cf)
                for (const Edge& e : faceEdges(f)) {
                    const D3 v =
                        m.points[static_cast<std::size_t>(e.second)] - m.points[static_cast<std::size_t>(e.first)];
                    const double cs = std::abs(dot(v, d)) / mag(v);
                    if (cs > bestCos) {
                        bestCos = cs;
                        best = e;
                    }
                }
            const std::vector<Edge> cut = ring(best);
            for (const auto& [e, fs] : edgeFaces) {
                if (std::find(cut.begin(), cut.end(), e) != cut.end()) continue;
                const D3 v = m.points[static_cast<std::size_t>(e.second)] - m.points[static_cast<std::size_t>(e.first)];
                if (std::abs(dot(v, d)) / mag(v) > bestCos - 1e-9)
                    io::refuse(kTool, "cell " + std::to_string(c) +
                                          ": two edge directions align equally with the refinement direction");
            }
            std::set<Edge> cutSet(cut.begin(), cut.end());
            Edge e0{-1, -1};
            label F = -1;
            for (label f : cf) {
                for (const Edge& e : faceEdges(f))
                    if (cutSet.count(e)) {
                        e0 = e;
                        F = f;
                        break;
                    }
                if (F >= 0) break;
            }
            const auto& ef0 = edgeFaces[e0];
            const label G = ef0[0] == F ? ef0[1] : ef0[0];
            label prev = G > F ? F : G;
            Edge e = e0;
            L.edges.push_back(e0);
            for (;;) {
                const auto& ef = edgeFaces[e];
                const label g = ef[0] == prev ? ef[1] : ef[0];
                L.crossed.push_back(g);
                Edge next{-1, -1};
                for (const Edge& x : faceEdges(g))
                    if (cutSet.count(x) && x != e) next = x;
                if (next == e0) break;
                L.edges.push_back(next);
                e = next;
                prev = g;
            }
            for (const Edge& x : L.edges) cellWeights[c].emplace_back(x, 0.5);
        } else {
            // geomCellLooper: the plane through the cell centre normal to
            // the direction. A point closer to the plane than 1e-3 of its
            // shortest edge is cut itself; an edge the plane crosses is cut,
            // snapped to its end point when within 0.1 of it.
            const D3 cc = cellCentre(m, c, cf);
            std::map<label, double> sd;
            for (label v : cellPoints) sd[v] = dot(m.points[static_cast<std::size_t>(v)] - cc, d);
            std::vector<Edge> lc;
            std::vector<double> lw;
            std::set<label> checked;
            auto addVertex = [&](label v) {
                if (std::find(lc.begin(), lc.end(), Edge{v, v}) != lc.end()) return;
                lc.push_back(Edge{v, v});
                lw.push_back(-1);
            };
            for (const auto& [e, fs] : edgeFaces) {
                bool used = false;
                for (label v : {e.first, e.second})
                    if (checked.insert(v).second && std::abs(sd[v]) < 1e-3 * minEdgeLen(v)) {
                        addVertex(v);
                        used = true;
                    }
                if (used) continue;
                const D3 &pa = m.points[static_cast<std::size_t>(e.first)],
                         &pb = m.points[static_cast<std::size_t>(e.second)];
                const double den = dot(pb - pa, d);
                if (den == 0) continue;
                const double w = dot(cc - pa, d) / den;
                if (!(w > -1e-3 && w < 1 + 1e-3)) continue;
                if (w < 0.1)
                    addVertex(e.first);
                else if (w > 0.9)
                    addVertex(e.second);
                else {
                    lc.push_back(e);
                    lw.push_back(w);
                }
            }
            if (lc.size() <= 2) continue;  // no cut: the cell stays as it is
            std::vector<D3> lp(lc.size());
            D3 ctr;
            for (std::size_t i = 0; i < lc.size(); ++i) {
                const Edge& e = lc[i];
                lp[i] = e.first == e.second ? m.points[static_cast<std::size_t>(e.first)]
                                            : lw[i] * m.points[static_cast<std::size_t>(e.second)] +
                                                  (1.0 - lw[i]) * m.points[static_cast<std::size_t>(e.first)];
                ctr = ctr + lp[i];
            }
            ctr = ctr / static_cast<double>(lc.size());
            // Base: x, or y when the direction is within acos(0.8) of x,
            // then z likewise.
            D3 base{1, 0, 0};
            double nc = dot(d, base);
            if (std::abs(nc) > 0.8) {
                base = D3{0, 1, 0};
                nc = dot(d, base);
                if (std::abs(nc) > 0.8) {
                    base = D3{0, 0, 1};
                    nc = dot(d, base);
                }
            }
            D3 e0v = base - nc * d;
            e0v = e0v / (mag(e0v) + 1e-300);
            const D3 e1v = cross(d, e0v);
            std::vector<std::pair<double, std::size_t>> byAngle;
            for (std::size_t i = 0; i < lc.size(); ++i) {
                D3 t = lp[i] - ctr;
                t = t / mag(t);
                const double cs = dot(t, e0v), sn = dot(t, e1v);
                const double a = sn < -1e-15 ? (3.0 + cs) * 1.57079632679489661923 : (1.0 - cs) * 1.57079632679489661923;
                byAngle.emplace_back(a, i);
            }
            std::stable_sort(byAngle.begin(), byAngle.end(),
                             [](const auto& a, const auto& b) { return a.first < b.first; });
            std::vector<Edge> ordered;
            std::vector<double> ow;
            for (const auto& [a, i] : byAngle) {
                ordered.push_back(lc[i]);
                ow.push_back(lw[i]);
            }
            // An edge cut whose two neighbours in the loop are its end
            // points says nothing more: dropped.
            {
                const std::size_t n = ordered.size();
                std::vector<char> drop(n, 0);
                for (std::size_t i = 0; i < n; ++i) {
                    const Edge& e = ordered[i];
                    if (e.first == e.second) continue;
                    const Edge& pv = ordered[(i + n - 1) % n];
                    const Edge& nx = ordered[(i + 1) % n];
                    if (pv.first == pv.second && nx.first == nx.second &&
                        ((pv.first == e.first && nx.first == e.second) || (pv.first == e.second && nx.first == e.first)))
                        drop[i] = 1;
                }
                std::vector<Edge> fo;
                std::vector<double> fw;
                for (std::size_t i = 0; i < n; ++i)
                    if (!drop[i]) {
                        fo.push_back(ordered[i]);
                        fw.push_back(ow[i]);
                    }
                ordered = std::move(fo);
                ow = std::move(fw);
            }
            for (std::size_t i = 0; i < ordered.size(); ++i) {
                L.edges.push_back(ordered[i]);
                if (ordered[i].first != ordered[i].second) cellWeights[c].emplace_back(ordered[i], ow[i]);
            }
            // The face each step of the loop crosses: -1 when the step runs
            // along an existing edge (two cut points joined by an edge, or an
            // edge cut and one of its end points).
            auto onFace = [&](const Edge& x, label f) {
                const auto& q = m.faces[static_cast<std::size_t>(f)];
                if (x.first == x.second) return std::find(q.begin(), q.end(), x.first) != q.end();
                const auto fe = faceEdges(f);
                return std::find(fe.begin(), fe.end(), x) != fe.end();
            };
            bool bad = false;
            for (std::size_t i = 0; i < L.edges.size(); ++i) {
                const Edge& a = L.edges[i];
                const Edge& b = L.edges[(i + 1) % L.edges.size()];
                const bool va = a.first == a.second, vb = b.first == b.second;
                bool alongEdge = false;
                if (va && vb) alongEdge = edgeFaces.count(edgeOf(a.first, b.first)) > 0;
                if (va && !vb) alongEdge = b.first == a.first || b.second == a.first;
                if (!va && vb) alongEdge = a.first == b.first || a.second == b.first;
                if (alongEdge) {
                    L.crossed.push_back(-1);
                    continue;
                }
                label common = -1;
                for (label f : cf)
                    if (onFace(a, f) && onFace(b, f)) {
                        common = f;
                        break;
                    }
                if (common < 0) bad = true;
                L.crossed.push_back(common);
            }
            std::set<label> distinct;
            std::size_t nCross = 0;
            for (label f : L.crossed)
                if (f >= 0) {
                    distinct.insert(f);
                    ++nCross;
                }
            if (bad || distinct.size() != nCross) {
                cellWeights.erase(c);
                rejected.insert(c);  // OpenFOAM's validLoop rejects such a loop
                continue;
            }
            // A loop lying on one face of the cell is rejected too.
            for (label f : cf) {
                bool all = true;
                for (const Edge& x : L.edges) all = all && onFace(x, f);
                if (all) bad = true;
            }
            if (bad) {
                cellWeights.erase(c);
                rejected.insert(c);
                continue;
            }
        }
        loops[c] = std::move(L);
    }

    // Loops are accepted in OpenFOAM's visiting order (cellCuts::
    // setFromCellCutter). A loop is dropped, and its cell left uncut, when
    // it cuts an already cut edge more than snapTol (0.1) times the edge
    // length (sic: a weight against a length) away from the earlier cut
    // (validEdgeLoop), or crosses an already split face along other edges
    // (validLoop). Otherwise the last cut of an edge sets its weight.
    {
        std::map<label, std::pair<Edge, Edge>> faceSplit;
        // OpenFOAM 13 warns about every rejected loop (v1912 is silent).
        auto warn = [&](label c) {
            if (!of13) {
                // ESI: the header on stderr, the rest on stdout.
                std::cerr << "--> FOAM Warning : \n";
                std::cout << "    From void Foam::cellCuts::setFromCellCutter(const Foam::cellLooper&, const "
                             "Foam::List<Foam::refineCell>&)\n    in file meshCut/cellCuts/cellCuts.C at line "
                          << (io::esiVersion() >= 2412 ? "2435" : "2431") << "\n    Found loop on cell " << c
                          << " that resulted in an unexpected bad cut.\n    Suggestions:\n      - Turn on the debug "
                             "switch for 'cellCuts' to get geometry files that identify this cell.\n      - Also keep "
                             "in mind to check the defined reference directions, as these are most likely the origin "
                             "of the problem.\n\n"
                          << std::flush;
                return;
            }
            std::cout << "--> FOAM Warning : \n"
                         "    From function void Foam::cellCuts::setFromCellCutter(const Foam::cellLooper&, const "
                         "Foam::List<Foam::refineCell>&)\n"
                         "    in file meshCut/cellCuts/cellCuts.C at line 2393\n"
                         "    Found loop on cell "
                      << c
                      << " that resulted in an unexpected bad cut.\n"
                         "    Suggestions:\n"
                         "      - Turn on the debug switch for 'cellCuts' to get geometry files that identify this "
                         "cell.\n"
                         "      - Also keep in mind to check the defined reference directions, as these are most "
                         "likely the origin of the problem.\n\n"
                      << std::flush;
        };
        for (label c : visit) {
            if (rejected.count(c)) {
                warn(c);
                continue;
            }
            auto lit = loops.find(c);
            if (lit == loops.end()) continue;
            const Loop& L = lit->second;
            const auto& cw = cellWeights[c];
            bool ok = true;
            for (const auto& [e, w] : cw) {
                auto jt = weight.find(e);
                if (jt == weight.end()) continue;
                const D3 v = m.points[static_cast<std::size_t>(e.second)] - m.points[static_cast<std::size_t>(e.first)];
                if (std::abs(w - jt->second) > 0.1 * mag(v)) ok = false;
            }
            for (std::size_t i = 0; ok && i < L.crossed.size(); ++i) {
                if (L.crossed[i] < 0) continue;
                const Edge a = L.edges[i], b = L.edges[(i + 1) % L.edges.size()];
                auto ft = faceSplit.find(L.crossed[i]);
                if (ft != faceSplit.end() && !(ft->second == std::make_pair(a, b) || ft->second == std::make_pair(b, a)))
                    ok = false;
            }
            if (!ok) {
                warn(c);
                loops.erase(lit);
                continue;
            }
            for (const auto& [e, w] : cw) weight[e] = w;
            for (std::size_t i = 0; i < L.crossed.size(); ++i)
                if (L.crossed[i] >= 0)
                    faceSplit.emplace(L.crossed[i], std::make_pair(L.edges[i], L.edges[(i + 1) % L.edges.size()]));
        }
    }

    // Every crossed face must be cut by exactly the two edges its loop
    // crosses it through.
    std::map<label, label> crossedBy;  // face -> first cell crossing it
    for (const auto& [c, L] : loops)
        for (std::size_t i = 0; i < L.crossed.size(); ++i) {
            const label f = L.crossed[i];
            if (f < 0) continue;
            const Edge a = L.edges[i], b = L.edges[(i + 1) % L.edges.size()];
            std::set<Edge> cutHere, expect;
            for (const Edge& e : faceEdges(f))
                if (weight.count(e)) cutHere.insert(e);
            for (const Edge& e : {a, b})
                if (e.first != e.second) expect.insert(e);
            if (!std::includes(cutHere.begin(), cutHere.end(), expect.begin(), expect.end()))
                io::refuse(kTool, "face " + std::to_string(f) + " is cut inconsistently by its cells' loops");
            crossedBy.emplace(f, c);
        }

    // New points.
    std::vector<char> bPoint(static_cast<std::size_t>(nP0), 0);
    std::set<Edge> bEdges;
    for (label f = 0; f < nF; ++f) {
        if (m.neighbour[static_cast<std::size_t>(f)] >= 0) continue;
        for (label v : m.faces[static_cast<std::size_t>(f)]) bPoint[static_cast<std::size_t>(v)] = 1;
        for (const Edge& e : faceEdges(f)) bEdges.insert(e);
    }
    std::vector<Edge> cutEdges;
    for (const auto& [e, w] : weight) cutEdges.push_back(e);
    std::stable_sort(cutEdges.begin(), cutEdges.end(), [&](const Edge& a, const Edge& b) {
        auto cat = [&](const Edge& e) {
            return bEdges.count(e) == 0 && bPoint[static_cast<std::size_t>(e.first)] &&
                           bPoint[static_cast<std::size_t>(e.second)]
                       ? 0
                       : 1;
        };
        return std::make_tuple(cat(a), a) < std::make_tuple(cat(b), b);
    });
    std::map<Edge, label> newPoint;
    for (const Edge& e : cutEdges) {
        const double w = weight[e];
        newPoint[e] = static_cast<label>(m.points.size());
        m.points.push_back(w * m.points[static_cast<std::size_t>(e.second)] +
                           (1.0 - w) * m.points[static_cast<std::size_t>(e.first)]);
    }

    // Cuts through existing points keep them.
    std::map<label, std::set<label>> loopVerts;  // cell -> the points of its loop
    for (const auto& [c, L] : loops)
        for (const Edge& e : L.edges) {
            if (e.first == e.second) newPoint[e] = e.first;
            loopVerts[c].insert(newPoint.at(e));
        }

    // Added cells and the side of each cut cell's points.
    std::map<label, label> child;
    for (const auto& [c, L] : loops) child[c] = nC + static_cast<label>(child.size());
    std::map<label, std::pair<D3, D3>> plane;  // cell -> (loop centre, loop normal)
    for (const auto& [c, L] : loops) {
        std::vector<D3> lp;
        for (const Edge& e : L.edges) lp.push_back(m.points[static_cast<std::size_t>(newPoint[e])]);
        D3 ctr, n;
        for (const D3& x : lp) ctr = ctr + x;
        ctr = ctr / static_cast<double>(lp.size());
        for (std::size_t i = 0; i < lp.size(); ++i) n = n + cross(lp[i], lp[(i + 1) % lp.size()]);
        plane[c] = {ctr, n};
    }
    auto cellFor = [&](label c, const std::vector<label>& verts) -> label {
        auto it = plane.find(c);
        if (it == plane.end()) return c;
        int side = -1;
        const auto lv = loopVerts.find(c);
        // The side of a face's points off the cell's own loop (points of
        // other cells' cuts included).
        for (label v : verts) {
            if (lv != loopVerts.end() && lv->second.count(v)) continue;
            const int s = dot(m.points[static_cast<std::size_t>(v)] - it->second.first, it->second.second) > 0 ? 1 : 0;
            if (side >= 0 && s != side) throw std::logic_error("refineMesh: face straddles a cut");
            side = s;
        }
        return side == 1 ? child[c] : c;
    };

    struct NF {
        std::vector<label> verts;
        label owner, neighbour;  // neighbour -1 on boundary
        label source;            // face of the pass's mesh, -1 for new internal faces
    };
    auto extended = [&](label f) {
        const auto& q = m.faces[static_cast<std::size_t>(f)];
        std::vector<label> out;
        for (std::size_t i = 0; i < q.size(); ++i) {
            out.push_back(q[i]);
            auto it = newPoint.find(edgeOf(q[i], q[(i + 1) % q.size()]));
            if (it != newPoint.end()) out.push_back(it->second);
        }
        return out;
    };
    auto place = [&](std::vector<label> verts, label f) {
        const label o = m.owner[static_cast<std::size_t>(f)], n = m.neighbour[static_cast<std::size_t>(f)];
        NF r;
        r.verts = std::move(verts);
        r.source = f;
        r.neighbour = -1;
        r.owner = cellFor(o, r.verts);
        if (n >= 0) {
            r.neighbour = cellFor(n, r.verts);
            if (r.owner > r.neighbour) {
                std::reverse(r.verts.begin() + 1, r.verts.end());
                std::swap(r.owner, r.neighbour);
            }
        }
        return r;
    };

    // The split faces go into a label hash table sized to the cell set.
    std::size_t hashCap = 1;
    while (hashCap < set.size()) hashCap *= 2;
    LabelHashOrder hash(hashCap, of13 ? 1 : 8);
    for (label c : visit) {
        auto lit = loops.find(c);
        if (lit == loops.end()) continue;
        if (of13) {
            // OpenFOAM 13 copies each loop's faces from a map sized to the
            // loop (filled in loop order).
            std::size_t cap = 1;
            while (cap < lit->second.edges.size()) cap *= 2;
            LabelHashOrder local(cap, 1);
            for (label f : lit->second.crossed)
                if (f >= 0) local.insert(f);
            for (label f : local.order()) hash.insert(f);
        } else {
            for (auto it = lit->second.crossed.rbegin(); it != lit->second.crossed.rend(); ++it)
                if (*it >= 0) hash.insert(*it);
        }
    }
    // The insertion above follows the visiting order and walks each loop
    // backwards from its last face (v1912), as OpenFOAM fills the table.
    std::vector<NF> result(static_cast<std::size_t>(nF));
    std::vector<char> done(static_cast<std::size_t>(nF), 0);
    std::vector<NF> addedFaces;
    for (label f : hash.order()) {
        done[static_cast<std::size_t>(f)] = 1;
        const std::vector<label> x = extended(f);
        const label rc = crossedBy.at(f);
        const Loop& L = loops.at(rc);
        std::set<label> loopPts;
        for (const Edge& e : L.edges) loopPts.insert(newPoint[e]);
        std::vector<std::size_t> cp;
        for (std::size_t i = 0; i < x.size(); ++i)
            if (loopPts.count(x[i])) cp.push_back(i);
        if (cp.size() != 2) throw std::logic_error("refineMesh: split face without two cut points");
        const std::vector<label> h1(x.begin() + static_cast<long>(cp[0]), x.begin() + static_cast<long>(cp[1]) + 1);
        std::vector<label> h2(x.begin() + static_cast<long>(cp[1]), x.end());
        h2.insert(h2.end(), x.begin(), x.begin() + static_cast<long>(cp[0]) + 1);
        const label o = m.owner[static_cast<std::size_t>(f)];
        const label ref = loops.count(o) ? o : m.neighbour[static_cast<std::size_t>(f)];
        const bool h1New = cellFor(ref, h1) == child[ref];
        result[static_cast<std::size_t>(f)] = place(h1New ? h1 : h2, f);
        addedFaces.push_back(place(h1New ? h2 : h1, f));
    }
    for (label f = 0; f < nF; ++f)
        if (!done[static_cast<std::size_t>(f)]) result[static_cast<std::size_t>(f)] = place(extended(f), f);
    std::vector<NF> all = std::move(result);
    all.insert(all.end(), addedFaces.begin(), addedFaces.end());
    for (const auto& [c, L] : loops) {
        NF r;
        for (const Edge& e : L.edges) r.verts.push_back(newPoint[e]);
        r.owner = c;
        r.neighbour = child[c];
        r.source = -1;
        all.push_back(std::move(r));
    }

    // Order: internal faces by (owner, neighbour), boundary faces by patch.
    std::vector<std::size_t> order(all.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    auto patchOf = [&](const NF& r) { return r.neighbour >= 0 ? -1 : m.patch[static_cast<std::size_t>(r.source)]; };
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        const NF &ra = all[a], &rb = all[b];
        const bool ia = ra.neighbour >= 0, ib = rb.neighbour >= 0;
        if (ia != ib) return ia;
        if (ia) return std::tie(ra.owner, ra.neighbour) < std::tie(rb.owner, rb.neighbour);
        return patchOf(ra) < patchOf(rb);
    });
    Work out;
    out.points = std::move(m.points);
    out.nPatches = m.nPatches;
    out.nCells = nC + static_cast<label>(loops.size());
    for (std::size_t k : order) {
        const NF& r = all[k];
        out.faces.push_back(r.verts);
        out.owner.push_back(r.owner);
        out.neighbour.push_back(r.neighbour);
        out.patch.push_back(patchOf(r));
        out.faceZone.push_back(r.source >= 0 ? m.faceZone[static_cast<std::size_t>(r.source)]
                                             : std::pair<label, bool>{-1, false});
    }
    out.cellZone = m.cellZone;
    out.cellOrigin = m.cellOrigin;
    for (const auto& [c, ch] : child) {
        out.cellZone.push_back(m.cellZone[static_cast<std::size_t>(c)]);
        out.cellOrigin.push_back(m.cellOrigin[static_cast<std::size_t>(c)]);
    }
    // One entry per cell of the set: its added cell, or -1 when its loop
    // was dropped.
    addedCells.clear();
    for (label c : set) {
        auto it = child.find(c);
        addedCells.push_back(it == child.end() ? -1 : it->second);
    }
    m = std::move(out);
}

// The same pass through cellCuts and meshCutter as cutter:: ports them
// (geomCellLooper loops through vertices near the plane, snapped within
// 0.1 of an edge), iterated as refinementIterator does: the cells cut in
// visiting order, a loop that does not fit the ones before it dropped
// with OpenFOAM's warning and the cell tried again on the refined mesh;
// the faces ordered as refinePass does. `record` gets each iteration's cut
// cells (ascending). Every cell of the set must end up cut.
void refinePassCutter(Work& m, const std::vector<label>& set, const std::vector<label>& visit,
                      const std::vector<D3>& dirOf, bool geometric, std::vector<label>& addedCells,
                      const std::function<void(const std::vector<label>&)>& record) {
    std::map<label, label> child;
    std::vector<label> cur = visit;
    while (true) {
        const label nC = m.nCells;
        const label nF = static_cast<label>(m.faces.size());
        PolyMesh pm;
        pm.nCells = nC;
        for (const D3& p : m.points)
            pm.points.emplace_back(static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z));
        pm.faceOffsets.push_back(0);
        label nInternal = 0;
        for (label f = 0; f < nF; ++f) {
            const auto& v = m.faces[static_cast<std::size_t>(f)];
            pm.faceVertices.insert(pm.faceVertices.end(), v.begin(), v.end());
            pm.faceOffsets.push_back(static_cast<label>(pm.faceVertices.size()));
            pm.owner.push_back(m.owner[static_cast<std::size_t>(f)]);
            if (m.neighbour[static_cast<std::size_t>(f)] >= 0) {
                if (nInternal != f) throw std::logic_error("refineMesh: internal faces not first");
                pm.neighbour.push_back(m.neighbour[static_cast<std::size_t>(f)]);
                ++nInternal;
            }
        }
        for (label p = 0; p < m.nPatches; ++p) {
            Patch pt;
            pt.name = "patch" + std::to_string(p);
            pt.type = "patch";
            pt.start = pm.patches.empty() ? nInternal : pm.patches.back().start + pm.patches.back().size;
            pt.size = 0;
            for (label f = nInternal; f < nF; ++f)
                if (m.patch[static_cast<std::size_t>(f)] == p) {
                    if (pt.size == 0) pt.start = f;
                    if (f != pt.start + pt.size) throw std::logic_error("refineMesh: patch faces not contiguous");
                    ++pt.size;
                }
            pm.patches.push_back(pt);
        }
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nC));
        for (label f = 0; f < nF; ++f)
            cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < nF; ++f)
            if (m.neighbour[static_cast<std::size_t>(f)] >= 0)
                cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        std::vector<Vec3> cc(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c) {
            const D3 x = cellCentre(m, c, cellFaces[static_cast<std::size_t>(c)]);
            cc[static_cast<std::size_t>(c)] =
                Vec3(static_cast<scalar>(x.x), static_cast<scalar>(x.y), static_cast<scalar>(x.z));
        }
        std::vector<Vec3> dirs;
        for (label c : cur) {
            D3 d = dirOf.size() == 1 ? dirOf[0] : dirOf[static_cast<std::size_t>(c)];
            const double md = mag(d);
            if (md < 1e-15)
                throw std::runtime_error("refineMesh: cell " + std::to_string(c) + ": zero refinement direction");
            d = D3{d.x / md, d.y / md, d.z / md};
            dirs.emplace_back(static_cast<scalar>(d.x), static_cast<scalar>(d.y), static_cast<scalar>(d.z));
        }
        cutter::CutResult r;
        try {
            r = cutter::cutCellsDirs(pm, cc, cur, dirs, geometric, true);
        } catch (const std::runtime_error& e) {
            io::refuse(kTool, std::string("a cut OpenFOAM would not make: ") + e.what());
        }
        for (label c : r.badCells) {
            std::cerr << "--> FOAM Warning : \n";
            std::cout << "    From void Foam::cellCuts::setFromCellCutter(const Foam::cellLooper&, const "
                         "Foam::List<Foam::refineCell>&)\n    in file meshCut/cellCuts/cellCuts.C at line "
                      << (io::esiVersion() >= 2412 ? "2435" : "2431") << "\n    Found loop on cell " << c
                      << " that resulted in an unexpected bad cut.\n    Suggestions:\n      - Turn on the debug "
                         "switch for 'cellCuts' to get geometry files that identify this cell.\n      - Also keep "
                         "in mind to check the defined reference directions, as these are most likely the origin "
                         "of the problem.\n\n";
        }
        if (!r.badCells.empty() && io::esiVersion() < 2412)
            io::refuse(kTool, "loops dropped as bad cuts in the v1912 dialect (line numbers not checked)");
        if (r.addedCellMaster.empty()) break;
        for (const Vec3& p : r.newPoints) m.points.push_back(D3{double(p.x), double(p.y), double(p.z)});
        std::vector<std::size_t> order(r.faces.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        for (auto& f : r.faces)
            if (f.nei >= 0 && f.own > f.nei) {
                std::reverse(f.v.begin() + 1, f.v.end());
                std::swap(f.own, f.nei);
            }
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            const auto &ra = r.faces[a], &rb = r.faces[b];
            const bool ia = ra.nei >= 0, ib = rb.nei >= 0;
            if (ia != ib) return ia;
            if (ia) return std::tie(ra.own, ra.nei) < std::tie(rb.own, rb.nei);
            return ra.patch < rb.patch;
        });
        Work out;
        out.points = std::move(m.points);
        out.nPatches = m.nPatches;
        out.nCells = nC + static_cast<label>(r.addedCellMaster.size());
        for (std::size_t k : order) {
            const auto& f = r.faces[k];
            out.faces.push_back(f.v);
            out.owner.push_back(f.own);
            out.neighbour.push_back(f.nei);
            out.patch.push_back(f.nei >= 0 ? -1 : f.patch);
            out.faceZone.push_back(f.master >= 0 ? m.faceZone[static_cast<std::size_t>(f.master)]
                                                 : std::pair<label, bool>{-1, false});
        }
        out.cellZone = m.cellZone;
        out.cellOrigin = m.cellOrigin;
        std::set<label> cutNow;
        for (std::size_t i = 0; i < r.addedCellMaster.size(); ++i) {
            const label c = r.addedCellMaster[i];
            out.cellZone.push_back(m.cellZone[static_cast<std::size_t>(c)]);
            out.cellOrigin.push_back(m.cellOrigin[static_cast<std::size_t>(c)]);
            child[c] = nC + static_cast<label>(i);
            cutNow.insert(c);
        }
        m = std::move(out);
        record(r.addedCellMaster);
        // refinementIterator: the cells left, compacted as v2412 does it (a
        // cell left at the position the compaction has reached is lost).
        std::vector<label> next;
        for (std::size_t refI = 0; refI < cur.size(); ++refI)
            if (!cutNow.count(cur[refI]) && next.size() != refI) next.push_back(cur[refI]);
        const std::size_t oldRef = cur.size();
        cur = std::move(next);
        if (cur.empty() || cur.size() == oldRef) break;
    }
    if (child.size() != set.size()) io::refuse(kTool, "cells the cuts leave unrefined (OpenFOAM stops refining them)");
    addedCells.clear();
    for (const auto& [c, ch] : child) addedCells.push_back(ch);
}

// OpenFOAM's multiDirRefinement::refineHex8 (useHexTopology with three
// directions, or all cells of a 3-D mesh): every cell of the set is split
// into 8 by hexRef8, which starts from level 0 everywhere. `cells` (the
// set) becomes the refinedCells list in OpenFOAM's hash order; `out` the
// refined mesh and `cellMap` new -> old cell.
void refineHex8(const PolyMesh& mesh, io::MeshExtras& zones, std::vector<label>& cells, PolyMesh& out,
                std::vector<label>& cellMap) {
    // A mesh refined before has faces with hanging points; OpenFOAM takes
    // every cell and point as level 0, so its cells with such faces are
    // simply not hexahedra.
    auto hex = std::make_unique<HexRefinement>(mesh, true);
    hex->setOneShot(true);  // no fields are mapped, nothing is unrefined
    std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
    for (label c : cells) {
        // OpenFOAM cuts the other cells with the cell loopers in the listed
        // directions.
        if (hex->isProtected(c)) io::refuse(kTool, "cells that are not hexahedra in a hexRef8 refinement");
        flags[static_cast<std::size_t>(c)] = 1;
    }
    hex->consistentRefinement(flags);
    std::size_t nFlag = 0;
    for (char f : flags) nFlag += f ? 1 : 0;
    if (nFlag != cells.size()) io::refuse(kTool, "a hexRef8 refinement that breaks the 2:1 rule");
    std::vector<label> refine = cells;
    std::sort(refine.begin(), refine.end());
    if (!refine.empty()) {
        HexRefinementMap map;
        {
            const MeshGeometry g = computeGeometry(hex->mesh());
            map = hex->refine(refine, g.cellCentres, g.faceCentres);
        }
        // The engine's lookups are not needed any more.
        out = hex->takeMesh();
        hex.reset();
        orderHexRefinementFaces(mesh, std::vector<label>(static_cast<std::size_t>(mesh.nPoints()), 0),
                                std::vector<label>(static_cast<std::size_t>(mesh.nCells), 0), refine, out);
        cellMap = map.cellMap;
        // Zones: cells follow their parent, faces the face they are a part
        // of (flip kept); the faces inside refined cells and the new points
        // belong to none.
        std::vector<label> oldCellZone(static_cast<std::size_t>(mesh.nCells), -1);
        for (std::size_t z = 0; z < zones.cellZones.size(); ++z)
            for (label c : zones.cellZones[z].labels) oldCellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
        for (io::Zone& z : zones.cellZones) z.labels.clear();
        for (label c = 0; c < out.nCells; ++c) {
            const label z = oldCellZone[static_cast<std::size_t>(cellMap[static_cast<std::size_t>(c)])];
            if (z >= 0) zones.cellZones[static_cast<std::size_t>(z)].labels.push_back(c);
        }
        std::vector<std::pair<label, bool>> oldFaceZone(static_cast<std::size_t>(mesh.nFaces()), {-1, false});
        for (std::size_t z = 0; z < zones.faceZones.size(); ++z) {
            const io::Zone& fz = zones.faceZones[z];
            for (std::size_t i = 0; i < fz.labels.size(); ++i)
                oldFaceZone[static_cast<std::size_t>(fz.labels[i])] = {static_cast<label>(z),
                                                                       i < fz.flipMap.size() && fz.flipMap[i]};
        }
        for (io::Zone& z : zones.faceZones) {
            z.labels.clear();
            z.flipMap.clear();
        }
        for (label f = 0; f < out.nFaces(); ++f) {
            if (map.faceKind[static_cast<std::size_t>(f)] != HexRefinementMap::FaceKind::copy) continue;
            const auto [z, flip] = oldFaceZone[static_cast<std::size_t>(map.faceMap[static_cast<std::size_t>(f)])];
            if (z < 0) continue;
            zones.faceZones[static_cast<std::size_t>(z)].labels.push_back(f);
            zones.faceZones[static_cast<std::size_t>(z)].flipMap.push_back(flip);
        }
        for (io::Zone& z : zones.pointZones) std::sort(z.labels.begin(), z.labels.end());
    } else {
        out = mesh;
        cellMap.resize(static_cast<std::size_t>(mesh.nCells));
        for (label c = 0; c < mesh.nCells; ++c) cellMap[static_cast<std::size_t>(c)] = c;
    }
    // refinedCells: per old cell (ascending) its 8 cells (ascending), into
    // a hash set sized to the original set.
    std::vector<std::vector<label>> added(static_cast<std::size_t>(mesh.nCells));
    for (label c = 0; c < static_cast<label>(cellMap.size()); ++c) {
        const label o = cellMap[static_cast<std::size_t>(c)];
        if (flags[static_cast<std::size_t>(o)]) added[static_cast<std::size_t>(o)].push_back(c);
    }
    std::size_t cap = 1;
    while (cap < cells.size()) cap *= 2;
    LabelHashOrder h(cap);
    for (const auto& a : added)
        for (label c : a) h.insert(c);
    cells = h.order();
}

// multiDirRefinement of `cells` (sorted) on `mesh` with points `pts`:
// one pass per direction (or direction field); `cells` comes back as the
// refined cells in OpenFOAM's hash order, `out`/`ox` the refined mesh and
// zones, `cellMapOut` new cell -> old cell, `outPts` (when given) the
// points in double precision.
void refineMultiDir(const PolyMesh& mesh, const std::vector<D3>& pts, const io::MeshExtras& extras, io::MeshExtras& ox,
                    std::vector<label>& cells, std::vector<std::vector<D3>>& fieldDirs, const std::vector<D3>& dirs,
                    bool geometric, PolyMesh& out, std::vector<label>& cellMapOut, std::vector<D3>* outPts,
                    const std::vector<label>* firstVisit = nullptr, std::size_t hashMinimum = 8) {
    Work w;
    w.points = pts;
    w.nCells = mesh.nCells;
    w.nPatches = static_cast<label>(mesh.patches.size());
    for (label f = 0; f < mesh.nFaces(); ++f) {
        w.faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        w.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
        w.neighbour.push_back(f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1);
        w.patch.push_back(mesh.whichPatch(f));
    }
    w.faceZone.assign(w.faces.size(), {-1, false});
    for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
        const io::Zone& fz = extras.faceZones[z];
        for (std::size_t i = 0; i < fz.labels.size(); ++i)
            w.faceZone[static_cast<std::size_t>(fz.labels[i])] = {static_cast<label>(z),
                                                                  i < fz.flipMap.size() && fz.flipMap[i]};
    }
    w.cellZone.assign(static_cast<std::size_t>(w.nCells), -1);
    for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
        for (label c : extras.cellZones[z].labels) w.cellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
    for (label c = 0; c < w.nCells; ++c) w.cellOrigin.push_back(c);

    // The refined cells, listed as OpenFOAM keeps them: each pass
    // follows every cell by the cell split off it.
    std::vector<label> listed = cells;
    // v1912/v2412 (exact): meshCutter's addedCells map (kept from pass to
    // pass: cleared, then v2412 reserve / v1912 resize to the loops; the
    // cut cells inserted in label order; copied by updateMesh into a table
    // of its size), refinementIterator's split map (twice the pass's cells,
    // filled from it), whose order appends the new cells to the cell list
    // (the next pass's order) and to each original cell's added cells.
    const bool exactOrder = hashMinimum >= 8;
    const bool esiReserve = !io::foundationDialect() && io::esiVersion() >= 2412;
    FoamLabelHash cutterAdded;
    std::map<label, std::vector<label>> addedOf;  // original cell -> [itself, added...]
    std::map<label, label> rootOf;                // added cell -> its original cell
    // OpenFOAM cuts the cells in the iteration order of the label hash
    // set the cellSet is read into (sized to twice the set); each pass
    // appends the cells it split off in its parents' order in a hash set
    // of the pass's cells sized the same way.
    std::vector<label> visit;
    const std::size_t originalSize = cells.size();
    std::size_t cap0 = 1;
    while (cap0 < cells.size()) cap0 *= 2;
    if (firstVisit) {
        visit = *firstVisit;
    } else {
        LabelHashOrder h(2 * cap0, hashMinimum);
        for (label c : cells) h.insert(c);
        visit = h.order();
    }
    for (std::size_t di = 0; di < (fieldDirs.empty() ? dirs.size() : fieldDirs.size()); ++di) {
        // refinementIterator: cells whose loop was rejected are tried again
        // on the refined mesh, in the same order, until none is left or an
        // iteration cuts nothing. (OpenFOAM's packing of the cells left
        // never keeps the first of them.)
        // The cells each refinementIterator iteration cut (ascending).
        std::vector<std::vector<label>> iterations;
        std::map<label, label> childOf;
        {
            std::vector<label> cur = visit;
            while (!cur.empty()) {
                std::vector<label> set = cur, added;
                std::sort(set.begin(), set.end());
                std::vector<D3> dirOf = fieldDirs.empty() ? std::vector<D3>{dirs[di]} : fieldDirs[di];
                if (!fieldDirs.empty()) dirOf.resize(static_cast<std::size_t>(w.nCells));
                refinePass(w, set, cur, dirOf, geometric, added, hashMinimum < 8);
                std::size_t nCut = 0;
                std::vector<label> cutNow;
                for (std::size_t i = 0; i < set.size(); ++i)
                    if (added[i] >= 0) {
                        childOf[set[i]] = added[i];
                        cutNow.push_back(set[i]);
                        ++nCut;
                    }
                if (nCut == 0) break;
                iterations.push_back(std::move(cutNow));
                std::vector<label> left;
                for (std::size_t i = 1; i < cur.size(); ++i)
                    if (!childOf.count(cur[i])) left.push_back(cur[i]);
                if (left.size() == cur.size()) break;
                cur = std::move(left);
            }
        }
        // Added cells take their parent's directions (all fields).
        for (auto& fd : fieldDirs) {
            fd.resize(static_cast<std::size_t>(w.nCells));
            for (const auto& [par, ch] : childOf) fd[static_cast<std::size_t>(ch)] = fd[static_cast<std::size_t>(par)];
        }
        std::vector<label> next;
        for (label c : listed) {
            next.push_back(c);
            if (childOf.count(c)) next.push_back(childOf.at(c));
        }
        const std::size_t nVisit = visit.size();
        if (exactOrder) {
            FoamLabelHash splitMap(2 * nVisit);
            for (const auto& cut : iterations) {
                cutterAdded.clear();
                if (esiReserve)
                    cutterAdded.reserve(cut.size());
                else
                    cutterAdded.setCapacity(cut.size());
                for (label par : cut) cutterAdded.insert(par);
                FoamLabelHash updated(cutterAdded.size());
                for (label c : cutterAdded.order()) updated.insert(c);
                cutterAdded = updated;
                for (label c : cutterAdded.order()) splitMap.insert(c);
            }
            for (label par : splitMap.order()) {
                const label ch = childOf.at(par);
                visit.push_back(ch);
                const auto rt = rootOf.find(par);
                const label root = rt == rootOf.end() ? par : rt->second;
                rootOf[ch] = root;
                auto& lst = addedOf[root];
                if (lst.empty()) lst.push_back(root);
                lst.push_back(ch);
            }
        } else {
            std::size_t cap = 1;
            while (cap < nVisit) cap *= 2;
            LabelHashOrder h(2 * cap, hashMinimum);
            for (label c : visit) h.insert(c);
            for (label c : h.order())
                if (childOf.count(c)) visit.push_back(childOf.at(c));
        }
        listed = std::move(next);
        for (const auto& [par, ch] : childOf) cells.push_back(ch);
        std::sort(cells.begin(), cells.end());
    }
    // Written in the iteration order of OpenFOAM's label hash set, sized
    // to the original cell set.
    if (exactOrder) {
        // refineMesh: a cellSet sized to the original set, each original
        // cell's added cells inserted in cell order.
        FoamLabelHash h(originalSize);
        for (const auto& [root, lst] : addedOf)
            for (label c : lst) h.insert(c);
        cells = h.order();
    } else {
        LabelHashOrder h(cap0, hashMinimum);
        for (label c : listed) h.insert(c);
        cells = h.order();
    }

    // The output mesh.
    out.nCells = w.nCells;
    for (const D3& p : w.points)
        out.points.push_back(Vec3{static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z)});
    out.faceOffsets.push_back(0);
    label nInt = 0;
    for (std::size_t f = 0; f < w.faces.size(); ++f) {
        out.faceVertices.insert(out.faceVertices.end(), w.faces[f].begin(), w.faces[f].end());
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(w.owner[f]);
        if (w.neighbour[f] >= 0) {
            out.neighbour.push_back(w.neighbour[f]);
            ++nInt;
        }
    }
    out.patches = mesh.patches;
    {
        label start = nInt;
        for (std::size_t p = 0; p < out.patches.size(); ++p) {
            label n = 0;
            for (std::size_t f = static_cast<std::size_t>(nInt); f < w.faces.size(); ++f)
                if (w.patch[f] == static_cast<label>(p)) ++n;
            out.patches[p].start = start;
            out.patches[p].size = n;
            start += n;
        }
    }
    for (std::size_t z = 0; z < ox.cellZones.size(); ++z) {
        ox.cellZones[z].labels.clear();
        for (label c = 0; c < w.nCells; ++c)
            if (w.cellZone[static_cast<std::size_t>(c)] == static_cast<label>(z)) ox.cellZones[z].labels.push_back(c);
    }
    for (std::size_t z = 0; z < ox.faceZones.size(); ++z) {
        ox.faceZones[z].labels.clear();
        ox.faceZones[z].flipMap.clear();
        for (std::size_t f = 0; f < w.faces.size(); ++f)
            if (w.faceZone[f].first == static_cast<label>(z)) {
                ox.faceZones[z].labels.push_back(static_cast<label>(f));
                ox.faceZones[z].flipMap.push_back(w.faceZone[f].second);
            }
    }
    for (io::Zone& z : ox.pointZones) std::sort(z.labels.begin(), z.labels.end());
    cellMapOut = w.cellOrigin;
    if (outPts) *outPts = w.points;
}

// OpenFOAM 13's printEdgeStats: a line per direction only when it has
// edges, the maximum labelled maxLen/mayLen/mazLen.
void printEdgeStats13(const PolyMesh& m, int precision) {
    std::vector<std::pair<label, label>> edges;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label* v = m.face(f);
        const label n = m.faceSize(f);
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            edges.emplace_back(std::min(a, b), std::max(a, b));
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    // syncTools::getMasterEdges: an edge of a cyclic couple is counted on
    // one side only (here the side whose patch comes second is dropped);
    // the "other" number is all edges less the aligned ones.
    std::vector<std::pair<label, label>> slaveEdges;
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
        const Patch& p = m.patches[pi];
        if (p.type != "cyclic") continue;
        label nb = -1;
        for (std::size_t j = 0; j < m.patches.size(); ++j)
            if (m.patches[j].name == p.coupling.neighbourPatch) nb = static_cast<label>(j);
        if (nb < 0 || nb > static_cast<label>(pi)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = m.face(f);
            const label k = m.faceSize(f);
            for (label q = 0; q < k; ++q)
                slaveEdges.emplace_back(std::min(v[q], v[(q + 1) % k]), std::max(v[q], v[(q + 1) % k]));
        }
    }
    std::sort(slaveEdges.begin(), slaveEdges.end());
    slaveEdges.erase(std::unique(slaveEdges.begin(), slaveEdges.end()), slaveEdges.end());
    constexpr double edgeTol = 1e-3;
    long n[4] = {0, 0, 0, 0};
    double mn[4] = {0, 0, 0, 0}, mx[4] = {0, 0, 0, 0};
    for (const auto& e : edges) {
        if (std::binary_search(slaveEdges.begin(), slaveEdges.end(), e)) continue;
        const Vec3& p0 = m.points[static_cast<std::size_t>(e.first)];
        const Vec3& p1 = m.points[static_cast<std::size_t>(e.second)];
        double d[3] = {static_cast<double>(p1.x) - p0.x, static_cast<double>(p1.y) - p0.y,
                       static_cast<double>(p1.z) - p0.z};
        const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        for (double& c : d) c /= len;
        int k = 3;
        for (int a = 0; a < 3; ++a)
            if (std::abs(d[a]) > 1 - edgeTol) {
                k = a;
                break;
            }
        mn[k] = n[k] ? std::min(mn[k], len) : len;
        mx[k] = n[k] ? std::max(mx[k], len) : len;
        ++n[k];
    }
    const bool anyOther = n[3] > 0;
    n[3] = static_cast<long>(edges.size()) - n[0] - n[1] - n[2];
    const auto old = std::cout.precision(precision);
    std::cout << "Mesh edge statistics:\n";
    const char* names[4] = {"    x aligned :", "    y aligned :", "    z aligned :", "    other     :"};
    const char* maxNames[4] = {"maxLen", "mayLen", "mazLen", "maxLen"};
    for (int a = 0; a < 4; ++a)
        if (a < 3 ? n[a] > 0 : anyOther)
            std::cout << names[a] << "  number:" << n[a] << "\tminLen:" << mn[a] << "\t" << maxNames[a] << ":" << mx[a]
                      << "\n";
    std::cout << "\n";
    std::cout.precision(old);
}

// polyTopoChange's ordering of cyclic pairs in OpenFOAM 13
// (coupledPolyPatch::order: a walk over each owner half and its
// neighbour), applied to the boundary faces of `m`.
void orderCyclics13(PolyMesh& m, const io::MeshExtras& extras) {
    std::vector<label> perm(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) perm[static_cast<std::size_t>(f)] = f;
    std::vector<label> rotateBy(static_cast<std::size_t>(m.nFaces()), 0);
    bool any = false;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (m.patches[p].type != "cyclic") continue;
        std::size_t q = m.patches.size();
        for (std::size_t j = 0; j < m.patches.size(); ++j)
            if (m.patches[j].name == m.patches[p].coupling.neighbourPatch) q = j;
        if (q == m.patches.size())
            throw std::runtime_error("cyclic patch " + m.patches[p].name + ": no neighbourPatch");
        if (q < p) continue;
        const Patch& po = m.patches[p];
        const Patch& pn = m.patches[q];
        if (po.size != pn.size || po.size == 0) continue;
        const auto faceList = [&](const Patch& pp) {
            FaceVerts fl;
            for (label f = pp.start; f < pp.start + pp.size; ++f) fl.emplace_back(m.face(f), m.face(f) + m.faceSize(f));
            return fl;
        };
        const FaceVerts fo = faceList(po), fn = faceList(pn);
        const CyclicTransform13 tN = CyclicTransform13::fromDict(extras.patches[q].dict, false);
        std::vector<label> om, op, nm, np;
        order13(m.points, fo, fn, om, op, nm, np, &tN);
        for (label k = 0; k < po.size; ++k) {
            const std::size_t K = static_cast<std::size_t>(k);
            perm[static_cast<std::size_t>(po.start + k)] = po.start + om[K];
            rotateBy[static_cast<std::size_t>(po.start + om[K])] = op[K];
            perm[static_cast<std::size_t>(pn.start + k)] = pn.start + nm[K];
            rotateBy[static_cast<std::size_t>(pn.start + nm[K])] = np[K];
        }
        any = true;
    }
    if (!any) return;
    std::vector<label> oldOf(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) oldOf[static_cast<std::size_t>(perm[static_cast<std::size_t>(f)])] = f;
    PolyMesh re = m;
    re.faceVertices.resize(static_cast<std::size_t>(m.faceOffsets[static_cast<std::size_t>(m.nInternalFaces())]));
    re.faceOffsets.resize(static_cast<std::size_t>(m.nInternalFaces()) + 1);
    re.owner.resize(static_cast<std::size_t>(m.nInternalFaces()));
    for (label nf = m.nInternalFaces(); nf < m.nFaces(); ++nf) {
        const label f = oldOf[static_cast<std::size_t>(nf)];
        const label n = m.faceSize(f);
        const label r = rotateBy[static_cast<std::size_t>(nf)];
        for (label k = 0; k < n; ++k) re.faceVertices.push_back(m.face(f)[(k + r) % n]);
        re.faceOffsets.push_back(static_cast<label>(re.faceVertices.size()));
        re.owner.push_back(m.owner[static_cast<std::size_t>(f)]);
    }
    m = std::move(re);
}

// OpenFOAM 13's refineMesh: a cellSet, one zone (a generator or a cellZone)
// or a sequence of zone generators, each refined on the mesh the previous
// one left, with the zone's own coordinates (or the dictionary's).
int runRefineMesh13(const std::vector<std::string>& argv) {
    gGeometry13 = true;
    std::string caseDir = ".", dictArg, region;
    bool overwrite = true, deprecatedOverwrite = false, all = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictArg = argv[++i];
            } else if (s == "-noOverwrite") {
                overwrite = false;
            } else if (s == "-overwrite") {
                deprecatedOverwrite = true;
            } else if (s == "-all") {
                all = true;
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela refineMesh [-case <dir>] [-dict <file>] [-all] [-region <name>] [-noOverwrite]\n"
                             "Split cells in one or more directions, as OpenFOAM 13's refineMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela refineMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const std::string meshLoc = (fs::path("constant") / regionPath / "polyMesh").string();
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const StartTime start = startTimeOf(control, caseDir);
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / regionPath / "polyMesh" / "points", ec) ||
                fs::exists(e.path() / regionPath / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\n";
        printTimeDefaults(caseDir);
        std::cout << "Create mesh " << (region.empty() ? "" : region + " ") << "for time = " << start.name << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        // Cyclics are refined only by hexRef8 (its 2:1 rule and new faces
        // follow the couple); multiDirRefinement's cell cutter is not.
        std::string cyclicPatch;
        for (const Patch& p : mesh.patches) {
            if (p.type == "cyclic") {
                if (cyclicPatch.empty()) cyclicPatch = p.type + " patch " + p.name;
                continue;
            }
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "nonConformalCyclic" ||
                p.type == "nonConformalError" || p.type == "nonConformalProcessorCyclic")
                io::refuse(kTool, p.type + " patch " + p.name);
        }
        for (const char* f : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"})
            if (fs::exists(fs::path(pmDir) / f) || fs::exists(fs::path(pmDir) / (std::string(f) + ".gz")))
                io::refuse(kTool, std::string("refinement data (") + f + ") in the mesh");
        for (const io::Zone& z : extras.faceZones)
            if (!z.labels.empty()) io::refuse(kTool, "faceZone " + z.name + " (zone mapping not ported)");
        for (const io::Zone& z : extras.pointZones)
            if (!z.labels.empty()) io::refuse(kTool, "pointZone " + z.name + " (zone mapping not ported)");
        std::cout << "Read mesh:\n    cells:" << mesh.nCells << "\n    faces:" << mesh.nFaces()
                  << "\n    points:" << mesh.nPoints() << "\n\n";
        printEdgeStats13(mesh, control.writePrecision);
        if (deprecatedOverwrite)
            std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";

        // The working points, in double precision.
        std::vector<D3> pts;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((fs::path(pmDir) / "points").string(), &resolved), resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            const std::vector<double> xyz = lx.readScalarList(3);
            for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) pts.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
        }
        if (static_cast<label>(pts.size()) != mesh.nPoints()) throw std::runtime_error("points: unexpected size");

        // OpenFOAM 13 maps cell zones through the cell map, in which the
        // added cells have no master: a zone keeps only its cells that kept
        // their label.
        const auto keepRetainedCells = [](io::MeshExtras& ox, const std::vector<label>& cellMap, label nOld) {
            for (io::Zone& z : ox.cellZones) {
                std::vector<label> kept;
                for (label c : z.labels)
                    if (c < nOld && c < static_cast<label>(cellMap.size()) && cellMap[static_cast<std::size_t>(c)] == c)
                        kept.push_back(c);
                std::sort(kept.begin(), kept.end());
                z.labels = std::move(kept);
            }
        };
        const auto vec = [&](const D3& v) {
            std::ostringstream o;
            o.precision(control.writePrecision);
            o << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
            return o.str();
        };
        // multiDirRefinement of `cells` (in the order given) on the
        // current mesh. `refineDict` holds useHexTopology and geometricCut,
        // `coords` the coordinate system and its directions.
        // hexRef8 yes: the refined mesh's hexRef8 data, written with it.
        bool hexRef8Refine = false;
        // (one hexRef8 across the zones: levels, history and the level-0
        // edge carried from one zone's refinement to the next)
        bool hexRefined = false;
        std::vector<label> hexCellLevel, hexPointLevel;
        scalar hexLevel0Edge = 0;
        HexRefinementHistory hexHistory;
        const auto refineCells = [&](std::vector<label> cells, const io::Dictionary& refineDict,
                                     const io::Dictionary& coords, bool countLine = true) {
            const label nCells0 = mesh.nCells;
            if (hexRef8Refine) {
                // hexRef8::consistentRefinement (the set extended to keep
                // 2:1) then setRefinement; added cells keep their parent's
                // zone.
                auto hex = hexRefined ? std::make_unique<HexRefinement>(mesh, hexCellLevel, hexPointLevel)
                                      : std::make_unique<HexRefinement>(mesh);
                if (!hexRefined) hexLevel0Edge = hex->level0Edge();
                const std::vector<label> oldCellLevel = hex->cellLevel(), oldPointLevel = hex->pointLevel();
                std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                for (label c : cells) {
                    if (c < 0 || c >= mesh.nCells)
                        throw std::runtime_error("cell " + std::to_string(c) + " out of range");
                    if (hex->isProtected(c)) io::refuse(kTool, "cells that are not hexahedra in a hexRef8 refinement");
                    flags[static_cast<std::size_t>(c)] = 1;
                }
                hex->consistentRefinement(flags);
                for (label c : cells)
                    if (!flags[static_cast<std::size_t>(c)])
                        io::refuse(kTool, "2:1 refinement that reaches cells that are not hexahedra");
                // Cyclics: the new mid points of coupled edges and faces
                // are synced as hexRef8 does (syncTools, componentwise
                // max: a face side takes the max of its own and its
                // partner's moved over; an edge's second side then takes
                // the first side's value, moved back).
                std::vector<CyclicTransform13> toSide(mesh.patches.size());  // partner -> this side
                std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
                std::vector<char> onFirst(static_cast<std::size_t>(mesh.nPoints()), 0);
                bool anyCyclic = false;
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const Patch& pa = mesh.patches[pi];
                    for (label f = pa.start; f < pa.start + pa.size; ++f)
                        facePatch[static_cast<std::size_t>(f)] = static_cast<label>(pi);
                    if (pa.type != "cyclic" || pa.size == 0) continue;
                    std::size_t q = mesh.patches.size();
                    for (std::size_t j = 0; j < mesh.patches.size(); ++j)
                        if (mesh.patches[j].name == pa.coupling.neighbourPatch) q = j;
                    if (q == mesh.patches.size()) continue;
                    const CyclicTransform13 t = CyclicTransform13::fromDict(extras.patches[pi].dict, false);
                    const auto centre = [&](label f) {
                        return faceCentre13(mesh.points,
                                            std::vector<label>(mesh.face(f), mesh.face(f) + mesh.faceSize(f)));
                    };
                    const Vec3 ca = centre(pa.start), cb = centre(mesh.patches[q].start);
                    const CyclicTransform13 ti = t.inverse();
                    toSide[pi] = mag(t.transformPosition(cb) - ca) <= mag(ti.transformPosition(cb) - ca) ? t : ti;
                    anyCyclic = true;
                    if (q > pi)
                        for (label f = pa.start; f < pa.start + pa.size; ++f)
                            for (label k = 0; k < mesh.faceSize(f); ++k)
                                onFirst[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
                }
                const auto cmax = [](const Vec3& x, const Vec3& y) {
                    return Vec3{std::max(x.x, y.x), std::max(x.y, y.y), std::max(x.z, y.z)};
                };
                const auto edgePatch = [&](label p0, label p1) {
                    // a boundary face holding the edge on a cyclic patch
                    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                        const Patch& pa = mesh.patches[pi];
                        if (pa.type != "cyclic") continue;
                        for (label f = pa.start; f < pa.start + pa.size; ++f) {
                            const label* v = mesh.face(f);
                            const label n = mesh.faceSize(f);
                            for (label k = 0; k < n; ++k)
                                if ((v[k] == p0 && v[(k + 1) % n] == p1) || (v[k] == p1 && v[(k + 1) % n] == p0))
                                    return static_cast<label>(pi);
                        }
                    }
                    return label(-1);
                };
                if (anyCyclic)
                    hex->setCoupledPositionSync(
                        [&](label p0, label p1, label q0, label q1, Vec3& x, Vec3& y) {
                            const bool xFirst =
                                onFirst[static_cast<std::size_t>(p0)] && onFirst[static_cast<std::size_t>(p1)];
                            const label px = edgePatch(p0, p1), py = edgePatch(q0, q1);
                            if (px < 0 || py < 0) return;
                            Vec3& m = xFirst ? x : y;
                            Vec3& sl = xFirst ? y : x;
                            const label pm = xFirst ? px : py, ps = xFirst ? py : px;
                            m = cmax(m, toSide[static_cast<std::size_t>(pm)].transformPosition(sl));
                            sl = toSide[static_cast<std::size_t>(ps)].transformPosition(m);
                        },
                        [&](label fa, label fb, Vec3& x, Vec3& y) {
                            const label pa = facePatch[static_cast<std::size_t>(fa)];
                            const label pb = facePatch[static_cast<std::size_t>(fb)];
                            const Vec3 xb = toSide[static_cast<std::size_t>(pb)].transformPosition(x);
                            x = cmax(x, toSide[static_cast<std::size_t>(pa)].transformPosition(y));
                            y = cmax(y, xb);
                        });
                std::vector<label> refine;
                for (label c = 0; c < mesh.nCells; ++c)
                    if (flags[static_cast<std::size_t>(c)]) refine.push_back(c);
                PolyMesh out = hex->mesh();
                std::vector<label> cellMap(static_cast<std::size_t>(mesh.nCells));
                for (label c = 0; c < mesh.nCells; ++c) cellMap[static_cast<std::size_t>(c)] = c;
                if (!refine.empty()) {
                    // (the new points: OpenFOAM 13's face and cell centres)
                    const bool geo0 = foundationGeometry();
                    setFoundationGeometry(true);
                    const MeshGeometry g = computeGeometry(hex->mesh());
                    setFoundationGeometry(geo0);
                    const HexRefinementMap map = hex->refine(refine, g.cellCentres, g.faceCentres);
                    out = hex->mesh();
                    cellMap = map.cellMap;
                    const std::vector<label> mids = orderHexRefinementFaces(mesh, oldPointLevel, oldCellLevel, refine, out);
                    orderCyclics13(out, extras);
                    hexHistory.addRefinement(mesh, oldCellLevel, oldPointLevel, out, refine, mids, map.reverseCellMap);
                } else if (hexHistory.visible.empty()) {
                    hexHistory.visible.assign(static_cast<std::size_t>(mesh.nCells), -1);
                }
                hexCellLevel = hex->cellLevel();
                hexPointLevel = hex->pointLevel();
                hexRefined = true;
                std::vector<label> oldZone(static_cast<std::size_t>(mesh.nCells), -1);
                for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
                    for (label c : extras.cellZones[z].labels)
                        oldZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
                for (io::Zone& z : extras.cellZones) z.labels.clear();
                for (label c = 0; c < out.nCells; ++c) {
                    const label z = oldZone[static_cast<std::size_t>(cellMap[static_cast<std::size_t>(c)])];
                    if (z >= 0) extras.cellZones[static_cast<std::size_t>(z)].labels.push_back(c);
                }
                pts.clear();
                for (const Vec3& q : out.points) pts.push_back({q.x, q.y, q.z});
                mesh = std::move(out);
                if (countLine)
                    std::cout << "    total number of cell increased from " << nCells0 << " to " << mesh.nCells
                              << "\n\n";
                return;
            }
            const bool useHex = refineDict.getOrDefault<bool>("useHexTopology", false);
            const bool geometric = refineDict.getOrDefault<bool>("geometricCut", false);
            if (refineDict.getOrDefault<bool>("writeMesh", false)) io::refuse(kTool, "writeMesh true");
            const auto words = coords.get<std::vector<std::string>>("directions");
            std::vector<label> sorted = cells;
            std::sort(sorted.begin(), sorted.end());
            if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
                io::refuse(kTool, "a cell listed twice");
            PolyMesh out;
            io::MeshExtras ox = extras;
            std::vector<label> cellMap;
            if (useHex && words.size() == 3) {
                // Everything goes to hexRef8 (other cells are refused).
                refineHex8(mesh, ox, sorted, out, cellMap);
                pts.clear();
                for (const Vec3& p : out.points) pts.push_back({p.x, p.y, p.z});
            } else if (!cells.empty()) {
                const std::string type = coords.found("type") ? coords.get<std::string>("type")
                                                              : coords.get<std::string>("coordinateSystem");
                if (type == "fieldBased") {
                    // vectorIOFields <instance>/<name>, in the order listed.
                    std::vector<std::vector<D3>> fieldDirs;
                    for (const std::string& wn : words) {
                        const fs::path fp = root / start.name / regionPath / wn;
                        std::string resolved;
                        io::Lexer lx(io::readFileContents(fp.string(), &resolved), resolved);
                        io::FileHeader h;
                        if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
                        const std::vector<double> xyz = lx.readScalarList(3);
                        std::vector<D3> v;
                        for (std::size_t i = 0; i + 2 < xyz.size(); i += 3)
                            v.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
                        if (static_cast<label>(v.size()) != mesh.nCells)
                            io::refuse(kTool, fp.string() + ": a direction field not sized to the cells");
                        fieldDirs.push_back(std::move(v));
                    }
                    std::vector<D3> outPts;
                    refineMultiDir(mesh, pts, extras, ox, sorted, fieldDirs, {}, geometric, out, cellMap, &outPts,
                                   &cells, 1);
                    pts = std::move(outPts);
                    keepRetainedCells(ox, cellMap, nCells0);
                    mesh = std::move(out);
                    extras = std::move(ox);
                    if (countLine)
                        std::cout << "    total number of cell increased from " << nCells0 << " to " << mesh.nCells
                                  << "\n\n";
                    return;
                }
                if (type != "global") io::refuse(kTool, "coordinates type " + type);
                bool want[3] = {false, false, false};
                for (const std::string& w : words) {
                    const int k = w == "e1" ? 0 : (w == "e2" ? 1 : (w == "e3" ? 2 : -1));
                    if (k < 0) throw std::runtime_error(w + " is not in enumeration: 3(e1 e2 e3)");
                    if (want[k]) io::refuse(kTool, "direction " + w + " listed twice");
                    want[k] = true;
                }
                const io::Dictionary* gc = coords.findDict("globalCoeffs");
                const io::Dictionary& g = gc ? *gc : coords;
                const auto e1a = g.get<std::array<double, 3>>("e1");
                const auto e2a = g.get<std::array<double, 3>>("e2");
                const D3 e1{e1a[0], e1a[1], e1a[2]}, e2{e2a[0], e2a[1], e2a[2]};
                D3 e3 = cross(e1, e2);
                e3 = e3 / mag(e3);
                std::cout << "Global Coordinate system:\n     e1 : " << vec(e1) << "\n     e2 : " << vec(e2)
                          << "\n     e3 : " << vec(e3) << "\n\n";
                std::vector<D3> dirs;
                if (want[2]) dirs.push_back(e3);
                if (want[0]) dirs.push_back(e1);
                if (want[1]) dirs.push_back(e2);
                std::vector<std::vector<D3>> noFields;
                std::vector<D3> outPts;
                refineMultiDir(mesh, pts, extras, ox, sorted, noFields, dirs, geometric, out, cellMap, &outPts, &cells,
                               1);
                pts = std::move(outPts);
            } else {
                out = mesh;
                cellMap.resize(static_cast<std::size_t>(mesh.nCells));
                for (label c = 0; c < mesh.nCells; ++c) cellMap[static_cast<std::size_t>(c)] = c;
            }
            keepRetainedCells(ox, cellMap, nCells0);
            mesh = std::move(out);
            extras = std::move(ox);
            // (-all calls multiDirRefinement directly: no count line.)
            if (countLine)
                std::cout << "    total number of cell increased from " << nCells0 << " to " << mesh.nCells << "\n\n";
        };

        if (all) {
            if (!cyclicPatch.empty()) io::refuse(kTool, cyclicPatch);
            std::cout << "Refining all cells\n\n";
            std::vector<label> cells(static_cast<std::size_t>(mesh.nCells));
            for (label c = 0; c < mesh.nCells; ++c) cells[static_cast<std::size_t>(c)] = c;
            // polyMesh::geometricD from the empty patches.
            D3 sum;
            bool anyEmpty = false;
            for (const Patch& p : mesh.patches) {
                if (p.type != "empty") continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const label* v = mesh.face(f);
                    const label n = mesh.faceSize(f);
                    D3 a;
                    for (label k = 0; k < n; ++k) {
                        const Vec3& p0 = mesh.points[static_cast<std::size_t>(v[k])];
                        const Vec3& p1 = mesh.points[static_cast<std::size_t>(v[(k + 1) % n])];
                        a = a + cross(D3{p0.x, p0.y, p0.z}, D3{p1.x, p1.y, p1.z});
                    }
                    sum = sum + D3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
                    anyEmpty = true;
                }
            }
            bool emptyDir[3] = {false, false, false};
            if (anyEmpty) {
                const double m = mag(sum);
                emptyDir[0] = sum.x / m > 1e-6;
                emptyDir[1] = sum.y / m > 1e-6;
                emptyDir[2] = sum.z / m > 1e-6;
            }
            if (static_cast<int>(emptyDir[0]) + emptyDir[1] + emptyDir[2] > 1) io::refuse(kTool, "-all on a 1-D mesh");
            io::Dictionary d;
            io::ParseOptions po;
            std::string text = "coordinateSystem global; globalCoeffs { e1 (1 0 0); e2 (0 1 0); } ";
            if (!emptyDir[0] && !emptyDir[1] && !emptyDir[2]) {
                std::cout << "3D case; refining all directions\n\n";
                text += "directions (e1 e2 e3); useHexTopology true;";
            } else if (emptyDir[0]) {
                std::cout << "2D case; refining in directions y,z\n\n";
                text += "directions (e2 e3); useHexTopology false;";
            } else if (emptyDir[1]) {
                std::cout << "2D case; refining in directions x,z\n\n";
                text += "directions (e1 e3); useHexTopology false;";
            } else {
                std::cout << "2D case; refining in directions x,y\n\n";
                text += "directions (e1 e2); useHexTopology false;";
            }
            d = io::parseDictionary(text, "refineMesh -all", po);
            refineCells(cells, d, d, false);
        } else {
            // systemDict("refineMeshDict"): -dict names a file in system/
            // when it is a plain name, else a path from the case.
            std::string shown = "refineMeshDict";
            fs::path dictPath = root / "system" / regionPath / "refineMeshDict";
            if (!dictArg.empty()) {
                const fs::path given(dictArg);
                const fs::path probe = given.is_absolute() ? given : root / given;
                shown = dictArg;
                if (fs::is_directory(probe)) {
                    shown = (given / "refineMeshDict").string();
                    dictPath = probe / "refineMeshDict";
                } else {
                    dictPath = given.has_parent_path() || given.is_absolute() ? probe : root / "system" / given;
                }
            }
            std::cout << "Reading \"" << shown << "\"\n\n";
            io::ParseOptions po;
            po.caseDir = caseDir;
            const io::Dictionary d = io::readDictionary(dictPath.string(), po);
            hexRef8Refine = d.getOrDefault<bool>("hexRef8", false);
            if (!hexRef8Refine && !cyclicPatch.empty()) io::refuse(kTool, cyclicPatch);
            if (hexRef8Refine)
                std::cout << "Refining using hexRef8\n    cellLevel : min:0 max:0\n    pointLevel : min:0 max:0\n\n";
            const std::string defaults = writeOptionalEntries(caseDir) ? "system/" + shown : std::string();
            const auto coordsOf = [&](const io::Dictionary& zd) -> const io::Dictionary& {
                if (const io::Dictionary* c = zd.findDict("coordinates")) return *c;
                if (const io::Dictionary* c = d.findDict("coordinates")) return *c;
                static const io::Dictionary none;
                if (hexRef8Refine) return none;  // (hexRef8 has no directions)
                throw std::runtime_error(dictPath.string() + ": coordinates not found");
            };
            if (d.found("set")) {
                const std::string setName = d.get<std::string>("set");
                for (const auto& t : io::listTimes(caseDir))
                    if (fs::is_directory(root / t.name / "polyMesh" / "sets", ec))
                        io::refuse(kTool, "cell sets in time directory " + t.name);
                const fs::path setPath = fs::path(pmDir) / "sets" / setName;
                if (!fs::exists(setPath, ec) && !fs::exists(setPath.string() + ".gz", ec))
                    throw std::runtime_error("cannot find cellSet " + setPath.string());
                std::vector<label> cells = io::readSetLabels(setPath.string());
                for (label c : cells)
                    if (c < 0 || c >= mesh.nCells)
                        throw std::runtime_error("cellSet " + setName + ": cell " + std::to_string(c) +
                                                 " out of range");
                // cellSet::toc(): the labelHashSet read with 2*size buckets.
                std::size_t cap = 1;
                while (cap < 2 * cells.size()) cap *= 2;
                LabelHashOrder h(cap, 1);
                for (label c : cells) h.insert(c);
                const std::vector<label> toc = h.order();
                std::cout << "Refining " << toc.size() << " cells in set \"" << meshLoc << "/sets/" << setName
                          << "\"\n";
                refineCells(toc, d, coordsOf(d));
            } else if (d.found("zone")) {
                if (const io::Dictionary* zd = d.findDict("zone")) {
                    io::MeshExtras scratch = extras;
                    const GeneratedZone gz = generateZone(mesh, scratch, "zone", *zd, caseDir, "cell",
                                                          defaults.empty() ? defaults : defaults + "/zone");
                    std::cout << "Refining " << gz.cells.size() << " cells in zone zone of type " << gz.type << "\n";
                    refineCells(gz.cells, d, coordsOf(*zd));
                } else {
                    const std::string z = d.get<std::string>("zone");
                    const io::Zone* cz = nullptr;
                    for (const io::Zone& q : extras.cellZones)
                        if (q.name == z) cz = &q;
                    if (!cz) throw std::runtime_error("cannot find cellZone " + z);
                    const std::vector<label> cells = cz->labels;
                    std::cout << "Refining " << cells.size() << " cells in zone " << z << "\n";
                    refineCells(cells, d, coordsOf(d));
                }
            } else if (const io::Dictionary* zs = d.findDict("zones")) {
                for (const std::string& name : zs->keys()) {
                    const io::Dictionary* zd = zs->findDict(name);
                    if (!zd) throw std::runtime_error(dictPath.string() + ": zones/" + name + " is not a dictionary");
                    io::MeshExtras scratch = extras;
                    const GeneratedZone gz = generateZone(mesh, scratch, name, *zd, caseDir, "cell",
                                                          defaults.empty() ? defaults : defaults + "/zones/" + name);
                    std::cout << "Refining " << gz.cells.size() << " cells in zone " << name << " of type " << gz.type
                              << "\n";
                    refineCells(gz.cells, d, coordsOf(*zd));
                }
            }
        }
        printEdgeStats13(mesh, control.writePrecision);

        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = meshLoc;
        } else {
            const std::string outTime = io::timeName(start.value + control.deltaT, control);
            outDir = root / outTime / regionPath / "polyMesh";
            location = (fs::path(outTime) / regionPath / "polyMesh").string();
        }
        extras.topoChangeNote = true;
        std::cout << "Writing mesh to \"" << location << "\"\n";
        io::writePolyMesh(mesh, outDir.string(), wo, &extras, location);
        if (hexRefined) {
            // (OpenFOAM 14 writes them with the mesh, as a mesh object.)
            if (io::foundationVersion() < 14)
                std::cout << "Writing hexRef8 refinement level files to \"" << location << "\"\n";
            writeHexRefinementData(mesh, hexCellLevel, hexPointLevel, hexLevel0Edge, hexHistory, outDir.string(),
                                   location, wo, control.writePrecision, kTool);
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela refineMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace

int runRefineMesh(const std::vector<std::string>& argv) {
    if (io::foundationDialect()) return runRefineMesh13(argv);
    std::string caseDir = ".", dictPath, region;
    bool overwrite = false, all = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-all") {
                all = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela refineMesh [-case <dir>] [-dict <file>] [-all] [-region <name>] [-overwrite]\n"
                       "Split cells in one or more directions, as OpenFOAM's refineMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela refineMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        // startFrom firstTime/latestTime: that time directory; startTime:
        // the value itself, whether or not its directory exists.
        const StartTime start = startTimeOf(control, caseDir);
        const std::string startName = start.name;
        const double startValue = start.value;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / regionPath / "polyMesh" / "points", ec) ||
                fs::exists(e.path() / regionPath / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "nonConformalCyclic" || p.type == "wedge")
                io::refuse(kTool, p.type + " patch " + p.name);
        printEdgeStats(mesh, control.writePrecision);

        // The refinement: cells and directions.
        const D3 X{1, 0, 0}, Y{0, 1, 0}, Z{0, 0, 1};
        std::vector<label> cells;
        std::vector<D3> dirs;  // in the order OpenFOAM applies them
        // coordinateSystem fieldBased: per-cell directions (vectorIOFields
        // in the time directory, in the order listed).
        std::vector<std::vector<D3>> fieldDirs;
        std::vector<std::string> fieldNames;
        bool geometric = false;
        bool hexPath = false;      // OpenFOAM's hexRef8 refinement
        bool globalPrint = false;  // directions prints the global system
        D3 gNormal, gTan1, gTan2;
        fs::path dp = dictPath.empty() ? root / "system" / regionPath / "refineMeshDict" : fs::path(dictPath);
        if (!dictPath.empty() && dp.is_relative()) dp = root / dp;
        if (!all && !dictPath.empty() && !fs::exists(dp, ec)) throw std::runtime_error("cannot find " + dp.string());
        if (all || !fs::exists(dp, ec)) {
            std::cout << (all ? "" : "Refinement dictionary refineMeshDict not found\n") << "Refining all cells\n\n";
            for (label c = 0; c < mesh.nCells; ++c) cells.push_back(c);
            // The empty direction of a 2-D mesh.
            D3 sum;
            bool anyEmpty = false;
            for (const Patch& p : mesh.patches) {
                if (p.type != "empty") continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const label* v = mesh.face(f);
                    const label n = mesh.faceSize(f);
                    D3 a;
                    for (label k = 0; k < n; ++k) {
                        const Vec3& p0 = mesh.points[static_cast<std::size_t>(v[k])];
                        const Vec3& p1 = mesh.points[static_cast<std::size_t>(v[(k + 1) % n])];
                        a = a + cross(D3{p0.x, p0.y, p0.z}, D3{p1.x, p1.y, p1.z});
                    }
                    sum = sum + D3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
                    anyEmpty = true;
                }
            }
            // polyMesh::geometricD: a direction is empty when its component
            // of the normalised sum of |face area| over the empty patches
            // exceeds 1e-6 (a 1-D mesh has two).
            bool emptyDir[3] = {false, false, false};
            if (anyEmpty) {
                const double m = std::sqrt(sum.x * sum.x + sum.y * sum.y + sum.z * sum.z);
                emptyDir[0] = sum.x / m > 1e-6;
                emptyDir[1] = sum.y / m > 1e-6;
                emptyDir[2] = sum.z / m > 1e-6;
            }
            if (!emptyDir[0] && !emptyDir[1] && !emptyDir[2]) {
                std::cout << "3D case; refining all directions\n\n";
                hexPath = true;
            }
            if (!hexPath) {
                // OpenFOAM's choice (directions applied normal, tan1, tan2).
                if (emptyDir[0]) {
                    std::cout << "2D case; refining in directions y,z\n\n";
                    dirs = {Z, Y};
                } else if (emptyDir[1]) {
                    std::cout << "2D case; refining in directions x,z\n\n";
                    dirs = {Z, X};
                } else {
                    std::cout << "2D case; refining in directions x,y\n\n";
                    dirs = {X, Y};
                }
                std::cout << "Global Coordinate system:\n     normal : (0 0 1)\n     tan1   : (1 0 0)\n     tan2   : "
                             "(0 1 0)\n\n";
            }
        } else {
            io::ParseOptions po;
            po.caseDir = caseDir;
            const io::Dictionary d = io::readDictionary(dp.string(), po);
            // The bare name, or the -dict value as given (quoted: a fileName).
            if (dictPath.empty())
                std::cout << "Refining according to refineMeshDict\n\n";
            else
                std::cout << "Refining according to \"" << dictPath << "\"\n\n";
            const std::string setName = d.get<std::string>("set");
            // Three entries with hex topology go to hexRef8 before the
            // coordinate system and the words are looked at (OpenFOAM accepts
            // even "tan3" there), whatever geometricCut says.
            const auto words = d.get<std::vector<std::string>>("directions");
            const bool useHex = d.get<bool>("useHexTopology");
            if (d.getOrDefault<bool>("writeMesh", false)) io::refuse(kTool, "writeMesh true");
            hexPath = useHex && words.size() == 3;
            const std::string cs = hexPath ? std::string("global") : d.get<std::string>("coordinateSystem");
            if (cs == "fieldBased") {
                if (words.empty()) io::refuse(kTool, "coordinateSystem fieldBased without directions");
                if (!region.empty()) io::refuse(kTool, "coordinateSystem fieldBased with -region");
                fieldNames = words;
                geometric = d.get<bool>("geometricCut");
            } else if (cs != "global") {
                io::refuse(kTool, "coordinateSystem " + cs);
            }
            const io::Dictionary* gc = cs == "fieldBased" ? nullptr : d.findDict("globalCoeffs");
            if (hexPath) gc = nullptr;
            if (!gc && !hexPath && cs != "fieldBased")
                throw std::runtime_error(dp.string() + ": globalCoeffs not found");
            D3 t1{1, 0, 0}, t2{0, 1, 0};
            if (gc) {
                const auto t1a = gc->get<std::array<double, 3>>("tan1");
                const auto t2a = gc->get<std::array<double, 3>>("tan2");
                t1 = D3{t1a[0], t1a[1], t1a[2]};
                t2 = D3{t2a[0], t2a[1], t2a[2]};
            }
            // normalised(tan1 ^ tan2), as directions does.
            D3 nrm = cross(t1, t2);
            {
                const double m = std::sqrt(nrm.x * nrm.x + nrm.y * nrm.y + nrm.z * nrm.z);
                nrm = m < 1e-150 ? D3{} : D3{nrm.x / m, nrm.y / m, nrm.z / m};
            }
            globalPrint = gc && !hexPath;
            gNormal = nrm;
            gTan1 = t1;
            gTan2 = t2;
            bool hasT1 = false, hasT2 = false, hasN = false;
            for (const std::string& w : hexPath || cs == "fieldBased" ? std::vector<std::string>{} : words) {
                bool* flag = w == "tan1" ? &hasT1 : (w == "tan2" ? &hasT2 : (w == "normal" ? &hasN : nullptr));
                if (!flag) throw std::runtime_error(w + " is not in enumeration: 3(tan1 tan2 normal)");
                if (*flag) io::refuse(kTool, "direction " + w + " listed twice");
                *flag = true;
            }
            if (!hexPath) geometric = d.get<bool>("geometricCut");
            if (hasN) dirs.push_back(nrm);
            if (hasT1) dirs.push_back(t1);
            if (hasT2) dirs.push_back(t2);
            // cellSet(mesh, name) looks for polyMesh/sets from the start time
            // down to constant: a sets directory in a time directory is
            // taken from there (not done here).
            for (const auto& t : io::listTimes(caseDir))
                if (fs::is_directory(root / t.name / regionPath / "polyMesh" / "sets", ec))
                    io::refuse(kTool, "cell sets in time directory " + t.name);
            const std::string setInstance = "constant";
            const fs::path setPath = fs::path(pmDir) / "sets" / setName;
            if (!fs::exists(setPath, ec) && !fs::exists(setPath.string() + ".gz", ec))
                throw std::runtime_error("cannot find cellSet " + setPath.string());
            cells = io::readSetLabels(setPath.string());
            std::sort(cells.begin(), cells.end());
            cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
            for (label c : cells)
                if (c < 0 || c >= mesh.nCells)
                    throw std::runtime_error("cellSet " + setName + ": cell " + std::to_string(c) + " out of range");
            std::cout << "Read " << cells.size() << " cells from cellSet \"" << setInstance << "/polyMesh/sets/"
                      << setName << "\"\n\n";
            if (globalPrint && !cells.empty()) {
                const auto vec = [&](const D3& v) {
                    std::ostringstream o;
                    o.precision(control.writePrecision);
                    o << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
                    return o.str();
                };
                std::cout << "Global Coordinate system:\n     normal : " << vec(gNormal)
                          << "\n     tan1   : " << vec(gTan1) << "\n     tan2   : " << vec(gTan2) << "\n\n";
            }
            // (Read only when there are cells to refine.)
            if (!cells.empty())
                for (const std::string& wn : fieldNames) {
                    const fs::path fp = root / startName / wn;
                    std::string resolved;
                    io::Lexer lx(io::readFileContents(fp.string(), &resolved), resolved);
                    io::FileHeader h;
                    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
                    const std::vector<double> xyz = lx.readScalarList(3);
                    std::vector<D3> v;
                    for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) v.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
                    if (static_cast<label>(v.size()) != mesh.nCells)
                        io::refuse(kTool, fp.string() + ": a direction field not sized to the cells");
                    fieldDirs.push_back(std::move(v));
                }
        }

        PolyMesh out;
        io::MeshExtras ox = extras;
        std::vector<label> cellMapOut;
        if (hexPath) {
            refineHex8(mesh, ox, cells, out, cellMapOut);
        } else {
            // The working mesh, points in double precision.
            std::vector<D3> pts;
            {
                std::string resolved;
                io::Lexer lx(io::readFileContents((fs::path(pmDir) / "points").string(), &resolved), resolved);
                io::FileHeader h;
                if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
                const std::vector<double> xyz = lx.readScalarList(3);
                for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) pts.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
            }
            if (static_cast<label>(pts.size()) != mesh.nPoints()) throw std::runtime_error("points: unexpected size");
            refineMultiDir(mesh, pts, extras, ox, cells, fieldDirs, dirs, geometric, out, cellMapOut, nullptr);
        }

        const std::string outTime = overwrite ? startName : io::timeName(startValue + control.deltaT, control);
        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            outDir = root / outTime / regionPath / "polyMesh";
            location = (fs::path(outTime) / regionPath / "polyMesh").string();
        }
        io::WriteOptions mo = wo;
        mo.pointsMinPrecision = 0;
        // instance/polyMesh/sets/name (no region, relative).
        std::cout << "Writing refined cells (" << cells.size() << ") to cellSet \""
                  << (overwrite ? std::string("constant") : outTime) << "/polyMesh/sets/refinedCells\"\n\n";
        io::writePolyMesh(out, outDir.string(), mo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        {
            fs::create_directories(outDir / "sets", ec);
            io::WriteOptions so = wo;
            so.binary = false;
            std::string text = io::fileHeader("cellSet", location + "/sets", "refinedCells", wo);
            if (!io::foundationDialect() && io::esiVersion() >= 2412)
                io::appendLabelIOList(text, cells.data(), cells.size(), so);
            else
                io::appendLabelList(text, cells.data(), cells.size(), so);
            text += io::fileFooter();
            io::writeFileContents((outDir / "sets" / "refinedCells").string(), text, wo.compress);
        }
        {
            const fs::path mapDir = root / outTime / regionPath / "polyMesh";
            fs::create_directories(mapDir, ec);
            const std::string mapLocation = (fs::path(outTime) / regionPath / "polyMesh").string();
            std::cout << "Writing map from new to old cell to \"" << absolutePath(mapDir / "cellMap") << "\"\n\n";
            std::string text = io::fileHeader("labelList", mapLocation, "cellMap", wo,
                                              "From cells in mesh at " + outTime + " to cells in mesh at " + startName);
            // (v2412 writes it as a labelIOList: a blank line before the size)
            if (!io::foundationDialect() && io::esiVersion() >= 2412)
                io::appendLabelIOList(text, cellMapOut.data(), cellMapOut.size(), wo);
            else
                io::appendLabelList(text, cellMapOut.data(), cellMapOut.size(), wo);
            text += io::fileFooter();
            io::writeFileContents((mapDir / "cellMap").string(), text, wo.compress);
        }
        printEdgeStats(out, control.writePrecision);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela refineMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
