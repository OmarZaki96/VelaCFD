// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// vela delaunayMesh (docs/delaunay-mesh.md): tetrahedra filling the space
// bounded by closed surfaces. The surfaces, refined to the cell size, and
// a body-centred cubic lattice of interior points are tetrahedralised
// (exact predicates, delaunay_3d); surface triangles missing from the
// tetrahedralisation are recovered by removing the interior points that
// block them or by splitting them; tetrahedra inside an odd number of
// surfaces are kept.
#include "vela/utilities/delaunay_mesh.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "delaunay_3d.hpp"
#include "mesh_cleanup.hpp"
#include "tri_query.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

using namespace triquery;

std::uint64_t edgeKey(int a, int b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
}

// Vertex -> items incidence (compressed rows).
struct Incidence {
    std::vector<int> start, item;
    template <class Items>
    void build(std::size_t nVert, const Items& items) {
        start.assign(nVert + 1, 0);
        for (const auto& it : items)
            for (int v : it) ++start[static_cast<std::size_t>(v) + 1];
        for (std::size_t v = 0; v < nVert; ++v) start[v + 1] += start[v];
        item.assign(static_cast<std::size_t>(start[nVert]), 0);
        std::vector<int> fill(start.begin(), start.end() - 1);
        for (std::size_t i = 0; i < items.size(); ++i)
            for (int v : items[i])
                item[static_cast<std::size_t>(fill[static_cast<std::size_t>(v)]++)] = static_cast<int>(i);
    }
};

// Minimum dihedral angle (degrees) of tetrahedron (a, b, c, d).
double minDihedral(const D3& a, const D3& b, const D3& c, const D3& d) {
    const D3 p[4] = {a, b, c, d};
    // Face normals (opposite vertex i).
    D3 n[4];
    for (int i = 0; i < 4; ++i) {
        const D3& x = p[(i + 1) % 4];
        const D3& y = p[(i + 2) % 4];
        const D3& z = p[(i + 3) % 4];
        D3 m = cross(sub(y, x), sub(z, x));
        // Point away from the opposite vertex.
        if (dot(m, sub(p[i], x)) > 0) m = mul(-1, m);
        const double l = mag(m);
        n[i] = l > 0 ? mul(1 / l, m) : m;
    }
    double best = 180;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j) {
            const double cosA = std::clamp(-dot(n[i], n[j]), -1.0, 1.0);
            best = std::min(best, std::acos(cosA) * 180 / M_PI);
        }
    return best;
}

double signedVolume(const D3& a, const D3& b, const D3& c, const D3& d) {
    return dot(sub(b, a), cross(sub(c, a), sub(d, a))) / 6;
}

struct Key3Hash {
    std::size_t operator()(const std::array<int, 3>& k) const {
        std::uint64_t h = static_cast<std::uint32_t>(k[0]);
        h = h * 0x9E3779B97F4A7C15ULL ^ static_cast<std::uint32_t>(k[1]);
        h = h * 0x9E3779B97F4A7C15ULL ^ static_cast<std::uint32_t>(k[2]);
        return static_cast<std::size_t>(h ^ (h >> 29));
    }
};

// Tetrahedra (positively oriented: signedVolume > 0) with the faces between
// them; flips (two tetrahedra on a face to three on an edge, and back) swap
// a poor tetrahedron and its neighbours for ones whose smallest dihedral
// angle is larger. Faces with one tetrahedron (the boundary) never change.
class FlipMesh {
public:
    FlipMesh(std::vector<D3> X, std::vector<char> fixed, std::vector<std::array<int, 4>> tets)
        : X_(std::move(X)), fixed_(std::move(fixed)), T_(std::move(tets)) {
        alive_.assign(T_.size(), 1);
        q_.resize(T_.size());
        vt_.resize(X_.size());
        for (std::size_t t = 0; t < T_.size(); ++t) attach(static_cast<int>(t));
    }

    // Flips until no tetrahedron below `limit` degrees improves (passes at
    // most). Returns the number of flips.
    std::size_t improve(double limit, int passes) {
        std::size_t nFlips = 0;
        for (int pass = 0; pass < passes; ++pass) {
            std::size_t n = 0;
            for (std::size_t t = 0; t < T_.size(); ++t) {
                if (!alive_[t] || q_[t] >= limit) continue;
                if (tryEdges(static_cast<int>(t)) || tryFaces(static_cast<int>(t))) ++n;
            }
            nFlips += n;
            if (n == 0) break;
        }
        return nFlips;
    }

    // Moves free points of tetrahedra below `limit` degrees where that
    // raises the smallest angle of the tetrahedra around them: to the mean
    // of their neighbours, or away from the opposite face of the poor
    // tetrahedron, by steps of a quarter to a whole of the mean edge length
    // around them times 0.3. Returns the number of moves.
    std::size_t smooth(double limit) {
        std::size_t nMoves = 0;
        for (std::size_t t = 0; t < T_.size(); ++t) {
            if (!alive_[t] || q_[t] >= limit) continue;
            const auto v = T_[t];
            for (int i = 0; i < 4; ++i) {
                const int p = v[static_cast<std::size_t>(i)];
                if (fixed_[static_cast<std::size_t>(p)]) continue;
                const auto& star = vt_[static_cast<std::size_t>(p)];
                double old = 180, len = 0;
                int nLen = 0;
                D3 mean{0, 0, 0};
                for (int u : star) {
                    old = std::min(old, q_[static_cast<std::size_t>(u)]);
                    for (int w : T_[static_cast<std::size_t>(u)]) {
                        if (w == p) continue;
                        mean = triquery::add(mean, X_[static_cast<std::size_t>(w)]);
                        len += mag(sub(X_[static_cast<std::size_t>(w)], X_[static_cast<std::size_t>(p)]));
                        ++nLen;
                    }
                }
                if (nLen == 0) continue;
                mean = mul(1.0 / nLen, mean);
                len /= nLen;
                const D3 x0 = X_[static_cast<std::size_t>(p)];
                const D3& fa = X_[static_cast<std::size_t>(v[static_cast<std::size_t>((i + 1) % 4)])];
                const D3& fb = X_[static_cast<std::size_t>(v[static_cast<std::size_t>((i + 2) % 4)])];
                const D3& fc = X_[static_cast<std::size_t>(v[static_cast<std::size_t>((i + 3) % 4)])];
                D3 nrm = cross(sub(fb, fa), sub(fc, fa));
                const double ln = mag(nrm);
                if (ln > 0) nrm = mul(1 / ln, nrm);
                if (dot(nrm, sub(x0, fa)) < 0) nrm = mul(-1, nrm);
                std::vector<D3> tries{mean};
                std::vector<D3> dirs{nrm, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
                // Away from the opposite face of every poor tetrahedron
                // around the point.
                for (int u : star) {
                    if (q_[static_cast<std::size_t>(u)] >= limit) continue;
                    const auto& w = T_[static_cast<std::size_t>(u)];
                    int k = 0;
                    while (w[static_cast<std::size_t>(k)] != p) ++k;
                    const D3& ga = X_[static_cast<std::size_t>(w[static_cast<std::size_t>((k + 1) % 4)])];
                    const D3& gb = X_[static_cast<std::size_t>(w[static_cast<std::size_t>((k + 2) % 4)])];
                    const D3& gc = X_[static_cast<std::size_t>(w[static_cast<std::size_t>((k + 3) % 4)])];
                    D3 g = cross(sub(gb, ga), sub(gc, ga));
                    const double lg = mag(g);
                    if (lg <= 0) continue;
                    g = mul(1 / lg, g);
                    if (dot(g, sub(x0, ga)) < 0) g = mul(-1, g);
                    dirs.push_back(g);
                }
                for (const D3& dir : dirs)
                    for (double f : {1.0, 0.5, 0.25}) tries.push_back(triquery::add(x0, mul(0.3 * f * len, dir)));
                double bestQ = old;
                D3 bestX = x0;
                for (const D3& x : tries) {
                    X_[static_cast<std::size_t>(p)] = x;
                    double qMin = 180;
                    for (int u : star) {
                        const auto& w = T_[static_cast<std::size_t>(u)];
                        const auto& a = X_[static_cast<std::size_t>(w[0])];
                        double l = 0;
                        for (int k = 1; k < 4; ++k)
                            l = std::max(l, mag(sub(X_[static_cast<std::size_t>(w[static_cast<std::size_t>(k)])], a)));
                        if (volume(w) <= 1e-9 * l * l * l) {
                            qMin = -1;
                            break;
                        }
                        qMin = std::min(qMin, quality(w));
                        if (qMin <= bestQ) break;
                    }
                    if (qMin > bestQ + 1e-6) {
                        bestQ = qMin;
                        bestX = x;
                    }
                }
                X_[static_cast<std::size_t>(p)] = bestX;
                if (bestX != x0) {
                    ++nMoves;
                    for (int u : star) q_[static_cast<std::size_t>(u)] = quality(T_[static_cast<std::size_t>(u)]);
                }
            }
        }
        return nMoves;
    }

    const std::vector<D3>& points() const { return X_; }

    std::vector<std::array<int, 4>> tets() const {
        std::vector<std::array<int, 4>> out;
        for (std::size_t t = 0; t < T_.size(); ++t)
            if (alive_[t]) out.push_back(T_[t]);
        return out;
    }

private:
    static std::array<int, 3> key(int a, int b, int c) {
        std::array<int, 3> k{a, b, c};
        std::sort(k.begin(), k.end());
        return k;
    }
    double quality(const std::array<int, 4>& v) const {
        return minDihedral(X_[static_cast<std::size_t>(v[0])], X_[static_cast<std::size_t>(v[1])],
                           X_[static_cast<std::size_t>(v[2])], X_[static_cast<std::size_t>(v[3])]);
    }
    double volume(const std::array<int, 4>& v) const {
        return signedVolume(X_[static_cast<std::size_t>(v[0])], X_[static_cast<std::size_t>(v[1])],
                            X_[static_cast<std::size_t>(v[2])], X_[static_cast<std::size_t>(v[3])]);
    }
    // Positively oriented copy, or false when (nearly) flat.
    bool orient(std::array<int, 4>& v) const {
        const auto& a = X_[static_cast<std::size_t>(v[0])];
        double l = 0;
        for (int i = 1; i < 4; ++i) l = std::max(l, mag(sub(X_[static_cast<std::size_t>(v[i])], a)));
        double vol = volume(v);
        if (vol < 0) {
            std::swap(v[0], v[1]);
            vol = -vol;
        }
        return vol > 1e-9 * l * l * l;
    }
    void attach(int t) {
        const auto& v = T_[static_cast<std::size_t>(t)];
        q_[static_cast<std::size_t>(t)] = quality(v);
        for (int i = 0; i < 4; ++i) {
            vt_[static_cast<std::size_t>(v[static_cast<std::size_t>(i)])].push_back(t);
            auto& f =
                faces_.try_emplace(key(v[(i + 1) % 4], v[(i + 2) % 4], v[(i + 3) % 4]), std::array<int, 2>{-1, -1})
                    .first->second;
            if (f[0] < 0)
                f[0] = t;
            else
                f[1] = t;
        }
    }
    void detach(int t) {
        alive_[static_cast<std::size_t>(t)] = 0;
        const auto& v = T_[static_cast<std::size_t>(t)];
        for (int i = 0; i < 4; ++i) {
            auto& l = vt_[static_cast<std::size_t>(v[static_cast<std::size_t>(i)])];
            l.erase(std::find(l.begin(), l.end(), t));
            const auto it = faces_.find(key(v[(i + 1) % 4], v[(i + 2) % 4], v[(i + 3) % 4]));
            auto& f = it->second;
            if (f[0] == t) f[0] = f[1];
            f[1] = -1;
            if (f[0] < 0) faces_.erase(it);
        }
    }
    int add(const std::array<int, 4>& v) {
        T_.push_back(v);
        alive_.push_back(1);
        q_.push_back(0);
        attach(static_cast<int>(T_.size() - 1));
        return static_cast<int>(T_.size() - 1);
    }
    bool hasEdge(int a, int b) const {
        for (int t : vt_[static_cast<std::size_t>(a)])
            for (int w : T_[static_cast<std::size_t>(t)])
                if (w == b) return true;
        return false;
    }
    // Edge removal: the n tetrahedra around an interior edge (a, b), n from
    // 3 to 7, are swapped for 2(n - 2) tetrahedra: a triangulation of the
    // ring of their other vertices, each triangle joined to a and to b. The
    // triangulation with the best smallest angle is found by dynamic
    // programming over the ring (n = 3 is the three-to-two flip, n = 4 the
    // four-to-four flip).
    bool tryEdges(int t) {
        const auto v = T_[static_cast<std::size_t>(t)];
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j) {
                const int a = v[static_cast<std::size_t>(i)], b = v[static_cast<std::size_t>(j)];
                std::vector<int> ring;
                for (int u : vt_[static_cast<std::size_t>(a)]) {
                    const auto& w = T_[static_cast<std::size_t>(u)];
                    if (std::find(w.begin(), w.end(), b) != w.end()) ring.push_back(u);
                }
                const std::size_t n = ring.size();
                if (n < 3 || n > 7) continue;
                // The ring's other vertices in order: each tetrahedron gives
                // one ring edge; they must close into one loop.
                std::vector<std::array<int, 2>> edges;
                double old = 180, vOld = 0;
                for (int u : ring) {
                    old = std::min(old, q_[static_cast<std::size_t>(u)]);
                    vOld += volume(T_[static_cast<std::size_t>(u)]);
                    std::array<int, 2> e{-1, -1};
                    for (int w : T_[static_cast<std::size_t>(u)])
                        if (w != a && w != b) (e[0] < 0 ? e[0] : e[1]) = w;
                    edges.push_back(e);
                }
                std::vector<int> poly{edges[0][0], edges[0][1]};
                std::vector<char> used(n, 0);
                used[0] = 1;
                bool closed = false;
                for (std::size_t step = 1; step < n; ++step) {
                    bool found = false;
                    for (std::size_t k = 0; k < n && !found; ++k) {
                        if (used[k]) continue;
                        if (edges[k][0] == poly.back() || edges[k][1] == poly.back()) {
                            used[k] = 1;
                            poly.push_back(edges[k][0] == poly.back() ? edges[k][1] : edges[k][0]);
                            found = true;
                        }
                    }
                    if (!found) break;
                    if (step == n - 1) closed = poly.back() == poly.front();
                }
                if (!closed) continue;
                poly.pop_back();
                if (poly.size() != n) continue;
                // best[i][j]: best smallest angle triangulating poly i..j.
                const int N = static_cast<int>(n);
                std::vector<double> best(n * n, 180);
                std::vector<int> split(n * n, -1);
                auto at = [&](int x, int y) { return static_cast<std::size_t>(x * N + y); };
                for (int len = 2; len < N; ++len)
                    for (int x = 0; x + len < N; ++x) {
                        const int y = x + len;
                        best[at(x, y)] = -1;
                        for (int k = x + 1; k < y; ++k) {
                            std::array<int, 4> ta{poly[static_cast<std::size_t>(x)], poly[static_cast<std::size_t>(k)],
                                                  poly[static_cast<std::size_t>(y)], a};
                            std::array<int, 4> tb{poly[static_cast<std::size_t>(x)], poly[static_cast<std::size_t>(k)],
                                                  poly[static_cast<std::size_t>(y)], b};
                            if (!orient(ta) || !orient(tb)) continue;
                            const double qq = std::min({quality(ta), quality(tb), k > x + 1 ? best[at(x, k)] : 180.0,
                                                        y > k + 1 ? best[at(k, y)] : 180.0});
                            if (qq > best[at(x, y)]) {
                                best[at(x, y)] = qq;
                                split[at(x, y)] = k;
                            }
                        }
                    }
                if (best[at(0, N - 1)] <= old + 1e-6) continue;
                std::vector<std::array<int, 4>> made;
                std::vector<std::array<int, 2>> stack{{0, N - 1}};
                bool ok = true;
                while (!stack.empty() && ok) {
                    const auto [x, y] = stack.back();
                    stack.pop_back();
                    const int k = split[at(x, y)];
                    if (k < 0) {
                        ok = false;
                        break;
                    }
                    const int px = poly[static_cast<std::size_t>(x)], pk = poly[static_cast<std::size_t>(k)],
                              py = poly[static_cast<std::size_t>(y)];
                    if (faces_.count(key(px, pk, py))) ok = false;
                    // Diagonals of the ring must be new edges.
                    if (k > x + 1) {
                        if (hasEdge(px, pk)) ok = false;
                        stack.push_back({x, k});
                    }
                    if (y > k + 1) {
                        if (hasEdge(pk, py)) ok = false;
                        stack.push_back({k, y});
                    }
                    std::array<int, 4> ta{px, pk, py, a}, tb{px, pk, py, b};
                    ok = ok && orient(ta) && orient(tb);
                    made.push_back(ta);
                    made.push_back(tb);
                }
                if (!ok) continue;
                // The new tetrahedra fill the same space only if their
                // volumes add up to the old ones.
                double vNew = 0;
                for (const auto& x : made) vNew += volume(x);
                if (std::abs(vNew - vOld) > 1e-9 * vOld) continue;
                for (int u : ring) detach(u);
                for (const auto& x : made) add(x);
                return true;
            }
        return false;
    }
    // Two tetrahedra on a face to three around the edge between their apexes.
    bool tryFaces(int t) {
        const auto v = T_[static_cast<std::size_t>(t)];
        for (int i = 0; i < 4; ++i) {
            const int a = v[static_cast<std::size_t>((i + 1) % 4)], b = v[static_cast<std::size_t>((i + 2) % 4)],
                      c = v[static_cast<std::size_t>((i + 3) % 4)], d = v[static_cast<std::size_t>(i)];
            const auto it = faces_.find(key(a, b, c));
            if (it == faces_.end() || it->second[1] < 0) continue;
            const int u = it->second[0] == t ? it->second[1] : it->second[0];
            int e = -1;
            for (int w : T_[static_cast<std::size_t>(u)])
                if (w != a && w != b && w != c) e = w;
            if (e < 0 || hasEdge(d, e)) continue;
            const double old = std::min(q_[static_cast<std::size_t>(t)], q_[static_cast<std::size_t>(u)]);
            std::array<int, 4> n[3] = {{a, b, d, e}, {b, c, d, e}, {c, a, d, e}};
            bool ok = true;
            double best = 180;
            for (auto& x : n) {
                ok = ok && orient(x);
                if (ok) best = std::min(best, quality(x));
            }
            if (!ok || best <= old + 1e-6) continue;
            // Same space only if line (d, e) passes through triangle (a, b, c).
            const double vOld = volume(T_[static_cast<std::size_t>(t)]) + volume(T_[static_cast<std::size_t>(u)]);
            if (std::abs(volume(n[0]) + volume(n[1]) + volume(n[2]) - vOld) > 1e-9 * vOld) continue;
            detach(t);
            detach(u);
            for (const auto& x : n) add(x);
            return true;
        }
        return false;
    }

    std::vector<D3> X_;
    std::vector<char> fixed_;
    std::vector<std::array<int, 4>> T_;
    std::vector<char> alive_;
    std::vector<double> q_;
    std::vector<std::vector<int>> vt_;
    std::unordered_map<std::array<int, 3>, std::array<int, 2>, Key3Hash> faces_;
};

}  // namespace

int runDelaunayMesh(const std::vector<std::string>& args) {
    constexpr const char* kTool = "delaunayMesh";
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (a == "-help" || a == "-h" || a == "--help") {
            std::cout << "Usage: vela delaunayMesh [-case <dir>]\n"
                         "Tetrahedral mesh of the space inside an odd number of the closed surfaces in "
                         "constant/triSurface, from system/delaunayMeshDict (geometry, cellSize, minDihedral, grading, "
                         "refinementRegions). "
                         "See docs/delaunay-mesh.md.\n";
            return 0;
        } else {
            std::cerr << "vela delaunayMesh: unknown option " << a << " (see -help)\n";
            return 1;
        }
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        auto elapsed = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
        const fs::path root(caseDir);
        // Read before meshing, so a broken controlDict fails at once.
        const io::ControlDict control = io::readControlDict(caseDir);
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary((root / "system" / "delaunayMeshDict").string(), po);
        for (const io::Entry* e : d.entries()) {
            const std::string& k = e->keyword();
            if (k != "FoamFile" && k != "geometry" && k != "cellSize" && k != "minDihedral" && k != "grading" &&
                k != "refinementRegions" && k != "layers")
                io::refuse(kTool, "delaunayMeshDict entry " + k);
        }
        const double h = d.get<double>("cellSize");
        if (!(h > 0)) throw std::runtime_error("delaunayMeshDict: cellSize must be positive");
        const double minDihedralLimit = d.getOrDefault<double>("minDihedral", 10.0);
        const double grading = d.getOrDefault<double>("grading", 1.3);
        if (!(grading > 1)) throw std::runtime_error("delaunayMeshDict: grading must be more than 1");
        // Refinement regions: boxes and spheres with a smaller cell size
        // inside; the size grows by `grading` - 1 times the distance away
        // from them, up to cellSize.
        struct Region {
            bool sphere = false;
            D3 lo{}, hi{};
            double radius = 0, size = 0;
        };
        std::vector<Region> regions;
        if (const io::Dictionary* rd = d.findDict("refinementRegions")) {
            auto point = [&](const io::Dictionary& g, const std::string& key) {
                const std::vector<double> v = g.get<std::vector<double>>(key);
                if (v.size() != 3) throw std::runtime_error("refinementRegions: " + key + ": expected (x y z)");
                return D3{v[0], v[1], v[2]};
            };
            for (const io::Entry* e : rd->entries()) {
                if (!e->isDict())
                    throw std::runtime_error("refinementRegions: " + e->keyword() + " is not a dictionary");
                const io::Dictionary& g = e->dict();
                for (const io::Entry* ge : g.entries()) {
                    const std::string& k = ge->keyword();
                    if (k != "type" && k != "min" && k != "max" && k != "centre" && k != "radius" && k != "cellSize")
                        io::refuse(kTool, "refinementRegions " + e->keyword() + " entry " + k);
                }
                Region r;
                const std::string type = g.get<std::string>("type");
                if (type == "box") {
                    r.lo = point(g, "min");
                    r.hi = point(g, "max");
                } else if (type == "sphere") {
                    r.sphere = true;
                    r.lo = point(g, "centre");
                    r.radius = g.get<double>("radius");
                } else {
                    io::refuse(kTool, "refinementRegions type " + type + " (box and sphere are supported)");
                }
                r.size = g.get<double>("cellSize");
                if (!(r.size > 0) || r.size > h)
                    throw std::runtime_error("refinementRegions " + e->keyword() +
                                             ": cellSize must be positive and not above the cellSize");
                regions.push_back(r);
            }
        }
        // The cell size wanted at a point.
        auto sizeAt = [&](const D3& p) {
            double s = h;
            for (const Region& r : regions) {
                double dd = 0;
                if (r.sphere) {
                    dd = std::max(0.0, mag(sub(p, r.lo)) - r.radius);
                } else {
                    double q = 0;
                    for (int k = 0; k < 3; ++k) {
                        const double e = std::max({r.lo[k] - p[k], 0.0, p[k] - r.hi[k]});
                        q += e * e;
                    }
                    dd = std::sqrt(q);
                }
                s = std::min(s, r.size + (grading - 1) * dd);
            }
            return s;
        };
        double hMin = h;
        for (const Region& r : regions) hMin = std::min(hMin, r.size);
        const std::vector<std::string> files = d.get<std::vector<std::string>>("geometry");
        if (files.empty()) throw std::runtime_error("delaunayMeshDict: geometry lists no surface");
        const fs::path triDir = root / "constant" / "triSurface";

        // The surfaces: points, triangles, region (patch) of each.
        std::vector<D3> sp;
        std::vector<std::array<int, 3>> st;
        std::vector<int> sr;
        std::vector<std::string> patchNames_;
        for (const std::string& f : files) {
            const TriSurfaceData s = readTriSurface((triDir / f).string(), kTool);
            const std::vector<std::string> names = patchNames(s);
            const int p0 = static_cast<int>(sp.size()), r0 = static_cast<int>(patchNames_.size());
            const std::string stem = fs::path(f).stem().string();
            for (const std::string& n : names) patchNames_.push_back(files.size() > 1 ? stem + "_" + n : n);
            // Closed: every edge in exactly two triangles.
            std::unordered_map<std::uint64_t, int> edges;
            for (const auto& t : s.faces)
                for (int k = 0; k < 3; ++k)
                    ++edges[edgeKey(t[static_cast<std::size_t>(k)], t[static_cast<std::size_t>((k + 1) % 3)])];
            std::size_t open = 0;
            for (const auto& [e, n] : edges) open += n != 2 ? 1 : 0;
            if (open)
                throw std::runtime_error(f + ": not closed (" + std::to_string(open) +
                                         " edges not in exactly two triangles); wrap it with vela surfaceWrap first");
            for (const auto& p : s.points) sp.push_back(p);
            for (std::size_t t = 0; t < s.faces.size(); ++t) {
                st.push_back({s.faces[t][0] + p0, s.faces[t][1] + p0, s.faces[t][2] + p0});
                sr.push_back(r0 + (t < s.region.size() ? s.region[t] : 0));
            }
        }
        if (st.empty()) throw std::runtime_error("delaunayMesh: the geometry has no triangles");
        const std::size_t nInputTris = st.size();

        // Surface refinement: edges marked in `mid` are split in every
        // triangle that has them, until none is marked and none longer
        // than the cell size (longest edge first).
        std::unordered_map<std::uint64_t, int> mid;
        // Points added on the surfaces after the layers are extruded: the
        // points they lie between (an edge's two, a triangle's three).
        std::vector<std::array<int, 3>> parent(sp.size(), {-1, -1, -1});
        auto midpointOf = [&](int a, int b) {
            auto [it, isNew] = mid.emplace(edgeKey(a, b), static_cast<int>(sp.size()));
            if (isNew) {
                sp.push_back(mul(0.5, add(sp[static_cast<std::size_t>(a)], sp[static_cast<std::size_t>(b)])));
                parent.push_back({a, b, -1});
            }
            return it->second;
        };
        auto len = [&](int a, int b) {
            return mag(sub(sp[static_cast<std::size_t>(a)], sp[static_cast<std::size_t>(b)]));
        };
        auto splitMarked = [&](bool bySize) {
            for (;;) {
                if (bySize)
                    for (const auto& t : st) {
                        int k = 0;
                        for (int j = 1; j < 3; ++j)
                            if (len(t[static_cast<std::size_t>(j)], t[static_cast<std::size_t>((j + 1) % 3)]) >
                                len(t[static_cast<std::size_t>(k)], t[static_cast<std::size_t>((k + 1) % 3)]))
                                k = j;
                        const int ka = t[static_cast<std::size_t>(k)], kb = t[static_cast<std::size_t>((k + 1) % 3)];
                        if (len(ka, kb) >
                            sizeAt(mul(0.5, add(sp[static_cast<std::size_t>(ka)], sp[static_cast<std::size_t>(kb)]))) *
                                (1 + 1e-9))
                            midpointOf(t[static_cast<std::size_t>(k)], t[static_cast<std::size_t>((k + 1) % 3)]);
                    }
                std::vector<std::array<int, 3>> nt;
                std::vector<int> nr;
                nt.reserve(st.size());
                bool changed = false;
                for (std::size_t i = 0; i < st.size(); ++i) {
                    const auto& t = st[i];
                    // The longest marked edge.
                    int k = -1;
                    double best = -1;
                    for (int j = 0; j < 3; ++j) {
                        const int a = t[static_cast<std::size_t>(j)], b = t[static_cast<std::size_t>((j + 1) % 3)];
                        if (mid.count(edgeKey(a, b)) && len(a, b) > best) {
                            best = len(a, b);
                            k = j;
                        }
                    }
                    if (k < 0) {
                        nt.push_back(t);
                        nr.push_back(sr[i]);
                        continue;
                    }
                    const int a = t[static_cast<std::size_t>(k)], b = t[static_cast<std::size_t>((k + 1) % 3)],
                              c = t[static_cast<std::size_t>((k + 2) % 3)];
                    const int m = mid.at(edgeKey(a, b));
                    nt.push_back({a, m, c});
                    nt.push_back({m, b, c});
                    nr.push_back(sr[i]);
                    nr.push_back(sr[i]);
                    changed = true;
                }
                st.swap(nt);
                sr.swap(nr);
                if (!changed) break;
            }
        };
        splitMarked(true);

        // Prism layers: the surface triangles of patches listed under
        // `layers` move into the flow along smoothed point normals by the
        // layers' total thickness (less where that would come near another
        // surface, fold or step too steeply); the tetrahedra fill the space
        // beyond, and the prism columns are joined to them at the end.
        struct LayerSpec {
            int n = 0;
            double first = 0, ratio = 1.2, total = 0;
        };
        std::vector<LayerSpec> layerOf(patchNames_.size());
        bool anyLayers = false;
        if (const io::Dictionary* ld = d.findDict("layers")) {
            for (const io::Entry* e : ld->entries()) {
                if (!e->isDict()) throw std::runtime_error("layers: " + e->keyword() + " is not a dictionary");
                // A patch name, or a quoted regular expression for several.
                std::vector<std::size_t> hit;
                for (std::size_t r = 0; r < patchNames_.size(); ++r)
                    if (e->isPattern() ? e->matches(patchNames_[r]) : patchNames_[r] == e->keyword()) hit.push_back(r);
                if (hit.empty()) throw std::runtime_error("layers: no patch " + e->keyword() + " in the geometry");
                const io::Dictionary& g = e->dict();
                for (const io::Entry* ge : g.entries()) {
                    const std::string& k = ge->keyword();
                    if (k != "nLayers" && k != "firstLayerThickness" && k != "expansionRatio")
                        io::refuse(kTool, "layers " + e->keyword() + " entry " + k);
                }
                LayerSpec L;
                L.n = g.get<int>("nLayers");
                L.first = g.get<double>("firstLayerThickness");
                L.ratio = g.getOrDefault<double>("expansionRatio", 1.2);
                if (L.n < 1 || !(L.first > 0) || !(L.ratio > 0))
                    throw std::runtime_error("layers " + e->keyword() +
                                             ": nLayers, firstLayerThickness and expansionRatio must be positive");
                double t = 0, f = L.first;
                for (int k = 0; k < L.n; ++k, f *= L.ratio) t += f;
                L.total = t;
                for (std::size_t r : hit) layerOf[r] = L;
                anyLayers = true;
            }
        }
        const std::size_t nBase = sp.size();
        std::vector<D3> basePos, layerNormal;
        std::vector<double> layerThick;
        std::vector<int> layerSpecOf;  // region whose LayerSpec a point's column follows
        double minLayerFraction = 1;
        if (anyLayers) {
            std::vector<int> spec(nBase, -2);  // -2 unused, -1 no layers, else region
            // Points where patches with different layers (or none) meet:
            // the layers end there, their columns collapse to the point.
            std::vector<char> pinned(nBase, 0);
            for (std::size_t t = 0; t < st.size(); ++t) {
                const int r = layerOf[static_cast<std::size_t>(sr[t])].n > 0 ? sr[t] : -1;
                for (int v : st[t]) {
                    int& x = spec[static_cast<std::size_t>(v)];
                    if (x == -2) {
                        x = r;
                    } else if (x != r) {
                        const LayerSpec& A = x >= 0 ? layerOf[static_cast<std::size_t>(x)] : LayerSpec{};
                        const LayerSpec& B = r >= 0 ? layerOf[static_cast<std::size_t>(r)] : LayerSpec{};
                        if (x < 0 || r < 0 || A.n != B.n || A.first != B.first || A.ratio != B.ratio) {
                            pinned[static_cast<std::size_t>(v)] = 1;
                            if (x < 0) x = r;
                        }
                    }
                }
            }
            // The flow's side of each layered patch: where a point just off
            // its triangles is inside an odd number of surfaces (rays cast
            // three ways, majority).
            auto parity = [&](const D3& p) {
                int odd = 0;
                const D3 dirs[3] = {{0.5773, 0.5774, 0.5779}, {-0.6011, 0.3779, 0.7041}, {0.2213, -0.8919, 0.3943}};
                for (const D3& dir : dirs) {
                    int n = 0;
                    for (const auto& t : st) {
                        const D3& a = sp[static_cast<std::size_t>(t[0])];
                        const D3 e1 = sub(sp[static_cast<std::size_t>(t[1])], a),
                                 e2 = sub(sp[static_cast<std::size_t>(t[2])], a);
                        const D3 pv = cross(dir, e2);
                        const double det = dot(e1, pv);
                        if (std::abs(det) < 1e-300) continue;
                        const D3 tv = sub(p, a);
                        const double u = dot(tv, pv) / det;
                        if (u < 0 || u > 1) continue;
                        const D3 qv = cross(tv, e1);
                        const double w = dot(dir, qv) / det;
                        if (w < 0 || u + w > 1) continue;
                        if (dot(e2, qv) / det > 0) ++n;
                    }
                    odd += n % 2;
                }
                return odd >= 2;
            };
            std::vector<double> sideOf(patchNames_.size(), 0);
            {
                std::vector<int> votes(patchNames_.size(), 0), seen(patchNames_.size(), 0);
                for (std::size_t t = 0; t < st.size(); ++t) {
                    const auto r = static_cast<std::size_t>(sr[t]);
                    if (layerOf[r].n == 0 || seen[r] >= 5) continue;
                    if (seen[r] > 0 && (t % 97) != 0) continue;
                    ++seen[r];
                    const D3 &a = sp[static_cast<std::size_t>(st[t][0])], &b = sp[static_cast<std::size_t>(st[t][1])],
                             &c = sp[static_cast<std::size_t>(st[t][2])];
                    D3 n = cross(sub(b, a), sub(c, a));
                    const double l = mag(n);
                    if (l <= 0) continue;
                    n = mul(1 / l, n);
                    const D3 cen = mul(1.0 / 3, add(a, add(b, c)));
                    const double eps = 1e-3 * std::sqrt(l);
                    votes[r] += parity(add(cen, mul(eps, n))) ? 1 : -1;
                }
                for (std::size_t r = 0; r < patchNames_.size(); ++r) sideOf[r] = votes[r] >= 0 ? 1 : -1;
            }
            // Point normals toward the flow, area weighted, then smoothed.
            std::vector<D3> nrm(nBase, D3{0, 0, 0});
            std::vector<std::vector<int>> nbrs(nBase);
            for (std::size_t t = 0; t < st.size(); ++t) {
                const auto r = static_cast<std::size_t>(sr[t]);
                if (layerOf[r].n == 0) continue;
                const auto& f = st[t];
                const D3 n =
                    mul(sideOf[r], cross(sub(sp[static_cast<std::size_t>(f[1])], sp[static_cast<std::size_t>(f[0])]),
                                         sub(sp[static_cast<std::size_t>(f[2])], sp[static_cast<std::size_t>(f[0])])));
                for (int k = 0; k < 3; ++k) {
                    const auto v = static_cast<std::size_t>(f[static_cast<std::size_t>(k)]);
                    nrm[v] = add(nrm[v], n);
                    nbrs[v].push_back(f[static_cast<std::size_t>((k + 1) % 3)]);
                    nbrs[v].push_back(f[static_cast<std::size_t>((k + 2) % 3)]);
                }
            }
            for (auto& l : nbrs) {
                std::sort(l.begin(), l.end());
                l.erase(std::unique(l.begin(), l.end()), l.end());
            }
            auto unit = [](const D3& x) {
                const double l = mag(x);
                return l > 0 ? mul(1 / l, x) : x;
            };
            for (auto& n : nrm) n = unit(n);
            const std::vector<D3> faceNormalMean = nrm;
            for (int it = 0; it < 3; ++it) {
                std::vector<D3> nn = nrm;
                for (std::size_t v = 0; v < nBase; ++v) {
                    if (spec[v] < 0) continue;
                    D3 sum = nrm[v];
                    for (int u : nbrs[v]) sum = add(sum, nrm[static_cast<std::size_t>(u)]);
                    nn[v] = unit(sum);
                    // Not further than 45 degrees from the point's own triangles.
                    if (dot(nn[v], faceNormalMean[v]) < 0.7) nn[v] = nrm[v];
                }
                nrm.swap(nn);
            }
            // Thickness: the total, cut back (by 0.7 at a time) where the
            // moved point comes within 0.9 of its thickness of a surface (a
            // concave spot or another surface), where a moved triangle
            // turns more than 70 degrees, and to a slope of 0.5 between
            // neighbours.
            // A point moved by t lies at least cosMin t from its own
            // triangles (cosMin: the smallest cosine between its normal and
            // theirs).
            std::vector<double> cosMin(nBase, 1);
            for (std::size_t t = 0; t < st.size(); ++t) {
                const auto r = static_cast<std::size_t>(sr[t]);
                if (layerOf[r].n == 0) continue;
                const auto& f = st[t];
                const D3 n = unit(
                    mul(sideOf[r], cross(sub(sp[static_cast<std::size_t>(f[1])], sp[static_cast<std::size_t>(f[0])]),
                                         sub(sp[static_cast<std::size_t>(f[2])], sp[static_cast<std::size_t>(f[0])]))));
                for (int v : f)
                    cosMin[static_cast<std::size_t>(v)] =
                        std::min(cosMin[static_cast<std::size_t>(v)], dot(n, nrm[static_cast<std::size_t>(v)]));
            }
            std::vector<double> edgeLen(nBase, 0);
            for (std::size_t v = 0; v < nBase; ++v) {
                double sum = 0;
                for (int u : nbrs[v]) sum += mag(sub(sp[v], sp[static_cast<std::size_t>(u)]));
                if (!nbrs[v].empty()) edgeLen[v] = sum / static_cast<double>(nbrs[v].size());
            }
            std::vector<double> thick(nBase, 0);
            for (std::size_t v = 0; v < nBase; ++v)
                // A column leaning more than 75 degrees off one of its
                // triangles (the point's triangles span a sharp edge) would
                // give flat prisms: the layers end there.
                if (spec[v] >= 0 && !pinned[v] && cosMin[v] >= 0.26)
                    thick[v] = layerOf[static_cast<std::size_t>(spec[v])].total;
            const TriangleBins baseBins(sp, st, 0.5 * hMin);
            auto moved = [&](std::size_t v) { return add(sp[v], mul(thick[v], nrm[v])); };
            // Cut back by 0.7 at a time; below 20% of the full thickness the
            // layers end there (the column collapses to the point): thinner
            // layers add little and make flat cells where they end.
            auto floorOf = [&](std::size_t v) { return 0.2 * layerOf[static_cast<std::size_t>(spec[v])].total; };
            auto cut = [&](std::size_t v) {
                const double t = 0.7 * thick[v];
                thick[v] = t < floorOf(v) ? 0 : t;
            };
            for (int it = 0; it < 40; ++it) {
                bool changed = false;
                for (std::size_t v = 0; v < nBase; ++v) {
                    if (spec[v] < 0 || thick[v] <= floorOf(v)) continue;
                    D3 at;
                    if (baseBins.closest(moved(v), 0.9 * cosMin[v] * thick[v], at) >= 0) {
                        cut(v);
                        changed = true;
                    }
                }
                for (std::size_t t = 0; t < st.size(); ++t) {
                    if (layerOf[static_cast<std::size_t>(sr[t])].n == 0) continue;
                    const auto& f = st[t];
                    const D3 n0 = cross(sub(sp[static_cast<std::size_t>(f[1])], sp[static_cast<std::size_t>(f[0])]),
                                        sub(sp[static_cast<std::size_t>(f[2])], sp[static_cast<std::size_t>(f[0])]));
                    const D3 n1 =
                        cross(sub(moved(static_cast<std::size_t>(f[1])), moved(static_cast<std::size_t>(f[0]))),
                              sub(moved(static_cast<std::size_t>(f[2])), moved(static_cast<std::size_t>(f[0]))));
                    bool bad = dot(n0, n1) < 0.34 * mag(n0) * mag(n1);
                    // The prism between the triangle and its moved copy must
                    // not twist: at each of its six corners the three edges
                    // there turn the same way (columns crossing at concave
                    // junctions break this first).
                    const double sg = sideOf[static_cast<std::size_t>(sr[t])];
                    D3 x[6];
                    for (int k = 0; k < 3; ++k) {
                        x[k] = sp[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])];
                        x[k + 3] = moved(static_cast<std::size_t>(f[static_cast<std::size_t>(k)]));
                    }
                    for (int k = 0; k < 3 && !bad; ++k) {
                        const int nx = (k + 1) % 3, pv = (k + 2) % 3;
                        const D3 e1 = sub(x[nx], x[k]), e2 = sub(x[pv], x[k]), e3 = sub(x[k + 3], x[k]);
                        const D3 g1 = sub(x[pv + 3], x[k + 3]), g2 = sub(x[nx + 3], x[k + 3]), g3 = sub(x[k], x[k + 3]);
                        const double lb = mag(e1) * mag(e2) * mag(e3), lt = mag(g1) * mag(g2) * mag(g3);
                        // A base corner turning the wrong way comes from the normal, not the
                        // thickness, and is left to the normal limit.
                        if (sg * dot(e1, cross(e2, e3)) > 0.05 * lb && sg * dot(g1, cross(g2, g3)) <= 0.05 * lt)
                            bad = true;
                    }
                    if (bad) {
                        for (int v : f)
                            if (thick[static_cast<std::size_t>(v)] > floorOf(static_cast<std::size_t>(v))) {
                                cut(static_cast<std::size_t>(v));
                                changed = true;
                            }
                    }
                }
                for (int pass = 0; pass < 5; ++pass)
                    for (std::size_t v = 0; v < nBase; ++v)
                        for (int u : nbrs[v]) {
                            const double lim = thick[static_cast<std::size_t>(u)] +
                                               0.5 * mag(sub(sp[v], sp[static_cast<std::size_t>(u)]));
                            if (thick[v] > std::max(lim, floorOf(v)) * (1 + 1e-12)) {
                                thick[v] = std::max(lim, floorOf(v));
                                changed = true;
                            }
                        }
                if (changed) continue;
                // The moved surfaces must not cross themselves or the
                // others: points of crossing triangles are cut back.
                std::vector<D3> Q(sp.size());
                for (std::size_t v = 0; v < sp.size(); ++v) Q[v] = v < nBase && spec[v] >= 0 ? moved(v) : sp[v];
                // (Triangles much larger than the layered ones, such as a
                // far domain box, are left to the closest-point test.)
                std::vector<D3> cs(st.size());
                std::vector<double> rad(st.size(), 0);
                double rMax = 0;
                for (std::size_t t = 0; t < st.size(); ++t) {
                    cs[t] = mul(1.0 / 3,
                                add(Q[static_cast<std::size_t>(st[t][0])],
                                    add(Q[static_cast<std::size_t>(st[t][1])], Q[static_cast<std::size_t>(st[t][2])])));
                    for (int v : st[t]) rad[t] = std::max(rad[t], mag(sub(Q[static_cast<std::size_t>(v)], cs[t])));
                    if (layerOf[static_cast<std::size_t>(sr[t])].n > 0) rMax = std::max(rMax, rad[t]);
                }
                const PointBins pb(cs, std::max(rMax, 1e-12));
                std::vector<char> cutHere(nBase, 0);
                for (std::size_t t = 0; t < st.size(); ++t) {
                    if (rad[t] > rMax || layerOf[static_cast<std::size_t>(sr[t])].n == 0) continue;
                    const auto& A = st[t];
                    pb.forNear(cs[t], 2 * rMax, [&](int u) {
                        if (static_cast<std::size_t>(u) == t || rad[static_cast<std::size_t>(u)] > rMax) return;
                        const auto& B = st[static_cast<std::size_t>(u)];
                        // Neighbours across an edge are left to the turn
                        // test; triangles sharing only a point can still
                        // cross away from it (columns around a thin rod).
                        int shared = 0;
                        for (int x : A)
                            for (int y : B) shared += x == y ? 1 : 0;
                        if (shared >= 2) return;
                        for (int e = 0; e < 3; ++e)
                            if (segmentCrossesTriangle(
                                    Q[static_cast<std::size_t>(A[static_cast<std::size_t>(e)])],
                                    Q[static_cast<std::size_t>(A[static_cast<std::size_t>((e + 1) % 3)])],
                                    Q[static_cast<std::size_t>(B[0])], Q[static_cast<std::size_t>(B[1])],
                                    Q[static_cast<std::size_t>(B[2])])) {
                                for (int v : A)
                                    if (static_cast<std::size_t>(v) < nBase && spec[static_cast<std::size_t>(v)] >= 0)
                                        cutHere[static_cast<std::size_t>(v)] = 1;
                                for (int v : B)
                                    if (static_cast<std::size_t>(v) < nBase && spec[static_cast<std::size_t>(v)] >= 0)
                                        cutHere[static_cast<std::size_t>(v)] = 1;
                                return;
                            }
                    });
                }
                // Clearance: moved points of different stretches of surface
                // (more than three edges apart) must stay 0.7 of their edge
                // length apart, or the gap between them closes.
                {
                    std::vector<D3> mq;
                    std::vector<int> mi;
                    double eMax = 0;
                    for (std::size_t v = 0; v < nBase; ++v)
                        if (spec[v] >= 0) {
                            mq.push_back(Q[v]);
                            mi.push_back(static_cast<int>(v));
                            eMax = std::max(eMax, edgeLen[v]);
                        }
                    const PointBins mb(mq, std::max(0.7 * eMax, 1e-12));
                    std::vector<int> near;
                    for (std::size_t k = 0; k < mq.size(); ++k) {
                        const auto v = static_cast<std::size_t>(mi[k]);
                        const double r = 0.7 * edgeLen[v];
                        near.clear();
                        mb.forNear(mq[k], r, [&](int u) {
                            const auto w = static_cast<std::size_t>(mi[static_cast<std::size_t>(u)]);
                            if (w != v && mag(sub(Q[w], Q[v])) < r) near.push_back(static_cast<int>(w));
                        });
                        if (near.empty()) continue;
                        // Points within three edges of v.
                        std::vector<int> ring{static_cast<int>(v)};
                        for (int depth = 0, b = 0; depth < 3; ++depth) {
                            const std::size_t e = ring.size();
                            for (std::size_t i = static_cast<std::size_t>(b); i < e; ++i)
                                for (int u : nbrs[static_cast<std::size_t>(ring[i])])
                                    if (std::find(ring.begin(), ring.end(), u) == ring.end()) ring.push_back(u);
                            b = static_cast<int>(e);
                        }
                        for (int w : near)
                            if (std::find(ring.begin(), ring.end(), w) == ring.end()) {
                                cutHere[v] = 1;
                                cutHere[static_cast<std::size_t>(w)] = 1;
                            }
                    }
                }
                for (std::size_t v = 0; v < nBase; ++v)
                    if (cutHere[v] && thick[v] > floorOf(v)) {
                        cut(v);
                        changed = true;
                    }
                if (!changed) break;
            }
            basePos.assign(sp.begin(), sp.end());
            layerNormal = nrm;
            layerThick = thick;
            if (const char* dump = std::getenv("VELA_DM_LAYER_DUMP")) {
                std::ofstream f(dump);
                for (std::size_t v = 0; v < nBase; ++v)
                    if (spec[v] >= 0)
                        f << sp[v][0] << ' ' << sp[v][1] << ' ' << sp[v][2] << ' ' << thick[v] << ' ' << nrm[v][0]
                          << ' ' << nrm[v][1] << ' ' << nrm[v][2] << '\n';
            }
            layerSpecOf = spec;
            std::size_t nLayerPoints = 0, nFloor = 0, nEnd = 0;
            for (std::size_t v = 0; v < nBase; ++v) {
                if (spec[v] < 0) continue;
                if (thick[v] <= 0) {
                    ++nEnd;
                    continue;
                }
                const double full = layerOf[static_cast<std::size_t>(spec[v])].total;
                minLayerFraction = std::min(minLayerFraction, thick[v] / full);
                if (thick[v] <= 0.2 * full * (1 + 1e-9)) ++nFloor;
                sp[v] = moved(v);
                ++nLayerPoints;
            }
            if (const char* dump = std::getenv("VELA_DM_MOVED_OBJ")) {
                std::ofstream f(dump);
                f.precision(17);
                for (std::size_t v = 0; v < sp.size(); ++v)
                    f << "v " << sp[v][0] << ' ' << sp[v][1] << ' ' << sp[v][2] << '\n';
                for (std::size_t t = 0; t < st.size(); ++t)
                    f << "f " << st[t][0] + 1 << ' ' << st[t][1] + 1 << ' ' << st[t][2] + 1 << ' ' << sr[t] << '\n';
            }
            std::cout << "Layers: " << nLayerPoints << " surface points moved out; thinnest " << minLayerFraction * 100
                      << "% of the full thickness (" << nFloor << " points at 20%); layers end at " << nEnd
                      << " points\n";
        }
        parent.assign(sp.size(), {-1, -1, -1});
        const std::size_t nRefined = st.size();
        std::cout << "Surfaces: " << nInputTris << " triangles, refined to " << st.size() << " (" << sp.size()
                  << " points), " << patchNames_.size() << " patches\n";

        // Interior points: a body-centred cubic lattice, away from the
        // surfaces.
        D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (const auto& p : sp)
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        std::vector<D3> ip;
        {
            const LeveledTriangleBins bins(sp, st, 0.5 * hMin, h);
            // A layer of points off the surfaces, on both sides, along the
            // point normals at 0.8 of the local edge length: tetrahedra
            // between it and the surface are well shaped, which a lattice
            // cut off near the surface does not give.
            std::vector<D3> normal(sp.size(), D3{0, 0, 0});
            std::vector<double> edgeSum(sp.size(), 0);
            std::vector<int> edgeCount(sp.size(), 0);
            for (const auto& t : st) {
                const D3 n = cross(sub(sp[static_cast<std::size_t>(t[1])], sp[static_cast<std::size_t>(t[0])]),
                                   sub(sp[static_cast<std::size_t>(t[2])], sp[static_cast<std::size_t>(t[0])]));
                for (int k = 0; k < 3; ++k) {
                    const auto v = static_cast<std::size_t>(t[static_cast<std::size_t>(k)]);
                    normal[v] = add(normal[v], n);
                    edgeSum[v] += len(t[static_cast<std::size_t>(k)], t[static_cast<std::size_t>((k + 1) % 3)]);
                    ++edgeCount[v];
                }
            }
            // Points placed so far, binned at cell sizes hMin, 2 hMin, 4 hMin,
            // ... up to cellSize, so a search within r scans a few cells of
            // the level just above r.
            std::vector<double> gridSize;
            for (double g = hMin; g < 2 * h; g *= 2) gridSize.push_back(g);
            std::vector<std::unordered_map<std::uint64_t, std::vector<int>>> grids(gridSize.size());
            auto keyAt = [&](const D3& p, double g) {
                const auto u = [&](double x) {
                    return static_cast<std::uint64_t>(static_cast<std::int64_t>(std::floor(x / g)) + (1 << 20)) &
                           0x1FFFFFu;
                };
                return u(p[0]) | (u(p[1]) << 21) | (u(p[2]) << 42);
            };
            auto addToGrid = [&](const D3& p, int index) {
                for (std::size_t l = 0; l < gridSize.size(); ++l) grids[l][keyAt(p, gridSize[l])].push_back(index);
            };
            auto nearOffset = [&](const D3& p, double r) {
                std::size_t l = 0;
                while (l + 1 < gridSize.size() && gridSize[l] < r) ++l;
                const double g = gridSize[l];
                const int nr = static_cast<int>(std::ceil(r / g));
                const auto& grid = grids[l];
                for (int i = -nr; i <= nr; ++i)
                    for (int j = -nr; j <= nr; ++j)
                        for (int k = -nr; k <= nr; ++k) {
                            const auto it = grid.find(keyAt({p[0] + i * g, p[1] + j * g, p[2] + k * g}, g));
                            if (it == grid.end()) continue;
                            for (int q : it->second)
                                if (mag(sub(ip[static_cast<std::size_t>(q)], p)) < r) return true;
                        }
                return false;
            };
            // Layers of points off the surfaces: the first at 0.8 of the
            // local edge length, each next one spaced `grading` times wider,
            // until the spacing reaches the cell size (one layer more).
            // Points closer than 0.7 of their spacing to an earlier one, or
            // nearer another surface, are left out.
            std::vector<double> sz(sp.size()), dist(sp.size());
            std::vector<char> active(sp.size(), 0);
            for (std::size_t v = 0; v < sp.size(); ++v) {
                if (mag(normal[v]) <= 0 || edgeCount[v] == 0) continue;
                sz[v] = std::min(sizeAt(sp[v]), edgeSum[v] / edgeCount[v]);
                dist[v] = 0.8 * sz[v];
                active[v] = 1;
            }
            std::vector<char> last(sp.size(), 0);
            for (int layer = 0; layer < 100; ++layer) {
                bool any = false;
                for (std::size_t v = 0; v < sp.size(); ++v) {
                    if (!active[v]) continue;
                    any = true;
                    const double l = mag(normal[v]);
                    for (double sgn : {1.0, -1.0}) {
                        const D3 q = add(sp[v], mul(sgn * dist[v] / l, normal[v]));
                        D3 at;
                        if (bins.closest(q, 0.6 * dist[v], at) >= 0 || nearOffset(q, 0.7 * sz[v])) continue;
                        addToGrid(q, static_cast<int>(ip.size()));
                        ip.push_back(q);
                    }
                    if (last[v]) {
                        active[v] = 0;
                        continue;
                    }
                    const D3 at = add(sp[v], mul(dist[v] / mag(normal[v]), normal[v]));
                    const double target = sizeAt(at);
                    const double next = std::min(target, sz[v] * grading);
                    dist[v] += 0.85 * next;
                    if (next >= target) last[v] = 1;
                    sz[v] = next;
                }
                if (!any) break;
            }
            const std::size_t nOffset = ip.size();
            std::cout << "Points in layers off the surfaces: " << nOffset << "\n";
            // Body-centred cubic lattices of spacing cellSize / 2^L, finest
            // first; a lattice point is kept where the wanted size is
            // nearest its level's spacing, away from the surfaces (one
            // local size) and from points already kept (0.7 of it).
            int nLevels = 0;
            while (h / std::pow(2.0, nLevels + 1) >= hMin * 0.99) ++nLevels;
            for (int level = nLevels; level >= 0; --level) {
                const double hl = h / std::pow(2.0, level);
                // Where this level can apply: the regions grown by the
                // distance at which the size reaches 1.5 hl (everywhere
                // for the coarsest level).
                std::vector<std::array<D3, 2>> boxes;
                if (level == 0) {
                    boxes.push_back({lo, hi});
                } else {
                    for (const Region& r : regions) {
                        if (r.size > 1.5 * hl) continue;
                        const double grow = (1.5 * hl - r.size) / (grading - 1);
                        D3 a = r.lo, b = r.sphere ? r.lo : r.hi;
                        const double ext = grow + (r.sphere ? r.radius : 0.0);
                        for (int k = 0; k < 3; ++k) {
                            a[k] = std::max(lo[k], a[k] - ext);
                            b[k] = std::min(hi[k], b[k] + ext);
                        }
                        if (a[0] <= b[0] && a[1] <= b[1] && a[2] <= b[2]) boxes.push_back({a, b});
                    }
                }
                std::unordered_set<std::uint64_t> seen;
                for (const auto& box : boxes) {
                    std::array<std::int64_t, 3> i0{}, i1{};
                    double count = 1;
                    for (int k = 0; k < 3; ++k) {
                        i0[static_cast<std::size_t>(k)] =
                            static_cast<std::int64_t>(std::floor((box[0][k] - lo[k]) / hl));
                        i1[static_cast<std::size_t>(k)] =
                            static_cast<std::int64_t>(std::ceil((box[1][k] - lo[k]) / hl));
                        count *=
                            static_cast<double>(i1[static_cast<std::size_t>(k)] - i0[static_cast<std::size_t>(k)] + 1);
                    }
                    if (count > 2e8)
                        throw std::runtime_error("delaunayMesh: more than 4e8 lattice points; use larger cell sizes");
                    for (int sub2 = 0; sub2 < 2; ++sub2)
                        for (std::int64_t k = i0[2]; k <= i1[2]; ++k)
                            for (std::int64_t j = i0[1]; j <= i1[1]; ++j)
                                for (std::int64_t i = i0[0]; i <= i1[0]; ++i) {
                                    if (level > 0) {
                                        const std::uint64_t key =
                                            (static_cast<std::uint64_t>(i + (1 << 20)) & 0xFFFFFu) |
                                            ((static_cast<std::uint64_t>(j + (1 << 20)) & 0xFFFFFu) << 20) |
                                            ((static_cast<std::uint64_t>(k + (1 << 20)) & 0xFFFFFu) << 40) |
                                            (static_cast<std::uint64_t>(sub2) << 63);
                                        if (!seen.insert(key).second) continue;
                                    }
                                    const double o = sub2 ? 0.5 : 0.0;
                                    const D3 p{lo[0] + (static_cast<double>(i) + o) * hl,
                                               lo[1] + (static_cast<double>(j) + o) * hl,
                                               lo[2] + (static_cast<double>(k) + o) * hl};
                                    if (p[0] < lo[0] || p[1] < lo[1] || p[2] < lo[2] || p[0] > hi[0] || p[1] > hi[1] ||
                                        p[2] > hi[2])
                                        continue;
                                    const double sz0 = sizeAt(p);
                                    // This level: spacing within a factor sqrt(2) of the size.
                                    if (level < nLevels && sz0 < hl / std::sqrt(2.0)) continue;
                                    if (level > 0 && sz0 >= hl * std::sqrt(2.0)) continue;
                                    D3 at;
                                    if (bins.closest(p, sz0, at) >= 0 || nearOffset(p, 0.7 * sz0)) continue;
                                    if (level < nLevels || !regions.empty()) addToGrid(p, static_cast<int>(ip.size()));
                                    ip.push_back(p);
                                }
                }
            }
        }
        std::cout << "Interior points: " << ip.size() << " (" << elapsed() << " s)\n";

        // Conforming Delaunay.
        delaunay::Tetrahedralisation del;
        std::vector<char> ipAlive(ip.size(), 1);
        std::vector<int> ipIndex;  // tetrahedralisation point of each live interior point
        std::vector<std::array<int, 3>> stv;
        Incidence sinc;
        std::vector<int> side;
        auto surfaceFace = [&](int a, int b, int c) {
            for (int k = sinc.start[static_cast<std::size_t>(a)]; k < sinc.start[static_cast<std::size_t>(a) + 1];
                 ++k) {
                const auto& t = stv[static_cast<std::size_t>(sinc.item[static_cast<std::size_t>(k)])];
                bool fb = false, fc = false;
                for (int v : t) {
                    fb = fb || v == b;
                    fc = fc || v == c;
                }
                if (fb && fc) return sinc.item[static_cast<std::size_t>(k)];
            }
            return -1;
        };
        std::string lastMissing;
        std::size_t lastDrop = static_cast<std::size_t>(-1);
        std::size_t firstDrop = 0;
        int sliverPass = 0;
        for (;; ++sliverPass) {
            int round = 0;
            // Splits go on while they make progress: at most 20 rounds
            // without fewer missing pieces than ever before, 120 in all.
            std::size_t fewestMissing = static_cast<std::size_t>(-1);
            int fewestRound = 0;
            for (;; ++round) {
                if (round - fewestRound > 20 || round == 120)
                    throw std::runtime_error("delaunayMesh: surface triangles still missing after " +
                                             std::to_string(round) + " rounds, near (" + lastMissing +
                                             "): parts of the surfaces nearly touch there (closer "
                                             "than the cell size can resolve)");
                std::vector<delaunay::P3> P;
                P.reserve(sp.size() + ip.size());
                for (const auto& p : sp) P.push_back({p[0], p[1], p[2]});
                ipIndex.assign(ip.size(), -1);
                for (std::size_t i = 0; i < ip.size(); ++i)
                    if (ipAlive[i]) {
                        ipIndex[i] = static_cast<int>(P.size()) + 4;
                        P.push_back({ip[i][0], ip[i][1], ip[i][2]});
                    }
                del.build(P);
                for (std::size_t v = 0; v < sp.size(); ++v)
                    if (!del.inserted(static_cast<int>(v) + 4))
                        throw std::runtime_error("delaunayMesh: two surface points coincide, at (" +
                                                 std::to_string(sp[v][0]) + " " + std::to_string(sp[v][1]) + " " +
                                                 std::to_string(sp[v][2]) + ")");
                // Incidence of tetrahedralisation points and live tetrahedra.
                std::vector<std::array<int, 4>> tv;
                for (const auto& t : del.tets())
                    if (t.alive) tv.push_back(t.v);
                Incidence inc;
                inc.build(P.size() + 4, tv);
                auto hasEdge = [&](int a, int b) {
                    for (int k = inc.start[static_cast<std::size_t>(a)]; k < inc.start[static_cast<std::size_t>(a) + 1];
                         ++k)
                        for (int v : tv[static_cast<std::size_t>(inc.item[static_cast<std::size_t>(k)])])
                            if (v == b) return true;
                    return false;
                };
                auto hasFace = [&](int a, int b, int c) {
                    for (int k = inc.start[static_cast<std::size_t>(a)]; k < inc.start[static_cast<std::size_t>(a) + 1];
                         ++k) {
                        const auto& t = tv[static_cast<std::size_t>(inc.item[static_cast<std::size_t>(k)])];
                        bool fb = false, fc = false;
                        for (int v : t) {
                            fb = fb || v == b;
                            fc = fc || v == c;
                        }
                        if (fb && fc) return true;
                    }
                    return false;
                };
                std::vector<std::uint64_t> missingEdges;
                std::vector<std::size_t> missingFaces;
                for (std::size_t i = 0; i < st.size(); ++i) {
                    const int a = st[i][0] + 4, b = st[i][1] + 4, c = st[i][2] + 4;
                    if (hasFace(a, b, c)) continue;
                    bool edgeMissing = false;
                    for (int k = 0; k < 3; ++k) {
                        const int x = st[i][static_cast<std::size_t>(k)],
                                  y = st[i][static_cast<std::size_t>((k + 1) % 3)];
                        if (!hasEdge(x + 4, y + 4)) {
                            missingEdges.push_back(edgeKey(x, y));
                            edgeMissing = true;
                        }
                    }
                    if (!edgeMissing) missingFaces.push_back(i);
                }
                std::sort(missingEdges.begin(), missingEdges.end());
                missingEdges.erase(std::unique(missingEdges.begin(), missingEdges.end()), missingEdges.end());
                if (missingEdges.empty() && missingFaces.empty()) break;
                {
                    const D3 at = sp[static_cast<std::size_t>(
                        missingFaces.empty() ? static_cast<int>(missingEdges[0] >> 32) : st[missingFaces[0]][0])];
                    lastMissing = std::to_string(at[0]) + " " + std::to_string(at[1]) + " " + std::to_string(at[2]);
                }
                if (missingEdges.size() + missingFaces.size() < fewestMissing) {
                    fewestMissing = missingEdges.size() + missingFaces.size();
                    fewestRound = round;
                }
                if (st.size() > 8 * nRefined)
                    throw std::runtime_error(
                        "delaunayMesh: recovering the surfaces needs more than 8 times their triangles: surfaces "
                        "closer "
                        "together than cellSize (such as the two sides of a wrapped sheet) need cells as small as the "
                        "gap. Use a smaller cellSize, or wrap with a larger minThickness");
                std::cout << "Round " << round << " (" << elapsed() << " s): " << missingEdges.size()
                          << " surface edges and " << missingFaces.size() << " surface triangles missing\n";
                // Interior points in the ball of a missing edge or face go;
                // where there are none the surface is split there.
                std::vector<D3> liveIp;
                std::vector<int> liveId;
                for (std::size_t i = 0; i < ip.size(); ++i)
                    if (ipAlive[i]) {
                        liveIp.push_back(ip[i]);
                        liveId.push_back(static_cast<int>(i));
                    }
                const PointBins pb(liveIp, hMin);
                auto clearBall = [&](const D3& c, double r) {
                    bool any = false;
                    pb.forNear(c, r * (1 + 1e-9), [&](int u) {
                        auto& alive = ipAlive[static_cast<std::size_t>(liveId[static_cast<std::size_t>(u)])];
                        if (alive) {
                            alive = 0;
                            any = true;
                        }
                    });
                    return any;
                };
                bool split = false;
                if (std::getenv("VELA_DM_DEBUG") && round == std::atoi(std::getenv("VELA_DM_DEBUG")))
                    for (std::uint64_t e : missingEdges) {
                        const int a = static_cast<int>(e >> 32), b = static_cast<int>(e & 0xFFFFFFFFu);
                        const D3 m = mul(0.5, add(sp[static_cast<std::size_t>(a)], sp[static_cast<std::size_t>(b)]));
                        std::cerr << "missing " << m[0] << ' ' << m[1] << ' ' << m[2] << ' ' << len(a, b) << '\n';
                    }
                // On a flat stretch of surface the choice of diagonal is
                // free: a missing edge between two coplanar triangles of one
                // region whose other diagonal is in the tetrahedralisation
                // (four points on a circle, a tie) is swapped for it.
                std::unordered_set<std::uint64_t> flipped;
                {
                    std::unordered_map<std::uint64_t, std::vector<int>> edgeTris;
                    for (std::uint64_t e : missingEdges) edgeTris.emplace(e, std::vector<int>{});
                    for (std::size_t i = 0; i < st.size(); ++i)
                        for (int k = 0; k < 3; ++k) {
                            const auto it = edgeTris.find(edgeKey(st[i][static_cast<std::size_t>(k)],
                                                                  st[i][static_cast<std::size_t>((k + 1) % 3)]));
                            if (it != edgeTris.end()) it->second.push_back(static_cast<int>(i));
                        }
                    std::vector<char> touched(st.size(), 0);
                    auto triN = [&](int x, int y, int z) {
                        return cross(sub(sp[static_cast<std::size_t>(y)], sp[static_cast<std::size_t>(x)]),
                                     sub(sp[static_cast<std::size_t>(z)], sp[static_cast<std::size_t>(x)]));
                    };
                    for (std::uint64_t e : missingEdges) {
                        const auto& ts = edgeTris.at(e);
                        if (ts.size() != 2 || touched[static_cast<std::size_t>(ts[0])] ||
                            touched[static_cast<std::size_t>(ts[1])])
                            continue;
                        const auto i1 = static_cast<std::size_t>(ts[0]), i2 = static_cast<std::size_t>(ts[1]);
                        if (sr[i1] != sr[i2]) continue;
                        const int a = static_cast<int>(e >> 32), b = static_cast<int>(e & 0xFFFFFFFFu);
                        int c = -1, dd = -1;
                        for (int v : st[i1])
                            if (v != a && v != b) c = v;
                        for (int v : st[i2])
                            if (v != a && v != b) dd = v;
                        if (c < 0 || dd < 0 || c == dd || !hasEdge(c + 4, dd + 4)) continue;
                        const D3 n1 = triN(st[i1][0], st[i1][1], st[i1][2]), n2 = triN(st[i2][0], st[i2][1], st[i2][2]);
                        if (dot(n1, n2) < (1 - 1e-12) * mag(n1) * mag(n2)) continue;
                        // The new pair, turned like the old one; both must
                        // keep that turn (a convex quad).
                        const std::array<int, 3> t1{c, dd, a}, t2{dd, c, b};
                        std::array<int, 3> u1 = t1, u2 = t2;
                        if (dot(triN(u1[0], u1[1], u1[2]), n1) < 0) {
                            std::swap(u1[0], u1[1]);
                            std::swap(u2[0], u2[1]);
                        }
                        if (!(dot(triN(u1[0], u1[1], u1[2]), n1) > 0 && dot(triN(u2[0], u2[1], u2[2]), n1) > 0))
                            continue;
                        st[i1] = u1;
                        st[i2] = u2;
                        touched[i1] = touched[i2] = 1;
                        flipped.insert(e);
                    }
                }
                // Missing triangles whose edges are all there are handled in
                // the same round as missing edges (they used to wait until
                // no edge was missing: 9 extra rounds on the motorBike).
                {
                    std::vector<std::array<int, 3>> nt;
                    std::vector<int> nr;
                    std::vector<char> splitFace(st.size(), 0);
                    for (std::size_t i : missingFaces) {
                        const D3 &a = sp[static_cast<std::size_t>(st[i][0])],
                                 &b = sp[static_cast<std::size_t>(st[i][1])],
                                 &c = sp[static_cast<std::size_t>(st[i][2])];
                        // Circumcentre of the triangle.
                        const D3 ab = sub(b, a), ac = sub(c, a), n = cross(ab, ac);
                        const double nn = dot(n, n);
                        if (nn <= 0) continue;
                        const D3 cc = add(
                            a, mul(1 / (2 * nn), add(mul(dot(ac, ac), cross(n, ab)), mul(dot(ab, ab), cross(ac, n)))));
                        if (!clearBall(cc, mag(sub(cc, a)))) splitFace[i] = 1;
                    }
                    for (std::size_t i = 0; i < st.size(); ++i) {
                        if (!splitFace[i]) {
                            nt.push_back(st[i]);
                            nr.push_back(sr[i]);
                            continue;
                        }
                        const auto& t = st[i];
                        const int g = static_cast<int>(sp.size());
                        parent.push_back({t[0], t[1], t[2]});
                        sp.push_back(mul(
                            1.0 / 3, add(sp[static_cast<std::size_t>(t[0])],
                                         add(sp[static_cast<std::size_t>(t[1])], sp[static_cast<std::size_t>(t[2])]))));
                        nt.push_back({t[0], t[1], g});
                        nt.push_back({t[1], t[2], g});
                        nt.push_back({t[2], t[0], g});
                        for (int k = 0; k < 3; ++k) nr.push_back(sr[i]);
                    }
                    st.swap(nt);
                    sr.swap(nr);
                }
                for (std::uint64_t e : missingEdges) {
                    if (flipped.count(e)) continue;
                    const int a = static_cast<int>(e >> 32), b = static_cast<int>(e & 0xFFFFFFFFu);
                    const D3 m = mul(0.5, add(sp[static_cast<std::size_t>(a)], sp[static_cast<std::size_t>(b)]));
                    if (!clearBall(m, 0.5 * len(a, b))) {
                        midpointOf(a, b);
                        split = true;
                    }
                }
                if (split) splitMarked(false);
            }
            std::cout << "Conforming after " << round << " rounds: " << st.size() << " surface triangles, " << elapsed()
                      << " s\n";

            // Inside: parity of surface crossings from the super tetrahedron.
            const auto& tets = del.tets();
            const auto& P = del.points();
            stv.assign(st.size(), {0, 0, 0});
            for (std::size_t i = 0; i < st.size(); ++i) stv[i] = {st[i][0] + 4, st[i][1] + 4, st[i][2] + 4};
            sinc.build(P.size(), stv);
            side.assign(tets.size(), -1);
            std::vector<int> queue;
            for (std::size_t t = 0; t < tets.size(); ++t) {
                if (!tets[t].alive) continue;
                bool super = false;
                for (int v : tets[t].v) super = super || delaunay::Tetrahedralisation::isSuper(v);
                if (super) {
                    side[t] = 0;
                    queue.push_back(static_cast<int>(t));
                }
            }
            std::size_t nConflict = 0;
            for (std::size_t q = 0; q < queue.size(); ++q) {
                const auto t = static_cast<std::size_t>(queue[q]);
                for (int i = 0; i < 4; ++i) {
                    const int u = tets[t].n[static_cast<std::size_t>(i)];
                    if (u < 0 || !tets[static_cast<std::size_t>(u)].alive) continue;
                    const auto& f = delaunay::Tetrahedralisation::kFace[i];
                    const int s = side[t] ^ (surfaceFace(tets[t].v[static_cast<std::size_t>(f[0])],
                                                         tets[t].v[static_cast<std::size_t>(f[1])],
                                                         tets[t].v[static_cast<std::size_t>(f[2])]) >= 0
                                                 ? 1
                                                 : 0);
                    if (side[static_cast<std::size_t>(u)] < 0) {
                        side[static_cast<std::size_t>(u)] = s;
                        queue.push_back(u);
                    } else if (side[static_cast<std::size_t>(u)] != s) {
                        ++nConflict;
                    }
                }
            }
            if (nConflict)
                throw std::runtime_error("delaunayMesh: inside and outside disagree across " +
                                         std::to_string(nConflict) + " faces (surfaces crossing each other?)");

            // Slivers: of each kept tetrahedron with a dihedral angle below
            // the limit, the interior point added last (farthest out in the
            // layers, or of the lattice) is removed, and the
            // tetrahedralisation is redone (ten times at most). Moving such
            // points instead, at random or away from the sliver, made more
            // slivers than it removed.
            {
                std::vector<int> ipOf(P.size(), -1);
                for (std::size_t i = 0; i < ip.size(); ++i)
                    if (ipIndex[i] >= 0) ipOf[static_cast<std::size_t>(ipIndex[i])] = static_cast<int>(i);
                std::vector<int> drop;
                for (std::size_t t = 0; t < tets.size(); ++t) {
                    if (!tets[t].alive || side[t] != 1) continue;
                    const auto& T = tets[t];
                    auto pt = [&](int v) {
                        const auto& p = P[static_cast<std::size_t>(v)];
                        return D3{p.x, p.y, p.z};
                    };
                    if (minDihedral(pt(T.v[0]), pt(T.v[1]), pt(T.v[2]), pt(T.v[3])) >= minDihedralLimit) continue;
                    int last = -1;
                    for (int v : T.v) last = std::max(last, ipOf[static_cast<std::size_t>(v)]);
                    if (last >= 0) drop.push_back(last);
                }
                std::sort(drop.begin(), drop.end());
                drop.erase(std::unique(drop.begin(), drop.end()), drop.end());
                // Until they stop going down (removing points next to the
                // surfaces then makes new ones). Each pass costs a full tetrahedralisation; once a pass
                // finds fewer than a tenth of the first pass's points, the
                // flips below do as well (box and sphere, 1.95M cells: same
                // checkMesh in 53 s instead of 98 s; messy-CAD example: 2 of 9
                // passes, fewer angles below 20 degrees, 94 s instead of 160 s).
                if (drop.empty() || sliverPass == 10 || drop.size() >= lastDrop ||
                    (sliverPass > 0 && drop.size() * 10 < firstDrop))
                    break;
                if (sliverPass == 0) firstDrop = drop.size();
                lastDrop = drop.size();
                for (int i : drop) ipAlive[static_cast<std::size_t>(i)] = 0;
                std::cout << "Slivers: " << drop.size() << " interior points removed (pass " << sliverPass << ")\n";
            }
        }

        // Boundary faces: surface triangles, or faces left open by flat caps (below).
        std::map<std::array<int, 3>, int> capRegion;
        auto sorted3 = [](int a, int b, int c) {
            std::array<int, 3> k{a, b, c};
            std::sort(k.begin(), k.end());
            return k;
        };
        auto boundaryRegion = [&](int a, int b, int c) {
            const int sf = surfaceFace(a, b, c);
            if (sf >= 0) return sr[static_cast<std::size_t>(sf)];
            const auto it = capRegion.find(sorted3(a, b, c));
            return it == capRegion.end() ? -1 : it->second;
        };
        std::size_t nCaps = 0;

        // The mesh: kept tetrahedra as cells, after flips that raise the
        // smallest dihedral angles.
        const auto& P = del.points();
        std::vector<D3> X(P.size());
        for (std::size_t i = 0; i < P.size(); ++i) X[i] = D3{P[i].x, P[i].y, P[i].z};
        std::vector<std::array<int, 4>> cellTets;
        {
            const auto& tets = del.tets();
            for (std::size_t t = 0; t < tets.size(); ++t) {
                if (!tets[t].alive || side[t] != 1) continue;
                std::array<int, 4> v{tets[t].v[0], tets[t].v[1], tets[t].v[2], tets[t].v[3]};
                if (signedVolume(X[static_cast<std::size_t>(v[0])], X[static_cast<std::size_t>(v[1])],
                                 X[static_cast<std::size_t>(v[2])], X[static_cast<std::size_t>(v[3])]) < 0)
                    std::swap(v[0], v[1]);
                cellTets.push_back(v);
            }
        }
        if (cellTets.empty()) throw std::runtime_error("delaunayMesh: no tetrahedra inside the surfaces");
        {
            // Points of the surfaces stay where they are.
            std::vector<char> fixed(X.size(), 0);
            for (std::size_t i = 0; i < X.size() && i < sp.size() + 4; ++i) fixed[i] = 1;
            FlipMesh fm(X, std::move(fixed), std::move(cellTets));
            const double improveBelow = std::max(15.0, minDihedralLimit);
            std::size_t nFlips = 0, nMoves = 0;
            for (int round = 0; round < 8; ++round) {
                nFlips += fm.improve(improveBelow, 10);
                const std::size_t m = fm.smooth(improveBelow);
                nMoves += m;
                if (m == 0) break;
            }
            nFlips += fm.improve(improveBelow, 10);
            cellTets = fm.tets();
            X = fm.points();
            std::cout << "Flips: " << nFlips << ", points moved: " << nMoves << "\n";
        }
        std::unordered_map<std::array<int, 3>, std::array<int, 2>, Key3Hash> faceCells;
        auto faceKey = [](int a, int b, int c) {
            std::array<int, 3> k{a, b, c};
            std::sort(k.begin(), k.end());
            return k;
        };
        auto buildFaces = [&]() {
            faceCells.clear();
            for (std::size_t c = 0; c < cellTets.size(); ++c) {
                const auto& v = cellTets[c];
                for (int i = 0; i < 4; ++i) {
                    auto& f = faceCells
                                  .try_emplace(faceKey(v[(i + 1) % 4], v[(i + 2) % 4], v[(i + 3) % 4]),
                                               std::array<int, 2>{-1, -1})
                                  .first->second;
                    (f[0] < 0 ? f[0] : f[1]) = static_cast<int>(c);
                }
            }
        };
        buildFaces();
        // Flat caps: a tetrahedron of four surface points with a dihedral
        // angle below the limit and two or more faces on the boundary lies
        // flat on the surface (two triangles of a nearly flat quad and the
        // other diagonal). It is left out, and its other faces become
        // boundary faces of the region of its boundary faces.
        {
            const int nSurfacePoints = static_cast<int>(sp.size()) + 4;
            std::vector<char> gone(cellTets.size(), 0);
            for (int pass = 0; pass < 20; ++pass) {
                std::size_t nRemoved = 0;
                for (std::size_t c = 0; c < cellTets.size(); ++c) {
                    if (gone[c]) continue;
                    const auto& T = cellTets[c];
                    bool allSurface = true;
                    for (int v : T) allSurface = allSurface && v >= 4 && v < nSurfacePoints;
                    if (!allSurface) continue;
                    if (minDihedral(X[static_cast<std::size_t>(T[0])], X[static_cast<std::size_t>(T[1])],
                                    X[static_cast<std::size_t>(T[2])],
                                    X[static_cast<std::size_t>(T[3])]) >= minDihedralLimit)
                        continue;
                    int nb = 0, region = -1;
                    bool layered = false;
                    std::vector<std::array<int, 3>> inner;
                    for (int i = 0; i < 4; ++i) {
                        const int a = T[static_cast<std::size_t>((i + 1) % 4)],
                                  b = T[static_cast<std::size_t>((i + 2) % 4)],
                                  cc = T[static_cast<std::size_t>((i + 3) % 4)];
                        const auto& fc = faceCells.at(faceKey(a, b, cc));
                        const int u = fc[0] == static_cast<int>(c) ? fc[1] : fc[0];
                        if (u >= 0 && !gone[static_cast<std::size_t>(u)]) {
                            inner.push_back(faceKey(a, b, cc));
                            continue;
                        }
                        ++nb;
                        const int r = boundaryRegion(a, b, cc);
                        if (r >= 0 && layerOf[static_cast<std::size_t>(r)].n > 0) layered = true;
                        if (region < 0) region = r;
                    }
                    // Not on layered surfaces: the prisms there must meet
                    // the surface triangles as they are.
                    if (nb < 2 || region < 0 || layered) continue;
                    gone[c] = 1;
                    ++nRemoved;
                    for (const auto& k : inner) capRegion[k] = region;
                }
                nCaps += nRemoved;
                if (nRemoved == 0) break;
            }
            if (nCaps > 0) {
                std::vector<std::array<int, 4>> kept;
                for (std::size_t c = 0; c < cellTets.size(); ++c)
                    if (!gone[c]) kept.push_back(cellTets[c]);
                cellTets.swap(kept);
                buildFaces();
                std::cout << "Flat caps on the surfaces left out: " << nCaps << "\n";
            }
        }
        const label nCells = static_cast<label>(cellTets.size());
        std::vector<int> pointOf(P.size(), -1);
        std::vector<D3> mp;  // positions of m.points in double
        PolyMesh m;
        m.nCells = nCells;
        auto pid = [&](int v) {
            int& r = pointOf[static_cast<std::size_t>(v)];
            if (r < 0) {
                r = static_cast<int>(m.points.size());
                const auto& p = X[static_cast<std::size_t>(v)];
                m.points.push_back(
                    Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])});
                mp.push_back(p);
            }
            return r;
        };
        struct Face {
            label own, nei;
            std::array<int, 4> v;
            int n;
        };
        std::vector<Face> internal;
        std::vector<std::vector<std::array<int, 3>>> byPatch(patchNames_.size());
        // Prism columns: for each point of a layered surface, its points
        // from the wall (0) to the moved surface (n, the tetrahedra's
        // point). Points added on the moved surface later sit between
        // their parents in every layer.
        std::unordered_map<std::array<int, 3>, label, Key3Hash> prismAbove;  // moved triangle -> top prism
        std::vector<std::array<int, 6>> prisms;
        std::vector<int> prismRegion;
        std::vector<int> prismLayer;
        std::vector<std::vector<int>> column(sp.size());
        std::function<const std::vector<int>&(int)> columnOf;
        auto addPoint = [&](const D3& x) {
            m.points.push_back(Vec3{static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])});
            mp.push_back(x);
            return static_cast<int>(m.points.size()) - 1;
        };
        std::vector<std::vector<D3>> columnPos(sp.size());
        // A collapsed column (the layers end at the point): every level is
        // the point itself.
        std::vector<char> collapsed(sp.size(), 0);
        columnOf = [&](int v) -> const std::vector<int>& {
            auto& c = column[static_cast<std::size_t>(v)];
            if (!c.empty()) return c;
            auto& cp = columnPos[static_cast<std::size_t>(v)];
            const auto& par = parent[static_cast<std::size_t>(v)];
            bool flat = false;
            if (par[0] < 0) {
                const auto vs = static_cast<std::size_t>(v);
                if (vs >= nBase || layerSpecOf[vs] < 0)
                    throw std::runtime_error("delaunayMesh: a layered surface point without a column");
                const LayerSpec& L = layerOf[static_cast<std::size_t>(layerSpecOf[vs])];
                flat = layerThick[vs] <= 0;
                double cum = 0, f = L.first;
                cp.push_back(basePos[vs]);
                for (int k = 1; k < L.n; ++k, f *= L.ratio) {
                    cum += f;
                    cp.push_back(flat ? basePos[vs]
                                      : add(basePos[vs], mul(layerThick[vs] * cum / L.total, layerNormal[vs])));
                }
            } else {
                const int np = par[2] < 0 ? 2 : 3;
                std::size_t nl = 0;
                flat = true;
                for (int i = 0; i < np; ++i) {
                    columnOf(par[static_cast<std::size_t>(i)]);
                    nl = columnPos[static_cast<std::size_t>(par[static_cast<std::size_t>(i)])].size();
                    flat = flat && collapsed[static_cast<std::size_t>(par[static_cast<std::size_t>(i)])];
                }
                for (std::size_t k = 0; k < nl; ++k) {
                    D3 x{0, 0, 0};
                    for (int i = 0; i < np; ++i)
                        x = add(x, columnPos[static_cast<std::size_t>(par[static_cast<std::size_t>(i)])][k]);
                    cp.push_back(mul(1.0 / np, x));
                }
            }
            collapsed[static_cast<std::size_t>(v)] = flat ? 1 : 0;
            if (flat)
                c.assign(cp.size() + 1, pid(v + 4));
            else {
                for (const D3& x : cp) c.push_back(addPoint(x));
                c.push_back(pid(v + 4));
            }
            return c;
        };
        // Layered triangles whose three columns all collapsed: no prisms,
        // the tetrahedra meet the wall there.
        std::unordered_set<std::array<int, 3>, Key3Hash> bareLayered;
        std::vector<std::vector<label>> ownByPatch(patchNames_.size());
        if (anyLayers)
            for (std::size_t t = 0; t < st.size(); ++t) {
                const int r = sr[t];
                if (layerOf[static_cast<std::size_t>(r)].n == 0) continue;
                const auto& c0 = columnOf(st[t][0]);
                const auto& c1 = columnOf(st[t][1]);
                const auto& c2 = columnOf(st[t][2]);
                const int nl = static_cast<int>(c0.size()) - 1;
                if (static_cast<int>(c1.size()) - 1 != nl || static_cast<int>(c2.size()) - 1 != nl)
                    throw std::runtime_error("delaunayMesh: layer columns differ in length");
                if (c0.front() == c0.back() && c1.front() == c1.back() && c2.front() == c2.back()) {
                    bareLayered.insert(sorted3(st[t][0] + 4, st[t][1] + 4, st[t][2] + 4));
                    continue;
                }
                for (int k = 0; k < nl; ++k) {
                    prisms.push_back({c0[static_cast<std::size_t>(k)], c1[static_cast<std::size_t>(k)],
                                      c2[static_cast<std::size_t>(k)], c0[static_cast<std::size_t>(k + 1)],
                                      c1[static_cast<std::size_t>(k + 1)], c2[static_cast<std::size_t>(k + 1)]});
                    prismRegion.push_back(r);
                    prismLayer.push_back(k);
                }
                prismAbove[sorted3(st[t][0] + 4, st[t][1] + 4, st[t][2] + 4)] =
                    nCells + static_cast<label>(prisms.size()) - 1;
            }
        // A column with a collapsed corner (next to where the layers end)
        // is one cell: its layers there are pyramids or tetrahedra too flat
        // to keep apart.
        std::vector<label> prismCell(prisms.size());
        std::vector<char> mergedUp(prisms.size(), 0);  // prism i and i + 1 are one cell
        label nPrismCells = 0;
        for (std::size_t i = 0; i < prisms.size();) {
            std::size_t j = i + 1;
            while (j < prisms.size() && prismLayer[j] != 0) ++j;
            bool flat = false;
            for (int e = 0; e < 3; ++e)
                flat = flat || prisms[i][static_cast<std::size_t>(e)] == prisms[i][static_cast<std::size_t>(e + 3)];
            for (std::size_t k = i; k < j; ++k) {
                prismCell[k] = nCells + nPrismCells + (flat ? 0 : static_cast<label>(k - i));
                if (flat && k + 1 < j) mergedUp[k] = 1;
            }
            nPrismCells += flat ? 1 : static_cast<label>(j - i);
            i = j;
        }
        double dMin = 180;
        std::size_t nBelow[3] = {0, 0, 0};
        const double limits[3] = {5, minDihedralLimit, 20};
        for (label c = 0; c < nCells; ++c) {
            const auto& T = cellTets[static_cast<std::size_t>(c)];
            auto pt = [&](int v) { return X[static_cast<std::size_t>(v)]; };
            const double dh = minDihedral(pt(T[0]), pt(T[1]), pt(T[2]), pt(T[3]));
            dMin = std::min(dMin, dh);
            for (int k = 0; k < 3; ++k) nBelow[k] += dh < limits[k] ? 1 : 0;
            if (dh < 5 && std::getenv("VELA_DM_DEBUG")) {
                int ns = 0;
                for (int v : T) ns += v >= 4 && v < static_cast<int>(sp.size()) + 4 ? 1 : 0;
                int nbf = 0;
                for (int i = 0; i < 4; ++i) {
                    const auto& fc = faceCells.at(faceKey(T[static_cast<std::size_t>((i + 1) % 4)],
                                                          T[static_cast<std::size_t>((i + 2) % 4)],
                                                          T[static_cast<std::size_t>((i + 3) % 4)]));
                    nbf += fc[1] < 0 ? 1 : 0;
                }
                std::cerr << "sliver " << dh << " surfacePoints " << ns << " boundaryFaces " << nbf << " at "
                          << pt(T[0])[0] << " " << pt(T[0])[1] << " " << pt(T[0])[2] << "\n";
            }
            // Faces (v1 v2 v3), (v0 v3 v2), (v0 v1 v3), (v0 v2 v1) point out
            // of a positively oriented tetrahedron.
            static constexpr int kOut[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
            for (const auto& f : kOut) {
                const int a = T[static_cast<std::size_t>(f[0])], b = T[static_cast<std::size_t>(f[1])],
                          cc = T[static_cast<std::size_t>(f[2])];
                const std::array<int, 3> fv{pid(a), pid(b), pid(cc)};
                const auto& fc = faceCells.at(faceKey(a, b, cc));
                const int u = fc[0] == c ? fc[1] : fc[0];
                if (u >= 0) {
                    if (c < u) internal.push_back({c, u, {fv[0], fv[1], fv[2], -1}, 3});
                    continue;
                }
                const int r = boundaryRegion(a, b, cc);
                if (r < 0) throw std::runtime_error("delaunayMesh: a boundary face off the surfaces");
                if (layerOf[static_cast<std::size_t>(r)].n > 0 && !bareLayered.count(sorted3(a, b, cc))) {
                    const auto it = prismAbove.find(sorted3(a, b, cc));
                    if (it == prismAbove.end()) throw std::runtime_error("delaunayMesh: a layered face without prisms");
                    internal.push_back(
                        {c, prismCell[static_cast<std::size_t>(it->second - nCells)], {fv[0], fv[1], fv[2], -1}, 3});
                    continue;
                }
                byPatch[static_cast<std::size_t>(r)].push_back(fv);
                ownByPatch[static_cast<std::size_t>(r)].push_back(c);
            }
        }
        // Prism faces, each turned to point out of its owner (the lower
        // numbered cell).
        std::vector<std::vector<std::array<int, 3>>> prismBottom(patchNames_.size());
        std::vector<std::vector<label>> prismBottomOwner(patchNames_.size());
        if (!prisms.empty()) {
            auto centreOf = [&](const std::array<int, 6>& pr) {
                D3 x{0, 0, 0};
                for (int v : pr) x = add(x, mp[static_cast<std::size_t>(v)]);
                return mul(1.0 / 6, x);
            };
            auto areaVec = [&](const int* v, int n) {
                D3 a{0, 0, 0};
                for (int i = 1; i + 1 < n; ++i)
                    a = add(a, cross(sub(mp[static_cast<std::size_t>(v[i])], mp[static_cast<std::size_t>(v[0])]),
                                     sub(mp[static_cast<std::size_t>(v[i + 1])], mp[static_cast<std::size_t>(v[0])])));
                return a;
            };
            auto faceCentre = [&](const int* v, int n) {
                D3 x{0, 0, 0};
                for (int i = 0; i < n; ++i) x = add(x, mp[static_cast<std::size_t>(v[i])]);
                return mul(1.0 / n, x);
            };
            // Out of cell centre `cc`: reverse if it points in.
            auto orientOut = [&](std::array<int, 4>& v, int n, const D3& cc) {
                if (dot(areaVec(v.data(), n), sub(faceCentre(v.data(), n), cc)) < 0)
                    std::reverse(v.begin(), v.begin() + n);
            };
            std::unordered_map<std::uint64_t, label> sideFace;  // (edge, layer) -> first prism's index
            for (std::size_t i = 0; i < prisms.size(); ++i) {
                const auto& pr = prisms[i];
                const label c = prismCell[i];
                const D3 cc = centreOf(pr);
                const int k = prismLayer[i];
                if (k == 0) {
                    std::array<int, 4> v{pr[0], pr[1], pr[2], -1};
                    orientOut(v, 3, cc);
                    prismBottom[static_cast<std::size_t>(prismRegion[i])].push_back({v[0], v[1], v[2]});
                    prismBottomOwner[static_cast<std::size_t>(prismRegion[i])].push_back(c);
                }
                // The next layer up is the next prism of this column.
                if (i + 1 < prisms.size() && prismLayer[i + 1] == k + 1 && !mergedUp[i]) {
                    std::array<int, 4> v{pr[3], pr[4], pr[5], -1};
                    orientOut(v, 3, cc);
                    internal.push_back({c, prismCell[i + 1], v, 3});
                }
                for (int e = 0; e < 3; ++e) {
                    const int a0 = pr[static_cast<std::size_t>(e)], b0 = pr[static_cast<std::size_t>((e + 1) % 3)];
                    const int a1 = pr[static_cast<std::size_t>(e + 3)],
                              b1 = pr[static_cast<std::size_t>((e + 1) % 3 + 3)];
                    // Both ends collapsed: no side; one: a triangle.
                    if (a0 == a1 && b0 == b1) continue;
                    const std::uint64_t key = (static_cast<std::uint64_t>(std::min(a0, b0)) << 32) |
                                              static_cast<std::uint32_t>(std::max(a0, b0));
                    const auto [it, isNew] = sideFace.emplace(key, static_cast<label>(i));
                    if (isNew) continue;
                    const auto oi = static_cast<std::size_t>(it->second);
                    const label o = prismCell[oi];
                    std::array<int, 4> v{a0, b0, b1, a1};
                    int nv = 4;
                    if (a0 == a1) {
                        v = {a0, b0, b1, -1};
                        nv = 3;
                    } else if (b0 == b1) {
                        v = {a0, b0, a1, -1};
                        nv = 3;
                    }
                    orientOut(v, nv, centreOf(prisms[oi]));
                    internal.push_back({o, c, v, nv});
                    sideFace.erase(it);
                }
            }
            if (!sideFace.empty())
                throw std::runtime_error("delaunayMesh: " + std::to_string(sideFace.size()) +
                                         " prism sides without a neighbour");
            m.nCells = nCells + nPrismCells;
        }
        // Merged columns side by side share one side face per layer: those
        // are joined into one polygon (the edges they share cancel).
        struct OutFace {
            label own, nei;
            std::vector<int> v;
        };
        std::vector<OutFace> outFaces;
        outFaces.reserve(internal.size());
        {
            std::unordered_map<std::uint64_t, std::vector<std::size_t>> pairFaces;
            for (std::size_t i = 0; i < internal.size(); ++i)
                if (internal[i].own >= nCells && internal[i].nei >= nCells)
                    pairFaces[(static_cast<std::uint64_t>(internal[i].own) << 32) |
                              static_cast<std::uint32_t>(internal[i].nei)]
                        .push_back(i);
            std::vector<char> joined(internal.size(), 0);
            std::size_t nJoined = 0;
            for (const auto& [key, idx] : pairFaces) {
                if (idx.size() < 2) continue;
                std::map<std::pair<int, int>, int> edges;
                for (std::size_t i : idx) {
                    const Face& f = internal[i];
                    for (int k = 0; k < f.n; ++k)
                        ++edges[{f.v[static_cast<std::size_t>(k)], f.v[static_cast<std::size_t>((k + 1) % f.n)]}];
                }
                std::map<int, int> next;
                bool ok = true;
                for (const auto& [e, c] : edges) {
                    const auto tw = edges.find({e.second, e.first});
                    const int left = c - (tw == edges.end() ? 0 : tw->second);
                    if (left <= 0) continue;
                    if (left > 1 || next.count(e.first)) ok = false;
                    next[e.first] = e.second;
                }
                std::vector<int> loop;
                if (ok && next.size() >= 3) {
                    const int start = next.begin()->first;
                    int q = start;
                    do {
                        loop.push_back(q);
                        const auto it = next.find(q);
                        if (it == next.end()) break;
                        q = it->second;
                    } while (q != start && loop.size() <= next.size());
                    ok = loop.size() == next.size() && q == start;
                } else {
                    ok = false;
                }
                if (!ok) continue;
                outFaces.push_back({internal[idx[0]].own, internal[idx[0]].nei, loop});
                for (std::size_t i : idx) joined[i] = 1;
                ++nJoined;
            }
            for (std::size_t i = 0; i < internal.size(); ++i)
                if (!joined[i])
                    outFaces.push_back(
                        {internal[i].own, internal[i].nei,
                         std::vector<int>(internal[i].v.begin(), internal[i].v.begin() + internal[i].n)});
            if (nJoined > 0) std::cout << "Side faces between merged layer columns joined: " << nJoined << "\n";
        }
        std::sort(outFaces.begin(), outFaces.end(),
                  [](const OutFace& a, const OutFace& b) { return a.own != b.own ? a.own < b.own : a.nei < b.nei; });
        m.faceOffsets.push_back(0);
        for (const OutFace& f : outFaces) {
            for (int v : f.v) m.faceVertices.push_back(v);
            m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
            m.owner.push_back(f.own);
            m.neighbour.push_back(f.nei);
        }
        for (std::size_t p = 0; p < byPatch.size(); ++p) {
            Patch pa;
            pa.name = patchNames_[p];
            pa.type = "wall";
            pa.start = m.nFaces();
            pa.size = static_cast<label>(byPatch[p].size() + prismBottom[p].size());
            for (std::size_t i = 0; i < byPatch[p].size(); ++i) {
                for (int v : byPatch[p][i]) m.faceVertices.push_back(v);
                m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
                m.owner.push_back(ownByPatch[p][i]);
            }
            for (std::size_t i = 0; i < prismBottom[p].size(); ++i) {
                for (int v : prismBottom[p][i]) m.faceVertices.push_back(v);
                m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
                m.owner.push_back(prismBottomOwner[p][i]);
            }
            if (pa.size > 0) m.patches.push_back(pa);
        }
        if (const std::size_t nd = meshing::dropCutOffCells(m))
            std::cout << "Cells cut off from the rest of the domain: " << nd << " dropped\n";
        m.validate();
        const fs::path out = root / "constant" / "polyMesh";
        fs::create_directories(out);
        io::writePolyMesh(m, out.string(), control.writeOptions(), nullptr, "constant/polyMesh");
        std::cout << "Mesh: " << m.nCells << " cells, " << m.nFaces() << " faces, " << m.nPoints() << " points ("
                  << elapsed() << " s)\n"
                  << "  minimum dihedral angle " << dMin << " degrees; below 5: " << nBelow[0] << ", below "
                  << minDihedralLimit << ": " << nBelow[1] << ", below 20: " << nBelow[2] << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela delaunayMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
