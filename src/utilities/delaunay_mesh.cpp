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
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "delaunay_3d.hpp"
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
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary((root / "system" / "delaunayMeshDict").string(), po);
        for (const io::Entry* e : d.entries()) {
            const std::string& k = e->keyword();
            if (k != "FoamFile" && k != "geometry" && k != "cellSize" && k != "minDihedral" && k != "grading" &&
                k != "refinementRegions")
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
        auto midpointOf = [&](int a, int b) {
            auto [it, isNew] = mid.emplace(edgeKey(a, b), static_cast<int>(sp.size()));
            if (isNew) sp.push_back(mul(0.5, add(sp[static_cast<std::size_t>(a)], sp[static_cast<std::size_t>(b)])));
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
            const TriangleBins bins(sp, st, 0.5 * h);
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
            std::unordered_map<std::uint64_t, std::vector<int>> grid;
            auto cellKey = [&](const D3& p) {
                const auto u = [&](double x) {
                    return static_cast<std::uint64_t>(static_cast<std::int64_t>(std::floor(x / h)) + (1 << 20)) &
                           0x1FFFFFu;
                };
                return u(p[0]) | (u(p[1]) << 21) | (u(p[2]) << 42);
            };
            auto nearOffset = [&](const D3& p, double r) {
                for (int i = -1; i <= 1; ++i)
                    for (int j = -1; j <= 1; ++j)
                        for (int k = -1; k <= 1; ++k) {
                            const auto it = grid.find(cellKey({p[0] + i * h, p[1] + j * h, p[2] + k * h}));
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
                        grid[cellKey(q)].push_back(static_cast<int>(ip.size()));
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
                                    if (level < nLevels || !regions.empty())
                                        grid[cellKey(p)].push_back(static_cast<int>(ip.size()));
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
        int sliverPass = 0;
        std::size_t nMoved = 0;
        for (;; ++sliverPass) {
            int round = 0;
            for (;; ++round) {
                if (round == 40)
                    throw std::runtime_error("delaunayMesh: surface triangles still missing after 40 rounds, near (" +
                                             lastMissing +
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
                const PointBins pb(liveIp, h);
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
                for (std::uint64_t e : missingEdges) {
                    const int a = static_cast<int>(e >> 32), b = static_cast<int>(e & 0xFFFFFFFFu);
                    const D3 m = mul(0.5, add(sp[static_cast<std::size_t>(a)], sp[static_cast<std::size_t>(b)]));
                    if (!clearBall(m, 0.5 * len(a, b))) {
                        midpointOf(a, b);
                        split = true;
                    }
                }
                if (split) splitMarked(false);
                if (!split) {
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
                // surfaces then makes new ones).
                if (drop.empty() || sliverPass == 10 || drop.size() >= lastDrop) break;
                lastDrop = drop.size();
                for (int i : drop) ipAlive[static_cast<std::size_t>(i)] = 0;
                nMoved += drop.size();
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
                        if (region < 0) region = boundaryRegion(a, b, cc);
                    }
                    if (nb < 2 || region < 0) continue;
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
        PolyMesh m;
        m.nCells = nCells;
        auto pid = [&](int v) {
            int& r = pointOf[static_cast<std::size_t>(v)];
            if (r < 0) {
                r = static_cast<int>(m.points.size());
                const auto& p = X[static_cast<std::size_t>(v)];
                m.points.push_back(
                    Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])});
            }
            return r;
        };
        struct Face {
            label own, nei;
            std::array<int, 3> v;
        };
        std::vector<Face> internal;
        std::vector<std::vector<std::array<int, 3>>> byPatch(patchNames_.size());
        std::vector<std::vector<label>> ownByPatch(patchNames_.size());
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
                    if (c < u) internal.push_back({c, u, fv});
                    continue;
                }
                const int r = boundaryRegion(a, b, cc);
                if (r < 0) throw std::runtime_error("delaunayMesh: a boundary face off the surfaces");
                byPatch[static_cast<std::size_t>(r)].push_back(fv);
                ownByPatch[static_cast<std::size_t>(r)].push_back(c);
            }
        }
        std::sort(internal.begin(), internal.end(),
                  [](const Face& a, const Face& b) { return a.own != b.own ? a.own < b.own : a.nei < b.nei; });
        m.faceOffsets.push_back(0);
        for (const Face& f : internal) {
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
            pa.size = static_cast<label>(byPatch[p].size());
            for (std::size_t i = 0; i < byPatch[p].size(); ++i) {
                for (int v : byPatch[p][i]) m.faceVertices.push_back(v);
                m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
                m.owner.push_back(ownByPatch[p][i]);
            }
            if (pa.size > 0) m.patches.push_back(pa);
        }
        m.validate();
        const io::ControlDict control = io::readControlDict(caseDir);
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
