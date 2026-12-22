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
                         "constant/triSurface, from system/delaunayMeshDict (geometry, cellSize, minDihedral). "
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
            if (k != "FoamFile" && k != "geometry" && k != "cellSize" && k != "minDihedral")
                io::refuse(kTool, "delaunayMeshDict entry " + k);
        }
        const double h = d.get<double>("cellSize");
        if (!(h > 0)) throw std::runtime_error("delaunayMeshDict: cellSize must be positive");
        const double minDihedralLimit = d.getOrDefault<double>("minDihedral", 10.0);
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
                        if (len(t[static_cast<std::size_t>(k)], t[static_cast<std::size_t>((k + 1) % 3)]) >
                            h * (1 + 1e-9))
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
            for (std::size_t v = 0; v < sp.size(); ++v) {
                const double l = mag(normal[v]);
                if (l <= 0 || edgeCount[v] == 0) continue;
                const double dOff = 0.8 * std::min(h, edgeSum[v] / edgeCount[v]);
                for (double sgn : {1.0, -1.0}) {
                    const D3 q = add(sp[v], mul(sgn * dOff / l, normal[v]));
                    D3 at;
                    if (bins.closest(q, 0.6 * dOff, at) >= 0 || nearOffset(q, 0.6 * dOff)) continue;
                    grid[cellKey(q)].push_back(static_cast<int>(ip.size()));
                    ip.push_back(q);
                }
            }
            const std::size_t nOffset = ip.size();
            std::cout << "Offset points: " << nOffset << "\n";
            std::array<std::int64_t, 3> n{};
            for (int k = 0; k < 3; ++k)
                n[static_cast<std::size_t>(k)] = static_cast<std::int64_t>(std::ceil((hi[k] - lo[k]) / h));
            if (static_cast<double>(n[0]) * static_cast<double>(n[1]) * static_cast<double>(n[2]) > 2e8)
                throw std::runtime_error("delaunayMesh: more than 4e8 lattice points; use a larger cellSize");
            for (int sub2 = 0; sub2 < 2; ++sub2)
                for (std::int64_t k = 0; k <= n[2]; ++k)
                    for (std::int64_t j = 0; j <= n[1]; ++j)
                        for (std::int64_t i = 0; i <= n[0]; ++i) {
                            const double o = sub2 ? 0.5 : 0.0;
                            const D3 p{lo[0] + (static_cast<double>(i) + o) * h,
                                       lo[1] + (static_cast<double>(j) + o) * h,
                                       lo[2] + (static_cast<double>(k) + o) * h};
                            if (p[0] > hi[0] || p[1] > hi[1] || p[2] > hi[2]) continue;
                            D3 at;
                            if (bins.closest(p, 1.3 * h, at) >= 0 || nearOffset(p, 0.7 * h)) continue;
                            ip.push_back(p);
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

            // Slivers: interior points of kept tetrahedra with a dihedral angle
            // below the limit move by up to 0.15 cells in a fixed pseudo-random
            // direction, and the tetrahedralisation is redone (five times at
            // most).
            {
                std::vector<int> ipOf(P.size(), -1);
                for (std::size_t i = 0; i < ip.size(); ++i)
                    if (ipIndex[i] >= 0) ipOf[static_cast<std::size_t>(ipIndex[i])] = static_cast<int>(i);
                // Interior points of slivers move by up to 0.15 cells in a fixed
                // pseudo-random direction.
                std::vector<int> move;
                for (std::size_t t = 0; t < tets.size(); ++t) {
                    if (!tets[t].alive || side[t] != 1) continue;
                    const auto& T = tets[t];
                    auto pt = [&](int v) {
                        const auto& p = P[static_cast<std::size_t>(v)];
                        return D3{p.x, p.y, p.z};
                    };
                    if (minDihedral(pt(T.v[0]), pt(T.v[1]), pt(T.v[2]), pt(T.v[3])) >= minDihedralLimit) continue;
                    for (int v : T.v)
                        if (ipOf[static_cast<std::size_t>(v)] >= 0) move.push_back(ipOf[static_cast<std::size_t>(v)]);
                }
                std::sort(move.begin(), move.end());
                move.erase(std::unique(move.begin(), move.end()), move.end());
                if (move.empty() || sliverPass == 5) break;
                const TriangleBins bins(sp, st, 0.5 * h);
                for (int i : move) {
                    std::uint64_t x = static_cast<std::uint64_t>(i) * 0xD1B54A32D192ED03ull +
                                      static_cast<std::uint64_t>(sliverPass + 1) * 0x9E3779B97F4A7C15ull;
                    D3 q = ip[static_cast<std::size_t>(i)];
                    for (int c = 0; c < 3; ++c) {
                        x ^= x >> 31;
                        x *= 0xBF58476D1CE4E5B9ull;
                        x ^= x >> 29;
                        q[c] += 0.3 * h * (static_cast<double>(x >> 11) / 9007199254740992.0 - 0.5);
                    }
                    // Not closer than a third of a cell to the surfaces.
                    D3 at;
                    if (bins.closest(q, h / 3, at) < 0) {
                        ip[static_cast<std::size_t>(i)] = q;
                        ++nMoved;
                    }
                }
                const std::size_t nMove = move.size();
                std::cout << "Slivers: " << nMove << " interior points moved (pass " << sliverPass << ")\n";
            }
        }

        // The mesh: kept tetrahedra as cells.
        const auto& tets = del.tets();
        const auto& P = del.points();
        std::vector<int> cellOf(tets.size(), -1);
        label nCells = 0;
        for (std::size_t t = 0; t < tets.size(); ++t)
            if (tets[t].alive && side[t] == 1) cellOf[t] = nCells++;
        if (nCells == 0) throw std::runtime_error("delaunayMesh: no tetrahedra inside the surfaces");
        std::vector<int> pointOf(P.size(), -1);
        PolyMesh m;
        m.nCells = nCells;
        auto pid = [&](int v) {
            int& r = pointOf[static_cast<std::size_t>(v)];
            if (r < 0) {
                r = static_cast<int>(m.points.size());
                const auto& p = P[static_cast<std::size_t>(v)];
                m.points.push_back(Vec3{static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z)});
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
        for (std::size_t t = 0; t < tets.size(); ++t) {
            if (cellOf[t] < 0) continue;
            const auto& T = tets[t];
            auto pt = [&](int v) {
                const auto& p = P[static_cast<std::size_t>(v)];
                return D3{p.x, p.y, p.z};
            };
            const double dh = minDihedral(pt(T.v[0]), pt(T.v[1]), pt(T.v[2]), pt(T.v[3]));
            dMin = std::min(dMin, dh);
            for (int k = 0; k < 3; ++k) nBelow[k] += dh < limits[k] ? 1 : 0;
            if (dh < 5 && std::getenv("VELA_DM_DEBUG")) {
                int ns = 0;
                for (int v : T.v) ns += v < static_cast<int>(sp.size()) + 4 ? 1 : 0;
                std::cerr << "sliver " << dh << " surfacePoints " << ns << "\n";
            }
            for (int i = 0; i < 4; ++i) {
                const auto& f = delaunay::Tetrahedralisation::kFace[i];
                const std::array<int, 3> fv{pid(T.v[static_cast<std::size_t>(f[0])]),
                                            pid(T.v[static_cast<std::size_t>(f[1])]),
                                            pid(T.v[static_cast<std::size_t>(f[2])])};
                const int u = T.n[static_cast<std::size_t>(i)];
                if (u >= 0 && cellOf[static_cast<std::size_t>(u)] >= 0) {
                    if (cellOf[t] < cellOf[static_cast<std::size_t>(u)])
                        internal.push_back({cellOf[t], cellOf[static_cast<std::size_t>(u)], fv});
                    continue;
                }
                const int sf = surfaceFace(T.v[static_cast<std::size_t>(f[0])], T.v[static_cast<std::size_t>(f[1])],
                                           T.v[static_cast<std::size_t>(f[2])]);
                if (sf < 0) throw std::runtime_error("delaunayMesh: a boundary face off the surfaces");
                byPatch[static_cast<std::size_t>(sr[static_cast<std::size_t>(sf)])].push_back(fv);
                ownByPatch[static_cast<std::size_t>(sr[static_cast<std::size_t>(sf)])].push_back(cellOf[t]);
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
