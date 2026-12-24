// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// vela surfaceWrap (docs/surface-wrapping.md). The input is seen only
// through triangle/cube overlap and closest-point queries, so holes,
// overlaps, duplicates, inverted or non-manifold triangles cannot break
// it: a uniform grid of cubes of the wrap size is filled from the fluid
// point through the cubes no triangle touches, the boundary of the filled
// cubes (made manifold) is the wrap, and its points are then moved onto
// the input where it is near.
#include "vela/utilities/surface_wrap.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "tri_query.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

using namespace triquery;

D3 getPoint(const io::Dictionary& d, const std::string& key) {
    const std::vector<double> v = d.get<std::vector<double>>(key);
    if (v.size() != 3) throw std::runtime_error(key + ": expected (x y z)");
    return {v[0], v[1], v[2]};
}

// Whether triangle (a, b, c) overlaps the cube of centre o and half size
// hs: no separating axis among the cube's axes, the triangle normal and
// the cross products of the triangle edges with the cube axes.
bool triCubeOverlap(const D3& o, double hs, const D3& a, const D3& b, const D3& c) {
    const D3 v[3] = {sub(a, o), sub(b, o), sub(c, o)};
    for (int k = 0; k < 3; ++k) {
        const double lo = std::min({v[0][k], v[1][k], v[2][k]}), hi = std::max({v[0][k], v[1][k], v[2][k]});
        if (lo > hs || hi < -hs) return false;
    }
    const D3 e[3] = {sub(v[1], v[0]), sub(v[2], v[1]), sub(v[0], v[2])};
    auto separated = [&](const D3& ax) {
        const double r = hs * (std::abs(ax[0]) + std::abs(ax[1]) + std::abs(ax[2]));
        const double p0 = dot(ax, v[0]), p1 = dot(ax, v[1]), p2 = dot(ax, v[2]);
        return std::min({p0, p1, p2}) > r || std::max({p0, p1, p2}) < -r;
    };
    if (separated(cross(e[0], e[1]))) return false;
    for (const D3& ei : e)
        for (int k = 0; k < 3; ++k) {
            D3 u{0, 0, 0};
            u[static_cast<std::size_t>(k)] = 1;
            if (separated(cross(u, ei))) return false;
        }
    return true;
}

// For each 2x2x2 block of cubes (bit x + 2y + 4z set when fluid): whether
// the wrap around the block's middle point is one disc, i.e. the fluid
// cubes and the other cubes of the block are each face-connected.
std::array<bool, 256> manifoldBlocks() {
    std::array<bool, 256> ok{};
    for (int m = 0; m < 256; ++m) {
        auto components = [&](bool fluid) {
            int seen = 0, n = 0;
            for (int s = 0; s < 8; ++s) {
                if ((((m >> s) & 1) != 0) != fluid || ((seen >> s) & 1)) continue;
                ++n;
                int stack[8], top = 0;
                stack[top++] = s;
                seen |= 1 << s;
                while (top) {
                    const int x = stack[--top];
                    for (int b = 0; b < 3; ++b) {
                        const int y = x ^ (1 << b);
                        if ((((m >> y) & 1) != 0) == fluid && !((seen >> y) & 1)) {
                            seen |= 1 << y;
                            stack[top++] = y;
                        }
                    }
                }
            }
            return n;
        };
        ok[static_cast<std::size_t>(m)] = components(true) <= 1 && components(false) <= 1;
    }
    return ok;
}

}  // namespace

int runSurfaceWrap(const std::vector<std::string>& args) {
    constexpr const char* kTool = "surfaceWrap";
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (a == "-help" || a == "-h" || a == "--help") {
            std::cout << "Usage: vela surfaceWrap [-case <dir>]\n"
                         "Wrap messy surfaces (holes, gaps, overlaps, sheets) in constant/triSurface into one "
                         "closed, manifold surface around the fluid, from system/surfaceWrapDict (geometry, "
                         "cellSize, locationInMesh, insidePoint, featureAngle, nSmooth, minThickness, output). "
                         "See docs/surface-wrapping.md.\n";
            return 0;
        } else {
            std::cerr << "vela surfaceWrap: unknown option " << a << " (see -help)\n";
            return 1;
        }
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        auto elapsed = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
        const fs::path root(caseDir);
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary((root / "system" / "surfaceWrapDict").string(), po);
        for (const io::Entry* e : d.entries()) {
            const std::string& k = e->keyword();
            if (k != "FoamFile" && k != "geometry" && k != "cellSize" && k != "locationInMesh" && k != "insidePoint" &&
                k != "featureAngle" && k != "nSmooth" && k != "minThickness" && k != "output")
                io::refuse(kTool, "surfaceWrapDict entry " + k);
        }
        const double h = d.get<double>("cellSize");
        if (!(h > 0)) throw std::runtime_error("surfaceWrapDict: cellSize must be positive");
        const D3 location = getPoint(d, "locationInMesh");
        const bool hasInside = d.found("insidePoint");
        const D3 insidePoint = hasInside ? getPoint(d, "insidePoint") : D3{0, 0, 0};
        const double featureAngle = d.getOrDefault<double>("featureAngle", 30.0);
        const int nSmooth = d.getOrDefault<int>("nSmooth", 10);
        const double minThickness = d.getOrDefault<double>("minThickness", 0.1 * h);
        const std::string output = d.getOrDefault<std::string>("output", "wrapped.obj");
        const std::vector<std::string> files = d.get<std::vector<std::string>>("geometry");
        if (files.empty()) throw std::runtime_error("surfaceWrapDict: geometry lists no surface");
        const fs::path triDir = root / "constant" / "triSurface";

        // The input triangles of every file, regions named <file>_<region>
        // when there is more than one file.
        std::vector<D3> pts;
        std::vector<std::array<int, 3>> tris;
        std::vector<int> triRegion;
        std::vector<std::string> regionNames;
        for (const std::string& f : files) {
            const TriSurfaceData s = readTriSurface((triDir / f).string(), kTool);
            const std::vector<std::string> names = patchNames(s);
            const int p0 = static_cast<int>(pts.size()), r0 = static_cast<int>(regionNames.size());
            const std::string stem = fs::path(f).stem().string();
            for (const std::string& n : names) regionNames.push_back(files.size() > 1 ? stem + "_" + n : n);
            for (const auto& p : s.points) pts.push_back(p);
            for (std::size_t t = 0; t < s.faces.size(); ++t) {
                tris.push_back({s.faces[t][0] + p0, s.faces[t][1] + p0, s.faces[t][2] + p0});
                triRegion.push_back(r0 + (t < s.region.size() ? s.region[t] : 0));
            }
        }
        if (tris.empty()) throw std::runtime_error("surfaceWrap: the geometry has no triangles");
        std::cout << "Input: " << tris.size() << " triangles, " << regionNames.size() << " regions\n";

        // The grid: the input's bounding box and two cubes more each way.
        D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (const auto& p : pts)
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        std::array<std::int64_t, 3> n{};
        for (int k = 0; k < 3; ++k) {
            lo[k] -= 2 * h;
            n[static_cast<std::size_t>(k)] = static_cast<std::int64_t>(std::ceil((hi[k] + 2 * h - lo[k]) / h));
        }
        const std::int64_t nx = n[0], ny = n[1], nz = n[2], nAll = nx * ny * nz;
        if (nAll > 3000000000LL)
            throw std::runtime_error("surfaceWrap: " + std::to_string(nAll) +
                                     " cubes (more than 3e9); use a larger cellSize");
        std::cout << "Grid: " << nx << " x " << ny << " x " << nz << " cubes of " << h << "\n";
        auto idx = [&](std::int64_t i, std::int64_t j, std::int64_t k) { return i + nx * (j + ny * k); };
        auto cubeOf = [&](const D3& p, std::array<std::int64_t, 3>& c) {
            for (int k = 0; k < 3; ++k) {
                c[static_cast<std::size_t>(k)] = static_cast<std::int64_t>(std::floor((p[k] - lo[k]) / h));
                if (c[static_cast<std::size_t>(k)] < 0 ||
                    c[static_cast<std::size_t>(k)] >= n[static_cast<std::size_t>(k)])
                    return false;
            }
            return true;
        };

        // Cube states (low two bits): 0 free, 1 touched or closed off, 2
        // fluid. Bits 2-4 while filling: the direction (1-6) the fill came
        // from.
        enum : std::uint8_t { kFree = 0, kSolid = 1, kFluid = 2, kStale = 3 };
        std::vector<std::uint8_t> st(static_cast<std::size_t>(nAll), kFree);
        const double hs = 0.5 * h * (1 + 1e-9);
        for (const auto& t : tris) {
            const D3 &a = pts[static_cast<std::size_t>(t[0])], &b = pts[static_cast<std::size_t>(t[1])],
                     &c = pts[static_cast<std::size_t>(t[2])];
            std::int64_t r0[3], r1[3];
            for (int k = 0; k < 3; ++k) {
                r0[k] = std::max<std::int64_t>(
                    0, static_cast<std::int64_t>(std::floor((std::min({a[k], b[k], c[k]}) - lo[k]) / h - 1e-9)));
                r1[k] = std::min<std::int64_t>(
                    n[static_cast<std::size_t>(k)] - 1,
                    static_cast<std::int64_t>(std::floor((std::max({a[k], b[k], c[k]}) - lo[k]) / h + 1e-9)));
            }
            for (std::int64_t k = r0[2]; k <= r1[2]; ++k)
                for (std::int64_t j = r0[1]; j <= r1[1]; ++j)
                    for (std::int64_t i = r0[0]; i <= r1[0]; ++i) {
                        std::uint8_t& s = st[static_cast<std::size_t>(idx(i, j, k))];
                        if (s == kSolid) continue;
                        const D3 o{lo[0] + (static_cast<double>(i) + 0.5) * h,
                                   lo[1] + (static_cast<double>(j) + 0.5) * h,
                                   lo[2] + (static_cast<double>(k) + 0.5) * h};
                        if (triCubeOverlap(o, hs, a, b, c)) s = kSolid;
                    }
        }

        // Fill from locationInMesh (or, outside the grid, from the grid's
        // edge) through free cubes, breadth first, keeping where each cube
        // was reached from.
        const std::int64_t step[6] = {-1, 1, -nx, nx, -nx * ny, nx * ny};
        auto inner = [&](std::int64_t c, int dir) {
            const std::int64_t i = c % nx, j = (c / nx) % ny, k = c / (nx * ny);
            switch (dir) {
                case 0:
                    return i > 0;
                case 1:
                    return i + 1 < nx;
                case 2:
                    return j > 0;
                case 3:
                    return j + 1 < ny;
                case 4:
                    return k > 0;
                default:
                    return k + 1 < nz;
            }
        };
        std::vector<std::int64_t> seeds;
        {
            std::array<std::int64_t, 3> c{};
            if (cubeOf(location, c)) {
                const std::int64_t s = idx(c[0], c[1], c[2]);
                if (st[static_cast<std::size_t>(s)] == kSolid)
                    throw std::runtime_error(
                        "surfaceWrap: locationInMesh is in a cube that the surface touches; "
                        "move it at least cellSize from the surface");
                seeds.push_back(s);
            } else {
                for (std::int64_t k = 0; k < nz; ++k)
                    for (std::int64_t j = 0; j < ny; ++j)
                        for (std::int64_t i = 0; i < nx; ++i)
                            if (i == 0 || j == 0 || k == 0 || i == nx - 1 || j == ny - 1 || k == nz - 1)
                                seeds.push_back(idx(i, j, k));
            }
        }
        // fill(from): cubes of state `from` reached from the seeds become
        // fluid; returns how many.
        auto fill = [&](std::uint8_t from, bool keepPath) {
            std::vector<std::int64_t> queue;
            queue.reserve(seeds.size());
            for (std::int64_t s : seeds)
                if (st[static_cast<std::size_t>(s)] == from) {
                    st[static_cast<std::size_t>(s)] = kFluid;
                    queue.push_back(s);
                }
            for (std::size_t q = 0; q < queue.size(); ++q) {
                const std::int64_t c = queue[q];
                for (int dir = 0; dir < 6; ++dir) {
                    if (!inner(c, dir)) continue;
                    const std::int64_t m = c + step[dir];
                    std::uint8_t& s = st[static_cast<std::size_t>(m)];
                    if (s != from) continue;
                    s = static_cast<std::uint8_t>(kFluid | (keepPath ? (dir + 1) << 2 : 0));
                    queue.push_back(m);
                }
            }
            return queue.size();
        };
        fill(kFree, hasInside);
        // Whether the fluid is outside the surface (the grid's edge cubes,
        // all free and connected, are reached).
        const bool outsideFluid = (st[0] & 3) == kFluid;

        // The leak check: the path from the fluid point to insidePoint.
        if (hasInside) {
            std::array<std::int64_t, 3> c{};
            if (cubeOf(insidePoint, c) && (st[static_cast<std::size_t>(idx(c[0], c[1], c[2]))] & 3) == kFluid) {
                std::vector<D3> path;
                std::int64_t m = idx(c[0], c[1], c[2]);
                for (;;) {
                    const std::int64_t i = m % nx, j = (m / nx) % ny, k = m / (nx * ny);
                    path.push_back({lo[0] + (static_cast<double>(i) + 0.5) * h,
                                    lo[1] + (static_cast<double>(j) + 0.5) * h,
                                    lo[2] + (static_cast<double>(k) + 0.5) * h});
                    const int dir = (st[static_cast<std::size_t>(m)] >> 2) - 1;
                    if (dir < 0) break;
                    m -= step[dir];
                }
                const fs::path lp = triDir / (fs::path(output).stem().string() + "_leakPath.obj");
                std::ofstream os(lp);
                os << std::setprecision(10);
                for (const D3& p : path) os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
                os << 'l';
                for (std::size_t i = 1; i <= path.size(); ++i) os << ' ' << i;
                os << '\n';
                throw std::runtime_error(
                    "surfaceWrap: insidePoint is reached from locationInMesh: the surface has a "
                    "hole wider than cellSize. The path (" +
                    std::to_string(path.size()) + " cubes) is written to " + lp.string());
            }
        }
        for (auto& s : st) s &= 3;
        for (auto& s : st)
            if (s != kFluid) s = kSolid;
        if (std::count(st.begin(), st.end(), kFluid) == 0) throw std::runtime_error("surfaceWrap: no fluid cubes");

        // Make the wrap manifold: no edge with fluid on two opposite
        // sides only, no point where the fluid or the rest touch only
        // along edges or at the point. The fluid cubes there are taken
        // out, and what the fill no longer reaches with them.
        const std::array<bool, 256> blockOk = manifoldBlocks();
        auto isFluid = [&](std::int64_t i, std::int64_t j, std::int64_t k) {
            if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return outsideFluid;
            return st[static_cast<std::size_t>(idx(i, j, k))] == kFluid;
        };
        std::size_t nRemoved = 0;
        for (int round = 0; round < 1000; ++round) {
            std::size_t changed = 0;
            auto drop = [&](std::int64_t i, std::int64_t j, std::int64_t k) {
                if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return;
                std::uint8_t& s = st[static_cast<std::size_t>(idx(i, j, k))];
                if (s == kFluid) {
                    s = kSolid;
                    ++changed;
                }
            };
            for (std::int64_t k = -1; k < nz; ++k)
                for (std::int64_t j = -1; j < ny; ++j)
                    for (std::int64_t i = -1; i < nx; ++i) {
                        int m = 0;
                        for (int b = 0; b < 8; ++b)
                            if (isFluid(i + (b & 1), j + ((b >> 1) & 1), k + ((b >> 2) & 1))) m |= 1 << b;
                        if (m == 0 || m == 255) continue;
                        // Edges of the block through its middle point: the
                        // four cubes around each (bits differing in two
                        // axes form the diagonals).
                        bool bad = !blockOk[static_cast<std::size_t>(m)];
                        for (int a = 0; a < 3 && !bad; ++a) {
                            const int b1 = 1 << ((a + 1) % 3), b2 = 1 << ((a + 2) % 3);
                            for (int s0 : {0, 1 << a}) {
                                const bool f00 = (m >> s0) & 1, f10 = (m >> (s0 | b1)) & 1,
                                           f11 = (m >> (s0 | b1 | b2)) & 1, f01 = (m >> (s0 | b2)) & 1;
                                if (f00 == f11 && f10 == f01 && f00 != f10) bad = true;
                            }
                        }
                        if (!bad) continue;
                        for (int b = 0; b < 8; ++b)
                            if ((m >> b) & 1) drop(i + (b & 1), j + ((b >> 1) & 1), k + ((b >> 2) & 1));
                        if (outsideFluid && (i < 0 || j < 0 || k < 0 || i + 1 >= nx || j + 1 >= ny || k + 1 >= nz))
                            throw std::runtime_error("surfaceWrap: the wrap would touch the grid's edge");
                    }
            if (changed == 0) break;
            nRemoved += changed;
            // Refill: fluid cubes cut off from the seeds go.
            for (auto& s : st)
                if (s == kFluid) s = kStale;
            if (fill(kStale, false) == 0)
                throw std::runtime_error("surfaceWrap: making the wrap manifold closed off locationInMesh");
            for (auto& s : st)
                if (s == kStale) {
                    s = kSolid;
                    ++nRemoved;
                }
        }
        std::cout << "Fluid cubes: " << std::count(st.begin(), st.end(), kFluid) << " (" << nRemoved
                  << " taken out to keep the wrap manifold), " << elapsed() << " s\n";

        // The wrap: faces between fluid and other cubes, as quads whose
        // normal points into the fluid.
        std::unordered_map<std::int64_t, int> pointId;
        std::vector<D3> P;
        std::vector<std::array<int, 4>> quads;
        std::vector<D3> quadNormal;
        auto latticePoint = [&](std::int64_t i, std::int64_t j, std::int64_t k) {
            const std::int64_t key = i + (nx + 1) * (j + (ny + 1) * k);
            auto [it, isNew] = pointId.emplace(key, static_cast<int>(P.size()));
            if (isNew)
                P.push_back({lo[0] + static_cast<double>(i) * h, lo[1] + static_cast<double>(j) * h,
                             lo[2] + static_cast<double>(k) * h});
            return it->second;
        };
        for (std::int64_t k = 0; k < nz; ++k)
            for (std::int64_t j = 0; j < ny; ++j)
                for (std::int64_t i = 0; i < nx; ++i) {
                    if (st[static_cast<std::size_t>(idx(i, j, k))] != kFluid) continue;
                    const std::int64_t c[3] = {i, j, k};
                    for (int a = 0; a < 3; ++a)
                        for (int side = 0; side < 2; ++side) {
                            std::int64_t o[3] = {i, j, k};
                            o[a] += side ? 1 : -1;
                            if (isFluid(o[0], o[1], o[2])) continue;
                            const int b = (a + 1) % 3, e = (a + 2) % 3;
                            std::array<int, 4> q{};
                            const int db[4] = {0, 1, 1, 0}, de[4] = {0, 0, 1, 1};
                            for (int v = 0; v < 4; ++v) {
                                std::int64_t x[3] = {c[0], c[1], c[2]};
                                x[a] += side;
                                x[b] += db[v];
                                x[e] += de[v];
                                q[static_cast<std::size_t>(v)] = latticePoint(x[0], x[1], x[2]);
                            }
                            D3 nq{0, 0, 0};
                            nq[static_cast<std::size_t>(a)] = side ? -1 : 1;
                            if (side) std::swap(q[1], q[3]);
                            quads.push_back(q);
                            quadNormal.push_back(nq);
                        }
                }
        st.clear();
        st.shrink_to_fit();
        const std::size_t nP = P.size();
        const std::vector<D3> P0 = P;
        std::cout << "Wrap: " << quads.size() << " quads, " << nP << " points\n";

        // Point neighbours (along quad edges).
        std::vector<std::vector<int>> nbr(nP);
        std::vector<std::vector<int>> quadsOf(nP);
        for (std::size_t q = 0; q < quads.size(); ++q)
            for (int v = 0; v < 4; ++v) {
                const int a = quads[q][static_cast<std::size_t>(v)],
                          b = quads[q][static_cast<std::size_t>((v + 1) % 4)];
                auto& na = nbr[static_cast<std::size_t>(a)];
                if (std::find(na.begin(), na.end(), b) == na.end()) na.push_back(b);
                auto& nb = nbr[static_cast<std::size_t>(b)];
                if (std::find(nb.begin(), nb.end(), a) == nb.end()) nb.push_back(a);
                quadsOf[static_cast<std::size_t>(a)].push_back(static_cast<int>(q));
            }

        // A quad is acceptable when its four corner triangles have area,
        // the two pairs of opposite corners agree in orientation and none
        // turns more than ~100 degrees from the cube face it came from.
        auto corner = [&](const std::vector<D3>& X, const std::array<int, 4>& q, int v) {
            const D3& p = X[static_cast<std::size_t>(q[static_cast<std::size_t>(v)])];
            return cross(sub(X[static_cast<std::size_t>(q[static_cast<std::size_t>((v + 1) % 4)])], p),
                         sub(X[static_cast<std::size_t>(q[static_cast<std::size_t>((v + 3) % 4)])], p));
        };
        // Quads across each quad edge.
        std::vector<std::array<int, 4>> quadNbr(quads.size(), {-1, -1, -1, -1});
        {
            std::unordered_map<std::uint64_t, std::pair<int, int>> edgeQuad;
            for (std::size_t q = 0; q < quads.size(); ++q)
                for (int v = 0; v < 4; ++v) {
                    int a = quads[q][static_cast<std::size_t>(v)], b = quads[q][static_cast<std::size_t>((v + 1) % 4)];
                    if (a > b) std::swap(a, b);
                    const std::uint64_t key = (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint32_t>(b);
                    auto [it, isNew] = edgeQuad.emplace(key, std::make_pair(static_cast<int>(q), v));
                    if (!isNew) {
                        quadNbr[q][static_cast<std::size_t>(v)] = it->second.first;
                        quadNbr[static_cast<std::size_t>(it->second.first)]
                               [static_cast<std::size_t>(it->second.second)] = static_cast<int>(q);
                    }
                }
        }
        auto quadUnitNormal = [&](const std::vector<D3>& X, std::size_t q) {
            D3 n{0, 0, 0};
            for (int v = 0; v < 4; ++v) n = add(n, corner(X, quads[q], v));
            const double m = mag(n);
            return m > 0 ? mul(1 / m, n) : n;
        };
        auto quadOk = [&](const std::vector<D3>& X, std::size_t q) {
            D3 c[4];
            for (int v = 0; v < 4; ++v) {
                c[v] = corner(X, quads[q], v);
                const double m = mag(c[v]);
                if (m <= 1e-6 * h * h || dot(c[v], quadNormal[q]) < -0.17 * m) return false;
            }
            if (dot(c[0], c[2]) <= 0 || dot(c[1], c[3]) <= 0) return false;
            return true;
        };

        // Feature edges of the input: edges whose triangles' normals are
        // more than featureAngle apart, sampled every h/4.
        std::vector<D3> featureSamples;
        {
            std::map<std::pair<int, int>, std::vector<int>> edgeTris;
            for (std::size_t t = 0; t < tris.size(); ++t)
                for (int v = 0; v < 3; ++v) {
                    const int a = tris[t][static_cast<std::size_t>(v)],
                              b = tris[t][static_cast<std::size_t>((v + 1) % 3)];
                    edgeTris[{std::min(a, b), std::max(a, b)}].push_back(static_cast<int>(t));
                }
            const double cosF = std::cos(featureAngle * M_PI / 180);
            auto unitNormal = [&](int t) {
                const auto& f = tris[static_cast<std::size_t>(t)];
                const D3 nn = cross(sub(pts[static_cast<std::size_t>(f[1])], pts[static_cast<std::size_t>(f[0])]),
                                    sub(pts[static_cast<std::size_t>(f[2])], pts[static_cast<std::size_t>(f[0])]));
                const double m = mag(nn);
                return m > 0 ? mul(1 / m, nn) : nn;
            };
            for (const auto& [e, ts] : edgeTris) {
                if (ts.size() != 2) continue;
                // Normals of either sense (inverted triangles are common).
                if (std::abs(dot(unitNormal(ts[0]), unitNormal(ts[1]))) >= cosF) continue;
                const D3 &a = pts[static_cast<std::size_t>(e.first)], &b = pts[static_cast<std::size_t>(e.second)];
                const int ns = std::max(1, static_cast<int>(std::ceil(mag(sub(b, a)) / (0.25 * h))));
                for (int s = 0; s <= ns; ++s)
                    featureSamples.push_back(add(a, mul(static_cast<double>(s) / ns, sub(b, a))));
            }
            std::cout << "Feature samples: " << featureSamples.size() << "\n";
        }

        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "wrap built " << elapsed() << " s\n";
        // Shrink onto the input.
        const TriangleBins bins(pts, tris, 0.5 * h);
        // Each point's distance to the input at the last step: the next
        // search goes at most 1.5 cubes further (points move at most one).
        std::vector<double> lastDist(P.size(), 3 * h);
        const double reach = 3 * h;
        const int nIter = nSmooth + 5;
        auto pointNormals = [&] {
            std::vector<D3> nn(nP, D3{0, 0, 0});
            for (std::size_t v = 0; v < nP; ++v) {
                for (int q : quadsOf[v])
                    for (int c = 0; c < 4; ++c) nn[v] = add(nn[v], corner(P, quads[static_cast<std::size_t>(q)], c));
                const double m = mag(nn[v]);
                if (m > 0) nn[v] = mul(1 / m, nn[v]);
            }
            return nn;
        };
        // Points of sheets wrapped from both sides (another point within h
        // faces the other way, less than minThickness away along the
        // normal): their target is moved minThickness/2 to their side.
        std::vector<char> thin(nP, 0);
        std::size_t nThin = 0;
        for (int it = 0; it < nIter; ++it) {
            const double w = it < nSmooth ? 0.5 : 0.0;
            if (it == nSmooth && minThickness > 0) {
                const std::vector<D3> nn = pointNormals();
                const PointBins pb(P, h);
                for (std::size_t v = 0; v < nP; ++v) {
                    pb.forNear(P[v], h, [&](int u) {
                        const auto ux = static_cast<std::size_t>(u);
                        if (!thin[v] && dot(nn[v], nn[ux]) < -0.5 &&
                            std::abs(dot(sub(P[ux], P[v]), nn[v])) < minThickness)
                            thin[v] = 1;
                    });
                    nThin += thin[v] ? 1 : 0;
                }
            }
            std::vector<D3> target(nP);
            std::vector<char> kind(nP, 0);  // 0 none, 1 surface, 2 feature
            for (std::size_t v = 0; v < nP; ++v)
                if (bins.closest(P[v], std::min(reach, lastDist[v] + 1.5 * h), target[v]) >= 0) {
                    kind[v] = 1;
                    lastDist[v] = mag(sub(target[v], P[v]));
                } else {
                    lastDist[v] = reach;
                }
            // Thin rods and plates wrapped one cube across: points facing
            // the other way whose closest input points lie less than
            // minThickness apart along the normal are thin too.
            if (it == nSmooth && minThickness > 0 && !std::getenv("VELA_WRAP_NOROD")) {
                const std::vector<D3> nn = pointNormals();
                const PointBins pb(P, h);
                for (std::size_t v = 0; v < nP; ++v) {
                    if (thin[v] || kind[v] != 1) continue;
                    pb.forNear(P[v], 1.5 * h, [&](int u) {
                        const auto ux = static_cast<std::size_t>(u);
                        if (thin[v] || kind[ux] != 1 || dot(nn[v], nn[ux]) >= -0.5 ||
                            std::abs(dot(sub(target[ux], target[v]), nn[v])) >= minThickness)
                            return;
                        // Only behind v (solid between them: a thin part).
                        // Narrow gaps between parts are left to the clearance
                        // pass at the end: offsetting them here as well
                        // crumples the wrap where both meet.
                        if (dot(sub(P[ux], P[v]), nn[v]) >= 0) return;
                        thin[v] = 1;
                        ++nThin;
                    });
                }
            }
            if (it == nSmooth && std::getenv("VELA_WRAP_PROBE")) {
                D3 c{};
                std::sscanf(std::getenv("VELA_WRAP_PROBE"), "%lf,%lf,%lf", &c[0], &c[1], &c[2]);
                const std::vector<D3> nn = pointNormals();
                for (std::size_t v = 0; v < nP; ++v)
                    if (mag(sub(P[v], c)) < 2 * h)
                        std::cerr << "probe " << v << " P " << P[v][0] << ' ' << P[v][1] << ' ' << P[v][2] << " kind "
                                  << int(kind[v]) << " thin " << int(thin[v]) << " target " << target[v][0] << ' '
                                  << target[v][1] << ' ' << target[v][2] << " n " << nn[v][0] << ' ' << nn[v][1] << ' '
                                  << nn[v][2] << '\n';
            }
            {
                const PointBins pb(P, h);
                std::vector<double> best(nP, 1e300);
                std::vector<D3> ftarget(nP);
                for (const D3& s : featureSamples) {
                    int bv = -1;
                    double bd = 0.36 * h * h;
                    pb.forNear(s, 0.6 * h, [&](int v) {
                        const D3 dd = sub(P[static_cast<std::size_t>(v)], s);
                        const double x = dot(dd, dd);
                        if (x < bd) {
                            bd = x;
                            bv = v;
                        }
                    });
                    if (bv >= 0 && bd < best[static_cast<std::size_t>(bv)]) {
                        best[static_cast<std::size_t>(bv)] = bd;
                        ftarget[static_cast<std::size_t>(bv)] = s;
                    }
                }
                // Two neighbours snapping to nearly the same edge point
                // would fold the wrap: only the nearer one snaps.
                for (std::size_t v = 0; v < nP; ++v) {
                    if (best[v] >= 1e300) continue;
                    bool keep = true;
                    for (int u : nbr[v]) {
                        const auto ux = static_cast<std::size_t>(u);
                        if (best[ux] < 1e300 && mag(sub(ftarget[ux], ftarget[v])) < 0.5 * h &&
                            (best[ux] < best[v] || (best[ux] == best[v] && ux < v)))
                            keep = false;
                    }
                    // Only where the edge is about as near as the surface
                    // (a point by a concave edge, or on a convex one):
                    // others would cross over the surface to reach it.
                    if (kind[v] == 1 && mag(sub(ftarget[v], P[v])) > mag(sub(target[v], P[v])) + 0.1 * h) keep = false;
                    if (keep) {
                        target[v] = ftarget[v];
                        kind[v] = 2;
                    }
                }
            }
            // Points whose targets nearly coincide (near the same edge or
            // corner of the input) would fold or collapse the wrap: only
            // the one nearest its target (a feature point before a surface
            // point) goes there, the others are smoothed instead. Points
            // facing opposite ways (two sides of a sheet) do not compete.
            {
                const std::vector<D3> nn = pointNormals();
                std::vector<D3> tg;
                std::vector<int> tv;
                for (std::size_t v = 0; v < nP; ++v)
                    if (kind[v]) {
                        tg.push_back(target[v]);
                        tv.push_back(static_cast<int>(v));
                    }
                const PointBins tb(tg, h);
                std::vector<char> lose(nP, 0);
                for (std::size_t i = 0; i < tg.size(); ++i) {
                    const auto v = static_cast<std::size_t>(tv[i]);
                    const double dv = mag(sub(target[v], P[v]));
                    tb.forNear(tg[i], 0.3 * h, [&](int j) {
                        const auto ux = static_cast<std::size_t>(tv[static_cast<std::size_t>(j)]);
                        if (ux == v || dot(nn[v], nn[ux]) < -0.5) return;
                        const double du = mag(sub(target[ux], P[ux]));
                        if (kind[ux] > kind[v] || (kind[ux] == kind[v] && (du < dv || (du == dv && ux < v))))
                            lose[v] = 1;
                    });
                }
                for (std::size_t v = 0; v < nP; ++v)
                    if (lose[v]) kind[v] = 0;
            }
            std::vector<D3> Q(nP);
            for (std::size_t v = 0; v < nP; ++v) {
                D3 lap{0, 0, 0};
                for (int u : nbr[v]) lap = add(lap, P[static_cast<std::size_t>(u)]);
                lap = sub(mul(1.0 / static_cast<double>(nbr[v].size()), lap), P[v]);
                if (kind[v] == 0) {
                    Q[v] = add(P[v], mul(0.5, lap));
                    continue;
                }
                D3 nn{0, 0, 0};
                for (int q : quadsOf[v])
                    for (int c = 0; c < 4; ++c) nn = add(nn, corner(P, quads[static_cast<std::size_t>(q)], c));
                const double mn = mag(nn);
                if (mn > 0) nn = mul(1 / mn, nn);
                if (thin[v])
                    target[v] = add(target[v], mul(thin[v] == 1 ? 0.5 * minThickness : -0.5 * minThickness, nn));
                D3 dd = sub(target[v], P[v]);
                const double m = mag(dd);
                if (m > h) dd = mul(h / m, dd);
                const D3 lapT = sub(lap, mul(dot(lap, nn), nn));
                Q[v] = add(P[v], add(dd, mul(kind[v] == 2 ? 0.0 : w, lapT)));
            }
            // Keep each moved point only where its quads stay acceptable.
            std::vector<D3> old = P;
            P = Q;
            for (int round = 0; round < 50; ++round) {
                std::size_t nBad = 0;
                for (std::size_t q = 0; q < quads.size(); ++q) {
                    if (quadOk(P, q)) continue;
                    for (int v : quads[q])
                        if (P[static_cast<std::size_t>(v)] != old[static_cast<std::size_t>(v)]) {
                            P[static_cast<std::size_t>(v)] = old[static_cast<std::size_t>(v)];
                            ++nBad;
                        }
                }
                if (nBad == 0) break;
            }
        }

        // Spikes: where the wrap folds back sharper than 60 degrees across
        // a quad edge (points of one quad pulled apart by different
        // targets), the quads' points move to the mean of their neighbours,
        // where their quads stay acceptable.
        std::size_t nSpikes = 0;
        for (int round = 0; round < 10; ++round) {
            std::vector<char> mv(nP, 0);
            bool any = false;
            for (std::size_t q = 0; q < quads.size(); ++q) {
                const D3 n = quadUnitNormal(P, q);
                for (int r : quadNbr[q])
                    if (r >= 0 && dot(n, quadUnitNormal(P, static_cast<std::size_t>(r))) < -0.5) {
                        for (int v : quads[q]) mv[static_cast<std::size_t>(v)] = 1;
                        any = true;
                        break;
                    }
            }
            if (!any) break;
            const std::vector<D3> old = P;
            for (std::size_t v = 0; v < nP; ++v) {
                if (!mv[v] || nbr[v].empty()) continue;
                D3 m{0, 0, 0};
                for (int u : nbr[v]) m = add(m, old[static_cast<std::size_t>(u)]);
                P[v] = mul(1.0 / static_cast<double>(nbr[v].size()), m);
                ++nSpikes;
            }
            for (int r2 = 0; r2 < 50; ++r2) {
                std::size_t nBad = 0;
                for (std::size_t q = 0; q < quads.size(); ++q) {
                    if (quadOk(P, q)) continue;
                    for (int v : quads[q])
                        if (P[static_cast<std::size_t>(v)] != old[static_cast<std::size_t>(v)]) {
                            P[static_cast<std::size_t>(v)] = old[static_cast<std::size_t>(v)];
                            ++nBad;
                        }
                }
                if (nBad == 0) break;
            }
        }
        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "spike points moved " << nSpikes << "\n";

        // Triangles: each quad split along its shorter diagonal (the other
        // where that one folds).
        auto split = [&] {
            std::vector<std::array<int, 3>> tri;
            tri.reserve(2 * quads.size());
            for (const auto& f : quads) {
                auto pt = [&](int v) { return P[static_cast<std::size_t>(f[static_cast<std::size_t>(v)])]; };
                if (mag(sub(pt(2), pt(0))) <= mag(sub(pt(3), pt(1)))) {
                    tri.push_back({f[0], f[1], f[2]});
                    tri.push_back({f[0], f[2], f[3]});
                } else {
                    tri.push_back({f[1], f[2], f[3]});
                    tri.push_back({f[1], f[3], f[0]});
                }
            }
            return tri;
        };
        auto triNormal = [&](const std::array<int, 3>& t) {
            return cross(sub(P[static_cast<std::size_t>(t[1])], P[static_cast<std::size_t>(t[0])]),
                         sub(P[static_cast<std::size_t>(t[2])], P[static_cast<std::size_t>(t[0])]));
        };
        auto centre = [&](const std::array<int, 3>& t) {
            return mul(1.0 / 3, add(P[static_cast<std::size_t>(t[0])],
                                    add(P[static_cast<std::size_t>(t[1])], P[static_cast<std::size_t>(t[2])])));
        };

        // Self-intersections: triangles with an edge crossing another
        // triangle that shares no point with it.
        auto crossing = [&](const std::vector<std::array<int, 3>>& tri) {
            std::vector<char> hitT(tri.size(), 0);
            std::vector<D3> cs(tri.size());
            for (std::size_t t = 0; t < tri.size(); ++t) cs[t] = centre(tri[t]);
            const PointBins pb(cs, 2 * h);
            for (std::size_t t = 0; t < tri.size(); ++t) {
                const auto& a = tri[t];
                double r = 0;
                for (int v : a) r = std::max(r, mag(sub(P[static_cast<std::size_t>(v)], cs[t])));
                pb.forNear(cs[t], r + 2 * h, [&](int u) {
                    if (static_cast<std::size_t>(u) == t) return;
                    const auto& b = tri[static_cast<std::size_t>(u)];
                    for (int x : a)
                        for (int y : b)
                            if (x == y) return;
                    for (int v = 0; v < 3; ++v)
                        if (segmentCrossesTriangle(
                                P[static_cast<std::size_t>(a[static_cast<std::size_t>(v)])],
                                P[static_cast<std::size_t>(a[static_cast<std::size_t>((v + 1) % 3)])],
                                P[static_cast<std::size_t>(b[0])], P[static_cast<std::size_t>(b[1])],
                                P[static_cast<std::size_t>(b[2])])) {
                            hitT[t] = hitT[static_cast<std::size_t>(u)] = 1;
                            return;
                        }
                });
            }
            return hitT;
        };
        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "shrink done " << elapsed() << " s\n";
        // Untangle: where triangles cross, their points (and neighbours)
        // move halfway back to the cube surface, which does not cross
        // itself, and after five rounds all the way.
        std::vector<std::array<int, 3>> out;
        std::size_t nCross = 0, nUntangled = 0;
        for (int round = 0;; ++round) {
            out = split();
            const std::vector<char> hitT = crossing(out);
            nCross = static_cast<std::size_t>(std::count(hitT.begin(), hitT.end(), 1));
            if (nCross == 0 || round == 8) break;
            std::vector<char> mv(nP, 0);
            for (std::size_t t = 0; t < out.size(); ++t)
                if (hitT[t])
                    for (int v : out[t]) {
                        mv[static_cast<std::size_t>(v)] = 1;
                        for (int u : nbr[static_cast<std::size_t>(v)]) mv[static_cast<std::size_t>(u)] = 1;
                    }
            for (std::size_t v = 0; v < nP; ++v)
                if (mv[v]) {
                    P[v] = round < 5 ? mul(0.5, add(P[v], P0[v])) : P0[v];
                    ++nUntangled;
                }
            for (int r2 = 0; r2 < 50; ++r2) {
                std::size_t nBad = 0;
                for (std::size_t q = 0; q < quads.size(); ++q) {
                    if (quadOk(P, q)) continue;
                    for (int v : quads[q])
                        if (P[static_cast<std::size_t>(v)] != P0[static_cast<std::size_t>(v)]) {
                            P[static_cast<std::size_t>(v)] = P0[static_cast<std::size_t>(v)];
                            ++nBad;
                        }
                }
                if (nBad == 0) break;
            }
        }
        // Short edges: thin strips of triangles where the wrap turns round
        // a feature edge give meshers needle cells. Edges shorter than a
        // quarter cube collapse (shortest first) where the surface stays
        // manifold (the two points share exactly two neighbours) and no
        // triangle around turns more than 30 degrees or becomes a sliver;
        // the point goes to whichever of the two ends or the middle turns
        // triangles least. If that makes triangles cross, all collapses are
        // undone.
        std::size_t nCollapsed = 0;
        if (nCross == 0) {
            const std::vector<D3> keepP = P;
            const std::vector<std::array<int, 3>> keepOut = out;
            std::vector<std::vector<int>> vtri(P.size());
            for (std::size_t t = 0; t < out.size(); ++t)
                for (int v : out[t]) vtri[static_cast<std::size_t>(v)].push_back(static_cast<int>(t));
            std::vector<char> triAlive(out.size(), 1);
            auto unitNormal = [&](const D3& a, const D3& b, const D3& c) {
                D3 n = cross(sub(b, a), sub(c, a));
                const double m = mag(n);
                return m > 0 ? mul(1 / m, n) : n;
            };
            auto minAngle = [](const D3& a, const D3& b, const D3& c) {
                auto ang = [](const D3& p, const D3& q, const D3& r) {
                    const D3 u = sub(q, p), w = sub(r, p);
                    const double l = mag(u) * mag(w);
                    return l > 0 ? std::acos(std::clamp(dot(u, w) / l, -1.0, 1.0)) * 180 / M_PI : 0.0;
                };
                return std::min({ang(a, b, c), ang(b, c, a), ang(c, a, b)});
            };
            // Once no edge collapses any more, edges shorter than 0.15 of
            // a cube (tiny features the cubes cannot resolve) collapse where
            // triangles turn up to 75 degrees and keep angles of 1 degree.
            bool relaxed = false;
            for (int pass = 0; pass < 10; ++pass) {
                std::vector<std::pair<double, std::array<int, 2>>> edges;
                for (std::size_t t = 0; t < out.size(); ++t) {
                    if (!triAlive[t]) continue;
                    for (int k = 0; k < 3; ++k) {
                        const int a = out[t][static_cast<std::size_t>(k)],
                                  b = out[t][static_cast<std::size_t>((k + 1) % 3)];
                        if (a > b) continue;
                        const double l = mag(sub(P[static_cast<std::size_t>(a)], P[static_cast<std::size_t>(b)]));
                        if (l < (relaxed ? 0.15 : 0.25) * h) edges.push_back({l, {a, b}});
                    }
                }
                std::sort(edges.begin(), edges.end());
                std::size_t nPass = 0;
                for (const auto& [len, e] : edges) {
                    const int a = e[0], b = e[1];
                    std::vector<int> shared, others;
                    for (int t : vtri[static_cast<std::size_t>(a)]) {
                        if (!triAlive[static_cast<std::size_t>(t)]) continue;
                        const auto& f = out[static_cast<std::size_t>(t)];
                        if (std::find(f.begin(), f.end(), b) != f.end())
                            shared.push_back(t);
                        else
                            others.push_back(t);
                    }
                    if (shared.size() != 2) continue;
                    for (int t : vtri[static_cast<std::size_t>(b)])
                        if (triAlive[static_cast<std::size_t>(t)] &&
                            std::find(shared.begin(), shared.end(), t) == shared.end())
                            others.push_back(t);
                    // Link condition: a and b have exactly two common neighbours.
                    std::vector<int> na, nb;
                    for (int t : vtri[static_cast<std::size_t>(a)])
                        if (triAlive[static_cast<std::size_t>(t)])
                            for (int v : out[static_cast<std::size_t>(t)])
                                if (v != a) na.push_back(v);
                    for (int t : vtri[static_cast<std::size_t>(b)])
                        if (triAlive[static_cast<std::size_t>(t)])
                            for (int v : out[static_cast<std::size_t>(t)])
                                if (v != b) nb.push_back(v);
                    std::sort(na.begin(), na.end());
                    na.erase(std::unique(na.begin(), na.end()), na.end());
                    std::sort(nb.begin(), nb.end());
                    nb.erase(std::unique(nb.begin(), nb.end()), nb.end());
                    std::vector<int> common;
                    std::set_intersection(na.begin(), na.end(), nb.begin(), nb.end(), std::back_inserter(common));
                    if (common.size() != 2) continue;
                    const D3 pa = P[static_cast<std::size_t>(a)], pb = P[static_cast<std::size_t>(b)];
                    const D3 cands[3] = {pa, pb, mul(0.5, add(pa, pb))};
                    double bestTurn = -2;
                    int best = -1;
                    for (int c = 0; c < 3; ++c) {
                        double worst = 1;
                        for (int t : others) {
                            const auto& f = out[static_cast<std::size_t>(t)];
                            D3 x[3], y[3];
                            for (int k = 0; k < 3; ++k) {
                                const int v = f[static_cast<std::size_t>(k)];
                                x[k] = P[static_cast<std::size_t>(v)];
                                y[k] = (v == a || v == b) ? cands[c] : x[k];
                            }
                            const double turn = dot(unitNormal(x[0], x[1], x[2]), unitNormal(y[0], y[1], y[2]));
                            if (minAngle(y[0], y[1], y[2]) < (relaxed ? 1 : 5)) worst = -2;
                            worst = std::min(worst, turn);
                        }
                        if (worst > bestTurn) {
                            bestTurn = worst;
                            best = c;
                        }
                    }
                    if (best < 0 || bestTurn < std::cos((relaxed ? 75 : 30) * M_PI / 180)) continue;
                    P[static_cast<std::size_t>(a)] = cands[best];
                    for (int t : shared) triAlive[static_cast<std::size_t>(t)] = 0;
                    for (int t : vtri[static_cast<std::size_t>(b)]) {
                        if (!triAlive[static_cast<std::size_t>(t)]) continue;
                        for (int& v : out[static_cast<std::size_t>(t)])
                            if (v == b) v = a;
                        vtri[static_cast<std::size_t>(a)].push_back(t);
                    }
                    vtri[static_cast<std::size_t>(b)].clear();
                    ++nPass;
                }
                nCollapsed += nPass;
                if (nPass == 0 && relaxed) break;
                if (nPass == 0) relaxed = !std::getenv("VELA_WRAP_NORELAX");
            }
            // Drop the collapsed triangles and the points no longer used.
            std::vector<int> newIndex(P.size(), -1);
            std::vector<D3> P2;
            std::vector<std::array<int, 3>> out2;
            for (std::size_t t = 0; t < out.size(); ++t) {
                if (!triAlive[t]) continue;
                std::array<int, 3> f = out[t];
                for (int& v : f) {
                    int& ni = newIndex[static_cast<std::size_t>(v)];
                    if (ni < 0) {
                        ni = static_cast<int>(P2.size());
                        P2.push_back(P[static_cast<std::size_t>(v)]);
                    }
                    v = ni;
                }
                out2.push_back(f);
            }
            P.swap(P2);
            out.swap(out2);
            const std::vector<char> hitT = crossing(out);
            if (std::count(hitT.begin(), hitT.end(), 1) > 0) {
                P = keepP;
                out = keepOut;
                nCollapsed = 0;
            }
        }
        // Folds: neighbouring triangles that turn more than 120 degrees
        // (a crease the wrap pinched together) leave two sides of the wrap
        // touching along an edge, which no volume mesher can fill. Their
        // points move to the mean of their neighbours where that leaves the
        // triangles around them turning less; points of triangles that
        // then cross are moved back.
        std::size_t nFoldsLeft = 0;
        const double foldDot = std::getenv("VELA_WRAP_FOLD") ? std::atof(std::getenv("VELA_WRAP_FOLD")) : -0.5;
        if (nCross == 0) {
            std::vector<std::vector<int>> vtri(P.size());
            for (std::size_t t = 0; t < out.size(); ++t)
                for (int v : out[t]) vtri[static_cast<std::size_t>(v)].push_back(static_cast<int>(t));
            auto triNormal = [&](const std::vector<D3>& X, const std::array<int, 3>& f) {
                D3 n = cross(sub(X[static_cast<std::size_t>(f[1])], X[static_cast<std::size_t>(f[0])]),
                             sub(X[static_cast<std::size_t>(f[2])], X[static_cast<std::size_t>(f[0])]));
                const double m = mag(n);
                return m > 0 ? mul(1 / m, n) : n;
            };
            std::map<std::pair<int, int>, std::array<int, 2>> edgeTri;
            for (std::size_t t = 0; t < out.size(); ++t)
                for (int k = 0; k < 3; ++k) {
                    const int a = out[t][static_cast<std::size_t>(k)],
                              b = out[t][static_cast<std::size_t>((k + 1) % 3)];
                    auto [it, fresh] =
                        edgeTri.try_emplace({std::min(a, b), std::max(a, b)}, std::array<int, 2>{-1, -1});
                    (it->second[0] < 0 ? it->second[0] : it->second[1]) = static_cast<int>(t);
                }
            // The sharpest turn between neighbouring triangles around v.
            auto worstAround = [&](const std::vector<D3>& X, std::size_t v) {
                double w = 1;
                for (int t : vtri[v]) {
                    const auto& f = out[static_cast<std::size_t>(t)];
                    const D3 n = triNormal(X, f);
                    for (int k = 0; k < 3; ++k) {
                        const int a = f[static_cast<std::size_t>(k)], b = f[static_cast<std::size_t>((k + 1) % 3)];
                        const auto& e = edgeTri.at({std::min(a, b), std::max(a, b)});
                        const int o = e[0] == t ? e[1] : e[0];
                        if (o >= 0) w = std::min(w, dot(n, triNormal(X, out[static_cast<std::size_t>(o)])));
                    }
                }
                return w;
            };
            const std::vector<D3> keepP = P;
            for (int round = 0; round < 10; ++round) {
                std::vector<char> fold(P.size(), 0);
                std::size_t nFold = 0;
                for (const auto& edgeAndTris : edgeTri) {
                    const auto& tt = edgeAndTris.second;
                    if (tt[1] < 0) continue;
                    if (dot(triNormal(P, out[static_cast<std::size_t>(tt[0])]),
                            triNormal(P, out[static_cast<std::size_t>(tt[1])])) >= foldDot)
                        continue;
                    ++nFold;
                    for (int t : tt)
                        for (int v : out[static_cast<std::size_t>(t)]) fold[static_cast<std::size_t>(v)] = 1;
                }
                nFoldsLeft = nFold;
                if (nFold == 0) break;
                std::vector<D3> Q = P;
                for (std::size_t v = 0; v < P.size(); ++v) {
                    if (!fold[v]) continue;
                    D3 m{0, 0, 0};
                    std::size_t n = 0;
                    for (int t : vtri[v])
                        for (int u : out[static_cast<std::size_t>(t)])
                            if (static_cast<std::size_t>(u) != v) {
                                m = add(m, P[static_cast<std::size_t>(u)]);
                                ++n;
                            }
                    if (n == 0) continue;
                    const D3 old = Q[v];
                    const double before = worstAround(Q, v);
                    Q[v] = mul(1.0 / static_cast<double>(n), m);
                    if (worstAround(Q, v) <= before) Q[v] = old;
                }
                P.swap(Q);
                for (int r2 = 0; r2 < 20; ++r2) {
                    const std::vector<char> hitT = crossing(out);
                    std::size_t nBack = 0;
                    for (std::size_t t = 0; t < out.size(); ++t)
                        if (hitT[t])
                            for (int v : out[t])
                                if (P[static_cast<std::size_t>(v)] != Q[static_cast<std::size_t>(v)]) {
                                    P[static_cast<std::size_t>(v)] = Q[static_cast<std::size_t>(v)];
                                    ++nBack;
                                }
                    if (nBack == 0) break;
                }
            }
            const std::vector<char> hitT = crossing(out);
            if (std::count(hitT.begin(), hitT.end(), 1) > 0) P = keepP;
        }
        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "folds left " << nFoldsLeft << "\n";
        // Flat triangles (one angle near 180 degrees) and slivers left by the
        // collapses give flat cells next to the wall: an edge is flipped
        // where that raises the smallest angle of its two triangles and the
        // surface turns no more than 20 degrees across it. Undone if
        // triangles then cross.
        std::size_t nFlipped = 0;
        if (nCross == 0) {
            const std::vector<std::array<int, 3>> keepOut = out;
            auto angleAt = [&](int a, int b, int c) {
                const D3 u = sub(P[static_cast<std::size_t>(b)], P[static_cast<std::size_t>(a)]),
                         w = sub(P[static_cast<std::size_t>(c)], P[static_cast<std::size_t>(a)]);
                const double l = mag(u) * mag(w);
                return l > 0 ? std::acos(std::clamp(dot(u, w) / l, -1.0, 1.0)) : 0.0;
            };
            auto minAngle = [&](int a, int b, int c) {
                return std::min({angleAt(a, b, c), angleAt(b, c, a), angleAt(c, a, b)});
            };
            auto normalOf = [&](int a, int b, int c) {
                D3 n = cross(sub(P[static_cast<std::size_t>(b)], P[static_cast<std::size_t>(a)]),
                             sub(P[static_cast<std::size_t>(c)], P[static_cast<std::size_t>(a)]));
                const double m = mag(n);
                return m > 0 ? mul(1 / m, n) : n;
            };
            const double cosTurn = std::cos(20 * M_PI / 180);
            for (int pass = 0; pass < 10; ++pass) {
                std::map<std::pair<int, int>, std::array<int, 2>> edgeTri;
                for (std::size_t t = 0; t < out.size(); ++t)
                    for (int k = 0; k < 3; ++k) {
                        const int a = out[t][static_cast<std::size_t>(k)],
                                  b = out[t][static_cast<std::size_t>((k + 1) % 3)];
                        auto [it, fresh] =
                            edgeTri.try_emplace({std::min(a, b), std::max(a, b)}, std::array<int, 2>{-1, -1});
                        (it->second[0] < 0 ? it->second[0] : it->second[1]) = static_cast<int>(t);
                    }
                std::vector<char> touched(out.size(), 0);
                std::size_t nPass = 0;
                for (const auto& edgeAndTris : edgeTri) {
                    const auto tt = edgeAndTris.second;
                    if (tt[1] < 0 || touched[static_cast<std::size_t>(tt[0])] ||
                        touched[static_cast<std::size_t>(tt[1])])
                        continue;
                    auto& f0 = out[static_cast<std::size_t>(tt[0])];
                    auto& f1 = out[static_cast<std::size_t>(tt[1])];
                    // f0 = (a, b, c) with the edge a -> b; f1 holds b -> a and d.
                    int k0 = 0;
                    while (k0 < 3 && !((f0[static_cast<std::size_t>(k0)] == edgeAndTris.first.first ||
                                        f0[static_cast<std::size_t>(k0)] == edgeAndTris.first.second) &&
                                       (f0[static_cast<std::size_t>((k0 + 1) % 3)] == edgeAndTris.first.first ||
                                        f0[static_cast<std::size_t>((k0 + 1) % 3)] == edgeAndTris.first.second)))
                        ++k0;
                    if (k0 == 3) continue;
                    const int a = f0[static_cast<std::size_t>(k0)], b = f0[static_cast<std::size_t>((k0 + 1) % 3)],
                              c = f0[static_cast<std::size_t>((k0 + 2) % 3)];
                    int d = -1;
                    for (int v : f1)
                        if (v != a && v != b) d = v;
                    if (d < 0 || d == c || edgeTri.count({std::min(c, d), std::max(c, d)})) continue;
                    const double before = std::min(minAngle(a, b, c), minAngle(b, a, d));
                    const double after = std::min(minAngle(a, d, c), minAngle(b, c, d));
                    if (after <= before + 1e-3) continue;
                    const D3 n0 = normalOf(a, b, c), n1 = normalOf(b, a, d);
                    const D3 m0 = normalOf(a, d, c), m1 = normalOf(b, c, d);
                    // A flat triangle's own normal means little: the turn is
                    // measured against its neighbour's.
                    const bool flat0 = minAngle(a, b, c) < 5 * M_PI / 180, flat1 = minAngle(b, a, d) < 5 * M_PI / 180;
                    if (flat0 && flat1) continue;
                    const D3 ref = flat0 ? n1 : n0;
                    if ((!flat0 && !flat1 && dot(n0, n1) < cosTurn) || dot(m0, m1) < cosTurn ||
                        dot(m0, ref) < cosTurn || dot(m1, ref) < cosTurn)
                        continue;
                    f0 = {a, d, c};
                    f1 = {b, c, d};
                    touched[static_cast<std::size_t>(tt[0])] = touched[static_cast<std::size_t>(tt[1])] = 1;
                    ++nPass;
                }
                nFlipped += nPass;
                if (nPass == 0) break;
            }
            const std::vector<char> hitT = crossing(out);
            if (std::getenv("VELA_WRAP_DEBUG"))
                std::cerr << "flips tried " << nFlipped << ", crossing " << std::count(hitT.begin(), hitT.end(), 1)
                          << "\n";
            if (std::count(hitT.begin(), hitT.end(), 1) > 0) {
                out = keepOut;
                nFlipped = 0;
            }
        }
        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "edges flipped " << nFlipped << "\n";
        // Clearance: points nearly touching a triangle of another stretch of
        // the wrap (none of its points within three edges; closer than a
        // quarter of minThickness, facing each other across a gap or back to back
        // across a sheet) move apart along their normals and towards their
        // neighbours' mean. Moves that make triangles cross are undone.
        std::size_t nCleared = 0;
        if (nCross == 0 && minThickness > 0 && !std::getenv("VELA_WRAP_NOCLEAR")) {
            std::vector<std::vector<int>> adj(P.size());
            for (const auto& f : out)
                for (int k = 0; k < 3; ++k) {
                    adj[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])].push_back(
                        f[static_cast<std::size_t>((k + 1) % 3)]);
                    adj[static_cast<std::size_t>(f[static_cast<std::size_t>((k + 1) % 3)])].push_back(
                        f[static_cast<std::size_t>(k)]);
                }
            for (auto& a : adj) {
                std::sort(a.begin(), a.end());
                a.erase(std::unique(a.begin(), a.end()), a.end());
            }
            for (int round = 0; round < 6; ++round) {
                std::vector<D3> nn(P.size(), D3{0, 0, 0});
                for (const auto& f : out) {
                    const D3 n = cross(sub(P[static_cast<std::size_t>(f[1])], P[static_cast<std::size_t>(f[0])]),
                                       sub(P[static_cast<std::size_t>(f[2])], P[static_cast<std::size_t>(f[0])]));
                    for (int v : f) nn[static_cast<std::size_t>(v)] = add(nn[static_cast<std::size_t>(v)], n);
                }
                for (auto& n : nn) {
                    const double m = mag(n);
                    if (m > 0) n = mul(1 / m, n);
                }
                const double clear = 0.25 * minThickness;
                std::vector<D3> tc(out.size());
                double rTri = 0;
                for (std::size_t t = 0; t < out.size(); ++t) {
                    tc[t] = centre(out[t]);
                    for (int v : out[t]) rTri = std::max(rTri, mag(sub(P[static_cast<std::size_t>(v)], tc[t])));
                }
                const PointBins tb(tc, clear + rTri);
                std::vector<D3> push(P.size(), D3{0, 0, 0});
                std::vector<char> moved(P.size(), 0);
                std::size_t nPairs = 0;
                std::vector<int> ring;
                for (std::size_t v = 0; v < P.size(); ++v) {
                    // Triangles facing v (closest point within clear).
                    std::vector<std::pair<int, D3>> close;
                    tb.forNear(P[v], clear + rTri, [&](int t) {
                        const auto& f = out[static_cast<std::size_t>(t)];
                        const D3& A = P[static_cast<std::size_t>(f[0])];
                        const D3& B = P[static_cast<std::size_t>(f[1])];
                        const D3& C = P[static_cast<std::size_t>(f[2])];
                        const D3 q = closestOnTriangle(P[v], A, B, C);
                        if (mag(sub(q, P[v])) >= clear || dot(nn[v], cross(sub(B, A), sub(C, A))) >= 0) return;
                        close.push_back({t, q});
                    });
                    if (close.empty()) continue;
                    ring.assign(1, static_cast<int>(v));
                    for (int depth = 0, b = 0; depth < 3; ++depth) {
                        const std::size_t e = ring.size();
                        for (std::size_t i = static_cast<std::size_t>(b); i < e; ++i)
                            for (int u : adj[static_cast<std::size_t>(ring[i])])
                                if (std::find(ring.begin(), ring.end(), u) == ring.end()) ring.push_back(u);
                        b = static_cast<int>(e);
                    }
                    double need = 0;
                    int side = 0;
                    for (const auto& [t, q] : close) {
                        bool near = false;
                        for (int u : out[static_cast<std::size_t>(t)])
                            near = near || std::find(ring.begin(), ring.end(), u) != ring.end();
                        if (near) continue;
                        const D3 d = sub(q, P[v]);
                        const double gap = mag(d);
                        if (clear - gap > need) {
                            need = clear - gap;
                            side = dot(d, nn[v]) > 0 ? -1 : 1;  // gap: back into the solid
                        }
                    }
                    if (need <= 0) continue;
                    // Along the normal, and towards the neighbours' mean
                    // (which pulls back the tips of spikes).
                    D3 mean{0, 0, 0};
                    for (int u : adj[v]) mean = add(mean, P[static_cast<std::size_t>(u)]);
                    if (!adj[v].empty()) mean = mul(1.0 / static_cast<double>(adj[v].size()), mean);
                    push[v] = add(mul(need * side, nn[v]), mul(0.5, sub(mean, P[v])));
                    moved[v] = 1;
                    ++nPairs;
                }
                if (nPairs == 0) break;
                const std::vector<D3> before = P;
                for (std::size_t v = 0; v < P.size(); ++v)
                    if (moved[v]) P[v] = add(P[v], push[v]);
                for (int r2 = 0; r2 < 20; ++r2) {
                    const std::vector<char> hitT = crossing(out);
                    std::size_t nBack = 0;
                    for (std::size_t t = 0; t < out.size(); ++t)
                        if (hitT[t])
                            for (int v : out[t])
                                if (P[static_cast<std::size_t>(v)] != before[static_cast<std::size_t>(v)]) {
                                    P[static_cast<std::size_t>(v)] = before[static_cast<std::size_t>(v)];
                                    ++nBack;
                                }
                    if (nBack == 0) break;
                }
                nCleared += nPairs;
            }
            const std::vector<char> hitT = crossing(out);
            if (std::count(hitT.begin(), hitT.end(), 1) > 0)
                throw std::runtime_error("surfaceWrap: internal error: clearance moves left triangles crossing");
        }
        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "clearance moves " << nCleared << "\n";
        if (std::getenv("VELA_WRAP_DEBUG")) std::cerr << "short edges collapsed " << nCollapsed << "\n";
        if (std::getenv("VELA_WRAP_DEBUG")) {
            const std::vector<char> hitT = crossing(out);
            for (std::size_t t = 0; t < out.size(); ++t)
                if (hitT[t]) {
                    const D3 c = centre(out[t]);
                    std::cerr << "crossing " << c[0] << ' ' << c[1] << ' ' << c[2] << '\n';
                }
        }

        // Regions: the nearest input triangle's, then lone triangles take
        // their neighbours'; triangles far from the input (sealed gaps)
        // that stay without one form the region "wrap".
        std::map<std::pair<int, int>, std::vector<int>> edgeOut;
        for (std::size_t t = 0; t < out.size(); ++t)
            for (int v = 0; v < 3; ++v) {
                const int a = out[t][static_cast<std::size_t>(v)], b = out[t][static_cast<std::size_t>((v + 1) % 3)];
                edgeOut[{std::min(a, b), std::max(a, b)}].push_back(static_cast<int>(t));
            }
        std::vector<std::array<int, 3>> triNbr(out.size(), {-1, -1, -1});
        std::size_t nNonManifold = 0, nWrongOrient = 0;
        for (const auto& edgeAndTris : edgeOut) {
            const auto& e = edgeAndTris.first;
            const auto& ts = edgeAndTris.second;
            if (ts.size() != 2) {
                ++nNonManifold;
                continue;
            }
            // Consistent orientation: the edge runs opposite ways.
            auto dirIn = [&](int t) {
                const auto& f = out[static_cast<std::size_t>(t)];
                for (int v = 0; v < 3; ++v)
                    if (f[static_cast<std::size_t>(v)] == e.first)
                        return f[static_cast<std::size_t>((v + 1) % 3)] == e.second;
                return false;
            };
            if (dirIn(ts[0]) == dirIn(ts[1])) ++nWrongOrient;
            for (int s = 0; s < 2; ++s) {
                auto& nb = triNbr[static_cast<std::size_t>(ts[static_cast<std::size_t>(s)])];
                for (int& x : nb)
                    if (x < 0) {
                        x = ts[static_cast<std::size_t>(1 - s)];
                        break;
                    }
            }
        }
        std::vector<int> region(out.size(), -1);
        std::vector<double> distance(out.size(), -1);
        for (std::size_t t = 0; t < out.size(); ++t) {
            D3 at;
            const D3 c = centre(out[t]);
            const int it = bins.closest(c, reach, at);
            if (it >= 0) {
                region[t] = triRegion[static_cast<std::size_t>(it)];
                distance[t] = mag(sub(at, c));
            }
        }
        for (int pass = 0; pass < 5; ++pass) {
            std::vector<int> next = region;
            for (std::size_t t = 0; t < out.size(); ++t) {
                const auto& nb = triNbr[t];
                if (nb[0] < 0 || nb[1] < 0 || nb[2] < 0) continue;
                const int r0 = region[static_cast<std::size_t>(nb[0])], r1 = region[static_cast<std::size_t>(nb[1])],
                          r2 = region[static_cast<std::size_t>(nb[2])];
                int maj = -2;
                if (r0 == r1 || r0 == r2)
                    maj = r0;
                else if (r1 == r2)
                    maj = r1;
                if (maj >= 0 && (region[t] < 0 || (r0 == r1 && r1 == r2))) next[t] = maj;
            }
            region.swap(next);
        }
        std::vector<std::string> outNames = regionNames;
        int wrapRegion = -1;
        for (int& r : region)
            if (r < 0) {
                if (wrapRegion < 0) {
                    wrapRegion = static_cast<int>(outNames.size());
                    outNames.push_back("wrap");
                }
                r = wrapRegion;
            }

        // Output, and the report.
        TriSurfaceData s;
        s.points = P;
        s.faces = out;
        s.region = region;
        s.regionNames = outNames;
        const fs::path op = triDir / output;
        writeTriSurface(s, op.string(), true, 10);

        double dMax = 0, dSum = 0, aWrap = 0;
        std::size_t nFar = 0, nNear = 0;
        std::vector<double> areaIn(outNames.size(), 0), areaOut(outNames.size(), 0);
        for (std::size_t t = 0; t < tris.size(); ++t) {
            const auto& f = tris[t];
            areaIn[static_cast<std::size_t>(triRegion[t])] +=
                0.5 * mag(cross(sub(pts[static_cast<std::size_t>(f[1])], pts[static_cast<std::size_t>(f[0])]),
                                sub(pts[static_cast<std::size_t>(f[2])], pts[static_cast<std::size_t>(f[0])])));
        }
        for (std::size_t t = 0; t < out.size(); ++t) {
            const double a = 0.5 * mag(triNormal(out[t]));
            areaOut[static_cast<std::size_t>(region[t])] += a;
            aWrap += a;
            if (distance[t] < 0) {
                ++nFar;
            } else {
                ++nNear;
                dMax = std::max(dMax, distance[t]);
                dSum += distance[t];
            }
        }
        std::cout << nThin << " points of sheets wrapped from both sides kept " << minThickness
                  << " (minThickness) apart\n";
        std::cout << "Output " << op.string() << ": " << out.size() << " triangles, " << P.size() << " points, "
                  << outNames.size() << " regions\n";
        std::cout << "  closed and manifold: " << (nNonManifold == 0 && nWrongOrient == 0 ? "yes" : "NO") << " ("
                  << nNonManifold << " edges not shared by exactly two triangles, " << nWrongOrient
                  << " edges with triangles facing different ways)\n";
        std::cout << "  triangles crossing another: " << nCross << " (" << nUntangled
                  << " point moves back towards the cube surface to untangle)\n";
        std::cout << "  distance of triangle centres from the input: max " << dMax << " (" << dMax / h
                  << " cellSize), mean " << (nNear ? dSum / static_cast<double>(nNear) : 0.0) << "; " << nFar
                  << " triangles more than " << reach << " away (sealed gaps)\n";
        std::cout << "  area by region (input, wrap):\n";
        for (std::size_t r = 0; r < outNames.size(); ++r)
            std::cout << "    " << outNames[r] << ' ' << areaIn[r] << ' ' << areaOut[r] << '\n';
        std::cout << "  total wrap area " << aWrap << "\nEnd (" << elapsed() << " s)\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceWrap):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
