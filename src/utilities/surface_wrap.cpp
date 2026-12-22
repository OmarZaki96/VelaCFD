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
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

using D3 = std::array<double, 3>;

D3 sub(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
D3 add(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
D3 mul(double s, const D3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
D3 cross(const D3& a, const D3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const D3& a) { return std::sqrt(dot(a, a)); }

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

// The point of triangle (a, b, c) closest to p (Voronoi regions of the
// vertices, edges and face).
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
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) return add(b, mul((d4 - d3) / ((d4 - d3) + (d5 - d6)), sub(c, b)));
    const double s = 1 / (va + vb + vc);
    return add(a, add(mul(vb * s, ab), mul(vc * s, ac)));
}

// Whether segment pq crosses triangle (a, b, c) strictly inside both.
bool segmentCrossesTriangle(const D3& p, const D3& q, const D3& a, const D3& b, const D3& c) {
    const D3 d = sub(q, p), e1 = sub(b, a), e2 = sub(c, a);
    const D3 h = cross(d, e2);
    const double det = dot(e1, h);
    const double scale = mag(d) * mag(e1) * mag(e2);
    if (std::abs(det) <= 1e-12 * scale) return false;  // parallel or coplanar: not counted
    const double f = 1 / det;
    const D3 s = sub(p, a);
    const double u = f * dot(s, h);
    if (u <= 1e-9 || u >= 1 - 1e-9) return false;
    const D3 qq = cross(s, e1);
    const double v = f * dot(d, qq);
    if (v <= 1e-9 || u + v >= 1 - 1e-9) return false;
    const double t = f * dot(e2, qq);
    return t > 1e-9 && t < 1 - 1e-9;
}

// Spatial bins of the input triangles for closest-point queries.
class TriangleBins {
public:
    TriangleBins(const std::vector<D3>& pts, const std::vector<std::array<int, 3>>& tris, double bin)
        : pts_(pts), tris_(tris), bin_(bin), centre_(tris.size()), radius_(tris.size()) {
        for (std::size_t t = 0; t < tris.size(); ++t) {
            const D3 &a = pts[static_cast<std::size_t>(tris[t][0])], &b = pts[static_cast<std::size_t>(tris[t][1])],
                     &c = pts[static_cast<std::size_t>(tris[t][2])];
            centre_[t] = mul(1.0 / 3, add(a, add(b, c)));
            radius_[t] = std::max({mag(sub(a, centre_[t])), mag(sub(b, centre_[t])), mag(sub(c, centre_[t]))});
            D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
            for (int v : tris[t])
                for (int k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], pts[static_cast<std::size_t>(v)][k]);
                    hi[k] = std::max(hi[k], pts[static_cast<std::size_t>(v)][k]);
                }
            const auto ca = cellOf(lo), cb = cellOf(hi);
            for (std::int64_t i = ca[0]; i <= cb[0]; ++i)
                for (std::int64_t j = ca[1]; j <= cb[1]; ++j)
                    for (std::int64_t k = ca[2]; k <= cb[2]; ++k) bins_[key({i, j, k})].push_back(static_cast<int>(t));
        }
    }
    // The triangle closest to p within r (-1 if none) and the point on it:
    // bins in rings of growing distance, until the next ring is farther
    // than the best found; triangles whose bounding sphere is farther are
    // skipped.
    int closest(const D3& p, double r, D3& at) const {
        const auto c = cellOf(p);
        const auto nRing = static_cast<std::int64_t>(std::ceil(r / bin_));
        double best = r * r;
        int bt = -1;
        for (std::int64_t ring = 0; ring <= nRing; ++ring) {
            const double reach = static_cast<double>(ring - 1) * bin_;
            if (ring > 0 && reach > 0 && reach * reach > best) break;
            for (std::int64_t i = -ring; i <= ring; ++i)
                for (std::int64_t j = -ring; j <= ring; ++j)
                    for (std::int64_t k = -ring; k <= ring; ++k) {
                        if (std::max({std::abs(i), std::abs(j), std::abs(k)}) != ring) continue;
                        const auto it = bins_.find(key({c[0] + i, c[1] + j, c[2] + k}));
                        if (it == bins_.end()) continue;
                        for (int t : it->second) {
                            const auto tx = static_cast<std::size_t>(t);
                            const double dc = mag(sub(p, centre_[tx])) - radius_[tx];
                            if (dc > 0 && dc * dc > best) continue;
                            const auto& f = tris_[tx];
                            const D3 x = closestOnTriangle(p, pts_[static_cast<std::size_t>(f[0])],
                                                           pts_[static_cast<std::size_t>(f[1])],
                                                           pts_[static_cast<std::size_t>(f[2])]);
                            const D3 d = sub(x, p);
                            const double dd = dot(d, d);
                            if (dd < best || (dd == best && bt >= 0 && t < bt)) {
                                best = dd;
                                bt = t;
                                at = x;
                            }
                        }
                    }
        }
        return bt;
    }

private:
    std::array<std::int64_t, 3> cellOf(const D3& x) const {
        return {static_cast<std::int64_t>(std::floor(x[0] / bin_)), static_cast<std::int64_t>(std::floor(x[1] / bin_)),
                static_cast<std::int64_t>(std::floor(x[2] / bin_))};
    }
    static std::uint64_t key(const std::array<std::int64_t, 3>& c) {
        const auto u = [](std::int64_t x) { return static_cast<std::uint64_t>(x + (1 << 20)) & 0x1FFFFFu; };
        return u(c[0]) | (u(c[1]) << 21) | (u(c[2]) << 42);
    }
    const std::vector<D3>& pts_;
    const std::vector<std::array<int, 3>>& tris_;
    double bin_;
    std::vector<D3> centre_;
    std::vector<double> radius_;
    std::unordered_map<std::uint64_t, std::vector<int>> bins_;
};

// Bins of points (wrap vertices) for nearest-point queries.
class PointBins {
public:
    PointBins(const std::vector<D3>& pts, double bin) : pts_(pts), bin_(bin) {
        for (std::size_t i = 0; i < pts.size(); ++i) bins_[key(cellOf(pts[i]))].push_back(static_cast<int>(i));
    }
    template <class F>
    void forNear(const D3& p, double r, F&& f) const {
        const auto a = cellOf(sub(p, {r, r, r})), b = cellOf(add(p, {r, r, r}));
        for (std::int64_t i = a[0]; i <= b[0]; ++i)
            for (std::int64_t j = a[1]; j <= b[1]; ++j)
                for (std::int64_t k = a[2]; k <= b[2]; ++k) {
                    const auto it = bins_.find(key({i, j, k}));
                    if (it == bins_.end()) continue;
                    for (int v : it->second) {
                        const D3 d = sub(pts_[static_cast<std::size_t>(v)], p);
                        if (dot(d, d) <= r * r) f(v);
                    }
                }
    }

private:
    std::array<std::int64_t, 3> cellOf(const D3& x) const {
        return {static_cast<std::int64_t>(std::floor(x[0] / bin_)), static_cast<std::int64_t>(std::floor(x[1] / bin_)),
                static_cast<std::int64_t>(std::floor(x[2] / bin_))};
    }
    static std::uint64_t key(const std::array<std::int64_t, 3>& c) {
        const auto u = [](std::int64_t x) { return static_cast<std::uint64_t>(x + (1 << 20)) & 0x1FFFFFu; };
        return u(c[0]) | (u(c[1]) << 21) | (u(c[2]) << 42);
    }
    const std::vector<D3>& pts_;
    double bin_;
    std::unordered_map<std::uint64_t, std::vector<int>> bins_;
};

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
        auto quadOk = [&](const std::vector<D3>& X, std::size_t q) {
            D3 c[4];
            for (int v = 0; v < 4; ++v) {
                c[v] = corner(X, quads[q], v);
                const double m = mag(c[v]);
                if (m <= 1e-6 * h * h || dot(c[v], quadNormal[q]) < -0.17 * m) return false;
            }
            return dot(c[0], c[2]) > 0 && dot(c[1], c[3]) > 0;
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
            // Neighbours whose targets nearly coincide (both near the same
            // edge or corner of the input) would fold or collapse the wrap:
            // the one farther from its target (a feature point before a
            // surface point) is smoothed instead.
            {
                std::vector<char> lose(nP, 0);
                for (std::size_t v = 0; v < nP; ++v) {
                    if (kind[v] == 0) continue;
                    const double dv = mag(sub(target[v], P[v]));
                    for (int u : nbr[v]) {
                        const auto ux = static_cast<std::size_t>(u);
                        if (kind[ux] == 0 || mag(sub(target[ux], target[v])) >= 0.3 * h) continue;
                        const double du = mag(sub(target[ux], P[ux]));
                        if (kind[ux] > kind[v] || (kind[ux] == kind[v] && (du < dv || (du == dv && ux < v))))
                            lose[v] = 1;
                    }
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
                if (thin[v]) target[v] = add(target[v], mul(0.5 * minThickness, nn));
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
        for (const auto& [e, ts] : edgeOut) {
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
        std::cout << "Output " << op.string() << ": " << out.size() << " triangles, " << nP << " points, "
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
