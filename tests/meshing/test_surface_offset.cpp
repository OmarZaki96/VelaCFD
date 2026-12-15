// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Offset surface for prism layers: a closed sphere offsets uniformly, a gap
// between two plates limits the thickness, and layers stop at open edges
// and next to triangles without layers.
#include <array>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

#include "test_util.hpp"
#include "vela/mesh/surface_offset.hpp"

using namespace vela::mesher;
using P3 = std::array<double, 3>;
using T3 = std::array<int, 3>;

namespace {

// Icosphere of radius r, outward triangles (normals into the fluid
// outside).
void icosphere(int subdiv, double r, std::vector<P3>& pts, std::vector<T3>& tris) {
    const double g = (1 + std::sqrt(5.0)) / 2;
    pts = {{-1, g, 0},  {1, g, 0},  {-1, -g, 0}, {1, -g, 0}, {0, -1, g},  {0, 1, g},
           {0, -1, -g}, {0, 1, -g}, {g, 0, -1},  {g, 0, 1},  {-g, 0, -1}, {-g, 0, 1}};
    tris = {{0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
            {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
            {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1}};
    auto unit = [&](P3 p) {
        const double m = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        return P3{r * p[0] / m, r * p[1] / m, r * p[2] / m};
    };
    for (P3& p : pts) p = unit(p);
    for (int s = 0; s < subdiv; ++s) {
        std::map<std::pair<int, int>, int> mid;
        auto m = [&](int a, int b) {
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            const auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const P3& pa = pts[static_cast<std::size_t>(a)];
            const P3& pb = pts[static_cast<std::size_t>(b)];
            pts.push_back(unit({pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2]}));
            return mid[key] = static_cast<int>(pts.size()) - 1;
        };
        std::vector<T3> next;
        for (const T3& t : tris) {
            const int a = m(t[0], t[1]), b = m(t[1], t[2]), c = m(t[2], t[0]);
            next.push_back({t[0], a, c});
            next.push_back({t[1], b, a});
            next.push_back({t[2], c, b});
            next.push_back({a, b, c});
        }
        tris.swap(next);
    }
}

double radius(const P3& p) { return std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]); }

// n x n square of unit size at height z, normal +z (up) or -z.
void plate(int n, double z, bool up, std::vector<P3>& pts, std::vector<T3>& tris) {
    const int base = static_cast<int>(pts.size());
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i) pts.push_back({static_cast<double>(i) / n, static_cast<double>(j) / n, z});
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const int a = base + j * (n + 1) + i, b = a + 1, c = a + n + 1, d = c + 1;
            if (up) {
                tris.push_back({a, b, d});
                tris.push_back({a, d, c});
            } else {
                tris.push_back({a, d, b});
                tris.push_back({a, c, d});
            }
        }
}

void run() {
    // Closed sphere: every vertex moves out by the wanted thickness.
    {
        std::vector<P3> pts;
        std::vector<T3> tris;
        icosphere(3, 0.5, pts, tris);
        std::vector<double> th(pts.size(), 0.05);
        OffsetStats st;
        const auto q = offsetSurface(pts, tris, std::vector<char>(tris.size(), 1), th, OffsetSettings{}, st);
        CHECK(st.stopped == 0 && st.gapLimited == 0 && st.flipPasses == 0);
        for (const P3& p : q) CHECK_NEAR(radius(p), 0.55, 2e-4);
    }
    // Two plates 0.1 apart facing each other: thickness limited to
    // maxGapFraction of the gap (inside, away from the open edges).
    {
        std::vector<P3> pts;
        std::vector<T3> tris;
        plate(10, 0.0, true, pts, tris);
        plate(10, 0.1, false, pts, tris);
        std::vector<double> th(pts.size(), 0.2);
        OffsetSettings set;
        set.nSmoothThickness = 0;
        set.maxSlope = 0;
        OffsetStats st;
        const auto q = offsetSurface(pts, tris, std::vector<char>(tris.size(), 1), th, set, st);
        CHECK(st.gapLimited > 0);
        for (std::size_t v = 0; v < pts.size(); ++v) {
            const bool edge = pts[v][0] == 0 || pts[v][0] == 1 || pts[v][1] == 0 || pts[v][1] == 1;
            if (edge) {
                CHECK(th[v] == 0);  // open edge
            } else {
                CHECK_NEAR(th[v], 0.04, 1e-12);
                CHECK_NEAR(std::abs(q[v][2] - pts[v][2]), 0.04, 1e-12);
            }
        }
    }
    // One plate, half of it without layers: layers stop at the boundary
    // and taper inside.
    {
        std::vector<P3> pts;
        std::vector<T3> tris;
        plate(10, 0.0, true, pts, tris);
        std::vector<char> lay(tris.size(), 0);
        for (std::size_t t = 0; t < tris.size(); ++t) {
            double x = 0;
            for (int j = 0; j < 3; ++j) x += pts[static_cast<std::size_t>(tris[t][j])][0];
            lay[t] = x / 3 > 0.5;
        }
        std::vector<double> th(pts.size(), 0.05);
        OffsetStats st;
        offsetSurface(pts, tris, lay, th, OffsetSettings{}, st);
        for (std::size_t v = 0; v < pts.size(); ++v) {
            if (pts[v][0] <= 0.5 + 1e-12 || pts[v][0] == 1 || pts[v][1] == 0 || pts[v][1] == 1) CHECK(th[v] == 0);
            CHECK(th[v] <= 0.05);
        }
        CHECK_NEAR(th[static_cast<std::size_t>(5 * 11 + 8)], 0.05, 0.02);  // (0.8, 0.5): inside, tapered
        CHECK(th[static_cast<std::size_t>(5 * 11 + 6)] < th[static_cast<std::size_t>(5 * 11 + 8)]);
    }
    // The slope limit alone: thickness at most maxSlope times the distance
    // along the surface to a vertex without layers.
    {
        std::vector<P3> pts;
        std::vector<T3> tris;
        plate(10, 0.0, true, pts, tris);
        std::vector<char> lay(tris.size(), 0);
        for (std::size_t t = 0; t < tris.size(); ++t) {
            double x = 0;
            for (int j = 0; j < 3; ++j) x += pts[static_cast<std::size_t>(tris[t][j])][0];
            lay[t] = x / 3 > 0.5;
        }
        std::vector<double> th(pts.size(), 0.05);
        OffsetSettings set;
        set.nSmoothThickness = 0;
        set.maxSlope = 0.25;
        OffsetStats st;
        offsetSurface(pts, tris, lay, th, set, st);
        CHECK_NEAR(th[static_cast<std::size_t>(5 * 11 + 6)], 0.025, 1e-12);  // (0.6, 0.5): 0.1 from the stop
        CHECK_NEAR(th[static_cast<std::size_t>(5 * 11 + 8)], 0.05, 1e-12);   // (0.8, 0.5): 0.2 from the edge
        CHECK_NEAR(th[static_cast<std::size_t>(5 * 11 + 9)], 0.025, 1e-12);  // (0.9, 0.5)
    }
}

}  // namespace

VELA_TEST_MAIN(run)
