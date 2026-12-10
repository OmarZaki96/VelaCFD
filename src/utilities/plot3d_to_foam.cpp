// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela plot3dToFoam`: converts an ASCII (formatted) PLOT3D grid as
// OpenFOAM v1912's plot3dToFoam does.
//
// Reading (a token stream; // and /* */ comments skipped): the block count
// (1 with -singleBlock), then "nx ny nz" per block ("nx ny" with -2D), then
// per block all x, all y, all z (with -2D the points are doubled, z = 0 and
// z = thickness) and, unless -noBlank, one blanking value per point (read,
// ignored). Points are i fastest, then j, then k.
//
// Each block's handedness comes from its first cell whose three spanning
// edges are longer than 1e-15: right-handed when (x ^ y) . z > 0 (also
// when no such cell exists). Cells are (i,j,k) .. (i,j+1,k+1) in i, j, k
// order, a left-handed block's with the k+1 layer as the bottom.
//
// All points are merged as OpenFOAM's mergePoints does with tolerance
// 1e-15 about the origin: numbered in increasing order of their squared
// distance from the origin (stable), a merged point taking the
// coordinates of its last occurrence. -scale multiplies the merged points
// (when it differs from 1 by more than 1e-15). The cells are hexahedra
// collapsed through OpenFOAM's shape matcher, which renumbers a hex
// (0..7) as (0 3 7 4 1 2 6 5); every boundary face goes to defaultFaces
// (type wall).
//
// Refused: cells with coincident corners (OpenFOAM collapses them to
// prisms, pyramids, wedges, ...).
#include "vela/utilities/plot3d_to_foam.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace vela::utilities {

namespace {

constexpr double kSmall = 1e-15;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("plot3dToFoam: " + msg); }

// Whitespace-separated tokens with C++ comments removed.
class TokenStream {
public:
    explicit TokenStream(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) fail("cannot open " + path);
        std::ostringstream s;
        s << in.rdbuf();
        text_ = s.str();
    }
    std::string next() {
        for (;;) {
            while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
            if (text_.compare(pos_, 2, "//") == 0) {
                pos_ = text_.find('\n', pos_);
                if (pos_ == std::string::npos) pos_ = text_.size();
                continue;
            }
            if (text_.compare(pos_, 2, "/*") == 0) {
                const auto e = text_.find("*/", pos_ + 2);
                if (e == std::string::npos) fail("unterminated comment");
                pos_ = e + 2;
                continue;
            }
            break;
        }
        if (pos_ >= text_.size()) fail("unexpected end of file");
        const std::size_t b = pos_;
        while (pos_ < text_.size() && !std::isspace(static_cast<unsigned char>(text_[pos_])) &&
               text_.compare(pos_, 2, "//") != 0 && text_.compare(pos_, 2, "/*") != 0)
            ++pos_;
        return text_.substr(b, pos_ - b);
    }
    label lab() {
        const std::string t = next();
        char* end = nullptr;
        const long long v = std::strtoll(t.c_str(), &end, 10);
        if (*end != '\0') fail("expected a label, found '" + t + "'");
        return static_cast<label>(v);
    }
    double num() {
        const std::string t = next();
        char* end = nullptr;
        const double v = std::strtod(t.c_str(), &end);
        if (*end != '\0') fail("expected a number, found '" + t + "'");
        return v;
    }

private:
    std::string text_;
    std::size_t pos_ = 0;
};

double magV(const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }

struct Block {
    label xDim = 0, yDim = 0, zDim = 0;  // cells per direction
    std::vector<Vec3> points;
    bool right = true;
    label vtx(label a, label b, label c) const { return a + b * (xDim + 1) + c * (xDim + 1) * (yDim + 1); }
};

}  // namespace

int runPlot3dToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", file;
    double scale = 1, twoD = -1;
    bool readBlank = true, singleBlock = false;
    try {
        auto number = [&](std::size_t& i, const std::string& opt) {
            if (i + 1 >= argv.size()) fail("option " + opt + " needs a value");
            const std::string& v = argv[++i];
            char* end = nullptr;
            const double d = std::strtod(v.c_str(), &end);
            if (v.empty() || *end) fail("option " + opt + ": bad number " + v);
            return d;
        };
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-scale") {
                scale = number(i, s);
            } else if (s == "-2D") {
                twoD = number(i, s);
            } else if (s == "-noBlank") {
                readBlank = false;
            } else if (s == "-singleBlock") {
                singleBlock = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela plot3dToFoam [-case <dir>] [-scale <f>] [-noBlank] [-singleBlock]\n"
                             "                         [-2D <thickness>] <PLOT3D geom file>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!file.empty()) fail("more than one file given");
                file = s;
            }
        }
        if (file.empty()) fail("no PLOT3D file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        TokenStream ts(file);

        const label nBlock = singleBlock ? 1 : ts.lab();
        if (nBlock < 0) fail("negative block count");
        std::cout << "Reading " << nBlock << " blocks\n";
        std::vector<Block> blocks(static_cast<std::size_t>(nBlock));
        for (Block& b : blocks) {
            const label nx = ts.lab(), ny = ts.lab(), nz = twoD > 0 ? 2 : ts.lab();
            if (nx < 1 || ny < 1 || nz < 1) fail("bad block size");
            b.xDim = nx - 1;
            b.yDim = ny - 1;
            b.zDim = nz - 1;
            b.points.resize(static_cast<std::size_t>(nx * ny * nz));
        }
        for (Block& b : blocks) {
            std::size_t n = b.points.size();
            if (twoD > 0) n /= 2;
            for (std::size_t i = 0; i < n; ++i) b.points[i].x = ts.num();
            for (std::size_t i = 0; i < n; ++i) b.points[i].y = ts.num();
            if (twoD > 0) {
                for (std::size_t i = 0; i < n; ++i) {
                    b.points[i + n] = b.points[i];
                    b.points[i].z = 0;
                    b.points[i + n].z = twoD;
                }
            } else {
                for (std::size_t i = 0; i < n; ++i) b.points[i].z = ts.num();
            }
            if (readBlank)
                for (std::size_t i = 0; i < n; ++i) ts.num();
            // Handedness from the first cell with three non-zero edges.
            bool found = false;
            for (label k = 0; k < b.zDim && !found; ++k)
                for (label j = 0; j < b.yDim && !found; ++j)
                    for (label i = 0; i < b.xDim && !found; ++i) {
                        const Vec3& o = b.points[static_cast<std::size_t>(b.vtx(i, j, k))];
                        const Vec3 x = b.points[static_cast<std::size_t>(b.vtx(i + 1, j, k))] - o;
                        const Vec3 y = b.points[static_cast<std::size_t>(b.vtx(i, j + 1, k))] - o;
                        const Vec3 z = b.points[static_cast<std::size_t>(b.vtx(i, j, k + 1))] - o;
                        if (magV(x) > kSmall && magV(y) > kSmall && magV(z) > kSmall) {
                            const Vec3 c{x.y * y.z - x.z * y.y, x.z * y.x - x.x * y.z, x.x * y.y - x.y * y.x};
                            b.right = c.x * z.x + c.y * z.y + c.z * z.z > 0;
                            found = true;
                        }
                    }
            std::cout << (b.right ? "Right-handed block.\n" : "Left-handed block.\n");
        }

        // All block points, merged.
        std::vector<Vec3> all;
        std::vector<label> offset;
        for (const Block& b : blocks) {
            offset.push_back(static_cast<label>(all.size()));
            all.insert(all.end(), b.points.begin(), b.points.end());
        }
        const std::size_t n = all.size();
        std::vector<label> pointMap(n, -1);
        std::vector<Vec3> points;
        if (n > 0) {
            std::vector<double> mag2(n);
            for (std::size_t i = 0; i < n; ++i)
                mag2[i] = all[i].x * all[i].x + all[i].y * all[i].y + all[i].z * all[i].z;
            std::vector<std::size_t> order(n);
            std::iota(order.begin(), order.end(), std::size_t{0});
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
            const double tolSqr = kSmall * kSmall;
            label next = 0;
            pointMap[order[0]] = next++;
            for (std::size_t si = 1; si < n; ++si) {
                const std::size_t pi = order[si];
                const Vec3& p = all[pi];
                const double sortedTol = 2 * kSmall * (std::abs(p.x) + std::abs(p.y) + std::abs(p.z));
                label eq = -1;
                for (std::size_t sj = si; sj-- > 0 && std::abs(mag2[order[sj]] - mag2[pi]) <= sortedTol;) {
                    const Vec3& q = all[order[sj]];
                    const double dx = p.x - q.x, dy = p.y - q.y, dz = p.z - q.z;
                    if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                        eq = pointMap[order[sj]];
                        break;
                    }
                }
                pointMap[pi] = eq >= 0 ? eq : next++;
            }
            points.resize(static_cast<std::size_t>(next));
            for (std::size_t i = 0; i < n; ++i) points[static_cast<std::size_t>(pointMap[i])] = all[i];
        }
        std::cout << "Merged points within " << kSmall << " distance. Merged from " << n << " down to " << points.size()
                  << " points.\n";
        if (scale > 1.0 + kSmall || scale < 1.0 - kSmall)
            for (Vec3& p : points) p = Vec3{p.x * scale, p.y * scale, p.z * scale};

        std::vector<CellShape> cells;
        for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
            const Block& b = blocks[bi];
            for (label k = 0; k < b.zDim; ++k)
                for (label j = 0; j < b.yDim; ++j)
                    for (label i = 0; i < b.xDim; ++i) {
                        const label lo = b.right ? k : k + 1, hi = b.right ? k + 1 : k;
                        const label h[8] = {b.vtx(i, j, lo),         b.vtx(i + 1, j, lo), b.vtx(i + 1, j + 1, lo),
                                            b.vtx(i, j + 1, lo),     b.vtx(i, j, hi),     b.vtx(i + 1, j, hi),
                                            b.vtx(i + 1, j + 1, hi), b.vtx(i, j + 1, hi)};
                        std::vector<label> v(8);
                        for (int m = 0; m < 8; ++m)
                            v[static_cast<std::size_t>(m)] = pointMap[static_cast<std::size_t>(h[m] + offset[bi])];
                        if (std::set<label>(v.begin(), v.end()).size() != 8)
                            io::refuse("plot3dToFoam",
                                       "cells with coincident corners (OpenFOAM collapses them to other shapes)");
                        // cellShape(hex, labels, true): the shape matcher's numbering.
                        cells.push_back(CellShape{CellModel::hex, {v[0], v[3], v[7], v[4], v[1], v[2], v[6], v[5]}});
                    }
        }

        io::MeshExtras ox;
        PolyMesh mesh = shapeMesh(points, cells, {}, "defaultFaces", "wall", &ox);
        const std::string outDir = io::polyMeshDir(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela plot3dToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
