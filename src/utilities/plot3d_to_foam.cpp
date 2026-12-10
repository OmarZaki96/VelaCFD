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
//
// `vela cfx4ToFoam`: a CFX-4 geometry file as OpenFOAM v1912's cfx4ToFoam
// converts it. Tokens: block, patch and glue counts (and two unused
// counts); per block a name and its cell counts in i, j, k; per patch type, name, number,
// a 1-based cell range (imin imax jmin jmax kmin kmax), direction
// (1/2/3 high i/j/k, 4/5/6 low), block and label; per glue the master and
// slave patch and four unused labels; then each block's points as x y z
// triples. A block is left-handed when (p[nx-1]-p0 ^ p[nx(ny-1)]-p0) .
// (p[nx ny (nz-1)]-p0) <= 0. Glued patches are paired point by point (the
// first slave point closer than a tenth of the master faces' smallest
// squared edge) and merged to the lowest label, block points kept in
// order otherwise (a merged point keeps the coordinates of its last block).
// Cells are plain hexahedra (no shape matching). Patches: WALL -> wall,
// SYMMET -> symmetry, INLET/OUTLET/PRESS/CNDBDY/USER2D -> patch, repeated
// names merged, BLKBDY and volume patches (POROUS/SOLID/SOLCON/USER3D)
// dropped; remaining faces in defaultFaces (wall). Refused besides: glued
// points without a partner, ranges outside the block, and an existing
// constant/polyMesh/boundary (v1912 keeps its patch types).
#include "vela/utilities/plot3d_to_foam.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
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

std::string gTool = "plot3dToFoam";
[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(gTool + ": " + msg); }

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
    std::string word() {
        const std::string t = next();
        if (t.empty() || std::isdigit(static_cast<unsigned char>(t[0])) || t[0] == '-' || t[0] == '+' || t[0] == '.')
            fail("expected a word, found '" + t + "'");
        return t;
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
    gTool = "plot3dToFoam";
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

namespace {

// cfx4ToFoam's hexBlock::patchFaces: the faces of block side `direc`
// (1/2/3 = high i/j/k, 4/5/6 = low) over a 1-based cell range, turned
// inside out (first point kept) in a left-handed block.
std::vector<std::vector<label>> cfxPatchFaces(const Block& b, label direc, const std::vector<label>& r,
                                              const std::string& patch) {
    auto check = [&](label lo, label hi, label dim) {
        if (lo < 1 || hi > dim || hi < lo)
            io::refuse("cfx4ToFoam", "patch " + patch + " with a range outside its block");
    };
    std::vector<std::vector<label>> f;
    switch (direc) {
        case 1:
        case 4:
            check(r[2], r[3], b.yDim);
            check(r[4], r[5], b.zDim);
            for (label k = r[4] - 1; k <= r[5] - 1; ++k)
                for (label j = r[2] - 1; j <= r[3] - 1; ++j) {
                    if (direc == 1)
                        f.push_back({b.vtx(b.xDim, j, k), b.vtx(b.xDim, j + 1, k), b.vtx(b.xDim, j + 1, k + 1),
                                     b.vtx(b.xDim, j, k + 1)});
                    else
                        f.push_back({b.vtx(0, j, k), b.vtx(0, j, k + 1), b.vtx(0, j + 1, k + 1), b.vtx(0, j + 1, k)});
                }
            break;
        case 2:
        case 5:
            check(r[0], r[1], b.xDim);
            check(r[4], r[5], b.zDim);
            for (label i = r[0] - 1; i <= r[1] - 1; ++i)
                for (label k = r[4] - 1; k <= r[5] - 1; ++k) {
                    if (direc == 2)
                        f.push_back({b.vtx(i, b.yDim, k), b.vtx(i, b.yDim, k + 1), b.vtx(i + 1, b.yDim, k + 1),
                                     b.vtx(i + 1, b.yDim, k)});
                    else
                        f.push_back({b.vtx(i, 0, k), b.vtx(i + 1, 0, k), b.vtx(i + 1, 0, k + 1), b.vtx(i, 0, k + 1)});
                }
            break;
        case 3:
        case 6:
            check(r[0], r[1], b.xDim);
            check(r[2], r[3], b.yDim);
            for (label i = r[0] - 1; i <= r[1] - 1; ++i)
                for (label j = r[2] - 1; j <= r[3] - 1; ++j) {
                    if (direc == 3)
                        f.push_back({b.vtx(i, j, b.zDim), b.vtx(i + 1, j, b.zDim), b.vtx(i + 1, j + 1, b.zDim),
                                     b.vtx(i, j + 1, b.zDim)});
                    else
                        f.push_back({b.vtx(i, j, 0), b.vtx(i, j + 1, 0), b.vtx(i + 1, j + 1, 0), b.vtx(i + 1, j, 0)});
                }
            break;
        default:
            fail("direction out of range (1 to 6): " + std::to_string(direc));
    }
    if (!b.right)
        for (auto& x : f) std::reverse(x.begin() + 1, x.end());
    return f;
}

double magSqr(const Vec3& a, const Vec3& b) {
    const double dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    return dx * dx + dy * dy + dz * dz;
}

}  // namespace

int runCfx4ToFoam(const std::vector<std::string>& argv) {
    gTool = "cfx4ToFoam";
    std::string caseDir = ".", file;
    double scale = 1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-scale" && i + 1 < argv.size()) {
                const std::string& v = argv[++i];
                char* end = nullptr;
                scale = std::strtod(v.c_str(), &end);
                if (v.empty() || *end) fail("option -scale: bad number " + v);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela cfx4ToFoam [-case <dir>] [-scale <f>] <CFX geom file>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!file.empty()) fail("more than one file given");
                file = s;
            }
        }
        if (file.empty()) fail("no CFX geom file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        TokenStream ts(file);
        const label nblock = ts.lab(), npatch = ts.lab(), nglue = ts.lab();
        ts.lab();  // elements
        ts.lab();  // points
        if (nblock < 1 || npatch < 0 || nglue < 0) fail("bad block, patch or glue count");
        std::vector<Block> blocks(static_cast<std::size_t>(nblock));
        for (Block& b : blocks) {
            ts.word();
            // CFX-4 gives cells per direction.
            b.xDim = ts.lab();
            b.yDim = ts.lab();
            b.zDim = ts.lab();
            if (b.xDim < 1 || b.yDim < 1 || b.zDim < 1) fail("bad block size");
            b.points.resize(static_cast<std::size_t>((b.xDim + 1) * (b.yDim + 1) * (b.zDim + 1)));
        }
        struct CfxPatch {
            std::string type, name;
            std::vector<label> range;
            label direc = 0, block = -1;
            std::vector<std::vector<label>> faces;
        };
        std::vector<CfxPatch> patches(static_cast<std::size_t>(npatch));
        for (CfxPatch& p : patches) {
            p.type = ts.word();
            p.name = ts.word();
            ts.lab();
            for (int r = 0; r < 6; ++r) p.range.push_back(ts.lab());
            p.direc = ts.lab();
            p.block = ts.lab() - 1;
            ts.lab();
        }
        std::vector<std::pair<label, label>> glues;
        for (label g = 0; g < nglue; ++g) {
            const label m = ts.lab() - 1, sl = ts.lab() - 1;
            for (int d = 0; d < 4; ++d) ts.lab();
            if (m < 0 || m >= npatch || sl < 0 || sl >= npatch) fail("glue patch out of range");
            glues.emplace_back(m, sl);
        }
        for (Block& b : blocks) {
            for (Vec3& p : b.points) {
                p.x = ts.num();
                p.y = ts.num();
                p.z = ts.num();
            }
            const Vec3 o = b.points[0];
            const Vec3 a = b.points[static_cast<std::size_t>(b.xDim)] - o;
            const Vec3 c = b.points[static_cast<std::size_t>((b.xDim + 1) * b.yDim)] - o;
            const Vec3 d = b.points[static_cast<std::size_t>((b.xDim + 1) * (b.yDim + 1) * b.zDim)] - o;
            const Vec3 x{a.y * c.z - a.z * c.y, a.z * c.x - a.x * c.z, a.x * c.y - a.y * c.x};
            b.right = x.x * d.x + x.y * d.y + x.z * d.z > 0;
            std::cout << (b.right ? "right-handed block\n" : "left-handed block\n");
        }
        std::vector<label> offset(blocks.size(), 0);
        label nMeshPoints = 0;
        for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
            offset[bi] = nMeshPoints;
            nMeshPoints += static_cast<label>(blocks[bi].points.size());
        }
        for (CfxPatch& p : patches) {
            if (p.type == "POROUS" || p.type == "SOLID" || p.type == "SOLCON" || p.type == "USER3D") {
                p.block = -1;
                continue;
            }
            if (p.block < 0 || p.block >= nblock) fail("patch " + p.name + ": block out of range");
            p.faces = cfxPatchFaces(blocks[static_cast<std::size_t>(p.block)], p.direc, p.range, p.name);
        }

        // Glue points, as cfx4ToFoam merges them.
        std::vector<label> merge(static_cast<std::size_t>(nMeshPoints), -1);
        std::vector<std::vector<std::vector<label>>> pairs(glues.size());
        auto at = [&](label l) -> label& { return merge[static_cast<std::size_t>(l)]; };
        for (std::size_t g = 0; g < glues.size(); ++g) {
            const CfxPatch& mp = patches[static_cast<std::size_t>(glues[g].first)];
            const CfxPatch& sp = patches[static_cast<std::size_t>(glues[g].second)];
            if (mp.block < 0 || sp.block < 0) io::refuse("cfx4ToFoam", "glueing a volume patch");
            const Block& bP = blocks[static_cast<std::size_t>(mp.block)];
            const Block& bN = blocks[static_cast<std::size_t>(sp.block)];
            if (mp.faces.size() != sp.faces.size())
                fail("Inconsistent number of faces for glue pair " + std::to_string(g));
            double tol = 1.0e+15;  // GREAT
            for (const auto& f : mp.faces)
                for (std::size_t a = 0; a < f.size(); ++a)
                    for (std::size_t c = 0; c < f.size(); ++c)
                        if (a != c)
                            tol = std::min(tol, magSqr(bP.points[static_cast<std::size_t>(f[a])],
                                                       bP.points[static_cast<std::size_t>(f[c])]));
            tol /= 10.0;
            auto& cur = pairs[g];
            cur.resize(mp.faces.size());
            for (std::size_t fi = 0; fi < mp.faces.size(); ++fi) {
                const auto& f = mp.faces[fi];
                cur[fi].assign(f.size(), -1);
                for (std::size_t pi = 0; pi < f.size(); ++pi) {
                    bool found = false;
                    for (const auto& nf : sp.faces) {
                        for (label nv : nf) {
                            if (magSqr(bP.points[static_cast<std::size_t>(f[pi])],
                                       bN.points[static_cast<std::size_t>(nv)]) < tol) {
                                found = true;
                                cur[fi][pi] = nv;
                                const label P = f[pi] + offset[static_cast<std::size_t>(mp.block)];
                                const label N = nv + offset[static_cast<std::size_t>(sp.block)];
                                label m = std::min(P, N);
                                if (at(P) != -1) m = std::min(m, at(P));
                                if (at(N) != -1) m = std::min(m, at(N));
                                at(P) = at(N) = m;
                                break;
                            }
                        }
                        if (found) break;
                    }
                    if (!found)
                        io::refuse("cfx4ToFoam",
                                   "a glued point without a partner (OpenFOAM reads an "
                                   "uninitialised label)");
                }
            }
        }
        bool changed = false;
        int passes = 0;
        do {
            changed = false;
            ++passes;
            for (std::size_t g = 0; g < glues.size(); ++g) {
                const CfxPatch& mp = patches[static_cast<std::size_t>(glues[g].first)];
                const CfxPatch& sp = patches[static_cast<std::size_t>(glues[g].second)];
                for (std::size_t fi = 0; fi < mp.faces.size(); ++fi)
                    for (std::size_t pi = 0; pi < pairs[g][fi].size(); ++pi) {
                        const label P = mp.faces[fi][pi] + offset[static_cast<std::size_t>(mp.block)];
                        const label N = pairs[g][fi][pi] + offset[static_cast<std::size_t>(sp.block)];
                        if (at(P) != at(N)) {
                            changed = true;
                            at(P) = at(N) = std::min(at(P), at(N));
                        }
                    }
            }
        } while (changed && passes < 8);
        if (changed) fail("Point merging failed after max number of passes.");
        for (const auto& [m, sl] : glues)
            for (label pt : {m, sl}) {
                const CfxPatch& p = patches[static_cast<std::size_t>(pt)];
                for (const auto& f : p.faces)
                    for (label v : f)
                        if (at(v + offset[static_cast<std::size_t>(p.block)]) == -1)
                            fail("Unable to merge a point of patch " + p.name);
            }
        label nNew = 0;
        for (label p = 0; p < nMeshPoints; ++p) {
            if (at(p) > p) fail("ouch");
            if (at(p) == -1 || at(p) == p)
                at(p) = nNew++;
            else
                at(p) = at(at(p));
        }
        std::vector<Vec3> points(static_cast<std::size_t>(nNew));
        for (std::size_t bi = 0; bi < blocks.size(); ++bi)
            for (std::size_t p = 0; p < blocks[bi].points.size(); ++p)
                points[static_cast<std::size_t>(at(static_cast<label>(p) + offset[bi]))] = blocks[bi].points[p];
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
                        for (int m = 0; m < 8; ++m) v[static_cast<std::size_t>(m)] = at(h[m] + offset[bi]);
                        if (std::set<label>(v.begin(), v.end()).size() != 8)
                            io::refuse("cfx4ToFoam", "cells with coincident corners");
                        cells.push_back(CellShape{CellModel::hex, std::move(v)});
                    }
        }

        std::vector<ShapePatch> out;
        for (const CfxPatch& p : patches) {
            if (p.faces.empty() || p.type == "BLKBDY") continue;
            std::size_t idx = out.size();
            for (std::size_t o = 0; o < out.size(); ++o)
                if (out[o].name == p.name) {
                    idx = o;
                    break;
                }
            if (idx == out.size()) {
                ShapePatch sp;
                sp.name = p.name;
                if (p.type == "WALL")
                    sp.type = "wall";
                else if (p.type == "SYMMET")
                    sp.type = "symmetry";
                else if (p.type == "INLET" || p.type == "OUTLET" || p.type == "PRESS" || p.type == "CNDBDY" ||
                         p.type == "USER2D")
                    sp.type = "patch";
                else
                    fail("Unrecognised CFX patch type " + p.type);
                out.push_back(std::move(sp));
            }
            for (const auto& f : p.faces) {
                std::vector<label> nf;
                for (label v : f) nf.push_back(at(v + offset[static_cast<std::size_t>(p.block)]));
                out[idx].faces.push_back(std::move(nf));
            }
        }

        const std::string outDir = io::polyMeshDir(caseDir);
        if (std::filesystem::exists(std::filesystem::path(outDir) / "boundary"))
            io::refuse(
                "cfx4ToFoam",
                "an existing constant/polyMesh/boundary (v1912 keeps its patch types; remove the old mesh first)");
        io::MeshExtras ox;
        PolyMesh mesh = shapeMesh(points, cells, out, "defaultFaces", "wall", &ox);
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela cfx4ToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
