// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela polyHexcoreMesh`: VelaCFD's own octree mesher (docs/meshing.md).
// Stage 1: the octree hex core. The box of `domain` is cut into cubes of
// `cellSize`, refined where the surfaces cross the cubes (levels per surface
// and region, the higher level where the surface normals inside a cube
// differ by more than resolveFeatureAngle) and inside refinement boxes,
// with at most one level between face neighbours and nCellsBetweenLevels
// cubes per level. Cubes the surfaces cross are removed, and so is every
// cube not connected to locationInMesh. The staircase faces left take the
// patch of the nearest surface region; the box faces are patches xMin ...
// zMax. Stage 2 will replace the staircase by cut cells.
#include "vela/utilities/poly_hexcore_mesh.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/hexcore_octree.hpp"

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
};

// Triangles binned on a uniform grid for box queries.
class TriangleGrid {
public:
    TriangleGrid(const std::vector<Triangle>& tris, const D3& lo, const D3& hi, double cell) : tris_(tris), lo_(lo) {
        for (int k = 0; k < 3; ++k) n_[k] = std::max(1, static_cast<int>(std::ceil((hi[k] - lo[k]) / cell)));
        h_ = cell;
        bins_.resize(static_cast<std::size_t>(n_[0]) * static_cast<std::size_t>(n_[1]) *
                     static_cast<std::size_t>(n_[2]));
        for (std::size_t t = 0; t < tris.size(); ++t) {
            std::array<int, 3> a{}, b{};
            range(tris[t].lo, tris[t].hi, a, b);
            for (int k = a[2]; k <= b[2]; ++k)
                for (int j = a[1]; j <= b[1]; ++j)
                    for (int i = a[0]; i <= b[0]; ++i) bins_[bin(i, j, k)].push_back(static_cast<int>(t));
        }
        mark_.assign(tris.size(), 0);
    }
    // Triangles overlapping the box.
    void query(const D3& lo, const D3& hi, std::vector<int>& out) {
        out.clear();
        ++stamp_;
        std::array<int, 3> a{}, b{};
        range(lo, hi, a, b);
        for (int k = a[2]; k <= b[2]; ++k)
            for (int j = a[1]; j <= b[1]; ++j)
                for (int i = a[0]; i <= b[0]; ++i)
                    for (int t : bins_[bin(i, j, k)]) {
                        if (mark_[static_cast<std::size_t>(t)] == stamp_) continue;
                        mark_[static_cast<std::size_t>(t)] = stamp_;
                        const Triangle& tr = tris_[static_cast<std::size_t>(t)];
                        bool apart = false;
                        for (int q = 0; q < 3; ++q) apart = apart || tr.lo[q] > hi[q] || tr.hi[q] < lo[q];
                        if (!apart && triBoxOverlap(lo, hi, tr.p[0], tr.p[1], tr.p[2])) out.push_back(t);
                    }
        std::sort(out.begin(), out.end());
    }

private:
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
    std::vector<std::vector<int>> bins_;
    std::vector<unsigned> mark_;
    unsigned stamp_ = 0;
};

struct RefinementBox {
    D3 lo, hi;
    int level;
};

std::array<int, 2> readLevel(const io::Dictionary& d, const std::string& where) {
    const std::vector<double> l = d.get<std::vector<double>>("level");
    if (l.size() != 2) throw std::runtime_error(where + ": level must be (min max)");
    return {static_cast<int>(l[0]), static_cast<int>(l[1])};
}

}  // namespace

int runPolyHexcoreMesh(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        if (s == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << "Usage: vela polyHexcoreMesh [-case <dir>]\n"
                         "VelaCFD's octree mesher (stage 1: hexahedral core with a staircase boundary), "
                         "driven by system/polyHexcoreMeshDict. Writes constant/polyMesh.\n";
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
        const io::Dictionary dict = io::readDictionary((root / "system" / "polyHexcoreMeshDict").string(), po);
        const io::ControlDict control = io::readControlDict(caseDir);

        // Geometry.
        std::vector<Triangle> tris;
        std::vector<std::string> patchNames = {"xMin", "xMax", "yMin", "yMax", "zMin", "zMax"};
        std::vector<std::string> patchTypes(6, "patch");
        std::map<std::string, RefinementBox> boxes;
        std::map<std::string, std::pair<std::size_t, std::size_t>> surfaceTris;  // name -> range
        const io::Dictionary& geom = dict.subDict("geometry");
        const io::Dictionary& refinement = dict.subDict("refinement");
        const io::Dictionary* surfLevels = refinement.findDict("surfaces");
        const double featureAngle = refinement.getOrDefault<double>("resolveFeatureAngle", 30.0);
        for (const io::Entry* e : geom.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            const std::string type = g.get<std::string>("type");
            const std::string name = g.getOrDefault<std::string>("name", e->keyword());
            if (type == "searchableBox") {
                boxes[name] = {getPoint(g, "min"), getPoint(g, "max"), -1};
                continue;
            }
            if (type != "triSurfaceMesh") io::refuse(kTool, "geometry type " + type);
            fs::path file = root / "constant" / "triSurface" / e->keyword();
            std::error_code ec;
            if (!fs::exists(file, ec) && fs::exists(fs::path(file.string() + ".gz"), ec))
                file = fs::path(file.string() + ".gz");
            const std::string raw = io::readFileContents(file.string());
            std::string ext = file.extension().string();
            if (ext == ".gz") ext = fs::path(file.stem()).extension().string();
            for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            const TriSurfaceData s =
                ext == ".obj" ? readObjSurface(raw, e->keyword(), kTool) : readStlSurface(raw, e->keyword(), kTool);
            std::array<int, 2> level{0, 0};
            const io::Dictionary* sl = surfLevels ? surfLevels->findDict(name) : nullptr;
            if (sl) level = readLevel(*sl, "refinement surfaces " + name);
            const std::size_t nRegions = std::max<std::size_t>(1, s.regionNames.size());
            std::vector<int> regionPatch(nRegions);
            std::vector<std::array<int, 2>> regionLevel(nRegions, level);
            for (std::size_t r = 0; r < nRegions; ++r) {
                const std::string rn = r < s.regionNames.size() && !s.regionNames[r].empty()
                                           ? s.regionNames[r]
                                           : "patch" + std::to_string(r);
                regionPatch[r] = static_cast<int>(patchNames.size());
                patchNames.push_back(nRegions == 1 ? name : name + "_" + rn);
                patchTypes.push_back("wall");
                if (sl)
                    if (const io::Dictionary* rd = sl->findDict("regions"))
                        if (const io::Dictionary* rr = rd->findDict(rn))
                            regionLevel[r] = readLevel(*rr, "refinement surfaces " + name + " regions " + rn);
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
                t.minLevel = regionLevel[std::min(r, nRegions - 1)][0];
                t.maxLevel = regionLevel[std::min(r, nRegions - 1)][1];
                tris.push_back(t);
            }
            surfaceTris[name] = {first, tris.size()};
            std::cout << "Surface " << name << ": " << s.faces.size() << " triangles, " << nRegions << " region(s)\n";
        }
        if (const io::Dictionary* rb = refinement.findDict("regions"))
            for (const io::Entry* e : rb->entries()) {
                if (!e->isDict()) continue;
                const auto it = boxes.find(e->keyword());
                if (it == boxes.end()) throw std::runtime_error("refinement region " + e->keyword() + " is not a box");
                const io::Dictionary& d = e->dict();
                if (d.getOrDefault<std::string>("mode", "inside") != "inside")
                    io::refuse(kTool, "refinement region mode other than inside");
                it->second.level = static_cast<int>(d.get<double>("level"));
            }
        const int nBetween = static_cast<int>(refinement.getOrDefault<double>("nCellsBetweenLevels", 1.0));

        // The octree.
        const io::Dictionary& dom = dict.subDict("domain");
        const D3 dlo = getPoint(dom, "min"), dhi = getPoint(dom, "max");
        const double h0 = dom.get<double>("cellSize");
        std::array<int, 3> n0{};
        for (int k = 0; k < 3; ++k) n0[k] = std::max(1, static_cast<int>(std::ceil((dhi[k] - dlo[k]) / h0 - 1e-9)));
        mesher::Octree tree(dlo, h0, n0);
        int maxWanted = 0;
        for (const Triangle& t : tris) maxWanted = std::max(maxWanted, t.maxLevel);
        for (const auto& [n, b] : boxes) maxWanted = std::max(maxWanted, b.level);
        if (maxWanted > mesher::Octree::kMaxLevel) throw std::runtime_error("refinement level above 12");
        D3 tlo = dlo, thi = dhi;
        TriangleGrid grid(tris, tlo, thi, h0 / static_cast<double>(1 << std::min(maxWanted, 4)));
        std::cout << "Domain " << n0[0] << " x " << n0[1] << " x " << n0[2] << " cubes of " << h0 << "\n";

        std::vector<int> hits;
        const double cosFeature = std::cos(featureAngle * M_PI / 180.0);
        for (int iter = 0; iter < 2 * mesher::Octree::kMaxLevel + 4; ++iter) {
            std::vector<char> flags(tree.size(), 0);
            std::size_t nFlag = 0;
            for (std::size_t l = 0; l < tree.size(); ++l) {
                const int level = tree.leaves()[l].level;
                int want = 0;
                grid.query(tree.lower(l), tree.upper(l), hits);
                if (!hits.empty()) {
                    bool curved = false;
                    for (int t : hits) {
                        const Triangle& tr = tris[static_cast<std::size_t>(t)];
                        want = std::max(want, tr.minLevel);
                        if (!curved && dot(tr.normal, tris[static_cast<std::size_t>(hits[0])].normal) < cosFeature)
                            curved = true;
                    }
                    if (curved)
                        for (int t : hits) want = std::max(want, tris[static_cast<std::size_t>(t)].maxLevel);
                }
                const D3 c = tree.centre(l);
                for (const auto& [n, b] : boxes)
                    if (b.level > want && c[0] >= b.lo[0] && c[0] <= b.hi[0] && c[1] >= b.lo[1] && c[1] <= b.hi[1] &&
                        c[2] >= b.lo[2] && c[2] <= b.hi[2])
                        want = b.level;
                if (level < want) {
                    flags[l] = 1;
                    ++nFlag;
                }
            }
            if (nFlag == 0) break;
            const std::size_t nSplit = tree.refine(flags, std::max(0, nBetween - 1));
            std::cout << "Refinement iteration " << iter << ": " << nFlag << " cubes marked, " << nSplit << " split, "
                      << tree.size() << " cubes\n";
        }

        // Cubes the surfaces cross are removed; the rest is kept if it is
        // connected to locationInMesh.
        const std::size_t nLeaves = tree.size();
        std::vector<char> cut(nLeaves, 0);
        for (std::size_t l = 0; l < nLeaves; ++l) {
            grid.query(tree.lower(l), tree.upper(l), hits);
            cut[l] = !hits.empty();
        }
        const D3 loc = getPoint(dict, "locationInMesh");
        const long seed = tree.findLeaf(loc);
        if (seed < 0) throw std::runtime_error("locationInMesh is outside the domain");
        if (cut[static_cast<std::size_t>(seed)])
            throw std::runtime_error(
                "locationInMesh is in a cube that a surface crosses: move it away from the surfaces");
        std::vector<char> keep(nLeaves, 0);
        std::vector<std::size_t> stack{static_cast<std::size_t>(seed)}, nb;
        keep[static_cast<std::size_t>(seed)] = 1;
        while (!stack.empty()) {
            const std::size_t l = stack.back();
            stack.pop_back();
            for (int d = 0; d < 6; ++d) {
                tree.neighbours(l, d, nb);
                for (std::size_t n : nb)
                    if (!keep[n] && !cut[n]) {
                        keep[n] = 1;
                        stack.push_back(n);
                    }
            }
        }
        std::size_t nKept = 0;
        for (char k : keep) nKept += k != 0;
        std::cout << "Kept " << nKept << " of " << nLeaves << " cubes\n";

        // Exposed faces take the patch of the nearest triangle in the
        // removed cube.
        auto patchOf = [&](std::size_t cell, int dir, int boxFace, long nbr) -> label {
            if (boxFace >= 0) return boxFace;
            grid.query(tree.lower(static_cast<std::size_t>(nbr)), tree.upper(static_cast<std::size_t>(nbr)), hits);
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
        PolyMesh mesh = tree.toPolyMesh(keep, patchNames, patchOf);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) mesh.patches[p].type = patchTypes[p];
        mesh.validate();

        const fs::path out = root / "constant" / "polyMesh";
        fs::create_directories(out);
        const io::WriteOptions wo = control.writeOptions();
        io::writePolyMesh(mesh, out.string(), wo, nullptr, "constant/polyMesh");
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
