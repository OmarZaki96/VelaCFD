// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela blockMesh`: OpenFOAM v1912's blockMesh (system/blockMeshDict),
// matched black-box:
//  - points of block (i, j, k), i fastest, block by block; points shared
//    with an earlier block (or repeated within a block, at collapsed
//    vertices) keep the earlier number, the others are numbered in order;
//  - cells block by block, i fastest; internal faces in upper-triangular
//    order, each taken from its owner's hexahedron face (x-, x+, y-, y+,
//    z-, z+ as (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7));
//  - boundary faces patch by patch, block face by block face in the order
//    listed, the cells of an x face j fastest then k, of a y face k fastest
//    then i, of a z face j fastest then i; faces in no patch go to
//    defaultPatch (defaultFaces, empty) block by block, face by face;
//  - edge divisions: per grading segment (length fraction, cell fraction,
//    expansion ratio; fractions normalised) the cell counts are rounded and
//    the difference to the edge's count goes to the segment with the
//    largest cell fraction; cells grow geometrically within a segment;
//  - curved edges are divided in their own parameter (arc: angle,
//    polyLine: length, spline: Catmull-Rom on chord-length knots with
//    mirrored end points);
//  - projected edges: the straight points at the edge's parameters are
//    projected onto the geometry (nearest point), then each parameter is
//    taken as a fraction of the projected polyline's length and that
//    polyline point projected again (one pass);
//  - a point inside a block is a weighted mean of the points at the same
//    parameter on the block's 12 straight edges, each weighted by the
//    product of the parameters of the edges that meet it at either end
//    (blended along the edge), plus, per direction, the weighted mean of
//    how far its 4 curved edges depart from the straight ones.
#include "vela/utilities/block_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/patch_entries.hpp"
#include "sliding_interface.hpp"
#include "topo_change.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;

// ---------------------------------------------------------------- tokens

struct Cursor {
    const io::TokenList& t;
    std::size_t i = 0;
    std::string where;
    bool end() const { return i >= t.size(); }
    const io::Token& peek() const {
        if (end()) throw std::runtime_error(where + ": unexpected end of entry");
        return t[i];
    }
    const io::Token& next() {
        const io::Token& x = peek();
        ++i;
        return x;
    }
    void expect(char c) {
        const io::Token& x = next();
        if (!x.isPunct(c))
            throw std::runtime_error(where + ": expected '" + std::string(1, c) + "', found '" + x.toString() + "'");
    }
    double number() {
        const io::Token& x = next();
        if (!x.isNumber()) throw std::runtime_error(where + ": expected a number, found '" + x.toString() + "'");
        return x.number();
    }
    long long label() {
        const io::Token& x = next();
        if (!x.isLabel()) throw std::runtime_error(where + ": expected an integer, found '" + x.toString() + "'");
        return x.labelValue;
    }
    std::string word() {
        const io::Token& x = next();
        if (!x.isStringOrWord()) throw std::runtime_error(where + ": expected a name, found '" + x.toString() + "'");
        return x.text;
    }
    // Optional list size before '('.
    void open() {
        if (!end() && peek().isLabel() && i + 1 < t.size() && t[i + 1].isPunct('(')) ++i;
        expect('(');
    }
    bool closeIf() {
        if (!end() && peek().isPunct(')')) {
            ++i;
            return true;
        }
        return false;
    }
    Vec3 vec() {
        open();
        Vec3 v;
        v.x = number();
        v.y = number();
        v.z = number();
        expect(')');
        return v;
    }
};

// --------------------------------------------------------------- grading

struct Segment {
    double length = 1, cells = 1, ratio = 1;
};
using Grading = std::vector<Segment>;

// One edge's grading: a ratio or a list of (length cells ratio) segments.
Grading readGrading(Cursor& c) {
    Grading g;
    if (c.peek().isNumber()) {
        g.push_back({1, 1, c.number()});
        return g;
    }
    c.open();
    while (!c.closeIf()) {
        c.open();
        Segment s;
        s.length = c.number();
        s.cells = c.number();
        s.ratio = c.number();
        c.expect(')');
        g.push_back(s);
    }
    if (g.empty()) throw std::runtime_error(c.where + ": empty grading list");
    return g;
}

// Parameters (0..1) of the n+1 points of an edge with n cells.
std::vector<double> divisions(int n, const Grading& g) {
    std::vector<double> lam(static_cast<std::size_t>(n) + 1, 0.0);
    double sumL = 0, sumC = 0;
    for (const Segment& s : g) {
        sumL += s.length;
        sumC += s.cells;
    }
    std::vector<int> nd(g.size());
    int total = 0;
    std::size_t largest = 0;
    for (std::size_t s = 0; s < g.size(); ++s) {
        nd[s] = static_cast<int>(std::floor(g[s].cells / sumC * n + 0.5));
        total += nd[s];
        if (g[s].cells > g[largest].cells) largest = s;
    }
    nd[largest] += n - total;
    std::size_t p = 0;
    double start = 0;
    for (std::size_t s = 0; s < g.size(); ++s) {
        const int m = nd[s];
        const double L = g[s].length / sumL;
        const double r = g[s].ratio;
        for (int k = 1; k <= m; ++k) {
            double f;
            if (m == 1 || r == 1.0) {
                f = static_cast<double>(k) / m;
            } else {
                const double q = std::pow(r, 1.0 / (m - 1));
                f = (1 - std::pow(q, k)) / (1 - std::pow(q, m));
            }
            lam[++p] = start + L * f;
        }
        start += L;
    }
    lam[static_cast<std::size_t>(n)] = 1.0;
    return lam;
}

// ------------------------------------------------------------ curved edges

// Searchable geometry for projected vertices and edges: the nearest point
// on the surface (cylinder side or sphere).
struct Geometry {
    enum class Kind { cylinder, sphere } kind = Kind::sphere;
    std::string name;
    Vec3 p1{}, p2{};  // cylinder axis ends; sphere centre in p1
    double radius = 0;

    Vec3 nearest(const Vec3& p) const {
        if (kind == Kind::sphere) {
            const Vec3 d = p - p1;
            const double m = mag(d);
            if (!(m > 0)) throw std::runtime_error("projection of the centre of sphere " + name);
            return p1 + (radius / m) * d;
        }
        const Vec3 axis = p2 - p1;
        const double len = mag(axis);
        const Vec3 u = axis / len;
        const Vec3 v = p - p1;
        const double par = dot(v, u);
        const Vec3 radial = v - par * u;
        const double r = mag(radial);
        // Only the side of the cylinder (OpenFOAM also projects onto the
        // end caps, which is not matched).
        if (!(r > 0) || par <= 0 || par >= len || std::min(par, len - par) <= std::abs(radius - r))
            io::refuse("blockMesh", "projection onto the end caps or axis of cylinder " + name + " is not supported yet");
        return p1 + par * u + (radius / r) * radial;
    }
};

struct Curve {
    enum class Kind { arc, polyLine, spline, projected } kind = Kind::polyLine;
    const Geometry* geom = nullptr;  // projected edges
    std::vector<Vec3> pts;  // polyLine/spline: start, interior, end
    std::vector<double> knots;
    Vec3 centre{}, e1{}, e2{};
    double radius = 0, angle = 0;

    Vec3 pos(double t) const {
        if (t <= 0) return pts.front();
        if (t >= 1) return pts.back();
        if (kind == Kind::arc) {
            const double a = t * angle;
            return centre + radius * (std::cos(a) * e1 + std::sin(a) * e2);
        }
        std::size_t k = static_cast<std::size_t>(std::upper_bound(knots.begin(), knots.end(), t) - knots.begin());
        k = std::min(std::max<std::size_t>(k, 1), pts.size() - 1) - 1;
        const double u = (t - knots[k]) / (knots[k + 1] - knots[k]);
        if (kind == Kind::polyLine) return pts[k] + u * (pts[k + 1] - pts[k]);
        const Vec3& p1 = pts[k];
        const Vec3& p2 = pts[k + 1];
        const Vec3 p0 = k > 0 ? pts[k - 1] : 2.0 * pts[0] - pts[1];
        const Vec3 p3 = k + 2 < pts.size() ? pts[k + 2] : 2.0 * pts.back() - pts[pts.size() - 2];
        return 0.5 * (2.0 * p1 + u * (p2 - p0) + u * u * (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) +
                      u * u * u * (3.0 * p1 - p0 - 3.0 * p2 + p3));
    }
};

Curve makeArc(const Vec3& a, const Vec3& m, const Vec3& b, const std::string& where) {
    // Circumcentre of a, m, b.
    const Vec3 ab = m - a, ac = b - a;
    const Vec3 n = cross(ab, ac);
    const double n2 = dot(n, n);
    if (n2 <= 0) throw std::runtime_error(where + ": arc points are collinear");
    const Vec3 c = a + (dot(ac, ac) * cross(n, ab) + dot(ab, ab) * cross(ac, n)) / (2 * n2);
    Curve cv;
    cv.kind = Curve::Kind::arc;
    cv.pts = {a, b};
    cv.centre = c;
    cv.radius = mag(a - c);
    cv.e1 = (a - c) / cv.radius;
    // The angle from a to b (at most 180 degrees) about the normal of the
    // plane a, b; the long way round (360 - angle, reversed normal) when m
    // is on the other side of a from b, as OpenFOAM v1912 does (m need not
    // lie on the arc).
    const Vec3 eb = (b - c) / mag(b - c);
    double ang = std::acos(std::max(-1.0, std::min<double>(1.0, dot(cv.e1, eb))));
    Vec3 axis = cross(a - c, b - c);
    if (mag(axis) <= 1e-12 * cv.radius * cv.radius) axis = cross(a - c, m - c);
    axis = axis / mag(axis);
    if (dot(cross(a - c, m - c), axis) < 0) {
        ang = 2 * kPi - ang;
        axis = -1.0 * axis;
    }
    cv.e2 = cross(axis, cv.e1);
    (void)n;
    cv.angle = ang;
    return cv;
}

Curve makeLine(Curve::Kind kind, std::vector<Vec3> pts) {
    Curve cv;
    cv.kind = kind;
    cv.pts = std::move(pts);
    cv.knots.assign(cv.pts.size(), 0.0);
    for (std::size_t i = 1; i < cv.pts.size(); ++i) cv.knots[i] = cv.knots[i - 1] + mag(cv.pts[i] - cv.pts[i - 1]);
    for (double& k : cv.knots) k /= cv.knots.back();
    return cv;
}

// ------------------------------------------------------------------ blocks

// Edges of a hexahedron by direction: x (0-1, 3-2, 7-6, 4-5),
// y (0-3, 1-2, 5-6, 4-7), z (0-4, 1-5, 2-6, 3-7).
constexpr int kEdge[12][2] = {{0, 1}, {3, 2}, {7, 6}, {4, 5}, {0, 3}, {1, 2},
                              {5, 6}, {4, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
// Faces of a hexahedron (OpenFOAM's hex model).
constexpr int kFace[6][4] = {{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4}, {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7}};

struct Block {
    std::array<label, 8> v{};
    std::array<int, 3> n{};
    std::array<Grading, 12> grading;
    std::string zone;
    std::vector<Vec3> points;  // (n0+1)(n1+1)(n2+1), i fastest
    label pointOffset = 0;
    label cellOffset = 0;

    label pointIndex(int i, int j, int k) const { return i + (n[0] + 1) * (j + (n[1] + 1) * k); }
    label nPoints() const { return (n[0] + 1) * (n[1] + 1) * (n[2] + 1); }
    label nCells() const { return n[0] * n[1] * n[2]; }
    label cellIndex(int i, int j, int k) const { return i + n[0] * (j + n[1] * k); }
};

// The local vertex numbers (0-7) of the corner of cell (i,j,k)'s corner c.
std::array<int, 3> cornerOffset(int c) {
    static const int o[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    return {o[c][0], o[c][1], o[c][2]};
}

void createBlockPoints(Block& b, const std::vector<Vec3>& verts,
                       const std::map<std::pair<label, label>, std::pair<const Curve*, bool>>& curves) {
    std::array<std::vector<double>, 12> w;
    std::array<std::vector<Vec3>, 12> straight, curved;
    for (int e = 0; e < 12; ++e) {
        const int nd = b.n[static_cast<std::size_t>(e / 4)];
        w[e] = divisions(nd, b.grading[e]);
        const label a = b.v[static_cast<std::size_t>(kEdge[e][0])], c = b.v[static_cast<std::size_t>(kEdge[e][1])];
        const Vec3& pa = verts[static_cast<std::size_t>(a)];
        const Vec3& pc = verts[static_cast<std::size_t>(c)];
        const Curve* cv = nullptr;
        bool reversed = false;
        if (auto it = curves.find({a, c}); it != curves.end()) {
            cv = it->second.first;
            reversed = it->second.second;
        }
        for (double t : w[e]) {
            straight[e].push_back(pa + t * (pc - pa));
            if (!cv || cv->kind != Curve::Kind::projected)
                curved[e].push_back(cv ? cv->pos(reversed ? 1 - t : t) : pa + t * (pc - pa));
        }
        if (cv && cv->kind == Curve::Kind::projected) {
            // The straight points projected; then, per parameter, the point
            // at that fraction of the length of the projected polyline,
            // projected again.
            const std::vector<double>& ts = w[e];
            std::vector<Vec3> P;
            for (const Vec3& q : straight[e]) P.push_back(cv->geom->nearest(q));
            std::vector<double> sl(P.size(), 0.0);
            for (std::size_t i = 1; i < P.size(); ++i) sl[i] = sl[i - 1] + mag(P[i] - P[i - 1]);
            for (double& x : sl) x /= sl.back();
            for (double t : ts) {
                Vec3 q = P.back();
                for (std::size_t k = 0; k + 1 < P.size(); ++k)
                    if (sl[k] <= t && t <= sl[k + 1]) {
                        const double u = (t - sl[k]) / (sl[k + 1] - sl[k]);
                        q = P[k] + u * (P[k + 1] - P[k]);
                        break;
                    }
                curved[e].push_back(cv->geom->nearest(q));
            }
        }
    }
    b.points.resize(static_cast<std::size_t>(b.nPoints()));
    bool curvedBlock = false;
    for (int e = 0; e < 12; ++e)
        if (curves.count({b.v[static_cast<std::size_t>(kEdge[e][0])], b.v[static_cast<std::size_t>(kEdge[e][1])]}))
            curvedBlock = true;
    for (int k = 0; k <= b.n[2]; ++k)
        for (int j = 0; j <= b.n[1]; ++j)
            for (int i = 0; i <= b.n[0]; ++i) {
                const std::size_t I = static_cast<std::size_t>(i), J = static_cast<std::size_t>(j),
                                  K = static_cast<std::size_t>(k);
                const double x0 = w[0][I], x1 = w[1][I], x2 = w[2][I], x3 = w[3][I];
                const double y0 = w[4][J], y1 = w[5][J], y2 = w[6][J], y3 = w[7][J];
                const double z0 = w[8][K], z1 = w[9][K], z2 = w[10][K], z3 = w[11][K];
                // Transverse weights at the two ends of each edge.
                const double ends[12][4] = {{1 - y0, 1 - z0, 1 - y1, 1 - z1},
                                            {y0, 1 - z3, y1, 1 - z2},
                                            {y3, z3, y2, z2},
                                            {1 - y3, z0, 1 - y2, z1},
                                            {1 - x0, 1 - z0, 1 - x1, 1 - z3},
                                            {x0, 1 - z1, x1, 1 - z2},
                                            {x3, z1, x2, z2},
                                            {1 - x3, z0, 1 - x2, z3},
                                            {1 - x0, 1 - y0, 1 - x3, 1 - y3},
                                            {x0, 1 - y1, x3, 1 - y2},
                                            {x1, y1, x2, y2},
                                            {1 - x1, y0, 1 - x2, y3}};
                const double par[12] = {x0, x1, x2, x3, y0, y1, y2, y3, z0, z1, z2, z3};
                const std::size_t idx[3] = {I, J, K};
                // OpenFOAM's block::createPoints: the block vertices as
                // given; else the edge points weighted per direction
                // (normalised), summed in edge order and divided by 3, plus
                // the curved-edge corrections when the block has curved edges.
                const bool atI = i == 0 || i == b.n[0], atJ = j == 0 || j == b.n[1], atK = k == 0 || k == b.n[2];
                if (atI && atJ && atK) {
                    const int corner = (k == 0 ? 0 : 4) + (j == 0 ? (i == 0 ? 0 : 1) : (i == 0 ? 3 : 2));
                    b.points[static_cast<std::size_t>(b.pointIndex(i, j, k))] =
                        verts[static_cast<std::size_t>(b.v[static_cast<std::size_t>(corner)])];
                    continue;
                }
                double imp[12];
                double sumDir[3] = {0, 0, 0};
                for (int e = 0; e < 12; ++e) {
                    const double t = par[e];
                    imp[e] = (1 - t) * ends[e][0] * ends[e][1] + t * ends[e][2] * ends[e][3];
                    sumDir[e / 4] += imp[e];
                }
                for (int e = 0; e < 12; ++e) imp[e] /= sumDir[e / 4];
                Vec3 p = imp[0] * straight[0][I];
                for (int e = 1; e < 12; ++e) p += imp[e] * straight[e][idx[e / 4]];
                p /= scalar(3);
                if (curvedBlock) {
                    Vec3 corr = imp[0] * (curved[0][I] - straight[0][I]);
                    for (int e = 1; e < 12; ++e) {
                        const std::size_t m = idx[e / 4];
                        corr += imp[e] * (curved[e][m] - straight[e][m]);
                    }
                    p += corr;
                }
                b.points[static_cast<std::size_t>(b.pointIndex(i, j, k))] = p;
            }
}

// Disjoint-set union.
struct Dsu {
    std::vector<label> p;
    explicit Dsu(label n) : p(static_cast<std::size_t>(n)) { std::iota(p.begin(), p.end(), 0); }
    label find(label x) {
        while (p[static_cast<std::size_t>(x)] != x) {
            p[static_cast<std::size_t>(x)] = p[static_cast<std::size_t>(p[static_cast<std::size_t>(x)])];
            x = p[static_cast<std::size_t>(x)];
        }
        return x;
    }
    void unite(label a, label b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (a < b)
            p[static_cast<std::size_t>(b)] = a;
        else
            p[static_cast<std::size_t>(a)] = b;
    }
};

struct PatchSpec {
    std::string name;
    io::Dictionary dict;  // type and other entries
    std::vector<std::array<label, 4>> faces;
};

}  // namespace

// v1912 blockMesh mergePatchPairs: zones <m><s><i>CutPointZone (point),
// <m><s><i>MasterZone/SlaveZone (the patch faces, unflipped)/CutFaceZone
// are added for all pairs first, then an attachPolyTopoChanger with one
// integral slidingInterface (VISIBLE intersection, default tolerances) per
// pair changes the mesh in one go. The pairs are coupled here one after
// the other, which gives the same numbering as long as their patches share
// no point (simultaneous projection otherwise: refused). attach(true) then
// removes every zero-sized patch.
void mergePatchPairs(PolyMesh& mesh, io::MeshExtras& extras,
                     const std::vector<std::pair<std::string, std::string>>& pairs, bool binary) {
    constexpr const char* kTool = "blockMesh";
    auto findPatch = [&](const std::string& n) -> label {
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            if (mesh.patches[p].name == n) return static_cast<label>(p);
        throw std::runtime_error("mergePatchPairs: cannot find patch " + n);
    };
    if (pairs.size() > 1) {
        std::vector<label> owner(mesh.points.size(), -1);
        for (std::size_t i = 0; i < pairs.size(); ++i)
            for (const std::string& n : {pairs[i].first, pairs[i].second}) {
                const Patch& P = mesh.patches[static_cast<std::size_t>(findPatch(n))];
                for (label f = P.start; f < P.start + P.size; ++f)
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        label& o = owner[static_cast<std::size_t>(mesh.face(f)[k])];
                        if (o >= 0 && o != static_cast<label>(i))
                            io::refuse(kTool, "mergePatchPairs whose patches share points");
                        o = static_cast<label>(i);
                    }
            }
    }
    std::set<std::string> used;
    for (const auto& [m, s] : pairs) {
        if (m == s || !used.insert(m).second || !used.insert(s).second)
            io::refuse(kTool, "a patch in more than one mergePatchPairs entry");
        if (isCoupledPatchType(mesh.patches[static_cast<std::size_t>(findPatch(m))].type) ||
            isCoupledPatchType(mesh.patches[static_cast<std::size_t>(findPatch(s))].type))
            io::refuse(kTool, "mergePatchPairs on coupled patches");
    }
    // Zones of all pairs first: point zones, then three face zones per pair.
    std::vector<label> cutPointZone(pairs.size()), masterZone(pairs.size());
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const std::string mergeName = pairs[i].first + pairs[i].second + std::to_string(i);
        cutPointZone[i] = static_cast<label>(extras.pointZones.size());
        extras.pointZones.push_back({mergeName + "CutPointZone", "pointZone", {}, {}});
    }
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const std::string mergeName = pairs[i].first + pairs[i].second + std::to_string(i);
        masterZone[i] = static_cast<label>(extras.faceZones.size());
        for (const auto& [suffix, patchName] :
             {std::pair<std::string, std::string>{"MasterZone", pairs[i].first},
              {"SlaveZone", pairs[i].second},
              {"CutFaceZone", std::string()}}) {
            io::Zone z{mergeName + suffix, "faceZone", {}, {}};
            if (!patchName.empty()) {
                const Patch& P = mesh.patches[static_cast<std::size_t>(findPatch(patchName))];
                for (label f = P.start; f < P.start + P.size; ++f) {
                    z.labels.push_back(f);
                    z.flipMap.push_back(false);
                }
            }
            extras.faceZones.push_back(std::move(z));
        }
    }
    std::cout << "Adding point and face zones\nCreating attachPolyTopoChanger\n";

    std::vector<PPoint> pts(mesh.points.size());
    for (std::size_t p = 0; p < pts.size(); ++p)
        pts[p] = {static_cast<double>(mesh.points[p].x), static_cast<double>(mesh.points[p].y),
                  static_cast<double>(mesh.points[p].z)};
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const std::string mergeName = pairs[i].first + pairs[i].second + std::to_string(i);
        const label mp = findPatch(pairs[i].first), sp = findPatch(pairs[i].second);
        std::vector<label> zoneOf(static_cast<std::size_t>(mesh.nFaces()), -1);
        std::vector<bool> zflip(static_cast<std::size_t>(mesh.nFaces()), false);
        for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
            const io::Zone& zn = extras.faceZones[z];
            for (std::size_t k = 0; k < zn.labels.size(); ++k) {
                zoneOf[static_cast<std::size_t>(zn.labels[k])] = static_cast<label>(z);
                zflip[static_cast<std::size_t>(zn.labels[k])] = k < zn.flipMap.size() && zn.flipMap[k];
            }
        }
        SlidingCouple c;
        c.mesh = &mesh;
        c.points = &pts;
        const Patch P = mesh.patches[static_cast<std::size_t>(mp)];
        const Patch S = mesh.patches[static_cast<std::size_t>(sp)];
        for (label f = P.start; f < P.start + P.size; ++f) c.masterFaces.push_back(f);
        for (label f = S.start; f < S.start + S.size; ++f) c.slaveFaces.push_back(f);
        c.masterPatch = mp;
        c.slavePatch = sp;
        c.masterZone = masterZone[i];
        c.slaveZone = masterZone[i] + 1;
        c.cutFaceZone = masterZone[i] + 2;
        c.integral = true;
        c.binary = binary;
        c.name = "couple" + std::to_string(i);
        c.masterZoneName = mergeName + "MasterZone";
        c.slaveZoneName = mergeName + "SlaveZone";
        c.cutPointZoneName = mergeName + "CutPointZone";
        c.cutFaceZoneName = mergeName + "CutFaceZone";
        c.masterPatchName = pairs[i].first;
        c.slavePatchName = pairs[i].second;
        c.faceZone = zoneOf;
        c.faceZoneFlip = zflip;
        coupleSlidingInterface(c, kTool);

        PolyMesh base;
        base.nCells = mesh.nCells;
        base.points = mesh.points;
        for (const PPoint& p : c.addedPoints)
            base.points.push_back(Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])});
        base.patches = mesh.patches;
        const std::size_t nOld = pts.size();
        TopoResult r =
            changeMesh(base, c.faces, std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0), c.pointRemoved);
        for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
            std::vector<std::pair<label, bool>> m;
            for (std::size_t f = 0; f < c.faces.size(); ++f)
                if (c.faceZone[f] == static_cast<label>(z) && r.reverseFaceMap[f] >= 0)
                    m.emplace_back(r.reverseFaceMap[f], c.faceZoneFlip[f]);
            std::sort(m.begin(), m.end());
            io::Zone& zn = extras.faceZones[z];
            zn.labels.clear();
            zn.flipMap.clear();
            for (const auto& [f, fl] : m) {
                zn.labels.push_back(f);
                zn.flipMap.push_back(fl);
            }
        }
        for (std::size_t k = 0; k < c.addedPoints.size(); ++k)
            extras.pointZones[static_cast<std::size_t>(cutPointZone[i])].labels.push_back(
                static_cast<label>(nOld + k));
        // Point zones follow the compaction: surviving points, new labels, sorted.
        std::vector<label> oldToNew(base.points.size(), -1);
        for (std::size_t n = 0; n < r.pointMap.size(); ++n)
            oldToNew[static_cast<std::size_t>(r.pointMap[n])] = static_cast<label>(n);
        for (io::Zone& z : extras.pointZones) {
            std::vector<label> nl;
            for (label p : z.labels)
                if (oldToNew[static_cast<std::size_t>(p)] >= 0) nl.push_back(oldToNew[static_cast<std::size_t>(p)]);
            std::stable_sort(nl.begin(), nl.end());
            z.labels = std::move(nl);
        }
        std::vector<PPoint> npts;
        npts.reserve(r.pointMap.size());
        for (label op : r.pointMap) {
            const auto o = static_cast<std::size_t>(op);
            npts.push_back(o < nOld ? pts[o] : c.addedPoints[o - nOld]);
        }
        pts = std::move(npts);
        mesh = std::move(r.mesh);
    }
    for (std::size_t p = 0; p < pts.size(); ++p)
        mesh.points[p] = Vec3{static_cast<scalar>(pts[p][0]), static_cast<scalar>(pts[p][1]),
                              static_cast<scalar>(pts[p][2])};
    // attach(true): remove the zero-sized patches.
    std::vector<Patch> keep;
    std::vector<io::PatchInfo> keepEntries;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        if (mesh.patches[p].size > 0) {
            keep.push_back(mesh.patches[p]);
            keepEntries.push_back(extras.patches[p]);
        }
    mesh.patches = std::move(keep);
    extras.patches = std::move(keepEntries);
}

int runBlockMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela blockMesh [-case <dir>] [-dict <file>] [-region <name>]\n"
                             "Create constant/polyMesh from system/blockMeshDict, as OpenFOAM's blockMesh does.\n";
                return 0;
            } else if (s == "-blockTopology" || s == "-noClean" || s == "-sets" || s == "-time" ||
                       s == "-noFunctionObjects") {
                io::refuse("blockMesh", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela blockMesh -help)");
            }
        }
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty()) {
            dictPath = (fs::path(caseDir) / "system" / regionPath / "blockMeshDict").string();
            if (!fs::exists(dictPath) &&
                fs::exists(fs::path(caseDir) / "constant" / regionPath / "polyMesh" / "blockMeshDict"))
                dictPath = (fs::path(caseDir) / "constant" / regionPath / "polyMesh" / "blockMeshDict").string();
        } else if (fs::path(dictPath).is_relative()) {
            dictPath = (fs::path(caseDir) / dictPath).string();
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        std::cout << "Create time\n\nCreating block mesh from \"" << fs::relative(dictPath, caseDir).string() << "\"\n";
        io::ParseOptions popts;
        popts.evalPrecision = wo.precision > 0 ? wo.precision : 6;
        const io::Dictionary dict = io::readDictionary(dictPath, popts);

        std::map<std::string, Geometry> geometry;
        if (const io::Dictionary* gd = dict.findDict("geometry")) {
            for (const io::Entry* e : gd->entries()) {
                if (!e->isDict()) continue;
                const io::Dictionary& g = e->dict();
                const std::string type = g.get<std::string>("type");
                Geometry G;
                G.name = e->keyword();
                auto vec = [&](const char* key) {
                    const auto a = g.get<std::array<double, 3>>(key);
                    return Vec3{static_cast<scalar>(a[0]), static_cast<scalar>(a[1]), static_cast<scalar>(a[2])};
                };
                if (type == "cylinder" || type == "searchableCylinder") {
                    G.kind = Geometry::Kind::cylinder;
                    G.p1 = vec("point1");
                    G.p2 = vec("point2");
                    G.radius = g.get<double>("radius");
                } else if (type == "sphere" || type == "searchableSphere") {
                    G.kind = Geometry::Kind::sphere;
                    G.p1 = vec(g.found("centre") ? "centre" : "origin");
                    G.radius = g.get<double>("radius");
                } else {
                    io::refuse("blockMesh", "geometry '" + G.name + "' of type " + type +
                                                " is not supported yet (cylinder, sphere)");
                }
                geometry[G.name] = G;
            }
        }
        // One geometry name in parentheses, e.g. "(cylinder)".
        auto geomOf = [&](Cursor& c) -> const Geometry* {
            c.open();
            const std::string g = c.word();
            if (!c.closeIf())
                io::refuse("blockMesh", c.where + ": projection onto more than one geometry is not supported yet");
            auto it = geometry.find(g);
            if (it == geometry.end()) throw std::runtime_error(c.where + ": unknown geometry " + g);
            return &it->second;
        };
        for (const char* k : {"faces"}) {
            if (!dict.found(k)) continue;
            if (dict.findEntry(k)->isDict()) {
                if (!dict.subDict(k).empty())
                    io::refuse("blockMesh", std::string("'") + k +
                                                "' (projection onto geometry) is not supported yet; build the mesh "
                                                "with OpenFOAM's blockMesh");
                continue;
            }
            const io::TokenList& t = dict.lookupStream(k);
            const bool empty = t.empty() || (t.size() == 2 && t[0].isPunct('(') && t[1].isPunct(')')) ||
                               (t.size() == 3 && t[0].isLabel() && t[0].labelValue == 0);
            if (!empty)
                io::refuse("blockMesh", std::string("'") + k +
                                            "' (projection onto geometry) is not supported yet; build the mesh "
                                            "with OpenFOAM's blockMesh");
        }
        // mergePatchPairs: List<Pair<word>>, "( (master slave) ... )".
        std::vector<std::pair<std::string, std::string>> mergePairs;
        if (dict.found("mergePatchPairs")) {
            const io::TokenList& t = dict.lookupStream("mergePatchPairs");
            std::size_t i = 0;
            auto bad = [&]() {
                throw std::runtime_error("blockMeshDict: mergePatchPairs must be a list of (master slave) pairs");
            };
            if (!t.empty()) {
                if (i < t.size() && t[i].isNumber()) ++i;  // optional list size
                if (i >= t.size() || !t[i].isPunct('(')) bad();
                ++i;
                while (i < t.size() && !t[i].isPunct(')')) {
                    if (!t[i].isPunct('(') || i + 3 >= t.size() || !t[i + 3].isPunct(')')) bad();
                    mergePairs.emplace_back(t[i + 1].toString(), t[i + 2].toString());
                    i += 4;
                }
                if (i + 1 != t.size()) bad();
            }
#ifdef VELA_SINGLE_PRECISION
            if (!mergePairs.empty())
                io::refuse("blockMesh", "mergePatchPairs in single-precision builds (VELA_SINGLE_PRECISION)");
#endif
        }
        double scale = 1;
        if (dict.found("scale"))
            scale = dict.get<double>("scale");
        else if (dict.found("convertToMeters"))
            scale = dict.get<double>("convertToMeters");
        if (!geometry.empty() && scale != 1)
            io::refuse("blockMesh", "projection onto geometry with scale != 1 is not supported yet");

        // Vertices.
        std::vector<Vec3> verts;
        {
            Cursor c{dict.lookupStream("vertices"), 0, dictPath + "/vertices"};
            c.open();
            while (!c.closeIf()) {
                if (c.peek().isWord("project")) {
                    // The nearest point on the geometry.
                    c.next();
                    const Vec3 p = c.vec();
                    verts.push_back(geomOf(c)->nearest(p));
                    continue;
                }
                if (!c.peek().isPunct('('))
                    io::refuse("blockMesh", "vertex '" + c.peek().toString() +
                                                "': named vertices are not supported yet");
                verts.push_back(c.vec());
            }
        }
        const label nVerts = static_cast<label>(verts.size());
        auto checkVertex = [&](long long v, const std::string& where) {
            if (v < 0 || v >= nVerts)
                throw std::runtime_error(where + ": vertex " + std::to_string(v) + " out of range (0.." +
                                         std::to_string(nVerts - 1) + ")");
            return static_cast<label>(v);
        };

        // Curved edges.
        std::vector<std::unique_ptr<Curve>> curveStore;
        std::map<std::pair<label, label>, std::pair<const Curve*, bool>> curves;
        if (dict.found("edges")) {
            Cursor c{dict.lookupStream("edges"), 0, dictPath + "/edges"};
            c.open();
            while (!c.closeIf()) {
                const std::string kind = c.word();
                const label a = checkVertex(c.label(), c.where), b = checkVertex(c.label(), c.where);
                std::unique_ptr<Curve> cv;
                if (kind == "arc") {
                    if (!c.peek().isPunct('('))
                        io::refuse("blockMesh", "arc " + std::to_string(a) + " " + std::to_string(b) +
                                                    ": only the "
                                                    "three-point form is supported (OpenFOAM v1912)");
                    cv = std::make_unique<Curve>(makeArc(verts[static_cast<std::size_t>(a)], c.vec(),
                                                         verts[static_cast<std::size_t>(b)], c.where));
                } else if (kind == "polyLine" || kind == "spline") {
                    std::vector<Vec3> pts{verts[static_cast<std::size_t>(a)]};
                    c.open();
                    while (!c.closeIf()) pts.push_back(c.vec());
                    pts.push_back(verts[static_cast<std::size_t>(b)]);
                    cv = std::make_unique<Curve>(
                        makeLine(kind == "spline" ? Curve::Kind::spline : Curve::Kind::polyLine, std::move(pts)));
                } else if (kind == "project") {
                    cv = std::make_unique<Curve>();
                    cv->kind = Curve::Kind::projected;
                    cv->geom = geomOf(c);
                    cv->pts = {verts[static_cast<std::size_t>(a)], verts[static_cast<std::size_t>(b)]};
                } else if (kind == "line") {
                    continue;
                } else {
                    io::refuse("blockMesh",
                               "edge type '" + kind + "' is not supported yet (arc, polyLine, spline, line)");
                }
                curves[{a, b}] = {cv.get(), false};
                curves[{b, a}] = {cv.get(), true};
                curveStore.push_back(std::move(cv));
            }
        }
        std::cout << (curveStore.empty() ? "No non-linear block edges defined\n" : "Creating block edges\n");

        // Blocks.
        std::vector<Block> blocks;
        {
            Cursor c{dict.lookupStream("blocks"), 0, dictPath + "/blocks"};
            c.open();
            while (!c.closeIf()) {
                const std::string shape = c.word();
                if (shape != "hex") io::refuse("blockMesh", "block shape '" + shape + "' is not supported (hex only)");
                Block b;
                c.open();
                // The first 8 labels (OpenFOAM ignores any further ones).
                for (int k = 0; !c.closeIf(); ++k) {
                    const label v = checkVertex(c.label(), c.where);
                    if (k < 8) b.v[static_cast<std::size_t>(k)] = v;
                }
                if (c.peek().isStringOrWord()) b.zone = c.word();
                c.open();
                for (int k = 0; k < 3; ++k) b.n[static_cast<std::size_t>(k)] = static_cast<int>(c.label());
                c.expect(')');
                Grading one{{1, 1, 1}};
                b.grading.fill(one);
                if (!c.end() && c.peek().isWord()) {
                    const std::string gk = c.word();
                    if (gk == "simpleGrading") {
                        c.open();
                        for (int d = 0; d < 3; ++d) {
                            const Grading g = readGrading(c);
                            for (int e = 0; e < 4; ++e) b.grading[static_cast<std::size_t>(4 * d + e)] = g;
                        }
                        c.expect(')');
                    } else if (gk == "edgeGrading") {
                        c.open();
                        for (int e = 0; e < 12; ++e) b.grading[static_cast<std::size_t>(e)] = readGrading(c);
                        c.expect(')');
                    } else {
                        throw std::runtime_error(c.where + ": expected simpleGrading or edgeGrading, found " + gk);
                    }
                }
                {
                    // Right-handed corner axes (OpenFOAM stops on inside-out blocks).
                    auto V = [&](int q) { return verts[static_cast<std::size_t>(b.v[static_cast<std::size_t>(q)])]; };
                    const double vol = dot(cross(V(1) - V(0) + V(2) - V(3), V(3) - V(0) + V(2) - V(1)),
                                           V(4) - V(0) + V(5) - V(1) + V(6) - V(2) + V(7) - V(3));
                    if (vol < 0)
                        throw std::runtime_error(c.where + ": block " + std::to_string(blocks.size()) +
                                                 " is inside-out (its vertices must be ordered right-handed)");
                }
                for (int d = 0; d < 3; ++d)
                    if (b.n[static_cast<std::size_t>(d)] < 1)
                        throw std::runtime_error(c.where + ": block " + std::to_string(blocks.size()) +
                                                 " has no cells in direction " + std::to_string(d));
                blocks.push_back(std::move(b));
            }
        }
        if (blocks.empty()) throw std::runtime_error(dictPath + ": no blocks");

        // Patches.
        std::vector<PatchSpec> patches;
        auto readFaces = [&](Cursor& c, PatchSpec& p) {
            c.open();
            while (!c.closeIf()) {
                c.open();
                std::array<label, 4> f{};
                for (int k = 0; k < 4; ++k) f[static_cast<std::size_t>(k)] = checkVertex(c.label(), c.where);
                c.expect(')');
                p.faces.push_back(f);
            }
        };
        if (dict.found("boundary")) {
            Cursor c{dict.lookupStream("boundary"), 0, dictPath + "/boundary"};
            c.open();
            while (!c.closeIf()) {
                PatchSpec p;
                p.name = c.word();
                // The patch dictionary: re-parse its tokens.
                c.expect('{');
                std::string body;
                int depth = 1;
                while (true) {
                    const io::Token& t = c.next();
                    if (t.isPunct('{')) ++depth;
                    if (t.isPunct('}') && --depth == 0) break;
                    body += t.toString() + " ";
                }
                p.dict = io::parseDictionary(body, dictPath + "/boundary/" + p.name);
                if (p.dict.found("faces")) {
                    Cursor fc{p.dict.lookupStream("faces"), 0, dictPath + "/boundary/" + p.name + "/faces"};
                    readFaces(fc, p);
                }
                if (!p.dict.found("type")) p.dict.setText("type", "patch");
                patches.push_back(std::move(p));
            }
        } else if (dict.found("patches")) {
            Cursor c{dict.lookupStream("patches"), 0, dictPath + "/patches"};
            c.open();
            while (!c.closeIf()) {
                PatchSpec p;
                const std::string type = c.word();
                p.name = c.word();
                p.dict.setText("type", type);
                readFaces(c, p);
                patches.push_back(std::move(p));
            }
        }
        std::string defaultName = "defaultFaces", defaultType = "empty";
        if (dict.found("defaultPatch")) {
            const io::Dictionary& dp = dict.subDict("defaultPatch");
            defaultName = dp.getOrDefault<std::string>("name", defaultName);
            defaultType = dp.getOrDefault<std::string>("type", defaultType);
        }

        // Points of every block.
        label nBlockPoints = 0, nCells = 0;
        for (Block& b : blocks) {
            createBlockPoints(b, verts, curves);
            b.pointOffset = nBlockPoints;
            b.cellOffset = nCells;
            nBlockPoints += b.nPoints();
            nCells += b.nCells();
        }

        // Merge the points of block faces shared by two blocks (same four
        // vertices), matched through the corners; blocks with repeated
        // vertices (collapsed edges) and faces with repeated vertices are
        // matched geometrically. Blocks that only overlap in space (overset
        // meshes) are not merged.
        Dsu dsu(nBlockPoints);
        auto faceGrid = [&](const Block& b, int f, auto&& visit) {
            const int d = f / 2;
            const int fixed = (f % 2 == 0) ? 0 : b.n[static_cast<std::size_t>(d)];
            const int a0 = d == 0 ? 1 : 0, a1 = d == 2 ? 1 : 2;  // the face axes
            for (int t = 0; t <= b.n[static_cast<std::size_t>(a1)]; ++t)
                for (int u = 0; u <= b.n[static_cast<std::size_t>(a0)]; ++u) {
                    std::array<int, 3> ijk{};
                    ijk[static_cast<std::size_t>(d)] = fixed;
                    ijk[static_cast<std::size_t>(a0)] = u;
                    ijk[static_cast<std::size_t>(a1)] = t;
                    visit(ijk);
                }
        };
        auto blockPointOf = [&](const Block& b, const std::array<int, 3>& ijk) {
            return b.pointOffset + b.pointIndex(ijk[0], ijk[1], ijk[2]);
        };
        auto vertexIJK = [&](const Block& b, int lv) {
            const auto o = cornerOffset(lv);
            return std::array<int, 3>{o[0] * b.n[0], o[1] * b.n[1], o[2] * b.n[2]};
        };
        // Geometric matching of two point lists (small lists only).
        auto matchGeometric = [&](const std::vector<label>& A, const std::vector<label>& B, const std::vector<Vec3>& PA,
                                  const std::vector<Vec3>& PB, double tol) {
            for (std::size_t x = 0; x < A.size(); ++x)
                for (std::size_t y = 0; y < B.size(); ++y)
                    if (A[x] != B[y] && mag(PA[x] - PB[y]) <= tol) dsu.unite(A[x], B[y]);
        };
        auto facePointList = [&](const Block& b, int f, std::vector<label>& ids, std::vector<Vec3>& pts) {
            faceGrid(b, f, [&](const std::array<int, 3>& ijk) {
                ids.push_back(blockPointOf(b, ijk));
                pts.push_back(b.points[static_cast<std::size_t>(b.pointIndex(ijk[0], ijk[1], ijk[2]))]);
            });
        };
        auto minSpacing = [&](const std::vector<Vec3>& pts) {
            double m = std::numeric_limits<double>::max();
            for (std::size_t x = 1; x < pts.size(); ++x) {
                const double d = mag(pts[x] - pts[x - 1]);
                if (d > 0) m = std::min(m, d);
            }
            return m == std::numeric_limits<double>::max() ? 0.0 : m;
        };
        for (std::size_t b1 = 0; b1 < blocks.size(); ++b1) {
            const Block& B1 = blocks[b1];
            std::set<label> distinct(B1.v.begin(), B1.v.end());
            // A block is also collapsed when two different vertices sit at
            // the same place (pipeCyclic's wedge: vertices 0 and 3).
            bool coincident = false;
            {
                std::array<Vec3, 8> c{};
                double size = 0;
                for (int lv = 0; lv < 8; ++lv) {
                    const auto ijk = vertexIJK(B1, lv);
                    c[static_cast<std::size_t>(lv)] =
                        B1.points[static_cast<std::size_t>(B1.pointIndex(ijk[0], ijk[1], ijk[2]))];
                }
                for (int x = 0; x < 8; ++x)
                    for (int y = x + 1; y < 8; ++y) size = std::max<double>(size, mag(c[x] - c[y]));
                for (int x = 0; x < 8; ++x)
                    for (int y = x + 1; y < 8; ++y)
                        if (B1.v[static_cast<std::size_t>(x)] != B1.v[static_cast<std::size_t>(y)] &&
                            mag(c[x] - c[y]) <= 1e-9 * size)
                            coincident = true;
            }
            if (distinct.size() < 8 || coincident) {
                // Collapsed edges: merge the coincident points of the
                // block's own faces.
                for (int f = 0; f < 6; ++f)
                    for (int g = f; g < 6; ++g) {
                        std::vector<label> ia, ib;
                        std::vector<Vec3> pa, pb;
                        facePointList(B1, f, ia, pa);
                        facePointList(B1, g, ib, pb);
                        matchGeometric(ia, ib, pa, pb, 1e-3 * std::min(minSpacing(pa), minSpacing(pb)));
                    }
            }
            for (std::size_t b2 = b1 + 1; b2 < blocks.size(); ++b2) {
                const Block& B2 = blocks[b2];
                for (int f1 = 0; f1 < 6; ++f1) {
                    std::array<label, 4> s1{};
                    for (int q = 0; q < 4; ++q)
                        s1[static_cast<std::size_t>(q)] = B1.v[static_cast<std::size_t>(kFace[f1][q])];
                    std::array<label, 4> k1 = s1;
                    std::sort(k1.begin(), k1.end());
                    for (int f2 = 0; f2 < 6; ++f2) {
                        std::array<label, 4> k2{};
                        for (int q = 0; q < 4; ++q)
                            k2[static_cast<std::size_t>(q)] = B2.v[static_cast<std::size_t>(kFace[f2][q])];
                        std::sort(k2.begin(), k2.end());
                        if (k1 != k2) continue;
                        const bool unique = std::adjacent_find(k1.begin(), k1.end()) == k1.end();
                        if (!unique) {
                            std::vector<label> ia, ib;
                            std::vector<Vec3> pa, pb;
                            facePointList(B1, f1, ia, pa);
                            facePointList(B2, f2, ib, pb);
                            matchGeometric(ia, ib, pa, pb, 1e-3 * std::min(minSpacing(pa), minSpacing(pb)));
                            continue;
                        }
                        // Corner correspondence: B1 face point (u, t) -> B2.
                        auto local2 = [&](label g) {
                            for (int lv = 0; lv < 8; ++lv)
                                if (B2.v[static_cast<std::size_t>(lv)] == g) return lv;
                            return -1;
                        };
                        auto local1 = [&](label g) {
                            for (int lv = 0; lv < 8; ++lv)
                                if (B1.v[static_cast<std::size_t>(lv)] == g) return lv;
                            return -1;
                        };
                        const int d = f1 / 2;
                        const int a0 = d == 0 ? 1 : 0, a1 = d == 2 ? 1 : 2;
                        // B1 corners of the face at (u,t) = (0,0), (n,0), (0,n).
                        std::array<int, 3> c00{}, cu{}, ct{};
                        c00[static_cast<std::size_t>(d)] = cu[static_cast<std::size_t>(d)] =
                            ct[static_cast<std::size_t>(d)] = (f1 % 2 == 0) ? 0 : B1.n[static_cast<std::size_t>(d)];
                        cu[static_cast<std::size_t>(a0)] = B1.n[static_cast<std::size_t>(a0)];
                        ct[static_cast<std::size_t>(a1)] = B1.n[static_cast<std::size_t>(a1)];
                        auto lvOf = [&](const std::array<int, 3>& ijk) {
                            for (int lv = 0; lv < 8; ++lv)
                                if (vertexIJK(B1, lv) == ijk) return lv;
                            return -1;
                        };
                        const auto P00 = vertexIJK(B2, local2(B1.v[static_cast<std::size_t>(lvOf(c00))]));
                        const auto Pu = vertexIJK(B2, local2(B1.v[static_cast<std::size_t>(lvOf(cu))]));
                        const auto Pt = vertexIJK(B2, local2(B1.v[static_cast<std::size_t>(lvOf(ct))]));
                        (void)local1;
                        const int nu = B1.n[static_cast<std::size_t>(a0)], nt = B1.n[static_cast<std::size_t>(a1)];
                        std::array<int, 3> du{}, dt{};
                        for (int q = 0; q < 3; ++q) {
                            du[static_cast<std::size_t>(q)] =
                                Pu[static_cast<std::size_t>(q)] - P00[static_cast<std::size_t>(q)];
                            dt[static_cast<std::size_t>(q)] =
                                Pt[static_cast<std::size_t>(q)] - P00[static_cast<std::size_t>(q)];
                        }
                        auto steps = [](const std::array<int, 3>& v) {
                            return std::abs(v[0]) + std::abs(v[1]) + std::abs(v[2]);
                        };
                        if (steps(du) != nu || steps(dt) != nt)
                            throw std::runtime_error(dictPath + ": blocks " + std::to_string(b1) + " and " +
                                                     std::to_string(b2) +
                                                     " share a face but have different numbers of cells on it");
                        faceGrid(B1, f1, [&](const std::array<int, 3>& ijk) {
                            const int u = ijk[static_cast<std::size_t>(a0)], t = ijk[static_cast<std::size_t>(a1)];
                            std::array<int, 3> q{};
                            for (int r = 0; r < 3; ++r)
                                q[static_cast<std::size_t>(r)] = P00[static_cast<std::size_t>(r)] +
                                                                 du[static_cast<std::size_t>(r)] / nu * u +
                                                                 dt[static_cast<std::size_t>(r)] / nt * t;
                            dsu.unite(blockPointOf(B1, ijk), blockPointOf(B2, q));
                        });
                    }
                }
            }
        }
        // Number the points in order of first appearance.
        std::vector<label> globalPoint(static_cast<std::size_t>(nBlockPoints), -1);
        PolyMesh mesh;
        for (label g = 0; g < nBlockPoints; ++g) {
            const label r = dsu.find(g);
            if (globalPoint[static_cast<std::size_t>(r)] < 0) {
                globalPoint[static_cast<std::size_t>(r)] = mesh.nPoints();
                mesh.points.emplace_back();
            }
            globalPoint[static_cast<std::size_t>(g)] = globalPoint[static_cast<std::size_t>(r)];
        }
        // A merged point takes its position from the last block that has it
        // (shared faces of blocks with slightly different gradings).
        for (const Block& b : blocks)
            for (label q = 0; q < b.nPoints(); ++q)
                mesh.points[static_cast<std::size_t>(globalPoint[static_cast<std::size_t>(b.pointOffset + q)])] =
                    scale * b.points[static_cast<std::size_t>(q)];
        mesh.nCells = nCells;

        // Cells and their faces.
        auto cellPoint = [&](const Block& b, int i, int j, int k, int corner) {
            const auto o = cornerOffset(corner);
            return globalPoint[static_cast<std::size_t>(b.pointOffset + b.pointIndex(i + o[0], j + o[1], k + o[2]))];
        };
        // Face of cell c (global), model face f.
        auto cellFace = [&](std::size_t bi, int i, int j, int k, int f) {
            std::vector<label> fv;
            for (int q = 0; q < 4; ++q) {
                const label p = cellPoint(blocks[bi], i, j, k, kFace[f][q]);
                if (fv.empty() || fv.back() != p) fv.push_back(p);
            }
            while (fv.size() > 1 && fv.front() == fv.back()) fv.pop_back();
            return fv;
        };
        std::vector<std::vector<std::vector<label>>> faces(static_cast<std::size_t>(nCells));
        for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
            const Block& b = blocks[bi];
            for (int k = 0; k < b.n[2]; ++k)
                for (int j = 0; j < b.n[1]; ++j)
                    for (int i = 0; i < b.n[0]; ++i) {
                        auto& cf = faces[static_cast<std::size_t>(b.cellOffset + b.cellIndex(i, j, k))];
                        for (int f = 0; f < 6; ++f) cf.push_back(cellFace(bi, i, j, k, f));
                        // A prism (one face collapsed to a line): when the
                        // collapsed face's edges 0-1 and 2-3 vanished, one
                        // quad face starts at its last vertex, as in OpenFOAM
                        // (its prism numbering). Which one was found by
                        // collapsing each face of a single-cell block.
                        std::set<label> distinct;
                        for (int c = 0; c < 8; ++c) distinct.insert(cellPoint(b, i, j, k, c));
                        if (distinct.size() == 6)
                            for (int f = 0; f < 6; ++f) {
                                std::array<label, 4> r{};
                                for (int q = 0; q < 4; ++q)
                                    r[static_cast<std::size_t>(q)] = cellPoint(b, i, j, k, kFace[f][q]);
                                constexpr int kRotated[6] = {1, 3, 3, 5, 5, 1};
                                auto& opp = cf[static_cast<std::size_t>(kRotated[f])];
                                if (r[0] == r[1] && r[2] == r[3] && r[0] != r[2] && opp.size() == 4)
                                    std::rotate(opp.rbegin(), opp.rbegin() + 1, opp.rend());
                            }
                    }
        }
        // Match faces.
        std::map<std::vector<label>, std::pair<label, int>> open;
        struct Internal {
            label own, nbr;
            int f;
        };
        std::vector<Internal> internal;
        std::vector<std::vector<label>> neighbourOf(static_cast<std::size_t>(nCells), std::vector<label>(6, -1));
        for (label c = 0; c < nCells; ++c)
            for (int f = 0; f < 6; ++f) {
                std::vector<label> key = faces[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)];
                if (key.size() < 3) continue;  // collapsed face
                std::sort(key.begin(), key.end());
                auto it = open.find(key);
                if (it == open.end()) {
                    open.emplace(std::move(key), std::make_pair(c, f));
                } else {
                    const auto [oc, of] = it->second;
                    internal.push_back({oc, c, of});
                    neighbourOf[static_cast<std::size_t>(oc)][static_cast<std::size_t>(of)] = c;
                    neighbourOf[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)] = oc;
                    open.erase(it);
                }
            }
        std::sort(internal.begin(), internal.end(),
                  [](const Internal& a, const Internal& b) { return a.own != b.own ? a.own < b.own : a.nbr < b.nbr; });
        mesh.faceOffsets.push_back(0);
        auto addFace = [&](const std::vector<label>& fv, label own) {
            for (label p : fv) mesh.faceVertices.push_back(p);
            mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
            mesh.owner.push_back(own);
        };
        for (const Internal& f : internal) {
            addFace(faces[static_cast<std::size_t>(f.own)][static_cast<std::size_t>(f.f)], f.own);
            mesh.neighbour.push_back(f.nbr);
        }

        // Boundary faces of the block face (bi, f), in OpenFOAM's order.
        std::vector<char> used(static_cast<std::size_t>(nCells) * 6, 0);
        auto blockFaceCells = [&](std::size_t bi, int f, auto&& visit) {
            const Block& b = blocks[bi];
            const int d = f / 2;
            const int fixed = (f % 2 == 0) ? 0 : b.n[static_cast<std::size_t>(d)] - 1;
            if (d == 0) {
                for (int k = 0; k < b.n[2]; ++k)
                    for (int j = 0; j < b.n[1]; ++j) visit(fixed, j, k);
            } else if (d == 1) {
                for (int i = 0; i < b.n[0]; ++i)
                    for (int k = 0; k < b.n[2]; ++k) visit(i, fixed, k);
            } else {
                for (int i = 0; i < b.n[0]; ++i)
                    for (int j = 0; j < b.n[1]; ++j) visit(i, j, fixed);
            }
        };
        auto findBlockFace = [&](const std::array<label, 4>& pf, const std::string& where) {
            std::array<label, 4> s = pf;
            std::sort(s.begin(), s.end());
            for (std::size_t bi = 0; bi < blocks.size(); ++bi)
                for (int f = 0; f < 6; ++f) {
                    std::array<label, 4> t{};
                    for (int q = 0; q < 4; ++q)
                        t[static_cast<std::size_t>(q)] = blocks[bi].v[static_cast<std::size_t>(kFace[f][q])];
                    std::sort(t.begin(), t.end());
                    if (s == t) return std::make_pair(bi, f);
                }
            throw std::runtime_error(where + ": face (" + std::to_string(pf[0]) + " " + std::to_string(pf[1]) + " " +
                                     std::to_string(pf[2]) + " " + std::to_string(pf[3]) +
                                     ") is not a face of any block");
        };
        // The cell faces (cell * 6 + model face) of every patch.
        const bool overset = oversetLoaded(io::readDictionary((fs::path(caseDir) / "system" / "controlDict").string()));
        std::vector<std::vector<label>> patchCellFaces(patches.size());
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            const PatchSpec& p = patches[pi];
            for (const auto& pf : p.faces) {
                const auto [bi, f] = findBlockFace(pf, dictPath + "/boundary/" + p.name);
                blockFaceCells(bi, f, [&, bi = bi, f = f](int i, int j, int k) {
                    const label c = blocks[bi].cellOffset + blocks[bi].cellIndex(i, j, k);
                    if (neighbourOf[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)] >= 0)
                        throw std::runtime_error(dictPath + ": patch " + p.name + " uses an internal face of block " +
                                                 std::to_string(bi));
                    used[static_cast<std::size_t>(c) * 6 + static_cast<std::size_t>(f)] = 1;
                    if (faces[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)].size() >= 3)
                        patchCellFaces[pi].push_back(c * 6 + f);
                });
            }
        }
        // Faces in no patch: to the patch named like the default patch, or
        // to a new default patch.
        std::vector<label> defaultFaces;
        bool anyDefault = false;
        for (std::size_t bi = 0; bi < blocks.size(); ++bi)
            for (int f = 0; f < 6; ++f)
                blockFaceCells(bi, f, [&, bi, f](int i, int j, int k) {
                    const label c = blocks[bi].cellOffset + blocks[bi].cellIndex(i, j, k);
                    const std::size_t u = static_cast<std::size_t>(c) * 6 + static_cast<std::size_t>(f);
                    if (neighbourOf[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)] >= 0 || used[u]) return;
                    used[u] = 1;
                    anyDefault = true;  // a default patch even if all its faces collapse
                    if (faces[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)].size() >= 3)
                        defaultFaces.push_back(c * 6 + f);
                });
        std::vector<Patch> outPatches;
        io::MeshExtras extras;
        bool defaultUsed = false;
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            if (patches[pi].name == defaultName) {
                patchCellFaces[pi].insert(patchCellFaces[pi].end(), defaultFaces.begin(), defaultFaces.end());
                defaultUsed = true;
            }
        }
        if (!defaultUsed && anyDefault) {
            PatchSpec dp;
            dp.name = defaultName;
            dp.dict.setText("type", defaultType);
            patches.push_back(std::move(dp));
            patchCellFaces.push_back(defaultFaces);
        }
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            Patch op;
            op.name = patches[pi].name;
            op.type = patches[pi].dict.get<std::string>("type");
            op.start = mesh.nFaces();
            for (label cf : patchCellFaces[pi])
                addFace(faces[static_cast<std::size_t>(cf / 6)][static_cast<std::size_t>(cf % 6)], cf / 6);
            op.size = mesh.nFaces() - op.start;
            outPatches.push_back(op);
            extras.patches.push_back(patchEntry(patches[pi].name, patches[pi].dict, "blockMesh", overset));
        }
        mesh.patches = outPatches;

        // Cyclic patches: their neighbour halves are ordered to match the
        // owner halves, as OpenFOAM's topology change does.
        bool ordered = false;
        for (const Patch& p : mesh.patches) ordered = ordered || isOrderedCyclicType(p.type);
        if (ordered) {
            std::cout << "Detected cyclic patches; ordering boundary faces\n";
            const MeshGeometry geo = computeGeometry(mesh);
            std::vector<std::vector<label>> pf(mesh.patches.size());
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                for (label k = 0; k < mesh.patches[p].size; ++k) pf[p].push_back(mesh.patches[p].start + k);
            std::vector<label> rotateBy(static_cast<std::size_t>(mesh.nFaces()), 0);
            orderCyclicHalves(mesh, geo, mesh.patches, extras.patches, pf, rotateBy,
                              std::vector<char>(mesh.patches.size(), 1));
            PolyMesh re = mesh;
            re.faceVertices.resize(
                static_cast<std::size_t>(mesh.faceOffsets[static_cast<std::size_t>(mesh.nInternalFaces())]));
            re.faceOffsets.resize(static_cast<std::size_t>(mesh.nInternalFaces()) + 1);
            re.owner.resize(static_cast<std::size_t>(mesh.nInternalFaces()));
            for (const auto& list : pf)
                for (label f : list) {
                    const label n = mesh.faceSize(f);
                    const label r = rotateBy[static_cast<std::size_t>(f)];
                    for (label k = 0; k < n; ++k) re.faceVertices.push_back(mesh.face(f)[(k + r) % n]);
                    re.faceOffsets.push_back(static_cast<label>(re.faceVertices.size()));
                    re.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                }
            mesh = std::move(re);
        }

        // mergePatchPairs (before the cell zones, as v1912 does): one
        // integral slidingInterface per pair in an attachPolyTopoChanger,
        // then attach(true) drops every patch left without faces.
        if (!mergePairs.empty()) {
            std::cout << "Creating merge patch pairs\n\n";
            mergePatchPairs(mesh, extras, mergePairs, wo.binary);
            ordered = true;  // the topology change writes every zone file
        } else {
            std::cout << "\nThere are no merge patch pairs\n";
        }

        // Cell zones from block names.
        std::vector<std::string> zoneNames;
        for (const Block& b : blocks)
            if (!b.zone.empty() && std::find(zoneNames.begin(), zoneNames.end(), b.zone) == zoneNames.end())
                zoneNames.push_back(b.zone);
        for (const std::string& zn : zoneNames) {
            io::Zone z;
            z.name = zn;
            z.type = "cellZone";
            for (const Block& b : blocks)
                if (b.zone == zn)
                    for (label c = 0; c < b.nCells(); ++c) z.labels.push_back(b.cellOffset + c);
            extras.cellZones.push_back(std::move(z));
        }

        const fs::path outDir = fs::path(io::polyMeshDir(caseDir, region));
        {
            std::error_code ec;
            for (const char* f :
                 {"points", "faces", "owner", "neighbour", "boundary", "cellZones", "faceZones", "pointZones", "sets"})
                for (const std::string& suffix : {std::string(), std::string(".gz")})
                    fs::remove_all(outDir / (std::string(f) + suffix), ec);
        }
        std::cout << "Writing polyMesh with " << extras.cellZones.size() << " cellZones\n";
        const std::string location = (fs::path("constant") / regionPath / "polyMesh").string();
        io::writePolyMesh(mesh, outDir.string(), wo, &extras, location);
        if (ordered) {
            // The topology change writes every zone file.
            if (extras.cellZones.empty())
                io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (extras.faceZones.empty())
                io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (extras.pointZones.empty())
                io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        }
        std::cout << "----------------\nMesh Information\n----------------\n"
                  << "  nPoints: " << mesh.nPoints() << "\n  nCells: " << mesh.nCells << "\n  nFaces: " << mesh.nFaces()
                  << "\n  nInternalFaces: " << mesh.nInternalFaces()
                  << "\n----------------\nPatches\n----------------\n";
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            std::cout << "  patch " << p << " (start: " << mesh.patches[p].start << " size: " << mesh.patches[p].size
                      << ") name: " << mesh.patches[p].name << "\n";
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela blockMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
