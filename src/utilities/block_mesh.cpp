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
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "ami_log.hpp"
#include "coupled_order13.hpp"
#include "field_files.hpp"
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "mesh_edges.hpp"
#include "non_conformal13.hpp"
#include "sliding_interface.hpp"
#include "topo_change.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/patch_entries.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
// The case carries an OpenFOAM v2412 (or later) banner: its arcs and edge
// end points (round-off level differences from v1912).
bool g_esi2412 = false;
// v2112 and later: vector scale/prescale, the point `transform`, the
// convertToMeters compatibility warning, transforms after the projection.
bool g_esi2112 = false;
// The ESI release whose rules a mesh-changing step follows (each from the
// release where OpenFOAM changed it; see the uses).
// v2006: searchableExtrudedCircle::findNearest (curve searched within the
// distance plus the radius), projectFace's zero-residual stop.
bool g_esi2006 = false;
// v2012: lineEdge's end points at the ends, arcEdge from three points
// (calcFromMidPoint), searchableSphere rewritten (radii, nearest point).
bool g_esi2012 = false;
// v2206: searchableExtrudedCircle removes the axial part along each
// point's own axial vector (removeCollinear).
bool g_esi2206 = false;
// v2212: mergePatchPairs rewritten (one attach per pair, Side0/Side1
// zones, cleanup of the merged patches and zones).
bool g_esi2212 = false;
// v2406: blockMesh writes at least 10 digits (IOstream::minPrecision).
bool g_esi2406 = false;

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
        if (x.isLabel()) return x.labelValue;
        // ESI since v2006 reads an integral floating-point value (within 1e-4, rounded)
        // where a label is expected, e.g. from #eval round(...).
        if (x.isScalar() && io::esiSince(2006)) {
            const double r = std::round(x.scalarValue);
            if (std::abs(x.scalarValue - r) <= 1e-4) return static_cast<long long>(r);
        }
        throw std::runtime_error(where + ": expected an integer, found '" + x.toString() + "'");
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
// (gradingDescriptor::correct: a negative ratio r stands for 1/-r.)
double correctedRatio(double r) { return r < 0 ? 1.0 / (-r) : r; }

Grading readGrading(Cursor& c) {
    Grading g;
    if (c.peek().isNumber()) {
        g.push_back({1, 1, correctedRatio(c.number())});
        return g;
    }
    c.open();
    while (!c.closeIf()) {
        // (A gradingDescriptor read from a bare ratio: one whole segment.)
        if (c.peek().isNumber()) {
            g.push_back({1, 1, correctedRatio(c.number())});
            continue;
        }
        c.open();
        Segment s;
        s.length = c.number();
        s.cells = c.number();
        s.ratio = correctedRatio(c.number());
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
    // lineDivide: with fewer cells than segments the edge is divided
    // uniformly.
    if (n < static_cast<int>(g.size())) {
        for (int i = 1; i < n; ++i) lam[static_cast<std::size_t>(i)] = static_cast<double>(i) / n;
        lam[static_cast<std::size_t>(n)] = 1.0;
        return lam;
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
    // Each segment starts at the previous segment's last division, and
    // the arithmetic follows lineDivide's: (L*(1 - q^k))/(1 - q^m).
    std::size_t p = 0;
    double start = 0;
    for (std::size_t s = 0; s < g.size(); ++s) {
        const int m = nd[s];
        const double L = g[s].length / sumL;
        const double r = g[s].ratio;
        for (int k = 1; k <= m; ++k) {
            if (std::abs(r - 1.0) <= 1e-300) {
                lam[++p] = start + L * static_cast<double>(k) / m;
            } else {
                const double q = m > 1 ? std::pow(r, 1.0 / (m - 1)) : 0.0;
                lam[++p] = start + L * (1.0 - std::pow(q, k)) / (1.0 - std::pow(q, m));
            }
        }
        if (m > 0) start = lam[p];
    }
    // (The last segment's own end replaces the 1 lineDivide set first.)
    return lam;
}

// ------------------------------------------------------------ curved edges

// Searchable geometry for projection (v1912 searchableSphere and
// searchableCylinder, end caps included): findNearest within a squared
// search distance, the surface normal at a hit and the bounding box, with
// OpenFOAM's arithmetic.
constexpr double kSmallD = 1e-15, kRootVSmallD = 1e-150, kVSmallD = 1e-300, kGreatD = 1e15;

namespace spheroid {
constexpr int kMaxIters = 100;
constexpr double kTolCloseness = 1e-3;
inline bool equal(double a, double b) { return std::abs(a - b) <= 1e-300; }
inline double sqr(double x) { return x * x; }

double rootEllipse(double r0, double z0, double z1, double g) {
    const double n0 = r0 * z0;
    double s0 = z1 - 1;
    double s1 = (g < 0 ? 0 : std::hypot(n0, z1) - 1);
    double s = 0;
    int nIters = 0;
    while (nIters++ < kMaxIters) {
        s = (s0 + s1) / 2;
        if (equal(s, s0) || equal(s, s1)) break;
        g = sqr(n0 / (s + r0)) + sqr(z1 / (s + 1)) - 1;
        if (std::abs(g) < kTolCloseness) break;
        if (g > 0)
            s0 = s;
        else
            s1 = s;
    }
    return s;
}

double rootEllipsoid(double r0, double r1, double z0, double z1, double z2, double g) {
    const double n0 = r0 * z0;
    const double n1 = r1 * z1;
    double s0 = z2 - 1;
    double s1 = (g < 0 ? 0 : std::sqrt(sqr(n0) + sqr(n1) + sqr(z2)) - 1);
    double s = 0;
    int nIters = 0;
    while (nIters++ < kMaxIters) {
        s = (s0 + s1) / 2;
        if (equal(s, s0) || equal(s, s1)) break;
        g = sqr(n0 / (s + r0)) + sqr(n1 / (s + r1)) + sqr(z2 / (s + 1)) - 1;
        if (std::abs(g) < kTolCloseness) break;
        if (g > 0)
            s0 = s;
        else
            s1 = s;
    }
    return s;
}

// Squared distance to the ellipse (e0 >= e1) from (y0, y1) >= 0.
double ellipse(double e0, double e1, double y0, double y1, double& x0, double& x1) {
    if (equal(y1, 0)) {
        const double numer0 = e0 * y0;
        const double denom0 = sqr(e0) - sqr(e1);
        if (numer0 < denom0) {
            const double xde0 = numer0 / denom0;
            x0 = e0 * xde0;
            x1 = e1 * std::sqrt(1 - sqr(xde0));
            return sqr(x0 - y0) + sqr(x1);
        }
        x0 = e0;
        x1 = 0;
        return sqr(y0 - e0);
    }
    if (equal(y0, 0)) {
        x0 = 0;
        x1 = e1;
        return sqr(y1 - e1);
    }
    const double z0 = y0 / e0;
    const double z1 = y1 / e1;
    double eval = sqr(z0) + sqr(z1);
    const double g = eval - 1;
    if (std::abs(g) < kTolCloseness) {
        x0 = y0;
        x1 = y1;
        if (!equal(eval, 1)) {
            eval = std::sqrt(eval);
            x0 /= eval;
            x1 /= eval;
        }
        return sqr(x0 - y0) + sqr(x1 - y1);
    }
    const double r0 = sqr(e0 / e1);
    const double sbar = rootEllipse(r0, z0, z1, g);
    x0 = r0 * y0 / (sbar + r0);
    x1 = y1 / (sbar + 1);
    eval = sqr(x0 / e0) + sqr(x1 / e1);
    if (!equal(eval, 1)) {
        eval = std::sqrt(eval);
        x0 /= eval;
        x1 /= eval;
    }
    return sqr(x0 - y0) + sqr(x1 - y1);
}

// Squared distance to the ellipsoid (e0 >= e1 >= e2) from (y0, y1, y2) >= 0.
double ellipsoid(double e0, double e1, double e2, double y0, double y1, double y2, double& x0, double& x1, double& x2) {
    if (equal(y2, 0)) {
        const double numer0 = e0 * y0;
        const double numer1 = e1 * y1;
        const double denom0 = sqr(e0) - sqr(e2);
        const double denom1 = sqr(e1) - sqr(e2);
        if (numer0 < denom0 && numer1 < denom1) {
            const double xde0 = numer0 / denom0;
            const double xde1 = numer1 / denom1;
            const double disc = (1 - sqr(xde0) - sqr(xde1));
            if (disc > 0) {
                x0 = e0 * xde0;
                x1 = e1 * xde1;
                x2 = e2 * std::sqrt(disc);
                return sqr(x0 - y0) + sqr(x1 - y1) + sqr(x2);
            }
        }
        x2 = 0;
        return ellipse(e0, e1, y0, y1, x0, x1);
    }
    if (equal(y1, 0)) {
        x1 = 0;
        if (equal(y0, 0)) {
            x0 = 0;
            x2 = e2;
            return sqr(y2 - e2);
        }
        return ellipse(e0, e2, y0, y2, x0, x2);
    }
    if (equal(y0, 0)) {
        x0 = 0;
        return ellipse(e1, e2, y1, y2, x1, x2);
    }
    const double z0 = y0 / e0;
    const double z1 = y1 / e1;
    const double z2 = y2 / e2;
    double eval = sqr(z0) + sqr(z1) + sqr(z2);
    const double g = eval - 1;
    if (std::abs(g) < kTolCloseness) {
        x0 = y0;
        x1 = y1;
        x2 = y2;
        if (equal(eval, 1)) return 0;
        eval = std::sqrt(eval);
        x0 /= eval;
        x1 /= eval;
        x2 /= eval;
        return sqr(x0 - y0) + sqr(x1 - y1) + sqr(x2 - y2);
    }
    const double r0 = sqr(e0 / e2);
    const double r1 = sqr(e1 / e2);
    const double sbar = rootEllipsoid(r0, r1, z0, z1, z2, g);
    x0 = r0 * y0 / (sbar + r0);
    x1 = r1 * y1 / (sbar + r1);
    x2 = y2 / (sbar + 1);
    eval = sqr(x0 / e0) + sqr(x1 / e1) + sqr(x2 / e2);
    if (!equal(eval, 1)) {
        eval = std::sqrt(eval);
        x0 /= eval;
        x1 /= eval;
        x2 /= eval;
    }
    return sqr(x0 - y0) + sqr(x1 - y1) + sqr(x2 - y2);
}
}  // namespace spheroid

struct NearHit {
    bool hit = false;
    Vec3 pt{};
};

// A triSurfaceMesh: the triangles as triSurface reads them and the
// indexedOctree triSurfaceSearch builds over them.
struct TriGeom {
    std::vector<Vec3> pts;
    std::vector<std::array<int, 3>> tris;
    octree::Tree tree;
};

// An extrudedCircle's centre curve (edgeMesh) and the indexedOctree
// over its edges (treeDataEdge).
struct CurveGeom {
    std::vector<Vec3> pts;
    std::vector<std::array<label, 2>> edges;
    std::vector<std::vector<label>> pointEdges;  // ascending edge order
    octree::Tree tree;
    Vec3 lo{}, hi{};  // bounds(): a cube about the points' box centre
    Vec3 vec(label e) const {
        const auto& ed = edges[static_cast<std::size_t>(e)];
        return pts[static_cast<std::size_t>(ed[1])] - pts[static_cast<std::size_t>(ed[0])];
    }
    label other(label e, label p) const {
        const auto& ed = edges[static_cast<std::size_t>(e)];
        return ed[0] == p ? ed[1] : (ed[1] == p ? ed[0] : -1);
    }
};

// line::nearestDist(p): nearest point of segment a-b to p.
inline Vec3 segmentNearest(const Vec3& a, const Vec3& b, const Vec3& p) {
    const Vec3 v = b - a;
    const Vec3 w = p - a;
    const double c1 = dot(v, w);
    if (c1 <= 0) return a;
    const double c2 = dot(v, v);
    if (c2 <= c1) return b;
    return a + (c1 / c2) * v;
}

// vector::normalise: zero below ROOTVSMALL.
inline Vec3 normalisedV(const Vec3& v) {
    const double m = mag(v);
    return m < kRootVSmallD ? Vec3{0, 0, 0} : v / m;
}

// indexedOctree<treeDataEdge>::findNearest: the nearest edge (strictly
// nearer edges win, leaves visited nearest-first); -1 when none is within
// distSqr.
inline label curveNearest(const CurveGeom& C, const Vec3& sample, double distSqr, Vec3& hitPt) {
    return C.tree.findNearest(
        sample, distSqr, [&](const std::vector<label>& ids, const Vec3& smp, double& bd, label& bi) {
            for (label e : ids) {
                const auto& ed = C.edges[static_cast<std::size_t>(e)];
                const Vec3 np =
                    segmentNearest(C.pts[static_cast<std::size_t>(ed[0])], C.pts[static_cast<std::size_t>(ed[1])], smp);
                const double dist = mag(smp - np);
                if (dist * dist < bd) {
                    bd = dist * dist;
                    bi = e;
                    hitPt = np;
                }
            }
        });
}

// edgeMesh from a legacy ASCII VTK POLYDATA file (VTKedgeFormat): the
// points as listed, each LINES polyline split into its segments.
inline CurveGeom readVtkCurve(const std::string& file) {
    // OpenFOAM's IFstream reads "<file>.gz" when the file itself is missing.
    std::string text;
    try {
        text = io::readFileContents(file);
    } catch (const std::exception&) {
        throw std::runtime_error("Cannot open edgeMesh file " + file);
    }
    std::istringstream in(text);
    std::string line;
    // v2412's reader (vtkUnstructuredReader, debug) reports what it reads.
    std::ostringstream log;
    for (int i = 0; i < 3 && std::getline(in, line); ++i) {
        if (i == 2 && line.rfind("ASCII", 0) != 0) io::refuse("blockMesh", file + ": binary VTK edge files");
        if (i == 0) {
            log << "Header   : \"" << line << "\"\n";
            std::istringstream ws(line);
            std::vector<std::string> w;
            for (std::string x; ws >> x;) w.push_back(x);
            if (w.size() >= 4 && w[w.size() - 2] == "Version") {
                char* end = nullptr;
                const float ver = std::strtof(w.back().c_str(), &end);
                if (end && *end == '\0' && end != w.back().c_str()) {
                    if (g_esi2412 && ver >= 5.0f)
                        io::refuse("blockMesh", file + ": VTK 5 (offsets/connectivity) edge files");
                    std::ostringstream vs;
                    vs << std::setprecision(6) << ver;
                    log << "Version  : " << vs.str() << "\n";
                }
            }
        } else {
            log << (i == 1 ? "Title    : " : "dataType : ") << "\"" << line << "\"\n";
        }
    }
    const auto lineNo = [&]() {
        const auto pos = static_cast<std::size_t>(in.tellg());
        return 1 +
               std::count(text.begin(), text.begin() + static_cast<std::ptrdiff_t>(std::min(pos, text.size())), '\n');
    };
    CurveGeom C;
    std::size_t nLines = 0;
    std::string tok;
    while (in >> tok) {
        log << "line:" << lineNo() << " tag:" << tok << "\n";
        if (tok == "DATASET") {
            in >> tok;
            log << "geomType : " << tok << "\n";
            if (tok != "POLYDATA") io::refuse("blockMesh", file + ": VTK dataset " + tok + " (POLYDATA only)");
        } else if (tok == "POINTS") {
            std::size_t n;
            in >> n >> tok;
            log << "Reading " << n << " coordinates\n";
            C.pts.resize(n);
            for (Vec3& q : C.pts) in >> q.x >> q.y >> q.z;
        } else if (tok == "LINES") {
            std::size_t nl, sz;
            in >> nl >> sz;
            log << "Reading " << nl << " lines (single block)\n";
            nLines += nl;
            for (std::size_t l = 0; l < nl; ++l) {
                std::size_t k;
                in >> k;
                std::vector<label> v(k);
                for (label& x : v) in >> x;
                for (std::size_t i = 1; i < k; ++i) C.edges.push_back({v[i - 1], v[i]});
            }
        } else if (tok == "VERTICES" || tok == "POLYGONS" || tok == "TRIANGLE_STRIPS" || tok == "POINT_DATA" ||
                   tok == "CELL_DATA" || tok == "FIELD") {
            io::refuse("blockMesh", file + ": VTK section " + tok + " in an edge file");
        } else {
            throw std::runtime_error(file + ": unexpected VTK token " + tok);
        }
        if (!in) throw std::runtime_error(file + ": truncated VTK file");
    }
    if (g_esi2412)
        std::cout << log.str() << "Read points:" << C.pts.size() << " cells:0 faces:0 lines:" << nLines
                  << "\n\nCell fields:\n\n\nPoint fields:\n\n\nOther fields:\n";
    C.pointEdges.assign(C.pts.size(), {});
    for (std::size_t e = 0; e < C.edges.size(); ++e)
        for (label q : C.edges[e]) {
            if (q < 0 || q >= static_cast<label>(C.pts.size()))
                throw std::runtime_error(file + ": point label out of range");
            C.pointEdges[static_cast<std::size_t>(q)].push_back(static_cast<label>(e));
        }
    return C;
}

struct Geometry {
    enum class Kind { cylinder, sphere, triSurface, plate, extrudedCircle } kind = Kind::sphere;
    int normalDir = 0;  // plate: the zero span component (origin p1, span p2)
    std::shared_ptr<CurveGeom> curve;
    // v2412 spheroid: per-axis radii, their order (largest first) and shape.
    bool spheroid = false;
    std::array<double, 3> radii{};
    std::array<int, 3> order{0, 1, 2};
    enum class Shape { general, oblate, prolate } shape = Shape::general;
    std::string name;
    Vec3 p1{}, p2{};  // cylinder axis ends; sphere origin in p1
    double radius = 0;
    double magDir = 0;
    Vec3 unitDir{};
    std::shared_ptr<TriGeom> tri;
    // triSurfaceMesh: per hit, the triangle (for its normal).
    mutable label lastTri = -1;

    void init() {
        if (kind == Kind::cylinder) {
            magDir = mag(p2 - p1);
            unitDir = (p2 - p1) / magDir;
        }
    }

    NearHit findNearest(const Vec3& sample, double nearestDistSqr) const {
        NearHit h;
        h.pt = sample;
        if (kind == Kind::triSurface) {
            // treeDataTriSurface::findNearestOp: strictly nearer triangles win.
            Vec3 best{};
            const TriGeom& T = *tri;
            lastTri = T.tree.findNearest(
                sample, nearestDistSqr, [&](const std::vector<label>& ids, const Vec3& smp, double& bd, label& bi) {
                    for (label ti : ids) {
                        const auto& f = T.tris[static_cast<std::size_t>(ti)];
                        const Vec3 np = trigeom::triNearest(T.pts[static_cast<std::size_t>(f[0])],
                                                            T.pts[static_cast<std::size_t>(f[1])],
                                                            T.pts[static_cast<std::size_t>(f[2])], smp);
                        const double dist = mag(np - smp);
                        const double d2 = dist * dist;
                        if (d2 < bd) {
                            bd = d2;
                            bi = ti;
                            best = np;
                        }
                    }
                });
            if (lastTri != -1) {
                h.hit = true;
                h.pt = best;
            }
            return h;
        }
        if (kind == Kind::plate) {
            // searchablePlate::findNearest: clamp into the rectangle.
            double q[3] = {sample.x, sample.y, sample.z};
            const double o[3] = {p1.x, p1.y, p1.z}, sp[3] = {p2.x, p2.y, p2.z};
            q[normalDir] = o[normalDir];
            for (int d = 0; d < 3; ++d) {
                if (d == normalDir) continue;
                if (q[d] < o[d])
                    q[d] = o[d];
                else if (q[d] > o[d] + sp[d])
                    q[d] = o[d] + sp[d];
            }
            h.pt = octree::v3(q[0], q[1], q[2]);
            h.hit = !(magSqr(h.pt - sample) > nearestDistSqr);
            if (!h.hit) h.pt = sample;
            return h;
        }
        if (kind == Kind::extrudedCircle) {
            Vec3 cp{};
            if (g_esi2006) {
                // v2006+ searchableExtrudedCircle::findNearest: the centre
                // curve is searched within the distance plus the radius; a
                // sample on the curve, or whose surface lies further than
                // the distance, is a miss.
                const double nearestDist = std::sqrt(static_cast<double>(nearestDistSqr));
                const double searchDistSqr = (nearestDist + radius) * (nearestDist + radius);
                if (curveNearest(*curve, sample, static_cast<scalar>(searchDistSqr), cp) != -1) {
                    const Vec3 d = sample - cp;
                    const double sd = mag(d);
                    if (sd >= 1e-150 && !(std::abs(radius - sd) > nearestDist)) {
                        h.hit = true;
                        h.pt = cp + (d / static_cast<scalar>(sd)) * radius;
                    }
                }
                return h;
            }
            if (curveNearest(*curve, sample, nearestDistSqr, cp) != -1) {
                h.hit = true;
                h.pt = cp + normalisedV(sample - cp) * radius;
            }
            return h;
        }
        if (kind == Kind::sphere && spheroid) {
            using spheroid::sqr;
            const int ma = order[0], me = order[1], mi = order[2];
            std::array<double, 3> rel{static_cast<double>(sample.x) - static_cast<double>(p1.x),
                                      static_cast<double>(sample.y) - static_cast<double>(p1.y),
                                      static_cast<double>(sample.z) - static_cast<double>(p1.z)};
            unsigned octant = 0;
            for (int k = 0; k < 3; ++k)
                if (rel[static_cast<std::size_t>(k)] < 0) octant |= 1u << k;
            for (int k = 0; k < 3; ++k)
                if (octant & (1u << k)) rel[static_cast<std::size_t>(k)] = -rel[static_cast<std::size_t>(k)];
            std::array<double, 3> near{rel[0], rel[1], rel[2]};
            auto at = [](std::array<double, 3>& a, int k) -> double& { return a[static_cast<std::size_t>(k)]; };
            const std::array<double, 3>& R = radii;
            auto r = [&](int k) { return R[static_cast<std::size_t>(k)]; };
            double d2 = 0;
            if (shape == Shape::oblate) {
                const double axisDist = std::hypot(at(rel, ma), at(rel, me));
                double nearAxis = 0;
                d2 = spheroid::ellipse(r(ma), r(mi), axisDist, at(rel, mi), nearAxis, at(near, mi));
                nearAxis /= (axisDist + 1e-300);
                at(near, ma) = at(rel, ma) * nearAxis;
                at(near, me) = at(rel, me) * nearAxis;
            } else if (shape == Shape::prolate) {
                const double axisDist = std::hypot(at(rel, me), at(rel, mi));
                double nearAxis = 0;
                d2 = spheroid::ellipse(r(ma), r(mi), at(rel, ma), axisDist, at(near, ma), nearAxis);
                nearAxis /= (axisDist + 1e-300);
                at(near, me) = at(rel, me) * nearAxis;
                at(near, mi) = at(rel, mi) * nearAxis;
            } else {
                d2 = spheroid::ellipsoid(r(ma), r(me), r(mi), at(rel, ma), at(rel, me), at(rel, mi), at(near, ma),
                                         at(near, me), at(near, mi));
            }
            for (int k = 0; k < 3; ++k)
                if (octant & (1u << k)) at(near, k) = -at(near, k);
            if (d2 <= nearestDistSqr) {
                h.hit = true;
                h.pt = octree::v3(near[0] + static_cast<double>(p1.x), near[1] + static_cast<double>(p1.y),
                                  near[2] + static_cast<double>(p1.z));
            }
            return h;
        }
        if (kind == Kind::sphere) {
            const Vec3 n = sample - p1;
            const double magN = mag(n);
            const double d = magN - radius;
            if (nearestDistSqr >= d * d) {
                h.pt = magN < kRootVSmallD ? p1 + Vec3{1, 0, 0} * radius
                                           : (g_esi2012 ? p1 + radius * n / magN  // v2012+: origin + radius*n/magN
                                                        : p1 + n / magN * radius);
                h.hit = true;
            }
            return h;
        }
        Vec3 v = sample - p1;
        const double parallel = dot(v, unitDir);
        v -= parallel * unitDir;
        const double magV = mag(v);
        if (magV < kRootVSmallD)
            v = Vec3{0, 0, 0};
        else
            v /= magV;
        Vec3 pt;
        if (parallel <= 0) {
            pt = p1 + std::min(magV, radius) * v;
        } else if (parallel >= magDir) {
            pt = p2 + std::min(magV, radius) * v;
        } else {
            Vec3 cylPt;
            if (magV < kRootVSmallD) {
                Vec3 e1 = cross(Vec3{1, 0, 0}, unitDir);
                double magE1 = mag(e1);
                if (magE1 < kSmallD) {
                    e1 = cross(Vec3{0, 1, 0}, unitDir);
                    magE1 = mag(e1);
                }
                e1 /= magE1;
                cylPt = sample + radius * e1;
            } else {
                cylPt = sample + (radius - magV) * v;
            }
            const Vec3 endPt = (parallel < 0.5 * magDir ? p1 : p2) + std::min(magV, radius) * v;
            pt = magSqr(sample - cylPt) < magSqr(sample - endPt) ? cylPt : endPt;
        }
        h.pt = pt;
        h.hit = magSqr(sample - pt) < nearestDistSqr;
        return h;
    }

    // The normal at the last hit of findNearest (triSurface: the hit
    // triangle's unit normal).
    Vec3 normal(const Vec3& hitPt) const {
        if (kind == Kind::triSurface) {
            const auto& f = tri->tris[static_cast<std::size_t>(lastTri)];
            const Vec3& a = tri->pts[static_cast<std::size_t>(f[0])];
            const Vec3 n =
                0.5 * cross(tri->pts[static_cast<std::size_t>(f[1])] - a, tri->pts[static_cast<std::size_t>(f[2])] - a);
            const double m = mag(n);
            return m < kRootVSmallD ? Vec3{0, 0, 0} : n / m;
        }
        if (kind == Kind::plate) {
            Vec3 n{0, 0, 0};
            (normalDir == 0 ? n.x : (normalDir == 1 ? n.y : n.z)) = 1.0;
            return n;
        }
        if (kind == Kind::extrudedCircle) {
            Vec3 cp{};
            const label e = curveNearest(*curve, hitPt, magSqr(curve->hi - curve->lo), cp);
            if (e == -1) return Vec3{0, 0, 0};
            Vec3 n = hitPt - cp;
            const Vec3 ev = curve->vec(e);
            const double me = mag(ev);
            const Vec3 axial = me < kRootVSmallD ? Vec3{0, 0, 0} : ev / me;  // edge::unitVec
            n -= dot(n, axial) * axial;
            return normalisedV(n);
        }
        if (kind == Kind::sphere) {
            const Vec3 d = hitPt - p1;
            const double m = mag(d);
            return m > kRootVSmallD ? d / m : Vec3{0, 0, 0};
        }
        Vec3 v = hitPt - p1;
        const double parallel = dot(v, unitDir);
        v -= parallel * unitDir;
        const double magV = mag(v);
        if (parallel <= 0) return (magV - radius) < std::abs(parallel) ? -1.0 * unitDir : v / magV;
        if (parallel <= 0.5 * magDir) return (magV >= radius || (radius - magV) < parallel) ? v / magV : -1.0 * unitDir;
        if (parallel <= magDir) return (magV >= radius || (radius - magV) < (magDir - parallel)) ? v / magV : unitDir;
        return (magV - radius) < (parallel - magDir) ? unitDir : v / magV;
    }

    void bounds(Vec3& lo, Vec3& hi) const {
        if (kind == Kind::triSurface) {
            lo = Vec3{kGreatD, kGreatD, kGreatD};
            hi = Vec3{-kGreatD, -kGreatD, -kGreatD};
            for (const Vec3& p : tri->pts) {
                lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            }
            return;
        }
        if (kind == Kind::plate) {
            lo = p1;
            hi = p1 + p2;
            return;
        }
        if (kind == Kind::extrudedCircle) {
            lo = curve->lo;
            hi = curve->hi;
            return;
        }
        if (kind == Kind::sphere && spheroid) {
            const Vec3 r = octree::v3(radii[0], radii[1], radii[2]);
            lo = p1 - r;
            hi = p1 + r;
            return;
        }
        if (kind == Kind::sphere) {
            lo = p1 - radius * Vec3{1, 1, 1};
            hi = p1 + radius * Vec3{1, 1, 1};
            return;
        }
        Vec3 kr{std::sqrt(unitDir.y * unitDir.y + unitDir.z * unitDir.z),
                std::sqrt(unitDir.x * unitDir.x + unitDir.z * unitDir.z),
                std::sqrt(unitDir.x * unitDir.x + unitDir.y * unitDir.y)};
        kr *= radius;
        lo = p1 - kr;
        hi = p1 + kr;
        const Vec3 lo2 = p2 - kr, hi2 = p2 + kr;
        lo = Vec3{std::min(lo.x, lo2.x), std::min(lo.y, lo2.y), std::min(lo.z, lo2.z)};
        hi = Vec3{std::max(hi.x, hi2.x), std::max(hi.y, hi2.y), std::max(hi.z, hi2.z)};
    }
};

using Surfaces = std::vector<const Geometry*>;

// A projected block face: "project (a b c d) surface".
struct ProjFace {
    std::array<label, 4> v{};
    const Geometry* surf = nullptr;
    // OpenFOAM 14 "sweep (a b c d) <rotation fraction>" (no surface).
    double sweepFraction = -1;
    // v2412 "(block face)": that face of that block only.
    const void* block = nullptr;
    long long blockIndex = -1;
    int blockFace = -1;
};

// v1912 searchableSurfacesQueries::findNearest (multi-surface, with point
// constraints): nearest on the first surface, then up to 20 sweeps onto the
// intersection line of the previous surface's tangent plane and the next one's.
Vec3 multiNearest(const Surfaces& s, const Vec3& start, double distSqr) {
    if (s.size() > 1)
        for (const Geometry* g : s)
            if (g->spheroid) io::refuse("blockMesh", "projection onto several surfaces with a spheroid");
    NearHit info = s[0]->findNearest(start, distSqr);
    Vec3 normal = info.hit ? s[0]->normal(info.pt) : Vec3{0, 0, 0};
    Vec3 near = info.hit ? info.pt : start;
    if (s.size() < 2) return near;
    std::size_t surfi = 1;
    for (int iter = 0; iter < 20; ++iter) {
        const Geometry& g = *s[surfi];
        info = g.findNearest(near, distSqr);
        if (info.hit) {
            const Vec3 normal1 = g.normal(info.pt);
            if (!(normal.x == 0 && normal.y == 0 && normal.z == 0)) {
                if (std::abs(dot(normal, normal1)) < 1.0 - 1e-6) {
                    // Move onto the intersection line of the planes
                    // (near, normal) and (hit, normal1), v1912's
                    // plane::planeIntersect: zero the coordinate along
                    // which the line direction is largest.
                    const Vec3& n1 = normal;
                    const Vec3& n2 = normal1;
                    const double n1p1 = dot(n1, near), n2p2 = dot(n2, info.pt);
                    const Vec3 dir = cross(n1, n2);
                    const double mx = std::abs(dir.x), my = std::abs(dir.y), mz = std::abs(dir.z);
                    int iZero, i1, i2;
                    if (mx > my) {
                        if (mx > mz)
                            iZero = 0, i1 = 1, i2 = 2;
                        else
                            iZero = 2, i1 = 0, i2 = 1;
                    } else {
                        if (my > mz)
                            iZero = 1, i1 = 2, i2 = 0;
                        else
                            iZero = 2, i1 = 0, i2 = 1;
                    }
                    auto C = [](const Vec3& v, int k) { return k == 0 ? v.x : (k == 1 ? v.y : v.z); };
                    double pt[3];
                    pt[iZero] = 0;
                    pt[i1] = (C(n2, i2) * n1p1 - C(n1, i2) * n2p2) / (C(n1, i1) * C(n2, i2) - C(n2, i1) * C(n1, i2));
                    pt[i2] = (C(n2, i1) * n1p1 - C(n1, i1) * n2p2) / (C(n1, i2) * C(n2, i1) - C(n1, i1) * C(n2, i2));
                    const Vec3 n = dir / mag(dir);
                    Vec3 d = octree::v3(pt[0], pt[1], pt[2]) - near;
                    d = d - dot(d, n) * n;
                    const double magD = mag(d);
                    if (magD > 1e-15) {
                        const double maxDist = std::sqrt(distSqr);
                        if (magD > maxDist) {
                            d = d / magD;
                            d = d * maxDist;
                        }
                        near = near + d;
                        normal = normal1;
                    }
                }
            } else {
                near = info.pt;
                normal = normal1;
            }
        }
        surfi = (surfi + 1) % s.size();
    }
    return near;
}

// linearInterpolationWeights::valueWeights with its cached interval.
struct LinearWeights {
    const std::vector<double>& samples;
    long index = -1;
    explicit LinearWeights(const std::vector<double>& s) : samples(s) {}
    // Returns (i0, w0, i1, w1); i1 = -1 for a single sample.
    void weights(double t, long& i0, double& w0, long& i1, double& w1) {
        const long n = static_cast<long>(samples.size());
        if (!(index >= 0 && index < n &&
              (samples[static_cast<std::size_t>(index)] <= t &&
               (index == n - 1 || t <= samples[static_cast<std::size_t>(index + 1)])))) {
            // findLower: the last sample strictly below t.
            long low = 0, high = n - 1;
            if (n <= 0) {
                index = -1;
            } else {
                while (high - low > 1) {
                    const long mid = (low + high) / 2;
                    if (samples[static_cast<std::size_t>(mid)] < t)
                        low = mid;
                    else
                        high = mid;
                }
                if (samples[static_cast<std::size_t>(high)] < t)
                    index = high;
                else if (samples[static_cast<std::size_t>(low)] < t)
                    index = low;
                else
                    index = -1;
            }
        }
        if (index == -1) {
            i0 = 0, w0 = 1, i1 = -1, w1 = 0;
        } else if (index == n - 1) {
            i0 = n - 1, w0 = 1, i1 = -1, w1 = 0;
        } else {
            i0 = index;
            i1 = index + 1;
            const double t0 = samples[static_cast<std::size_t>(i0)], t1 = samples[static_cast<std::size_t>(i1)];
            w0 = (t1 - t) / (t1 - t0);
            w1 = 1.0 - w0;
        }
    }
};

// searchableExtrudedCircle::findParametricNearest: the parameters are
// mapped onto the centre curve walked from the start's nearest edge
// towards the end's, interpolated there, and offset radially by the
// start's radial direction (v1912's slerp between two zero-angle
// rotations is the identity).
std::vector<Vec3> parametricNearest(const Geometry& g, const Vec3& start, const Vec3& end,
                                    const std::vector<double>& rawLambdas) {
    const CurveGeom& C = *g.curve;
    const std::size_t n = rawLambdas.size();
    const double maxDistSqr = magSqr(C.hi - C.lo);
    std::vector<double> lambdas(n);
    for (std::size_t i = 0; i < n; ++i)
        lambdas[i] = (rawLambdas[i] - rawLambdas[0]) / (rawLambdas[n - 1] - rawLambdas[0]);
    std::vector<Vec3> curvePoints(n), axialVecs(n);
    Vec3 hs{}, he{};
    const label startE = curveNearest(C, start, maxDistSqr, hs);
    const label endE = curveNearest(C, end, maxDistSqr, he);
    if (startE == -1 || endE == -1) throw std::runtime_error("extrudedCircle " + g.name + ": no nearest edge");
    curvePoints[0] = hs;
    axialVecs[0] = C.vec(startE);
    curvePoints[n - 1] = he;
    axialVecs[n - 1] = C.vec(endE);
    std::vector<double> curveLambdas(C.pts.size(), -1.0);
    {
        double endDistance = -1.0;
        const Vec3& s0 = curvePoints[0];
        const Vec3& s1 = curvePoints[n - 1];
        label edgei = startE;
        const auto& se = C.edges[static_cast<std::size_t>(startE)];
        label pointi = se[0];
        if (dot(C.vec(startE), s1 - s0) > 0) pointi = se[1];
        curveLambdas[static_cast<std::size_t>(pointi)] = mag(C.pts[static_cast<std::size_t>(pointi)] - s0);
        const label otherPointi = C.other(startE, pointi);
        curveLambdas[static_cast<std::size_t>(otherPointi)] = -mag(C.pts[static_cast<std::size_t>(otherPointi)] - s0);
        while (true) {
            const auto& pEdges = C.pointEdges[static_cast<std::size_t>(pointi)];
            if (pEdges.size() == 1) break;
            if (pEdges.size() != 2)
                throw std::runtime_error("Curve " + g.name + " is not a single path. This is not supported");
            const label oldEdgei = edgei;
            edgei = pEdges[0] == oldEdgei ? pEdges[1] : pEdges[0];
            if (edgei == endE)
                endDistance =
                    curveLambdas[static_cast<std::size_t>(pointi)] + mag(s1 - C.pts[static_cast<std::size_t>(pointi)]);
            const label oldPointi = pointi;
            pointi = C.other(edgei, oldPointi);
            if (curveLambdas[static_cast<std::size_t>(pointi)] >= 0) break;
            curveLambdas[static_cast<std::size_t>(pointi)] =
                curveLambdas[static_cast<std::size_t>(oldPointi)] + mag(C.vec(edgei));
        }
        for (double& l : curveLambdas)
            if (l >= 0) l /= endDistance;
    }
    LinearWeights interp(curveLambdas);
    for (std::size_t i = 1; i + 1 < n; ++i) {
        long i0, i1;
        double w0, w1;
        interp.weights(lambdas[i], i0, w0, i1, w1);
        const Vec3& p0 = C.pts[static_cast<std::size_t>(i0)];
        if (i1 < 0) {
            axialVecs[i] = C.vec(C.pointEdges[static_cast<std::size_t>(i0)][0]);
            curvePoints[i] = w0 * p0;
        } else {
            const Vec3& p1 = C.pts[static_cast<std::size_t>(i1)];
            axialVecs[i] = p1 - p0;
            curvePoints[i] = w0 * p0 + w1 * p1;
        }
    }
    for (Vec3& a : axialVecs) a = a / mag(a);
    std::vector<Vec3> out(n);
    Vec3 radialStart = start - curvePoints[0];
    radialStart -= dot(radialStart, axialVecs[0]) * axialVecs[0];
    radialStart = normalisedV(radialStart);
    out[0] = start;
    out[n - 1] = end;
    for (std::size_t i = 1; i + 1 < n; ++i) {
        Vec3 radialDir = radialStart;
        // v1912 removes the component along axialVecs[i] in the direction
        // of the last axial vector; v2206+ removes it along axialVecs[i].
        radialDir -= dot(radialDir, axialVecs[i]) * axialVecs[g_esi2206 ? i : n - 1];
        radialDir = normalisedV(radialDir);
        out[i] = curvePoints[i] + g.radius * radialDir;
    }
    return out;
}

// v1912 projectEdge::position(lambdas): straight points projected, then
// moved along the projected polyline to their parameters, up to 10 times.
// projectCurveEdge (curve): the start points predicted from the first
// extrudedCircle's centre curve (findParametricNearest).
std::vector<Vec3> parametricNearest(const Geometry& g, const Vec3& start, const Vec3& end,
                                    const std::vector<double>& rawLambdas);

std::vector<Vec3> projectEdgePoints(const Vec3& startPt, const Vec3& endPt, const std::vector<double>& lambdas,
                                    const Surfaces& surf, bool curve = false) {
    const std::size_t n = lambdas.size();
    std::vector<Vec3> points(n);
    const Vec3 d = endPt - startPt;
    for (std::size_t i = 0; i < n; ++i) points[i] = startPt + lambdas[i] * d;
    // v2112+ blockEdge::linearPosition: the end points themselves at the ends.
    if (g_esi2112)
        for (std::size_t i = 0; i < n; ++i) {
            if (lambdas[i] < 1e-15)
                points[i] = startPt;
            else if (lambdas[i] >= 1 - 1e-15)
                points[i] = endPt;
        }
    if (curve)
        for (const Geometry* g : surf)
            if (g->kind == Geometry::Kind::extrudedCircle) {
                points = parametricNearest(*g, points.front(), points.back(), lambdas);
                break;
            }
    const double distSqr = magSqr(d);
    double initialResidual = 0;
    for (int iter = 0; iter < 10; ++iter) {
        for (std::size_t i = 0; i < n; ++i) points[i] = multiNearest(surf, points[i], distSqr);
        if (lambdas[0] < kSmallD) points[0] = startPt;
        if (lambdas[n - 1] > 1.0 - kSmallD) points[n - 1] = endPt;
        std::vector<double> proj(n, 0.0);
        for (std::size_t i = 1; i < n; ++i) proj[i] = proj[i - 1] + mag(points[i] - points[i - 1]);
        const double last = proj[n - 1];
        for (double& x : proj) x /= last;
        LinearWeights interp(proj);
        std::vector<Vec3> residual(n, Vec3{0, 0, 0});
        for (std::size_t i = 1; i + 1 < n; ++i) {
            long i0, i1;
            double w0, w1;
            interp.weights(lambdas[i], i0, w0, i1, w1);
            Vec3 predicted = Vec3{0, 0, 0} + w0 * points[static_cast<std::size_t>(i0)];
            if (i1 >= 0) predicted += w1 * points[static_cast<std::size_t>(i1)];
            residual[i] = predicted - points[i];
        }
        double scalarResidual = 0;
        for (const Vec3& r : residual) scalarResidual += mag(r);
        if (scalarResidual < 1e-4 * 0.5 * static_cast<double>(n)) break;
        if (iter == 0)
            initialResidual = scalarResidual;
        else if (scalarResidual / initialResidual < 0.1)
            break;
        for (std::size_t i = 0; i < n; ++i) points[i] += residual[i];
    }
    return points;
}

// OpenFOAM 14 sweep face. The face's first and third edges are profiles
// and its second and fourth edges are rails. Each row of interior points
// between the profiles is made by mapping both profiles onto that row's
// chord (the line between its two rail points), then blending the two
// mapped profiles and the four corners bilinearly. Mapping a profile turns
// its chord onto the row's chord and scales it to the row chord's length.
// It also twists the profile about its chord by `fraction` of the angle
// that the rail faces turn through between the profile and the row. The
// points are in rows of `nCols` (column fastest). `transposed` swaps the
// two roles.
void sweepFacePoints(int nStoredCols, int nStoredRows, std::vector<Vec3>& pts, double fraction, bool transposed) {
    const int nRows = transposed ? nStoredCols : nStoredRows;
    const int nCols = transposed ? nStoredRows : nStoredCols;
    auto P = [&](int r, int c) -> Vec3& {
        if (r < 0) r += nRows;
        if (c < 0) c += nCols;
        return pts[static_cast<std::size_t>(transposed ? c * nStoredCols + r : r * nStoredCols + c)];
    };
    auto unit = [](const Vec3& v) { return v / mag(v); };
    // Rotation of v by `angle` about the unit vector k (Rodrigues).
    auto rotateAbout = [](const Vec3& k, double angle, const Vec3& v) {
        const double c = std::cos(angle), sn = std::sin(angle);
        return v * c + cross(k, v) * sn + k * (dot(k, v) * (1 - c));
    };
    // Rotation of v by the smallest turn that takes unit a onto unit b.
    auto turn = [&](const Vec3& a, const Vec3& b, const Vec3& v) {
        const Vec3 n = cross(a, b);
        const double sn = mag(n), c = dot(a, b);
        if (sn < 1e-300) return c > 0 ? v : v * scalar(-1);
        return rotateAbout(n / sn, std::atan2(sn, c), v);
    };
    auto quadArea = [](const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
        return cross(c - a, d - b) * scalar(0.5);
    };
    if (nRows < 3 || nCols < 3) return;
    // Turn of the rail faces about each interior row's chord.
    std::vector<double> dTurn(static_cast<std::size_t>(nRows), 0.0);
    for (int r = 1; r < nRows - 1; ++r) {
        const Vec3 ax = unit(P(r, -1) - P(r, 0));
        auto inPlane = [&](const Vec3& v) { return unit(v - ax * dot(ax, v)); };
        const Vec3 before = inPlane(quadArea(P(r, 0), P(r, -1), P(r - 1, -1), P(r - 1, 0)));
        const Vec3 after = inPlane(quadArea(P(r + 1, 0), P(r + 1, -1), P(r, -1), P(r, 0)));
        dTurn[static_cast<std::size_t>(r)] = std::asin(dot(cross(before, after), ax));
    }
    std::vector<double> fromFirst(static_cast<std::size_t>(nRows), 0.0), fromLast(static_cast<std::size_t>(nRows), 0.0);
    for (int r = 1; r < nRows - 1; ++r)
        fromFirst[static_cast<std::size_t>(r)] =
            fromFirst[static_cast<std::size_t>(r - 1)] + dTurn[static_cast<std::size_t>(r)];
    for (int r = nRows - 2; r > 0; --r)
        fromLast[static_cast<std::size_t>(r)] =
            fromLast[static_cast<std::size_t>(r + 1)] - dTurn[static_cast<std::size_t>(r)];
    const Vec3 chordFirst = P(0, -1) - P(0, 0), chordLast = P(-1, -1) - P(-1, 0);
    const Vec3 axFirst = unit(chordFirst), axLast = unit(chordLast);
    for (int r = 1; r < nRows - 1; ++r) {
        const Vec3 chord = P(r, -1) - P(r, 0);
        const Vec3 ax = unit(chord);
        const double sFirst = mag(chord) / mag(chordFirst), sLast = mag(chord) / mag(chordLast);
        const double aFirst = fraction * fromFirst[static_cast<std::size_t>(r)];
        const double aLast = fraction * fromLast[static_cast<std::size_t>(r)];
        auto mapFirst = [&](const Vec3& v) { return turn(axFirst, ax, rotateAbout(axFirst, aFirst, v)) * sFirst; };
        auto mapLast = [&](const Vec3& v) { return turn(axLast, ax, rotateAbout(axLast, aLast, v)) * sLast; };
        const double fr = double(r) / (nRows - 1);
        for (int c = 1; c < nCols - 1; ++c) {
            const double fc = double(c) / (nCols - 1);
            P(r, c) = (1 - fr) * (1 - fc) * (P(r, 0) + mapFirst(P(0, c) - P(0, 0))) +
                      (1 - fr) * fc * (P(r, -1) + mapFirst(P(0, c) - P(0, -1))) +
                      fr * (1 - fc) * (P(r, 0) + mapLast(P(-1, c) - P(-1, 0))) +
                      fr * fc * (P(r, -1) + mapLast(P(-1, c) - P(-1, -1)));
        }
    }
}

// v1912 projectFace::project: the face points (n.first fastest) projected
// onto the surface, then predicted along i lines and j lines from their
// initial normalised lengths, up to 10 times.
void projectFacePoints(int ni, int nj, std::vector<Vec3>& points, const Geometry& surf) {
    auto at = [&](int i, int j) { return static_cast<std::size_t>(i + j * ni); };
    const std::size_t np = points.size();
    std::vector<double> lambdaI(np, 0.0), lambdaJ(np, 0.0);
    for (int i = 1; i < ni; ++i)
        for (int j = 1; j < nj; ++j) {
            lambdaI[at(i, j)] = lambdaI[at(i - 1, j)] + mag(points[at(i, j)] - points[at(i - 1, j)]);
            lambdaJ[at(i, j)] = lambdaJ[at(i, j - 1)] + mag(points[at(i, j)] - points[at(i, j - 1)]);
        }
    for (int i = 1; i < ni; ++i) {
        const double l = lambdaJ[at(i, nj - 1)];
        for (int j = 1; j < nj; ++j) lambdaJ[at(i, j)] /= l;
    }
    for (int j = 1; j < nj; ++j) {
        const double l = lambdaI[at(ni - 1, j)];
        for (int i = 1; i < ni; ++i) lambdaI[at(i, j)] /= l;
    }
    const bool foundation13 = io::foundationDialect();
    double initialResidual = 0, iResidual = 0, jResidual = 0;
    for (int iter = 0; iter < 10; ++iter) {
        const double distSqr = magSqr(points[0] - points[np - 1]);
        for (Vec3& p : points) {
            const NearHit h = surf.findNearest(p, distSqr);
            if (h.hit) p = h.pt;
        }
        if (iter > 0 && g_esi2006 && initialResidual < 1e-150) break;  // v2006+ tests a zero start
        if (!foundation13 && iter > 0 && (iResidual + jResidual) / initialResidual < 0.1) break;
        std::vector<Vec3> residual(np, Vec3{0, 0, 0});
        for (int j = 1; j < nj - 1; ++j) {
            std::vector<double> proj(static_cast<std::size_t>(ni), 0.0);
            for (int i = 1; i < ni; ++i)
                proj[static_cast<std::size_t>(i)] =
                    proj[static_cast<std::size_t>(i - 1)] + mag(points[at(i, j)] - points[at(i - 1, j)]);
            const double last = proj.back();
            for (double& x : proj) x /= last;
            LinearWeights interp(proj);
            for (int i = 1; i < ni - 1; ++i) {
                long i0, i1;
                double w0, w1;
                interp.weights(lambdaI[at(i, j)], i0, w0, i1, w1);
                Vec3 predicted = Vec3{0, 0, 0} + w0 * points[at(static_cast<int>(i0), j)];
                if (i1 >= 0) predicted += w1 * points[at(static_cast<int>(i1), j)];
                residual[at(i, j)] = predicted - points[at(i, j)];
            }
        }
        iResidual = 0;
        for (const Vec3& r : residual) iResidual += mag(r);
        for (std::size_t k = 0; k < np; ++k) points[k] += residual[k];
        std::fill(residual.begin(), residual.end(), Vec3{0, 0, 0});
        for (int i = 1; i < ni - 1; ++i) {
            std::vector<double> proj(static_cast<std::size_t>(nj), 0.0);
            for (int j = 1; j < nj; ++j)
                proj[static_cast<std::size_t>(j)] =
                    proj[static_cast<std::size_t>(j - 1)] + mag(points[at(i, j)] - points[at(i, j - 1)]);
            const double last = proj.back();
            for (double& x : proj) x /= last;
            LinearWeights interp(proj);
            for (int j = 1; j < nj - 1; ++j) {
                long i0, i1;
                double w0, w1;
                interp.weights(lambdaJ[at(i, j)], i0, w0, i1, w1);
                Vec3 predicted = Vec3{0, 0, 0} + w0 * points[at(i, static_cast<int>(i0))];
                if (i1 >= 0) predicted += w1 * points[at(i, static_cast<int>(i1))];
                residual[at(i, j)] = predicted - points[at(i, j)];
            }
        }
        jResidual = 0;
        for (const Vec3& r : residual) jResidual += mag(r);
        if (foundation13) {
            // OpenFOAM 13 judges this iteration's residuals before the
            // second correction, with an absolute floor of 1e-4 per point.
            const double r = iResidual + jResidual;
            if (r < 1e-4 * static_cast<double>(np)) break;
            if (iter == 0)
                initialResidual = r;
            else if (r / initialResidual < 0.1)
                break;
        } else if (iter == 0) {
            initialResidual = iResidual + jResidual;
        }
        for (std::size_t k = 0; k < np; ++k) points[k] += residual[k];
    }
}

struct Curve {
    enum class Kind { arc, polyLine, spline, projected } kind = Kind::polyLine;
    Surfaces surfaces;      // projected edges
    bool curve = false;     // projectCurve: start from the extrudedCircle's curve
    std::vector<Vec3> pts;  // polyLine/spline: start, interior, end
    std::vector<double> knots;
    Vec3 centre{}, e1{}, e2{};
    double radius = 0, angle = 0;
    // OpenFOAM 13's arc: centre, axis, angle and helix length, evaluated
    // at every parameter (no snapping to the end points).
    bool of13 = false;
    Vec3 axis{};
    double length = 0;
    // OpenFOAM v2412's arc about an origin: a cylindrical coordinate
    // system (e1, e2, e3 the rotation's columns) at the centre.
    bool esi = false;

    Vec3 segment13(long i, double lambda) const;
    Vec3 spline13(double lambda) const;
    Vec3 pos(double t) const {
        if (kind == Kind::arc && of13) {
            const double a = angle * t;
            const Vec3 r1 = pts.front() - centre, r2 = cross(axis, r1);
            return centre + r1 * std::cos(a) + r2 * std::sin(a) + axis * length * t;
        }
        if (kind == Kind::spline && of13) return spline13(t);
        if (kind == Kind::arc && esi) {
            constexpr double kSmall = 1e-15;
            if (t < kSmall) return pts.front();
            if (t >= 1 - kSmall) return pts.back();
            const double th = t * angle, lx = radius * std::cos(th), ly = radius * std::sin(th), lz = 0;
            return {static_cast<scalar>(e1.x * lx + e2.x * ly + axis.x * lz + centre.x),
                    static_cast<scalar>(e1.y * lx + e2.y * ly + axis.y * lz + centre.y),
                    static_cast<scalar>(e1.z * lx + e2.z * ly + axis.z * lz + centre.z)};
        }
        if (kind != Kind::arc) {
            // polyLine/CatmullRomSpline::position: ends within SMALL, the
            // segment whose upper knot is not below t, the local parameter
            // and the Catmull-Rom polynomial in OpenFOAM's Horner order.
            constexpr double kSmall = 1e-15;
            if (t < kSmall) return pts.front();
            if (t > 1 - kSmall) return pts.back();
            std::size_t k = 1;
            while (knots[k] < t) ++k;
            --k;
            const double u = (t - knots[k]) / (knots[k + 1] - knots[k]);
            const Vec3& p0 = pts[k];
            const Vec3& p1 = pts[k + 1];
            if (u <= 0) return p0;
            if (u >= 1) return p1;
            if (kind == Kind::polyLine) return p0 + u * (p1 - p0);
            const Vec3 e0 = k > 0 ? pts[k - 1] : 2.0 * p0 - p1;
            const Vec3 e1 = k + 2 < pts.size() ? pts[k + 2] : 2.0 * p1 - p0;
            const Vec3 a = (-1.0 * e0 + 3.0 * p0 - 3.0 * p1) + e1;
            const Vec3 b = (2.0 * e0 - 5.0 * p0 + 4.0 * p1) - e1;
            const Vec3 c = -1.0 * e0 + p1;
            return 0.5 * (2.0 * p0 + u * (c + u * (b + u * a)));
        }
        if (t <= 0) return pts.front();
        if (t >= 1) return pts.back();
        if (kind == Kind::arc) {
            const double a = t * angle;
            return centre + radius * (std::cos(a) * e1 + std::sin(a) * e2);
        }
        return pts.front();  // (not reached)
    }
};

// OpenFOAM 13's Catmull-Rom segment (uniform knots, reflected end points).
Vec3 Curve::segment13(long i, double lambda) const {
    const long n = static_cast<long>(pts.size()) - 1;
    if (i < 0) return pts.front();
    if (i >= n) return pts.back();
    const Vec3& p0 = pts[static_cast<std::size_t>(i)];
    const Vec3& p1 = pts[static_cast<std::size_t>(i + 1)];
    const Vec3 pm = i == 0 ? 2.0 * p0 - p1 : pts[static_cast<std::size_t>(i - 1)];
    const Vec3 p2 = i == n - 1 ? 2.0 * p1 - p0 : pts[static_cast<std::size_t>(i + 2)];
    const double u = std::min(std::max(lambda, 0.0), 1.0);
    const Vec3 A = -1.0 * pm + 3.0 * p0 - 3.0 * p1 + p2;
    const Vec3 B = 2.0 * pm - 5.0 * p0 + 4.0 * p1 - p2;
    const Vec3 C = -1.0 * pm + p1;
    const Vec3 D = 2.0 * p0;
    return (u * (u * (u * A + B) + C) + D) / 2.0;
}

// OpenFOAM 13's Spline::position: the uniform-knot parameter corrected (16
// passes, tolerance sqrt(eps)) until the point's distances to the two ends
// split as the requested parameter does.
Vec3 Curve::spline13(double lambda) const {
    if (lambda <= 0) return pts.front();
    if (lambda >= 1) return pts.back();
    const double nSeg = static_cast<double>(pts.size() - 1);
    auto eval = [&](double l) {
        const double x = l * nSeg;
        const double f = std::floor(x);
        return segment13(static_cast<long>(f), x - f);
    };
    const double tol = std::sqrt(std::numeric_limits<double>::epsilon());
    double star = lambda, error = std::numeric_limits<double>::max() / 10;
    for (int iter = 0; error > tol && iter < 16; ++iter) {
        const Vec3 p = eval(star);
        const double d0 = mag(p - pts.front()), d1 = mag(p - pts.back());
        const double dist = d0 / (d0 + d1);
        error = std::abs(lambda - dist);
        const bool below = lambda < dist;
        const double s0 = below ? 0 : star, s1 = below ? star : 1;
        const double l0 = below ? 0 : dist, l1 = below ? dist : 1;
        const double x = (lambda - l0) / std::max(l1 - l0, std::numeric_limits<double>::min());
        star = (1 - x) * s0 + x * s1;
    }
    return eval(star);
}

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

// OpenFOAM v2412's arc in a cylindrical coordinate system at the centre:
// coordinateRotations::axes(arcAxis, r1) in order E3_E1 (columns r1 less
// its axial part, axis^r1, axis), points at (radius, lambda*angle, 0).
Curve esiArc(const Vec3& p1, const Vec3& p3, const Vec3& centre, double radius, double angle, const Vec3& arcAxis,
             const Vec3& r1, const std::string& where) {
    const double ma = mag(arcAxis);
    if (ma < 1e-150) throw std::runtime_error(where + ": arc end points and origin are collinear");
    const Vec3 ax1 = arcAxis / ma;
    Vec3 ax2 = r1;
    ax2 -= dot(ax2, ax1) * ax1;
    const double m2 = mag(ax2);
    if (m2 < 1e-15) throw std::runtime_error(where + ": arc end points and origin are collinear");
    ax2 /= m2;
    Curve cv;
    cv.kind = Curve::Kind::arc;
    cv.esi = true;
    cv.pts = {p1, p3};
    cv.centre = centre;
    cv.radius = radius;
    cv.angle = angle;
    cv.e1 = ax2;
    cv.e2 = cross(ax1, ax2);
    cv.axis = ax1;
    return cv;
}

// OpenFOAM v2412's arc through a point (arcEdge::calcFromMidPoint): the
// circumcentre from the chords a = p2 - p1, b = p3 - p1; radius |r3|; the
// long way round when p2 is beyond p1; the axis r1^r3 (r1^r2 for a nearly
// straight arc, reversed beyond 180 degrees).
Curve makeArcMid2412(const Vec3& p1, const Vec3& p3, const Vec3& p2, const std::string& where) {
    const Vec3 a = p2 - p1, b = p3 - p1;
    const double asqr = dot(a, a), bsqr = dot(b, b), adotb = dot(a, b);
    const double denom = asqr * bsqr - adotb * adotb;
    if (std::abs(denom) < 1e-150) throw std::runtime_error(where + ": arc points are collinear");
    const double fact = 0.5 * (bsqr - adotb) / denom;
    const Vec3 centre = p1 + 0.5 * a + fact * cross(cross(a, b), a);
    const Vec3 r1 = p1 - centre, r2 = p2 - centre, r3 = p3 - centre;
    const double mag1 = mag(r1), mag3 = mag(r3);
    Vec3 arcAxis = cross(r1, r3);
    const double radius = mag3;
    double angle = std::acos(dot(r1, r3) / (mag1 * mag3));
    constexpr double kTwoPi = 2 * 3.14159265358979323846;
    if (dot(cross(r1, r2), cross(r1, r3)) < 0.0) angle = kTwoPi - angle;
    if (angle <= kPi) {
        if (mag(arcAxis) / (mag1 * mag3) < 0.001) arcAxis = cross(r1, r2);
    } else {
        arcAxis = -1.0 * arcAxis;
    }
    return esiArc(p1, p3, centre, radius, angle, arcAxis, r1, where);
}

// OpenFOAM v2412's arc about an origin ("arc a b origin [rMultiplier]
// (x y z)", arcEdge::calcFromCentre): the mean radius; when the origin is
// not equidistant from the ends (or a radius multiplier is given) the
// centre moves along the chord's bisector to that radius, then the
// cylindrical coordinate system (axis r1^r3, direction r1).
Curve makeArcOrigin(const Vec3& p1, const Vec3& p3, const Vec3& centre, bool adjust, double rMultiplier,
                    const std::string& where) {
    const Vec3 r1 = p1 - centre, r3 = p3 - centre;
    const double mag1 = mag(r1), mag3 = mag(r3);
    const Vec3 chord = p3 - p1;
    const Vec3 arcAxis = cross(r1, r3);
    double radius = 0.5 * (mag1 + mag3);
    const double angle = std::acos(dot(r1, r3) / (mag1 * mag3));
    bool needsAdjust = false;
    if (adjust) {
        constexpr double kVSmall = 1e-300;
        needsAdjust = !(std::abs(mag1 - mag3) <= kVSmall);
        if (!(std::abs(rMultiplier - 1) <= kVSmall)) {
            needsAdjust = true;
            radius *= rMultiplier;
            radius = std::max(radius, 1.001 * 0.5 * double(mag(chord)));
        }
    }
    if (needsAdjust) {
        const Vec3 n = cross(arcAxis, chord);
        const double mn = mag(n);
        constexpr double kRootVSmall = 1e-150;
        const Vec3 dir = mn < kRootVSmall ? Vec3{} : n / mn;
        const Vec3 mid = 0.5 * (p3 + p1);
        const double d = std::sqrt(radius * radius - 0.25 * magSqr(chord));
        return makeArcOrigin(p1, p3, mid + d * dir, false, 1, where);
    }
    return esiArc(p1, p3, centre, radius, angle, arcAxis, r1, where);
}

// OpenFOAM 13's arc through a point: the circumcentre from the 3x3 system
// of the two chord bisector planes and the arc plane.
Curve makeArc13(const Vec3& p0, const Vec3& pA, const Vec3& p1, const std::string& where) {
    const Vec3 d0 = pA - p0, d1 = pA - p1, d2 = cross(pA - p0, pA - p1);
    const Vec3 m0 = (p0 + pA) / scalar(2), m1 = (p1 + pA) / scalar(2), m2 = pA;
    const double xx = d0.x, xy = d0.y, xz = d0.z, yx = d1.x, yy = d1.y, yz = d1.z, zx = d2.x, zy = d2.y, zz = d2.z;
    const double det = xx * yy * zz + xy * yz * zx + xz * yx * zy - xx * yz * zy - xy * yx * zz - xz * yy * zx;
    if (det < std::numeric_limits<double>::min())
        throw std::runtime_error(where + ": arc point lies on the line of the edge");
    const double i[9] = {(yy * zz - zy * yz) / det, (xz * zy - xy * zz) / det, (xy * yz - xz * yy) / det,
                         (zx * yz - yx * zz) / det, (xx * zz - xz * zx) / det, (yx * xz - xx * yz) / det,
                         (yx * zy - yy * zx) / det, (xy * zx - xx * zy) / det, (xx * yy - yx * xy) / det};
    const double b0 = d0.x * m0.x + d0.y * m0.y + d0.z * m0.z;
    const double b1 = d1.x * m1.x + d1.y * m1.y + d1.z * m1.z;
    const double b2 = d2.x * m2.x + d2.y * m2.y + d2.z * m2.z;
    const Vec3 c{static_cast<scalar>(i[0] * b0 + i[1] * b1 + i[2] * b2),
                 static_cast<scalar>(i[3] * b0 + i[4] * b1 + i[5] * b2),
                 static_cast<scalar>(i[6] * b0 + i[7] * b1 + i[8] * b2)};
    const Vec3 r0 = p0 - c, r1 = p1 - c;
    const double cosT = dot(r0, r1) / (mag(r0) * mag(r1));
    double t = std::acos(std::max(-1.0, std::min(cosT, 1.0)));
    if (dot(cross(r0, r1), d2) > 0) t = 2 * kPi - t;
    Curve cv;
    cv.kind = Curve::Kind::arc;
    cv.of13 = true;
    cv.pts = {p0, p1};
    cv.centre = c;
    const double m = mag(d2);
    cv.axis = m > 0 ? Vec3{static_cast<scalar>(-(d2.x / m)), static_cast<scalar>(-(d2.y / m)),
                           static_cast<scalar>(-(d2.z / m))}
                    : Vec3{};
    cv.angle = t;
    cv.length = 0;
    return cv;
}

// OpenFOAM 13's arc by its angle (degrees) about an axis.
Curve makeArcAngle13(const Vec3& p0, const Vec3& p1, double degrees, Vec3 axis, const std::string& where) {
    const double theta = degrees * (kPi / 180);
    if (0 >= theta || theta >= 360) throw std::runtime_error(where + ": arc angle must be between 0 and 360 degrees");
    auto normalised = [](const Vec3& v) {
        const double m = mag(v);
        return m > 0 ? Vec3{static_cast<scalar>(v.x / m), static_cast<scalar>(v.y / m), static_cast<scalar>(v.z / m)}
                     : Vec3{};
    };
    axis = normalised(axis);
    const Vec3 dp = p1 - p0;
    const Vec3 pM = (p0 + p1) / scalar(2);
    const Vec3 rM = normalised(cross(dp, axis));
    const double l = dot(dp, axis);
    const Vec3 chord = dp - axis * l;
    const double magChord = mag(chord);
    Curve cv;
    cv.kind = Curve::Kind::arc;
    cv.of13 = true;
    cv.pts = {p0, p1};
    cv.centre = pM - axis * l / scalar(2) - rM * magChord / scalar(2) / std::tan(theta / 2);
    cv.axis = axis;
    cv.angle = theta;
    cv.length = l;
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
                       const std::map<std::pair<label, label>, std::pair<const Curve*, bool>>& curves,
                       const std::vector<ProjFace>& projFaces) {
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
        // A curve the block runs backwards: v1912 divides it in its own
        // direction with the inverse grading, reverses the points and takes
        // 1 - its divisions as the weights.
        std::vector<double> own = w[e];
        if (cv && reversed) {
            Grading inv(b.grading[e].rbegin(), b.grading[e].rend());
            for (Segment& sg : inv) sg.ratio = 1 / sg.ratio;
            own = divisions(nd, inv);
            const std::size_t pn = own.size() - 1;
            for (std::size_t pi = 0; pi <= pn; ++pi) w[e][pi] = 1 - own[pn - pi];
        }
        for (double t : w[e]) straight[e].push_back(pa + t * (pc - pa));
        if (!cv) {
            curved[e] = straight[e];
            // OpenFOAM's straight edge (lineEdge::position, v2012+) gives
            // the end points themselves at its ends.
            if (g_esi2012)
                for (std::size_t q = 0; q < w[e].size(); ++q) {
                    if (w[e][q] < 1e-15)
                        curved[e][q] = pa;
                    else if (w[e][q] >= 1 - 1e-15)
                        curved[e][q] = pc;
                }
        } else {
            std::vector<Vec3> pts;
            if (cv->kind == Curve::Kind::projected) {
                pts = projectEdgePoints(cv->pts.front(), cv->pts.back(), own, cv->surfaces, cv->curve);
            } else {
                for (double t : own) pts.push_back(cv->pos(t));
            }
            if (reversed)
                curved[e].assign(pts.rbegin(), pts.rend());
            else
                curved[e] = std::move(pts);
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

    // Curved (projected) faces: v1912 block::createPoints corrects the
    // points from the projected face points, the i, j then k faces, the
    // points on the block faces last; block edges are left alone.
    std::array<const Geometry*, 6> curvedFace{};
    std::array<const ProjFace*, 6> sweepFace{};
    int nCurvedFaces = 0;
    for (int f = 0; f < 6; ++f) {
        std::array<label, 4> fv;
        for (int k = 0; k < 4; ++k) fv[static_cast<std::size_t>(k)] = b.v[static_cast<std::size_t>(kFace[f][k])];
        for (const ProjFace& pf : projFaces) {
            bool same = true;
            if (pf.block)
                same = pf.block == static_cast<const void*>(&b) && pf.blockFace == f;
            else
                for (label x : pf.v)
                    if (std::count(pf.v.begin(), pf.v.end(), x) != std::count(fv.begin(), fv.end(), x)) same = false;
            if (same) {
                curvedFace[static_cast<std::size_t>(f)] = pf.surf;
                if (pf.sweepFraction >= 0) sweepFace[static_cast<std::size_t>(f)] = &pf;
                ++nCurvedFaces;
                break;
            }
        }
    }
    if (!nCurvedFaces) return;
    const int ni = b.n[0], nj = b.n[1], nk = b.n[2];
    auto P = [&](int i, int j, int k) -> Vec3& { return b.points[static_cast<std::size_t>(b.pointIndex(i, j, k))]; };
    // facePoints: faces 0/1 (j fastest, then k), 2/3 (i, k), 4/5 (i, j).
    std::array<std::vector<Vec3>, 6> fp;
    std::array<int, 6> fn1{nj + 1, nj + 1, ni + 1, ni + 1, ni + 1, ni + 1};
    fp[0].assign(static_cast<std::size_t>((nj + 1) * (nk + 1)), Vec3{});
    fp[1] = fp[0];
    fp[2].assign(static_cast<std::size_t>((ni + 1) * (nk + 1)), Vec3{});
    fp[3] = fp[2];
    fp[4].assign(static_cast<std::size_t>((ni + 1) * (nj + 1)), Vec3{});
    fp[5] = fp[4];
    for (int j = 0; j <= nj; ++j)
        for (int k = 0; k <= nk; ++k) {
            fp[0][static_cast<std::size_t>(j + k * (nj + 1))] = P(0, j, k);
            fp[1][static_cast<std::size_t>(j + k * (nj + 1))] = P(ni, j, k);
        }
    for (int i = 0; i <= ni; ++i)
        for (int k = 0; k <= nk; ++k) {
            fp[2][static_cast<std::size_t>(i + k * (ni + 1))] = P(i, 0, k);
            fp[3][static_cast<std::size_t>(i + k * (ni + 1))] = P(i, nj, k);
        }
    for (int i = 0; i <= ni; ++i)
        for (int j = 0; j <= nj; ++j) {
            fp[4][static_cast<std::size_t>(i + j * (ni + 1))] = P(i, j, 0);
            fp[5][static_cast<std::size_t>(i + j * (ni + 1))] = P(i, j, nk);
        }
    for (int f = 0; f < 6; ++f)
        if (const ProjFace* sf = sweepFace[static_cast<std::size_t>(f)]) {
            // The stored first row runs along these block vertices; it is
            // the first profile unless the sweep face lists it as a rail.
            constexpr int kRow0[6][2] = {{0, 3}, {1, 2}, {0, 1}, {3, 2}, {0, 1}, {4, 5}};
            const label a = b.v[static_cast<std::size_t>(kRow0[f][0])], c = b.v[static_cast<std::size_t>(kRow0[f][1])];
            bool transposed = false;
            for (int e = 0; e < 4; ++e) {
                const label x = sf->v[static_cast<std::size_t>(e)], y = sf->v[static_cast<std::size_t>((e + 1) % 4)];
                if ((x == a && y == c) || (x == c && y == a)) {
                    transposed = e % 2 == 1;
                    break;
                }
            }
            const int n1 = fn1[static_cast<std::size_t>(f)];
            const int n2 = static_cast<int>(fp[static_cast<std::size_t>(f)].size()) / n1;
            sweepFacePoints(n1, n2, fp[static_cast<std::size_t>(f)], sf->sweepFraction, transposed);
        } else if (curvedFace[static_cast<std::size_t>(f)]) {
            const int n1 = fn1[static_cast<std::size_t>(f)];
            const int n2 = static_cast<int>(fp[static_cast<std::size_t>(f)].size()) / n1;
            projectFacePoints(n1, n2, fp[static_cast<std::size_t>(f)], *curvedFace[static_cast<std::size_t>(f)]);
        }
    auto flatFaceOrEdge = [&](int i, int j, int k) {
        if (i == 0 && !curvedFace[0] && !sweepFace[0]) return true;
        if (i == ni && !curvedFace[1] && !sweepFace[1]) return true;
        if (j == 0 && !curvedFace[2] && !sweepFace[2]) return true;
        if (j == nj && !curvedFace[3] && !sweepFace[3]) return true;
        if (k == 0 && !curvedFace[4] && !sweepFace[4]) return true;
        if (k == nk && !curvedFace[5] && !sweepFace[5]) return true;
        const bool iEnd = i == 0 || i == ni, jEnd = j == 0 || j == nj, kEnd = k == 0 || k == nk;
        return (iEnd && jEnd) || (iEnd && kEnd) || (jEnd && kEnd);
    };
    auto W = [&](int e, int x) { return w[static_cast<std::size_t>(e)][static_cast<std::size_t>(x)]; };
    for (int ii = 0; ii <= ni; ++ii) {
        const int i = (ii + 1) % (ni + 1);
        for (int j = 0; j <= nj; ++j)
            for (int k = 0; k <= nk; ++k) {
                if (flatFaceOrEdge(i, j, k)) continue;
                const double w0 = W(0, i), w1 = W(1, i), w2 = W(2, i), w3 = W(3, i);
                const double w4 = W(4, j), w5 = W(5, j), w6 = W(6, j), w7 = W(7, j);
                const double w8 = W(8, k), w9 = W(9, k), w10 = W(10, k), w11 = W(11, k);
                double wf0 = ((1 - w0) * (1 - w4) * (1 - w8) + (1 - w1) * w4 * (1 - w11) + (1 - w2) * w7 * w11 +
                              (1 - w3) * (1 - w7) * w8);
                double wf1 = (w0 * (1 - w5) * (1 - w9) + w1 * w5 * (1 - w10) + w2 * w5 * w10 + w3 * (1 - w6) * w9);
                const double sumWf = wf0 + wf1;
                wf0 /= sumWf;
                wf1 /= sumWf;
                const std::size_t fi = static_cast<std::size_t>(j + k * (nj + 1));
                P(i, j, k) += (wf0 * (fp[0][fi] - P(0, j, k)) + wf1 * (fp[1][fi] - P(ni, j, k)));
            }
    }
    for (int jj = 0; jj <= nj; ++jj) {
        const int j = (jj + 1) % (nj + 1);
        for (int i = 0; i <= ni; ++i)
            for (int k = 0; k <= nk; ++k) {
                if (flatFaceOrEdge(i, j, k)) continue;
                const double w0 = W(0, i), w1 = W(1, i), w2 = W(2, i), w3 = W(3, i);
                const double w4 = W(4, j), w5 = W(5, j), w6 = W(6, j), w7 = W(7, j);
                const double w8 = W(8, k), w9 = W(9, k), w10 = W(10, k), w11 = W(11, k);
                double wf2 = ((1 - w4) * (1 - w1) * (1 - w8) + (1 - w5) * w0 * (1 - w9) + (1 - w6) * w3 * w9 +
                              (1 - w7) * (1 - w3) * w8);
                double wf3 = (w4 * (1 - w1) * (1 - w11) + w5 * w1 * (1 - w10) + w6 * w2 * w10 + w7 * (1 - w2) * w11);
                const double sumWf = wf2 + wf3;
                wf2 /= sumWf;
                wf3 /= sumWf;
                const std::size_t fi = static_cast<std::size_t>(i + k * (ni + 1));
                P(i, j, k) += (wf2 * (fp[2][fi] - P(i, 0, k)) + wf3 * (fp[3][fi] - P(i, nj, k)));
            }
    }
    for (int kk = 0; kk <= nk; ++kk) {
        const int k = (kk + 1) % (nk + 1);
        for (int i = 0; i <= ni; ++i)
            for (int j = 0; j <= nj; ++j) {
                if (flatFaceOrEdge(i, j, k)) continue;
                const double w0 = W(0, i), w1 = W(1, i), w2 = W(2, i), w3 = W(3, i);
                const double w4 = W(4, j), w5 = W(5, j), w6 = W(6, j), w7 = W(7, j);
                const double w8 = W(8, k), w9 = W(9, k), w10 = W(10, k), w11 = W(11, k);
                double wf4 = ((1 - w8) * (1 - w0) * (1 - w4) + (1 - w9) * w0 * (1 - w5) + (1 - w10) * w1 * w5 +
                              (1 - w11) * (1 - w1) * w4);
                double wf5 = (w8 * (1 - w3) * (1 - w7) + w9 * w3 * (1 - w6) + w10 * w2 * w6 + w11 * (1 - w2) * w7);
                const double sumWf = wf4 + wf5;
                wf4 /= sumWf;
                wf5 /= sumWf;
                const std::size_t fi = static_cast<std::size_t>(i + j * (ni + 1));
                P(i, j, k) += (wf4 * (fp[4][fi] - P(i, j, 0)) + wf5 * (fp[5][fi] - P(i, j, nk)));
            }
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

// The block sub-faces of model face f, as OpenFOAM's block::createBoundary
// lists them (block-local point labels).
std::vector<std::array<label, 4>> blockSubFaces(const Block& b, int f) {
    const int ni = b.n[0], nj = b.n[1], nk = b.n[2];
    auto P = [&](int i, int j, int k) { return b.pointIndex(i, j, k); };
    std::vector<std::array<label, 4>> out;
    if (f == 0 || f == 1) {
        for (int k = 0; k < nk; ++k)
            for (int j = 0; j < nj; ++j)
                out.push_back(
                    f == 0 ? std::array<label, 4>{P(0, j, k), P(0, j, k + 1), P(0, j + 1, k + 1), P(0, j + 1, k)}
                           : std::array<label, 4>{P(ni, j, k), P(ni, j + 1, k), P(ni, j + 1, k + 1), P(ni, j, k + 1)});
    } else if (f == 2 || f == 3) {
        for (int i = 0; i < ni; ++i)
            for (int k = 0; k < nk; ++k)
                out.push_back(
                    f == 2 ? std::array<label, 4>{P(i, 0, k), P(i + 1, 0, k), P(i + 1, 0, k + 1), P(i, 0, k + 1)}
                           : std::array<label, 4>{P(i, nj, k), P(i, nj, k + 1), P(i + 1, nj, k + 1), P(i + 1, nj, k)});
    } else {
        for (int i = 0; i < ni; ++i)
            for (int j = 0; j < nj; ++j)
                out.push_back(
                    f == 4 ? std::array<label, 4>{P(i, j, 0), P(i, j + 1, 0), P(i + 1, j + 1, 0), P(i + 1, j, 0)}
                           : std::array<label, 4>{P(i, j, nk), P(i + 1, j, nk), P(i + 1, j + 1, nk), P(i, j + 1, nk)});
    }
    return out;
}

// The geometry of a mesh before its cyclicACMI faces are scaled by their
// coverage (the areas its AMI is built from).
MeshGeometry acmiUnscaledGeometry(const PolyMesh& mesh) {
    PolyMesh m = mesh;
    for (Patch& p : m.patches)
        if (p.type == "cyclicACMI") p.type = "patch";
    return computeGeometry(m);
}

// polyMesh::setTopology's warning for a patch face on a cell face that an
// earlier patch already holds (OpenFOAM v2412).
std::string duplicateFaceWarning2412(const std::vector<label>& face, label cell, label facei, std::size_t patchi,
                                     const std::string& name) {
    std::ostringstream os;
    os << "--> FOAM Warning : \n    From void Foam::polyMesh::setTopology(const Foam::cellShapeList&, const "
          "Foam::faceListList&, const Foam::wordList&, Foam::labelList&, Foam::labelList&, Foam::label&, "
          "Foam::label&, Foam::cellList&)\n    in file meshes/polyMesh/polyMeshFromShapeMesh.C at line "
       << (io::esiSince(2312) ? 363 : io::esiSince(2012) ? 369 : 368) << "\n"
          "    Trying to specify a boundary face "
       << face.size() << '(';
    for (std::size_t k = 0; k < face.size(); ++k) os << (k ? " " : "") << face[k];
    os << ") on the face on cell " << cell
       << " which is either an internal face or already belongs to some other patch. This is face " << facei
       << " of patch " << patchi << " named " << name << ".\n";
    return os.str();
}

// The block topology as OpenFOAM v2412 builds its polyMesh (one cell per
// block, the block vertices as points): the named patches' faces in
// order, each the cell's own face, a face already held by an earlier
// patch appended again (setTopology's duplicate faces), with the warnings
// that prints. Internal and undefined faces are left out: only the
// patches' geometry is used (the cyclicACMI log).
struct TopologyMesh2412 {
    PolyMesh mesh;
    std::vector<const io::Dictionary*> dicts;  // per patch
    long nDuplicates = 0;
    std::string warnings;
};

TopologyMesh2412 topologyMesh2412(const std::vector<Block>& blocks, const std::vector<Vec3>& verts,
                                  const std::vector<PatchSpec>& patches) {
    TopologyMesh2412 t;
    for (const Vec3& v : verts) t.mesh.points.push_back(v);
    t.mesh.nCells = static_cast<label>(blocks.size());
    t.mesh.faceOffsets.push_back(0);
    std::map<std::array<label, 4>, std::vector<std::pair<std::size_t, int>>> byKey;
    for (std::size_t b = 0; b < blocks.size(); ++b)
        for (int f = 0; f < 6; ++f) {
            std::array<label, 4> k{};
            for (int q = 0; q < 4; ++q)
                k[static_cast<std::size_t>(q)] = blocks[b].v[static_cast<std::size_t>(kFace[f][q])];
            std::sort(k.begin(), k.end());
            byKey[k].push_back({b, f});
        }
    std::vector<long> heldBy(blocks.size() * 6, -1);
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        const PatchSpec& ps = patches[pi];
        Patch op;
        op.name = ps.name;
        op.type = ps.dict.getOrDefault<std::string>("type", "patch");
        op.start = t.mesh.nFaces();
        bool warned = false;
        for (std::size_t fi = 0; fi < ps.faces.size(); ++fi) {
            std::array<label, 4> k = ps.faces[fi];
            std::sort(k.begin(), k.end());
            const auto it = byKey.find(k);
            if (it == byKey.end() || it->second.size() != 1) continue;  // (reported elsewhere)
            const auto [b, f] = it->second.front();
            long& h = heldBy[b * 6 + static_cast<std::size_t>(f)];
            if (h >= 0) {
                if (h == static_cast<long>(pi))
                    throw std::runtime_error("blockMesh: patch " + ps.name + " holds a block face twice");
                ++t.nDuplicates;
                if (!warned)
                    t.warnings += duplicateFaceWarning2412(std::vector<label>(ps.faces[fi].begin(), ps.faces[fi].end()),
                                                           static_cast<label>(b), static_cast<label>(fi), pi, ps.name);
                warned = true;
            } else {
                h = static_cast<long>(pi);
            }
            for (int q = 0; q < 4; ++q)
                t.mesh.faceVertices.push_back(blocks[b].v[static_cast<std::size_t>(kFace[f][q])]);
            t.mesh.faceOffsets.push_back(static_cast<label>(t.mesh.faceVertices.size()));
            t.mesh.owner.push_back(static_cast<label>(b));
        }
        op.size = t.mesh.nFaces() - op.start;
        t.mesh.patches.push_back(op);
        t.dicts.push_back(&ps.dict);
    }
    return t;
}

// The number of passes of OpenFOAM 13's point-merge loop (blockMesh's
// "Creating merge list ." line): the block topology as OpenFOAM builds it
// from the block shapes, the merge labels of its first pass over every
// topology face (points collated on the owner's face; owner points paired
// with the neighbour points nearer than a tenth of the face's smallest
// point spacing, visited in OpenFOAM's order), then passes over the
// internal faces until no label changes.
int mergePasses13(const std::vector<Block>& blocks, const std::vector<Vec3>& verts,
                  const std::vector<std::vector<std::array<label, 4>>>& patchFaces, long* nInternalOut = nullptr,
                  long* nDefaultOut = nullptr) {
    const std::size_t nb = blocks.size();
    auto key = [&](std::size_t b, int f) {
        std::array<label, 4> k{};
        for (int q = 0; q < 4; ++q) k[static_cast<std::size_t>(q)] = blocks[b].v[static_cast<std::size_t>(kFace[f][q])];
        std::sort(k.begin(), k.end());
        return k;
    };
    std::map<std::array<label, 4>, std::vector<std::pair<std::size_t, int>>> byKey;
    for (std::size_t b = 0; b < nb; ++b)
        for (int f = 0; f < 6; ++f) byKey[key(b, f)].push_back({b, f});
    struct TopoFace {
        std::size_t own;
        int of;
        long nbr;
        int nf;
    };
    std::vector<TopoFace> topo;
    std::vector<std::array<long, 6>> cellFace(nb);
    for (auto& c : cellFace) c.fill(-1);
    for (std::size_t c = 0; c < nb; ++c) {
        std::vector<std::array<long, 3>> nbrs;  // neighbour, face, neighbour face
        for (int f = 0; f < 6; ++f) {
            if (cellFace[c][static_cast<std::size_t>(f)] >= 0) continue;
            for (const auto& [n, g] : byKey[key(c, f)])
                if (n > c) {
                    nbrs.push_back({static_cast<long>(n), f, g});
                    break;
                }
        }
        std::stable_sort(nbrs.begin(), nbrs.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
        for (const auto& x : nbrs) {
            const long idx = static_cast<long>(topo.size());
            topo.push_back({c, static_cast<int>(x[1]), x[0], static_cast<int>(x[2])});
            cellFace[c][static_cast<std::size_t>(x[1])] = idx;
            cellFace[static_cast<std::size_t>(x[0])][static_cast<std::size_t>(x[2])] = idx;
        }
    }
    const std::size_t nInternal = topo.size();
    for (const auto& pf : patchFaces)
        for (std::array<label, 4> f : pf) {
            std::sort(f.begin(), f.end());
            for (const auto& [b, g] : byKey[f])
                if (cellFace[b][static_cast<std::size_t>(g)] < 0) {
                    cellFace[b][static_cast<std::size_t>(g)] = static_cast<long>(topo.size());
                    topo.push_back({b, g, -1, -1});
                    break;
                }
        }
    const std::size_t nDefined = topo.size();
    for (std::size_t b = 0; b < nb; ++b)
        for (int f = 0; f < 6; ++f)
            if (cellFace[b][static_cast<std::size_t>(f)] < 0) {
                cellFace[b][static_cast<std::size_t>(f)] = static_cast<long>(topo.size());
                topo.push_back({b, f, -1, -1});
            }
    if (nInternalOut) {
        // Only the topology's face counts.
        *nInternalOut = static_cast<long>(nInternal);
        if (nDefaultOut) *nDefaultOut = static_cast<long>(topo.size() - nDefined);
        return 0;
    }

    label nPoints = 0;
    for (const Block& b : blocks) nPoints = std::max(nPoints, b.pointOffset + b.nPoints());
    std::vector<label> ml(static_cast<std::size_t>(nPoints), -1);
    auto merge = [&](label a, label b) {
        label m = std::min(a, b);
        if (ml[static_cast<std::size_t>(a)] != -1) m = std::min(m, ml[static_cast<std::size_t>(a)]);
        if (ml[static_cast<std::size_t>(b)] != -1) m = std::min(m, ml[static_cast<std::size_t>(b)]);
        ml[static_cast<std::size_t>(a)] = ml[static_cast<std::size_t>(b)] = m;
    };
    const double eps = std::numeric_limits<double>::epsilon();
    std::vector<std::vector<std::array<label, 4>>> pairs(nInternal);
    for (std::size_t t = 0; t < topo.size(); ++t) {
        const TopoFace& T = topo[t];
        const Block& BP = blocks[T.own];
        const auto subP = blockSubFaces(BP, T.of);
        Vec3 lo = verts[static_cast<std::size_t>(BP.v[0])], hi = lo;
        for (label v : BP.v) {
            const Vec3& q = verts[static_cast<std::size_t>(v)];
            lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
            hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
        }
        const Vec3 span = (50 * eps) * (hi - lo);
        const double mergeSqrDist = magSqr(span);
        double sqrMergeTol = 1 / eps;
        const auto& PP = BP.points;
        for (const auto& sf : subP)
            for (int a = 0; a < 4; ++a)
                for (int c = 0; c < 4; ++c) {
                    if (a == c) continue;
                    const double d = magSqr(PP[static_cast<std::size_t>(sf[static_cast<std::size_t>(a)])] -
                                            PP[static_cast<std::size_t>(sf[static_cast<std::size_t>(c)])]);
                    if (d < mergeSqrDist)
                        merge(sf[static_cast<std::size_t>(a)] + BP.pointOffset,
                              sf[static_cast<std::size_t>(c)] + BP.pointOffset);
                    else
                        sqrMergeTol = std::min(sqrMergeTol, d);
                }
        sqrMergeTol /= 10.0;
        if (t >= nInternal) continue;
        const Block& BN = blocks[static_cast<std::size_t>(T.nbr)];
        const auto subN = blockSubFaces(BN, T.nf);
        const auto& PN = BN.points;
        // The neighbour face points in a grid of cells as wide as the
        // tolerance; the matches of an owner point are then visited in
        // OpenFOAM's (sub-face, point) order.
        const double h = std::sqrt(sqrMergeTol);
        auto cellOf = [&](const Vec3& q) {
            return std::array<long long, 3>{static_cast<long long>(std::floor(q.x / h)),
                                            static_cast<long long>(std::floor(q.y / h)),
                                            static_cast<long long>(std::floor(q.z / h))};
        };
        std::map<std::array<long long, 3>, std::vector<std::size_t>> grid;  // entries s*4+c
        for (std::size_t s = 0; s < subN.size(); ++s)
            for (int c = 0; c < 4; ++c)
                grid[cellOf(PN[static_cast<std::size_t>(subN[s][static_cast<std::size_t>(c)])])].push_back(
                    4 * s + static_cast<std::size_t>(c));
        auto& cp = pairs[t];
        cp.assign(subP.size(), std::array<label, 4>{-1, -1, -1, -1});
        std::vector<std::size_t> cand;
        for (std::size_t s = 0; s < subP.size(); ++s)
            for (int a = 0; a < 4; ++a) {
                const label lp = subP[s][static_cast<std::size_t>(a)];
                const Vec3& x = PP[static_cast<std::size_t>(lp)];
                const auto c0 = cellOf(x);
                cand.clear();
                for (long long dx = -1; dx <= 1; ++dx)
                    for (long long dy = -1; dy <= 1; ++dy)
                        for (long long dz = -1; dz <= 1; ++dz) {
                            auto it = grid.find({c0[0] + dx, c0[1] + dy, c0[2] + dz});
                            if (it != grid.end()) cand.insert(cand.end(), it->second.begin(), it->second.end());
                        }
                std::sort(cand.begin(), cand.end());
                for (std::size_t e : cand) {
                    const label ln = subN[e / 4][e % 4];
                    if (magSqr(x - PN[static_cast<std::size_t>(ln)]) < sqrMergeTol) {
                        cp[s][static_cast<std::size_t>(a)] = ln;
                        merge(lp + BP.pointOffset, ln + BN.pointOffset);
                    }
                }
                if (cp[s][static_cast<std::size_t>(a)] < 0) return -1;
            }
    }
    int nPasses = 0;
    bool changed = false;
    do {
        changed = false;
        ++nPasses;
        for (std::size_t t = 0; t < nInternal; ++t) {
            const TopoFace& T = topo[t];
            const Block& BP = blocks[T.own];
            const Block& BN = blocks[static_cast<std::size_t>(T.nbr)];
            const auto subP = blockSubFaces(BP, T.of);
            for (std::size_t s = 0; s < subP.size(); ++s)
                for (int a = 0; a < 4; ++a) {
                    const auto P = static_cast<std::size_t>(subP[s][static_cast<std::size_t>(a)] + BP.pointOffset);
                    const auto N = static_cast<std::size_t>(pairs[t][s][static_cast<std::size_t>(a)] + BN.pointOffset);
                    if (ml[P] != ml[N]) {
                        changed = true;
                        ml[P] = ml[N] = std::min(ml[P], ml[N]);
                    }
                }
        }
        if (nPasses > 100) return -1;
    } while (changed);
    return nPasses;
}

// A v2412 sphere with per-axis radii: a sphere when they are equal, else a
// spheroid of its shape.
void setSphereRadii(Geometry& G, const std::array<double, 3>& radii) {
    G.radii = radii;
    // getOrdering: indices by decreasing radius (stable).
    std::stable_sort(G.order.begin(), G.order.end(), [&](int a, int b) {
        return G.radii[static_cast<std::size_t>(a)] > G.radii[static_cast<std::size_t>(b)];
    });
    const double ra = G.radii[static_cast<std::size_t>(G.order[0])];
    const double rm = G.radii[static_cast<std::size_t>(G.order[1])];
    const double rn = G.radii[static_cast<std::size_t>(G.order[2])];
    if (spheroid::equal(ra, rn)) {
        G.radius = ra;  // a sphere
    } else {
        G.spheroid = true;
        G.shape = spheroid::equal(ra, rm)   ? Geometry::Shape::oblate
                  : spheroid::equal(rm, rn) ? Geometry::Shape::prolate
                                            : Geometry::Shape::general;
    }
}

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
    // v2212+ attaches the pairs one after the other (one modifier, attach per
    // pair), which is what the loop below does: shared points are fine there.
    if (pairs.size() > 1 && !g_esi2212) {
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
        const std::array<std::pair<std::string, std::string>, 3> zoneParts{
            {{g_esi2212 ? "Side0Zone" : "MasterZone", pairs[i].first},
             {g_esi2212 ? "Side1Zone" : "SlaveZone", pairs[i].second},
             {"CutFaceZone", std::string()}}};
        for (const auto& [suffix, patchName] : zoneParts) {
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
    if (g_esi2212)
        std::cout << "Merging " << pairs.size()
                  << " patch pairs\n    Adding point and face zones\n    Merging with attachPolyTopoChanger\n";
    else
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
        if (g_esi2212) {
            // The sliding interface reads its zones (mapped by the earlier pairs).
            for (label f : extras.faceZones[static_cast<std::size_t>(masterZone[i])].labels) c.masterFaces.push_back(f);
            for (label f : extras.faceZones[static_cast<std::size_t>(masterZone[i] + 1)].labels)
                c.slaveFaces.push_back(f);
        } else {
            for (label f = P.start; f < P.start + P.size; ++f) c.masterFaces.push_back(f);
            for (label f = S.start; f < S.start + S.size; ++f) c.slaveFaces.push_back(f);
        }
        c.masterPatch = mp;
        c.slavePatch = sp;
        c.masterZone = masterZone[i];
        c.slaveZone = masterZone[i] + 1;
        c.cutFaceZone = masterZone[i] + 2;
        c.integral = true;
        c.binary = binary;
        c.name = "couple" + std::to_string(i);
        c.masterZoneName = mergeName + (g_esi2212 ? "Side0Zone" : "MasterZone");
        c.slaveZoneName = mergeName + (g_esi2212 ? "Side1Zone" : "SlaveZone");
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
            base.points.push_back(
                Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])});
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
            extras.pointZones[static_cast<std::size_t>(cutPointZone[i])].labels.push_back(static_cast<label>(nOld + k));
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
        mesh.points[p] =
            Vec3{static_cast<scalar>(pts[p][0]), static_cast<scalar>(pts[p][1]), static_cast<scalar>(pts[p][2])};
    // v1912 attach(true): remove every zero-sized patch. v2412 attach(false),
    // then removes only the merged patches left empty, and the empty zones
    // it added (names listed sorted).
    std::set<std::string> cleanup, cleanupZones;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        cleanup.insert(pairs[i].first);
        cleanup.insert(pairs[i].second);
        const std::string mergeName = pairs[i].first + pairs[i].second + std::to_string(i);
        for (const char* sfx : {"CutPointZone", "Side0Zone", "Side1Zone", "CutFaceZone"})
            cleanupZones.insert(mergeName + sfx);
    }
    std::vector<Patch> keep;
    std::vector<io::PatchInfo> keepEntries;
    std::set<std::string> removed;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        if (mesh.patches[p].size > 0 || (g_esi2212 && !cleanup.count(mesh.patches[p].name))) {
            keep.push_back(mesh.patches[p]);
            keepEntries.push_back(extras.patches[p]);
        } else {
            removed.insert(mesh.patches[p].name);
        }
    mesh.patches = std::move(keep);
    extras.patches = std::move(keepEntries);
    if (!g_esi2212) return;
    auto list = [](const std::set<std::string>& names) {
        std::string o = "(";
        for (const std::string& n : names) o += (o.size() > 1 ? " " : "") + n;
        return o + ")";
    };
    std::cout << "Removed " << removed.size() << " empty merged patches:\n    " << list(removed) << "\n";
    auto prune = [&](std::vector<io::Zone>& zones, const char* what) {
        std::vector<io::Zone> kept;
        std::set<std::string> gone;
        for (io::Zone& z : zones)
            if (!z.labels.empty() || !cleanupZones.count(z.name))
                kept.push_back(std::move(z));
            else
                gone.insert(z.name);
        zones = std::move(kept);
        if (!gone.empty()) std::cout << "Removed " << gone.size() << what << list(gone) << "\n";
    };
    prune(extras.pointZones, " empty point zones:\n    ");
    prune(extras.faceZones, " empty merged face zones:\n    ");
}

std::vector<EdgeSegment2412> edgeSegments2412(const io::TokenList& edges, const std::vector<Vec3>& vertices,
                                              const std::string& where) {
    std::vector<EdgeSegment2412> out;
    Cursor c{edges, 0, where};
    c.open();
    auto vertex = [&] {
        const long long v = c.label();
        if (v < 0 || v >= static_cast<long long>(vertices.size()))
            throw std::runtime_error(where + ": vertex " + std::to_string(v) + " out of range");
        return vertices[static_cast<std::size_t>(v)];
    };
    while (!c.closeIf()) {
        const std::string kind = c.word();
        const Vec3 a = vertex(), b = vertex();
        EdgeSegment2412 seg;
        if (kind == "line") {
            // blockEdge::linearPosition
            seg.position = [a, b](double t) {
                constexpr double kSmall = 1e-15;
                if (t < kSmall) return a;
                if (t >= 1 - kSmall) return b;
                return a + t * (b - a);
            };
            seg.length = mag(b - a);
        } else if (kind == "arc" || kind == "polyLine" || kind == "spline") {
            auto cv = std::make_shared<Curve>();
            if (kind == "arc" && c.peek().isWord("origin")) {
                c.word();
                double rMult = 1;
                if (!c.peek().isPunct('(')) rMult = c.number();
                const Vec3 o = c.vec();
                *cv = makeArcOrigin(a, b, o, true, rMult, where);
            } else if (kind == "arc") {
                *cv = makeArcMid2412(a, b, c.vec(), where);
            } else {
                std::vector<Vec3> pts{a};
                c.open();
                while (!c.closeIf()) pts.push_back(c.vec());
                pts.push_back(b);
                *cv = makeLine(kind == "spline" ? Curve::Kind::spline : Curve::Kind::polyLine, std::move(pts));
            }
            seg.position = [cv](double t) { return cv->pos(t); };
            if (cv->kind == Curve::Kind::arc) {
                seg.length = cv->radius * cv->angle;
            } else if (cv->kind == Curve::Kind::polyLine) {
                double l = 0;
                for (std::size_t i = 1; i < cv->pts.size(); ++i) l += mag(cv->pts[i] - cv->pts[i - 1]);
                seg.length = l;
            } else {
                // CatmullRomSpline::length: 5-point Gauss quadrature of the
                // derivative's magnitude on every segment.
                static const double xi[5] = {-0.9061798459386639927976, -0.5384693101056830910363, 0,
                                             0.5384693101056830910363, 0.9061798459386639927976};
                static const double wi[5] = {0.2369268850561890875143, 0.4786286704993664680413,
                                             0.5688888888888888888889, 0.4786286704993664680413,
                                             0.2369268850561890875143};
                const std::vector<Vec3>& P = cv->pts;
                const std::size_t nSeg = P.size() - 1;
                double sum = 0;
                for (std::size_t s = 0; s < nSeg; ++s) {
                    const Vec3& p0 = P[s];
                    const Vec3& p1 = P[s + 1];
                    const Vec3 e0 = s == 0 ? 2.0 * p0 - p1 : P[s - 1];
                    const Vec3 e1 = s + 1 == nSeg ? 2.0 * p1 - p0 : P[s + 2];
                    for (int i = 0; i < 5; ++i) {
                        const double mu = (xi[i] + 1.0) / 2.0;
                        const Vec3 d =
                            0.5 * ((-1.0 * e0 + p1) + mu * (2.0 * (((2.0 * e0 - 5.0 * p0) + 4.0 * p1) - e1) +
                                                            mu * 3.0 * (((-1.0 * e0 + 3.0 * p0) - 3.0 * p1) + e1)));
                        sum += wi[i] * mag(d) / 2.0;
                    }
                }
                seg.length = sum;
            }
        } else {
            io::refuse("extrudeMesh", "polyline edge type '" + kind + "' (line, arc, spline, polyLine)");
        }
        out.push_back(std::move(seg));
    }
    return out;
}

Vec3 sphereNearest2412(const Vec3& origin, const std::array<double, 3>& radii, const Vec3& sample) {
    Geometry G;
    G.kind = Geometry::Kind::sphere;
    G.p1 = origin;
    setSphereRadii(G, radii);
    return G.findNearest(sample, 1e15).pt;  // nearestDistSqr GREAT
}

bool sphereNearest2412(const Vec3& origin, const std::array<double, 3>& radii, const Vec3& sample,
                       double nearestDistSqr, Vec3& near) {
    Geometry G;
    G.kind = Geometry::Kind::sphere;
    G.p1 = origin;
    setSphereRadii(G, radii);
    const auto h = G.findNearest(sample, nearestDistSqr);
    near = h.pt;
    return h.hit;
}

#ifndef VELA_SINGLE_PRECISION
namespace {

namespace nc = vela::utilities::nc13;

nc::V3 toV3(const Vec3& p) { return {static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z)}; }

// The vertex polygonTriangulate cuts off first: the ear (no other vertex
// inside its triangle) with the smallest interior angle about the face
// normal, the first of equal ones.
std::size_t firstEar(const std::vector<nc::V3>& ps) {
    const std::size_t n = ps.size();
    const nc::V3 nrm = nc::normalised(nc::faceArea(ps));
    const auto angleAt = [&](std::size_t i) {
        const nc::V3& o = ps[i];
        const nc::V3 oa = ps[(i + n - 1) % n] - o, ob = ps[(i + 1) % n] - o;
        const nc::V3 a = oa - nrm * nc::dot(nrm, oa), b = ob - nrm * nc::dot(nrm, ob);
        // (+ constant::mathematical::pi)
        return std::atan2(nc::dot(nrm, nc::cross(a, b)), -nc::dot(a, b)) + 3.14159265358979323846;
    };
    const auto isEar = [&](std::size_t i) {
        // A = (ob oa normal) as columns; another vertex inside the triangle
        // has both of its first two coordinates (d & cofactor rows, scaled
        // by det A) positive with a sum below det A.
        const nc::V3& o = ps[i];
        const nc::V3 oa = ps[(i + n - 1) % n] - o, ob = ps[(i + 1) % n] - o;
        const nc::V3 ax{ob.x, oa.x, nrm.x}, ay{ob.y, oa.y, nrm.y}, az{ob.z, oa.z, nrm.z};
        const nc::V3 t0 = nc::cross(ay, az), t1 = nc::cross(az, ax), t2 = nc::cross(ax, ay);
        const double det = ax.x * ay.y * az.z + ax.y * ay.z * az.x + ax.z * ay.x * az.y - ax.x * ay.z * az.y -
                           ax.y * ay.x * az.z - ax.z * ay.y * az.x;
        for (std::size_t j = (i + 2) % n; j != (i + n - 1) % n; j = (j + 1) % n) {
            const nc::V3 d = ps[j] - o;
            const double u = d.x * t0.x + d.y * t1.x + d.z * t2.x;
            const double v = d.x * t0.y + d.y * t1.y + d.z * t2.y;
            if (u > 0 && v > 0 && u + v < det) return false;
        }
        return true;
    };
    double best = std::numeric_limits<double>::max();
    std::size_t bi = n;
    for (std::size_t i = 0; i < n; ++i)
        if (isEar(i) && best > angleAt(i)) {
            best = angleAt(i);
            bi = i;
        }
    if (bi == n)
        for (std::size_t i = 0; i < n; ++i)
            if (best > angleAt(i)) {
                best = angleAt(i);
                bi = i;
            }
    return bi;
}

}  // namespace
#endif  // VELA_SINGLE_PRECISION

// OpenFOAM 13 blockMesh mergePatchPairs (mergePatchPairs/polyPatchIntersection)
// for a pair whose faces coincide: every face of the second (target) patch
// lies on a face of the first (source) patch with the same points. OpenFOAM
// intersects the two patches' triangulations; for coinciding faces its
// result is:
//  - cells keep their order; each coinciding pair becomes one internal face
//    (the source face's points from its last one, owner the source cell),
//    the internal faces sorted by owner then neighbour;
//  - the points of both patches leave their places: the other points keep
//    their order and the patch points follow, in the order the source faces
//    (each from its start below) first reach them. A coinciding pair moves
//    to the mean of its two points, with the component along the target
//    face normal taken from the target point; other source points stay;
//  - a source face left on the boundary starts at the vertex before the
//    first ear polygonTriangulate cuts off;
//  - any other face whose first and last points lie on the patches starts
//    at its first point off them;
//  - the target patch, now without faces, is removed (as the source patch
//    if it has none left).
// Non-coinciding faces need the general intersection: refused.
void mergePatchPairsFoundation(PolyMesh& mesh, io::MeshExtras& extras,
                               const std::vector<std::pair<std::string, std::string>>& pairs) {
    constexpr const char* kTool = "blockMesh";
#ifdef VELA_SINGLE_PRECISION
    // The face geometry (non_conformal13) is double precision only.
    (void)mesh;
    (void)extras;
    (void)pairs;
    io::refuse(kTool, "mergePatchPairs in single-precision builds (VELA_SINGLE_PRECISION)");
#else
    if (pairs.size() != 1) io::refuse(kTool, "more than one OpenFOAM 13 mergePatchPairs entry");
    if (!extras.faceZones.empty() || !extras.pointZones.empty())
        io::refuse(kTool, "OpenFOAM 13 mergePatchPairs with face or point zones");
    const auto findPatch = [&](const std::string& n) -> std::size_t {
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            if (mesh.patches[p].name == n) return p;
        throw std::runtime_error("mergePatchPairs: cannot find patch " + n);
    };
    const std::size_t sp = findPatch(pairs[0].first), tp = findPatch(pairs[0].second);
    if (sp == tp) io::refuse(kTool, "a patch merged with itself");
    if (isCoupledPatchType(mesh.patches[sp].type) || isCoupledPatchType(mesh.patches[tp].type))
        io::refuse(kTool, "mergePatchPairs on coupled patches");
    const Patch S = mesh.patches[sp], T = mesh.patches[tp];
    std::cout << "Merging patch pairs 1((" << S.name << ' ' << T.name << "))\n"
              << "facePatchIntersection: Intersecting " << S.size << " source faces and " << T.size
              << " target faces\n";
    const auto pts = [&](label f) {
        std::vector<nc::V3> v;
        for (label k = 0; k < mesh.faceSize(f); ++k)
            v.push_back(toV3(mesh.points[static_cast<std::size_t>(mesh.face(f)[k])]));
        return v;
    };
    const std::size_t nP = mesh.points.size();
    std::vector<char> onSource(nP, 0), onTarget(nP, 0);
    for (label f = S.start; f < S.start + S.size; ++f)
        for (label k = 0; k < mesh.faceSize(f); ++k) onSource[static_cast<std::size_t>(mesh.face(f)[k])] = 1;
    for (label f = T.start; f < T.start + T.size; ++f)
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            const auto i = static_cast<std::size_t>(mesh.face(f)[k]);
            if (onSource[i]) io::refuse(kTool, "mergePatchPairs whose patches share points");
            onTarget[i] = 1;
        }
    // Coincidence tolerance: a small fraction of the shortest source edge.
    double minEdge = std::numeric_limits<double>::max();
    for (label f = S.start; f < S.start + S.size; ++f) {
        const std::vector<nc::V3> v = pts(f);
        for (std::size_t k = 0; k < v.size(); ++k) minEdge = std::min(minEdge, nc::mag(v[(k + 1) % v.size()] - v[k]));
    }
    const double tol = 1e-6 * minEdge;
    // Target point -> source point, through a sorted sweep along x.
    std::vector<label> srcPts, tgtPartner(nP, -1);
    for (std::size_t i = 0; i < nP; ++i)
        if (onSource[i]) srcPts.push_back(static_cast<label>(i));
    std::sort(srcPts.begin(), srcPts.end(), [&](label a, label b) {
        return mesh.points[static_cast<std::size_t>(a)].x < mesh.points[static_cast<std::size_t>(b)].x;
    });
    std::vector<label> srcPartner(nP, -1);
    for (std::size_t i = 0; i < nP; ++i) {
        if (!onTarget[i]) continue;
        const nc::V3 q = toV3(mesh.points[i]);
        auto it = std::lower_bound(srcPts.begin(), srcPts.end(), q.x - tol, [&](label a, double x) {
            return static_cast<double>(mesh.points[static_cast<std::size_t>(a)].x) < x;
        });
        label hit = -1;
        for (; it != srcPts.end() && static_cast<double>(mesh.points[static_cast<std::size_t>(*it)].x) <= q.x + tol;
             ++it)
            if (nc::mag(toV3(mesh.points[static_cast<std::size_t>(*it)]) - q) <= tol) {
                if (hit >= 0) io::refuse(kTool, "mergePatchPairs with coincident points on one patch");
                hit = *it;
            }
        if (hit < 0 || srcPartner[static_cast<std::size_t>(hit)] >= 0)
            io::refuse(kTool,
                       "OpenFOAM 13 mergePatchPairs whose faces do not coincide (the general patch "
                       "intersection is not supported yet)");
        tgtPartner[i] = hit;
        srcPartner[static_cast<std::size_t>(hit)] = static_cast<label>(i);
    }
    // Each target face onto the source face with the same points.
    std::map<std::vector<label>, label> sourceFaceOf;
    for (label f = S.start; f < S.start + S.size; ++f) {
        std::vector<label> k(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        std::sort(k.begin(), k.end());
        sourceFaceOf[k] = f;
    }
    std::vector<label> partnerOfSource(static_cast<std::size_t>(S.size), -1);
    for (label f = T.start; f < T.start + T.size; ++f) {
        std::vector<label> k;
        for (label j = 0; j < mesh.faceSize(f); ++j) k.push_back(tgtPartner[static_cast<std::size_t>(mesh.face(f)[j])]);
        std::sort(k.begin(), k.end());
        const auto it = sourceFaceOf.find(k);
        if (it == sourceFaceOf.end())
            io::refuse(kTool,
                       "OpenFOAM 13 mergePatchPairs whose faces do not coincide (the general patch "
                       "intersection is not supported yet)");
        const label sl = it->second - S.start;
        if (partnerOfSource[static_cast<std::size_t>(sl)] >= 0)
            io::refuse(kTool, "mergePatchPairs with two target faces on one source face");
        partnerOfSource[static_cast<std::size_t>(sl)] = f;
        if (mesh.owner[static_cast<std::size_t>(it->second)] >= mesh.owner[static_cast<std::size_t>(f)])
            io::refuse(kTool, "OpenFOAM 13 mergePatchPairs whose target cells come before the source cells");
    }
    // Merged coordinates: the mean of the pair, its component along the
    // (first) target face's normal from the target point. (Where a corner
    // of the target patch lies on an edge of the source patch OpenFOAM can
    // keep the source point's position along that edge instead: up to a
    // round-off difference.)
    std::vector<nc::V3> newCoord(nP);
    std::vector<char> coordSet(nP, 0);
    for (label f = T.start; f < T.start + T.size; ++f) {
        const nc::V3 nrm = nc::normalised(nc::faceArea(pts(f)));
        for (label j = 0; j < mesh.faceSize(f); ++j) {
            const auto t = static_cast<std::size_t>(mesh.face(f)[j]);
            if (coordSet[t]) continue;
            const auto s = static_cast<std::size_t>(tgtPartner[t]);
            const nc::V3 pt = toV3(mesh.points[t]);
            const nc::V3 m = 0.5 * (toV3(mesh.points[s]) + pt);
            newCoord[t] = newCoord[s] = m - nrm * nc::dot(nrm, m - pt);
            coordSet[t] = coordSet[s] = 1;
        }
    }
    // Start vertex of each source face.
    const auto onPatches = [&](label p) {
        return onSource[static_cast<std::size_t>(p)] || onTarget[static_cast<std::size_t>(p)];
    };
    std::vector<label> sourceStart(static_cast<std::size_t>(S.size));
    for (label l = 0; l < S.size; ++l) {
        const label n = mesh.faceSize(S.start + l);
        sourceStart[static_cast<std::size_t>(l)] =
            partnerOfSource[static_cast<std::size_t>(l)] >= 0
                ? n - 1
                : static_cast<label>((firstEar(pts(S.start + l)) + static_cast<std::size_t>(n) - 1) %
                                     static_cast<std::size_t>(n));
    }
    // Point renumbering.
    std::vector<label> newId(nP, -1);
    std::vector<Vec3> newPoints;
    newPoints.reserve(nP);
    for (std::size_t i = 0; i < nP; ++i)
        if (!onSource[i] && !onTarget[i]) {
            newId[i] = static_cast<label>(newPoints.size());
            newPoints.push_back(mesh.points[i]);
        }
    for (label l = 0; l < S.size; ++l) {
        const label f = S.start + l, n = mesh.faceSize(f), s0 = sourceStart[static_cast<std::size_t>(l)];
        for (label k = 0; k < n; ++k) {
            const auto i = static_cast<std::size_t>(mesh.face(f)[(s0 + k) % n]);
            if (newId[i] >= 0) continue;
            newId[i] = static_cast<label>(newPoints.size());
            if (srcPartner[i] >= 0) newId[static_cast<std::size_t>(srcPartner[i])] = newId[i];
            newPoints.push_back(coordSet[i]
                                    ? Vec3{static_cast<scalar>(newCoord[i].x), static_cast<scalar>(newCoord[i].y),
                                           static_cast<scalar>(newCoord[i].z)}
                                    : mesh.points[i]);
        }
    }
    // Faces.
    struct NewFace {
        label own, nbr;
        std::vector<label> pts;
    };
    const auto renumbered = [&](label f, label start) {
        const label n = mesh.faceSize(f);
        std::vector<label> v;
        for (label k = 0; k < n; ++k) v.push_back(newId[static_cast<std::size_t>(mesh.face(f)[(start + k) % n])]);
        return v;
    };
    const auto otherStart = [&](label f) -> label {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        if (!onPatches(v[0]) || !onPatches(v[n - 1])) return 0;
        for (label k = 0; k < n; ++k)
            if (!onPatches(v[k])) return k;
        return 0;
    };
    std::vector<NewFace> internal;
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
        internal.push_back({mesh.owner[static_cast<std::size_t>(f)], mesh.neighbour[static_cast<std::size_t>(f)],
                            renumbered(f, otherStart(f))});
    for (label l = 0; l < S.size; ++l) {
        const label g = partnerOfSource[static_cast<std::size_t>(l)];
        if (g < 0) continue;
        const label f = S.start + l;
        internal.push_back({mesh.owner[static_cast<std::size_t>(f)], mesh.owner[static_cast<std::size_t>(g)],
                            renumbered(f, sourceStart[static_cast<std::size_t>(l)])});
    }
    std::stable_sort(internal.begin(), internal.end(),
                     [](const NewFace& a, const NewFace& b) { return a.own != b.own ? a.own < b.own : a.nbr < b.nbr; });
    for (std::size_t k = 1; k < internal.size(); ++k)
        if (internal[k].own == internal[k - 1].own && internal[k].nbr == internal[k - 1].nbr)
            io::refuse(kTool, "OpenFOAM 13 mergePatchPairs giving two faces between one pair of cells");
    PolyMesh out;
    out.nCells = mesh.nCells;
    out.points = std::move(newPoints);
    out.faceOffsets.push_back(0);
    for (const NewFace& f : internal) {
        out.faceVertices.insert(out.faceVertices.end(), f.pts.begin(), f.pts.end());
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(f.own);
        out.neighbour.push_back(f.nbr);
    }
    std::vector<io::PatchInfo> entries;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        Patch np = mesh.patches[p];
        np.start = out.nFaces();
        for (label f = mesh.patches[p].start; f < mesh.patches[p].start + mesh.patches[p].size; ++f) {
            std::vector<label> v;
            if (p == tp) continue;
            if (p == sp) {
                const label l = f - S.start;
                if (partnerOfSource[static_cast<std::size_t>(l)] >= 0) continue;
                v = renumbered(f, sourceStart[static_cast<std::size_t>(l)]);
            } else {
                v = renumbered(f, otherStart(f));
            }
            out.faceVertices.insert(out.faceVertices.end(), v.begin(), v.end());
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
        }
        np.size = out.nFaces() - np.start;
        if ((p == sp || p == tp) && np.size == 0) continue;
        out.patches.push_back(np);
        entries.push_back(extras.patches[p]);
    }
    label nMerged = 0;
    for (label g : partnerOfSource) nMerged += g >= 0;
    std::cout << "    " << nMerged << " couplings generated\n\n";
    mesh = std::move(out);
    extras.patches = std::move(entries);
#endif  // VELA_SINGLE_PRECISION
}

int runBlockMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region, meshName;
    bool noClean = false;
    std::string writeObj;  // -blockTopology (v1912 name) or v2412's -write-obj
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-mesh" && i + 1 < argv.size()) {
                meshName = argv[++i];  // OpenFOAM 13: system/meshes/<name> -> constant/meshes/<name>
            } else if (s == "-noClean" || s == "-no-clean") {
                noClean = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela blockMesh [-case <dir>] [-dict <file>] [-region <name>]\n"
                             "Create constant/polyMesh from system/blockMeshDict, as OpenFOAM's blockMesh does.\n";
                return 0;
            } else if (s == "-blockTopology" || (s == "-write-obj" && !io::foundationDialect())) {
                writeObj = s;
            } else if (s == "-sets" || s == "-time" ||
                       s == "-noFunctionObjects") {
                io::refuse("blockMesh", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela blockMesh -help)");
            }
        }
        const bool of13 = io::foundationDialect();
        g_esi2412 = !of13 && io::esiVersion() >= 2412;
        g_esi2112 = !of13 && io::esiSince(2112);
        g_esi2006 = !of13 && io::esiSince(2006);
        g_esi2012 = !of13 && io::esiSince(2012);
        g_esi2206 = !of13 && io::esiSince(2206);
        g_esi2212 = !of13 && io::esiSince(2212);
        g_esi2406 = !of13 && io::esiSince(2406);
        std::string dictRel;
        const fs::path meshPath = meshName.empty() ? fs::path() : fs::path("meshes") / meshName;
        const fs::path regionPath = meshPath / (region.empty() ? fs::path() : fs::path(region));
        const std::string dictArg = dictPath;
        if (dictPath.empty()) {
            dictPath = (fs::path(caseDir) / "system" / regionPath / "blockMeshDict").string();
            if (!fs::exists(dictPath) &&
                fs::exists(fs::path(caseDir) / "constant" / regionPath / "polyMesh" / "blockMeshDict"))
                dictPath = (fs::path(caseDir) / "constant" / regionPath / "polyMesh" / "blockMeshDict").string();
        } else if (of13 && fs::path(dictPath).filename() == fs::path(dictPath) &&
                   !fs::is_directory(fs::path(caseDir) / dictPath)) {
            // (OpenFOAM 13: a bare name is a file in the mesh's system directory.)
            dictPath = (fs::path(caseDir) / "system" / regionPath / dictPath).string();
        } else if (fs::path(dictPath).is_relative()) {
            dictPath = (fs::path(caseDir) / dictPath).string();
        }
        if (of13 && !dictArg.empty() && fs::is_directory(dictPath))
            dictPath = (fs::path(dictPath) / "blockMeshDict").string();
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const int prec = wo.precision > 0 ? wo.precision : 6;
        auto num = [&](double v) {
            std::ostringstream o;
            o.precision(prec);
            o << v;
            return o.str();
        };
        const fs::path outDir = meshPath.empty() ? fs::path(io::polyMeshDir(caseDir, region))
                                                 : fs::path(caseDir) / "constant" / regionPath / "polyMesh";
        // OpenFOAM 13 with InfoSwitches/writeOptionalEntries: every
        // defaulted entry Time and blockMesh look up.
        bool optionalEntries = false;
        if (of13) {
            const io::Dictionary cd = io::readDictionary((fs::path(caseDir) / "system" / "controlDict").string());
            if (const io::Dictionary* is = cd.findDict("InfoSwitches"))
                optionalEntries = is->getOrDefault<double>("writeOptionalEntries", 0) != 0;
            std::cout << "Create time\n\n";
            if (optionalEntries) {
                // Time::setControls: startFrom, then adjustTimeStep.
                static const std::pair<const char*, const char*> defaults[] = {{"startFrom", "latestTime"},
                                                                               {"adjustTimeStep", "false"}};
                for (const auto& [key, value] : defaults)
                    if (!cd.found(key))
                        std::cout << "Default: " << key << " " << value << " in \"system/controlDict\"\n";
            }
        }
        if (of13) {
            // OpenFOAM 13's start: the mesh named, the old polyMesh deleted,
            // the dictionary read.
            if (!meshPath.empty()) std::cout << "\nGenerating mesh " << meshPath.string() << "\n";
            if (!region.empty()) std::cout << "\nGenerating mesh for region " << region << "\n";
            if (!noClean && fs::exists(outDir)) {
                const std::string abs = fs::absolute(outDir).lexically_normal().string();
                if (fs::exists(outDir / "blockMeshDict")) {
                    std::cout << "Not deleting polyMesh directory \n    \"" << abs
                              << "\"\n    because it contains blockMeshDict\n";
                } else {
                    std::cout << "Deleting polyMesh directory\n    \"" << abs << "\"\n";
                    fs::remove_all(outDir);
                }
            }
            // The dictionary relative to the case, or its absolute path
            // when it is outside the case.
            const fs::path absCase = fs::absolute(caseDir).lexically_normal();
            const fs::path absDict = fs::absolute(dictPath).lexically_normal();
            std::string rel = absDict.lexically_relative(absCase).string();
            if (rel.empty() || rel.rfind("..", 0) == 0) rel = absDict.string();
            // (OpenFOAM 13 names a -dict that is not a bare name by its
            // path from the case's absolute path)
            if (dictArg.find('/') != std::string::npos)
                rel = dictArg[0] == '/' ? dictArg : (absCase / dictArg).string();
            std::cout << "Reading \"" << (dictArg.empty() ? std::string("blockMeshDict") : dictArg) << "\"\n\n"
                      << "Creating block mesh from\n    \"" << rel << "\"\n";
            dictRel = rel;
        } else {
            std::cout << "Create time\n\n";
            if (g_esi2412) printOptimisationSwitches(control, "blockMesh");
            if (!region.empty()) std::cout << "\nGenerating mesh for region " << region << "\n";
            std::cout << "Creating block mesh from \"" << fs::relative(dictPath, caseDir).string() << "\"\n";
        }
        io::ParseOptions popts;
        popts.evalPrecision = wo.precision > 0 ? wo.precision : 6;
        const io::Dictionary dict = io::readDictionary(dictPath, popts);
        auto defaulted = [&](const char* key, const char* value) {
            if (optionalEntries && !dict.found(key))
                std::cout << "Default: " << key << " " << value << " in \"" << dictRel << "\"\n";
        };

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
                    G.init();
                } else if (type == "sphere" || type == "searchableSphere") {
                    G.kind = Geometry::Kind::sphere;
                    G.p1 = vec(g.found("centre") ? "centre" : "origin");
                    if (const io::Entry* r = g.findEntry("radius");
                        r && !r->isDict() && !r->stream().empty() && r->stream()[0].isPunct('(')) {
                        if (!g_esi2012)  // (searchableSphere radii: v2012)
                            io::refuse("blockMesh",
                                       "geometry '" + G.name + "': a sphere with per-axis radii (spheroid)");
                        setSphereRadii(G, g.get<std::array<double, 3>>("radius"));
                    } else {
                        G.radius = g.get<double>("radius");
                    }
                } else if (type == "triSurfaceMesh" || (g_esi2412 && type == "closedTriSurfaceMesh") ||
                           (io::foundationDialect() && type == "triSurface")) {
                    G.kind = Geometry::Kind::triSurface;
                    for (const io::Entry* k : g.entries())
                        if (k->keyword() != "type" && k->keyword() != "file")
                            io::refuse("blockMesh", type + " entries with " + k->keyword() + " (" + G.name + ")");
                    const std::string file = g.found("file") ? g.get<std::string>("file") : G.name;
                    fs::path fp = fs::path(file);
                    if (fp.is_relative()) {
                        fp = fs::path(caseDir) / "constant" / "geometry" / file;
                        // v2412 also reads constant/triSurface, and a ".gz" copy
                        // when the file itself is missing; OpenFOAM 13 the
                        // ".gz" copy in constant/geometry.
                        if (io::foundationDialect() && !fs::exists(fp) && fs::exists(fp.string() + ".gz"))
                            fp = fp.string() + ".gz";
                        if (g_esi2412 && !fs::exists(fp))
                            for (const char* dir : {"geometry", "triSurface"})
                                for (const char* gz : {"", ".gz"}) {
                                    const fs::path c = fs::path(caseDir) / "constant" / dir / (file + gz);
                                    if (!fs::exists(fp) && fs::exists(c)) fp = c;
                                }
                    }
                    if (!fs::exists(fp))
                        throw std::runtime_error("Cannot find triSurfaceMesh " + file + " in constant/geometry");
                    const TriSurfaceData d = readTriSurface(fp.string(), "blockMesh");
                    auto T = std::make_shared<TriGeom>();
                    for (const auto& q : d.points)
                        T->pts.push_back(
                            Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])});
                    T->tris = d.faces;
                    std::vector<char> used(T->pts.size(), 0);
                    for (const auto& f : T->tris)
                        for (int v : f) used[static_cast<std::size_t>(v)] = 1;
                    std::vector<Vec3> up;
                    for (std::size_t i = 0; i < T->pts.size(); ++i)
                        if (used[i]) up.push_back(T->pts[i]);
                    if (!T->tris.empty()) {
                        TriGeom* tp = T.get();
                        T->tree.build(
                            octree::searchDomain(up), static_cast<label>(T->tris.size()),
                            [tp](label t, const octree::Box& b) {
                                const auto& f = tp->tris[static_cast<std::size_t>(t)];
                                return trigeom::triOverlapsBox(tp->pts[static_cast<std::size_t>(f[0])],
                                                               tp->pts[static_cast<std::size_t>(f[1])],
                                                               tp->pts[static_cast<std::size_t>(f[2])], b);
                            },
                            10);
                    }
                    G.tri = std::move(T);
                } else if (type == "plate" || type == "searchablePlate") {
                    G.kind = Geometry::Kind::plate;
                    G.p1 = vec("origin");
                    G.p2 = vec("span");
                    // searchablePlate::calcNormal: exactly one zero span component.
                    int nd = 3;
                    const double sp[3] = {G.p2.x, G.p2.y, G.p2.z};
                    for (int d = 0; d < 3; ++d) {
                        if (sp[d] < 0) {
                            nd = 3;
                            break;
                        }
                        if (sp[d] < kVSmallD) {
                            if (nd == 3) {
                                nd = d;
                            } else {
                                nd = 3;
                                break;
                            }
                        }
                    }
                    if (nd == 3)
                        throw std::runtime_error(dictPath + ": plate " + G.name +
                                                 ": span should have two positive and one zero entry");
                    G.normalDir = nd;
                } else if (type == "extrudedCircle" || type == "searchableExtrudedCircle") {
                    G.kind = Geometry::Kind::extrudedCircle;
                    G.radius = g.get<double>("radius");
                    const std::string file = g.get<std::string>("file");
                    const fs::path fp = fs::path(caseDir) / "constant" / "geometry" / file;
                    G.curve = std::make_shared<CurveGeom>(readVtkCurve(fp.string()));
                    CurveGeom& C = *G.curve;
                    if (C.edges.empty()) throw std::runtime_error(fp.string() + ": no edges");
                    Vec3 lo = C.pts[0], hi = C.pts[0];
                    for (const Vec3& q : C.pts) {
                        lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                        hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                    }
                    const Vec3 halfSpan = 0.5 * (hi - lo);
                    const Vec3 ctr = 0.5 * (lo + hi);
                    const double mh = mag(halfSpan);
                    C.lo = ctr - mh * Vec3{1, 1, 1};
                    C.hi = ctr + mh * Vec3{1, 1, 1};
                    octree::Box bb{C.lo - kRootVSmallD * Vec3{1, 1, 1}, C.hi + kRootVSmallD * Vec3{1, 1, 1}};
                    const CurveGeom* cp = &C;
                    C.tree.build(bb, static_cast<label>(C.edges.size()), [cp](label e, const octree::Box& b) {
                        const auto& ed = cp->edges[static_cast<std::size_t>(e)];
                        return b.intersectsSegment(cp->pts[static_cast<std::size_t>(ed[0])],
                                                   cp->pts[static_cast<std::size_t>(ed[1])]);
                    });
                } else {
                    io::refuse("blockMesh", "geometry '" + G.name + "' of type " + type +
                                                " is not supported yet (cylinder, sphere, triSurfaceMesh, plate, "
                                                "extrudedCircle)");
                }
                geometry[G.name] = G;
            }
        }
        // Geometry names in parentheses, e.g. "(cylinder)" or "(a b)".
        auto geomsOf = [&](Cursor& c) -> Surfaces {
            Surfaces out;
            c.open();
            while (!c.closeIf()) {
                const std::string g = c.word();
                auto it = geometry.find(g);
                if (it == geometry.end()) throw std::runtime_error(c.where + ": unknown geometry " + g);
                out.push_back(&it->second);
            }
            if (out.empty()) throw std::runtime_error(c.where + ": projection onto no geometry");
            return out;
        };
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
        // v2412 readScaling: a scalar (used when > 0 and not 1) or a vector
        // (components <= 0 taken as 1).
        auto readScaling3 = [&](const char* key, std::array<double, 3>& v) {
            const io::Entry* e = dict.findEntry(key, false, false);
            if (!e || !e->isStream() || e->stream().empty() || e->stream()[0].isNumber()) return false;
            const auto w = dict.get<std::vector<double>>(key);
            if (w.size() != 3) throw std::runtime_error(dictPath + "/" + key + ": expected a scalar or a vector");
            for (int c = 0; c < 3; ++c) v[c] = w[c] <= 0 ? 1.0 : w[c];
            return true;
        };
        double scale = 1;
        std::array<double, 3> scale3{1, 1, 1}, prescale3{1, 1, 1};
        bool vecScale = false, vecPrescale = false;
        // v2412 reports the old option name while reading its arguments,
        // before any dictionary warning.
        if (g_esi2412 && writeObj == "-blockTopology")
            std::cerr << "--> FOAM IOWarning :\n    Found [v1912] '-blockTopology' instead of '-write-obj' "
                         "option\n\n    This option is "
                      << (io::esiVersion() / 100 - 19) * 12 + (io::esiVersion() % 100 - 12) << " months old.\n\n";
        // v2412 reads convertToMeters as scale's old name (version 1012),
        // which it reports on standard error.
        if (g_esi2112 && !dict.found("scale") && dict.found("convertToMeters"))
            std::cerr << "--> FOAM IOWarning :\n    Found [v1012] 'convertToMeters' entry instead of 'scale' in "
                         "dictionary \""
                      << fs::relative(dictPath, caseDir).generic_string()
                      << "\"\n\n    This keyword is "
                      << (io::esiVersion() / 100 - 10) * 12 + (io::esiVersion() % 100 - 12) << " months old.\n\n";
        if (g_esi2112 && readScaling3(dict.found("scale") ? "scale" : "convertToMeters", scale3)) {
            vecScale = scale3[0] != 1 || scale3[1] != 1 || scale3[2] != 1;
            if (!vecScale) scale3 = {1, 1, 1};
        } else if (dict.found("scale")) {
            scale = dict.get<double>("scale");
        } else if (dict.found("convertToMeters")) {
            scale = dict.get<double>("convertToMeters");
        } else if (io::foundationDialect() && dict.found("units")) {
            // OpenFOAM 14: units [mm] (a length unit set) gives the scale.
            std::string text;
            for (const io::Token& t : dict.lookupStream("units")) {
                if (t.isPunct('[') || t.isPunct(']')) continue;
                text += (text.empty() ? "" : " ") + (t.isPunct() ? std::string(1, t.punct) : t.text);
            }
            if (!io::unitFactor(text, scale)) io::refuse("blockMesh", "units " + text + " (not a known unit)");
        }
        // v2412 applies every point transform to the final points, after the
        // projection (the geometry is in the blocks' own coordinates);
        // OpenFOAM 13 projects in the dictionary's (unscaled) units and
        // scales the final points (as finalPoint does).
        if (!g_esi2112 && !io::foundationDialect() && !geometry.empty() && scale != 1)
            io::refuse("blockMesh", "projection onto geometry with scale != 1 is not supported yet");
        // v2412 point transforms, applied to the final points in OpenFOAM's
        // order: prescale, rotate (R p), translate (origin), scale.
        double prescale = 1;
        std::array<double, 9> xR{1, 0, 0, 0, 1, 0, 0, 0, 1};
        Vec3 xOrigin{0, 0, 0};
        bool xRotate = false, xTranslate = false;
        if (g_esi2112) {
            if (readScaling3("prescale", prescale3)) {
                vecPrescale = prescale3[0] != 1 || prescale3[1] != 1 || prescale3[2] != 1;
                if (!vecPrescale) prescale3 = {1, 1, 1};
            } else if (dict.found("prescale")) {
                prescale = dict.get<double>("prescale");
            }
            if (dict.found("transform")) {
                if (!dict.isDict("transform")) io::refuse("blockMesh", "'transform' must be a dictionary");
                const io::Dictionary& td = dict.subDict("transform");
                const std::string ttype = td.getOrDefault<std::string>("type", "cartesian");
                if (ttype != "cartesian" && ttype != "coordinateSystem")
                    io::refuse("blockMesh", "transform type '" + ttype + "' is not supported yet");
                if (td.found("origin")) {
                    const auto o = td.get<std::vector<double>>("origin");
                    if (o.size() != 3) throw std::runtime_error(dictPath + "/transform/origin: expected a vector");
                    xOrigin = Vec3{static_cast<scalar>(o[0]), static_cast<scalar>(o[1]), static_cast<scalar>(o[2])};
                }
                const io::Dictionary* rd = nullptr;
                std::string rtype;
                if (td.isDict("rotation")) {
                    rd = &td.subDict("rotation");
                    rtype = rd->get<std::string>("type");
                } else if (td.found("rotation")) {
                    rd = &td;
                    rtype = td.get<std::string>("rotation");
                } else if (td.found("coordinateRotation") || td.found("e1") || td.found("e2") || td.found("e3")) {
                    io::refuse("blockMesh", "transform rotations other than axisAngle are not supported yet");
                }
                if (rd) {
                    if (rtype == "axisAngle") {
                        const auto ax = rd->get<std::vector<double>>("axis");
                        if (ax.size() != 3) throw std::runtime_error(dictPath + "/transform/axis: expected a vector");
                        double ang = rd->get<double>("angle");
                        const bool degrees = rd->getOrDefault<bool>("degrees", true);
                        const double m = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
                        if (std::abs(ang) >= 1e-300 && m >= 1e-15) {
                            if (degrees) ang = ang * (3.14159265358979323846 / 180.0);
                            const double h = 0.5 * ang, sh = std::sin(h);
                            const double w = std::cos(h), x = sh * (ax[0] / m), y = sh * (ax[1] / m),
                                         z = sh * (ax[2] / m);
                            const double w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
                            const double txy = 2 * x * y, twz = 2 * w * z, txz = 2 * x * z, twy = 2 * w * y,
                                         tyz = 2 * y * z, twx = 2 * w * x;
                            xR = {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
                                  tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
                        }
                    } else if (rtype != "none" && rtype != "identity") {
                        io::refuse("blockMesh", "transform rotation '" + rtype + "' is not supported yet");
                    }
                }
                // OpenFOAM tests the rotation against identity at ROOTVSMALL.
                const std::array<double, 9> I{1, 0, 0, 0, 1, 0, 0, 0, 1};
                for (int q = 0; q < 9; ++q)
                    if (std::abs(xR[static_cast<std::size_t>(q)] - I[static_cast<std::size_t>(q)]) > 1e-18)
                        xRotate = true;
                xTranslate = xOrigin.x * xOrigin.x + xOrigin.y * xOrigin.y + xOrigin.z * xOrigin.z > 1e-18;
            }
        }
        auto finalPoint = [&](Vec3 p) {
            if (vecPrescale)
                p = Vec3{static_cast<scalar>(prescale3[0] * p.x), static_cast<scalar>(prescale3[1] * p.y),
                         static_cast<scalar>(prescale3[2] * p.z)};
            else if (prescale != 1)
                p = prescale * p;
            if (xRotate) {
                const Vec3 r{static_cast<scalar>(xR[0] * p.x + xR[1] * p.y + xR[2] * p.z),
                             static_cast<scalar>(xR[3] * p.x + xR[4] * p.y + xR[5] * p.z),
                             static_cast<scalar>(xR[6] * p.x + xR[7] * p.y + xR[8] * p.z)};
                p = xTranslate ? Vec3{r.x + xOrigin.x, r.y + xOrigin.y, r.z + xOrigin.z} : r;
            } else if (xTranslate) {
                p = Vec3{p.x + xOrigin.x, p.y + xOrigin.y, p.z + xOrigin.z};
            }
            if (vecScale)
                return Vec3{static_cast<scalar>(scale3[0] * p.x), static_cast<scalar>(scale3[1] * p.y),
                            static_cast<scalar>(scale3[2] * p.z)};
            return scale * p;
        };

        // Vertices.
        std::vector<Vec3> verts;
        // Named vertices ("name v0 (0 0 0)") and blocks ("name b0 hex ..."):
        // a word in place of a label is looked up among the names.
        std::map<std::string, label> namedVerts, namedBlocks;
        auto addName = [&](std::map<std::string, label>& names, const std::string& n, label idx,
                           const std::string& where) {
            if (!names.emplace(n, idx).second) io::refuse("blockMesh", where + ": name '" + n + "' is defined twice");
        };
        auto readVar = [&](Cursor& c, bool withBlocks) -> long long {
            if (c.peek().isLabel()) return c.label();
            const std::string n = c.word();
            if (withBlocks) {
                auto it = namedBlocks.find(n);
                if (it != namedBlocks.end()) return it->second;
            }
            auto it = namedVerts.find(n);
            if (it != namedVerts.end()) return it->second;
            throw std::runtime_error(c.where + ": undefined variable " + n);
        };
        {
            Cursor c{dict.lookupStream("vertices"), 0, dictPath + "/vertices"};
            c.open();
            while (!c.closeIf()) {
                while (c.peek().isWord("name")) {
                    c.next();
                    addName(namedVerts, c.word(), static_cast<label>(verts.size()), c.where);
                }
                if (c.peek().isWord("project")) {
                    // The nearest point on the geometry.
                    c.next();
                    const Vec3 p = c.vec();
                    const Surfaces surf = geomsOf(c);
                    // Search radius: the span of the surfaces' bounding box.
                    Vec3 lo{kGreatD, kGreatD, kGreatD}, hi{-kGreatD, -kGreatD, -kGreatD};
                    for (const Geometry* g : surf) {
                        Vec3 a, b;
                        g->bounds(a, b);
                        lo = Vec3{std::min(lo.x, a.x), std::min(lo.y, a.y), std::min(lo.z, a.z)};
                        hi = Vec3{std::max(hi.x, b.x), std::max(hi.y, b.y), std::max(hi.z, b.z)};
                    }
                    lo = octree::v3(std::max<double>(lo.x, -kGreatD), std::max<double>(lo.y, -kGreatD),
                                    std::max<double>(lo.z, -kGreatD));
                    hi = octree::v3(std::min<double>(hi.x, kGreatD), std::min<double>(hi.y, kGreatD),
                                    std::min<double>(hi.z, kGreatD));
                    verts.push_back(multiNearest(surf, p, magSqr(hi - lo)));
                    continue;
                }
                if (!c.peek().isPunct('('))
                    throw std::runtime_error(c.where + ": unknown vertex type " + c.peek().toString());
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
        // Projected block faces: "project (a b c d) surface".
        std::vector<ProjFace> projFaces;
        if (dict.found("faces")) {
            if (dict.findEntry("faces")->isDict()) {
                if (!dict.subDict("faces").empty())
                    io::refuse("blockMesh", "'faces' as a dictionary is not supported yet");
            } else {
                Cursor c{dict.lookupStream("faces"), 0, dictPath + "/faces"};
                if (c.peek().isLabel()) c.next();  // optional list size
                c.open();
                while (!c.closeIf()) {
                    const std::string kind = c.word();
                    if (kind != "project" && !(kind == "sweep" && io::foundationDialect()))
                        io::refuse("blockMesh", "face type '" + kind + "' is not supported (project)");
                    ProjFace f;
                    c.open();
                    std::vector<long long> l;
                    while (!c.closeIf()) l.push_back(readVar(c, false));
                    if (l.size() == 2 && g_esi2112) {  // (blockMeshCheck (block face): v2112)
                        if (l[0] < 0) throw std::runtime_error(c.where + ": block index " + std::to_string(l[0]));
                        if (l[1] < 0 || l[1] >= 6)
                            throw std::runtime_error(c.where + ": block face index " + std::to_string(l[1]) +
                                                     " out of range");
                        f.blockIndex = l[0];  // resolved once the blocks are read
                        f.blockFace = static_cast<int>(l[1]);
                    } else if (l.size() == 4) {
                        for (int k = 0; k < 4; ++k)
                            f.v[static_cast<std::size_t>(k)] = checkVertex(l[static_cast<std::size_t>(k)], c.where);
                    } else {
                        throw std::runtime_error(c.where + ": a face of 4 vertices expected");
                    }
                    if (kind == "sweep") {
                        f.sweepFraction = c.number();
                        if (f.sweepFraction < 0 || f.sweepFraction > 1)
                            throw std::runtime_error(c.where +
                                                     ": the rotation fraction of a sweep face must be "
                                                     "between 0 and 1");
                        projFaces.push_back(f);
                        continue;
                    }
                    const std::string g = c.word();
                    auto it = geometry.find(g);
                    if (it == geometry.end()) throw std::runtime_error(c.where + ": cannot find surface " + g);
                    f.surf = &it->second;
                    projFaces.push_back(f);
                }
            }
        }

        // Curved edges.
        std::vector<std::unique_ptr<Curve>> curveStore;
        std::string curveMessages;  // v2412: printed after "Creating block edges"
        std::map<std::pair<label, label>, std::pair<const Curve*, bool>> curves;
        if (dict.found("edges")) {
            Cursor c{dict.lookupStream("edges"), 0, dictPath + "/edges"};
            c.open();
            while (!c.closeIf()) {
                const std::string kind = c.word();
                const label a = checkVertex(readVar(c, false), c.where);
                const label b = checkVertex(readVar(c, false), c.where);
                std::unique_ptr<Curve> cv;
                if (kind == "arc" && io::foundationDialect()) {
                    const Vec3& pa = verts[static_cast<std::size_t>(a)];
                    const Vec3& pb = verts[static_cast<std::size_t>(b)];
                    if (c.peek().isPunct('(')) {
                        cv = std::make_unique<Curve>(makeArc13(pa, c.vec(), pb, c.where));
                    } else {
                        const double deg = c.number();
                        cv = std::make_unique<Curve>(makeArcAngle13(pa, pb, deg, c.vec(), c.where));
                    }
                } else if (kind == "arc" && c.peek().isWord("origin")) {
                    // OpenFOAM v2412: "arc a b origin [rMultiplier] (x y z)".
                    c.word();
                    double rMult = 1;
                    if (!c.peek().isPunct('(')) rMult = c.number();
                    const Vec3 o = c.vec();
                    cv = std::make_unique<Curve>(makeArcOrigin(verts[static_cast<std::size_t>(a)],
                                                               verts[static_cast<std::size_t>(b)], o, true, rMult,
                                                               c.where));
                } else if (kind == "arc" && !c.peek().isPunct('(')) {
                    // "arc a b <angle> (axis)": OpenFOAM 13's form (older
                    // versions have none), also when a legacy-application
                    // case does not mark the dialect.
                    const double deg = c.number();
                    cv = std::make_unique<Curve>(makeArcAngle13(
                        verts[static_cast<std::size_t>(a)], verts[static_cast<std::size_t>(b)], deg, c.vec(), c.where));
                } else if (kind == "arc") {
                    const Vec3 m = c.vec();
                    cv = std::make_unique<Curve>(g_esi2012  // (arcEdge calcFromMidPoint: v2012)
                                                     ? makeArcMid2412(verts[static_cast<std::size_t>(a)],
                                                                      verts[static_cast<std::size_t>(b)], m, c.where)
                                                     : makeArc(verts[static_cast<std::size_t>(a)], m,
                                                               verts[static_cast<std::size_t>(b)], c.where));
                } else if (kind == "polyLine" || kind == "spline") {
                    std::vector<Vec3> pts{verts[static_cast<std::size_t>(a)]};
                    c.open();
                    while (!c.closeIf()) pts.push_back(c.vec());
                    pts.push_back(verts[static_cast<std::size_t>(b)]);
                    cv = std::make_unique<Curve>(
                        makeLine(kind == "spline" ? Curve::Kind::spline : Curve::Kind::polyLine, std::move(pts)));
                    cv->of13 = of13;
                } else if (kind == "project" || kind == "projectCurve") {
                    cv = std::make_unique<Curve>();
                    cv->kind = Curve::Kind::projected;
                    cv->curve = kind == "projectCurve";
                    cv->surfaces = geomsOf(c);
                    if (cv->curve)
                        for (const Geometry* g : cv->surfaces)
                            if (g->kind == Geometry::Kind::extrudedCircle) {
                                if (g_esi2412)
                                    curveMessages += "projectCurve : Using curved surface " + g->name +
                                                     " to predict starting points.\n";
                                else
                                    std::cout << "projectCurveEdge : Using curved surface " << g->name
                                              << " to predict starting points.\n";
                            }
                    cv->pts = {verts[static_cast<std::size_t>(a)], verts[static_cast<std::size_t>(b)]};
                } else if (kind == "line") {
                    continue;
                } else {
                    io::refuse("blockMesh",
                               "edge type '" + kind +
                                   "' is not supported yet (arc, polyLine, spline, line, project, projectCurve)");
                }
                curves[{a, b}] = {cv.get(), false};
                curves[{b, a}] = {cv.get(), true};
                curveStore.push_back(std::move(cv));
            }
        }
        defaulted("verbose", "true");
        defaulted("checkFaceCorrespondence", "true");
        defaulted("checkBlockFaceOrientation", "true");
        // OpenFOAM 13's `verbose no` drops the progress lines.
        const bool esiLog = g_esi2412 && !of13;
        bool hasAcmi = false;  // (v2412)
        std::string esiMeshTail;
        if (!writeObj.empty() && !esiLog && !of13) io::refuse("blockMesh", writeObj + " in a v1912 case");
        const bool verbose = !(of13 || esiLog) || dict.getOrDefault<bool>("verbose", true);
        if ((of13 || esiLog) && verbose)
            std::cout << (dict.found("edges") ? "Creating block edges\n" + curveMessages
                                              : std::string("No non-linear block edges defined\n"))
                      << (dict.found("faces") ? "Creating block faces\n" : "No non-planar block faces defined\n")
                      << "Creating topology blocks\n";
        else if (!of13 && !esiLog)
            std::cout << (curveStore.empty() ? "No non-linear block edges defined\n" : "Creating block edges\n");
        else if (esiLog)
            std::cout << curveMessages;

        // Blocks.
        std::vector<Block> blocks;
        {
            Cursor c{dict.lookupStream("blocks"), 0, dictPath + "/blocks"};
            c.open();
            while (!c.closeIf()) {
                std::string shape = c.word();
                while (shape == "name") {
                    addName(namedBlocks, c.word(), static_cast<label>(blocks.size()), c.where);
                    shape = c.word();
                }
                if (shape != "hex") io::refuse("blockMesh", "block shape '" + shape + "' is not supported (hex only)");
                Block b;
                c.open();
                // The first 8 labels (OpenFOAM ignores any further ones).
                for (int k = 0; !c.closeIf(); ++k) {
                    const label v = checkVertex(readVar(c, false), c.where);
                    if (k < 8) b.v[static_cast<std::size_t>(k)] = v;
                }
                if (c.peek().isStringOrWord()) b.zone = c.word();
                c.open();
                for (int k = 0; k < 3; ++k) b.n[static_cast<std::size_t>(k)] = static_cast<int>(c.label());
                c.expect(')');
                Grading one{{1, 1, 1}};
                b.grading.fill(one);
                // blockDescriptor: an optional word (simpleGrading,
                // edgeGrading, grading, ...: any word) then a list of 1, 3 or
                // 12 expansion ratios.
                if (!c.end() && ((c.peek().isWord() && c.peek().text != "hex") || c.peek().isPunct('('))) {
                    std::string gk = "grading";
                    if (c.peek().isWord()) gk = c.word();
                    std::vector<Grading> gs;
                    c.open();
                    while (!c.closeIf()) gs.push_back(readGrading(c));
                    if (gs.size() == 1) {
                        b.grading.fill(gs[0]);
                    } else if (gs.size() == 3) {
                        for (int d = 0; d < 3; ++d)
                            for (int e = 0; e < 4; ++e)
                                b.grading[static_cast<std::size_t>(4 * d + e)] = gs[static_cast<std::size_t>(d)];
                    } else if (gs.size() == 12) {
                        for (int e = 0; e < 12; ++e)
                            b.grading[static_cast<std::size_t>(e)] = gs[static_cast<std::size_t>(e)];
                    } else if (!gs.empty()) {
                        throw std::runtime_error(c.where + ": " + gk + ": unknown definition of expansion ratios (" +
                                                 std::to_string(gs.size()) + " entries; 1, 3 or 12 expected)");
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
                std::vector<long long> l;
                while (!c.closeIf()) l.push_back(readVar(c, true));
                std::array<label, 4> f{};
                if (l.size() == 2) {
                    // (block face): the face of the block's hex model.
                    static constexpr int kHexFace[6][4] = {{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4},
                                                           {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7}};
                    if (l[0] < 0 || l[0] >= static_cast<long long>(blocks.size()))
                        throw std::runtime_error(c.where + ": block index " + std::to_string(l[0]) +
                                                 " out of range in patch " + p.name);
                    if (l[1] < 0 || l[1] >= 6)
                        throw std::runtime_error(c.where + ": block face index " + std::to_string(l[1]) +
                                                 " out of range in patch " + p.name);
                    const Block& blk = blocks[static_cast<std::size_t>(l[0])];
                    for (int k = 0; k < 4; ++k)
                        f[static_cast<std::size_t>(k)] = blk.v[static_cast<std::size_t>(kHexFace[l[1]][k])];
                } else if (l.size() == 4) {
                    for (int k = 0; k < 4; ++k)
                        f[static_cast<std::size_t>(k)] = checkVertex(l[static_cast<std::size_t>(k)], c.where);
                } else {
                    io::refuse("blockMesh", "patch " + p.name + ": faces with " + std::to_string(l.size()) +
                                                " labels are not supported (4, or block and face)");
                }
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
            if (of13)
                io::refuse("blockMesh",
                           "the deprecated 'patches' entry is not supported for OpenFOAM 13 cases yet "
                           "(use 'boundary')");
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
        std::vector<std::vector<std::array<label, 4>>> patchFaceLists;
        for (const PatchSpec& p : patches) patchFaceLists.push_back(p.faces);
        // -blockTopology: the block topology (blockMesh::topology(): the
        // vertices, one hex cell per block, the dictionary's patches and the
        // default patch) as OBJ files: its points and primitiveMesh edges,
        // and its cell centres. v2412 writes the vertices scaled, OpenFOAM
        // 13 as given.
        auto writeTopologyObj = [&](double factor) {
            for (const Block& b : blocks)
                for (int i = 0; i < 8; ++i)
                    for (int j = i + 1; j < 8; ++j)
                        if (b.v[static_cast<std::size_t>(i)] == b.v[static_cast<std::size_t>(j)])
                            io::refuse("blockMesh", writeObj + " with collapsed blocks");
            std::vector<Vec3> pts;
            for (const Vec3& v : verts) pts.push_back(static_cast<scalar>(factor) * v);
            std::vector<CellShape> cells;
            for (const Block& b : blocks) cells.push_back({CellModel::hex, std::vector<label>(b.v.begin(), b.v.end())});
            std::vector<ShapePatch> sp;
            for (const PatchSpec& p : patches) {
                ShapePatch q;
                q.name = p.name;
                q.type = p.dict.getOrDefault<std::string>("type", "patch");
                for (const auto& f : p.faces) q.faces.push_back(std::vector<label>(f.begin(), f.end()));
                sp.push_back(std::move(q));
            }
            io::MeshExtras ex;
            const PolyMesh topo = shapeMesh(pts, cells, sp, defaultName, defaultType, &ex);
            const MeshGeometry tg = computeGeometry(topo);
            std::ofstream os((fs::path(caseDir) / "blockTopology.obj").string());
            for (const Vec3& x : topo.points) os << "v " << x.x << ' ' << x.y << ' ' << x.z << '\n';
            for (const auto& e : meshEdges(topo).edges) os << "l " << e[0] + 1 << ' ' << e[1] + 1 << '\n';
            std::ofstream oc((fs::path(caseDir) / "blockCentres.obj").string());
            for (const Vec3& x : tg.cellCentres) oc << "v " << x.x << ' ' << x.y << ' ' << x.z << '\n';
        };
        if (esiLog) {
            // OpenFOAM v2412: blockMesh topology and check (blockMeshCheck.C).
            // (cyclicACMI: v2412 builds the AMI of the topology and of the
            // mesh while their polyMeshes are constructed, and logs it.)
            for (const PatchSpec& p : patches)
                if (p.dict.getOrDefault<std::string>("type", "patch") == "cyclicACMI") hasAcmi = true;
            if (hasAcmi && !mergePairs.empty())
                io::refuse("blockMesh", "cyclicACMI patches with mergePatchPairs (OpenFOAM v2412's log of them)");
            if (verbose) {
                std::cout << "\nCreating topology patches - "
                          << (dict.found("patches") ? "from patches section\n\nReading physicalType from existing "
                                                      "boundary file\n\nDefault patch type set to " +
                                                          defaultType + "\n"
                              : dict.found("boundary") ? "from boundary section\n"
                                                       : "with default boundary only!!\n")
                          << "\nCreating block mesh topology"
                          << (prescale != 1 || scale != 1 || vecPrescale || vecScale || xRotate || xTranslate
                                  ? " - scaling/transform applied later"
                                  : "")
                          << "\n";
            }
            long nInt = 0, nDef = 0;
            if (mergePasses13(blocks, verts, patchFaceLists, &nInt, &nDef) < 0)
                io::refuse("blockMesh",
                           "the block faces could not be matched point by point the way OpenFOAM "
                           "v2412 matches them");
            // polyMesh::setTopology: a patch face on a block face that an
            // earlier patch holds (an ACMI blockage behind its couple) is
            // appended to the cell, with one warning per patch.
            const TopologyMesh2412 topo = topologyMesh2412(blocks, verts, patches);
            std::cout << topo.warnings;
            if (nDef > 0) {
                const std::string from =
                    "--> FOAM Warning : \n    From Foam::polyMesh::polyMesh(const Foam::IOobject&, "
                    "Foam::pointField&&, const Foam::cellShapeList&, const Foam::faceListList&, const "
                    "Foam::wordList&, const Foam::PtrList<Foam::dictionary>&, const Foam::word&, const "
                    "Foam::word&, bool)\n    in file meshes/polyMesh/polyMeshFromShapeMesh.C at line ";
                std::cout << from << "915\n    Found " << nDef << " undefined faces in mesh; adding to default patch "
                          << defaultName << "\n";
                for (std::size_t p = 0; p < patches.size(); ++p)
                    if (patches[p].name == defaultName)
                        std::cout << from << "934\n    Reusing existing patch " << p << " for undefined faces.\n";
            }
            if (hasAcmi) {
                PolyMesh tm = topo.mesh;
                readPatchCouplings(tm, topo.dicts);
                logAllAmiCreation(tm, acmiUnscaledGeometry(tm), "blockMesh", true);
            }
            const long nBoundary = 6 * static_cast<long>(blocks.size()) - 2 * nInt + topo.nDuplicates;
            std::cout << "\nCheck topology\n";
            if (verbose)
                std::cout << "\n\tBasic statistics\n\t\tNumber of internal faces : " << nInt
                          << "\n\t\tNumber of boundary faces : " << nBoundary
                          << "\n\t\tNumber of defined boundary faces : " << nBoundary
                          << "\n\t\tNumber of undefined boundary faces : 0\n\tChecking patch -> block consistency\n\n";
        }
        if (of13) {
            std::cout << (verbose ? "Creating topology patches\n" : "") << "\nCreating block mesh topology\n";
            long nInt = 0, nDef = 0;
            mergePasses13(blocks, verts, patchFaceLists, &nInt, &nDef);
            long named = -1;
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (patches[p].name == defaultName) named = static_cast<long>(p);
            if (nDef > 0 && named >= 0)
                std::cout << "--> FOAM Warning : \n    From function Foam::polyMesh::polyMesh(const Foam::IOobject&, "
                             "Foam::pointField&&, const Foam::cellShapeList&, const Foam::faceListList&, const "
                             "Foam::wordList&, const Foam::PtrList<Foam::dictionary>&, const Foam::word&, const "
                             "Foam::word&, bool)\n    in file meshes/polyMesh/polyMeshFromShapeMesh.C at line 878\n"
                             "    Reusing existing patch "
                          << named << " for undefined faces.\n";
            if (!dict.found("defaultPatch") && (nDef > 0 || named >= 0)) {
                // The line of the dictionary's last entry's last token.
                int line = 0;
                const io::Dictionary* d = &dict;
                while (d && !d->entries().empty()) {
                    const io::Entry* e = d->entries().back();
                    if (e->isDict()) {
                        line = std::max(line, e->line());
                        d = &e->dict();
                        continue;
                    }
                    line = e->stream().empty() ? e->line() : e->stream().back().line;
                    break;
                }
                std::cout << "--> FOAM Warning : \n    From function void Foam::blockMesh::defaultPatchError(const "
                             "Foam::word&, const Foam::dictionary&) const\n    in file "
                             "blockMesh/blockMeshTopology.C at line 349\n    Reading \""
                          << fs::absolute(dictPath).lexically_normal().string() << "\" at line " << line
                          << "\n    The 'defaultPatch' type must be specified for the '" << defaultName
                          << "' patch, e.g. for snappyHexMesh\n\n    defaultPatch\n    {\n        name default; // "
                             "optional\n        type patch;\n    }\n\nor for 2D meshes\n\n    defaultPatch\n    {\n "
                             "       name frontAndBack; // optional\n        type empty;\n    }\n\n";
            }
            const long nBoundary = 6 * static_cast<long>(blocks.size()) - 2 * nInt;
            if (verbose)
                std::cout << "\nBasic statistics\n    Number of internal faces : " << nInt
                          << "\n    Number of boundary faces : " << nBoundary
                          << "\n    Number of defined boundary faces : " << nBoundary
                          << "\n    Number of undefined boundary faces : 0\n";
            std::cout << "\nChecking topology\n";
            defaulted("fastMerge", "false");
        }

        for (ProjFace& pf : projFaces)
            if (pf.blockIndex >= 0) {
                if (pf.blockIndex >= static_cast<long long>(blocks.size()))
                    throw std::runtime_error(dictPath + "/faces: block index " + std::to_string(pf.blockIndex) +
                                             " out of range");
                pf.block = &blocks[static_cast<std::size_t>(pf.blockIndex)];
            }
        // Points of every block.
        label nBlockPoints = 0, nCells = 0;
        for (Block& b : blocks) {
            createBlockPoints(b, verts, curves, projFaces);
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
        if (esiLog) {
            // (blockMesh::verbose(true) before mesh(): these always print.)
            const int passes = mergePasses13(blocks, verts, patchFaceLists);
            // checkDegenerate: a hex block with a collapsed edge (same vertex
            // at both ends) is merged by point positions.
            bool geometric = dict.getOrDefault<std::string>("mergeType", "") == "points";
            if (!geometric && !dict.found("mergeType")) {
                static const int hexEdges[12][2] = {{0, 1}, {3, 2}, {7, 6}, {4, 5}, {0, 3}, {1, 2},
                                                    {5, 6}, {4, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
                for (const Block& b : blocks)
                    for (const auto& e : hexEdges)
                        if (b.v[static_cast<std::size_t>(e[0])] == b.v[static_cast<std::size_t>(e[1])])
                            geometric = true;
                if (geometric)
                    std::cout << "\nDetected collapsed blocks - using merge points instead of merge topology\n\n";
            }
            // (The merge runs while blockMesh is built, with the
            // dictionary's verbosity.)
            if (verbose)
                std::cout << "Creating block offsets\nCreating merge list ("
                          << (geometric ? "geometric" : "topological") << " search).."
                          << std::string(static_cast<std::size_t>(std::max(passes, 0)), '.') << "\n";
            if (!writeObj.empty()) {
                if (vecScale || vecPrescale || prescale != 1 || dict.found("transform"))
                    io::refuse("blockMesh", writeObj + " with a vector scale, prescale or transform");
                writeTopologyObj(scale);
                std::cout << "\nWriting block structure in obj format: blockTopology.obj\n"
                             "Writing block centres in obj format: blockCentres.obj\n\nEnd\n\n";
                return 0;
            }
            // cleanMeshDirectory: the old polyMesh directory goes (unless
            // -noClean, or it holds blockMeshDict).
            if (!noClean && fs::exists(outDir)) {
                const std::string rel =
                    fs::absolute(outDir).lexically_normal().lexically_relative(fs::absolute(caseDir).lexically_normal())
                        .string();
                if (fs::exists(outDir / "blockMeshDict")) {
                    std::cout << "Not deleting polyMesh directory \"" << rel << "\"\n    because it contains blockMeshDict\n";
                } else {
                    std::cout << "Deleting polyMesh directory \"" << rel << "\"\n";
                    std::error_code ec;
                    fs::remove_all(outDir, ec);
                }
            }
            std::cout << "\nCreating polyMesh from blockMesh\nCreating patches\nCreating cells\nCreating points with "
                         "scale ("
                      << num(prescale * prescale3[0] * scale * scale3[0]) << ' '
                      << num(prescale * prescale3[1] * scale * scale3[1]) << ' '
                      << num(prescale * prescale3[2] * scale * scale3[2]) << ")\n";
            std::array<double, 3> st;
            for (int c = 0; c < 3; ++c) st[c] = prescale * prescale3[c] * scale * scale3[c];
            for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
                const Block& b = blocks[bi];
                auto P = [&](int i, int j, int k) { return b.points[static_cast<std::size_t>(b.pointIndex(i, j, k))]; };
                const int nx = b.n[0], ny = b.n[1], nz = b.n[2];
                std::cout << "    Block " << bi << " cell size :\n"
                          << "        i : " << num(mag(P(1, 0, 0) - P(0, 0, 0)) * st[0]) << " .. "
                          << num(mag(P(nx, 0, 0) - P(nx - 1, 0, 0)) * st[0]) << "\n"
                          << "        j : " << num(mag(P(0, 1, 0) - P(0, 0, 0)) * st[1]) << " .. "
                          << num(mag(P(0, ny, 0) - P(0, ny - 1, 0)) * st[1]) << "\n"
                          << "        k : " << num(mag(P(0, 0, 1) - P(0, 0, 0)) * st[2]) << " .. "
                          << num(mag(P(0, 0, nz) - P(0, 0, nz - 1)) * st[2]) << "\n\n";
            }
            std::vector<std::string> zn;
            for (const Block& b : blocks)
                if (!b.zone.empty() && std::find(zn.begin(), zn.end(), b.zone) == zn.end()) zn.push_back(b.zone);
            // (After the mesh's duplicate-face warnings and AMI log.)
            std::ostringstream tail;
            if (!zn.empty()) {
                tail << "Adding cell zones\n";
                for (std::size_t z = 0; z < zn.size(); ++z) tail << "    " << z << '\t' << zn[z] << "\n";
            }
            if (mergePairs.empty()) tail << "No patch pairs to merge\n";
            esiMeshTail = tail.str();
            if (!hasAcmi) {
                std::cout << esiMeshTail;
                esiMeshTail.clear();
            }
        }
        if (of13) {
            const int passes = mergePasses13(blocks, verts, patchFaceLists);
            if (passes < 0)
                io::refuse("blockMesh",
                           "the block faces could not be matched point by point the way OpenFOAM 13 "
                           "matches them");
            if (verbose)
                std::cout << "Creating block offsets\nCreating merge list "
                          << std::string(static_cast<std::size_t>(passes), '.') << "\n";
            if (!writeObj.empty()) {
                writeTopologyObj(1.0);
                std::cout << "\nDumping block structure as Lightwave obj format to \"blockTopology.obj\"\n\n"
                             "Dumping block centres as Lightwave obj format to \"blockCentres.obj\"\n\nend\n";
                return 0;
            }
            std::cout << "\nCreating polyMesh from blockMesh\n";
            if (verbose)
                std::cout << "Creating patches\nCreating cells\nCreating points with scale " << num(scale) << "\n";
            // Per block the first and last cell sizes along the lines j,k =
            // 0,1 (i), i,k = 0,1 (j) and i,j = 0,1 (k).
            for (std::size_t bi = 0; verbose && bi < blocks.size(); ++bi) {
                const Block& b = blocks[bi];
                auto P = [&](int i, int j, int k) { return b.points[static_cast<std::size_t>(b.pointIndex(i, j, k))]; };
                std::cout << "    Block " << bi << " cell size :\n";
                for (int d = 0; d < 3; ++d) {
                    std::array<std::pair<double, double>, 4> cs;
                    const int nd = b.n[static_cast<std::size_t>(d)];
                    for (int q = 0; q < 4; ++q) {
                        const int u = q % 2, v = q / 2;
                        if (d == 0)
                            cs[static_cast<std::size_t>(q)] = {mag(P(1, u, v) - P(0, u, v)),
                                                               mag(P(nd - 1, u, v) - P(nd, u, v))};
                        else if (d == 1)
                            cs[static_cast<std::size_t>(q)] = {mag(P(u, 0, v) - P(u, 1, v)),
                                                               mag(P(u, nd - 1, v) - P(u, nd, v))};
                        else
                            cs[static_cast<std::size_t>(q)] = {mag(P(u, v, 0) - P(u, v, 1)),
                                                               mag(P(u, v, nd - 1) - P(u, v, nd))};
                    }
                    const double d0 =
                        std::max(std::max(cs[0].first, cs[0].second), std::numeric_limits<double>::epsilon());
                    bool uniform = true;
                    for (const auto& c : cs)
                        uniform = uniform && std::abs(c.first - cs[0].first) / d0 < 1e-5 &&
                                  std::abs(c.second - cs[0].second) / d0 < 1e-5;
                    auto range = [&](const std::pair<double, double>& c) {
                        return c.first != c.second ? num(scale * c.first) + " .. " + num(scale * c.second)
                                                   : num(scale * c.first);
                    };
                    std::cout << "        " << "ijk"[d] << " : ";
                    if (uniform)
                        std::cout << range(cs[0]);
                    else
                        for (const auto& c : cs) std::cout << range(c) << " ";
                    std::cout << "\n";
                }
            }
            if (!dict.found("mergePatchPairs")) std::cout << "\nNo patch pairs to merge\n";
            std::vector<std::string> zn;
            for (const Block& b : blocks)
                if (!b.zone.empty() && std::find(zn.begin(), zn.end(), b.zone) == zn.end()) zn.push_back(b.zone);
            if (!zn.empty()) {
                std::cout << "\nAdding cell zones\n";
                for (std::size_t z = 0; z < zn.size(); ++z) std::cout << "    " << z << '\t' << zn[z] << "\n";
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
                    finalPoint(b.points[static_cast<std::size_t>(q)]);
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
        // (v2412: which patch holds a cell face; a later patch may hold it
        // again, with one warning per patch, printed with the mesh's AMIs.)
        // (polyMesh::setTopology appends a duplicated patch face with a
        // warning from v2006 on; v1912 stops.)
        const bool esiDup = g_esi2006 && !of13;
        std::vector<int> heldBy(esiDup ? static_cast<std::size_t>(nCells) * 6 : 0, -1);
        std::string duplicateLog;
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            const PatchSpec& p = patches[pi];
            bool warned = false;
            for (const auto& pf : p.faces) {
                const auto [bi, f] = findBlockFace(pf, dictPath + "/boundary/" + p.name);
                blockFaceCells(bi, f, [&, bi = bi, f = f](int i, int j, int k) {
                    const label c = blocks[bi].cellOffset + blocks[bi].cellIndex(i, j, k);
                    if (neighbourOf[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)] >= 0)
                        throw std::runtime_error(dictPath + ": patch " + p.name + " uses an internal face of block " +
                                                 std::to_string(bi));
                    const std::size_t cf = static_cast<std::size_t>(c) * 6 + static_cast<std::size_t>(f);
                    char& u = used[cf];
                    if (u && esiDup && heldBy[cf] >= 0 && heldBy[cf] != static_cast<int>(pi)) {
                        if (!warned)
                            duplicateLog += duplicateFaceWarning2412(
                                faces[static_cast<std::size_t>(c)][static_cast<std::size_t>(f)], c,
                                static_cast<label>(patchCellFaces[pi].size()), pi, p.name);
                        warned = true;
                    } else if (u) {
                        throw std::runtime_error(dictPath + ": patch " + p.name + " uses a face of block " +
                                                 std::to_string(bi) + " that already belongs to a patch");
                    } else if (esiDup) {
                        heldBy[cf] = static_cast<int>(pi);
                    }
                    u = 1;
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
            io::Dictionary pd = patches[pi].dict;
            if (of13) pd.remove("faces");  // (OpenFOAM 13 drops the faces of generic patches)
            if (!of13 && (op.type == "cyclicAMI" || op.type == "cyclicACMI") && pd.found("coupleGroup") &&
                !pd.found("neighbourPatch")) {
                // cyclicAMIPolyPatch::neighbPatchName: the other patch of
                // the coupleGroup patch group (which must hold two).
                const std::string group = pd.get<std::string>("coupleGroup");
                std::vector<std::string> members;
                for (const PatchSpec& q : patches) {
                    std::vector<std::string> g;
                    if (const io::Entry* e = q.dict.findEntry("inGroups", false, false))
                        for (const io::Token& t : e->stream())
                            if (t.isWord()) g.push_back(t.text);
                    if (std::find(g.begin(), g.end(), group) != g.end()) members.push_back(q.name);
                }
                if (members.size() != 2 || std::find(members.begin(), members.end(), op.name) == members.end())
                    io::refuse("blockMesh", "patch " + op.name + ": coupleGroup " + group +
                                                " not on exactly two patches (with this one)");
                pd.setText("neighbourPatch", members[0] == op.name ? members[1] : members[0]);
            }
            extras.patches.push_back(
                patchEntry(patches[pi].name, pd, "blockMesh", overset, region.empty() ? "region0" : region));
        }
        mesh.patches = outPatches;
        if (esiLog && hasAcmi) {
            std::cout << duplicateLog;
            PolyMesh am = mesh;
            am.nCells = nCells;
            std::vector<const io::Dictionary*> dicts;
            for (const auto& info : extras.patches) dicts.push_back(&info.dict);
            readPatchCouplings(am, dicts);
            logAllAmiCreation(am, acmiUnscaledGeometry(am), "blockMesh", true);
            std::cout << esiMeshTail;
        } else if (!duplicateLog.empty()) {
            std::cout << duplicateLog;
        }

        // Cyclic patches: their neighbour halves are ordered to match the
        // owner halves, as OpenFOAM's topology change does.
        bool ordered = false;
        for (const Patch& p : mesh.patches) ordered = ordered || isOrderedCyclicType(p.type);
        if (ordered && of13) {
            extras.topoChangeNote = true;
            // OpenFOAM 13: each cyclic pair's transform from the patch
            // geometry (calcGeometry, before the reordering), then the
            // owner walked and the neighbour matched to the owner's seeds.
            std::cout << "\nDetected cyclic patches; ordering boundary faces\n";
            auto faceList = [&](const Patch& pp) {
                FaceVerts fv;
                for (label k = 0; k < pp.size; ++k) {
                    const label f = pp.start + k;
                    fv.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                }
                return fv;
            };
            std::vector<label> perm(static_cast<std::size_t>(mesh.nFaces()));
            std::iota(perm.begin(), perm.end(), 0);
            std::vector<label> rotateBy(static_cast<std::size_t>(mesh.nFaces()), 0);
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const std::string& t = mesh.patches[p].type;
                if (!isOrderedCyclicType(t)) continue;
                if (t != "cyclic")
                    io::refuse("blockMesh", "patch " + mesh.patches[p].name + ": " + t +
                                                " patches of OpenFOAM 13 cases are not supported yet");
                const std::string nbrName = patches[p].dict.getOrDefault<std::string>("neighbourPatch", "");
                std::size_t q = 0;
                while (q < mesh.patches.size() && mesh.patches[q].name != nbrName) ++q;
                if (q == mesh.patches.size())
                    throw std::runtime_error("cyclic patch " + mesh.patches[p].name + ": neighbourPatch '" + nbrName +
                                             "' not found");
                if (q < p) continue;
                const Patch& po = mesh.patches[p];
                const Patch& pn = mesh.patches[q];
                if (po.size != pn.size)
                    throw std::runtime_error("cyclic patches " + po.name + " and " + pn.name +
                                             " have different numbers of faces");
                const FaceVerts fo = faceList(po), fn = faceList(pn);
                // The transforms come from the block topology: the patch
                // faces as given, on the unscaled vertices; then scaled,
                // written at 16 digits and read back as the patch
                // dictionaries of the mesh.
                auto topoGeometry = [&](const PatchSpec& ps, std::vector<Vec3>& c, std::vector<Vec3>& a) {
                    for (const auto& f4 : ps.faces) {
                        // (The block's own face: OpenFOAM keeps the cell's face.)
                        const auto [bi, bf] = findBlockFace(f4, dictPath + "/boundary/" + ps.name);
                        std::vector<label> f;
                        for (int k = 0; k < 4; ++k) f.push_back(blocks[bi].v[static_cast<std::size_t>(kFace[bf][k])]);
                        c.push_back(faceCentre13(verts, f));
                        a.push_back(faceArea13(verts, f));
                    }
                };
                std::vector<Vec3> co, ao, cn, an;
                topoGeometry(patches[p], co, ao);
                topoGeometry(patches[q], cn, an);
                const double tolO = patches[p].dict.getOrDefault<double>("matchTolerance", 1e-4);
                const double tolN = patches[q].dict.getOrDefault<double>("matchTolerance", 1e-4);
                const CyclicTransform13 selfO = CyclicTransform13::fromDict(patches[p].dict, false);
                const CyclicTransform13 selfN = CyclicTransform13::fromDict(patches[q].dict, false);
                const CyclicTransform13 tO = calcTransform13(po.name, co, ao, selfO, pn.name, cn, an, selfN, tolO);
                const CyclicTransform13 tN = calcTransform13(pn.name, cn, an, selfN, po.name, co, ao, tO, tolN);
                auto roundTrip = [&](const CyclicTransform13& t) {
                    io::Dictionary d;
                    t.scaled(scale).write(d);
                    return CyclicTransform13::fromDict(io::parseDictionary(d.toString(), dictPath), false);
                };
                const CyclicTransform13 wO = roundTrip(tO), wN = roundTrip(tN);
                std::vector<label> om, op, nm, np;
                if (po.size > 0) order13(mesh.points, fo, fn, om, op, nm, np, &wN);
                for (label k = 0; k < po.size; ++k) {
                    const std::size_t K = static_cast<std::size_t>(k);
                    perm[static_cast<std::size_t>(po.start + k)] = po.start + om[K];
                    rotateBy[static_cast<std::size_t>(po.start + om[K])] = op[K];
                    perm[static_cast<std::size_t>(pn.start + k)] = pn.start + nm[K];
                    rotateBy[static_cast<std::size_t>(pn.start + nm[K])] = np[K];
                }
                // The written entries: groups, matchTolerance, neighbourPatch, transform.
                for (std::size_t r : {p, q}) {
                    const io::Dictionary& old = extras.patches[r].dict;
                    io::Dictionary d;
                    if (const io::Entry* e = old.findEntry("inGroups", false, false)) d.set("inGroups", e->stream());
                    if (const io::Entry* e = old.findEntry("matchTolerance", false, false))
                        d.set("matchTolerance", e->stream());
                    if (const io::Entry* e = old.findEntry("neighbourPatch", false, false))
                        d.set("neighbourPatch", e->stream());
                    (r == p ? wO : wN).write(d);
                    extras.patches[r].dict = std::move(d);
                }
            }
            // New face f takes old face perm-inverse(f), rotated.
            std::vector<label> oldOf(static_cast<std::size_t>(mesh.nFaces()));
            for (label f = 0; f < mesh.nFaces(); ++f)
                oldOf[static_cast<std::size_t>(perm[static_cast<std::size_t>(f)])] = f;
            PolyMesh re = mesh;
            re.faceVertices.resize(
                static_cast<std::size_t>(mesh.faceOffsets[static_cast<std::size_t>(mesh.nInternalFaces())]));
            re.faceOffsets.resize(static_cast<std::size_t>(mesh.nInternalFaces()) + 1);
            re.owner.resize(static_cast<std::size_t>(mesh.nInternalFaces()));
            for (label nf = mesh.nInternalFaces(); nf < mesh.nFaces(); ++nf) {
                const label f = oldOf[static_cast<std::size_t>(nf)];
                const label n = mesh.faceSize(f);
                const label r = rotateBy[static_cast<std::size_t>(nf)];
                for (label k = 0; k < n; ++k) re.faceVertices.push_back(mesh.face(f)[(k + r) % n]);
                re.faceOffsets.push_back(static_cast<label>(re.faceVertices.size()));
                re.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            }
            mesh = std::move(re);
        } else if (ordered) {
            std::cout << (g_esi2412 ? "\n" : "") << "Detected cyclic patches; ordering boundary faces\n";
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
        if (!mergePairs.empty() && of13) {
            mergePatchPairsFoundation(mesh, extras, mergePairs);
            ordered = true;
        } else if (!mergePairs.empty()) {
            if (!g_esi2212) std::cout << "Creating merge patch pairs\n\n";
            mergePatchPairs(mesh, extras, mergePairs, wo.binary);
            ordered = true;  // the topology change writes every zone file
        } else if (!of13 && !g_esi2212) {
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

        if (!of13 && !noClean) {
            std::error_code ec;
            for (const char* f :
                 {"points", "faces", "owner", "neighbour", "boundary", "cellZones", "faceZones", "pointZones", "sets"})
                for (const std::string& suffix : {std::string(), std::string(".gz")})
                    fs::remove_all(outDir / (std::string(f) + suffix), ec);
        }
        if (of13)
            std::cout << "\nWriting polyMesh\n";
        else
            std::cout << (g_esi2412 ? "\n" : "") << "Writing polyMesh with " << extras.cellZones.size()
                      << " cellZones\n";
        const std::string location = (fs::path("constant") / regionPath / "polyMesh").string();
        // OpenFOAM's blockMesh raises the precision to at least 10 digits
        // (IOstream::minPrecision(10), v2406+).
        io::WriteOptions mwo = wo;
        if (g_esi2406) mwo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        // OpenFOAM 14 builds the patches with the mesh's length unit
        // (units::setLength(scaleFactor)): their lengths, a mapped patch's
        // offset or distance and a cyclic's rotation centre or separation,
        // are written scaled like the points.
        if (io::foundationVersion() >= 14 && scale != 1)
            for (auto& pe : extras.patches)
                for (const char* k : {"offset", "distance", "rotationCentre", "separation", "separationVector"})
                    if (const io::Entry* e = pe.dict.findEntry(k, false, false); e && !e->isDict()) {
                        io::TokenList t = e->stream();
                        for (io::Token& v : t)
                            if (v.isScalar() || v.isLabel())
                                v = io::Token::makeScalar(
                                    (v.isScalar() ? v.scalarValue : static_cast<double>(v.labelValue)) * scale);
                        pe.dict.set(k, std::move(t));
                    }
        // OpenFOAM's blockMesh stops building the mesh on a symmetryPlane
        // patch that is not planar (nothing is written).
        // (The area-weighted normal is v2412's: earlier releases average unit normals.)
        mesh.checkSymmetryPlanes(!io::foundationDialect() && io::esiSince(2412));
        io::writePolyMesh(mesh, outDir.string(), mwo, &extras, location);
        if (ordered && !of13) {
            // The topology change writes every zone file.
            if (extras.cellZones.empty())
                io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (extras.faceZones.empty())
                io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (extras.pointZones.empty())
                io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        }
        std::cout << "----------------\nMesh Information\n----------------\n";
        if (of13 || g_esi2412) {
            Vec3 lo = mesh.points.empty() ? Vec3{} : mesh.points[0], hi = lo;
            for (const Vec3& q : mesh.points) {
                lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
            }
            auto bnum = [&](double v) {
                std::ostringstream o;
                o.precision(prec);
                o << v;
                return o.str();
            };
            std::cout << "  boundingBox: (" << bnum(lo.x) << " " << bnum(lo.y) << " " << bnum(lo.z) << ") ("
                      << bnum(hi.x) << " " << bnum(hi.y) << " " << bnum(hi.z) << ")\n";
        }
        std::cout << "  nPoints: " << mesh.nPoints() << "\n  nCells: " << mesh.nCells << "\n  nFaces: " << mesh.nFaces()
                  << "\n  nInternalFaces: " << mesh.nInternalFaces() << "\n";
        if (g_esi2412 && !extras.cellZones.empty()) {
            std::cout << "----------------\nCell Zones\n----------------\n";
            for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
                std::cout << "  zone " << z << " (size: " << extras.cellZones[z].labels.size()
                          << ") name: " << extras.cellZones[z].name << "\n";
        }
        if (g_esi2412 && !extras.faceZones.empty()) {
            std::cout << "----------------\nFace Zones\n----------------\n";
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
                std::cout << "  zone " << z << " (size: " << extras.faceZones[z].labels.size()
                          << ") name: " << extras.faceZones[z].name << "\n";
        }
        if (g_esi2412 && !extras.pointZones.empty()) {
            std::cout << "----------------\nPoint Zones\n----------------\n";
            for (std::size_t z = 0; z < extras.pointZones.size(); ++z)
                std::cout << "  zone " << z << " (size: " << extras.pointZones[z].labels.size()
                          << ") name: " << extras.pointZones[z].name << "\n";
        }
        std::cout << "----------------\nPatches\n----------------\n";
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            std::cout << "  patch " << p << " (start: " << mesh.patches[p].start << " size: " << mesh.patches[p].size
                      << ") name: " << mesh.patches[p].name << "\n";
        std::cout << (of13 || g_esi2412 ? "\nEnd\n\n" : "\nEnd\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela blockMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
