// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/boundary_data.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>

#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/lagrangian/random13.hpp"

namespace vela::fv::boundary_data {

namespace {

constexpr double kGreat = 1e15;  // OpenFOAM's GREAT (double)
constexpr double kRootVSmall = 1e-150;

P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
P3 add(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
P3 scale(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
P3 cross(const P3& a, const P3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const P3& a) { return std::sqrt(dot(a, a)); }
// Division by the magnitude, as OpenFOAM's vector operator/ (not a multiply
// by the reciprocal: the last bit decides ties on regular sample grids).
P3 divide(const P3& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
P3 normalised(const P3& a) {
    const double m = mag(a);
    return m < kRootVSmall ? P3{0, 0, 0} : divide(a, m);
}

// coordSystem::cartesian(origin, normal, e1) of calcCoordinateSystem, as
// local axes (columns of OpenFOAM's rotation tensor).
struct Frame {
    P3 origin{}, e1{}, e2{}, e3{};
    P3 local(const P3& p) const {
        const P3 d = sub(p, origin);
        return {dot(e1, d), dot(e2, d), dot(e3, d)};
    }
};

Frame referenceFrame(const std::vector<P3>& pts) {
    if (pts.size() < 3)
        throw std::runtime_error("Only " + std::to_string(pts.size()) +
                                 " sample points provided. Need at least three non-colinear points to be able to "
                                 "interpolate.");
    const P3& p0 = pts[0];
    // v1912 compares distances, v2412 squared distances: they differ only
    // where two candidates tie to the last bit (corners of a regular grid).
    const bool squared = io::v2412Dialect();
    const auto measure = [&](const P3& d) { return squared ? dot(d, d) : mag(d); };
    P3 e1{};
    std::size_t index1 = 0;
    bool found1 = false;
    double maxDist = kRootVSmall;
    for (std::size_t i = 1; i < pts.size(); ++i) {
        const P3 d = sub(pts[i], p0);
        const double m = measure(d);
        if (m > maxDist) {
            e1 = divide(d, mag(d));
            index1 = i;
            maxDist = m;
            found1 = true;
        }
    }
    if (!found1) throw std::runtime_error("Cannot find any sample point that is different from the first point");
    std::size_t index2 = 0;
    bool found2 = false;
    maxDist = kRootVSmall;
    for (std::size_t i = 1; i < pts.size(); ++i) {
        if (i == index1) continue;
        P3 e2 = sub(pts[i], p0);
        e2 = sub(e2, scale(dot(e2, e1), e1));
        const double m = measure(e2);
        if (m > maxDist) {
            index2 = i;
            maxDist = m;
            found2 = true;
        }
    }
    if (!found2)
        throw std::runtime_error(
            "Cannot find sample points that define a plane with a valid normal. Are all the points on a single line?");
    const P3 n = normalised(cross(e1, sub(pts[index2], p0)));
    // coordinateRotations::axes(n, e1, E3_E1).
    const P3 ax1 = divide(n, mag(n));
    P3 ax2 = sub(e1, scale(dot(ax1, e1), ax1));
    ax2 = divide(ax2, mag(ax2));
    Frame f;
    f.origin = p0;
    f.e1 = ax2;
    f.e2 = cross(ax1, ax2);
    f.e3 = ax1;
    return f;
}

// triangle::nearestPointClassify (Ericson's closest point on a triangle).
enum class Near { none, point, edge };
struct Hit {
    bool hit = false;
    P3 pt{};
    double dist = 0;
    Near type = Near::none;
    int label = -1;
};

Hit nearestPointClassify(const P3& a, const P3& b, const P3& c, const P3& p) {
    const auto res = [&](bool hit, const P3& q, Near t, int l) {
        Hit h;
        h.hit = hit;
        h.pt = q;
        h.dist = mag(sub(q, p));
        h.type = t;
        h.label = l;
        return h;
    };
    const P3 ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return res(false, a, Near::point, 0);
    const P3 bp = sub(p, b);
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return res(false, b, Near::point, 1);
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        if ((d1 - d3) < kRootVSmall) return res(false, a, Near::point, 0);
        const double v = d1 / (d1 - d3);
        return res(false, add(a, scale(v, ab)), Near::edge, 0);
    }
    const P3 cp = sub(p, c);
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return res(false, c, Near::point, 2);
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        if ((d2 - d6) < kRootVSmall) return res(false, a, Near::point, 0);
        const double w = d2 / (d2 - d6);
        return res(false, add(a, scale(w, ac)), Near::edge, 2);
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        if (((d4 - d3) + (d5 - d6)) < kRootVSmall) return res(false, b, Near::point, 1);
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return res(false, add(b, scale(w, sub(c, b))), Near::edge, 1);
    }
    if ((va + vb + vc) < kRootVSmall) {
        const P3 centre = scale(1.0 / 3.0, add(add(a, b), c));
        return res(true, centre, Near::none, -1);
    }
    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom, w = vc * denom;
    return res(true, add(add(a, scale(v, ab)), scale(w, ac)), Near::none, -1);
}

// triSurfaceTools::calcInterpolationWeights(tri, p, weights).
std::array<double, 3> barycentric(const P3& a, const P3& b, const P3& c, const P3& p) {
    const P3 edge[3] = {sub(c, b), sub(a, c), sub(b, a)};
    const P3 faceNormal = cross(edge[1], edge[2]);
    P3 normal[3];
    for (int i = 0; i < 3; ++i) normal[i] = normalised(cross(faceNormal, edge[i]));
    constexpr double vsmall = 1e-300;
    return {dot(sub(p, b), normal[0]) / std::max(vsmall, dot(normal[0], edge[1])),
            dot(sub(p, c), normal[1]) / std::max(vsmall, dot(normal[1], edge[2])),
            dot(sub(p, a), normal[2]) / std::max(vsmall, dot(normal[2], edge[0]))};
}

std::size_t skipHeader(const io::TokenList& toks) {
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isWord("FoamFile")) {
        int depth = 0;
        for (++i; i < toks.size(); ++i) {
            if (toks[i].isPunct('{')) ++depth;
            if (toks[i].isPunct('}') && --depth == 0) return i + 1;
        }
    }
    return i;
}

}  // namespace

std::vector<double> readList(const std::string& path, int nc, std::vector<double>* trailing) {
    std::string text = io::readFileContents(path);
    {
        // A binary file (the surfaces function object's boundaryData writer
        // with writeFormat binary): a sized block of raw values.
        io::Lexer lx(text, path);
        io::FileHeader header;
        if (io::readHeader(lx, header) && lx.format().binary) return lx.readScalarList(nc);
    }
    const io::TokenList toks = io::tokenize(text, path);
    std::vector<double> v;
    int depth = 0;
    bool done = false;
    for (std::size_t i = skipHeader(toks); i < toks.size(); ++i) {
        const io::Token& t = toks[i];
        if (done) {
            if (trailing && t.isNumber()) trailing->push_back(t.number());
            continue;
        }
        if (t.isPunct('(')) {
            ++depth;
            continue;
        }
        if (t.isPunct(')')) {
            if (--depth == 0) done = true;
            continue;
        }
        if (depth > 0 && t.isNumber()) v.push_back(t.number());  // before the list: its size
    }
    if (!done || v.size() % static_cast<std::size_t>(nc) != 0) throw std::runtime_error(path + ": malformed list");
    return v;
}

std::vector<P3> readPoints(const std::string& path) {
    const std::vector<double> v = readList(path, 3);
    std::vector<P3> p(v.size() / 3);
    for (std::size_t j = 0; j < p.size(); ++j) p[j] = {v[3 * j], v[3 * j + 1], v[3 * j + 2]};
    return p;
}

std::vector<label> nearestPoints(const std::vector<P3>& dest, const std::vector<P3>& src) {
    const std::size_t ns = src.size();
    P3 o{0, 0, 0};
    for (const P3& q : src) o = add(o, q);
    o = P3{o[0] / double(ns), o[1] / double(ns), o[2] / double(ns)};
    std::vector<double> m1(ns);
    for (std::size_t j = 0; j < ns; ++j) {
        const P3 dd = sub(src[j], o);
        m1[j] = dot(dd, dd);
    }
    std::vector<std::size_t> order(ns);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return m1[a] < m1[b]; });
    std::vector<label> nearest(dest.size(), -1);
    for (std::size_t i = 0; i < dest.size(); ++i) {
        double best = 1e300;
        for (std::size_t j : order) {
            const P3 dd = sub(dest[i], src[j]);
            const double ds = dot(dd, dd);
            if (ds < best) {
                best = ds;
                nearest[i] = static_cast<label>(j);
            }
        }
    }
    return nearest;
}

// ------------------------------------------------------------- Delaunay

std::vector<std::array<label, 3>> delaunay2D(const std::vector<std::array<double, 2>>& pts) {
    using V2 = std::array<double, 2>;
    const std::size_t n = pts.size();
    if (n < 3) throw std::runtime_error("Delaunay triangulation needs at least three points");
    const auto orient = [&](label a, label b, label c) {
        const V2 &A = pts[std::size_t(a)], &B = pts[std::size_t(b)], &C = pts[std::size_t(c)];
        return (B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0]);
    };
    // Side of point u from the directed line a->b, with OpenFOAM's
    // relative tolerance 1e-7 (its triangulator treats points within it
    // as on the line): +1 right, -1 left, 0 on the line.
    const auto side = [&](label u, label a, label b) {
        const V2 &U = pts[std::size_t(u)], &A = pts[std::size_t(a)], &B = pts[std::size_t(b)];
        const double dx = B[0] - A[0], dy = B[1] - A[1], ux = U[0] - A[0], uy = U[1] - A[1];
        const double t = dy * ux - dx * uy;
        const double tol = 1e-7 * std::max({std::abs(dx), std::abs(dy), std::abs(ux), std::abs(uy)});
        return t > tol ? 1 : (t < -tol ? -1 : 0);
    };
    // Lawson's swap test for the quadrilateral p, a, c, b (diagonal a-b
    // now): 1 if the diagonal p-c is the Delaunay one, -1 if a-b is, 0 if
    // neither is by more than OpenFOAM's tolerance (100 machine epsilon,
    // relative): compares the angles at p and at c through their cosines
    // and the sine of their sum.
    const auto swapDiagonal = [&](label p, label a, label c, label b) {
        const V2 &P = pts[std::size_t(p)], &A = pts[std::size_t(a)], &C = pts[std::size_t(c)], &B = pts[std::size_t(b)];
        const double eps = 100.0 * std::numeric_limits<double>::epsilon();
        const double pax = A[0] - P[0], pay = A[1] - P[1], pbx = B[0] - P[0], pby = B[1] - P[1];
        const double cax = A[0] - C[0], cay = A[1] - C[1], cbx = B[0] - C[0], cby = B[1] - C[1];
        double tp = eps * std::max({std::abs(pax), std::abs(pay), std::abs(pbx), std::abs(pby)});
        const double tc = eps * std::max({std::abs(cax), std::abs(cay), std::abs(cbx), std::abs(cby)});
        const double cosP = pax * pbx + pay * pby, cosC = cax * cbx + cay * cby;
        if (cosP > tp && cosC > tc) return -1;   // both angles acute
        if (cosP < -tp && cosC < -tc) return 1;  // both obtuse
        tp = std::max(tp, tc);
        const double sinSum = (pax * pby - pbx * pay) * cosC + (cbx * cay - cax * cby) * cosP;
        return sinSum > tp ? -1 : (sinSum < -tp ? 1 : 0);
    };

    std::vector<label> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](label a, label b) {
        const V2 &A = pts[std::size_t(a)], &B = pts[std::size_t(b)];
        return A[0] < B[0] || (A[0] == B[0] && A[1] < B[1]);
    });
    for (std::size_t i = 1; i < n; ++i)
        if (pts[std::size_t(order[i])] == pts[std::size_t(order[i - 1])])
            throw std::runtime_error("Delaunay triangulation: coincident points " + std::to_string(order[i - 1]) +
                                     " and " + std::to_string(order[i]));

    // Triangles live in slots that keep their place when a flip rewrites
    // them, so the list comes out in the order OpenFOAM's triangulator
    // (geompack dtris2) leaves it, with its vertex order: OpenFOAM takes
    // the first triangle that holds a sample point, and on a regular grid
    // a point can sit on several.
    std::vector<std::array<label, 3>> tris;
    std::unordered_map<std::uint64_t, label> edgeTri;  // directed edge -> triangle
    const auto key = [](label a, label b) {
        return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint64_t(std::uint32_t(b));
    };
    const auto link = [&](label t) {
        const auto& v = tris[std::size_t(t)];
        for (int k = 0; k < 3; ++k) edgeTri[key(v[std::size_t(k)], v[std::size_t((k + 1) % 3)])] = t;
    };
    const auto unlink = [&](label t) {
        const auto& v = tris[std::size_t(t)];
        for (int k = 0; k < 3; ++k) {
            auto it = edgeTri.find(key(v[std::size_t(k)], v[std::size_t((k + 1) % 3)]));
            if (it != edgeTri.end() && it->second == t) edgeTri.erase(it);
        }
    };
    const auto addTri = [&](label a, label b, label c) {
        const auto t = static_cast<label>(tris.size());
        tris.push_back({a, b, c});
        link(t);
        return t;
    };
    const auto interior = [&](label a, label b) { return edgeTri.count(key(b, a)) > 0; };
    // Lawson flips around the inserted point p, last pushed triangle first.
    // Triangle t holds p; its edge a->b faces p and borders u = (b, a, c).
    // A flip rewrites t as (a, c, p) and u as (b, p, c) in place, then
    // queues u if its edge c->b is interior and t if its edge a->c is.
    std::vector<label> stack;
    const auto legalize = [&](label p) {
        while (!stack.empty()) {
            const label t = stack.back();
            stack.pop_back();
            auto& tv = tris[std::size_t(t)];
            std::size_t e = 0;  // edge e (tv[e] -> tv[e + 1]) faces p
            while (tv[(e + 2) % 3] != p) ++e;
            const label a = tv[e], b = tv[(e + 1) % 3];
            const auto it = edgeTri.find(key(b, a));
            if (it == edgeTri.end()) continue;
            const label u = it->second;
            auto& uv = tris[std::size_t(u)];
            std::size_t f = 0;  // uv[f] == b, uv[f + 1] == a
            while (uv[f] != b) ++f;
            const label c = uv[(f + 2) % 3];
            if (swapDiagonal(p, a, c, b) != 1) continue;
            unlink(t);
            unlink(u);
            tv[(e + 1) % 3] = c;
            uv[(f + 1) % 3] = p;
            link(t);
            link(u);
            if (interior(c, b)) stack.push_back(u);
            if (interior(a, c)) stack.push_back(t);
        }
    };

    // Seed: the leading collinear run and the first point off its line.
    std::size_t k = 2;
    while (k < n && side(order[k], order[0], order[1]) == 0) ++k;
    if (k == n) throw std::runtime_error("Delaunay triangulation: all points are on one line");
    const label apex = order[k];
    std::vector<label> hull;  // counter-clockwise
    if (side(apex, order[0], order[1]) < 0) {
        for (std::size_t i = 0; i + 1 < k; ++i) addTri(order[i], order[i + 1], apex);
        for (std::size_t i = 0; i < k; ++i) hull.push_back(order[i]);
        hull.push_back(apex);
    } else {
        for (std::size_t i = 0; i + 1 < k; ++i) addTri(order[i + 1], order[i], apex);
        hull.push_back(order[0]);
        hull.push_back(apex);
        for (std::size_t i = k - 1; i >= 1; --i) hull.push_back(order[i]);
    }
    // The hull edge that ends at the last inserted point: hull[prev - 1]
    // -> hull[prev] (the apex after seeding).
    std::size_t prev = std::size_t(std::find(hull.begin(), hull.end(), apex) - hull.begin());
    for (std::size_t s = k + 1; s < n; ++s) {
        const label p = order[s];
        const std::size_t h = hull.size();
        const auto visible = [&](std::size_t i) { return side(p, hull[i % h], hull[(i + 1) % h]) > 0; };
        // OpenFOAM's triangulator (geompack dtris2/vbedg) starts from the
        // edge into the last inserted point. If p sees it, the visible run
        // grows both ways from there; if not, the next edge is taken as
        // visible without a test (so points that lie on the extension of a
        // hull edge within the tolerance still go in) and the run grows
        // forward only.
        std::size_t first = (prev + h - 1) % h, count = 1;
        if (visible(first)) {
            while (count < h && visible(first + count)) ++count;
            while (count < h && visible(first + h - 1)) {
                first = (first + h - 1) % h;
                ++count;
            }
        } else {
            first = prev % h;
            while (count < h && visible(first + count)) ++count;
        }
        for (std::size_t c = 0; c < count; ++c) {
            const label a = hull[(first + c) % h], b = hull[(first + c + 1) % h];
            stack.push_back(addTri(b, a, p));
        }
        legalize(p);
        // Hull: hull[first], p, hull[first + count], ... (vertices strictly
        // between are now interior).
        std::vector<label> nh;
        nh.reserve(h + 1);
        nh.push_back(hull[first]);
        nh.push_back(p);
        for (std::size_t i = first + count; i < first + h; ++i) nh.push_back(hull[i % h]);
        hull.swap(nh);
        prev = 1;
    }

    return tris;
}

// --------------------------------------------------- planar interpolation

PlanarInterpolation::PlanarInterpolation(const std::vector<P3>& src, const std::vector<P3>& dest, double perturb,
                                         bool nearestOnly)
    : nSource_(src.size()), stencil_(dest.size()) {
    if (nearestOnly) {
        const std::vector<label> nn = nearestPoints(dest, src);
        for (std::size_t i = 0; i < dest.size(); ++i) stencil_[i].v = {nn[i], -1, -1};
        return;
    }
    const Frame f = referenceFrame(src);
    std::vector<P3> local(src.size());
    for (std::size_t i = 0; i < src.size(); ++i) local[i] = f.local(src[i]);
    P3 lo = local[0], hi = local[0];
    for (const P3& q : local)
        for (int c = 0; c < 3; ++c) {
            lo[std::size_t(c)] = std::min(lo[std::size_t(c)], q[std::size_t(c)]);
            hi[std::size_t(c)] = std::max(hi[std::size_t(c)], q[std::size_t(c)]);
        }
    const P3 mid = scale(0.5, add(lo, hi));
    // Ties on regular sample grids are broken by a reproducible jitter.
    // (OpenFOAM 13 draws them from its randomGenerator(123456).)
    lagrangian::CloudRandom rnd(123456);
    lagrangian::Random13 rnd13(123456);
    const bool of13 = io::foundationDialect();
    for (P3& q : local) {
        P3 pos = lo;
        for (int c = 0; c < 3; ++c)
            pos[std::size_t(c)] +=
                (of13 ? rnd13.scalar01() : rnd.sample01()) * (hi[std::size_t(c)] - lo[std::size_t(c)]);
        q = add(q, scale(perturb, sub(pos, mid)));
    }
    std::vector<std::array<double, 2>> pts2(local.size());
    for (std::size_t i = 0; i < local.size(); ++i) pts2[i] = {local[i][0], local[i][1]};
    const std::vector<std::array<label, 3>> tris = delaunay2D(pts2);
    const auto pt = [&](label v) { return P3{pts2[std::size_t(v)][0], pts2[std::size_t(v)][1], 0.0}; };

    for (std::size_t i = 0; i < dest.size(); ++i) {
        const P3 x = f.local(dest[i]);
        Stencil& st = stencil_[i];
        double minDistance = kGreat;
        for (const auto& t : tris) {
            const P3 a = pt(t[0]), b = pt(t[1]), c = pt(t[2]);
            const Hit h = nearestPointClassify(a, b, c, x);
            if (h.hit) {
                st.v = t;
                st.w = barycentric(a, b, c, h.pt);
                break;
            }
            if (h.dist < minDistance) {
                minDistance = h.dist;
                if (h.type == Near::point) {
                    st.v = {t[std::size_t(h.label)], -1, -1};
                    st.w = {1, -kGreat, -kGreat};
                } else if (h.type == Near::edge) {
                    const label v0 = t[std::size_t(h.label)], v1 = t[std::size_t((h.label + 1) % 3)];
                    const P3 p0 = pt(v0), p1 = pt(v1);
                    const double s = std::min(1.0, std::max(0.0, mag(sub(h.pt, p0)) / mag(sub(p1, p0))));
                    st.v = {v0, v1, -1};
                    st.w = {1 - s, s, -kGreat};
                } else {
                    st.v = t;
                    st.w = barycentric(a, b, c, h.pt);
                }
            }
        }
    }
}

std::vector<double> PlanarInterpolation::interpolate(const std::vector<double>& srcValues, int nc) const {
    const auto snc = static_cast<std::size_t>(nc);
    if (srcValues.size() != nSource_ * snc)
        throw std::runtime_error("Number of source points = " + std::to_string(nSource_) +
                                 " number of values = " + std::to_string(srcValues.size() / snc));
    std::vector<double> out(stencil_.size() * snc);
    for (std::size_t i = 0; i < stencil_.size(); ++i) {
        const Stencil& s = stencil_[i];
        for (std::size_t c = 0; c < snc; ++c) {
            const auto val = [&](int k) { return srcValues[std::size_t(s.v[std::size_t(k)]) * snc + c]; };
            double v;
            if (s.v[2] == -1) {
                v = s.v[1] == -1 ? val(0) : s.w[0] * val(0) + s.w[1] * val(1);
            } else {
                v = s.w[0] * val(0) + s.w[1] * val(1) + s.w[2] * val(2);
            }
            out[i * snc + c] = v;
        }
    }
    return out;
}

}  // namespace vela::fv::boundary_data
