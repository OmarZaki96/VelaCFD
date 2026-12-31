// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/coupling.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "ncc/stitcher.hpp"
#include "vela/core/case_local.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"

namespace vela {

namespace {

constexpr scalar pi = 3.14159265358979323846;

Tensor identity() { return Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1); }

scalar maxDiff(const Tensor& a, const Tensor& b) {
    scalar m = 0;
    for (int k = 0; k < 9; ++k) m = std::max(m, std::abs(a[k] - b[k]));
    return m;
}

// Tensor whose rows are a, b, c (OpenFOAM tensor(vector, vector, vector)).
Tensor rows(const Vec3& a, const Vec3& b, const Vec3& c) { return Tensor(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z); }

Tensor mul(const Tensor& A, const Tensor& B) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += A[3 * i + k] * B[3 * k + j];
            r[3 * i + j] = s;
        }
    return r;
}

Vec3 normalised(const Vec3& v) {
    const scalar m = mag(v);
    return m > 0 ? v / m : v;
}

// (Cf - centre) ^ axis of the patch face furthest from the axis (OpenFOAM
// cyclicPolyPatch::findFaceMaxRadius).
Vec3 faceNormalMaxRadius(const MeshGeometry& g, const Patch& p, const Vec3& centre, const Vec3& axis) {
    Vec3 best{};
    scalar bestR = -1;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 n = cross(g.faceCentres[p.start + i] - centre, axis);
        const scalar r = magSqr(n);
        if (r > bestR) {
            bestR = r;
            best = n;
        }
    }
    return best;
}

// Rotation taking the neighbour side onto this side (OpenFOAM forwardT),
// or identity for translational / collocated couplings. `isIdentity` tells
// which.
Tensor forwardTransform(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nbr,
                        bool& isIdentity) {
    const PatchCoupling& c = p.coupling;
    isIdentity = true;
    if (c.transform == "translational") return identity();
    if (c.transform == "rotational") {
        isIdentity = false;
        const Vec3 axis = normalised(c.rotationAxis);
        if (mag(axis) == 0) throw std::runtime_error("patch " + p.name + ": rotational transform without rotationAxis");
        if (p.type != "cyclic" && c.hasRotationAngle) {
            // cyclicAMIPolyPatch: both signs of the angle are tried and the
            // one that makes the transformed areas cancel is kept.
            const scalar ang = c.rotationAngle * pi / 180;
            const Tensor T = outer(axis, axis);
            const Tensor S(0, -axis.z, axis.y, axis.z, 0, -axis.x, -axis.y, axis.x, 0);
            const Tensor I = identity();
            const Tensor pos = T + std::cos(ang) * (I - T) + std::sin(ang) * S;
            const Tensor neg = T + std::cos(-ang) * (I - T) + std::sin(-ang) * S;
            Vec3 a0{}, a1p{}, a1n{};
            for (label i = 0; i < p.size; ++i) a0 += g.faceAreas[p.start + i];
            for (label i = 0; i < nbr.size; ++i) {
                a1p += dot(g.faceAreas[nbr.start + i], pos);
                a1n += dot(g.faceAreas[nbr.start + i], neg);
            }
            const Tensor revT = mag(a1p + a0) > mag(a1n + a0) ? neg : pos;
            return transpose(revT);
        }
        const Vec3 n0 = normalised(faceNormalMaxRadius(g, p, c.rotationCentre, axis));
        const Vec3 n1 = normalised(-faceNormalMaxRadius(g, nbr, c.rotationCentre, axis));
        const Tensor E0 = rows(axis, cross(n0, axis), n0);
        const Tensor E1 = rows(axis, cross(-n1, axis), -n1);
        const Tensor revT = mul(transpose(E1), E0);
        return transpose(revT);
    }
    if (p.type != "cyclic") return identity();  // AMI: collocated (OpenFOAM default)

    // cyclic with transform unknown/coincidentFullMatch/noOrdering: from the
    // face normals (coupledPolyPatch::calcTransformTensors). Opposed normals
    // mean a translation (or none); otherwise a single rotation.
    (void)mesh;
    Tensor R0 = identity();
    bool first = true;
    scalar dev = 0;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 nf = normalised(g.faceAreas[p.start + i]);
        const Vec3 nr = normalised(g.faceAreas[nbr.start + i]);
        const Tensor R = rotationOnto(-nr, nf);
        if (first) {
            R0 = R;
            first = false;
        } else {
            dev = std::max(dev, maxDiff(R, R0));
        }
    }
    if (dev > 1e-6) {
        io::refuse("cyclicNonuniformTransform",
                   "patch " + p.name +
                       ": the faces of this cyclic need different rotations; give transform "
                       "rotational with rotationAxis/rotationCentre, or translational");
    }
    if (maxDiff(R0, identity()) < 1e-10) return identity();
    isIdentity = false;
    return R0;
}

// --- AMI overlap areas ---------------------------------------------------

using Pt2 = std::array<double, 2>;
using Poly2 = std::vector<Pt2>;

double cross2(const Pt2& o, const Pt2& a, const Pt2& b) {
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

double area2(const Poly2& p) {
    double a = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const Pt2& u = p[i];
        const Pt2& v = p[(i + 1) % p.size()];
        a += u[0] * v[1] - v[0] * u[1];
    }
    return 0.5 * a;
}

// Sutherland-Hodgman: polygon `subject` clipped by the convex,
// counter-clockwise polygon `clip`.
Poly2 clipConvex(Poly2 subject, const Poly2& clip) {
    for (std::size_t e = 0; e < clip.size() && !subject.empty(); ++e) {
        const Pt2& a = clip[e];
        const Pt2& b = clip[(e + 1) % clip.size()];
        Poly2 in = std::move(subject);
        subject.clear();
        for (std::size_t i = 0; i < in.size(); ++i) {
            const Pt2& p = in[i];
            const Pt2& q = in[(i + 1) % in.size()];
            const double dp = cross2(a, b, p), dq = cross2(a, b, q);
            if (dp >= 0) subject.push_back(p);
            if ((dp >= 0) != (dq >= 0)) {
                const double t = dp / (dp - dq);
                subject.push_back({p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])});
            }
        }
    }
    return subject;
}

// Fan triangles of a planar polygon around its average point, each
// counter-clockwise.
std::vector<Poly2> fanTriangles(const Poly2& p) {
    Pt2 c{0, 0};
    for (const Pt2& q : p) {
        c[0] += q[0] / double(p.size());
        c[1] += q[1] / double(p.size());
    }
    std::vector<Poly2> t;
    for (std::size_t i = 0; i < p.size(); ++i) {
        Poly2 tri{c, p[i], p[(i + 1) % p.size()]};
        const double a = area2(tri);
        if (a < 0) std::swap(tri[1], tri[2]);
        if (a != 0) t.push_back(tri);
    }
    return t;
}

// Area of the overlap of two planar polygons projected onto the plane with
// unit normal n through o (the source face's plane); works for non-convex
// faces by intersecting their fan triangles pairwise.
double overlapArea(const std::vector<Vec3>& a, const std::vector<Vec3>& b, const Vec3& o, const Vec3& n) {
    Vec3 e1 = std::abs(n.x) < 0.9 ? cross(n, Vec3{1, 0, 0}) : cross(n, Vec3{0, 1, 0});
    e1 = e1 / mag(e1);
    const Vec3 e2 = cross(n, e1);
    auto project = [&](const std::vector<Vec3>& poly) {
        Poly2 r;
        for (const Vec3& x : poly) r.push_back({double(dot(x - o, e1)), double(dot(x - o, e2))});
        return r;
    };
    const std::vector<Poly2> ta = fanTriangles(project(a)), tb = fanTriangles(project(b));
    double s = 0;
    for (const Poly2& t : ta)
        for (const Poly2& u : tb) {
            const Poly2 c = clipConvex(t, u);
            if (c.size() >= 3) s += std::abs(area2(c));
        }
    return s;
}

// Unit normal of a polygon (its area vector, fanned around the vertex
// average, normalised).
Vec3 polygonNormal(const std::vector<Vec3>& p) {
    Vec3 c{0, 0, 0};
    for (const Vec3& x : p) c += x;
    c /= scalar(p.size());
    Vec3 a{0, 0, 0};
    for (std::size_t k = 0; k < p.size(); ++k) a += cross(p[(k + 1) % p.size()] - p[k], c - p[k]);
    const scalar m = mag(a);
    return m > 0 ? a / m : a;
}

struct Box {
    Vec3 lo, hi;
};

Box bounds(const std::vector<Vec3>& p) {
    Box b{p[0], p[0]};
    for (const Vec3& x : p) {
        b.lo = Vec3{std::min(b.lo.x, x.x), std::min(b.lo.y, x.y), std::min(b.lo.z, x.z)};
        b.hi = Vec3{std::max(b.hi.x, x.x), std::max(b.hi.y, x.y), std::max(b.hi.z, x.z)};
    }
    return b;
}

std::vector<Vec3> facePoints(const PolyMesh& m, label f) {
    std::vector<Vec3> p;
    for (label k = 0; k < m.faceSize(f); ++k) p.push_back(m.points[m.face(f)[k]]);
    return p;
}

// A periodic image of the neighbour patch (cyclicPeriodicAMI): the
// transform of the periodic patch (OpenFOAM transformPosition: the rotation
// about the rotation centre, or minus the separation) applied k times, its
// inverse for k < 0. k = 0 is the patch itself.
struct PeriodicImage {
    int k = 0;
    bool rotational = false;
    Tensor R;
    Vec3 centre{0, 0, 0}, separation{0, 0, 0};
    Vec3 operator()(Vec3 x) const {
        for (int i = 0; i < std::abs(k); ++i) {
            if (rotational) {
                x = centre + (k > 0 ? dot(R, x - centre) : dot(transpose(R), x - centre));
            } else {
                x = k > 0 ? x - separation : x + separation;
            }
        }
        return x;
    }
    // The translation of the image (zero for a rotation).
    Vec3 shift() const { return rotational ? Vec3{0, 0, 0} : scalar(-k) * separation; }
};

// The overlaps of the faces of patch p with those of its neighbour nb (its
// points mapped to p's side by `toThisSide`, then by `image`): face i of
// p, face j of nb, and the area (OpenFOAM's face area intersection, which
// drops overlaps below 1e-6 of the face).
struct Overlap {
    label i, j;
    double area;
    // The AMI's own area of face i (v2412: the projected triangle sum),
    // which the covered fraction divides by; 0: |Sf|.
    double faceArea = 0;
};

// --- OpenFOAM v1912 faceAreaWeightAMI addressing -------------------------

// PrimitivePatch::faceFaces of v1912: for each face, the neighbours found
// while lower faces were processed (in their order), then the higher ones
// across its own not yet numbered edges (edge order, pointFaces order of
// the edge's first point).
std::vector<std::vector<label>> ofFaceFaces(const PolyMesh& m, const Patch& p) {
    const label n = p.size;
    std::unordered_map<label, std::vector<label>> pointFaces;
    for (label i = 0; i < n; ++i)
        for (label k = 0; k < m.faceSize(p.start + i); ++k) pointFaces[m.face(p.start + i)[k]].push_back(i);
    std::vector<std::vector<char>> numbered(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) numbered[static_cast<std::size_t>(i)].assign(m.faceSize(p.start + i), 0);
    std::vector<std::vector<label>> ff(static_cast<std::size_t>(n));
    auto edgeOf = [&](label i, label k) {
        const label f = p.start + i, s = m.faceSize(f);
        return std::pair<label, label>{m.face(f)[k], m.face(f)[(k + 1) % s]};
    };
    for (label i = 0; i < n; ++i) {
        const label ne = m.faceSize(p.start + i);
        for (label k = 0; k < ne; ++k) {
            if (numbered[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]) continue;
            numbered[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] = 1;
            const auto e = edgeOf(i, k);
            for (label nbr : pointFaces[e.first]) {
                if (nbr <= i) continue;
                for (label l = 0; l < m.faceSize(p.start + nbr); ++l) {
                    const auto q = edgeOf(nbr, l);
                    if ((q.first == e.first && q.second == e.second) || (q.first == e.second && q.second == e.first)) {
                        ff[static_cast<std::size_t>(i)].push_back(nbr);
                        ff[static_cast<std::size_t>(nbr)].push_back(i);
                        numbered[static_cast<std::size_t>(nbr)][static_cast<std::size_t>(l)] = 1;
                    }
                }
            }
        }
    }
    return ff;
}

// face::centre of v1912 (area-weighted centre of the fan triangles around
// the vertex average).
Vec3 ofFaceCentre(const std::vector<Vec3>& p) {
    const std::size_t n = p.size();
    Vec3 c{0, 0, 0};
    for (const Vec3& x : p) c += x;
    c /= scalar(n);
    if (n == 3) return c;
    Vec3 sumAc{0, 0, 0};
    scalar sumA = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3& a = p[k];
        const Vec3& b = p[(k + 1) % n];
        const Vec3 ttc = a + b + c;
        const scalar ta = mag(cross(b - a, c - a));
        sumAc += ta * ttc;
        sumA += ta;
    }
    return sumA > scalar(1e-300) ? sumAc / (scalar(3) * sumA) : c;
}

// Double-precision points for the nearest-face search.
struct D3 {
    double x, y, z;
};
D3 operator-(const D3& a, const D3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator+(const D3& a, const D3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator*(double s, const D3& a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

// Squared distance from x to triangle (a, b, c).
double triDistSqr(const Vec3& x, const Vec3& a, const Vec3& b, const Vec3& c) {
    const D3 p{x.x, x.y, x.z}, A{a.x, a.y, a.z}, B{b.x, b.y, b.z}, C{c.x, c.y, c.z};
    const D3 ab = B - A, ac = C - A, ap = p - A;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    auto d2of = [&](const D3& q) { return dot(p - q, p - q); };
    if (d1 <= 0 && d2 <= 0) return d2of(A);
    const D3 bp = p - B;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return d2of(B);
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return d2of(A + (d1 / (d1 - d3)) * ab);
    const D3 cp = p - C;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return d2of(C);
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return d2of(A + (d2 / (d2 - d6)) * ac);
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return d2of(B + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (C - B));
    const double den = 1.0 / (va + vb + vc);
    return d2of(A + (vb * den) * ab + (vc * den) * ac);
}

// faceAreaIntersect of v1912 (triangulation mode tmMesh) in double
// precision: faces split into triangles by face::triangles, the source
// triangles cut by the planes through the target triangle edges along n.
using P3 = std::array<double, 3>;
P3 p3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
P3 sub3(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
P3 add3(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
P3 mul3(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
// (OpenFOAM divides a vector by a scalar component by component.)
P3 div3(const P3& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
P3 cross3(const P3& a, const P3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double dot3(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double mag3(const P3& a) { return std::sqrt(dot3(a, a)); }

// face::areaNormal
P3 ofAreaNormal(const std::vector<P3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return mul3(0.5, cross3(sub3(p[1], p[0]), sub3(p[2], p[0])));
    P3 c{0, 0, 0};
    for (const P3& x : p) c = add3(c, x);
    c = div3(c, double(n));
    P3 a{0, 0, 0};
    for (std::size_t k = 0; k < n; ++k) a = add3(a, mul3(0.5, cross3(sub3(p[(k + 1) % n], p[k]), sub3(c, p[k]))));
    return a;
}

// face::split(SPLITTRIANGLE): from the most concave corner, quads into two
// triangles, larger faces split towards the vertex that best bisects that
// corner, recursively. Appends index triples (into the face's points).
void ofSplitTriangles(const std::vector<P3>& pts, const std::vector<int>& f, std::vector<std::array<int, 3>>& tris) {
    const int n = static_cast<int>(f.size());
    if (n == 3) {
        tris.push_back({f[0], f[1], f[2]});
        return;
    }
    std::vector<P3> poly;
    for (int v : f) poly.push_back(pts[static_cast<std::size_t>(v)]);
    std::vector<P3> edges(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const P3 v = sub3(poly[static_cast<std::size_t>((i + 1) % n)], poly[static_cast<std::size_t>(i)]);
        edges[static_cast<std::size_t>(i)] = div3(v, mag3(v) + 1e-300);
    }
    const double pi = 3.14159265358979323846;
    const P3 an = ofAreaNormal(poly);
    int start = 0;
    double maxAngle = -1e300;
    for (int i = 0; i < n; ++i) {
        const P3& le = edges[static_cast<std::size_t>((i + n - 1) % n)];
        const P3& re = edges[static_cast<std::size_t>(i)];
        const double c = dot3(le, re);
        const double ea = std::acos(std::max(-1.0, std::min(1.0, c)));
        const double angle = dot3(cross3(re, le), an) > 0 ? pi + ea : pi - ea;
        if (angle > maxAngle) maxAngle = angle, start = i;
    }
    auto fc = [&](int i) { return (i + 1) % n; };
    if (n == 4) {
        const int next = fc(start), split = fc(next);
        tris.push_back({f[static_cast<std::size_t>(start)], f[static_cast<std::size_t>(next)],
                        f[static_cast<std::size_t>(split)]});
        tris.push_back({f[static_cast<std::size_t>(split)], f[static_cast<std::size_t>(fc(split))],
                        f[static_cast<std::size_t>(start)]});
        return;
    }
    const double bisect = maxAngle / 2;
    const P3& rightEdge = edges[static_cast<std::size_t>(start)];
    int index = fc(fc(start)), minIndex = index;
    double minDiff = pi;
    for (int i = 0; i < n - 3; ++i) {
        P3 se = sub3(poly[static_cast<std::size_t>(index)], poly[static_cast<std::size_t>(start)]);
        se = div3(se, mag3(se) + 1e-300);
        const double sa = std::acos(std::max(-1.0, std::min(1.0, dot3(se, rightEdge))));
        const double diff = std::fabs(sa - bisect);
        if (diff < minDiff) minDiff = diff, minIndex = index;
        index = fc(index);
    }
    const int diff = minIndex > start ? minIndex - start : minIndex + n - start;
    std::vector<int> f1, f2;
    index = start;
    for (int i = 0; i < diff + 1; ++i) f1.push_back(f[static_cast<std::size_t>(index)]), index = fc(index);
    index = minIndex;
    for (int i = 0; i < n - diff + 1; ++i) f2.push_back(f[static_cast<std::size_t>(index)]), index = fc(index);
    ofSplitTriangles(pts, f1, tris);
    ofSplitTriangles(pts, f2, tris);
}

using Tri3 = std::array<P3, 3>;

double triArea3(const Tri3& t) { return mag3(mul3(0.5, cross3(sub3(t[1], t[0]), sub3(t[2], t[0])))); }

// faceAreaIntersect::triSliceWithPlane: the part of tri on the positive
// side of the plane (base b, unit normal m) appended to out.
void triSlice(const Tri3& tri, const P3& b, const P3& m, std::vector<Tri3>& out, double len) {
    constexpr double tol = 1e-6;
    std::array<double, 3> d{};
    int nCop = 0, nPos = 0, posI = -1, negI = -1, copI = -1;
    for (int i = 0; i < 3; ++i) {
        d[static_cast<std::size_t>(i)] = dot3(sub3(tri[static_cast<std::size_t>(i)], b), m);
        if (std::fabs(d[static_cast<std::size_t>(i)]) < tol * len) {
            ++nCop;
            copI = i;
            d[static_cast<std::size_t>(i)] = 0;
        } else if (d[static_cast<std::size_t>(i)] > 0) {
            ++nPos;
            posI = i;
        } else {
            negI = i;
        }
    }
    auto cut = [&](int ni, int pi) {
        const double dp = d[static_cast<std::size_t>(pi)], dn = d[static_cast<std::size_t>(ni)];
        return div3(sub3(mul3(dp, tri[static_cast<std::size_t>(ni)]), mul3(dn, tri[static_cast<std::size_t>(pi)])),
                    -dn + dp);
    };
    auto at = [&](int i) { return tri[static_cast<std::size_t>(i)]; };
    if (nPos == 3 || (nPos == 2 && nCop == 1) || (nPos == 1 && nCop == 2)) {
        out.push_back(tri);
    } else if (nPos == 2 && nCop == 0) {
        const int i0 = negI, i1 = (i0 + 1) % 3, i2 = (i1 + 1) % 3;
        const P3 p01 = cut(i0, i1), p02 = cut(i0, i2);
        out.push_back({at(i1), at(i2), p02});
        out.push_back({at(i1), p02, p01});
    } else if (nPos == 1) {
        const int i0 = posI;
        if (nCop == 0) {
            const int i1 = (i0 + 1) % 3, i2 = (i1 + 1) % 3;
            out.push_back({at(i0), cut(i1, i0), cut(i2, i0)});
        } else {
            const int i1 = negI, i2 = copI;
            const P3 p01 = cut(i1, i0);
            if ((i0 + 1) % 3 == i1)
                out.push_back({at(i0), p01, at(i2)});
            else
                out.push_back({at(i0), at(i2), p01});
        }
    }
}

// faceAreaIntersect::triangleIntersect. With `acc` (v2412), each piece's
// area is added to *acc directly and 0 returned.
double triangleIntersect(const Tri3& src, const P3& t0, const P3& t1, const P3& t2, const P3& n,
                         double* acc = nullptr) {
    const double srcArea = triArea3(src);
    if (srcArea < 1e-150) return 0;
    const double len = std::sqrt(srcArea);
    std::vector<Tri3> w1{src}, w2;
    const std::array<std::pair<P3, P3>, 3> e{{{t0, t1}, {t1, t2}, {t2, t0}}};
    for (int k = 0; k < 3; ++k) {
        const P3& a = e[static_cast<std::size_t>(k)].first;
        const P3& bb = e[static_cast<std::size_t>(k)].second;
        const double s = mag3(sub3(bb, a));
        if (s < 1e-150) return 0;
        const P3 nk = cross3(sub3(a, bb), mul3(-s, n));
        const double m2 = dot3(nk, nk);
        if (m2 < 1e-150) return 0;
        const P3 unit = div3(nk, std::sqrt(m2));
        w2.clear();
        for (const Tri3& t : w1) triSlice(t, a, unit, w2, len);
        if (w2.empty()) return 0;
        std::swap(w1, w2);
    }
    if (acc) {
        for (const Tri3& t : w1) *acc += triArea3(t);
        return 0;
    }
    double area = 0;
    for (const Tri3& t : w1) area += triArea3(t);
    return area;
}

// faceAreaWeightAMI of v1912 for a cyclicAMI pair (source = the owner, the
// lower patch index): an advancing front over the source faces, each
// walking the target faces from a seed (the octree-nearest target face, or
// a face its source neighbour visited) through edge neighbours within 89
// degrees, expanding only overlapping faces; then source faces covered
// less than half are walked again from their nearest target face (their
// first overlaps kept on the source side, dropped on the target side, as
// v1912). Returns the overlaps from p's side.
//
// `v2412`: v2006 and later (advancingFrontAMI + faceAreaWeightAMI) differ
// in: magSf = sum of the triangles' area vectors projected on the face's
// unit normal (since v2212; before, of their areas, as v1912); target
// search from the source face's bounding-box centre (or a vertex) within
// a squared radius of a quarter of the box's squared diagonal, else (since
// v2406) the nearest anywhere, skipping given faces; the stalled-front search skips
// the last face's visited targets and starts from the first unmapped face
// without moving the seed index; the restart threshold is 0.95 and walks
// again from the nearest target of each vertex (skipping the face's
// current targets), keeping all earlier overlaps.
std::vector<Overlap> amiOverlapsV1912(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                                      const std::vector<std::vector<Vec3>>& nbPoly, bool v2412,
                                      bool requireMatch = true) {
    const bool pIsSource = &p < &nb;
    const Patch& sp = pIsSource ? p : nb;
    const Patch& tp = pIsSource ? nb : p;
    const label nS = sp.size, nT = tp.size;
    std::vector<std::vector<Vec3>> pPoly(static_cast<std::size_t>(p.size));
    for (label i = 0; i < p.size; ++i) pPoly[static_cast<std::size_t>(i)] = facePoints(mesh, p.start + i);
    auto poly = [&](bool source, label k) -> const std::vector<Vec3>& {
        return source == pIsSource ? pPoly[static_cast<std::size_t>(k)] : nbPoly[static_cast<std::size_t>(k)];
    };
    // Per face (both sides in this frame): the points, the face::triangles
    // split, the triangle area sum (v1912's magSf of the AMI) and the unit
    // normal (PrimitivePatch::faceNormals).
    struct OfFace {
        std::vector<P3> pts;
        std::vector<std::array<int, 3>> tris;
        double magSf = 0;
        P3 normal{0, 0, 0};
    };
    const bool projected = v2412 && io::esiSince(2212);
    auto ofFaces = [&](bool source, label n) {
        std::vector<OfFace> r(static_cast<std::size_t>(n));
        for (label k = 0; k < n; ++k) {
            OfFace& o = r[static_cast<std::size_t>(k)];
            for (const Vec3& x : poly(source, k)) o.pts.push_back(p3(x));
            std::vector<int> idx(o.pts.size());
            for (std::size_t q = 0; q < idx.size(); ++q) idx[q] = static_cast<int>(q);
            ofSplitTriangles(o.pts, idx, o.tris);
            const P3 an = ofAreaNormal(o.pts);
            const double m = mag3(an);
            o.normal = m > 0 ? div3(an, m) : an;
            for (const auto& t : o.tris) {
                const P3& a = o.pts[static_cast<std::size_t>(t[0])];
                const P3& b = o.pts[static_cast<std::size_t>(t[1])];
                const P3& c = o.pts[static_cast<std::size_t>(t[2])];
                // v2212 (areaNormalisationMode project): triangle area vector
                // (triangle::areaNormal) on the face's unit normal.
                o.magSf += projected ? dot3(mul3(0.5, cross3(sub3(b, a), sub3(c, a))), o.normal) : triArea3({a, b, c});
            }
        }
        return r;
    };
    const std::vector<OfFace> sF = ofFaces(true, nS), tF = ofFaces(false, nT);
    std::vector<Vec3> tNormal(static_cast<std::size_t>(nT));
    for (label k = 0; k < nT; ++k) {
        const P3& v = tF[static_cast<std::size_t>(k)].normal;
        tNormal[static_cast<std::size_t>(k)] = Vec3{scalar(v[0]), scalar(v[1]), scalar(v[2])};
    }
    std::vector<double> sMagSf(static_cast<std::size_t>(nS)), tMagSf(static_cast<std::size_t>(nT));
    for (label k = 0; k < nS; ++k) sMagSf[static_cast<std::size_t>(k)] = sF[static_cast<std::size_t>(k)].magSf;
    for (label k = 0; k < nT; ++k) tMagSf[static_cast<std::size_t>(k)] = tF[static_cast<std::size_t>(k)].magSf;
    const std::vector<std::vector<label>> sFF = ofFaceFaces(mesh, sp), tFF = ofFaceFaces(mesh, tp);
    // Target face centres (face::centre: the nearest-point fan) and bounding
    // boxes for the nearest-face search.
    std::vector<Vec3> tCentre(static_cast<std::size_t>(nT));
    std::vector<Box> tBox(static_cast<std::size_t>(nT));
    for (label k = 0; k < nT; ++k) {
        tCentre[static_cast<std::size_t>(k)] = ofFaceCentre(poly(false, k));
        tBox[static_cast<std::size_t>(k)] = bounds(poly(false, k));
    }
    // The pair overlap areas (faceAreaIntersect::calc), cached.
    std::unordered_map<unsigned long long, double> cache;
    auto interArea = [&](label s, label t) {
        const unsigned long long key =
            (static_cast<unsigned long long>(s) << 32) | static_cast<unsigned long long>(static_cast<std::uint32_t>(t));
        const auto it = cache.find(key);
        if (it != cache.end()) return it->second;
        double a = 0;
        if (sMagSf[static_cast<std::size_t>(s)] >= 1e-150 && tMagSf[static_cast<std::size_t>(t)] >= 1e-150) {
            // faceAreaWeightAMI::interArea: the source triangles cut by the
            // target triangles' edge planes along n = n_tgt - n_src.
            const OfFace& fs = sF[static_cast<std::size_t>(s)];
            const OfFace& ft = tF[static_cast<std::size_t>(t)];
            const P3 n = sub3(ft.normal, fs.normal);
            const double magN = mag3(n);
            if (magN > 1e-150) {
                const P3 un = div3(n, magN);
                for (const auto& ta : fs.tris) {
                    const Tri3 tp{fs.pts[static_cast<std::size_t>(ta[0])], fs.pts[static_cast<std::size_t>(ta[1])],
                                  fs.pts[static_cast<std::size_t>(ta[2])]};
                    // (v2412 adds every piece to the running area.)
                    for (const auto& tb : ft.tris) {
                        const P3 &q0 = ft.pts[static_cast<std::size_t>(tb[2])],
                                 &q1 = ft.pts[static_cast<std::size_t>(tb[1])],
                                 &q2 = ft.pts[static_cast<std::size_t>(tb[0])];
                        if (v2412)
                            triangleIntersect(tp, q0, q1, q2, un, &a);
                        else
                            a += triangleIntersect(tp, q0, q1, q2, un);
                    }
                }
            }
        }
        cache.emplace(key, a);
        return a;
    };
    constexpr double tolerance = 1e-6;  // faceAreaIntersect::tolerance
    // AMIMethod::findTargetFace: the target face nearest the source face
    // centre within a squared distance of 10 |Sf| (-1: none). v2412: from
    // the source face's bounding-box centre (vertex fpi when >= 0) within
    // 0.25 |span|^2, else anywhere; faces in `exclude` skipped; a face of
    // (almost) zero area is no candidate.
    auto findTargetFace = [&](label s, const std::vector<label>* exclude = nullptr, int fpi = -1) {
        Vec3 x;
        double best;
        if (v2412) {
            const Box bb = bounds(poly(true, s));
            x = fpi >= 0 ? poly(true, s)[static_cast<std::size_t>(fpi)] : (bb.lo + bb.hi) * scalar(0.5);
            const Vec3 span = bb.hi - bb.lo;
            best = 0.25 * (double(span.x) * double(span.x) + double(span.y) * double(span.y) +
                           double(span.z) * double(span.z));
        } else {
            x = ofFaceCentre(poly(true, s));
            best = 10.0 * sMagSf[static_cast<std::size_t>(s)];
        }
        const double r = std::sqrt(best);
        label hit = -1;
        for (label t = 0; t < nT; ++t) {
            if (exclude && std::find(exclude->begin(), exclude->end(), t) != exclude->end()) continue;
            const Box& b = tBox[static_cast<std::size_t>(t)];
            if (x.x < b.lo.x - r || x.x > b.hi.x + r || x.y < b.lo.y - r || x.y > b.hi.y + r || x.z < b.lo.z - r ||
                x.z > b.hi.z + r)
                continue;
            const std::vector<Vec3>& q = poly(false, t);
            double d;
            if (q.size() == 3) {
                d = triDistSqr(x, q[0], q[1], q[2]);
            } else {
                d = std::numeric_limits<double>::max();
                for (std::size_t k = 0; k < q.size(); ++k)
                    d = std::min(d, triDistSqr(x, q[k], q[(k + 1) % q.size()], tCentre[static_cast<std::size_t>(t)]));
            }
            if (d < best) best = d, hit = t;
        }
        if (v2412 && io::esiSince(2406) && hit < 0 && std::isfinite(r) && r < 1e150) {
            // Fall-back: the nearest target face anywhere (the box test
            // above is skipped with an infinite radius).
            hit = -2;
        }
        if (hit == -2) {
            best = std::numeric_limits<double>::max();
            hit = -1;
            for (label t = 0; t < nT; ++t) {
                if (exclude && std::find(exclude->begin(), exclude->end(), t) != exclude->end()) continue;
                const std::vector<Vec3>& q = poly(false, t);
                double d;
                if (q.size() == 3) {
                    d = triDistSqr(x, q[0], q[1], q[2]);
                } else {
                    d = std::numeric_limits<double>::max();
                    for (std::size_t k = 0; k < q.size(); ++k)
                        d = std::min(d,
                                     triDistSqr(x, q[k], q[(k + 1) % q.size()], tCentre[static_cast<std::size_t>(t)]));
                }
                if (d < best) best = d, hit = t;
            }
        }
        if (v2412 && hit >= 0 &&
            (sMagSf[static_cast<std::size_t>(s)] < 1e-150 || tMagSf[static_cast<std::size_t>(hit)] < 1e-150))
            hit = -1;  // advancingFrontAMI::isCandidate
        return hit;
    };
    const double thetaCos = std::cos(89.0 * 3.14159265358979323846 / 180.0);
    std::vector<std::vector<label>> srcAddr(static_cast<std::size_t>(nS)), tgtAddr(static_cast<std::size_t>(nT));
    std::vector<std::vector<double>> srcWght(static_cast<std::size_t>(nS)), tgtWght(static_cast<std::size_t>(nT));
    std::vector<label> nbrFaces, visited;
    // AMIMethod::appendNbrFaces
    auto appendNbrFaces = [&](label t) {
        for (label u : tFF[static_cast<std::size_t>(t)]) {
            if (std::find(visited.begin(), visited.end(), u) != visited.end()) continue;
            if (std::find(nbrFaces.begin(), nbrFaces.end(), u) != nbrFaces.end()) continue;
            if (double(dot(tNormal[static_cast<std::size_t>(t)], tNormal[static_cast<std::size_t>(u)])) > thetaCos)
                nbrFaces.push_back(u);
        }
    };
    auto processSourceFace = [&](label s, label t0, const std::vector<label>* visitedStart = nullptr) {
        if (t0 == -1) return false;
        nbrFaces.clear();
        visited.clear();
        if (visitedStart) visited = *visitedStart;
        nbrFaces.push_back(t0);
        appendNbrFaces(t0);
        bool processed = false;
        do {
            const label t = nbrFaces.back();
            nbrFaces.pop_back();
            visited.push_back(t);
            const double a = interArea(s, t);
            if (a / sMagSf[static_cast<std::size_t>(s)] > tolerance) {
                srcAddr[static_cast<std::size_t>(s)].push_back(t);
                srcWght[static_cast<std::size_t>(s)].push_back(a);
                tgtAddr[static_cast<std::size_t>(t)].push_back(s);
                tgtWght[static_cast<std::size_t>(t)].push_back(a);
                appendNbrFaces(t);
                processed = true;
            }
        } while (!nbrFaces.empty());
        return processed;
    };
    // initialise: the first source face with a target face. v2412's
    // faceAreaWeightAMI::calculate passes srcFacei = tgtFacei = 0 to
    // initialiseWalk, which then searches nothing: the walk starts from
    // target face 0 whether or not it overlaps source face 0 (faces it
    // misses are found again by the stalled-front search and the restart).
    label srcFacei = -1, tgtFacei = -1;
    if (v2412 && nS > 0 && nT > 0) {
        srcFacei = 0;
        tgtFacei = 0;
    }
    for (label s = 0; s < nS && srcFacei < 0; ++s) {
        const label t = findTargetFace(s);
        if (t >= 0) srcFacei = s, tgtFacei = t;
    }
    if (srcFacei < 0) return {};
    // calcAddressing
    label nRemaining = nS;
    std::vector<label> seedFaces(static_cast<std::size_t>(nS), -1);
    seedFaces[static_cast<std::size_t>(srcFacei)] = tgtFacei;
    std::vector<char> mapFlag(static_cast<std::size_t>(nS), 1);
    label startSeedi = 0;
    // requireMatch (cyclicAMI): every source face must find a target
    // (mustMatchFaces).
    do {
        processSourceFace(srcFacei, tgtFacei);
        mapFlag[static_cast<std::size_t>(srcFacei)] = 0;
        --nRemaining;
        if (nRemaining > 0) {
            // setNextFaces
            const label cur = srcFacei;
            tgtFacei = -1;
            bool valuesSet = false;
            for (label faceS : sFF[static_cast<std::size_t>(cur)]) {
                if (!mapFlag[static_cast<std::size_t>(faceS)] || seedFaces[static_cast<std::size_t>(faceS)] != -1)
                    continue;
                const double threshold = sMagSf[static_cast<std::size_t>(faceS)] * tolerance;
                for (label faceT : visited) {
                    if (interArea(faceS, faceT) > threshold) {
                        seedFaces[static_cast<std::size_t>(faceS)] = faceT;
                        if (!valuesSet) {
                            srcFacei = faceS;
                            tgtFacei = faceT;
                            valuesSet = true;
                        }
                    }
                }
            }
            if (!valuesSet && v2412) {
                bool done = false;
                label first = -1;
                for (label s = startSeedi; s < nS; ++s) {
                    if (!mapFlag[static_cast<std::size_t>(s)]) continue;
                    if (first < 0) first = s, startSeedi = s;
                    if (seedFaces[static_cast<std::size_t>(s)] != -1) {
                        srcFacei = s;
                        tgtFacei = seedFaces[static_cast<std::size_t>(s)];
                        done = true;
                        break;
                    }
                }
                const std::vector<label> lastVisited = visited;
                for (label s = first; s >= 0 && s < nS && !done; ++s) {
                    if (!mapFlag[static_cast<std::size_t>(s)]) continue;
                    srcFacei = s;
                    tgtFacei = findTargetFace(s, &lastVisited);
                    if (tgtFacei >= 0) done = true;
                }
                if (!done) {
                    if (requireMatch)
                        throw std::runtime_error("cyclicAMI " + sp.name + " -> " + tp.name +
                                                 ": unable to set target face (OpenFOAM: the same)");
                    break;  // the walk ends (faces left unmapped)
                }
            } else if (!valuesSet) {
                bool found = false, done = false;
                for (label s = startSeedi; s < nS && !done; ++s) {
                    if (!mapFlag[static_cast<std::size_t>(s)]) continue;
                    if (!found) startSeedi = s, found = true;
                    if (seedFaces[static_cast<std::size_t>(s)] != -1) {
                        srcFacei = s;
                        tgtFacei = seedFaces[static_cast<std::size_t>(s)];
                        done = true;
                    }
                }
                found = false;
                for (label s = startSeedi; s < nS && !done; ++s) {
                    if (!mapFlag[static_cast<std::size_t>(s)]) continue;
                    if (!found) startSeedi = s + 1, found = true;
                    srcFacei = s;
                    tgtFacei = findTargetFace(s);
                    if (tgtFacei >= 0) done = true;
                }
                if (!done)
                    throw std::runtime_error("cyclicAMI " + sp.name + " -> " + tp.name +
                                             ": unable to set source and target faces (OpenFOAM: the same)");
            }
        }
    } while (nRemaining > 0);
    // restartUncoveredSourceFace
    if (v2412) {
        for (label s = 0; s < nS; ++s) {
            double sum = 0;
            for (double w : srcWght[static_cast<std::size_t>(s)]) sum += w;
            if (!(sum / sMagSf[static_cast<std::size_t>(s)] < 0.95)) continue;
            const std::size_t nv = poly(true, s).size();
            for (std::size_t fp = 0; fp < nv; ++fp) {
                const std::vector<label> current = srcAddr[static_cast<std::size_t>(s)];
                const label t = findTargetFace(s, &current, static_cast<int>(fp));
                if (t != -1) processSourceFace(s, t, &current);
            }
        }
    }
    std::vector<label> lowWeight;
    for (label s = 0; s < nS; ++s) {
        double sum = 0;
        for (double w : srcWght[static_cast<std::size_t>(s)]) sum += w;
        if (!v2412 && sum / sMagSf[static_cast<std::size_t>(s)] < 0.5) lowWeight.push_back(s);
    }
    if (!lowWeight.empty()) {
        std::vector<char> low(static_cast<std::size_t>(nS), 0);
        for (label s : lowWeight) low[static_cast<std::size_t>(s)] = 1;
        for (label t = 0; t < nT; ++t) {
            std::vector<label>& a = tgtAddr[static_cast<std::size_t>(t)];
            std::vector<double>& w = tgtWght[static_cast<std::size_t>(t)];
            std::size_t o = 0;
            for (std::size_t k = 0; k < a.size(); ++k)
                if (!low[static_cast<std::size_t>(a[k])]) a[o] = a[k], w[o++] = w[k];
            a.resize(o);
            w.resize(o);
        }
        for (label s : lowWeight) processSourceFace(s, findTargetFace(s));
    }
    // The callers take the covered fraction as sum/|Sf|: v1912 divides by
    // its triangle area sum, so the areas are rescaled (weights unchanged).
    auto pScale = [&](label i) {
        const double m = pIsSource ? sMagSf[static_cast<std::size_t>(i)] : tMagSf[static_cast<std::size_t>(i)];
        return m > 0 ? double(mag(g.faceAreas[p.start + i])) / m : 1.0;
    };
    // (v2412: the raw areas with the AMI's face areas, so that the weights
    // a/sum(a) and the covered fraction sum(a)/magSf round as OpenFOAM's.)
    std::vector<Overlap> out;
    if (pIsSource) {
        for (label s = 0; s < nS; ++s)
            for (std::size_t k = 0; k < srcAddr[static_cast<std::size_t>(s)].size(); ++k) {
                const double a = srcWght[static_cast<std::size_t>(s)][k];
                if (v2412)
                    out.push_back({s, srcAddr[static_cast<std::size_t>(s)][k], a, sMagSf[static_cast<std::size_t>(s)]});
                else
                    out.push_back({s, srcAddr[static_cast<std::size_t>(s)][k], a * pScale(s)});
            }
    } else {
        for (label t = 0; t < nT; ++t)
            for (std::size_t k = 0; k < tgtAddr[static_cast<std::size_t>(t)].size(); ++k) {
                const double a = tgtWght[static_cast<std::size_t>(t)][k];
                if (v2412)
                    out.push_back({t, tgtAddr[static_cast<std::size_t>(t)][k], a, tMagSf[static_cast<std::size_t>(t)]});
                else
                    out.push_back({t, tgtAddr[static_cast<std::size_t>(t)][k], a * pScale(t)});
            }
    }
    return out;
}

// --- OpenFOAM v2412 distributed AMI (a cyclicAMI pair split between
// processes, gathered) ----------------------------------------------------
//
// advancingFrontAMI::createExtendedTgtPatch + faceAreaWeightAMI::calculate:
// each process walks its own source faces (in its order) against an
// extended target patch: the target faces of every process whose bounding
// box overlaps one of the leaf boxes of an AABBTree of the process's source
// faces (equal spans, 3 levels, leaves of 100), its own process's first,
// then the others in process order, each in its order (calcProcMap,
// distributeAndMergePatches). The target faces' lists are sent back and
// appended: the owning process's own walk first, then the others in
// process order (mapDistributeBase::distribute with appendEqOp).

namespace {

struct DBox {
    double lo[3], hi[3];
};

DBox emptyDBox() {
    const double big = std::numeric_limits<double>::max();
    return DBox{{big, big, big}, {-big, -big, -big}};
}

void addToDBox(DBox& b, const Vec3& x) {
    const double v[3] = {double(x.x), double(x.y), double(x.z)};
    for (int d = 0; d < 3; ++d) {
        b.lo[d] = std::min(b.lo[d], v[d]);
        b.hi[d] = std::max(b.hi[d], v[d]);
    }
}

// boundBox::inflate: grown by factor * |max - min| in every direction.
void inflateDBox(DBox& b, double factor) {
    const double dx = b.hi[0] - b.lo[0], dy = b.hi[1] - b.lo[1], dz = b.hi[2] - b.lo[2];
    const double d = factor * std::sqrt(dx * dx + dy * dy + dz * dz);
    for (int k = 0; k < 3; ++k) b.lo[k] -= d, b.hi[k] += d;
}

bool dboxOverlaps(const DBox& a, const DBox& b) {
    return a.lo[0] <= b.hi[0] && b.lo[0] <= a.hi[0] && a.lo[1] <= b.hi[1] && b.lo[1] <= a.hi[1] && a.lo[2] <= b.hi[2] &&
           b.lo[2] <= a.hi[2];
}

// AABBTree<face>::createBoxes with equalBinSize false (the geometric
// middle of the longest side), maxLevel 3, minLeafSize 100, tolerance
// 1e-4: the leaf boxes.
void aabbLeaves(const std::vector<std::vector<Vec3>>& faces, const std::vector<label>& ids, const DBox& bb, int level,
                std::vector<DBox>& leaves) {
    constexpr int maxLevel = 3;
    constexpr std::size_t minLeafSize = 100;
    constexpr double tolerance = 1e-4;
    int maxDir = 0;
    double best = 0;
    for (int d = 0; d < 3; ++d) {
        const double dist = bb.hi[d] - bb.lo[d];
        if (dist > best) best = dist, maxDir = d;
    }
    const double maxSpan = bb.hi[maxDir] - bb.lo[maxDir];
    const double pivot = bb.lo[maxDir] + 0.5 * maxSpan;
    const double divMin = pivot + tolerance * maxSpan;
    const double divMax = pivot - tolerance * maxSpan;
    std::vector<label> minIds, maxIds;
    DBox minBb = emptyDBox(), maxBb = emptyDBox();
    for (const label i : ids) {
        bool addMin = false, addMax = false;
        for (const Vec3& x : faces[static_cast<std::size_t>(i)]) {
            const double c = maxDir == 0 ? double(x.x) : maxDir == 1 ? double(x.y) : double(x.z);
            addMin = addMin || c < divMin;
            addMax = addMax || c > divMax;
            if (addMin && addMax) break;
        }
        if (addMin) {
            minIds.push_back(i);
            for (const Vec3& x : faces[static_cast<std::size_t>(i)]) addToDBox(minBb, x);
        }
        if (addMax) {
            maxIds.push_back(i);
            for (const Vec3& x : faces[static_cast<std::size_t>(i)]) addToDBox(maxBb, x);
        }
    }
    if (!minIds.empty()) inflateDBox(minBb, 0.01);
    if (!maxIds.empty()) inflateDBox(maxBb, 0.01);
    bool addMin = minIds.size() > minLeafSize && level < maxLevel;
    bool addMax = maxIds.size() > minLeafSize && level < maxLevel;
    if (ids.size() <= minIds.size() + minLeafSize / 2 || ids.size() <= maxIds.size() + minLeafSize / 2)
        addMin = addMax = false;
    if (addMin)
        aabbLeaves(faces, minIds, minBb, level + 1, leaves);
    else
        leaves.push_back(minBb);
    if (addMax)
        aabbLeaves(faces, maxIds, maxBb, level + 1, leaves);
    else
        leaves.push_back(maxBb);
}

}  // namespace

// p, nb: the gathered halves (gatheredProcFaces set on both), nb's faces
// on p's side in nbPoly. Empty with `handled` false when the pair has a
// transform (the gathered walk then stays).
std::vector<Overlap> amiOverlapsDistributed(const PolyMesh& mesh, const Patch& p, const Patch& nb,
                                            const std::vector<std::vector<Vec3>>& nbPoly, bool& handled) {
    handled = false;
    for (label j = 0; j < nb.size; ++j) {
        const std::vector<Vec3> x = facePoints(mesh, nb.start + j);
        const std::vector<Vec3>& y = nbPoly[static_cast<std::size_t>(j)];
        if (x.size() != y.size()) return {};
        for (std::size_t k = 0; k < x.size(); ++k)
            if (!(x[k].x == y[k].x && x[k].y == y[k].y && x[k].z == y[k].z)) return {};
    }
    const bool pIsSource = &p < &nb;
    const Patch& sp = pIsSource ? p : nb;
    const Patch& tp = pIsSource ? nb : p;
    const std::vector<label>& nsr = sp.coupling.gatheredProcFaces;
    const std::vector<label>& ntr = tp.coupling.gatheredProcFaces;
    const std::size_t nr = nsr.size();
    if (ntr.size() != nr) return {};
    std::vector<label> s0(nr + 1, 0), t0(nr + 1, 0);
    for (std::size_t r = 0; r < nr; ++r) s0[r + 1] = s0[r] + nsr[r], t0[r + 1] = t0[r] + ntr[r];
    if (s0[nr] != sp.size || t0[nr] != tp.size) return {};
    handled = true;
    std::vector<std::vector<Vec3>> sPoly(static_cast<std::size_t>(sp.size)), tPoly(static_cast<std::size_t>(tp.size));
    for (label i = 0; i < sp.size; ++i) sPoly[static_cast<std::size_t>(i)] = facePoints(mesh, sp.start + i);
    for (label j = 0; j < tp.size; ++j) tPoly[static_cast<std::size_t>(j)] = facePoints(mesh, tp.start + j);
    std::vector<DBox> tBox(static_cast<std::size_t>(tp.size));
    for (label j = 0; j < tp.size; ++j) {
        tBox[static_cast<std::size_t>(j)] = emptyDBox();
        for (const Vec3& x : tPoly[static_cast<std::size_t>(j)]) addToDBox(tBox[static_cast<std::size_t>(j)], x);
    }
    // Per target face: (walking process, overlap), in walk order.
    std::vector<std::vector<std::pair<std::size_t, Overlap>>> tgtLists(static_cast<std::size_t>(tp.size));
    std::vector<Overlap> out;
    for (std::size_t r = 0; r < nr; ++r) {
        if (nsr[r] == 0) continue;
        // The source faces' leaf boxes (the tree's top box: the faces'
        // points, inflated by 1%).
        std::vector<std::vector<Vec3>> faces(sPoly.begin() + s0[r], sPoly.begin() + s0[r + 1]);
        DBox top = emptyDBox();
        for (const auto& f : faces)
            for (const Vec3& x : f) addToDBox(top, x);
        inflateDBox(top, 0.01);
        std::vector<label> ids(faces.size());
        for (std::size_t i = 0; i < ids.size(); ++i) ids[i] = static_cast<label>(i);
        std::vector<DBox> leaves;
        aabbLeaves(faces, ids, top, 0, leaves);
        // The extended target patch: own process's faces first.
        std::vector<label> ext;
        auto take = [&](std::size_t q) {
            for (label j = t0[q]; j < t0[q + 1]; ++j)
                for (const DBox& b : leaves)
                    if (dboxOverlaps(b, tBox[static_cast<std::size_t>(j)])) {
                        ext.push_back(j);
                        break;
                    }
        };
        take(r);
        for (std::size_t q = 0; q < nr; ++q)
            if (q != r) take(q);
        if (ext.empty()) continue;  // (OpenFOAM: "source faces but no target faces")
        // The walk on a mesh of the two lists (points keep their identity:
        // the gathered points, shared ones merged).
        PolyMesh sub;
        sub.points = mesh.points;
        sub.faceOffsets.push_back(0);
        auto addFace = [&](label f) {
            for (label k = 0; k < mesh.faceSize(f); ++k) sub.faceVertices.push_back(mesh.face(f)[k]);
            sub.faceOffsets.push_back(static_cast<label>(sub.faceVertices.size()));
            sub.owner.push_back(0);
        };
        for (label i = s0[r]; i < s0[r + 1]; ++i) addFace(sp.start + i);
        for (const label j : ext) addFace(tp.start + j);
        sub.nCells = 1;
        Patch S = sp, T = tp;
        S.start = 0;
        S.size = nsr[r];
        T.start = nsr[r];
        T.size = static_cast<label>(ext.size());
        S.coupling.gatheredProcFaces.clear();
        T.coupling.gatheredProcFaces.clear();
        sub.patches = {S, T};
        MeshGeometry sg;
        sg.faceAreas.assign(sub.owner.size(), Vec3{0, 0, 0});
        const Patch& subS = sub.patches[0];
        const Patch& subT = sub.patches[1];
        if (pIsSource) {
            std::vector<std::vector<Vec3>> tp2;
            for (const label j : ext) tp2.push_back(tPoly[static_cast<std::size_t>(j)]);
            for (const Overlap& o : amiOverlapsV1912(sub, sg, subS, subT, tp2, true))
                out.push_back({s0[r] + o.i, ext[static_cast<std::size_t>(o.j)], o.area, o.faceArea});
        } else {
            const std::vector<std::vector<Vec3>> sp2(sPoly.begin() + s0[r], sPoly.begin() + s0[r + 1]);
            for (const Overlap& o : amiOverlapsV1912(sub, sg, subT, subS, sp2, true)) {
                const label j = ext[static_cast<std::size_t>(o.i)];
                tgtLists[static_cast<std::size_t>(j)].push_back({r, {j, s0[r] + o.j, o.area, o.faceArea}});
            }
        }
    }
    if (!pIsSource) {
        for (std::size_t q = 0; q < nr; ++q)
            for (label j = t0[q]; j < t0[q + 1]; ++j) {
                auto& l = tgtLists[static_cast<std::size_t>(j)];
                std::stable_partition(l.begin(), l.end(), [&](const auto& e) { return e.first == q; });
                for (const auto& e : l) out.push_back(e.second);
            }
    }
    return out;
}

template <class Map>
std::vector<Overlap> amiOverlaps(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                                 const Map& toThisSide, const PeriodicImage& image) {
    // Neighbour faces on this side, binned on a uniform grid of about one
    // face per bin.
    const label nPoly = nb.size;
    std::vector<std::vector<Vec3>> nbPoly(nPoly);
    std::vector<Box> nbBox(nPoly);
    const scalar big = std::numeric_limits<scalar>::max();
    Box all{Vec3{big, big, big}, Vec3{-big, -big, -big}};
    double meanSize = 0;
    for (label j = 0; j < nPoly; ++j) {
        for (const Vec3& x : facePoints(mesh, nb.start + j)) nbPoly[j].push_back(image(toThisSide(x)));
        nbBox[j] = bounds(nbPoly[j]);
        all.lo = Vec3{std::min(all.lo.x, nbBox[j].lo.x), std::min(all.lo.y, nbBox[j].lo.y),
                      std::min(all.lo.z, nbBox[j].lo.z)};
        all.hi = Vec3{std::max(all.hi.x, nbBox[j].hi.x), std::max(all.hi.y, nbBox[j].hi.y),
                      std::max(all.hi.z, nbBox[j].hi.z)};
        meanSize += std::sqrt(double(mag(g.faceAreas[nb.start + j])));
    }
    if (nPoly > 0 &&
        !(std::isfinite(double(all.lo.x)) && std::isfinite(double(all.lo.y)) && std::isfinite(double(all.lo.z)) &&
          std::isfinite(double(all.hi.x)) && std::isfinite(double(all.hi.y)) && std::isfinite(double(all.hi.z))))
        throw std::runtime_error("AMI patches " + p.name + " and " + nb.name +
                                 ": the neighbour faces do not map to this side (no transform found)");
    // cyclicPeriodicAMI since v2006: each image's AMI is the walk of its own
    // (AMIInterpolation::append), and a face may be left without a target.
    if (io::esiSince(2006) && p.type == "cyclicPeriodicAMI" && nb.type == "cyclicPeriodicAMI")
        return amiOverlapsV1912(mesh, g, p, nb, nbPoly, true, false);
    // cyclicAMI: OpenFOAM v1912's own walk (cyclicACMI and the periodic
    // images keep the overlap search below).
    if (image.k == 0 && p.type == "cyclicAMI" && nb.type == "cyclicAMI") {
        if (io::esiSince(2006) && !p.coupling.gatheredProcFaces.empty() && !nb.coupling.gatheredProcFaces.empty()) {
            bool handled = false;
            std::vector<Overlap> d = amiOverlapsDistributed(mesh, p, nb, nbPoly, handled);
            if (handled) return d;
        }
        return amiOverlapsV1912(mesh, g, p, nb, nbPoly, io::esiSince(2006));
    }
    meanSize = nPoly > 0 ? meanSize / nPoly : 1;
    const double h = std::max(meanSize, 1e-300);
    const double tol = 1e-6 * h;
    auto key = [&](long i, long j, long k) { return (i * 73856093) ^ (j * 19349663) ^ (k * 83492791); };
    auto cellOf = [&](scalar v, scalar lo) { return long(std::floor((double(v) - double(lo)) / h)); };
    std::unordered_map<long, std::vector<label>> grid;
    for (label j = 0; j < nPoly; ++j) {
        const Box& b = nbBox[j];
        for (long i0 = cellOf(b.lo.x, all.lo.x); i0 <= cellOf(b.hi.x, all.lo.x); ++i0)
            for (long j0 = cellOf(b.lo.y, all.lo.y); j0 <= cellOf(b.hi.y, all.lo.y); ++j0)
                for (long k0 = cellOf(b.lo.z, all.lo.z); k0 <= cellOf(b.hi.z, all.lo.z); ++k0)
                    grid[key(i0, j0, k0)].push_back(j);
    }

    std::vector<Overlap> out;
    std::vector<label> cand;
    const bool pIsSource = &p < &nb;  // both are entries of mesh.patches
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const std::vector<Vec3> poly = facePoints(mesh, f);
        Box b = bounds(poly);
        // Outside the bins altogether: no candidates (keeps the bin range
        // finite for far images).
        if (b.lo.x > all.hi.x + tol || b.hi.x < all.lo.x - tol || b.lo.y > all.hi.y + tol || b.hi.y < all.lo.y - tol ||
            b.lo.z > all.hi.z + tol || b.hi.z < all.lo.z - tol) {
            continue;
        }
        cand.clear();
        for (long i0 = cellOf(b.lo.x - tol, all.lo.x); i0 <= cellOf(b.hi.x + tol, all.lo.x); ++i0)
            for (long j0 = cellOf(b.lo.y - tol, all.lo.y); j0 <= cellOf(b.hi.y + tol, all.lo.y); ++j0)
                for (long k0 = cellOf(b.lo.z - tol, all.lo.z); k0 <= cellOf(b.hi.z + tol, all.lo.z); ++k0) {
                    auto it = grid.find(key(i0, j0, k0));
                    if (it != grid.end()) cand.insert(cand.end(), it->second.begin(), it->second.end());
                }
        std::sort(cand.begin(), cand.end());
        cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
        const scalar magSf = mag(g.faceAreas[f]);
        const Vec3 n = g.faceAreas[f] / magSf;
        for (label j : cand) {
            const Box& c = nbBox[j];
            if (c.lo.x > b.hi.x + tol || c.hi.x < b.lo.x - tol || c.lo.y > b.hi.y + tol || c.hi.y < b.lo.y - tol ||
                c.lo.z > b.hi.z + tol || c.hi.z < b.lo.z - tol) {
                continue;
            }
            // OpenFOAM faceAreaWeightAMI clips the target face with the
            // prism of the source face along the two faces' mean normal
            // ("crude resultant norm") and measures the clipped part on
            // the target face: the overlap of the two faces projected
            // along that direction, over its cosine with either face
            // (the bisector makes the same angle with both).
            const Vec3 nt = polygonNormal(nbPoly[j]);
            Vec3 d = dot(n, nt) < 0 ? n - nt : n + nt;
            const scalar magD = mag(d);
            d = magD > scalar(1e-150) ? d / magD : n;
            const double a = overlapArea(poly, nbPoly[j], g.faceCentres[f], d) / std::abs(double(dot(d, n)));
            // OpenFOAM (faceAreaIntersect::tolerance) drops overlaps below
            // 1e-6 of the source face: the face of the owner patch (the
            // lower patch index), on both sides of the pair.
            const double magSrc = pIsSource ? double(magSf) : double(mag(g.faceAreas[nb.start + j]));
            if (a > 1e-6 * magSrc) out.push_back({i, j, a});
        }
    }
    return out;
}

// AMI weights of patch p over the faces of its neighbour nb (whose points
// map to p's side by `toThisSide`): for each face of p, the faces of nb it
// overlaps and the overlap areas normalised by their sum (OpenFOAM
// faceAreaWeightAMI, conformal normalisation), plus the covered fraction
// sum(areas)/|Sf|.
// With periodic images (cyclicPeriodicAMI), the overlaps with each image
// in turn; `image` gives the image of each overlap.
struct AmiWeights {
    std::vector<label> offsets{0}, faces, image;
    std::vector<scalar> weights, coverage;
};

template <class Map>
AmiWeights amiWeights(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                      const Map& toThisSide, const std::vector<PeriodicImage>& images = {PeriodicImage{}},
                      bool conformal = true) {
    std::vector<std::vector<std::pair<label, Overlap>>> perFace(static_cast<std::size_t>(p.size));
    for (std::size_t m = 0; m < images.size(); ++m)
        for (const Overlap& o : amiOverlaps(mesh, g, p, nb, toThisSide, images[m]))
            perFace[static_cast<std::size_t>(o.i)].push_back({static_cast<label>(m), o});
    AmiWeights w;
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        double magSf = mag(g.faceAreas[f]);
        double sum = 0;
        const std::size_t first = w.faces.size();
        for (const auto& [m, o] : perFace[static_cast<std::size_t>(i)]) {
            w.faces.push_back(o.j);
            w.image.push_back(m);
            w.weights.push_back(scalar(o.area));
            sum += o.area;
            if (o.faceArea > 0) magSf = o.faceArea;
        }
        const double denom = conformal ? sum : double(magSf);
        for (std::size_t k = first; k < w.weights.size(); ++k) w.weights[k] = scalar(w.weights[k] / denom);
        w.coverage.push_back(scalar(sum / double(magSf)));
        w.offsets.push_back(static_cast<label>(w.faces.size()));
    }
    return w;
}

Vec3 areaCentroid(const MeshGeometry& g, const Patch& p) {
    Vec3 s{0, 0, 0};
    scalar a = 0;
    for (label i = 0; i < p.size; ++i) {
        const scalar m = mag(g.faceAreas[p.start + i]);
        s += m * g.faceCentres[p.start + i];
        a += m;
    }
    return a > 0 ? s / a : s;
}

// Ghosts of a cyclicAMI patch: donors and weights from the face overlaps
// with the neighbour patch (moved to this side), and the patch weights and
// delta of OpenFOAM's cyclicAMIFvPatch (the neighbour's quantities
// AMI-interpolated). With lowWeightCorrection > 0, faces covered less than
// that fraction use their own cell (OpenFOAM's default values).
// The map of the neighbour side's points onto this side: x + shift for a
// translation (or none), the rotation about the rotation centre otherwise.
struct PointMap {
    bool isIdentity = true;
    Tensor R;
    Vec3 shift{0, 0, 0}, centre{0, 0, 0};
    Vec3 operator()(const Vec3& x) const { return isIdentity ? x + shift : centre + dot(R, x - centre); }
    Vec3 pointShift() const { return isIdentity ? shift : centre - dot(R, centre); }
};

PointMap pointMap(const MeshGeometry& g, const Patch& p, const Patch& nb, const Tensor& R, bool isIdentity) {
    const PatchCoupling& c = p.coupling;
    PointMap m;
    m.isIdentity = isIdentity;
    m.R = R;
    m.centre = c.rotationCentre;
    if (c.transform == "translational") {
        const Vec3 gap = areaCentroid(g, p) - areaCentroid(g, nb);
        m.shift = gap;
        if (c.hasSeparation) {
            m.shift = mag(gap - c.separation) <= mag(gap + c.separation) ? c.separation : -c.separation;
        }
    }
    return m;
}

// cyclicACMI (OpenFOAM cyclicACMIPolyPatch::tolerance_): the overlap
// fraction is kept within [tol, 1 - tol].
constexpr scalar acmiTolerance = 1e-10;
scalar acmiMask(scalar coverage) { return std::min(1 - acmiTolerance, std::max(acmiTolerance, coverage)); }

// A copy of the geometry with the face areas of two cyclicACMI patches
// before their scaling by the overlap (the AMI is computed on those).
MeshGeometry unscaledAcmiFaces(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb) {
    MeshGeometry u = g;
    Vec3 c;
    for (const Patch* q : {&p, &nb})
        for (label i = 0; i < q->size; ++i) faceCentreAndArea(mesh, q->start + i, c, u.faceAreas[q->start + i]);
    return u;
}

// The cyclicACMI ghosts differ from the cyclicAMI ones (cyclicACMIFvPatch):
// the weights are renormalised over the covered part (the overlap is in the
// face areas instead), a face without overlap interpolates to zero (no
// donor value; weight 1, so the ghost is never used), and the weight is 1
// where the interpolated neighbour distance is below the tolerance.
void addAmiGhosts(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb, const Tensor& R,
                  bool isIdentity, label tIndex, Couplings& cp,
                  const std::vector<PeriodicImage>& images = {PeriodicImage{}}) {
    const PatchCoupling& c = p.coupling;
    if (!c.amiPartner.empty()) {
        // v2412 createAMIFaces: one face of the neighbour per face, weight 1
        // (cyclicAMIFvPatch::makeWeights and ::delta with the 1-to-1 AMI;
        // the face areas are the split ones).
        if (static_cast<label>(c.amiPartner.size()) != p.size)
            throw std::logic_error("cyclicAMI patch " + p.name + ": split faces do not match");
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            const label fn = nb.start + c.amiPartner[i];
            const label o = mesh.owner[f], on = mesh.owner[fn];
            const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
            const Vec3 nn = g.faceAreas[fn] / mag(g.faceAreas[fn]);
            const Vec3 d = g.faceCentres[f] - g.cellCentres[o];
            const Vec3 dn = g.faceCentres[fn] - g.cellCentres[on];
            const scalar di = std::abs(dot(nf, d)), dni = std::abs(dot(nn, dn));
            cp.weight.push_back(dni / (di + dni));
            cp.delta.push_back(isIdentity ? d - dn : d - dot(R, dn));
            cp.ghostFace.push_back(f);
            cp.ghostTransform.push_back(tIndex);
            cp.donorCells.push_back(on);
            cp.donorWeights.push_back(1);
            cp.donorFaces.push_back(fn);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
        }
        return;
    }
    const bool acmi = p.type == "cyclicACMI";
    const PointMap toThisSide = pointMap(g, p, nb, R, isIdentity);
    if (cp.patchPointShift.empty()) cp.patchPointShift.assign(mesh.patches.size(), Vec3{0, 0, 0});
    cp.patchPointShift[static_cast<std::size_t>(&p - mesh.patches.data())] = toThisSide.pointShift();
    const bool periodic = p.type == "cyclicPeriodicAMI";
    // OpenFOAM since v2006 (cyclicPeriodicAMIPolyPatch::resetAMI) builds the
    // periodic AMI with requireMatch false: every image's weights are its
    // overlap areas over the face area (not over their sum), appended as
    // they are, so a face's weights add up to its covered fraction.
    // v2006 and v2012 do so with their default method, but normalise when the
    // patch asks for faceAreaWeightAMI.
    const PatchCoupling& ownerCoupling = &p < &nb ? p.coupling : nb.coupling;
    const bool conformal =
        !periodic || !io::esiSince(2006) || (!io::esiSince(2106) && ownerCoupling.amiMethod == "faceAreaWeightAMI");
    const AmiWeights w = amiWeights(mesh, g, p, nb, toThisSide, images, conformal);
    if (periodic) cp.donorPointShift.resize(cp.donorCells.size(), Vec3{0, 0, 0});
    // OpenFOAM since v2112 (cyclicAMIPolyPatch::interpolate): with a rotational
    // periodic patch, values of rank > 0 are interpolated in cylindrical
    // coordinates about its axis: each donor's value goes into the frame at
    // the neighbour face centre and back from the frame at this face's,
    // R(this) R(neighbour)^T, R(x) the columns (e_r, e_theta, e_axis). The
    // matrix coupling (component by component) has no such rotation.
    bool cylindrical = false;
    Vec3 cylAxis{}, cylOrigin{};
    if (periodic && io::esiSince(2112)) {
        for (const Patch& q : mesh.patches) {
            if (q.name != c.periodicPatch) continue;
            const Patch* qn = nullptr;
            for (const Patch& r : mesh.patches)
                if (r.name == q.coupling.neighbourPatch) qn = &r;
            bool parallel = true;
            if (qn) (void)forwardTransform(mesh, g, q, *qn, parallel);
            if (!parallel) {
                cylindrical = true;
                cylAxis = q.coupling.rotationAxis;
                cylOrigin = q.coupling.rotationCentre;
                if (!(mag(cylAxis) > 0))
                    io::refuse("cyclicPeriodicAMI", "patch " + p.name + ": periodicPatch " + q.name +
                                                        " has a rotation without rotationAxis");
                cylAxis = normalised(cylAxis);
            }
        }
    }
    auto cylFrame = [&](const Vec3& x, bool& ok) {
        Vec3 r = x - cylOrigin;
        r = r - cylAxis * dot(cylAxis, r);
        const scalar m = mag(r);
        ok = m >= scalar(1e-15);  // OpenFOAM's SMALL
        if (!ok) return identity();
        r = r / m;
        return rows(r, cross(cylAxis, r), cylAxis);  // R^T
    };
    if (cylindrical) cp.donorTransform.resize(cp.donorCells.size(), -1);
    const scalar lwc = acmi ? scalar(-1) : c.lowWeightCorrection;
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const label o = mesh.owner[f];
        const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
        const Vec3 d = g.faceCentres[f] - g.cellCentres[o];
        const label k0 = w.offsets[i], k1 = w.offsets[i + 1];
        const bool lowWeight = lwc > 0 && w.coverage[i] < lwc;
        if (!conformal && k0 < k1 && !lowWeight) cp.rawWeightGhosts.push_back(cp.nGhosts);
        if (acmi && k0 == k1) {
            // Uncovered: interpolates to zero (OpenFOAM's AMI with no weights).
            cp.uncoveredGhosts.push_back(cp.nGhosts);
            cp.donorCells.push_back(o);
            cp.donorWeights.push_back(0);
            cp.donorFaces.push_back(-1);
            cp.weight.push_back(1);
            cp.delta.push_back(d);
            cp.ghostFace.push_back(f);
            cp.ghostTransform.push_back(tIndex);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
            continue;
        }
        if (k0 == k1 && !lowWeight) {
            throw std::runtime_error("cyclicAMI patch " + p.name + ": face " + std::to_string(i) +
                                     " does not overlap the neighbour patch " + nb.name +
                                     " (set lowWeightCorrection to allow uncovered faces)");
        }
        Vec3 dn{0, 0, 0};
        scalar dni = 0;
        if (lowWeight) {
            // OpenFOAM's defaults: neighbour delta 0, neighbour normal
            // distance 1, own cell value.
            dni = 1;
            cp.donorCells.push_back(o);
            cp.donorWeights.push_back(1);
            cp.donorFaces.push_back(-1);
            if (periodic) cp.donorPointShift.push_back(Vec3{0, 0, 0});
            if (cylindrical) cp.donorTransform.push_back(-1);
        } else {
            for (label k = k0; k < k1; ++k) {
                const label fn = nb.start + w.faces[k];
                const label on = mesh.owner[fn];
                const Vec3 nn = g.faceAreas[fn] / mag(g.faceAreas[fn]);
                const Vec3 dk = g.faceCentres[fn] - g.cellCentres[on];
                Tensor Q = identity();
                if (cylindrical) {
                    bool okO = true, okN = true;
                    const Tensor RoT = cylFrame(g.faceCentres[f], okO), RnT = cylFrame(g.faceCentres[fn], okN);
                    if (!okO || !okN)
                        io::refuse("cyclicPeriodicAMI",
                                   "patch " + p.name + ": a face centre on the periodic rotation axis");
                    Q = mul(transpose(RoT), RnT);
                }
                // v2412: the neighbour deltas (vectors) interpolated in the
                // cylindrical frames too (cyclicAMIFvPatch::delta).
                dn += w.weights[k] * (cylindrical ? dot(Q, dk) : dk);
                dni += w.weights[k] * dot(nn, dk);
                cp.donorCells.push_back(on);
                cp.donorWeights.push_back(w.weights[k]);
                cp.donorFaces.push_back(fn);
                if (periodic) cp.donorPointShift.push_back(images[static_cast<std::size_t>(w.image[k])].shift());
                if (cylindrical) {
                    cp.donorTransform.push_back(static_cast<label>(cp.transforms.size()));
                    cp.transforms.push_back(Q);
                }
            }
        }
        const scalar di = dot(nf, d);
        cp.weight.push_back(acmi && dni < acmiTolerance ? scalar(1) : dni / (di + dni));
        cp.delta.push_back(isIdentity ? d - dn : d - dot(R, dn));
        cp.ghostFace.push_back(f);
        cp.ghostTransform.push_back(tIndex);
        cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
        ++cp.nGhosts;
    }
}

// cyclicPeriodicAMI (OpenFOAM cyclicPeriodicAMIPolyPatch::resetAMI): the
// owner patch starts from the stored number of periodic transforms
// (nTransforms) and appends the overlaps of further images of one side or
// the other until the average covered fractions of both patches are within
// matchTolerance of one. The side alternates when an image adds less than
// the previous one (or nothing); the stored number becomes the mean of the
// old one and the final position. Moving this side by the transform is the
// neighbour's image by its inverse, so both are images of the neighbour
// here: k = (neighbour moves) - (own moves). The neighbour patch uses the
// owner's images, inverted.
template <class Find, class Map>
std::vector<PeriodicImage> periodicImages(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                                          const Find& findPatch, const Map& toThisSide) {
    const PatchCoupling& c = p.coupling;
    const std::string& name = c.periodicPatch;
    const label pi = findPatch(name);
    if (pi < 0)
        throw std::runtime_error("cyclicPeriodicAMI patch " + p.name + ": periodicPatch '" + name + "' not found");
    const Patch& per = mesh.patches[static_cast<std::size_t>(pi)];
    const label qi = findPatch(per.coupling.neighbourPatch);
    // The periodic patch gives only its transform: a cyclic or a cyclicAMI
    // (coupledPolyPatch::forwardT in OpenFOAM).
    if ((per.type != "cyclic" && per.type != "cyclicAMI") || qi < 0) {
        io::refuse("cyclicPeriodicAMI",
                   "patch " + p.name + ": periodicPatch " + name + " is not a cyclic or cyclicAMI patch");
    }
    const Patch& perNb = mesh.patches[static_cast<std::size_t>(qi)];
    PeriodicImage base;
    bool isIdentity = true;
    base.R = forwardTransform(mesh, g, per, perNb, isIdentity);
    base.rotational = !isIdentity;
    base.centre = per.coupling.rotationCentre;
    if (isIdentity) {
        base.separation = areaCentroid(g, perNb) - areaCentroid(g, per);
        if (per.coupling.hasSeparation) base.separation = per.coupling.separation;
        if (!(mag(base.separation) > 0))
            throw std::runtime_error("cyclicPeriodicAMI patch " + p.name + ": periodicPatch " + name +
                                     " has no period");
    }
    auto image = [&](int k) {
        PeriodicImage im = base;
        im.k = k;
        return im;
    };

    // The stored count as it was before this geometry: building the
    // couplings again for the same points gives the same images.
    std::size_t h = 1469598103934665603ull;
    for (const Patch* q : {&p, &nb})
        for (label i = 0; i < q->size; ++i)
            for (const Vec3& x : facePoints(mesh, q->start + i))
                for (scalar v : {x.x, x.y, x.z}) h = (h ^ std::hash<scalar>{}(v)) * 1099511628211ull;
    if (!c.hasGeometryHash || c.geometryHash != h) {
        c.nTransformsIn = c.nTransforms;
        c.geometryHash = h;
        c.hasGeometryHash = true;
    }
    int nT = c.nTransformsIn;
    if (c.nSectors > 0) {
        if (nT > c.nSectors / 2) {
            nT -= c.nSectors;
        } else if (nT < -c.nSectors / 2) {
            nT += c.nSectors;
        }
    }
    const int a0 = nT > 0 ? nT : 0, b0 = nT < 0 ? -nT : 0;

    std::vector<double> srcArea(static_cast<std::size_t>(p.size), 0), tgtArea(static_cast<std::size_t>(nb.size), 0);
    // (v2412 overlaps carry the AMI's own area of p's face.)
    std::vector<double> srcMag(static_cast<std::size_t>(p.size), 0);
    auto add = [&](int k) {
        for (const Overlap& o : amiOverlaps(mesh, g, p, nb, toThisSide, image(k))) {
            srcArea[static_cast<std::size_t>(o.i)] += o.area;
            tgtArea[static_cast<std::size_t>(o.j)] += o.area;
            if (o.faceArea > 0) srcMag[static_cast<std::size_t>(o.i)] = o.faceArea;
        }
    };
    auto average = [&](const Patch& q, const std::vector<double>& area) {
        double s = 0;
        for (label i = 0; i < q.size; ++i) {
            const double m = &q == &p && srcMag[static_cast<std::size_t>(i)] > 0
                                 ? srcMag[static_cast<std::size_t>(i)]
                                 : double(mag(g.faceAreas[q.start + i]));
            s += area[static_cast<std::size_t>(i)] / m;
        }
        return q.size > 0 ? s / q.size : 0.0;
    };
    std::vector<PeriodicImage> images{image(b0 - a0)};
    add(b0 - a0);
    double srcSum = average(p, srcArea), tgtSum = average(nb, tgtArea);
    bool direction = nT >= 0;
    double srcSumDiff = 0;
    const int nTOld = nT;
    int ownMoves = a0, nbMoves = b0, iter = 0;
    const double tol = c.matchTolerance;
    while (iter < c.maxIter && (1 - srcSum > tol || 1 - tgtSum > tol)) {
        if (direction) {
            ++ownMoves;
            images.push_back(image(b0 - ownMoves));
        } else {
            ++nbMoves;
            images.push_back(image(nbMoves - a0));
        }
        add(images.back().k);
        const double srcSumNew = average(p, srcArea);

        const double srcSumDiffNew = srcSumNew - srcSum;
        if (srcSumDiffNew < srcSumDiff || srcSumDiffNew < 1e-15) {
            direction = !direction;
            srcSumDiff = srcSumDiffNew;
        }
        srcSum = srcSumNew;
        tgtSum = average(nb, tgtArea);
        nT += direction ? +1 : -1;
        ++iter;
    }
    nT = (nT + nTOld) / 2;
    // (OpenFOAM reports a serious error when maxIter is reached, and goes on.)
    c.nTransforms = nT;
    return images;
}

}  // namespace

bool Couplings::weighted() const {
    for (label g = 0; g < nGhosts; ++g) {
        const label n = donorOffsets[g + 1] - donorOffsets[g];
        if (n > 1) return true;
        if (n == 1 && donorWeights[donorOffsets[g]] != scalar(1)) return true;
    }
    return false;
}

bool isCoupledPatchType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI";
}

Tensor rotationAbout(const Vec3& axisIn, scalar angle) {
    const Vec3 a = normalised(axisIn);
    const scalar c = std::cos(angle), s = std::sin(angle);
    const Tensor T = outer(a, a);
    const Tensor S(0, -a.z, a.y, a.z, 0, -a.x, -a.y, a.x, 0);
    return T + c * (identity() - T) + s * S;
}

Tensor rotationOnto(const Vec3& n1, const Vec3& n2) {
    const scalar s = dot(n1, n2);
    const Vec3 n3 = cross(n1, n2);
    const scalar m = magSqr(n3);
    if (m > scalar(1e-15)) {
        return s * identity() + (1 - s) * outer(n3, n3) / m + (outer(n2, n1) - outer(n1, n2));
    }
    if (s < 0) return identity() + 2 * outer(n1, n2);
    return identity();
}

std::vector<std::pair<label, scalar>> acmiFaceScales(const PolyMesh& mesh, const MeshGeometry& g) {
    std::vector<std::pair<label, scalar>> out;
    auto findPatch = [&](const std::string& name) -> const Patch* {
        for (const Patch& q : mesh.patches)
            if (q.name == name) return &q;
        return nullptr;
    };
    for (const Patch& p : mesh.patches) {
        if (p.type != "cyclicACMI") continue;
        const Patch* nb = findPatch(p.coupling.neighbourPatch);
        const Patch* no = findPatch(p.coupling.nonOverlapPatch);
        if (!nb || nb->type != "cyclicACMI") {
            throw std::runtime_error("cyclicACMI patch " + p.name + ": neighbourPatch '" + p.coupling.neighbourPatch +
                                     "' is not a cyclicACMI patch");
        }
        if (!no || no->size != p.size) {
            throw std::runtime_error("cyclicACMI patch " + p.name + ": nonOverlapPatch '" + p.coupling.nonOverlapPatch +
                                     "' not found or of a different size");
        }
        // OpenFOAM v2412 scales the overlap mask by scale(t) at every time
        // step (opening or closing the coupling); running with the fixed
        // geometric overlap would give a different answer.
        bool isIdentity = true;
        const Tensor R = forwardTransform(mesh, g, p, *nb, isIdentity);
        const AmiWeights w = amiWeights(mesh, g, p, *nb, pointMap(g, p, *nb, R, isIdentity));
        // OpenFOAM v2412 `scale` of the owner (lower patch index; a scale
        // on the other half is ignored): the overlap clamped to [0, 1],
        // times the scale, kept within [tol, 1 - tol]
        // (cyclicACMIPolyPatch::updateAreas).
        const Patch& owner = &p < nb ? p : *nb;
        // (interFoam rescales the unscaled overlap itself, fv::AcmiScaling;
        // pimpleFoam and simpleFoam set acmiScaleValue at each time.)
        const bool scaled = static_cast<bool>(owner.coupling.acmiScale) && !acmiScaleAllowed();
        if (scaled && owner.coupling.acmiScaleValue < 0)
            io::refuse("cyclicACMIScale", "cyclicACMI patch " + owner.name +
                                              ": a time-varying scale is only supported by pimpleFoam, simpleFoam "
                                              "and interFoam");
        const scalar sc = owner.coupling.acmiScaleValue;
        // v1912: one mask within [tol, 1 - tol] for both faces. Since v2006
        // (cyclicACMIPolyPatch::scalePatchFaceAreas): the mask is the overlap
        // clamped to [0, 1] (or the scaled mask); the coupled face takes
        // max(tol, mask), its nonOverlapPatch face 1 - min(max(mask, tol),
        // 1 - tol), so a covered pair sums to 1 + tol.
        const bool v2412 = io::esiSince(2006);
        for (label i = 0; i < p.size; ++i) {
            const scalar cov = w.coverage[static_cast<std::size_t>(i)];
            const scalar m0 = std::min(scalar(1), std::max(scalar(0), cov));
            if (scaled || v2412) {
                const scalar m = scaled ? std::min(1 - acmiTolerance, std::max(acmiTolerance, sc * m0)) : m0;
                out.emplace_back(p.start + i, std::max(acmiTolerance, m));
                out.emplace_back(no->start + i, scalar(1) - std::min(std::max(m, acmiTolerance), 1 - acmiTolerance));
                continue;
            }
            const scalar m = acmiMask(cov);
            out.emplace_back(p.start + i, m);
            out.emplace_back(no->start + i, scalar(1) - m);
        }
    }
    return out;
}

namespace {
CaseLocal<bool> acmiScaleValue(false);  // per case (vela ensemble)
bool& acmiScaleFlag() { return acmiScaleValue.get(); }
}  // namespace

void allowAcmiScale(bool on) { acmiScaleFlag() = on; }
bool acmiScaleAllowed() { return acmiScaleFlag(); }
scalar acmiMaskTolerance() { return acmiTolerance; }

std::vector<scalar> acmiOverlapMask(const PolyMesh& mesh, const MeshGeometry& g, label patchIndex) {
    const Patch& p = mesh.patches.at(static_cast<std::size_t>(patchIndex));
    const Patch* nb = nullptr;
    for (const Patch& q : mesh.patches)
        if (q.name == p.coupling.neighbourPatch) nb = &q;
    if (p.type != "cyclicACMI" || !nb || nb->type != "cyclicACMI")
        throw std::runtime_error("patch " + p.name + ": not a cyclicACMI pair");
    bool isIdentity = true;
    const Tensor R = forwardTransform(mesh, g, p, *nb, isIdentity);
    const AmiWeights w = amiWeights(mesh, g, p, *nb, pointMap(g, p, *nb, R, isIdentity));
    std::vector<scalar> m(static_cast<std::size_t>(p.size));
    for (label i = 0; i < p.size; ++i)
        m[static_cast<std::size_t>(i)] = acmiMask(w.coverage[static_cast<std::size_t>(i)]);
    return m;
}

std::vector<scalar> acmiNonOverlapWeights(const PolyMesh& mesh) {
    std::vector<char> nonOverlap(mesh.patches.size(), 0);
    bool any = false;
    for (const Patch& p : mesh.patches) {
        if (p.type != "cyclicACMI") continue;
        any = true;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
            if (mesh.patches[q].name == p.coupling.nonOverlapPatch) nonOverlap[q] = 1;
    }
    if (!any) return {};
    MeshGeometry g;
    g.faceCentres.resize(static_cast<std::size_t>(mesh.nFaces()));
    g.faceAreas.resize(g.faceCentres.size());
    for (label f = 0; f < mesh.nFaces(); ++f) faceCentreAndArea(mesh, f, g.faceCentres[f], g.faceAreas[f]);
    const label nIn = mesh.nInternalFaces();
    std::vector<scalar> w(static_cast<std::size_t>(mesh.nFaces() - nIn), scalar(1));
    std::vector<char> isNonOverlapFace(w.size(), 0);
    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
        if (!nonOverlap[q]) continue;
        const Patch& p = mesh.patches[q];
        for (label i = 0; i < p.size; ++i) isNonOverlapFace[static_cast<std::size_t>(p.start + i - nIn)] = 1;
    }
    for (const auto& [f, s] : acmiFaceScales(mesh, g)) {
        const std::size_t b = static_cast<std::size_t>(f - nIn);
        if (isNonOverlapFace[b]) w[b] = s;
    }
    return w;
}

AmiPatchWeights amiPatchWeights(const PolyMesh& mesh, const MeshGeometry& g, label patchIndex) {
    const Patch& p = mesh.patches[static_cast<std::size_t>(patchIndex)];
    const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                 [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
    if (it == mesh.patches.end())
        throw std::runtime_error("patch " + p.name + ": neighbourPatch '" + p.coupling.neighbourPatch + "' not found");
    bool isIdentity = true;
    const Tensor R = forwardTransform(mesh, g, p, *it, isIdentity);
    const PointMap map = pointMap(g, p, *it, R, isIdentity);
    if (!isIdentity || mag(map.shift) != 0)
        throw std::logic_error("amiPatchWeights: transformed cyclicAMI patch " + p.name);
    const AmiWeights w = amiWeights(mesh, g, p, *it, map);
    AmiPatchWeights out;
    out.offsets = w.offsets;
    out.faces = w.faces;
    out.weights.assign(w.weights.begin(), w.weights.end());
    return out;
}

std::vector<scalar> acmiAreaFractions(const PolyMesh& mesh) {
    bool any = false;
    for (const Patch& p : mesh.patches) any = any || p.type == "cyclicACMI";
    if (!any) return {};
    MeshGeometry g;
    g.faceCentres.resize(static_cast<std::size_t>(mesh.nFaces()));
    g.faceAreas.resize(g.faceCentres.size());
    for (label f = 0; f < mesh.nFaces(); ++f) faceCentreAndArea(mesh, f, g.faceCentres[f], g.faceAreas[f]);
    const label nIn = mesh.nInternalFaces();
    std::vector<scalar> fr(static_cast<std::size_t>(mesh.nFaces() - nIn), scalar(-1));
    for (const auto& [f, s] : acmiFaceScales(mesh, g)) fr[static_cast<std::size_t>(f - nIn)] = s;
    return fr;
}

AmiFaceStats amiFaceStats(const PolyMesh& mesh, const MeshGeometry& g, label patchIndex) {
    const Patch& p = mesh.patches[static_cast<std::size_t>(patchIndex)];
    const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                 [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
    if (it == mesh.patches.end())
        throw std::runtime_error("patch " + p.name + ": neighbourPatch '" + p.coupling.neighbourPatch + "' not found");
    const Patch& nb = *it;
    bool isIdentity = true;
    const Tensor R = forwardTransform(mesh, g, p, nb, isIdentity);
    const AmiWeights w = amiWeights(mesh, g, p, nb, pointMap(g, p, nb, R, isIdentity));
    AmiFaceStats st;
    for (label i = 0; i < p.size; ++i) {
        st.weightSum.push_back(double(w.coverage[i]));
        st.nNeighbours.push_back(w.offsets[i + 1] - w.offsets[i]);
    }
    return st;
}

double polygonOverlapArea(const std::vector<Vec3>& a, const std::vector<Vec3>& b, const Vec3& o, const Vec3& n) {
    return overlapArea(a, b, o, n);
}

// The number of ghosts kept for a nonConformalCyclic patch on a moving mesh
// (stitched again at every move, with a changing number of faces): the
// face fields keep their size, the faces beyond the stitched ones are
// placeholders. VELA_NCC_GHOST_FACTOR (default 4) per original face of
// both sides.
label nonConformalGhostCapacity(label nOrig, label nNbrOrig) {
    label factor = 4;
    if (const char* e = std::getenv("VELA_NCC_GHOST_FACTOR"); e && *e) factor = std::max(1, std::atoi(e));
    return factor * (nOrig + nNbrOrig) + 64;
}

namespace {

label patchIndex(const PolyMesh& mesh, const std::string& name) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == name) return static_cast<label>(i);
    return -1;
}

// After the stitched faces of a moving nonConformalCyclic patch:
// placeholders up to the patch's capacity, faces of negligible area at its
// original patch's first face, left out of the cells' face lists and the
// matrices (ghostPlaceholder). (The original patch's nonConformalError
// faces are boundary faces: FvMesh.)
void addMovingNonConformalGhosts(const PolyMesh& mesh, const MeshGeometry& g, label pi, label ni, Couplings& cp,
                                 std::vector<std::pair<label, std::pair<Vec3, Vec3>>>& ownGeometry) {
    const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
    const Patch& np = mesh.patches[static_cast<std::size_t>(ni)];
    const label oi = patchIndex(mesh, p.coupling.originalPatch), noi = patchIndex(mesh, np.coupling.originalPatch);
    if (oi < 0 || noi < 0)
        throw std::runtime_error("nonConformalCyclic patch " + p.name + ": original patches not found");
    const Patch& op = mesh.patches[static_cast<std::size_t>(oi)];
    const Patch& nop = mesh.patches[static_cast<std::size_t>(noi)];
    const label n = cp.stitchedPatchSize[static_cast<std::size_t>(pi)];
    const label capacity = nonConformalGhostCapacity(op.size, nop.size);
    if (n > capacity)
        throw std::runtime_error("nonConformalCyclic patch " + p.name + ": " + std::to_string(n) +
                                 " stitched faces, more than the " + std::to_string(capacity) +
                                 " kept for a moving mesh; raise VELA_NCC_GHOST_FACTOR");
    if (op.size == 0) return;
    const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
    cp.ghostPlaceholder.resize(static_cast<std::size_t>(cp.nGhosts), 0);
    const label f = op.start;
    const label o = mesh.owner[static_cast<std::size_t>(f)];
    const Vec3 Cf = g.faceCentres[static_cast<std::size_t>(f)];
    const Vec3 d = Cf - g.cellCentres[static_cast<std::size_t>(o)];
    const Vec3 Sf = d * (rootVSmall / std::max(mag(d), rootVSmall));
    for (label k = n; k < capacity; ++k) {
        ownGeometry.push_back({cp.nGhosts, {Sf, Cf}});
        cp.weight.push_back(scalar(0.5));
        cp.delta.push_back(scalar(2) * d);
        cp.ghostFace.push_back(f);
        cp.ghostTransform.push_back(-1);
        cp.donorCells.push_back(o);
        cp.donorWeights.push_back(1);
        cp.donorFaces.push_back(f);
        cp.ghostPlaceholder.push_back(1);
        cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
        ++cp.nGhosts;
    }
}

// The ghosts of an OpenFOAM 13 nonConformalCyclic patch (stitched by
// computeGeometry): one per stitched face, whose neighbour is the cell of
// the same face of the neighbour patch. Delta and weights as OpenFOAM 13's
// cyclicFvPatch::delta and nonConformalCoupledFvPatch::makeWeights.
void addNonConformalGhosts(const PolyMesh& mesh, const MeshGeometry& g, label pi, label ni, Couplings& cp,
                           std::vector<std::pair<label, std::pair<Vec3, Vec3>>>& ownGeometry) {
    const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
    if (!g.stitch || ni < 0)
        throw std::runtime_error("nonConformalCyclic patch " + p.name + ": the mesh was not stitched");
    const ncc::StitchResult& st = *g.stitch;
    const auto& faces = st.polyFaces[static_cast<std::size_t>(pi)];
    const auto& nbrFaces = st.polyFaces[static_cast<std::size_t>(ni)];
    if (faces.size() != nbrFaces.size())
        throw std::runtime_error("nonConformalCyclic patch " + p.name + ": stitched face counts differ");
    auto v = [](const ncc::D3& a) { return Vec3(scalar(a.x), scalar(a.y), scalar(a.z)); };
    cp.patchGhostStart[static_cast<std::size_t>(pi)] = cp.nGhosts;
    if (cp.stitchedPatchSize.empty()) cp.stitchedPatchSize.assign(mesh.patches.size(), -1);
    cp.stitchedPatchSize[static_cast<std::size_t>(pi)] = static_cast<label>(faces.size());
    // The couple's transform (neighbour -> this side): vectors across a
    // rotational couple turn with it (cyclicFvPatch::delta, the ghost values)
    const ncc::NccTransform tr = nonConformalTransform(p);
    label tIndex = -1;
    if (tr.rotates) {
        tIndex = static_cast<label>(cp.transforms.size());
        cp.transforms.push_back(Tensor(scalar(tr.T.x.x), scalar(tr.T.x.y), scalar(tr.T.x.z), scalar(tr.T.y.x),
                                       scalar(tr.T.y.y), scalar(tr.T.y.z), scalar(tr.T.z.x), scalar(tr.T.z.y),
                                       scalar(tr.T.z.z)));
    }
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const label f = faces[k], fn = nbrFaces[k];
        const label o = mesh.owner[static_cast<std::size_t>(f)], on = mesh.owner[static_cast<std::size_t>(fn)];
        const Vec3 Sf = v(st.Sf[static_cast<std::size_t>(pi)][k]), Cf = v(st.Cf[static_cast<std::size_t>(pi)][k]);
        const Vec3 nSf = v(st.Sf[static_cast<std::size_t>(ni)][k]), nCf = v(st.Cf[static_cast<std::size_t>(ni)][k]);
        const Vec3 d = Cf - g.cellCentres[static_cast<std::size_t>(o)];     // coupledFvPatch::delta
        const Vec3 dn = nCf - g.cellCentres[static_cast<std::size_t>(on)];  // the neighbour's
        // OpenFOAM 13 vSmall (DBL_MIN) and rootVSmall
        const scalar vs = scalar(ncc::kVSmall), rootVs = scalar(std::sqrt(ncc::kVSmall));
        const scalar magSf = std::max(mag(Sf), rootVs);
        const scalar ndo = dot(Sf / magSf, d);
        const scalar ndn = dot(nSf / (mag(nSf) + vs), dn);
        scalar w;
        if (ndo > vs && ndn > vs) {
            w = ndn / (ndo + ndn);
        } else {
            const scalar mo = mag(d), mn = mag(dn);
            w = mn / (mo + mn);
        }
        ownGeometry.push_back({cp.nGhosts, {Sf, Cf}});
        cp.weight.push_back(w);
        if (tr.rotates) {
            const ncc::D3 rdn = tr.transform({double(dn.x), double(dn.y), double(dn.z)});
            cp.delta.push_back(d - Vec3(scalar(rdn.x), scalar(rdn.y), scalar(rdn.z)));
        } else {
            cp.delta.push_back(d - dn);
        }
        cp.ghostFace.push_back(f);
        cp.ghostTransform.push_back(tIndex);
        cp.donorCells.push_back(on);
        cp.donorWeights.push_back(1);
        cp.donorFaces.push_back(fn);
        cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
        ++cp.nGhosts;
    }
    if (p.coupling.stitchMoving) addMovingNonConformalGhosts(mesh, g, pi, ni, cp, ownGeometry);
}

}  // namespace

namespace {

Vec3 pointAverage(const std::vector<Vec3>& p) {
    Vec3 c{0, 0, 0};
    for (const Vec3& x : p) c += x;
    return c / scalar(p.size());
}

scalar boundingBoxGap(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
    Vec3 alo = a[0], ahi = a[0], blo = b[0], bhi = b[0];
    for (const Vec3& x : a) {
        alo = Vec3{std::min(alo.x, x.x), std::min(alo.y, x.y), std::min(alo.z, x.z)};
        ahi = Vec3{std::max(ahi.x, x.x), std::max(ahi.y, x.y), std::max(ahi.z, x.z)};
    }
    for (const Vec3& x : b) {
        blo = Vec3{std::min(blo.x, x.x), std::min(blo.y, x.y), std::min(blo.z, x.z)};
        bhi = Vec3{std::max(bhi.x, x.x), std::max(bhi.y, x.y), std::max(bhi.z, x.z)};
    }
    const scalar gx = std::max(blo.x - ahi.x, alo.x - bhi.x);
    const scalar gy = std::max(blo.y - ahi.y, alo.y - bhi.y);
    const scalar gz = std::max(blo.z - ahi.z, alo.z - bhi.z);
    return std::max(gx, std::max(gy, gz));
}

}  // namespace

FaceAreaWeights faceAreaWeights(const std::vector<std::vector<Vec3>>& src, const std::vector<std::vector<Vec3>>& tgt,
                                const FaceAreaWeightControls& controls) {
    auto areaOf = [](const std::vector<Vec3>& poly, const Vec3& o) {
        Vec3 a{0, 0, 0};
        for (std::size_t k = 0; k < poly.size(); ++k) a += 0.5 * cross(poly[k] - o, poly[(k + 1) % poly.size()] - o);
        return a;
    };
    const bool filter = controls.maxDistance2 > 0 || controls.minCosAngle > -1;
    std::vector<Vec3> tgtCentre, tgtNormal;
    if (filter) {
        for (const std::vector<Vec3>& poly : tgt) {
            const Vec3 c = pointAverage(poly);
            const Vec3 a = areaOf(poly, c);
            tgtCentre.push_back(c);
            tgtNormal.push_back(a / mag(a));
        }
    }
    FaceAreaWeights w;
    w.offsets.assign(1, 0);
    for (const std::vector<Vec3>& poly : src) {
        const Vec3 o = pointAverage(poly);
        const Vec3 a = areaOf(poly, o);
        const Vec3 n = a / mag(a);
        const scalar tol = 1e-6 * std::sqrt(mag(a));
        double sum = 0;
        const std::size_t first = w.weights.size();
        for (std::size_t j = 0; j < tgt.size(); ++j) {
            if (boundingBoxGap(poly, tgt[j]) > tol) continue;
            if (controls.maxDistance2 > 0) {
                const scalar d = dot(tgtCentre[j] - o, n);
                if (d * d >= controls.maxDistance2) continue;
            }
            if (controls.minCosAngle > -1 && dot(n, -tgtNormal[j]) <= controls.minCosAngle) continue;
            const double area = polygonOverlapArea(poly, tgt[j], o, n);
            if (area <= 0) continue;
            w.faces.push_back(static_cast<label>(j));
            w.weights.push_back(area);
            sum += area;
        }
        const double denom = controls.requireMatch ? sum : static_cast<double>(mag(a));
        for (std::size_t k = first; k < w.weights.size(); ++k) w.weights[k] /= denom;
        w.offsets.push_back(static_cast<label>(w.faces.size()));
    }
    return w;
}

AmiAddressing amiAddressing(const PolyMesh& mesh, const MeshGeometry& g, label patchIndex) {
    const Patch& p = mesh.patches.at(static_cast<std::size_t>(patchIndex));
    const Patch* nb = nullptr;
    for (const Patch& q : mesh.patches)
        if (q.name == p.coupling.neighbourPatch) nb = &q;
    if (!nb || p.type != "cyclicAMI" || nb->type != "cyclicAMI")
        throw std::runtime_error("patch " + p.name + ": not a cyclicAMI pair");
    bool isIdentity = true;
    const Tensor R = forwardTransform(mesh, g, p, *nb, isIdentity);
    const AmiWeights w = amiWeights(mesh, g, p, *nb, pointMap(g, p, *nb, R, isIdentity));
    AmiAddressing a;
    a.offsets = w.offsets;
    a.faces = w.faces;
    a.weights = w.weights;
    a.coverage = w.coverage;
    return a;
}

Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& g) { return buildCouplings(mesh, g, {}); }

namespace {
thread_local bool oversetPatchesAllowed = false;
}

void allowOversetPatches(bool allow) { oversetPatchesAllowed = allow; }

namespace {
thread_local bool movingStitchAllowed = false;
}

void allowMovingNonConformalStitch(bool allow) { movingStitchAllowed = allow; }
bool movingNonConformalStitchAllowed() { return movingStitchAllowed; }
namespace {
thread_local bool decomposedStitchAllowed = false;
}
void allowDecomposedNonConformalStitch(bool allow) { decomposedStitchAllowed = allow; }
bool decomposedNonConformalStitchAllowed() { return decomposedStitchAllowed; }

namespace {
bool movingRegionCouplesAllowed = false;
}

void allowMovingRegionCouples(bool allow) { movingRegionCouplesAllowed = allow; }
bool movingRegionCouplesAllowedNow() { return movingRegionCouplesAllowed; }

Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<char>& skip) {
    Couplings cp;
    const label np = static_cast<label>(mesh.patches.size());
    cp.patchGhostStart.assign(np, -1);
    cp.donorOffsets.push_back(0);

    auto findPatch = [&](const std::string& name) -> label {
        for (label i = 0; i < np; ++i)
            if (mesh.patches[i].name == name) return i;
        return -1;
    };

    for (const Patch& p : mesh.patches) {
        if (p.type == "overset" && !oversetPatchesAllowed) {
            io::refuse("overset", "patch " + p.name +
                                      " is of type overset: run the case with an overset solver (overPimpleDyMFoam, "
                                      "overBuoyantPimpleDyMFoam)");
        }
        for (const char* t : {"cyclicSlip", "cyclicRepeatAMI", "nonuniformTransformCyclic"}) {
            if (p.type == t) {
                io::refuse(
                    p.type,
                    "patch " + p.name + " is of type " + p.type +
                        ", which is not supported yet (cyclic, cyclicAMI, cyclicACMI and cyclicPeriodicAMI are)");
            }
        }
    }

    std::unordered_map<label, std::vector<PeriodicImage>> periodicOwnerImages;
    std::vector<std::pair<label, std::pair<Vec3, Vec3>>> ownGeometry;  // nonConformalCyclic ghosts
    for (label pi = 0; pi < np; ++pi) {
        const Patch& p = mesh.patches[pi];
        if (p.type == "nonConformalCyclic") {
            if (static_cast<std::size_t>(pi) < skip.size() && skip[pi]) continue;
            addNonConformalGhosts(mesh, g, pi, findPatch(p.coupling.neighbourPatch), cp, ownGeometry);
            continue;
        }
        if (!isCoupledPatchType(p.type)) continue;
        if (static_cast<std::size_t>(pi) < skip.size() && skip[pi]) continue;
        const label ni = findPatch(p.coupling.neighbourPatch);
        if (ni < 0) {
            throw std::runtime_error("patch " + p.name + " (" + p.type + "): neighbourPatch '" +
                                     p.coupling.neighbourPatch + "' not found");
        }
        const Patch& nb = mesh.patches[ni];
        if (nb.type != p.type || nb.coupling.neighbourPatch != p.name) {
            throw std::runtime_error("patch " + p.name + ": neighbour patch " + nb.name + " is not a matching " +
                                     p.type + " patch");
        }
        const bool ami = p.type != "cyclic";
        // cyclicACMI: transform and weights from the face areas before their
        // scaling by the overlap.
        const MeshGeometry* ga = &g;
        MeshGeometry unscaled;
        if (p.type == "cyclicACMI") {
            unscaled = unscaledAcmiFaces(mesh, g, p, nb);
            ga = &unscaled;
        }
        if (!ami && p.size != nb.size) {
            throw std::runtime_error("cyclic patch " + p.name + " has " + std::to_string(p.size) +
                                     " faces but its neighbour " + nb.name + " has " + std::to_string(nb.size));
        }
        bool isIdentity = true;
        const Tensor R = forwardTransform(mesh, *ga, p, nb, isIdentity);
        label tIndex = -1;
        if (!isIdentity) {
            tIndex = static_cast<label>(cp.transforms.size());
            cp.transforms.push_back(R);
        }

        cp.patchGhostStart[pi] = cp.nGhosts;
        if (ami) {
            std::vector<PeriodicImage> images{PeriodicImage{}};
            if (p.type == "cyclicPeriodicAMI") {
                // The owner (the lower index) replicates; the neighbour
                // uses the same images, inverted.
                if (pi < ni) {
                    images = periodicImages(mesh, g, p, nb, findPatch, pointMap(g, p, nb, R, isIdentity));
                    periodicOwnerImages[pi] = images;
                } else {
                    auto it = periodicOwnerImages.find(ni);
                    if (it != periodicOwnerImages.end()) {
                        images = it->second;
                    } else {
                        // The owner was skipped: its images, as it would make them.
                        bool idn = true;
                        const Tensor Rn = forwardTransform(mesh, *ga, nb, p, idn);
                        images = periodicImages(mesh, g, nb, p, findPatch, pointMap(g, nb, p, Rn, idn));
                    }
                    for (PeriodicImage& im : images) im.k = -im.k;
                }
            }
            addAmiGhosts(mesh, *ga, p, nb, R, isIdentity, tIndex, cp, images);
            continue;
        }
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, fn = nb.start + i;
            const label o = mesh.owner[f], on = mesh.owner[fn];
            const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
            const Vec3 nn = g.faceAreas[fn] / mag(g.faceAreas[fn]);
            const Vec3 d = g.faceCentres[f] - g.cellCentres[o];     // coupledFvPatch::delta
            const Vec3 dn = g.faceCentres[fn] - g.cellCentres[on];  // neighbour's
            // cyclicFvPatch::makeWeights and ::delta
            const scalar di = dot(nf, d), dni = dot(nn, dn);
            cp.weight.push_back(dni / (di + dni));
            cp.delta.push_back(isIdentity ? d - dn : d - dot(R, dn));
            cp.ghostFace.push_back(f);
            cp.ghostTransform.push_back(tIndex);
            cp.donorCells.push_back(on);
            cp.donorWeights.push_back(1);
            cp.donorFaces.push_back(fn);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
        }
    }
    if (!cp.donorPointShift.empty()) cp.donorPointShift.resize(cp.donorCells.size(), Vec3{0, 0, 0});
    if (!cp.ghostPlaceholder.empty()) cp.ghostPlaceholder.resize(static_cast<std::size_t>(cp.nGhosts), 0);
    if (!ownGeometry.empty()) {
        cp.ghostOwnGeometry.assign(static_cast<std::size_t>(cp.nGhosts), 0);
        cp.ghostSf.assign(static_cast<std::size_t>(cp.nGhosts), Vec3{});
        cp.ghostCf.assign(static_cast<std::size_t>(cp.nGhosts), Vec3{});
        for (const auto& [gi, sc] : ownGeometry) {
            cp.ghostOwnGeometry[static_cast<std::size_t>(gi)] = 1;
            cp.ghostSf[static_cast<std::size_t>(gi)] = sc.first;
            cp.ghostCf[static_cast<std::size_t>(gi)] = sc.second;
        }
    }
    if (!cp.donorTransform.empty()) cp.donorTransform.resize(cp.donorCells.size(), -1);
    return cp;
}

Tensor cyclicForwardTransform(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nbr,
                              bool& isIdentity) {
    return forwardTransform(mesh, g, p, nbr, isIdentity);
}

}  // namespace vela
