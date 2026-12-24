// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Polygon triangulation with OpenFOAM 13 polygonTriangulate semantics: the
// same ear choice (smallest interior angle), spanning triangles for
// self-intersecting polygons, edge numbering, and edge flips by triangle
// quality, so that a face splits into the same triangles.

#include "polygon_triangulate.hpp"

#include <algorithm>
#include <cmath>

#include "ncc_part.hpp"

namespace vela::ncc {

namespace {

constexpr double kPi = 3.14159265358979323846;

int fc(int i, int n) { return i == n - 1 ? 0 : i + 1; }
int rc(int i, int n) { return i ? i - 1 : n - 1; }

// OpenFOAM inplaceRotateList: element i moves to i + n.
template <class T>
void rotateList(T* p, int size, int n) {
    if (size == 0) return;
    int k = (size - n) % size;
    if (k < 0) k += size;
    std::reverse(p, p + k);
    std::reverse(p + k, p + size);
    std::reverse(p, p + size);
}

std::array<int, 3> sortedKey(const std::array<int, 3>& t) {
    std::array<int, 3> k = t;
    std::sort(k.begin(), k.end());
    return k;
}

// Points accessed through an index list (OpenFOAM UIndirectList).
struct Indirect {
    const D3* p;
    const int* idx;
    int n;
    const D3& operator[](int i) const { return p[idx[i]]; }
};

template <class Pts>
double triArea(const std::array<int, 3>& t, const Pts& ps, const D3& normal) {
    const D3& o = ps[t[0]];
    return dot(cross(ps[t[1]] - o, ps[t[2]] - o), normal);
}

template <class Pts>
double quality(const std::array<int, 3>& t, const Pts& ps, const D3& normal) {
    const double An = triArea(t, ps, normal);
    double PSqr = 0;
    for (int e = 0; e < 3; ++e) PSqr += magSqr(ps[t[e]] - ps[t[(e + 1) % 3]]);
    static const double equilateral = std::sqrt(3.0) / 12;
    return PSqr != 0 ? An / PSqr / equilateral : 0;
}

D3 perpendicular(const D3& v) {
    const D3 m = cmptMag(v);
    D3 u{};
    u[findMin3({m.x, m.y, m.z})] = 1;
    return cross(u, v);
}

template <class Pts>
bool edgesIntersect(int a0, int a1, int b0, int b1, const Pts& ps, const D3& normal) {
    const D3 &A0 = ps[a0], &A1 = ps[a1], &B0 = ps[b0], &B1 = ps[b1];
    const D3 cA = (A0 + A1) / 2, cB = (B0 + B1) / 2;
    const double rA = magSqr((A0 - A1) / 2), rB = magSqr((B0 - B1) / 2);
    if (magSqr(cA - cB) > rA + rB) return false;
    const D3 tau0 = perpendicular(normal);
    const D3 tau1 = cross(normal, tau0);
    const double a0x = dot(tau0, A0), a0y = dot(tau1, A0), a1x = dot(tau0, A1), a1y = dot(tau1, A1);
    const double b0x = dot(tau0, B0), b0y = dot(tau1, B0), b1x = dot(tau0, B1), b1y = dot(tau1, B1);
    // M = tensor2D(A0 - A1, B1 - B0).T()
    const double mxx = a0x - a1x, mxy = b1x - b0x, myx = a0y - a1y, myy = b1y - b0y;
    const double detM = mxx * myy - mxy * myx;
    // sign(detM)*cof(M) & (A0 - B0)
    const double s = sgn(detM);
    const double cxx = s * myy, cxy = s * -mxy, cyx = s * -myx, cyy = s * mxx;
    const double dx = a0x - b0x, dy = a0y - b0y;
    const double ux = cxx * dx + cxy * dy, uy = cyx * dx + cyy * dy;
    return 0 <= mn(ux, uy) && mx(ux, uy) <= std::fabs(detM);
}

template <class Pts>
int nIntersections(int e0, int e1, const Pts& ps, int n, const D3& normal) {
    int c = 0;
    for (int i = 0; i < n; ++i) {
        const int j = fc(i, n);
        // edge::commonVertex: any shared label
        if (e0 == i || e0 == j || e1 == i || e1 == j) continue;
        c += edgesIntersect(e0, e1, i, j, ps, normal);
    }
    return c;
}

template <class Pts>
double angle(int i, const Pts& ps, int n, const D3& normal) {
    const D3& o = ps[i];
    const D3 oa = ps[rc(i, n)] - o, ob = ps[fc(i, n)] - o;
    const D3 a = oa - normal * dot(normal, oa), b = ob - normal * dot(normal, ob);
    return std::atan2(dot(normal, cross(a, b)), dot(-a, b)) + kPi;
}

template <class Pts>
bool isEar(int i, const Pts& ps, int n, const D3& normal) {
    const D3& o = ps[i];
    const D3 oa = ps[rc(i, n)] - o, ob = ps[fc(i, n)] - o;
    // A = tensor(ob, oa, normal).T(): columns ob, oa, normal
    const T3 A{{ob.x, oa.x, normal.x}, {ob.y, oa.y, normal.y}, {ob.z, oa.z, normal.z}};
    const T3 T{cross(A.y, A.z), cross(A.z, A.x), cross(A.x, A.y)};
    const double detA = det(A);
    for (int j = fc(fc(i, n), n); j != rc(i, n); j = fc(j, n)) {
        // (p - o) & T: the vector times the tensor
        const D3 d = ps[j] - o;
        const D3 y{d.x * T.x.x + d.y * T.y.x + d.z * T.z.x, d.x * T.x.y + d.y * T.y.y + d.z * T.z.y,
                   d.x * T.x.z + d.y * T.y.z + d.z * T.z.z};
        if (y.x > 0 && y.y > 0 && y.x + y.y < detA) return false;
    }
    return true;
}

}  // namespace

void PolygonTriangulator::triangulate(const std::vector<D3>& ps) {
    const int n = int(ps.size());
    points_ = ps;
    triPoints_.assign(std::size_t(n - 2), {-1, -1, -1});
    triEdges_.assign(std::size_t(n - 2), {-1, -1, -1});
    edgeTris_.assign(std::size_t(2 * n - 3), {-1, -1});
    const D3 normal = normalised(polygonArea(ps));
    triangulate({points_.data(), n}, normal, {triPoints_.data(), n - 2}, {triEdges_.data(), n - 2},
                {edgeTris_.data(), 2 * n - 3}, false, true);
}

void PolygonTriangulator::triangulate(View<D3> points, const D3& normal, View<Tris> triPoints, View<Tris> triEdges,
                                      View<EdgeTri> edgeTris, bool simple, bool optimal) {
    if (simple)
        simpleTriangulate(points, normal, triPoints, triEdges, edgeTris, optimal);
    else
        complexTriangulate(points, normal, triPoints, triEdges, edgeTris, optimal);
}

void PolygonTriangulator::optimise(int trii, View<D3> points, const D3& normal, View<Tris> triPoints,
                                   View<Tris> triEdges, View<EdgeTri> edgeTris) {
    const Tris t = triPoints[trii];
    const double q = quality(t, points, normal);
    for (int te = 0; te < 3; ++te) {
        const int edgei = triEdges[trii][te];
        const EdgeTri& et = edgeTris[edgei];
        const int other = et.first == trii ? et.second : et.first;
        if (other == -1) continue;
        int ote = -1;
        for (int k = 0; k < 3; ++k)
            if (triEdges[other][k] == edgei) {
                ote = k;
                break;
            }
        const Tris ot = triPoints[other];
        const double oq = quality(ot, points, normal);
        const int piA = triPoints[trii][(te + 1) % 3], piB = triPoints[trii][(te + 2) % 3];
        const int piC = triPoints[other][(ote + 1) % 3], piD = triPoints[other][(ote + 2) % 3];
        const Tris f0{piA, piB, piD}, f1{piC, piD, piB};
        if (flipped_.count(sortedKey(f0)) || flipped_.count(sortedKey(f1))) continue;
        const double fq0 = quality(f0, points, normal), fq1 = quality(f1, points, normal);
        if (mn(q, oq) < mn(fq0, fq1)) {
            flipped_.insert(sortedKey(t));
            flipped_.insert(sortedKey(ot));
            const int eiA = triEdges[trii][(te + 1) % 3], eiB = triEdges[trii][(te + 2) % 3];
            const int eiC = triEdges[other][(ote + 1) % 3], eiD = triEdges[other][(ote + 2) % 3];
            triPoints[trii] = {piA, piB, piD};
            triEdges[trii] = {eiA, edgei, eiD};
            {
                EdgeTri& e = edgeTris[eiD];
                (e.first != other ? e.second : e.first) = trii;
            }
            triPoints[other] = {piC, piD, piB};
            triEdges[other] = {eiC, edgei, eiB};
            {
                EdgeTri& e = edgeTris[eiB];
                (e.first != trii ? e.second : e.first) = other;
            }
            optimise(trii, points, normal, triPoints, triEdges, edgeTris);
            optimise(other, points, normal, triPoints, triEdges, edgeTris);
            break;
        }
    }
}

void PolygonTriangulator::simpleTriangulate(View<D3> all, const D3& normal, View<Tris> triPoints, View<Tris> triEdges,
                                            View<EdgeTri> edgeTris, bool optimal) {
    const int n = all.size();
    for (int i = 0; i < triPoints.size(); ++i) triPoints[i] = {-1, -1, -1};
    for (int i = 0; i < triEdges.size(); ++i) triEdges[i] = {-1, -1, -1};
    for (int i = 0; i < edgeTris.size(); ++i) edgeTris[i] = {-1, -1};
    pointis_.resize(std::size_t(n));
    edges_.resize(std::size_t(n));
    angle_.resize(std::size_t(n));
    ear_.resize(std::size_t(n));
    for (int i = 0; i < n; ++i) {
        pointis_[std::size_t(i)] = i;
        edges_[std::size_t(i)] = i;
        angle_[std::size_t(i)] = angle(i, all, n, normal);
        ear_[std::size_t(i)] = isEar(i, all, n, normal);
    }
    for (int trii = 0; trii < triPoints.size(); ++trii) {
        const int m = int(pointis_.size());
        double minAngle = kVGreat;
        int mi = -1;
        for (int i = 0; i < m; ++i)
            if (ear_[std::size_t(i)] && minAngle > angle_[std::size_t(i)]) {
                minAngle = angle_[std::size_t(i)];
                mi = i;
            }
        if (mi == -1) {
            mi = 0;
            for (int i = 1; i < m; ++i)
                if (angle_[std::size_t(i)] < angle_[std::size_t(mi)]) mi = i;
        }
        int mi0 = rc(mi, m), mi1 = fc(mi, m);
        triPoints[trii] = {pointis_[std::size_t(mi0)], pointis_[std::size_t(mi)], pointis_[std::size_t(mi1)]};
        triEdges[trii] = {edges_[std::size_t(mi0)], edges_[std::size_t(mi)],
                          trii == triPoints.size() - 1 ? edges_[std::size_t(mi1)] : n + trii};
        for (int e = 0; e < 3; ++e) {
            EdgeTri& et = edgeTris[triEdges[trii][e]];
            (et.first != -1 ? et.second : et.first) = trii;
        }
        edges_[std::size_t(mi0)] = triEdges[trii][2];
        pointis_.erase(pointis_.begin() + mi);
        edges_.erase(edges_.begin() + mi);
        angle_.erase(angle_.begin() + mi);
        ear_.erase(ear_.begin() + mi);
        const int m1 = m - 1;
        const Indirect pts{all.p, pointis_.data(), m1};
        if (mi0 > mi) --mi0;
        angle_[std::size_t(mi0)] = angle(mi0, pts, m1, normal);
        ear_[std::size_t(mi0)] = isEar(mi0, pts, m1, normal);
        if (mi1 > mi) --mi1;
        angle_[std::size_t(mi1)] = angle(mi1, pts, m1, normal);
        ear_[std::size_t(mi1)] = isEar(mi1, pts, m1, normal);
        if (optimal) {
            flipped_.clear();
            optimise(trii, all, normal, triPoints, triEdges, edgeTris);
        }
    }
}

void PolygonTriangulator::partitionTriangulate(View<D3> points, const D3& normal, int spanPointi, int spanEdgei,
                                               View<Tris> triPoints, View<Tris> triEdges, View<EdgeTri> edgeTris,
                                               bool simple, bool optimal) {
    const int n = points.size();
    const int piA = (spanEdgei + 1) % n, piP = spanPointi, piB = spanEdgei;
    const int nA = (piP - piA + n) % n + 1;
    const int nB = (piB - piP + n) % n + 1;
    const int eiA = nA >= 3 ? n : piA;
    const int eiB = nB >= 3 ? n + (nA >= 3) : piP;
    const int eiE = piB;
    triPoints[0] = {piA, piP, piB};
    triEdges[0] = {eiA, eiB, eiE};
    rotateList(points.p, n, -piA);
    if (nA >= 3) {
        View<Tris> tp{triPoints.p + 1, nA - 2};
        View<Tris> te{triEdges.p + 1, nA - 2};
        View<EdgeTri> et{edgeTris.p, 2 * nA - 3};
        triangulate({points.p, nA}, normal, tp, te, et, simple, optimal);
        for (int t = 0; t < tp.size(); ++t)
            for (int& p : tp[t]) p = (p + piA) % n;
        for (int t = 0; t < te.size(); ++t)
            for (int& e : te[t]) e = e >= nA ? std::max(eiA, eiB) + e - nA + 1 : e == nA - 1 ? eiA : (piA + e) % n;
        for (int e = 0; e < et.size(); ++e) {
            if (et[e].first != -1) et[e].first += 1;
            if (et[e].second != -1) et[e].second += 1;
        }
    }
    if (nB >= 3) {
        View<Tris> tp{triPoints.p + (nA - 1), nB - 2};
        View<Tris> te{triEdges.p + (nA - 1), nB - 2};
        View<EdgeTri> et{edgeTris.p + (2 * nA - 3), 2 * nB - 3};
        triangulate({points.p + (nA - 1), nB}, normal, tp, te, et, simple, optimal);
        for (int t = 0; t < tp.size(); ++t)
            for (int& p : tp[t]) p = (p + piA + nA - 1) % n;
        for (int t = 0; t < te.size(); ++t)
            for (int& e : te[t])
                e = e >= nB ? std::max(eiA, eiB) + nA - 3 + e - nB + 1 : e == nB - 1 ? eiB : (piA + nA - 1 + e) % n;
        for (int e = 0; e < et.size(); ++e) {
            if (et[e].first != -1) et[e].first += nA - 1;
            if (et[e].second != -1) et[e].second += nA - 1;
        }
    }
    rotateList(points.p, n, piA);
    rotateList(edgeTris.p + (nA - 1), nA + nB - 3, -nA + 2);
    rotateList(edgeTris.p + (nA + nB - 2), nA + nB - 3, 1);
    rotateList(edgeTris.p, n, -n + piA);
    if (nA >= 3 && nB >= 3) {
        const int from = n + nA - 2, to = n + 1;
        const EdgeTri tmp = edgeTris[from];
        for (int i = from; i > to; --i) edgeTris[i] = edgeTris[i - 1];
        edgeTris[to] = tmp;
    }
    {
        EdgeTri& e = edgeTris[eiA];
        (e.first != -1 ? e.second : e.first) = 0;
    }
    {
        EdgeTri& e = edgeTris[eiB];
        (e.first != -1 ? e.second : e.first) = 0;
    }
    edgeTris[eiE] = {0, -1};
}

void PolygonTriangulator::complexTriangulate(View<D3> points, const D3& normal, View<Tris> triPoints,
                                             View<Tris> triEdges, View<EdgeTri> edgeTris, bool optimal) {
    const int n = points.size();
    for (int a0 = 0; a0 < n; ++a0) {
        const int a1 = fc(a0, n);
        for (int b0 = a0 + 2; b0 < (a0 == 0 ? n - 1 : n); ++b0) {
            const int b1 = fc(b0, n);
            if (!edgesIntersect(a0, a1, b0, b1, points, normal)) continue;
            std::array<std::pair<int, int>, 8> spans = {{{a0, b0},
                                                         {a1, b0},
                                                         {b0, a0},
                                                         {b1, a0},
                                                         {rc(a0, n), a0},
                                                         {fc(a1, n), a0},
                                                         {rc(b0, n), b0},
                                                         {fc(b1, n), b0}}};
            for (int i = 0; i < 8; ++i)
                for (int j = i + 1; j < 8; ++j)
                    if (spans[std::size_t(i)] == spans[std::size_t(j)]) spans[std::size_t(j)] = {-1, -1};
            double best = -kVGreat;
            int spanP = -1, spanE = -1;
            for (const auto& [pP, ei] : spans) {
                if (pP == -1 && ei == -1) continue;
                const int pA0 = rc(ei, n), pA = ei, pB = fc(ei, n), pB1 = fc(pB, n);
                const int net = -nIntersections(pA, pB, points, n, normal) +
                                (pP == pA0 ? -1 : +1) * nIntersections(pP, pA, points, n, normal) +
                                (pP == pB1 ? -1 : +1) * nIntersections(pP, pB, points, n, normal);
                if (net >= 0) continue;
                partitionTriangulate(points, normal, pP, ei, triPoints, triEdges, edgeTris, false, false);
                double negA = 0;
                for (int t = 0; t < triPoints.size(); ++t) {
                    const double a = triArea(triPoints[t], points, normal);
                    negA += a < 0 ? a : 0;
                }
                if (negA > best) {
                    best = negA;
                    spanP = pP;
                    spanE = ei;
                }
                if (best == 0) break;
            }
            if (spanP != -1) {
                partitionTriangulate(points, normal, spanP, spanE, triPoints, triEdges, edgeTris, false, optimal);
                return;
            }
        }
    }
    simpleTriangulate(points, normal, triPoints, triEdges, edgeTris, optimal);
}

}  // namespace vela::ncc
