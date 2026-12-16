// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// slidingInterface coupling as OpenFOAM v1912 computes it (written from the
// algorithm's description; arithmetic in OpenFOAM's operation order):
//  - projectPoints: slave points (in PrimitivePatch::localPointOrder, a
//    breadth-first walk over faceFaces) are projected along the slave point
//    normals onto the master faces (face::ray: fan triangles around the
//    face's point average, triangle::ray with the "visible" test), by a
//    walk towards the neighbour face nearest to the miss point and an
//    all-faces search whenever the walk revisits a face or found no
//    eligible miss. Integral matches pull misses within integralAdjTol onto
//    the nearest face point; then slave points merge into master points
//    (pointMergeTol), onto master edges, and master points onto slave edges.
//  - coupleInterface: points are added on master edges, inside master
//    faces and where slave edges cross master edges (plane through the
//    projected edge and the mean normal); the enriched patch (slave then
//    master faces with their edge points) is cut into faces by turning
//    left at every point; cut faces equal to a master or slave face modify
//    it, others are added (owner = lower cell; uncovered parts stay in
//    their patch); master/slave faces with cut faces go; faces around the
//    patches get the new edge points; slave points merged elsewhere go.
// Iteration orders of OpenFOAM's hash tables (labelHashSet tocs) are
// emulated, since they decide the numbering of the added points.

#include "sliding_interface.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <set>
#include <sstream>

#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

constexpr double kGreat = 1e15, kVSmall = 1e-300, kRootVSmall = 1e-150, kSmall = 1e-15;

struct V {
    double x = 0, y = 0, z = 0;
};
V operator+(const V& a, const V& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V operator-(const V& a, const V& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V operator*(double s, const V& a) { return {s * a.x, s * a.y, s * a.z}; }
V operator*(const V& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
V operator/(const V& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
double dot(const V& a, const V& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V cross(const V& a, const V& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double magSqr(const V& a) { return a.x * a.x + a.y * a.y + a.z * a.z; }
double mag(const V& a) { return std::sqrt(magSqr(a)); }
V normalised(const V& a) {
    const double s = mag(a);
    return s < kRootVSmall ? V{} : a / s;
}
V toV(const PPoint& p) { return {p[0], p[1], p[2]}; }
PPoint toP(const V& v) { return {v.x, v.y, v.z}; }

// PointHit.
struct Hit {
    bool hit = false;
    V pt;
    double dist = kGreat;
    bool eligible = false;
};

struct ObjectHit {
    bool hit = false;
    label obj = -1;
};

// OpenFOAM HashTable keyed by label (Hash<label> = the label): buckets of
// power-of-two count (at least 8), new entries at the bucket head, doubled
// when more than 0.8 full, clear() keeps the capacity.
template <class T>
class FoamHash {
public:
    explicit FoamHash(label requested = 0) {
        cap_ = canonical(requested);
        b_.assign(cap_, {});
    }
    static std::size_t canonical(label r) {
        if (r < 1) return 0;
        std::size_t p = 8;
        while (p < static_cast<std::size_t>(r)) p *= 2;
        return p;
    }
    const T* find(label k) const {
        if (!cap_) return nullptr;
        for (const auto& e : b_[idx(k)])
            if (e.first == k) return &e.second;
        return nullptr;
    }
    bool found(label k) const { return find(k) != nullptr; }
    bool insert(label k, const T& v = T()) {
        if (!cap_) resize(2);
        if (found(k)) return false;
        auto& bk = b_[idx(k)];
        bk.insert(bk.begin(), {k, v});
        ++n_;
        if (static_cast<double>(n_) / static_cast<double>(cap_) > 0.8) resize(2 * static_cast<label>(cap_));
        return true;
    }
    void clear() {
        for (auto& bk : b_) bk.clear();
        n_ = 0;
    }
    std::size_t size() const { return n_; }
    std::vector<std::pair<label, T>> items() const {
        std::vector<std::pair<label, T>> out;
        for (const auto& bk : b_) out.insert(out.end(), bk.begin(), bk.end());
        return out;
    }
    std::vector<label> toc() const {
        std::vector<label> out;
        for (const auto& bk : b_)
            for (const auto& e : bk) out.push_back(e.first);
        return out;
    }

private:
    std::size_t idx(label k) const { return static_cast<std::size_t>(static_cast<unsigned>(k)) & (cap_ - 1); }
    void resize(label req) {
        const std::size_t nc = canonical(req);
        std::vector<std::vector<std::pair<label, T>>> nb(nc);
        for (const auto& bk : b_)
            for (const auto& e : bk) {
                auto& t = nb[static_cast<std::size_t>(static_cast<unsigned>(e.first)) & (nc - 1)];
                t.insert(t.begin(), e);
            }
        b_.swap(nb);
        cap_ = nc;
    }
    std::size_t cap_ = 0, n_ = 0;
    std::vector<std::vector<std::pair<label, T>>> b_;
};
using FoamLabelSet = FoamHash<char>;

// ------------------------------------------------------------- geometry

// triangle::intersection, FULL_RAY, tol 0.
bool triIntersectFull(const V& a, const V& b, const V& c, const V& orig, const V& dir, V& pt) {
    const V e1 = b - a, e2 = c - a;
    const V pVec = cross(dir, e2);
    const double det = dot(e1, pVec);
    if (det > -kRootVSmall && det < kRootVSmall) return false;
    const double inv = 1.0 / det;
    const V tVec = orig - a;
    const double u = dot(tVec, pVec) * inv;
    if (u < -0.0 || u > 1.0 + 0.0) return false;
    const V qVec = cross(tVec, e1);
    const double v = dot(dir, qVec) * inv;
    if (v < -0.0 || u + v > 1.0 + 0.0) return false;
    pt = a + u * e1 + v * e2;
    return true;
}

// triangle::nearestPointClassify (the point only).
V triNearestPoint(const V& a, const V& b, const V& c, const V& p) {
    const V ab = b - a, ac = c - a, ap = p - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return a;
    const V bp = p - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        if ((d1 - d3) < kRootVSmall) return a;
        const double v = d1 / (d1 - d3);
        return a + v * ab;
    }
    const V cp = p - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        if ((d2 - d6) < kRootVSmall) return a;
        const double w = d2 / (d2 - d6);
        return a + w * ac;
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        if (((d4 - d3) + (d5 - d6)) < kRootVSmall) return b;
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return b + w * (c - b);
    }
    if ((va + vb + vc) < kRootVSmall) return (1.0 / 3.0) * (a + b + c);
    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom, w = vc * denom;
    return a + ab * v + ac * w;
}

// triangle::ray, algorithm VISIBLE, direction VECTOR.
Hit triRay(const V& a, const V& b, const V& c, const V& p, const V& q) {
    Hit inter;
    inter.pt = p;
    const V E0 = b - a, E1 = c - a;
    const V n = 0.5 * cross(E0, E1);
    const double area = mag(n);
    if (area < kVSmall) {
        inter.hit = false;
        inter.eligible = false;
        inter.pt = a;
        inter.dist = mag(a - p);
        return inter;
    }
    const V q1 = q / mag(q);
    V pInter;
    const bool hit = triIntersectFull(a, b, c, p, q1, pInter);
    if (!hit) {
        const V v = a - p;
        pInter = p + dot(q1, v) * q1;
    }
    const double dist = dot(q1, pInter - p);
    const bool eligible = dot(q1, 0.5 * cross(b - a, c - a)) < -kVSmall;
    if (hit && eligible) {
        inter.hit = true;
        inter.eligible = false;
        inter.pt = pInter;
        inter.dist = dist;
    } else {
        inter.hit = false;
        inter.eligible = eligible;
        inter.pt = triNearestPoint(a, b, c, p);
        inter.dist = mag(pInter - p);
    }
    return inter;
}

V pointAverage(const std::vector<label>& f, const std::vector<V>& P) {
    V s;
    for (label i : f) s = s + P[static_cast<std::size_t>(i)];
    return s / static_cast<double>(f.size());
}

// face::ray (VISIBLE): the fan triangles around the point average.
Hit faceRay(const std::vector<label>& f, const std::vector<V>& P, const V& p, const V& n) {
    const auto at = [&](label i) -> const V& { return P[static_cast<std::size_t>(i)]; };
    if (f.size() == 3) return triRay(at(f[0]), at(f[1]), at(f[2]), p, n);
    const V ctr = pointAverage(f, P);
    double nearestHitDist = kGreat, nearestMissDist = kGreat;
    bool eligible = false;
    Hit nearest;
    nearest.pt = p;
    const std::size_t nP = f.size();
    for (std::size_t i = 0; i < nP; ++i) {
        const V& next = at(f[(i + 1) % nP]);
        const Hit h = triRay(at(f[i]), next, ctr, p, n);
        if (h.hit) {
            if (std::abs(h.dist) < std::abs(nearestHitDist)) {
                nearestHitDist = h.dist;
                nearest.hit = true;
                nearest.eligible = false;
                nearest.pt = h.pt;
            }
        } else if (!nearest.hit) {
            if (h.eligible) {
                eligible = true;
                const double missDist = mag(p + h.dist * n - h.pt);
                if (missDist < nearestMissDist) {
                    nearestMissDist = missDist;
                    nearest.dist = h.dist;
                    nearest.pt = h.pt;
                }
            }
        }
    }
    if (nearest.hit) {
        nearest.dist = nearestHitDist;
    } else {
        nearest.hit = false;
        nearest.eligible = eligible;
    }
    return nearest;
}

// line::nearestDist(point).
Hit lineNearest(const V& a, const V& b, const V& p) {
    const V v = b - a, w = p - a;
    const double c1 = dot(v, w);
    if (c1 <= 0) return {false, a, mag(p - a), true};
    const double c2 = dot(v, v);
    if (c2 <= c1) return {false, b, mag(p - b), true};
    const double bb = c1 / c2;
    const V pb = a + bb * v;
    return {true, pb, mag(p - pb), false};
}

// plane(a, b, c).lineIntersect(line(s, e)).
double planeLineIntersect(const V& a, const V& b, const V& c, const V& s, const V& e) {
    const V origin = (a + b + c) / 3;
    const V l12 = a - b, l23 = b - c;
    V normal = cross(l12, l23);
    const double m = mag(normal);
    if (mag(l12) < kVSmall || mag(l23) < kVSmall || mag(c - a) < kVSmall || m < kVSmall)
        throw std::runtime_error("slidingInterface: degenerate cutting plane");
    normal = normal / m;
    const V dir = e - s;
    double denom = dot(dir, normal);
    denom = denom >= 0 ? denom + kVSmall : denom - kVSmall;
    return dot(origin - s, normal) / denom;
}

// face equality (face::compare != 0): the same points cyclically, in either direction.
bool sameFace(const std::vector<label>& a, const std::vector<label>& b) {
    const std::size_t n = a.size();
    if (n != b.size()) return false;
    if (n == 0) return true;
    for (std::size_t s = 0; s < n; ++s) {
        if (b[s] != a[0]) continue;
        bool fwd = true, bwd = true;
        for (std::size_t i = 0; i < n; ++i) {
            if (a[i] != b[(s + i) % n]) fwd = false;
            if (a[i] != b[(s + n - i) % n]) bwd = false;
        }
        if (fwd || bwd) return true;
    }
    return false;
}

std::vector<label> reverseFace(const std::vector<label>& f) {
    std::vector<label> r(f);
    if (r.size() > 2) std::reverse(r.begin() + 1, r.end());
    return r;
}

// ----------------------------------------------------------- patch data

struct ZonePatch {
    std::vector<std::vector<label>> faces;  // mesh point labels
    PrimitivePatch pp;
    std::vector<V> lp;  // local points
    std::vector<std::vector<label>> pointFaces;
    std::vector<V> pointNormals;
    std::map<label, label> meshPointMap;

    ZonePatch(std::vector<std::vector<label>> f, const std::vector<PPoint>& pts) : faces(std::move(f)), pp(faces) {
        for (label m : pp.meshPoints) lp.push_back(toV(pts[static_cast<std::size_t>(m)]));
        for (std::size_t i = 0; i < pp.meshPoints.size(); ++i) meshPointMap[pp.meshPoints[i]] = static_cast<label>(i);
        pointFaces.resize(pp.meshPoints.size());
        for (std::size_t f2 = 0; f2 < pp.localFaces.size(); ++f2)
            for (label v : pp.localFaces[f2]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f2));
    }
    std::size_t nPoints() const { return pp.meshPoints.size(); }
    std::size_t size() const { return faces.size(); }
    V edgeStart(std::size_t e) const { return lp[static_cast<std::size_t>(pp.edges[e][0])]; }
    V edgeEnd(std::size_t e) const { return lp[static_cast<std::size_t>(pp.edges[e][1])]; }
    void calcPointNormals(const std::vector<PPoint>& pts) {
        std::vector<V> fn;
        for (const auto& f : faces) fn.push_back(toV(faceUnitNormal(f, pts)));
        pointNormals.assign(nPoints(), V{});
        for (std::size_t p = 0; p < nPoints(); ++p) {
            V n;
            for (label f : pointFaces[p]) n = n + fn[static_cast<std::size_t>(f)];
            const double s = mag(n);
            pointNormals[p] = s < kRootVSmall ? V{} : n / s;
        }
    }
    // PrimitivePatch::localPointOrder.
    std::vector<label> localPointOrder() const {
        const std::size_t nF = faces.size();
        std::vector<char> visitedFace(nF, 0), visitedPoint(nPoints(), 0);
        std::vector<label> order;
        for (std::size_t f = 0; f < nF; ++f) {
            if (visitedFace[f]) continue;
            std::deque<label> q{static_cast<label>(f)};
            while (!q.empty()) {
                const label cur = q.front();
                q.pop_front();
                if (visitedFace[static_cast<std::size_t>(cur)]) continue;
                visitedFace[static_cast<std::size_t>(cur)] = 1;
                for (label p : pp.localFaces[static_cast<std::size_t>(cur)])
                    if (!visitedPoint[static_cast<std::size_t>(p)]) {
                        visitedPoint[static_cast<std::size_t>(p)] = 1;
                        order.push_back(p);
                    }
                for (label nb : pp.faceFaces[static_cast<std::size_t>(cur)])
                    if (!visitedFace[static_cast<std::size_t>(nb)]) q.push_back(nb);
            }
        }
        return order;
    }
};

std::string keyword(const std::string& key) {
    std::string s = "    " + key;
    const int pad = std::max(1, 16 - static_cast<int>(key.size()));
    s.append(static_cast<std::size_t>(pad), ' ');
    return s;
}

}  // namespace

void coupleSlidingInterface(SlidingCouple& c, const char* tool) {
    const PolyMesh& mesh = *c.mesh;
    const std::vector<PPoint>& pts = *c.points;
    const SlidingTolerances& T = c.tol;
    const label nOldPoints = static_cast<label>(pts.size());
    const label nOldFaces = mesh.nFaces();
    auto faceVec = [&](label f) { return std::vector<label>(mesh.face(f), mesh.face(f) + mesh.faceSize(f)); };

    std::vector<std::vector<label>> mf, sf;
    for (label f : c.masterFaces) mf.push_back(faceVec(f));
    for (label f : c.slaveFaces) sf.push_back(faceVec(f));
    ZonePatch M(mf, pts), S(sf, pts);
    S.calcPointNormals(pts);
    std::vector<V> P;
    P.reserve(pts.size());
    for (const PPoint& p : pts) P.push_back(toV(p));

    // ---- calcAttachedAddressing ----
    std::vector<label> masterFc, slaveFc;
    for (label f : c.masterFaces) masterFc.push_back(mesh.owner[static_cast<std::size_t>(f)]);
    for (label f : c.slaveFaces) slaveFc.push_back(mesh.owner[static_cast<std::size_t>(f)]);
    // mesh pointFaces (ascending faces).
    std::vector<std::vector<label>> meshPointFaces(pts.size());
    for (label f = 0; f < nOldFaces; ++f)
        for (label v : faceVec(f)) meshPointFaces[static_cast<std::size_t>(v)].push_back(f);
    FoamLabelSet stickOut(6 * static_cast<label>(std::max(M.size(), S.size())));
    auto stickOuts = [&](const ZonePatch& Z) {
        stickOut.clear();
        for (label p : Z.pp.meshPoints)
            for (label f : meshPointFaces[static_cast<std::size_t>(p)]) {
                const label z = c.faceZone[static_cast<std::size_t>(f)];
                if (z != c.masterZone && z != c.slaveZone) stickOut.insert(f);
            }
        return stickOut.toc();
    };
    const std::vector<label> masterStickOuts = stickOuts(M);
    const std::vector<label> slaveStickOuts = stickOuts(S);
    FoamHash<label> rpm(2 * static_cast<label>(S.nPoints()));
    FoamHash<std::array<label, 4>> cpepm(static_cast<label>(S.pp.edges.size()));

    // ---- projectPoints ----
    const std::size_t nMP = M.nPoints(), nSP = S.nPoints();
    std::vector<double> minMasterPointLength(nMP, kGreat), minMasterFaceLength(M.size(), kGreat);
    for (std::size_t e = 0; e < M.pp.edges.size(); ++e) {
        const double len = mag(M.edgeEnd(e) - M.edgeStart(e));
        for (label v : M.pp.edges[e])
            minMasterPointLength[static_cast<std::size_t>(v)] =
                std::min(minMasterPointLength[static_cast<std::size_t>(v)], len);
        for (label f : M.pp.edgeFaces[e])
            minMasterFaceLength[static_cast<std::size_t>(f)] =
                std::min(minMasterFaceLength[static_cast<std::size_t>(f)], len);
    }
    std::vector<double> minSlavePointLength(nSP, kGreat);
    for (std::size_t e = 0; e < S.pp.edges.size(); ++e) {
        const double len = mag(S.edgeEnd(e) - S.edgeStart(e));
        for (label v : S.pp.edges[e])
            minSlavePointLength[static_cast<std::size_t>(v)] =
                std::min(minSlavePointLength[static_cast<std::size_t>(v)], len);
    }

    // PrimitivePatch::projectPoints (slave onto master, along the slave point normals).
    std::vector<ObjectHit> faceHits(nSP);
    {
        std::vector<V> centres;
        for (const auto& f : M.faces) centres.push_back(pointAverage(f, P));
        label curFace = 0;
        const std::vector<label> order = S.localPointOrder();
        for (std::size_t k = 0; k < order.size(); ++k) {
            const auto l = static_cast<std::size_t>(order[k]);
            const V cur = S.lp[l];
            const V dir = S.pointNormals[l];
            std::vector<char> visited(M.size(), 0);
            bool doN = false, foundEligible = false;
            if (k == 0) {
                doN = true;
            } else {
                bool closer;
                do {
                    closer = false;
                    doN = false;
                    const Hit h = faceRay(M.faces[static_cast<std::size_t>(curFace)], P, cur, dir);
                    visited[static_cast<std::size_t>(curFace)] = 1;
                    if (h.hit) {
                        faceHits[l] = {true, curFace};
                        break;
                    }
                    if (h.eligible) {
                        foundEligible = true;
                        faceHits[l] = {false, curFace};
                    }
                    const V missPlane = cur + dir * h.dist;
                    const std::vector<label> nbrs = M.pp.faceFaces[static_cast<std::size_t>(curFace)];
                    const double sqrDistance = magSqr(missPlane - centres[static_cast<std::size_t>(curFace)]);
                    for (label nb : nbrs)
                        if (magSqr(missPlane - centres[static_cast<std::size_t>(nb)]) <= sqrDistance) {
                            closer = true;
                            curFace = nb;
                        }
                    if (visited[static_cast<std::size_t>(curFace)]) {
                        doN = true;
                        break;
                    }
                } while (closer);
            }
            if (doN || !foundEligible) {
                faceHits[l] = {false, -1};
                double minDistance = kGreat;
                for (std::size_t f = 0; f < M.size(); ++f) {
                    const Hit h = faceRay(M.faces[f], P, cur, dir);
                    if (h.hit) {
                        faceHits[l] = {true, static_cast<label>(f)};
                        curFace = static_cast<label>(f);
                        break;
                    }
                    if (h.eligible) {
                        const double missDist = mag(h.pt - cur);
                        if (missDist < minDistance) {
                            minDistance = missDist;
                            faceHits[l] = {false, static_cast<label>(f)};
                            curFace = static_cast<label>(f);
                        }
                    }
                }
            }
        }
    }
    auto masterFaceOf = [&](std::size_t sp) -> const std::vector<label>& {
        const label f = faceHits[sp].obj;
        if (f < 0) io::refuse(tool, "a slave point that projects onto no master face");
        return M.faces[static_cast<std::size_t>(f)];
    };

    std::vector<V> projected(nSP);
    for (std::size_t p = 0; p < nSP; ++p) {
        if (faceHits[p].hit) {
            const Hit h = faceRay(masterFaceOf(p), P, S.lp[p], S.pointNormals[p]);
            if (!h.hit) io::refuse(tool, "a projection that hits and then misses");
            projected[p] = h.pt;
        } else if (c.integral) {
            const Hit h = faceRay(masterFaceOf(p), P, S.lp[p], S.pointNormals[p]);
            const V nearPoint = h.pt;
            const V missPoint = S.lp[p] + S.pointNormals[p] * h.dist;
            const double mergeTol = T.integralAdjTol * minSlavePointLength[p];
            if (mag(nearPoint - missPoint) < mergeTol) {
                projected[p] = nearPoint;
                faceHits[p] = {true, faceHits[p].obj};
            } else {
                projected[p] = S.lp[p];
            }
        } else {
            projected[p] = S.lp[p];
        }
    }

    std::vector<label> slavePointPointHits(nSP, -1), masterPointPointHits(nMP, -1);
    for (std::size_t p = 0; p < nSP; ++p) {
        if (!faceHits[p].hit) continue;
        V& cur = projected[p];
        label mergePoint = -1;
        double mergeDist = kGreat;
        for (label hp : M.pp.localFaces[static_cast<std::size_t>(faceHits[p].obj)]) {
            const double d = mag(M.lp[static_cast<std::size_t>(hp)] - cur);
            const double mergeTol =
                T.pointMergeTol * std::min(minSlavePointLength[p], minMasterPointLength[static_cast<std::size_t>(hp)]);
            if (d < mergeTol && d < mergeDist) {
                mergePoint = hp;
                mergeDist = d;
            }
        }
        if (mergePoint > -1) {
            slavePointPointHits[p] = mergePoint;
            masterPointPointHits[static_cast<std::size_t>(mergePoint)] = static_cast<label>(p);
            cur = M.lp[static_cast<std::size_t>(mergePoint)];
        }
    }

    std::vector<label> slavePointEdgeHits(nSP, -1);
    for (std::size_t p = 0; p < nSP; ++p) {
        if (slavePointPointHits[p] >= 0) continue;
        if (faceHits[p].obj < 0) io::refuse(tool, "a slave point that projects onto no master face");
        const auto hf = static_cast<std::size_t>(faceHits[p].obj);
        const double mergeLength = std::min(minSlavePointLength[p], minMasterFaceLength[hf]);
        const double mergeTol = T.pointMergeTol * mergeLength;
        double minDistance = kGreat;
        for (label e : M.pp.faceEdges[hf]) {
            const Hit eh = lineNearest(M.edgeStart(static_cast<std::size_t>(e)), M.edgeEnd(static_cast<std::size_t>(e)),
                                       projected[p]);
            if (eh.hit) {
                const double d = mag(eh.pt - projected[p]);
                if (d < mergeTol && d < minDistance) {
                    slavePointEdgeHits[p] = e;
                    projected[p] = eh.pt;
                    minDistance = d;
                }
            }
        }
        if (slavePointEdgeHits[p] > -1) {
            const auto& hme = M.pp.edges[static_cast<std::size_t>(slavePointEdgeHits[p])];
            label mergePoint = -1;
            double mergeDist = kGreat;
            for (label v : hme) {
                const double d = mag(M.lp[static_cast<std::size_t>(v)] - projected[p]);
                const double tol2 = T.pointMergeTol *
                                    std::min(minSlavePointLength[p], minMasterPointLength[static_cast<std::size_t>(v)]);
                if (d < tol2 && d < mergeDist) {
                    mergePoint = v;
                    mergeDist = d;
                }
            }
            if (mergePoint > -1) {
                slavePointPointHits[p] = mergePoint;
                projected[p] = M.lp[static_cast<std::size_t>(mergePoint)];
                masterPointPointHits[static_cast<std::size_t>(mergePoint)] = static_cast<label>(p);
                faceHits[p] = {true, faceHits[p].obj};
                slavePointEdgeHits[p] = -1;
            }
        }
    }

    // Faces around a slave edge: from the start point's face outwards until
    // the end point's face (or the other way round), in sweeps.
    FoamLabelSet curFaceMap(T.nFacesPerSlaveEdge * 4), addedFaces(2 * 4);
    auto sweep = [&](label from, label to, bool insertTo, bool clearFirst) {
        bool completed = false;
        if (clearFirst) curFaceMap.clear();
        addedFaces.clear();
        if (insertTo) curFaceMap.insert(from);
        addedFaces.insert(from);
        for (label s = 0; s < T.edgeFaceEscapeLimit; ++s) {
            completed = addedFaces.found(to);
            const std::vector<label> cf = addedFaces.toc();
            addedFaces.clear();
            for (label f : cf)
                for (label nb : M.pp.faceFaces[static_cast<std::size_t>(f)])
                    if (curFaceMap.insert(nb)) addedFaces.insert(nb);
            if (completed) break;
        }
        return completed;
    };

    std::vector<label> masterPointEdgeHits(nMP, -1);
    std::vector<double> masterPointEdgeDist(nMP, kGreat);
    for (std::size_t e = 0; e < S.pp.edges.size(); ++e) {
        const auto& ce = S.pp.edges[e];
        const label startFace = faceHits[static_cast<std::size_t>(ce[0])].obj;
        const label endFace = faceHits[static_cast<std::size_t>(ce[1])].obj;
        if (startFace < 0 || endFace < 0) io::refuse(tool, "a slave point that projects onto no master face");
        bool completed = sweep(startFace, endFace, true, true);
        if (!completed) completed = sweep(endFace, startFace, true, false);
        FoamLabelSet curPointMap(T.nFacesPerSlaveEdge * 4);
        for (label f : curFaceMap.toc())
            for (label v : M.pp.localFaces[static_cast<std::size_t>(f)]) curPointMap.insert(v);
        const std::vector<label> curMasterPoints = curPointMap.toc();
        const V a = projected[static_cast<std::size_t>(ce[0])], b = projected[static_cast<std::size_t>(ce[1])];
        const V edgeVec = b - a;
        const double edgeMag = mag(edgeVec);
        const double slaveCatchDist =
            T.edgeMasterCatchFraction * edgeMag +
            0.5 * (mag(a - S.lp[static_cast<std::size_t>(ce[0])]) + mag(b - S.lp[static_cast<std::size_t>(ce[1])]));
        const V edgeNormalInPlane = normalised(cross(edgeVec, S.pointNormals[static_cast<std::size_t>(ce[0])] +
                                                                  S.pointNormals[static_cast<std::size_t>(ce[1])]));
        for (label cmp : curMasterPoints) {
            const auto ci = static_cast<std::size_t>(cmp);
            if (slavePointPointHits[static_cast<std::size_t>(ce[0])] == cmp ||
                slavePointPointHits[static_cast<std::size_t>(ce[1])] == cmp || masterPointPointHits[ci] > -1)
                continue;
            const Hit lh = lineNearest(a, b, M.lp[ci]);
            if (!lh.hit) continue;
            const double cutOnSlave = dot(lh.pt - a, edgeVec) / (edgeMag * edgeMag);
            const double distInEdgePlane = std::min(lh.dist, std::abs(dot(M.lp[ci] - lh.pt, edgeNormalInPlane)));
            if (cutOnSlave > T.edgeEndCutoffTol && cutOnSlave < 1.0 - T.edgeEndCutoffTol &&
                distInEdgePlane < T.edgeMergeTol * edgeMag &&
                lh.dist < std::min(slaveCatchDist, masterPointEdgeDist[ci])) {
                masterPointEdgeHits[ci] = static_cast<label>(e);
                masterPointEdgeDist[ci] = lh.dist;
            }
        }
    }

    // ---- coupleInterface ----
    c.faces.clear();
    for (label f = 0; f < nOldFaces; ++f) {
        TopoFace t;
        t.v = faceVec(f);
        t.own = mesh.owner[static_cast<std::size_t>(f)];
        t.nei = f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
        t.master = f;
        c.faces.push_back(t);
    }
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (label i = 0; i < mesh.patches[p].size; ++i)
            c.faces[static_cast<std::size_t>(mesh.patches[p].start + i)].patch = static_cast<label>(p);
    std::vector<label> faceZone = c.faceZone;  // as the mesh has them (whichZone)
    auto modifyFace = [&](label f, const std::vector<label>& v, label own, label nei, label patch, label zone,
                          bool zflip) {
        TopoFace& t = c.faces[static_cast<std::size_t>(f)];
        t.v = v;
        t.own = own;
        t.nei = nei;
        t.patch = patch;
        c.faceZone[static_cast<std::size_t>(f)] = zone;
        c.faceZoneFlip[static_cast<std::size_t>(f)] = zone >= 0 && zflip;
    };
    auto addFace = [&](const std::vector<label>& v, label own, label nei, label masterFace, label patch, label zone,
                       bool zflip) {
        TopoFace t;
        t.v = v;
        t.own = own;
        t.nei = nei;
        t.patch = patch;
        t.master = masterFace;
        c.faces.push_back(t);
        c.faceZone.push_back(zone);
        c.faceZoneFlip.push_back(zflip);
    };
    c.addedPoints.clear();
    c.addedMasterPoints.clear();
    auto addPoint = [&](const V& p, label masterPoint) {
        c.addedPoints.push_back(toP(p));
        c.addedMasterPoints.push_back(masterPoint);
        return nOldPoints + static_cast<label>(c.addedPoints.size()) - 1;
    };

    // enrichedPatch: its point map holds every master and slave point first.
    std::map<label, V> pointMap;
    for (std::size_t i = 0; i < nMP; ++i) pointMap.emplace(M.pp.meshPoints[i], M.lp[i]);
    for (std::size_t i = 0; i < nSP; ++i) pointMap.emplace(S.pp.meshPoints[i], S.lp[i]);
    std::map<label, label> pointMergeMap;
    for (std::size_t p = 0; p < nSP; ++p)
        if (slavePointPointHits[p] >= 0)
            pointMergeMap.emplace(S.pp.meshPoints[p],
                                  M.pp.meshPoints[static_cast<std::size_t>(slavePointPointHits[p])]);

    std::vector<std::set<label>> usedMasterEdges(S.pp.edges.size());
    for (std::size_t p = 0; p < nSP; ++p) {
        const auto& curSlaveEdges = S.pp.pointEdges[p];
        if (slavePointPointHits[p] > -1) {
            for (label se : curSlaveEdges)
                for (label me : M.pp.pointEdges[static_cast<std::size_t>(slavePointPointHits[p])])
                    usedMasterEdges[static_cast<std::size_t>(se)].insert(me);
        } else if (slavePointEdgeHits[p] > -1) {
            for (label se : curSlaveEdges) usedMasterEdges[static_cast<std::size_t>(se)].insert(slavePointEdgeHits[p]);
        }
    }
    for (std::size_t mp = 0; mp < nMP; ++mp)
        if (masterPointEdgeHits[mp] > -1)
            for (label me : M.pp.pointEdges[mp])
                usedMasterEdges[static_cast<std::size_t>(masterPointEdgeHits[mp])].insert(me);

    std::vector<std::vector<label>> pime(M.pp.edges.size()), pise(S.pp.edges.size());
    for (std::size_t p = 0; p < nSP; ++p) {
        if (slavePointEdgeHits[p] <= -1) continue;
        const auto e = static_cast<std::size_t>(slavePointEdgeHits[p]);
        const Hit h = lineNearest(M.edgeStart(e), M.edgeEnd(e), projected[p]);
        if (!h.hit) io::refuse(tool, "an edge point that misses its edge");
        const label np = addPoint(h.pt, S.pp.meshPoints[p]);
        pointMergeMap.emplace(S.pp.meshPoints[p], np);
        pime[e].push_back(np);
        pointMap.emplace(np, h.pt);
    }
    for (std::size_t p = 0; p < nSP; ++p) {
        if (slavePointPointHits[p] < 0 && slavePointEdgeHits[p] < 0 && faceHits[p].hit) {
            const label np = addPoint(projected[p], S.pp.meshPoints[p]);
            pointMergeMap.emplace(S.pp.meshPoints[p], np);
            pointMap.emplace(np, projected[p]);
        }
    }
    for (std::size_t mp = 0; mp < nMP; ++mp)
        if (masterPointEdgeHits[mp] > -1)
            pise[static_cast<std::size_t>(masterPointEdgeHits[mp])].push_back(M.pp.meshPoints[mp]);

    for (std::size_t e = 0; e < S.pp.edges.size(); ++e) {
        const auto& ce = S.pp.edges[e];
        const auto s0 = static_cast<std::size_t>(ce[0]), s1 = static_cast<std::size_t>(ce[1]);
        if (!(faceHits[s0].hit || faceHits[s1].hit)) continue;
        const std::set<label>& curUme = usedMasterEdges[e];
        const label startFace = faceHits[s0].obj, endFace = faceHits[s1].obj;
        if (startFace < 0 || endFace < 0) io::refuse(tool, "a slave point that projects onto no master face");
        bool completed = sweep(startFace, endFace, true, true);
        if (!completed) completed = sweep(endFace, startFace, false, false);
        FoamLabelSet curMasterEdgesMap(T.nFacesPerSlaveEdge * 4);
        for (label f : curFaceMap.toc())
            for (label me : M.pp.faceEdges[static_cast<std::size_t>(f)]) curMasterEdgesMap.insert(me);
        const std::vector<label> curMasterEdges = curMasterEdgesMap.toc();
        const V a = projected[s0], b = projected[s1];
        const V cpt = 0.5 * (S.lp[s0] + S.pointNormals[s0] + S.lp[s1] + S.pointNormals[s1]);
        const V lineVec = b - a;
        const double lineMag = mag(lineVec);
        for (label cme : curMasterEdges) {
            if (curUme.count(cme)) continue;
            const auto me = static_cast<std::size_t>(cme);
            const double cutOnMaster = planeLineIntersect(a, b, cpt, M.edgeStart(me), M.edgeEnd(me));
            if (!(cutOnMaster > T.edgeEndCutoffTol && cutOnMaster < 1.0 - T.edgeEndCutoffTol)) continue;
            const V masterCutPoint = M.edgeStart(me) + cutOnMaster * (M.edgeEnd(me) - M.edgeStart(me));
            const Hit slaveCut = lineNearest(a, b, masterCutPoint);
            if (!slaveCut.hit) continue;
            const double cutOnSlave = dot(slaveCut.pt - a, lineVec) / (lineMag * lineMag);
            const double mergeTol = T.edgeCoPlanarTol * mag(b - a);
            if (cutOnSlave > T.edgeEndCutoffTol && cutOnSlave < 1.0 - T.edgeEndCutoffTol && slaveCut.dist < mergeTol) {
                const label np = addPoint(masterCutPoint, M.pp.meshPoints[static_cast<std::size_t>(M.pp.edges[me][0])]);
                pise[e].push_back(np);
                pime[me].push_back(np);
                pointMap.emplace(np, masterCutPoint);
                cpepm.insert(np, {M.pp.meshPoints[static_cast<std::size_t>(M.pp.edges[me][0])],
                                  M.pp.meshPoints[static_cast<std::size_t>(M.pp.edges[me][1])], S.pp.meshPoints[s0],
                                  S.pp.meshPoints[s1]});
            }
        }
    }

    // ---- enriched faces ----
    auto mapped = [&](label p) {
        const auto it = pointMergeMap.find(p);
        return it == pointMergeMap.end() ? p : it->second;
    };
    std::vector<std::vector<label>> enFaces;
    auto enrich = [&](const ZonePatch& Z, std::size_t f, const std::vector<std::vector<label>>& pointsInto,
                      const std::vector<V>& pos) {
        const auto& oldFace = Z.faces[f];
        const auto& oldLocal = Z.pp.localFaces[f];
        const auto& curEdges = Z.pp.faceEdges[f];
        std::vector<label> nf;
        const std::size_t n = oldFace.size();
        for (std::size_t i = 0; i < n; ++i) {
            const label mpi = mapped(oldFace[i]);
            nf.push_back(mpi);
            pointMap.emplace(mpi, pos[static_cast<std::size_t>(oldLocal[i])]);
            const auto& onEdge = pointsInto[static_cast<std::size_t>(curEdges[i])];
            if (onEdge.empty()) continue;
            const V startPoint = pos[static_cast<std::size_t>(oldLocal[i])];
            const V endPoint = pos[static_cast<std::size_t>(oldLocal[(i + 1) % n])];
            V e = endPoint - startPoint;
            const double magSqrE = magSqr(e);
            if (!(magSqrE > kSmall)) io::refuse(tool, "a zero-length edge on the interface");
            e = e / magSqrE;
            std::vector<double> w(onEdge.size());
            std::vector<V> position(onEdge.size());
            for (std::size_t k = 0; k < onEdge.size(); ++k) {
                position[k] = pointMap.at(onEdge[k]);
                w[k] = dot(e, position[k] - startPoint);
            }
            for (std::size_t pass = 0; pass < w.size(); ++pass) {
                label next = -1;
                double d = 2;
                for (std::size_t k = 0; k < w.size(); ++k)
                    if (w[k] < d) {
                        d = w[k];
                        next = static_cast<label>(k);
                    }
                if (next < 0) io::refuse(tool, "an edge point outside its edge");
                nf.push_back(onEdge[static_cast<std::size_t>(next)]);
                w[static_cast<std::size_t>(next)] = kGreat;
                pointMap.emplace(onEdge[static_cast<std::size_t>(next)], position[static_cast<std::size_t>(next)]);
            }
        }
        enFaces.push_back(nf);
    };
    for (std::size_t f = 0; f < S.size(); ++f) enrich(S, f, pise, projected);
    for (std::size_t f = 0; f < M.size(); ++f) enrich(M, f, pime, M.lp);

    // ---- cut faces ----
    std::vector<label> emp;  // enriched meshPoints (sorted)
    std::vector<PPoint> elp;
    std::map<label, label> empLookup;
    for (const auto& [k, v] : pointMap) {
        empLookup[k] = static_cast<label>(emp.size());
        emp.push_back(k);
        elp.push_back(toP(v));
    }
    std::vector<std::vector<label>> lf;
    for (const auto& f : enFaces) {
        std::vector<label> l;
        for (label v : f) l.push_back(empLookup.at(v));
        lf.push_back(l);
    }
    std::vector<std::vector<label>> pp(emp.size());
    for (const auto& f : lf) {
        const std::size_t n = f.size();
        for (std::size_t i = 0; i < n; ++i) {
            auto& cur = pp[static_cast<std::size_t>(f[i])];
            const label next = f[(i + 1) % n], prev = f[(i + n - 1) % n];
            if (std::find(cur.begin(), cur.end(), next) == cur.end()) cur.push_back(next);
            if (std::find(cur.begin(), cur.end(), prev) == cur.end()) cur.push_back(prev);
        }
    }
    std::map<label, std::vector<label>> masterPointFaces;
    for (std::size_t f = 0; f < M.size(); ++f)
        for (label v : enFaces[f + S.size()]) masterPointFaces[v].push_back(static_cast<label>(f));
    for (std::size_t p = 0; p < nSP; ++p)
        if (slavePointPointHits[p] < 0 && slavePointEdgeHits[p] < 0 && faceHits[p].hit)
            masterPointFaces[pointMergeMap.at(S.pp.meshPoints[p])].push_back(faceHits[p].obj);

    std::vector<std::vector<label>> cutFaces;
    std::vector<label> cutFaceMaster, cutFaceSlave;
    std::set<std::pair<label, label>> edgesUsedOnce, edgesUsedTwice;
    auto ekey = [](label a, label b) { return std::make_pair(std::min(a, b), std::max(a, b)); };
    for (std::size_t facei = 0; facei < lf.size(); ++facei) {
        const auto& curLocalFace = lf[facei];
        const std::size_t n = curLocalFace.size();
        std::vector<char> usedFaceEdges(n, 0);
        std::deque<std::pair<label, label>> edgeSeeds;
        for (std::size_t i = 0; i < n; ++i) edgeSeeds.emplace_back(curLocalFace[i], curLocalFace[(i + 1) % n]);
        const V normal = toV(faceUnitNormal(curLocalFace, elp));
        auto which = [&](label v) -> label {
            for (std::size_t i = 0; i < n; ++i)
                if (curLocalFace[i] == v) return static_cast<label>(i);
            return -1;
        };
        auto nextOf = [&](label i) { return curLocalFace[(static_cast<std::size_t>(i) + 1) % n]; };
        auto lpt = [&](label i) { return toV(elp[static_cast<std::size_t>(i)]); };
        while (!edgeSeeds.empty()) {
            const auto curEdge = edgeSeeds.front();
            edgeSeeds.pop_front();
            const label w0 = which(curEdge.first);
            if (w0 > -1 && nextOf(w0) == curEdge.second) {
                if (usedFaceEdges[static_cast<std::size_t>(w0)]) continue;
                usedFaceEdges[static_cast<std::size_t>(w0)] = 1;
            }
            if (edgesUsedTwice.count(ekey(curEdge.first, curEdge.second))) continue;
            std::vector<label> gpts{emp[static_cast<std::size_t>(curEdge.first)]}, lpts{curEdge.first};
            label prevPoint = curEdge.first, curPoint = curEdge.second;
            V curPos = lpt(curPoint);
            gpts.push_back(emp[static_cast<std::size_t>(curPoint)]);
            lpts.push_back(curPoint);
            bool completed = false;
            std::size_t faceSizeDebug = 100;
            do {
                const auto& nextPoints = pp[static_cast<std::size_t>(curPoint)];
                V ahead = curPos - lpt(prevPoint);
                ahead = ahead - normal * dot(normal, ahead);
                {
                    const double s = mag(ahead);
                    ahead = s < kRootVSmall ? V{} : ahead / s;
                }
                const V right = normalised(cross(normal, ahead));
                double atanTurn = -kGreat;
                label best = -1;
                for (label np : nextPoints) {
                    if (np == prevPoint) continue;
                    V newDir = lpt(np) - curPos;
                    newDir = newDir - normal * dot(normal, newDir);
                    const double m = mag(newDir);
                    if (m < kSmall) io::refuse(tool, "a slave patch that does not project onto the master");
                    newDir = newDir / m;
                    const double t = std::atan2(dot(newDir, right), dot(newDir, ahead));
                    if (t > atanTurn) {
                        best = np;
                        atanTurn = t;
                    }
                }
                if (best < 0) io::refuse(tool, "a dead end in the face cutting");
                const label wn = which(curPoint);
                if (wn > -1 && nextOf(wn) == best && usedFaceEdges[static_cast<std::size_t>(wn)]) completed = true;
                if (edgesUsedTwice.count(ekey(curPoint, best))) completed = true;
                if (completed) continue;
                if (emp[static_cast<std::size_t>(best)] == gpts[0]) {
                    completed = true;
                    cutFaces.push_back(gpts);
                    const std::size_t cn = lpts.size();
                    for (std::size_t k = 0; k < cn; ++k) {
                        const label a = lpts[k], b = lpts[(k + 1) % cn];
                        const auto key = ekey(a, b);
                        if (!edgesUsedOnce.count(key)) {
                            edgesUsedOnce.insert(key);
                        } else {
                            edgesUsedOnce.erase(key);
                            edgesUsedTwice.insert(key);
                        }
                        const label wa = which(a);
                        if (wa > -1 && nextOf(wa) == b)
                            usedFaceEdges[static_cast<std::size_t>(wa)] = 1;
                        else
                            edgeSeeds.emplace_back(b, a);
                    }
                    const auto& cutGlobal = cutFaces.back();
                    if (facei < S.size()) {
                        const auto it0 = masterPointFaces.find(cutGlobal[0]);
                        bool otherSideFound = false, miss = false;
                        if (it0 != masterPointFaces.end()) {
                            const std::vector<label> facesOfPZero = it0->second;
                            std::vector<label> hits(facesOfPZero.size(), 1);
                            for (std::size_t k = 1; k < cutGlobal.size(); ++k) {
                                const auto itk = masterPointFaces.find(cutGlobal[k]);
                                if (itk == masterPointFaces.end()) {
                                    miss = true;
                                    break;
                                }
                                for (label mfk : itk->second)
                                    for (std::size_t j = 0; j < facesOfPZero.size(); ++j)
                                        if (mfk == facesOfPZero[j]) {
                                            ++hits[j];
                                            break;
                                        }
                            }
                            if (!miss)
                                for (std::size_t j = 0; j < hits.size(); ++j)
                                    if (hits[j] == static_cast<label>(cutGlobal.size())) {
                                        otherSideFound = true;
                                        cutFaceMaster.push_back(facesOfPZero[j]);
                                        cutFaceSlave.push_back(static_cast<label>(facei));
                                        cutFaces.back() = reverseFace(cutFaces.back());
                                    }
                            if (!otherSideFound || miss) {
                                cutFaceMaster.push_back(-1);
                                cutFaceSlave.push_back(static_cast<label>(facei));
                            }
                        } else {
                            cutFaceMaster.push_back(-1);
                            cutFaceSlave.push_back(static_cast<label>(facei));
                        }
                    } else {
                        cutFaceMaster.push_back(static_cast<label>(facei - S.size()));
                        cutFaceSlave.push_back(-1);
                    }
                } else {
                    prevPoint = curPoint;
                    curPoint = best;
                    curPos = lpt(curPoint);
                    gpts.push_back(emp[static_cast<std::size_t>(curPoint)]);
                    lpts.push_back(curPoint);
                    if (gpts.size() > faceSizeDebug) {
                        faceSizeDebug *= 2;
                        std::set<label> seen;
                        for (label g : gpts)
                            if (!seen.insert(g).second) io::refuse(tool, "a duplicate point in a cut face");
                    }
                }
            } while (!completed);
        }
    }
    if (cutFaces.size() != cutFaceMaster.size()) io::refuse(tool, "a cut face matching several master faces");

    // ---- topology actions ----
    std::vector<char> orphanedMaster(M.size(), 0), orphanedSlave(S.size(), 0);
    for (std::size_t k = 0; k < cutFaces.size(); ++k) {
        const auto& cf = cutFaces[k];
        const label curMaster = cutFaceMaster[k], curSlave = cutFaceSlave[k];
        bool inserted = false;
        if (curMaster >= 0) {
            const auto cm = static_cast<std::size_t>(curMaster);
            if (sameFace(cf, M.faces[cm])) {
                if (curSlave >= 0) {
                    const auto cs = static_cast<std::size_t>(curSlave);
                    if (masterFc[cm] < slaveFc[cs])
                        modifyFace(c.masterFaces[cm], cf, masterFc[cm], slaveFc[cs], -1, c.masterZone, false);
                    else
                        modifyFace(c.masterFaces[cm], reverseFace(cf), slaveFc[cs], masterFc[cm], -1, c.masterZone,
                                   true);
                    orphanedSlave[cs] = 1;
                } else {
                    modifyFace(c.masterFaces[cm], cf, masterFc[cm], -1, c.masterPatch, c.masterZone, false);
                }
                inserted = true;
            }
        } else if (curSlave >= 0) {
            const auto cs = static_cast<std::size_t>(curSlave);
            std::vector<label> rsf = S.faces[cs];
            for (label& v : rsf) v = mapped(v);
            if (sameFace(cf, rsf)) {
                modifyFace(c.slaveFaces[cs], cf, slaveFc[cs], -1, c.slavePatch, c.slaveZone, false);
                inserted = true;
            }
        } else {
            io::refuse(tool, "a cut face with neither a master nor a slave face");
        }
        if (inserted) continue;
        if (curMaster >= 0) {
            const auto cm = static_cast<std::size_t>(curMaster);
            if (curSlave >= 0) {
                const auto cs = static_cast<std::size_t>(curSlave);
                if (masterFc[cm] < slaveFc[cs])
                    addFace(cf, masterFc[cm], slaveFc[cs], c.masterFaces[cm], -1, c.cutFaceZone, false);
                else
                    addFace(reverseFace(cf), slaveFc[cs], masterFc[cm], c.masterFaces[cm], -1, c.cutFaceZone, true);
                orphanedSlave[cs] = 1;
            } else {
                addFace(cf, masterFc[cm], -1, c.masterFaces[cm], c.masterPatch, c.cutFaceZone, false);
            }
            orphanedMaster[cm] = 1;
        } else {
            const auto cs = static_cast<std::size_t>(curSlave);
            addFace(cf, slaveFc[cs], -1, c.slaveFaces[cs], c.slavePatch, c.cutFaceZone, false);
            orphanedSlave[cs] = 1;
        }
    }
    for (std::size_t f = 0; f < M.size(); ++f)
        if (orphanedMaster[f]) {
            c.faces[static_cast<std::size_t>(c.masterFaces[f])].removed = true;
            c.faceZone[static_cast<std::size_t>(c.masterFaces[f])] = -1;
        }
    for (std::size_t f = 0; f < S.size(); ++f)
        if (orphanedSlave[f]) {
            c.faces[static_cast<std::size_t>(c.slaveFaces[f])].removed = true;
            c.faceZone[static_cast<std::size_t>(c.slaveFaces[f])] = -1;
        }

    // Faces around the patches: their points on cut edges.
    std::vector<label> patchOf(static_cast<std::size_t>(nOldFaces), -1);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (label i = 0; i < mesh.patches[p].size; ++i)
            patchOf[static_cast<std::size_t>(mesh.patches[p].start + i)] = static_cast<label>(p);
    auto stickOutEdit = [&](const ZonePatch& Z, const std::vector<std::vector<label>>& pointsInto,
                            const std::vector<V>& pos, label f) {
        const std::vector<label> oldFace = faceVec(f);
        bool changed = false;
        std::vector<label> nf;
        const std::size_t n = oldFace.size();
        for (std::size_t i = 0; i < n; ++i) {
            const auto it = Z.meshPointMap.find(oldFace[i]);
            if (it == Z.meshPointMap.end()) {
                nf.push_back(oldFace[i]);
                continue;
            }
            const label first = it->second;
            nf.push_back(mapped(oldFace[i]));
            if (nf.back() != oldFace[i]) changed = true;
            const auto itn = Z.meshPointMap.find(oldFace[(i + 1) % n]);
            if (itn == Z.meshPointMap.end()) continue;
            const label next = itn->second;
            for (label ce : Z.pp.pointEdges[static_cast<std::size_t>(first)]) {
                const auto& ed = Z.pp.edges[static_cast<std::size_t>(ce)];
                const label other = ed[0] == first ? ed[1] : ed[1] == first ? ed[0] : -1;
                if (other != next) continue;
                const auto& on = pointsInto[static_cast<std::size_t>(ce)];
                if (!on.empty()) {
                    changed = true;
                    const V sp = pos[static_cast<std::size_t>(first)], ep = pos[static_cast<std::size_t>(next)];
                    V e = ep - sp;
                    e = e / magSqr(e);
                    std::vector<double> w(on.size());
                    for (std::size_t k = 0; k < on.size(); ++k) w[k] = dot(e, pointMap.at(on[k]) - sp);
                    for (std::size_t pass = 0; pass < w.size(); ++pass) {
                        label nx = -1;
                        double d = 2;
                        for (std::size_t k = 0; k < w.size(); ++k)
                            if (w[k] < d) {
                                d = w[k];
                                nx = static_cast<label>(k);
                            }
                        if (nx < 0) io::refuse(tool, "an edge point outside its edge");
                        nf.push_back(on[static_cast<std::size_t>(nx)]);
                        w[static_cast<std::size_t>(nx)] = kGreat;
                    }
                }
                break;
            }
        }
        if (!changed) return;
        if (nf.size() < 3) io::refuse(tool, "a face reduced to less than 3 points");
        const label z = faceZone[static_cast<std::size_t>(f)];
        const bool zf = z >= 0 && c.faceZoneFlip[static_cast<std::size_t>(f)];
        TopoFace& t = c.faces[static_cast<std::size_t>(f)];
        t.v = nf;
        t.own = mesh.owner[static_cast<std::size_t>(f)];
        t.nei = f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
        t.patch = f < mesh.nInternalFaces() ? -1 : patchOf[static_cast<std::size_t>(f)];
        c.faceZone[static_cast<std::size_t>(f)] = z;
        c.faceZoneFlip[static_cast<std::size_t>(f)] = zf;
    };
    for (label f : masterStickOuts) stickOutEdit(M, pime, M.lp, f);
    // The slave side uses the projected positions (local slave labels).
    for (label f : slaveStickOuts) stickOutEdit(S, pise, projected, f);

    // Retire the slave points merged elsewhere.
    c.pointRemoved.assign(pts.size() + c.addedPoints.size(), 0);
    for (label sp : S.pp.meshPoints) {
        const auto it = pointMergeMap.find(sp);
        if (it == pointMergeMap.end() || it->second == sp) continue;
        c.pointRemoved[static_cast<std::size_t>(sp)] = 1;
        rpm.insert(it->second, sp);
    }

    // ---- meshModifiers entry ----
    std::ostringstream os;
    os << c.name << "\n{\n";
    os << keyword("type") << "slidingInterface;\n";
    os << keyword("masterFaceZoneName") << c.masterZoneName << ";\n";
    os << keyword("slaveFaceZoneName") << c.slaveZoneName << ";\n";
    os << keyword("cutPointZoneName") << c.cutPointZoneName << ";\n";
    os << keyword("cutFaceZoneName") << c.cutFaceZoneName << ";\n";
    os << keyword("masterPatchName") << c.masterPatchName << ";\n";
    os << keyword("slavePatchName") << c.slavePatchName << ";\n";
    os << keyword("typeOfMatch") << (c.integral ? "integral" : "partial") << ";\n";
    os << keyword("coupleDecouple") << "true;\n";
    os << keyword("projection") << "visible;\n";
    os << keyword("attached") << "true;\n";
    os << keyword("active") << "true;\n";
    auto listEntry = [&](const std::string& key, const std::vector<label>& v) {
        os << keyword(key) << "List<label> ";
        const std::size_t n = v.size();
        if (c.binary) {  // UList::writeList, binary contiguous: no uniform form
            os << "\n" << n << "\n";
            if (n) {
                os << "(";
                for (label x : v) {
                    const std::int32_t y = static_cast<std::int32_t>(x);
                    os.write(reinterpret_cast<const char*>(&y), sizeof y);
                }
                os << ")";
            }
            os << ";\n";
            return;
        }
        bool uniform = n > 1;
        for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
        if (uniform) {
            os << n << "{" << v[0] << "}";
        } else if (n <= 10) {
            os << n << "(";
            for (std::size_t i = 0; i < n; ++i) os << (i ? " " : "") << v[i];
            os << ")";
        } else {
            os << "\n" << n << "\n(\n";
            for (label x : v) os << x << "\n";
            os << ")\n";
        }
        os << ";\n";
    };
    listEntry("masterFaceCells", masterFc);
    listEntry("slaveFaceCells", slaveFc);
    listEntry("masterStickOutFaces", masterStickOuts);
    listEntry("slaveStickOutFaces", slaveStickOuts);
    os << keyword("retiredPointMap");
    if (rpm.size()) {
        os << "\n" << rpm.size() << "\n(\n";
        for (const auto& [k, v] : rpm.items()) os << k << " " << v << "\n";
        os << ")";
    } else {
        os << "0()";
    }
    os << ";\n";
    os << keyword("cutPointEdgePairMap");
    if (cpepm.size()) {
        os << "\n" << cpepm.size() << "\n(\n";
        for (const auto& [k, v] : cpepm.items())
            if (c.binary) {  // Pair<edge> is contiguous: raw labels
                os << k << " (";
                for (int q = 0; q < 4; ++q) {
                    const std::int32_t y = static_cast<std::int32_t>(v[static_cast<std::size_t>(q)]);
                    os.write(reinterpret_cast<const char*>(&y), sizeof y);
                }
                os << ")\n";
            } else {
                os << k << " ((" << v[0] << " " << v[1] << ") (" << v[2] << " " << v[3] << "))\n";
            }
        os << ")";
    } else {
        os << "0()";
    }
    os << ";\n";
    const SlidingTolerances d;
    auto nonDefault = [&](const char* key, double v, double dv) {
        if (v != dv) os << keyword(key) << v << ";\n";
    };
    nonDefault("pointMergeTol", T.pointMergeTol, d.pointMergeTol);
    nonDefault("edgeMergeTol", T.edgeMergeTol, d.edgeMergeTol);
    nonDefault("nFacesPerSlaveEdge", static_cast<double>(T.nFacesPerSlaveEdge),
               static_cast<double>(d.nFacesPerSlaveEdge));
    nonDefault("edgeFaceEscapeLimit", static_cast<double>(T.edgeFaceEscapeLimit),
               static_cast<double>(d.edgeFaceEscapeLimit));
    nonDefault("integralAdjTol", T.integralAdjTol, d.integralAdjTol);
    nonDefault("edgeMasterCatchFraction", T.edgeMasterCatchFraction, d.edgeMasterCatchFraction);
    nonDefault("edgeCoPlanarTol", T.edgeCoPlanarTol, d.edgeCoPlanarTol);
    nonDefault("edgeEndCutoffTol", T.edgeEndCutoffTol, d.edgeEndCutoffTol);
    os << "}\n";
    c.modifierDict = os.str();
}

}  // namespace vela::utilities
