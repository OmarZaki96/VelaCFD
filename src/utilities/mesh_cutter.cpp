// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cell cutting as OpenFOAM v1912 does it (cellCuts + hexCellLooper +
// meshCutter), written from its documented behaviour:
//
//  - Cuts are "edge-vertices": a mesh point, or a mesh edge (cut at a
//    weight from its start point).
//  - A hexahedron is cut through the middle of the four edges parallel to
//    the edge best aligned with the direction (its first edge of each
//    parallel set, in cell-edge order, scored by an average of the set's
//    directions). The walk starts at that edge, crosses into the second of
//    its two faces on the cell and steps two edges on round each face.
//  - Any other cell is cut by the plane through its centre: points closer
//    than 1e-3 of their shortest edge become vertex cuts, edges cut within
//    0.1 of an end snap to that end, and the cuts are sorted by pseudo-angle
//    about their centre (stable sort).
//  - A loop is kept only if it fits the cuts made so far (OpenFOAM checks
//    faces split differently and shared edges cut at other weights); the
//    cut cell's points on the loop normal's side are its anchors, which go
//    to the added cell.
//  - meshCutter: points on cut edges in edge order, one added cell per cut
//    cell in cell order, the loop faces (owner the cut cell), then the faces
//    split by the loops (in the iteration order of a label hash table sized
//    to the number of cells) with the half from the split's first cut to its
//    second added and the rest kept; then faces with new points and the
//    other faces of cut cells change owner where they use anchor points.

#include "mesh_cutter.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

namespace vela::utilities::cutter {

namespace {

constexpr double kGreat = 1e15;
constexpr double kSmall = 1e-15;
constexpr double kVSmall = 1e-300;
constexpr double kRootVSmall = 1e-150;
constexpr double kPointEqualTol = 1e-3;
constexpr double kSnapTol = 0.1;
constexpr double kPiByTwo = 1.57079632679489661923;

// Foam::HashTable<label, ...> iteration order: power-of-two buckets indexed
// by the key, new entries at the head of their bucket, doubling once more
// than 80% full (moving entries bucket by bucket, each to the head of its
// new bucket).
template <class V>
class LabelHash {
public:
    // OpenFOAM's HashTableCore::canonicalSize: a power of two, at least 8.
    explicit LabelHash(std::size_t size) {
        std::size_t cap = 8;
        while (cap < size) cap *= 2;
        buckets_.resize(cap);
    }
    // Returns false (and changes nothing) if the key is already there.
    bool insert(label k, const V& v) {
        if (values_.count(k)) return false;
        values_[k] = v;
        auto& b = buckets_[static_cast<std::size_t>(k) & (buckets_.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(values_.size()) / static_cast<double>(buckets_.size()) > 0.8) {
            std::vector<std::vector<label>> nb(2 * buckets_.size());
            for (const auto& ob : buckets_)
                for (label x : ob) {
                    auto& t = nb[static_cast<std::size_t>(x) & (nb.size() - 1)];
                    t.insert(t.begin(), x);
                }
            buckets_ = std::move(nb);
        }
        return true;
    }
    bool found(label k) const { return values_.count(k) != 0; }
    const V& at(label k) const { return values_.at(k); }
    std::vector<label> order() const {
        std::vector<label> out;
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    std::vector<std::vector<label>> buckets_;
    std::map<label, V> values_;
};

// edge equality is unordered.
bool sameEdge(const std::pair<label, label>& a, const std::pair<label, label>& b) {
    return (a.first == b.first && a.second == b.second) || (a.first == b.second && a.second == b.first);
}

struct Addressing {
    const PolyMesh& m;
    label nP = 0, nF = 0, nInt = 0, nC = 0;
    std::vector<std::pair<label, label>> edges;  // (start < end)
    std::unordered_map<std::uint64_t, label> edgeIndex;
    std::vector<std::vector<label>> faceEdges, edgeFaces, pointEdges, pointFaces, cells, cellEdges, cellPoints;

    explicit Addressing(const PolyMesh& mesh) : m(mesh) {
        nP = m.nPoints();
        nF = m.nFaces();
        nInt = m.nInternalFaces();
        nC = m.nCells;
        edgeIndex = foamEdgeNumbers(m);
        edges.resize(edgeIndex.size());
        for (const auto& [k, e] : edgeIndex)
            edges[static_cast<std::size_t>(e)] = {static_cast<label>(k >> 32), static_cast<label>(k & 0xffffffffu)};
        faceEdges.resize(static_cast<std::size_t>(nF));
        edgeFaces.resize(edges.size());
        pointFaces.resize(static_cast<std::size_t>(nP));
        for (label f = 0; f < nF; ++f) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            faceEdges[static_cast<std::size_t>(f)].reserve(static_cast<std::size_t>(n));
            for (label i = 0; i < n; ++i) {
                const label e = edgeIndex.at(edgeKey(v[i], v[(i + 1) % n]));
                faceEdges[static_cast<std::size_t>(f)].push_back(e);
                edgeFaces[static_cast<std::size_t>(e)].push_back(f);
                pointFaces[static_cast<std::size_t>(v[i])].push_back(f);
            }
        }
        pointEdges.resize(static_cast<std::size_t>(nP));
        for (std::size_t e = 0; e < edges.size(); ++e) {
            pointEdges[static_cast<std::size_t>(edges[e].first)].push_back(static_cast<label>(e));
            pointEdges[static_cast<std::size_t>(edges[e].second)].push_back(static_cast<label>(e));
        }
        cells.resize(static_cast<std::size_t>(nC));
        for (label f = 0; f < nF; ++f)
            cells[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < nInt; ++f)
            cells[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        cellEdges.resize(static_cast<std::size_t>(nC));
        cellPoints.resize(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c) {
            auto& ce = cellEdges[static_cast<std::size_t>(c)];
            auto& pts = cellPoints[static_cast<std::size_t>(c)];
            for (label f : cells[static_cast<std::size_t>(c)]) {
                for (label e : faceEdges[static_cast<std::size_t>(f)])
                    if (std::find(ce.begin(), ce.end(), e) == ce.end()) ce.push_back(e);
                pts.insert(pts.end(), m.face(f), m.face(f) + m.faceSize(f));
            }
            std::sort(pts.begin(), pts.end());
            pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
        }
    }

    const Vec3& pt(label p) const { return m.points[static_cast<std::size_t>(p)]; }
    std::vector<label> faceVerts(label f) const { return {m.face(f), m.face(f) + m.faceSize(f)}; }
    std::vector<Vec3> facePoints(label f) const {
        std::vector<Vec3> p;
        for (label i = 0; i < m.faceSize(f); ++i) p.push_back(pt(m.face(f)[i]));
        return p;
    }
    bool faceUses(label f, label p) const {
        for (label i = 0; i < m.faceSize(f); ++i)
            if (m.face(f)[i] == p) return true;
        return false;
    }
    bool faceOnCell(label c, label f) const {
        return m.owner[static_cast<std::size_t>(f)] == c || (f < nInt && m.neighbour[static_cast<std::size_t>(f)] == c);
    }
    bool edgeOnCell(label c, label e) const {
        for (label f : edgeFaces[static_cast<std::size_t>(e)])
            if (faceOnCell(c, f)) return true;
        return false;
    }
    label findEdge(label a, label b) const {
        auto it = edgeIndex.find(edgeKey(a, b));
        return it == edgeIndex.end() ? -1 : it->second;
    }
    label otherVertex(label e, label p) const {
        const auto& ed = edges[static_cast<std::size_t>(e)];
        return ed.first == p ? ed.second : ed.first;
    }
    // meshTools::getEdgeFaces: the first two faces of the edge on the cell.
    std::pair<label, label> edgeFacesOnCell(label c, label e) const {
        label f0 = -1;
        for (label f : edgeFaces[static_cast<std::size_t>(e)])
            if (faceOnCell(c, f)) {
                if (f0 == -1)
                    f0 = f;
                else
                    return {f0, f};
            }
        throw std::runtime_error("cannot find faces using an edge on cell " + std::to_string(c));
    }
    label otherFace(label c, label f, label e) const {
        const auto [f0, f1] = edgeFacesOnCell(c, e);
        return f0 == f ? f1 : f0;
    }
    label otherEdge(const std::vector<label>& edgeLabels, label thisEdge, label thisVert) const {
        for (label e : edgeLabels)
            if (e != thisEdge) {
                const auto& ed = edges[static_cast<std::size_t>(e)];
                if (ed.first == thisVert || ed.second == thisVert) return e;
            }
        throw std::runtime_error("cannot find a connected edge");
    }
    // meshTools::walkFace
    label walkFace(label f, label startEdge, label startVert, label nEdges) const {
        const auto& fe = faceEdges[static_cast<std::size_t>(f)];
        label e = startEdge, v = startVert;
        for (label i = 0; i < nEdges; ++i) {
            e = otherEdge(fe, e, v);
            v = otherVertex(e, v);
        }
        return e;
    }
    Vec3 edgeVec(label e) const {
        const auto& ed = edges[static_cast<std::size_t>(e)];
        return pt(ed.second) - pt(ed.first);
    }
    Vec3 normEdgeVec(label e) const {
        Vec3 x = edgeVec(e);
        const double s = std::sqrt(magSqr(x));
        return x / s;
    }
    bool isHex(label c) const {
        const auto& cf = cells[static_cast<std::size_t>(c)];
        if (cf.size() != 6 || cellPoints[static_cast<std::size_t>(c)].size() != 8) return false;
        for (label f : cf)
            if (m.faceSize(f) != 4) return false;
        return cellEdges[static_cast<std::size_t>(c)].size() == 12;
    }
};

Vec3 normalised(const Vec3& v) {
    const double s = std::sqrt(magSqr(v));
    return s < kRootVSmall ? Vec3{} : v / s;
}

// face::areaNormal and face::centre of a polygon.
Vec3 polyAreaNormal(const std::vector<Vec3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return 0.5 * cross(p[1] - p[0], p[2] - p[0]);
    Vec3 c{};
    for (const Vec3& x : p) c += x;
    c /= static_cast<double>(n);
    Vec3 a{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& t = p[i];
        const Vec3& nx = p[(i + 1) % n];
        a += cross(nx - t, c - t);
    }
    return 0.5 * a;
}
Vec3 polyCentre(const std::vector<Vec3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return (1.0 / 3.0) * (p[0] + p[1] + p[2]);
    Vec3 c{};
    for (const Vec3& x : p) c += x;
    c /= static_cast<double>(n);
    double sumA = 0;
    Vec3 sumAc{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& t = p[i];
        const Vec3& nx = p[(i + 1) % n];
        const Vec3 ttc = t + nx + c;
        const double ta = std::sqrt(magSqr(cross(nx - t, c - t)));
        sumA += ta;
        sumAc += ta * ttc;
    }
    if (sumA > kVSmall) return sumAc / (3.0 * sumA);
    return c;
}

class Cutter {
public:
    Cutter(const PolyMesh& m, const std::vector<Vec3>& cc) : a_(m), cc_(cc) {
        pointIsCut_.assign(static_cast<std::size_t>(a_.nP), 0);
        edgeIsCut_.assign(a_.edges.size(), 0);
        edgeWeight_.assign(a_.edges.size(), -kGreat);
        cellLoops_.resize(static_cast<std::size_t>(a_.nC));
        anchors_.resize(static_cast<std::size_t>(a_.nC));
    }

    CutResult run(const std::vector<label>& cells, const Vec3& dir);
    // Per listed cell its own direction; `geometric`: every cell by the
    // plane (geomCellLooper), else hexahedra topologically (hexCellLooper).
    CutResult run(const std::vector<label>& cells, const std::vector<Vec3>& dirs, bool geometric, bool dropBad = false);
    CutResult runEdges(const std::vector<label>& cells, const std::vector<label>& cutEdges,
                       const std::vector<double>& weights);
    SplitPass runSplit(const std::vector<label>& candidates, double minCos, double minSin, bool geometry);
    void setSnapTol(double t) { snapTol_ = t; }

private:
    using Loop = std::vector<label>;
    using Edge = std::pair<label, label>;

    bool isEdge(label cut) const { return cut >= a_.nP; }
    label getEdge(label cut) const { return cut - a_.nP; }
    label getVertex(label cut) const { return cut; }
    label edgeToEVert(label e) const { return e + a_.nP; }
    Vec3 coord(label cut, double w) const {
        if (isEdge(cut)) {
            const auto& ed = a_.edges[static_cast<std::size_t>(getEdge(cut))];
            return w * a_.pt(ed.second) + (1.0 - w) * a_.pt(ed.first);
        }
        return a_.pt(getVertex(cut));
    }
    static bool found(const Loop& l, label x) { return std::find(l.begin(), l.end(), x) != l.end(); }

    bool cutHex(label c, const Vec3& dir, Loop& loop, std::vector<double>& w) const;
    bool cutGeom(label c, const Vec3& dir, Loop& loop, std::vector<double>& w) const;
    bool cutPlane(label c, const Vec3& origin, const Vec3& normal, Loop& loop, std::vector<double>& w) const;
    bool largerAngle(label c, label f0, label f1, const Vec3& n0, const Vec3& n1, double cosAngle,
                     double sinAngle) const;
    bool splitHexLoop(label c, label e, Loop& loop) const;
    bool validEdgeLoop(const Loop& loop, const std::vector<double>& w) const;
    bool validLoop(label c, const Loop& loop, const std::vector<double>& w, const LabelHash<Edge>& global,
                   LabelHash<Edge>& split, std::set<label>& anchors) const;
    label loopFace(label c, const Loop& loop) const;
    bool calcAnchors(label c, const Loop& loop, const std::vector<Vec3>& loopPts, std::set<label>& anchors) const;
    bool calcAnchorsImpl(label c, const Loop& loop, const std::vector<Vec3>& loopPts, std::set<label>& anchors) const;
    mutable bool anchorWarning_ = false;
    mutable std::string loopFaceWarning_;
    CutResult setRefinement(const LabelHash<Edge>& faceSplitCut);
    // cellCuts from cut edges: face cuts and the cell walks.
    void calcFaceCuts();
    bool walkPoint(label c, label startCut, label ex0, label ex1, label otherCut, std::size_t& nVisited,
                   Loop& visited) const;
    bool crossEdge(label c, label startCut, label f, label otherCut, std::size_t& nVisited, Loop& visited) const;
    bool addCut(label c, label cut, std::size_t& nVisited, Loop& visited) const;
    bool walkFace(label c, label startCut, label f, label cut, label& lastCut, label& beforeLastCut,
                  std::size_t& nVisited, Loop& visited) const;
    bool walkCell(label c, label startCut, label f, label cut, std::size_t& nVisited, Loop& visited) const;
    std::vector<Loop> faceCuts_;
    mutable std::string warning_;
    double snapTol_ = kSnapTol;  // the first message OpenFOAM's verbose cellCuts would print

    Addressing a_;
    const std::vector<Vec3>& cc_;
    std::vector<char> pointIsCut_, edgeIsCut_;
    std::vector<double> edgeWeight_;
    std::vector<Loop> cellLoops_;
    std::vector<std::set<label>> anchors_;
};

bool Cutter::cutHex(label c, const Vec3& refDir, Loop& loop, std::vector<double>& w) const {
    // meshTools::cutDirToEdge
    const auto& cEdges = a_.cellEdges[static_cast<std::size_t>(c)];
    std::set<label> done;
    double maxCos = -kGreat;
    label maxEdge = -1;
    auto parallel = [&](label e0) {
        std::vector<label> out{e0};
        label f = a_.otherFace(c, -1, e0);
        label e1 = a_.walkFace(f, e0, a_.edges[static_cast<std::size_t>(e0)].second, 2);
        f = a_.otherFace(c, f, e1);
        label e2 = a_.walkFace(f, e1, a_.edges[static_cast<std::size_t>(e1)].second, 2);
        f = a_.otherFace(c, f, e2);
        label e3 = a_.walkFace(f, e2, a_.edges[static_cast<std::size_t>(e2)].second, 2);
        out.push_back(e1);
        out.push_back(e2);
        out.push_back(e3);
        return out;
    };
    // meshTools::edgeToCutDir (the start edge is counted twice, the fourth
    // edge not at all, as OpenFOAM does).
    auto edgeToCutDir = [&](label start) {
        Vec3 avg = a_.normEdgeVec(start);
        label e = start, f = -1;
        for (int i = 0; i < 3; ++i) {
            f = a_.otherFace(c, f, e);
            const Vec3 ev = a_.normEdgeVec(e);
            if (dot(ev, avg) > 0)
                avg += ev;
            else
                avg -= ev;
            const label v = a_.edges[static_cast<std::size_t>(e)].second;
            e = a_.walkFace(f, e, v, 2);
        }
        const double s = std::sqrt(magSqr(avg));
        return avg / s;
    };
    for (int i = 0; i < 4; ++i)
        for (label e0 : cEdges) {
            if (done.count(e0)) continue;
            const double cs = std::abs(dot(edgeToCutDir(e0), refDir));
            if (cs > maxCos) {
                maxCos = cs;
                maxEdge = e0;
            }
            for (label e : parallel(e0)) done.insert(e);
        }
    // hexCellLooper::walkHex
    const auto [face0, face1] = a_.edgeFacesOnCell(c, maxEdge);
    (void)face1;
    loop.clear();
    w.clear();
    label f = face0, e = maxEdge;
    for (;;) {
        loop.push_back(edgeToEVert(e));
        w.push_back(0.5);
        if (loop.size() > 4) return false;
        f = a_.otherFace(c, f, e);
        e = a_.walkFace(f, e, a_.edges[static_cast<std::size_t>(e)].second, 2);
        if (e == maxEdge) break;
    }
    return true;
}

bool Cutter::cutGeom(label c, const Vec3& refDir, Loop& loop, std::vector<double>& w) const {
    return cutPlane(c, cc_[static_cast<std::size_t>(c)], refDir, loop, w);
}

bool Cutter::cutPlane(label c, const Vec3& origin, const Vec3& normal, Loop& loop, std::vector<double>& w) const {
    // geomCellLooper::cut(const plane&, ...)
    const Vec3 n = normalised(normal);
    auto distance = [&](const Vec3& p) { return std::abs(dot(p - origin, n)); };
    auto minEdgeLen = [&](label v) {
        double minLen = kGreat;
        for (label e : a_.pointEdges[static_cast<std::size_t>(v)])
            minLen = std::min(minLen, static_cast<double>(std::sqrt(magSqr(a_.edgeVec(e)))));
        return minLen;
    };
    Loop local;
    std::vector<double> localW;
    std::set<label> checked;
    for (label e : a_.cellEdges[static_cast<std::size_t>(c)]) {
        const auto& ed = a_.edges[static_cast<std::size_t>(e)];
        bool useStart = false, useEnd = false;
        if (checked.insert(ed.first).second) {
            if (distance(a_.pt(ed.first)) < kPointEqualTol * minEdgeLen(ed.first)) {
                local.push_back(ed.first);
                localW.push_back(-kGreat);
                useStart = true;
            }
        }
        if (checked.insert(ed.second).second) {
            if (distance(a_.pt(ed.second)) < kPointEqualTol * minEdgeLen(ed.second)) {
                local.push_back(ed.second);
                localW.push_back(-kGreat);
                useEnd = true;
            }
        }
        if (!useEnd && !useStart) {
            // plane::normalIntersect
            const Vec3 d = a_.edgeVec(e);
            double denom = dot(d, n);
            if (std::abs(denom) < kVSmall) denom = denom >= 0 ? kVSmall : -kVSmall;  // stabilise
            const double s = dot(origin - a_.pt(ed.first), n) / denom;
            if (s > -kPointEqualTol && s < 1 + kPointEqualTol) {
                label snap = -1;
                if (s < snapTol_)
                    snap = ed.first;
                else if (s > 1 - snapTol_)
                    snap = ed.second;
                if (snap == -1) {
                    local.push_back(edgeToEVert(e));
                    localW.push_back(s);
                } else if (!found(local, snap)) {
                    local.push_back(snap);
                    localW.push_back(-kGreat);
                }
            }
        }
    }
    if (local.size() <= 2) return false;
    std::vector<Vec3> lp(local.size());
    Vec3 ctr{};
    for (std::size_t i = 0; i < local.size(); ++i) {
        lp[i] = coord(local[i], localW[i]);
        ctr += lp[i];
    }
    ctr /= static_cast<double>(local.size());
    // geomCellLooper::getBase
    Vec3 base{1, 0, 0};
    double nComp = dot(n, base);
    if (std::abs(nComp) > 0.8) {
        base = Vec3{0, 1, 0};
        nComp = dot(n, base);
        if (std::abs(nComp) > 0.8) {
            base = Vec3{0, 0, 1};
            nComp = dot(n, base);
        }
    }
    const Vec3 e0 = normalised(base - nComp * n);
    const Vec3 e1 = cross(n, e0);
    std::vector<double> ang(local.size());
    for (std::size_t i = 0; i < local.size(); ++i) {
        const Vec3 toCtr = normalised(lp[i] - ctr);
        const double cs = dot(toCtr, e0), sn = dot(toCtr, e1);
        ang[i] = sn < -kSmall ? (3.0 + cs) * kPiByTwo : (1.0 - cs) * kPiByTwo;
    }
    std::vector<std::size_t> idx(local.size());
    for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    std::stable_sort(idx.begin(), idx.end(), [&](std::size_t x, std::size_t y) { return ang[x] < ang[y]; });
    loop.clear();
    w.clear();
    for (std::size_t i : idx) {
        loop.push_back(local[i]);
        w.push_back(localW[i]);
    }
    // Drop edge cuts whose two end points are the cuts before and after.
    auto edgeEndsCut = [&](std::size_t i) {
        const auto& ed = a_.edges[static_cast<std::size_t>(getEdge(loop[i]))];
        const label prev = loop[(i + loop.size() - 1) % loop.size()];
        const label next = loop[(i + 1) % loop.size()];
        if (!isEdge(prev) && !isEdge(next)) {
            const label v0 = prev, v1 = next;
            return (v0 == ed.first && v1 == ed.second) || (v0 == ed.second && v1 == ed.first);
        }
        return false;
    };
    std::vector<char> drop(loop.size(), 0);
    bool any = false;
    for (std::size_t i = 0; i < loop.size(); ++i)
        if (isEdge(loop[i]) && edgeEndsCut(i)) drop[i] = any = 1;
    if (any) {
        Loop fl;
        std::vector<double> fw;
        for (std::size_t i = 0; i < loop.size(); ++i)
            if (!drop[i]) {
                fl.push_back(loop[i]);
                fw.push_back(w[i]);
            }
        loop = std::move(fl);
        w = std::move(fw);
    }
    return true;
}

bool Cutter::validEdgeLoop(const Loop& loop, const std::vector<double>& w) const {
    for (std::size_t i = 0; i < loop.size(); ++i) {
        if (!isEdge(loop[i])) continue;
        const label e = getEdge(loop[i]);
        if (edgeIsCut_[static_cast<std::size_t>(e)]) {
            const double len = std::sqrt(magSqr(a_.edgeVec(e)));
            if (std::abs(w[i] - edgeWeight_[static_cast<std::size_t>(e)]) > snapTol_ * len) return false;
        }
    }
    return true;
}

label Cutter::loopFace(label c, const Loop& loop) const {
    for (label f : a_.cells[static_cast<std::size_t>(c)]) {
        const auto& fe = a_.faceEdges[static_cast<std::size_t>(f)];
        bool all = true;
        for (label cut : loop) {
            if (isEdge(cut) ? std::find(fe.begin(), fe.end(), getEdge(cut)) == fe.end() : !a_.faceUses(f, cut)) {
                all = false;
                break;
            }
        }
        if (all) return f;
    }
    return -1;
}

bool Cutter::calcAnchors(label c, const Loop& loop, const std::vector<Vec3>& loopPts, std::set<label>& anchors) const {
    // Every failure here is one OpenFOAM's cellCuts warns about (and dumps
    // OBJ files for).
    anchorWarning_ = true;
    const bool ok = calcAnchorsImpl(c, loop, loopPts, anchors);
    if (ok) anchorWarning_ = false;
    return ok;
}

bool Cutter::calcAnchorsImpl(label c, const Loop& loop, const std::vector<Vec3>& loopPts,
                             std::set<label>& anchors) const {
    const auto& cPoints = a_.cellPoints[static_cast<std::size_t>(c)];
    const auto& cEdges = a_.cellEdges[static_cast<std::size_t>(c)];
    const auto& cFaces = a_.cells[static_cast<std::size_t>(c)];
    std::map<label, int> pointStatus, edgeStatus;
    for (label cut : loop) {
        if (isEdge(cut))
            edgeStatus.emplace(getEdge(cut), 0);
        else
            pointStatus.emplace(getVertex(cut), 0);
    }
    for (label e : cEdges) {
        const auto& ed = a_.edges[static_cast<std::size_t>(e)];
        if (pointStatus.count(ed.first) && pointStatus.count(ed.second)) edgeStatus.emplace(e, 0);
    }
    auto firstUnique = [&]() -> label {
        for (std::size_t i = 0; i < cPoints.size(); ++i)
            if (!pointStatus.count(cPoints[i])) return static_cast<label>(i);
        return -1;
    };
    // cellCuts::walkEdges (depth first, as the recursion)
    std::function<void(label, int)> walk = [&](label p, int status) {
        if (!pointStatus.emplace(p, status).second) return;
        for (label e : a_.pointEdges[static_cast<std::size_t>(p)])
            if (a_.edgeOnCell(c, e) && edgeStatus.emplace(e, status).second) walk(a_.otherVertex(e, p), status);
    };
    label u = firstUnique();
    if (u == -1) return false;
    walk(cPoints[static_cast<std::size_t>(u)], 1);
    u = firstUnique();
    if (u == -1) return false;
    walk(cPoints[static_cast<std::size_t>(u)], 2);
    if (firstUnique() != -1) return false;
    std::vector<label> set1, set2;
    std::set<label> faces1, faces2;
    for (const auto& [p, s] : pointStatus) {
        if (s == 1) set1.push_back(p);
        if (s == 2) set2.push_back(p);
        if (s == 0) continue;
        for (label f : a_.pointFaces[static_cast<std::size_t>(p)])
            if (a_.faceOnCell(c, f)) (s == 1 ? faces1 : faces2).insert(f);
    }
    if (faces1.size() < 3 || faces2.size() < 3) return false;
    for (label f : cFaces) {
        const auto fv = a_.faceVerts(f);
        bool has1 = false, has2 = false;
        int prev = pointStatus.at(fv[0]);
        auto step = [&](int s) {
            if (s == prev || s == 0) {
            } else if (s == 1) {
                if (has1) return false;
                has1 = true;
            } else {
                if (has2) return false;
                has2 = true;
            }
            prev = s;
            return true;
        };
        for (std::size_t i = 0; i < fv.size(); ++i) {
            if (!step(pointStatus.at(fv[i]))) return false;
            const label e = a_.findEdge(fv[i], fv[(i + 1) % fv.size()]);
            if (!step(edgeStatus.at(e))) return false;
        }
    }
    const Vec3 areaNorm = polyAreaNormal(loopPts);
    const Vec3 ctr = polyCentre(loopPts);
    auto consistent = [&](const std::vector<label>& pts) {
        Vec3 avg{};
        for (label p : pts) avg += a_.pt(p);
        avg /= static_cast<double>(pts.size());
        return dot(avg - ctr, areaNorm) > 0;
    };
    const bool ok1 = consistent(set1);
    if (ok1 == consistent(set2))
        throw std::runtime_error("cell " + std::to_string(c) +
                                 ": both sides of a cut lie on the same side of its loop");
    const auto& use = ok1 ? set1 : set2;
    anchors = std::set<label>(use.begin(), use.end());
    return true;
}

bool Cutter::validLoop(label c, const Loop& loop, const std::vector<double>& w, const LabelHash<Edge>& global,
                       LabelHash<Edge>& split, std::set<label>& anchors) const {
    if (loop.size() < 2) return false;
    const auto& cFaces = a_.cells[static_cast<std::size_t>(c)];
    for (std::size_t i = 0; i < loop.size(); ++i) {
        const label cut = loop[i], next = loop[(i + 1) % loop.size()];
        label face = -1;
        // OpenFOAM's edgeEdgeToFace etc.: -1 (an invalid loop) when no face
        // of the cell holds both cuts.
        auto faceWith = [&](auto pred) -> label {
            for (label f : cFaces)
                if (pred(f)) return f;
            return -2;
        };
        auto hasEdge = [&](label f, label e) {
            const auto& fe = a_.faceEdges[static_cast<std::size_t>(f)];
            return std::find(fe.begin(), fe.end(), e) != fe.end();
        };
        if (isEdge(cut)) {
            const label e = getEdge(cut);
            if (isEdge(next)) {
                const label ne = getEdge(next);
                face = faceWith([&](label f) { return hasEdge(f, e) && hasEdge(f, ne); });
            } else {
                const label nv = getVertex(next);
                const auto& ed = a_.edges[static_cast<std::size_t>(e)];
                if (ed.first != nv && ed.second != nv)
                    face = faceWith([&](label f) { return hasEdge(f, e) && a_.faceUses(f, nv); });
            }
        } else {
            const label v = getVertex(cut);
            if (isEdge(next)) {
                const label ne = getEdge(next);
                const auto& ed = a_.edges[static_cast<std::size_t>(ne)];
                if (ed.first != v && ed.second != v)
                    face = faceWith([&](label f) { return hasEdge(f, ne) && a_.faceUses(f, v); });
            } else {
                const label nv = getVertex(next);
                if (a_.findEdge(v, nv) == -1)
                    face = faceWith([&](label f) { return a_.faceUses(f, v) && a_.faceUses(f, nv); });
            }
        }
        if (face == -2) return false;
        if (face != -1) {
            const Edge ce{cut, next};
            if (!global.found(face))
                split.insert(face, ce);
            else if (!sameEdge(global.at(face), ce))
                return false;
        }
    }
    if (const label lf = loopFace(c, loop); lf != -1) {
        loopFaceWarning_ = "Found loop on cell " + std::to_string(c) + " with all points on face " + std::to_string(lf);
        return false;
    }
    std::vector<Vec3> lp(loop.size());
    for (std::size_t i = 0; i < loop.size(); ++i) lp[i] = coord(loop[i], w[i]);
    return calcAnchors(c, loop, lp, anchors);
}

CutResult Cutter::run(const std::vector<label>& cellList, const Vec3& dir) {
    return run(cellList, std::vector<Vec3>(cellList.size(), dir), false);
}

CutResult Cutter::run(const std::vector<label>& cellList, const std::vector<Vec3>& dirs, bool geometric, bool dropBad) {
    // cellCuts::setFromCellCutter
    LabelHash<Edge> faceSplitCut(cellList.size());
    std::vector<label> badCells;
    for (std::size_t ci = 0; ci < cellList.size(); ++ci) {
        const label c = cellList[ci];
        const Vec3 unitDir = dirs[ci];
        Loop loop;
        std::vector<double> w;
        const bool hex = !geometric && a_.isHex(c);
        const bool good = hex ? cutHex(c, unitDir, loop, w) : cutGeom(c, unitDir, loop, w);
        if (!good) {
            if (hex) throw std::runtime_error("cell " + std::to_string(c) + ": the hexahedron walk failed");
            continue;  // no loop: the cell is not cut
        }
        std::set<label> anchors;
        LabelHash<Edge> split(loop.size());
        const bool ok = validEdgeLoop(loop, w) && validLoop(c, loop, w, faceSplitCut, split, anchors);
        if (!ok && dropBad) {
            // (OpenFOAM warns "Found loop on cell ... unexpected bad cut"
            // and leaves the cell uncut.)
            badCells.push_back(c);
            continue;
        }
        if (!ok) throw std::runtime_error("cell " + std::to_string(c) + ": a loop that does not fit the other cuts");
        cellLoops_[static_cast<std::size_t>(c)] = loop;
        anchors_[static_cast<std::size_t>(c)] = anchors;
        for (label f : split.order()) faceSplitCut.insert(f, split.at(f));
        for (std::size_t i = 0; i < loop.size(); ++i) {
            if (isEdge(loop[i])) {
                edgeIsCut_[static_cast<std::size_t>(getEdge(loop[i]))] = 1;
                edgeWeight_[static_cast<std::size_t>(getEdge(loop[i]))] = w[i];
            } else {
                pointIsCut_[static_cast<std::size_t>(getVertex(loop[i]))] = 1;
            }
        }
    }

    CutResult r = setRefinement(faceSplitCut);
    r.badCells = std::move(badCells);
    return r;
}

CutResult Cutter::setRefinement(const LabelHash<Edge>& faceSplitCut) {
    // meshCutter::setRefinement
    const PolyMesh& m = a_.m;
    CutResult r;
    r.faces.resize(static_cast<std::size_t>(a_.nF));
    std::vector<label> patchOf(static_cast<std::size_t>(a_.nF), -1);
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi)
        for (label i = 0; i < m.patches[pi].size; ++i)
            patchOf[static_cast<std::size_t>(m.patches[pi].start + i)] = static_cast<label>(pi);
    for (label f = 0; f < a_.nF; ++f) {
        CutFace& t = r.faces[static_cast<std::size_t>(f)];
        t.v = a_.faceVerts(f);
        t.own = m.owner[static_cast<std::size_t>(f)];
        t.nei = f < a_.nInt ? m.neighbour[static_cast<std::size_t>(f)] : -1;
        t.patch = patchOf[static_cast<std::size_t>(f)];
        t.master = f;
    }
    std::unordered_map<std::uint64_t, label> addedPoint;
    for (std::size_t e = 0; e < a_.edges.size(); ++e) {
        if (!edgeIsCut_[e]) continue;
        const auto& ed = a_.edges[e];
        const double wt = edgeWeight_[e];
        addedPoint[edgeKey(ed.first, ed.second)] = a_.nP + static_cast<label>(r.newPoints.size());
        r.newPoints.push_back(wt * a_.pt(ed.second) + (1.0 - wt) * a_.pt(ed.first));
        r.newPointMaster.push_back(ed.first);
    }
    std::vector<label> addedCell(static_cast<std::size_t>(a_.nC), -1);
    for (label c = 0; c < a_.nC; ++c)
        if (!cellLoops_[static_cast<std::size_t>(c)].empty()) {
            addedCell[static_cast<std::size_t>(c)] = a_.nC + static_cast<label>(r.addedCellMaster.size());
            r.addedCellMaster.push_back(c);
        }
    auto pointOnEdge = [&](label e) -> label {
        const auto& ed = a_.edges[static_cast<std::size_t>(e)];
        auto it = addedPoint.find(edgeKey(ed.first, ed.second));
        return it == addedPoint.end() ? -1 : it->second;
    };
    // Loop faces (owner the cut cell, neighbour its added cell).
    for (label c = 0; c < a_.nC; ++c) {
        const Loop& loop = cellLoops_[static_cast<std::size_t>(c)];
        if (loop.empty()) continue;
        CutFace t;
        for (std::size_t i = 0; i < loop.size(); ++i) {
            const label cut = loop[i];
            if (isEdge(cut)) {
                t.v.push_back(pointOnEdge(getEdge(cut)));
            } else {
                t.v.push_back(cut);
                const label next = loop[(i + 1) % loop.size()];
                if (!isEdge(next)) {
                    const label e = a_.findEdge(cut, next);
                    if (e != -1 && pointOnEdge(e) != -1) t.v.push_back(pointOnEdge(e));
                }
            }
        }
        t.own = c;
        t.nei = addedCell[static_cast<std::size_t>(c)];
        t.master = -1;
        r.faces.push_back(std::move(t));
    }
    auto addEdgeCuts = [&](label f) {
        const auto fv = a_.faceVerts(f);
        std::vector<label> out;
        for (std::size_t i = 0; i < fv.size(); ++i) {
            out.push_back(fv[i]);
            auto it = addedPoint.find(edgeKey(fv[i], fv[(i + 1) % fv.size()]));
            if (it != addedPoint.end()) out.push_back(it->second);
        }
        return out;
    };
    auto uses = [&](const std::vector<label>& f, const std::set<label>& pts) {
        for (label p : f)
            if (pts.count(p)) return true;
        return false;
    };
    auto isIn = [&](const Edge& two, const Loop& cuts) {
        auto it = std::find(cuts.begin(), cuts.end(), two.first);
        if (it == cuts.end()) return false;
        const std::size_t i = static_cast<std::size_t>(it - cuts.begin()), n = cuts.size();
        return cuts[(i + 1) % n] == two.second || cuts[(i + n - 1) % n] == two.second;
    };
    auto setFace = [&](CutFace& t, std::vector<label> v, label own, label nei) {
        if (nei == -1 || own < nei) {
            t.v = std::move(v);
            t.own = own;
            t.nei = nei;
        } else {
            if (v.size() > 1) std::reverse(v.begin() + 1, v.end());
            t.v = std::move(v);
            t.own = nei;
            t.nei = own;
        }
    };
    auto sideOf = [&](label cell, const std::vector<label>& verts, const std::vector<label>& whole,
                      const Edge& splitEdge) -> std::pair<label, label> {
        // (cell of f0, cell of f1)
        const Loop& loop = cellLoops_[static_cast<std::size_t>(cell)];
        if (loop.empty()) return {cell, cell};
        const label added = addedCell[static_cast<std::size_t>(cell)];
        const auto& anc = anchors_[static_cast<std::size_t>(cell)];
        if (isIn(splitEdge, loop))
            return uses(verts, anc) ? std::pair<label, label>{added, cell} : std::pair<label, label>{cell, added};
        return uses(whole, anc) ? std::pair<label, label>{added, added} : std::pair<label, label>{cell, cell};
    };
    std::vector<char> upToDate(static_cast<std::size_t>(a_.nF), 0);
    std::vector<CutFace> splitAdded;
    for (label f : faceSplitCut.order()) {
        const Edge& se = faceSplitCut.at(f);
        const std::vector<label> nf = addEdgeCuts(f);
        auto vertOf = [&](label cut) { return isEdge(cut) ? pointOnEdge(getEdge(cut)) : cut; };
        const label v0 = vertOf(se.first), v1 = vertOf(se.second);
        const auto i0 = std::find(nf.begin(), nf.end(), v0), i1 = std::find(nf.begin(), nf.end(), v1);
        if (i0 == nf.end() || i1 == nf.end()) throw std::runtime_error("a split face misses its cut points");
        const std::size_t s0 = static_cast<std::size_t>(i0 - nf.begin()),
                          s1 = static_cast<std::size_t>(i1 - nf.begin());
        std::vector<label> f0, f1;
        for (std::size_t k = s0;; k = (k + 1) % nf.size()) {
            f0.push_back(nf[k]);
            if (k == s1) break;
        }
        for (std::size_t k = s1;; k = (k + 1) % nf.size()) {
            f1.push_back(nf[k]);
            if (k == s0) break;
        }
        const label own = m.owner[static_cast<std::size_t>(f)];
        const label nei = f < a_.nInt ? m.neighbour[static_cast<std::size_t>(f)] : -1;
        const std::vector<label> whole = a_.faceVerts(f);
        const auto [o0, o1] = sideOf(own, f0, whole, se);
        label n0 = -1, n1 = -1;
        if (nei != -1) std::tie(n0, n1) = sideOf(nei, f0, whole, se);
        CutFace add;
        add.patch = patchOf[static_cast<std::size_t>(f)];
        add.master = f;
        setFace(add, f0, o0, n0);
        splitAdded.push_back(std::move(add));
        setFace(r.faces[static_cast<std::size_t>(f)], f1, o1, n1);
        upToDate[static_cast<std::size_t>(f)] = 1;
    }
    for (auto& t : splitAdded) r.faces.push_back(std::move(t));
    // meshCutter::faceCells
    auto faceCells = [&](label f, label& own, label& nei) {
        const std::vector<label> fv = a_.faceVerts(f);
        own = m.owner[static_cast<std::size_t>(f)];
        if (!cellLoops_[static_cast<std::size_t>(own)].empty() && uses(fv, anchors_[static_cast<std::size_t>(own)]))
            own = addedCell[static_cast<std::size_t>(own)];
        nei = -1;
        if (f < a_.nInt) {
            nei = m.neighbour[static_cast<std::size_t>(f)];
            if (!cellLoops_[static_cast<std::size_t>(nei)].empty() && uses(fv, anchors_[static_cast<std::size_t>(nei)]))
                nei = addedCell[static_cast<std::size_t>(nei)];
        }
    };
    for (std::size_t e = 0; e < a_.edges.size(); ++e) {
        if (!edgeIsCut_[e]) continue;
        for (label f : a_.edgeFaces[e]) {
            if (upToDate[static_cast<std::size_t>(f)]) continue;
            label own, nei;
            faceCells(f, own, nei);
            setFace(r.faces[static_cast<std::size_t>(f)], addEdgeCuts(f), own, nei);
            upToDate[static_cast<std::size_t>(f)] = 1;
        }
    }
    for (label c = 0; c < a_.nC; ++c) {
        if (cellLoops_[static_cast<std::size_t>(c)].empty()) continue;
        for (label f : a_.cells[static_cast<std::size_t>(c)]) {
            if (upToDate[static_cast<std::size_t>(f)]) continue;
            label own, nei;
            faceCells(f, own, nei);
            setFace(r.faces[static_cast<std::size_t>(f)], a_.faceVerts(f), own, nei);
            upToDate[static_cast<std::size_t>(f)] = 1;
        }
    }
    return r;
}

// cellCuts::calcFaceCuts: per face, the cut points and edges in face order,
// from the first cut after an uncut stretch.
void Cutter::calcFaceCuts() {
    faceCuts_.assign(static_cast<std::size_t>(a_.nF), {});
    for (label f = 0; f < a_.nF; ++f) {
        const auto fv = a_.faceVerts(f);
        const std::size_t n = fv.size();
        Loop& cuts = faceCuts_[static_cast<std::size_t>(f)];
        auto edgeCut = [&](label v0, label v1) {
            return edgeIsCut_[static_cast<std::size_t>(a_.findEdge(v0, v1))] != 0;
        };
        long startFp = -1;
        for (std::size_t fp = 0; fp < n; ++fp) {
            const label v0 = fv[fp];
            if (pointIsCut_[static_cast<std::size_t>(v0)]) {
                const label vm = fv[(fp + n - 1) % n];
                if (!pointIsCut_[static_cast<std::size_t>(vm)] && !edgeCut(v0, vm)) {
                    cuts.push_back(v0);
                    startFp = static_cast<long>((fp + 1) % n);
                    break;
                }
            }
        }
        if (startFp == -1) {
            for (std::size_t fp = 0; fp < n; ++fp) {
                const std::size_t fp1 = (fp + 1) % n;
                const label e = a_.findEdge(fv[fp], fv[fp1]);
                if (edgeIsCut_[static_cast<std::size_t>(e)] && !pointIsCut_[static_cast<std::size_t>(fv[fp])]) {
                    cuts.push_back(edgeToEVert(e));
                    startFp = static_cast<long>(fp1);
                    break;
                }
            }
        }
        if (startFp == -1) startFp = 0;
        std::size_t fp = static_cast<std::size_t>(startFp);
        bool allCut = true;
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t fp1 = (fp + 1) % n;
            const label e = a_.findEdge(fv[fp], fv[fp1]);
            if (pointIsCut_[static_cast<std::size_t>(fv[fp])])
                cuts.push_back(fv[fp]);
            else
                allCut = false;
            if (edgeIsCut_[static_cast<std::size_t>(e)]) cuts.push_back(edgeToEVert(e));
            fp = fp1;
        }
        if (allCut) {
            if (warning_.empty()) warning_ = "face " + std::to_string(f) + " has all its vertices cut";
            cuts.clear();
        }
        if (cuts.size() > 1 && cuts.back() == cuts.front()) cuts.pop_back();
    }
}

bool Cutter::addCut(label c, label cut, std::size_t& nVisited, Loop& visited) const {
    for (std::size_t i = 0; i < nVisited; ++i)
        if (visited[i] == cut) {
            // OpenFOAM prints "For cell c : trying to add duplicate cut".
            if (warning_.empty()) warning_ = "cell " + std::to_string(c) + ": a walk meets a cut twice";
            return false;
        }
    visited[nVisited++] = cut;
    return true;
}

bool Cutter::walkFace(label c, label, label f, label cut, label& lastCut, label& beforeLastCut, std::size_t& nVisited,
                      Loop& visited) const {
    const Loop& fc = faceCuts_[static_cast<std::size_t>(f)];
    if (fc.size() < 2) return false;
    if (fc.size() == 2) {
        if (!addCut(c, cut, nVisited, visited)) return false;
        beforeLastCut = cut;
        lastCut = fc[0] == cut ? fc[1] : fc[0];
        return true;
    }
    if (fc.front() == cut) {
        for (std::size_t i = 0; i + 1 < fc.size(); ++i)
            if (!addCut(c, fc[i], nVisited, visited)) return false;
        beforeLastCut = fc[fc.size() - 2];
        lastCut = fc.back();
    } else if (fc.back() == cut) {
        for (std::size_t i = fc.size() - 1; i >= 1; --i)
            if (!addCut(c, fc[i], nVisited, visited)) return false;
        beforeLastCut = fc[1];
        lastCut = fc[0];
    } else {
        if (warning_.empty()) warning_ = "cell " + std::to_string(c) + ": a walk starts in the middle of a face's cuts";
        return false;
    }
    return true;
}

bool Cutter::walkPoint(label c, label startCut, label ex0, label ex1, label otherCut, std::size_t& nVisited,
                       Loop& visited) const {
    for (label of : a_.pointFaces[static_cast<std::size_t>(getVertex(otherCut))]) {
        if (of != ex0 && of != ex1 && a_.faceOnCell(c, of)) {
            const std::size_t old = nVisited;
            if (walkCell(c, startCut, of, otherCut, nVisited, visited)) return true;
            nVisited = old;
        }
    }
    return false;
}

bool Cutter::crossEdge(label c, label startCut, label f, label otherCut, std::size_t& nVisited, Loop& visited) const {
    const label of = a_.otherFace(c, f, getEdge(otherCut));
    const std::size_t old = nVisited;
    if (walkCell(c, startCut, of, otherCut, nVisited, visited)) return true;
    nVisited = old;
    return false;
}

bool Cutter::walkCell(label c, label startCut, label f, label cut, std::size_t& nVisited, Loop& visited) const {
    label lastCut = -1, beforeLastCut = -1;
    if (!walkFace(c, startCut, f, cut, lastCut, beforeLastCut, nVisited, visited)) return false;
    if (lastCut == startCut) return nVisited >= 3;
    if (isEdge(beforeLastCut)) {
        if (isEdge(lastCut)) return crossEdge(c, startCut, f, lastCut, nVisited, visited);
        return walkPoint(c, startCut, f, -1, lastCut, nVisited, visited);
    }
    if (isEdge(lastCut)) return crossEdge(c, startCut, f, lastCut, nVisited, visited);
    const label e = a_.findEdge(getVertex(beforeLastCut), getVertex(lastCut));
    const auto& fe = a_.faceEdges[static_cast<std::size_t>(f)];
    if (e != -1 && std::find(fe.begin(), fe.end(), e) != fe.end()) {
        const auto [f0, f1] = a_.edgeFacesOnCell(c, e);
        return walkPoint(c, startCut, f0, f1, lastCut, nVisited, visited);
    }
    return walkPoint(c, startCut, f, -1, lastCut, nVisited, visited);
}

CutResult Cutter::runEdges(const std::vector<label>& cells, const std::vector<label>& cutEdges,
                           const std::vector<double>& weights) {
    for (std::size_t i = 0; i < cutEdges.size(); ++i) {
        edgeIsCut_[static_cast<std::size_t>(cutEdges[i])] = 1;
        edgeWeight_[static_cast<std::size_t>(cutEdges[i])] = weights[i];
    }
    for (std::size_t e = 0; e < edgeIsCut_.size(); ++e) {
        if (!edgeIsCut_[e]) continue;
        if (edgeWeight_[e] < 0 || edgeWeight_[e] > 1)
            throw std::runtime_error("Weight out of range [0,1]. Edge " + std::to_string(e));
    }
    // cellCuts::calcCellLoops
    calcFaceCuts();
    std::vector<long> nCutFaces(static_cast<std::size_t>(a_.nC), 0);
    constexpr long kMin = std::numeric_limits<long>::min() / 2;
    for (label f = 0; f < a_.nF; ++f) {
        const std::size_t n = faceCuts_[static_cast<std::size_t>(f)].size();
        const auto own = static_cast<std::size_t>(a_.m.owner[static_cast<std::size_t>(f)]);
        if (n == static_cast<std::size_t>(a_.m.faceSize(f))) {
            nCutFaces[own] = kMin;
            if (f < a_.nInt) nCutFaces[static_cast<std::size_t>(a_.m.neighbour[static_cast<std::size_t>(f)])] = kMin;
        } else if (n >= 2) {
            ++nCutFaces[own];
            if (f < a_.nInt) ++nCutFaces[static_cast<std::size_t>(a_.m.neighbour[static_cast<std::size_t>(f)])];
        }
    }
    Loop visited(static_cast<std::size_t>(a_.nP) + edgeIsCut_.size());
    for (label c : cells) {
        bool ok = false;
        std::size_t nVisited = 0;
        if (nCutFaces[static_cast<std::size_t>(c)] >= 1) {
            for (label f : a_.cells[static_cast<std::size_t>(c)]) {
                const Loop& fc = faceCuts_[static_cast<std::size_t>(f)];
                if (fc.size() >= 2) {
                    nVisited = 0;
                    ok = walkCell(c, fc[0], f, fc[0], nVisited, visited);
                    if (ok) break;
                }
            }
            if (!ok && warning_.empty()) warning_ = "no valid loop for cell " + std::to_string(c);
        }
        cellLoops_[static_cast<std::size_t>(c)] =
            ok ? Loop(visited.begin(), visited.begin() + static_cast<long>(nVisited)) : Loop();
    }
    // cellCuts::setFromCellLoops: every loop checked again, in cell order.
    std::fill(pointIsCut_.begin(), pointIsCut_.end(), 0);
    std::fill(edgeIsCut_.begin(), edgeIsCut_.end(), 0);
    LabelHash<Edge> faceSplitCut(cells.size());
    for (label c = 0; c < a_.nC; ++c) {
        Loop& loop = cellLoops_[static_cast<std::size_t>(c)];
        if (loop.empty()) continue;
        std::vector<double> w(loop.size(), -kGreat);
        for (std::size_t i = 0; i < loop.size(); ++i)
            if (isEdge(loop[i])) w[i] = edgeWeight_[static_cast<std::size_t>(getEdge(loop[i]))];
        std::set<label> anchors;
        LabelHash<Edge> split(loop.size());
        if (!validLoop(c, loop, w, faceSplitCut, split, anchors)) {
            if (warning_.empty()) warning_ = "illegal loop for cell " + std::to_string(c);
            loop.clear();
            anchors_[static_cast<std::size_t>(c)].clear();
            continue;
        }
        anchors_[static_cast<std::size_t>(c)] = anchors;
        for (label f : split.order()) faceSplitCut.insert(f, split.at(f));
        for (label cut : loop) {
            if (isEdge(cut))
                edgeIsCut_[static_cast<std::size_t>(getEdge(cut))] = 1;
            else
                pointIsCut_[static_cast<std::size_t>(getVertex(cut))] = 1;
        }
    }
    for (std::size_t e = 0; e < edgeIsCut_.size(); ++e)
        if (!edgeIsCut_[e]) edgeWeight_[e] = -kGreat;
    if (!warning_.empty()) throw std::runtime_error(warning_);
    return setRefinement(faceSplitCut);
}


// splitCells' largerAngle: whether faces f0 and f1 of cell c (unit normals
// n0, n1) make an angle larger than the feature angle (sin only picks the
// quadrant).
bool Cutter::largerAngle(label c, label f0, label f1, const Vec3& n0, const Vec3& n1, double cosAngle,
                         double sinAngle) const {
    const auto& own = a_.m.owner;
    const bool sameFaceOrder = !((own[static_cast<std::size_t>(f0)] == c) ^ (own[static_cast<std::size_t>(f1)] == c));
    double normalCosAngle = dot(n0, n1);
    if (sameFaceOrder) normalCosAngle = -normalCosAngle;
    const Vec3 c1c0 = normalised(polyCentre(a_.facePoints(f1)) - polyCentre(a_.facePoints(f0)));
    double fcCosAngle = dot(n0, c1c0);
    if (own[static_cast<std::size_t>(f0)] != c) fcCosAngle = -fcCosAngle;
    if (sinAngle < 0.0) {
        if (fcCosAngle <= 0) return false;
        return !(normalCosAngle < cosAngle);
    }
    if (fcCosAngle > 0) return true;
    return !(normalCosAngle > cosAngle);
}

// splitCells' splitHex: the hexahedron cut along edge e into two prisms
// (the loop through e's points and the points two on round the side faces).
bool Cutter::splitHexLoop(label c, label e, Loop& loop) const {
    const auto& ed = a_.edges[static_cast<std::size_t>(e)];
    label leftI = -1, rightI = -1, leftFp = -1, rightFp = -1;
    for (label f : a_.cells[static_cast<std::size_t>(c)]) {
        const std::vector<label> fv = a_.faceVerts(f);
        auto find = [&](label v) -> label {
            for (std::size_t i = 0; i < fv.size(); ++i)
                if (fv[i] == v) return static_cast<label>(i);
            return -1;
        };
        const label fp0 = find(ed.first), fp1 = find(ed.second);
        if (fp0 == -1) {
            if (fp1 != -1) {
                rightI = f;
                rightFp = fp1;
                if (leftI != -1) break;
            }
        } else if (fp1 == -1) {
            leftI = f;
            leftFp = fp0;
            if (rightI != -1) break;
        }
    }
    if (leftI == -1 || rightI == -1) throw std::runtime_error("splitHex: no side faces for cell " + std::to_string(c));
    const std::vector<label> lf = a_.faceVerts(leftI), rf = a_.faceVerts(rightI);
    loop = {ed.first, lf[static_cast<std::size_t>((leftFp + 2) % static_cast<label>(lf.size()))],
            rf[static_cast<std::size_t>((rightFp + 2) % static_cast<label>(rf.size()))], ed.second};
    return true;
}

SplitPass Cutter::runSplit(const std::vector<label>& candidates, double minCos, double minSin, bool geometry) {
    // splitCells' collectCuts: per candidate cell, its first edge (cell-edge
    // order) whose two faces make a larger angle than the feature angle.
    SplitPass out;
    std::vector<Loop> loops;
    std::vector<std::vector<double>> weights;
    for (label c : candidates) {
        for (label e : a_.cellEdges[static_cast<std::size_t>(c)]) {
            const auto [f0, f1] = a_.edgeFacesOnCell(c, e);
            const Vec3 n0 = normalised(polyAreaNormal(a_.facePoints(f0)));
            const Vec3 n1 = normalised(polyAreaNormal(a_.facePoints(f1)));
            if (!largerAngle(c, f0, f1, n0, n1, minCos, minSin)) continue;
            Loop loop;
            std::vector<double> w;
            bool ok = false;
            if (!geometry && a_.isHex(c)) {
                ok = splitHexLoop(c, e, loop);
                w.assign(loop.size(), -kGreat);
            } else {
                const auto& own = a_.m.owner;
                const Vec3 halfNorm = ((own[static_cast<std::size_t>(f0)] == c) ^ (own[static_cast<std::size_t>(f1)] == c))
                                          ? 0.5 * (n0 - n1)
                                          : 0.5 * (n0 + n1);
                const auto& ed = a_.edges[static_cast<std::size_t>(e)];
                const Vec3 eVec = normalised(a_.edgeVec(e));
                Vec3 planeN = cross(eVec, halfNorm);
                planeN += 0.01 * halfNorm;
                planeN = normalised(planeN);
                if (std::sqrt(magSqr(planeN)) < kVSmall)
                    throw std::runtime_error("cell " + std::to_string(c) + ": degenerate cut plane");
                ok = cutPlane(c, a_.pt(ed.first), planeN, loop, w);
            }
            if (ok) {
                out.cutCells.push_back(c);
                loops.push_back(loop);
                weights.push_back(w);
                break;
            }
        }
    }
    // cellCuts from the cell loops: each checked in turn against the cuts
    // kept so far (invalid ones dropped), then meshCutter.
    LabelHash<Edge> faceSplitCut(out.cutCells.size());
    for (std::size_t i = 0; i < out.cutCells.size(); ++i) {
        const label c = out.cutCells[i];
        const Loop& loop = loops[i];
        const std::vector<double>& w = weights[i];
        if (loop.empty()) continue;
        std::set<label> anchors;
        LabelHash<Edge> split(loop.size());
        anchorWarning_ = false;
        loopFaceWarning_.clear();
        if (!(validEdgeLoop(loop, w) && validLoop(c, loop, w, faceSplitCut, split, anchors))) {
            if (!loopFaceWarning_.empty()) out.warnings.push_back(loopFaceWarning_);
            if (anchorWarning_)
                throw std::runtime_error("cell " + std::to_string(c) +
                                         ": a loop OpenFOAM warns about (and writes debug OBJ files for)");
            cellLoops_[static_cast<std::size_t>(c)].clear();
            continue;
        }
        cellLoops_[static_cast<std::size_t>(c)] = loop;
        anchors_[static_cast<std::size_t>(c)] = anchors;
        for (label f : split.order()) faceSplitCut.insert(f, split.at(f));
        for (std::size_t k = 0; k < loop.size(); ++k) {
            if (isEdge(loop[k])) {
                edgeIsCut_[static_cast<std::size_t>(getEdge(loop[k]))] = 1;
                edgeWeight_[static_cast<std::size_t>(getEdge(loop[k]))] = w[k];
            } else {
                pointIsCut_[static_cast<std::size_t>(getVertex(loop[k]))] = 1;
            }
        }
    }
    out.looped.assign(static_cast<std::size_t>(a_.nC), 0);
    for (label c = 0; c < a_.nC; ++c)
        if (!cellLoops_[static_cast<std::size_t>(c)].empty()) {
            out.looped[static_cast<std::size_t>(c)] = 1;
            ++out.nLoops;
        }
    if (out.nLoops > 0) out.cut = setRefinement(faceSplitCut);
    return out;
}

}  // namespace

std::uint64_t edgeKey(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint32_t>(b);
}

// OpenFOAM's edge numbering (primitiveMesh::calcEdges): sorted by lower then
// higher point; when the points are numbered internal-first (every point of a
// boundary face after all others) grouped as internal-internal, internal-
// boundary, internal edges between boundary points, boundary-face edges.
std::unordered_map<std::uint64_t, label> foamEdgeNumbers(const PolyMesh& m) {
    const label nP = m.nPoints();
    std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
    std::vector<std::uint64_t> bEdges;
    label nb = 0;
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            const label p = m.face(f)[i];
            if (!onBoundary[static_cast<std::size_t>(p)]) {
                onBoundary[static_cast<std::size_t>(p)] = 1;
                ++nb;
            }
            bEdges.push_back(edgeKey(p, m.face(f)[(i + 1) % n]));
        }
    }
    std::sort(bEdges.begin(), bEdges.end());
    bEdges.erase(std::unique(bEdges.begin(), bEdges.end()), bEdges.end());
    const label nip = nP - nb;
    bool ordered = true;
    for (label p = 0; p < nP && ordered; ++p)
        if (!onBoundary[static_cast<std::size_t>(p)] && p >= nip) ordered = false;
    // Every edge once, keyed (lower << 32 | higher): sorted by category,
    // then lower, then higher point.
    std::vector<std::uint64_t> keys;
    keys.reserve(m.faceVertices.size());
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) keys.push_back(edgeKey(m.face(f)[i], m.face(f)[(i + 1) % n]));
    }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    std::vector<std::pair<int, std::uint64_t>> all;
    all.reserve(keys.size());
    for (const std::uint64_t k : keys) {
        const label a = static_cast<label>(k >> 32), b = static_cast<label>(k & 0xffffffffu);
        int cat = 0;
        if (ordered) {
            if (std::binary_search(bEdges.begin(), bEdges.end(), k))
                cat = 3;
            else if (a < nip && b < nip)
                cat = 0;
            else if (a < nip || b < nip)
                cat = 1;
            else
                cat = 2;
        }
        all.emplace_back(cat, k);
    }
    std::stable_sort(all.begin(), all.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    std::unordered_map<std::uint64_t, label> idx;
    idx.reserve(all.size() * 2);
    for (std::size_t e = 0; e < all.size(); ++e) idx[all[e].second] = static_cast<label>(e);
    return idx;
}

CutResult cutCells(const PolyMesh& m, const std::vector<Vec3>& cellCentres, const std::vector<label>& cells,
                   const Vec3& dir) {
    Cutter cutter(m, cellCentres);
    return cutter.run(cells, dir);
}

CutResult cutCellsDirs(const PolyMesh& m, const std::vector<Vec3>& cellCentres, const std::vector<label>& cells,
                       const std::vector<Vec3>& dirs, bool geometric, bool dropBad) {
    Cutter cutter(m, cellCentres);
    return cutter.run(cells, dirs, geometric, dropBad);
}

CutResult cutCellsByEdges(const PolyMesh& m, const std::vector<label>& cells, const std::vector<label>& cutEdges,
                          const std::vector<double>& weights) {
    static const std::vector<Vec3> noCentres;
    Cutter cutter(m, noCentres);
    return cutter.runEdges(cells, cutEdges, weights);
}

SplitPass splitCellsPass(const PolyMesh& m, const std::vector<label>& candidates, double minCos, double minSin,
                         bool geometry, double snapTol) {
    static const std::vector<Vec3> noCentres;
    Cutter cutter(m, noCentres);
    cutter.setSnapTol(snapTol);
    return cutter.runSplit(candidates, minCos, minSin, geometry);
}

}  // namespace vela::utilities::cutter
