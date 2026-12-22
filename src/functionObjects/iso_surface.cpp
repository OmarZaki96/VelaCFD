// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Iso-surfaces as OpenFOAM v1912's point algorithm (isoSurface, the default
// of cuttingPlane and isoSurface surfaces) builds them, regularised or not.
//
// The mesh is split into tetrahedra: for each cut face (internal faces in
// order, then boundary faces in order) and each face edge (k, k+1), the
// tetrahedron (point k, point k+1, owner centre, neighbour centre or the
// boundary node). A face is cut when its two cells are on different sides
// of the iso value, or any of its edges is cut, or a point differs in side
// from the cells. Each tetrahedron gives one triangle (one node alone on
// its side) or two (two and two), from cut points on its edges.
//
// With regularisation, cut cells and interior mesh points may "snap": the
// cut points within half an edge of a node (cell centre to its points and
// neighbours, or a point to its cells, neighbours and adjacent points) are
// collected; a node whose small triangles form one connected patch (or a
// single triangle, or only loose points) moves to their centre, and every
// cut point within half an edge of a snapped node takes the snapped
// position. Points on the boundary never snap.
//
// The raw triangle corners are merged within mergeTol times the mesh's
// bounding-box diagonal (points sorted by their squared distance from the
// origin, each compared back to the earlier ones in the window; a merged
// point keeps the coordinates of its last raw corner), triangles that
// collapse are dropped and so are earlier copies of a repeated triangle.
// Field values at the points are the averages over the raw corners merged
// into each, interpolated along their edges without snapping.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#include "types.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(const D3& a, const D3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator*(double s, const D3& a) { return {s * a.x, s * a.y, s * a.z}; }
D3 operator/(const D3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
double magSqr(const D3& a) { return a.x * a.x + a.y * a.y + a.z * a.z; }
D3 toD3(const Vec3& v) { return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)}; }

constexpr double vSmall = 1e-300;  // OpenFOAM VSMALL (double)

std::size_t sz(label i) { return static_cast<std::size_t>(i); }

// Merges points as OpenFOAM's mergePoints (origin zero): returns the merged
// index of every point; nUnique set.
std::vector<label> mergeRaw(const std::vector<D3>& pts, double tol, label& nUnique) {
    const std::size_t n = pts.size();
    std::vector<label> map(n, -1);
    nUnique = 0;
    if (!n) return map;
    std::vector<double> d2(n);
    for (std::size_t i = 0; i < n; ++i) d2[i] = magSqr(pts[i]);
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return d2[a] < d2[b]; });
    const double tolSqr = tol * tol;
    map[order[0]] = nUnique++;
    for (std::size_t k = 1; k < n; ++k) {
        const std::size_t i = order[k];
        const D3& p = pts[i];
        const double window = 2 * tol * (std::abs(p.x) + std::abs(p.y) + std::abs(p.z));
        label equal = -1;
        for (std::size_t j = k; j-- > 0 && std::abs(d2[order[j]] - d2[i]) <= window;) {
            const D3& q = pts[order[j]];
            const D3 dd{p.x - q.x, p.y - q.y, p.z - q.z};
            if (magSqr(dd) <= tolSqr) {
                equal = static_cast<label>(order[j]);
                break;
            }
        }
        map[i] = equal != -1 ? map[sz(equal)] : nUnique++;
    }
    return map;
}

// Triangles from raw corners (three per triangle) merged: the merged
// points (coordinates of the last raw corner), the triangles that do not
// collapse and, per kept triangle, its raw index; with checkDuplicates
// only the last of repeated triangles is kept.
struct Stitched {
    std::vector<D3> points;
    std::vector<std::array<label, 3>> tris;
    std::vector<label> triMap;
    std::vector<label> pointMap;  // raw corner -> merged point
};

Stitched stitch(const std::vector<D3>& raw, double tol, bool checkDuplicates) {
    Stitched s;
    label nUnique = 0;
    s.pointMap = mergeRaw(raw, tol, nUnique);
    s.points.resize(sz(nUnique));
    for (std::size_t i = 0; i < raw.size(); ++i) s.points[sz(s.pointMap[i])] = raw[i];
    const std::size_t nTris = raw.size() / 3;
    for (std::size_t t = 0; t < nTris; ++t) {
        const std::array<label, 3> tri{s.pointMap[3 * t], s.pointMap[3 * t + 1], s.pointMap[3 * t + 2]};
        if (tri[0] != tri[1] && tri[0] != tri[2] && tri[1] != tri[2]) {
            s.tris.push_back(tri);
            s.triMap.push_back(static_cast<label>(t));
        }
    }
    if (!checkDuplicates) return s;
    std::vector<std::vector<label>> pointTris(s.points.size());
    for (std::size_t t = 0; t < s.tris.size(); ++t)
        for (label p : s.tris[t]) pointTris[sz(p)].push_back(static_cast<label>(t));
    const auto same = [](const std::array<label, 3>& a, const std::array<label, 3>& b) {
        for (int r = 0; r < 3; ++r) {
            if (a[0] == b[r] && a[1] == b[(r + 1) % 3] && a[2] == b[(r + 2) % 3]) return true;
            if (a[0] == b[r] && a[1] == b[(r + 2) % 3] && a[2] == b[(r + 1) % 3]) return true;
        }
        return false;
    };
    std::vector<std::array<label, 3>> tris;
    std::vector<label> triMap;
    for (std::size_t t = 0; t < s.tris.size(); ++t) {
        bool dup = false;
        for (label o : pointTris[sz(s.tris[t][0])]) {
            if (sz(o) > t && same(s.tris[sz(o)], s.tris[t])) {
                dup = true;
                break;
            }
        }
        if (dup) continue;
        tris.push_back(s.tris[t]);
        triMap.push_back(s.triMap[t]);
    }
    s.tris = std::move(tris);
    s.triMap = std::move(triMap);
    return s;
}

// The number of edge-connected groups of triangles.
label nZones(const Stitched& s) {
    std::vector<label> parent(s.tris.size());
    std::iota(parent.begin(), parent.end(), label{0});
    const auto find = [&](label x) {
        while (parent[sz(x)] != x) x = parent[sz(x)] = parent[sz(parent[sz(x)])];
        return x;
    };
    std::vector<std::pair<std::pair<label, label>, label>> edges;
    for (std::size_t t = 0; t < s.tris.size(); ++t)
        for (int k = 0; k < 3; ++k) {
            const label a = s.tris[t][sz(k)], b = s.tris[t][sz((k + 1) % 3)];
            edges.push_back({{std::min(a, b), std::max(a, b)}, static_cast<label>(t)});
        }
    std::sort(edges.begin(), edges.end());
    for (std::size_t i = 1; i < edges.size(); ++i)
        if (edges[i].first == edges[i - 1].first) parent[sz(find(edges[i].second))] = find(edges[i - 1].second);
    label n = 0;
    for (std::size_t t = 0; t < s.tris.size(); ++t) n += find(static_cast<label>(t)) == static_cast<label>(t);
    return n;
}

// The snapped position from the collected small triangles and loose points
// (see the file comment); false when the node does not snap.
bool snapCentre(std::vector<D3>& triPts, label nOther, const D3& otherSum, double tol, D3& out) {
    if (triPts.empty()) {
        if (nOther == 0) return false;
        out = otherSum / static_cast<double>(nOther);
        return true;
    }
    if (triPts.size() == 3) {
        out = (triPts[0] + triPts[1] + triPts[2]) / 3.0;
        return true;
    }
    const Stitched s = stitch(triPts, tol, false);
    if (nZones(s) != 1) return false;
    D3 sum;
    for (const auto& t : s.tris)
        sum = sum + (1.0 / 3.0) * (s.points[sz(t[0])] + s.points[sz(t[1])] + s.points[sz(t[2])]);
    out = sum / static_cast<double>(s.tris.size());
    return true;
}

}  // namespace

TetCut isoSurfacePoint(const PolyMesh& mesh, const MeshGeometry& geo, const IsoSurfaceValues& v, double iso,
                       bool regularise, double mergeTol) {
    const label nInt = mesh.nInternalFaces(), nFaces = mesh.nFaces(), nPts = mesh.nPoints(), nCells = mesh.nCells;
    const auto isoFraction = [&](double s0, double s1) {
        const double d = s1 - s0;
        return std::abs(d) > vSmall ? (iso - s0) / d : -1.0;
    };
    // Node codes as CutEdgePoint: cell >= 0, point -(p+1), boundary face
    // -(nPts + b + 1).
    const auto value = [&](label k) {
        if (k >= 0) return v.cells[sz(k)];
        if (k >= -nPts) return v.points[sz(-k - 1)];
        return v.boundary[sz(-k - 1 - nPts)];
    };
    const auto coord = [&](label k) {
        if (k >= 0) return toD3(geo.cellCentres[sz(k)]);
        if (k >= -nPts) return toD3(mesh.points[sz(-k - 1)]);
        return toD3(geo.faceCentres[sz(-k - 1 - nPts + nInt)]);
    };
    const auto other = [&](label cell, label f) -> label {
        if (f < nInt) return mesh.owner[sz(f)] == cell ? mesh.neighbour[sz(f)] : mesh.owner[sz(f)];
        return -(nPts + (f - nInt) + 1);
    };

    // Cut faces and cells.
    std::vector<char> faceCut(sz(nFaces), 0), cellCut(sz(nCells), 0);
    for (label f = 0; f < nFaces; ++f) {
        const bool ownLower = value(mesh.owner[sz(f)]) < iso;
        const bool neiLower = value(other(mesh.owner[sz(f)], f)) < iso;
        bool cut = ownLower != neiLower;
        const label m = mesh.faceSize(f);
        const label* fv = mesh.face(f);
        for (label k = 0; k < m && !cut; ++k) {
            const bool lower = v.points[sz(fv[k])] < iso;
            cut = lower != ownLower || lower != neiLower || lower != (v.points[sz(fv[(k + 1) % m])] < iso);
        }
        if (!cut) continue;
        faceCut[sz(f)] = 1;
        cellCut[sz(mesh.owner[sz(f)])] = 1;
        if (f < nInt) cellCut[sz(mesh.neighbour[sz(f)])] = 1;
    }

    const D3 big{-1, -1, -1};
    std::vector<char> hasSnapCell(sz(nCells), 0), hasSnapPoint(sz(nPts), 0);
    std::vector<D3> snapCell(sz(nCells), big), snapPoint(sz(nPts), big);
    // Merge distance: mergeTol times the bounding-box diagonal.
    D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (const Vec3& p : mesh.points) {
        const D3 q = toD3(p);
        lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
        hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
    }
    scalar box[6] = {static_cast<scalar>(-lo.x), static_cast<scalar>(-lo.y), static_cast<scalar>(-lo.z),
                     static_cast<scalar>(hi.x),  static_cast<scalar>(hi.y),  static_cast<scalar>(hi.z)};
    parallel::max(box, 6);
    const double mergeDistance =
        mergeTol * std::sqrt(magSqr({static_cast<double>(box[3]) + static_cast<double>(box[0]),
                                     static_cast<double>(box[4]) + static_cast<double>(box[1]),
                                     static_cast<double>(box[5]) + static_cast<double>(box[2])}));
    if (regularise) {
        // OpenFOAM's cell faces: owner faces, then neighbour faces.
        std::vector<std::vector<label>> cellFaces(sz(nCells));
        for (label f = 0; f < nFaces; ++f) cellFaces[sz(mesh.owner[sz(f)])].push_back(f);
        for (label f = 0; f < nInt; ++f) cellFaces[sz(mesh.neighbour[sz(f)])].push_back(f);
        const auto inHalf = [](double s) { return s >= 0.0 && s <= 0.5; };
        std::vector<D3> triPts;
        for (label c = 0; c < nCells; ++c) {
            if (!cellCut[sz(c)]) continue;
            const double cv = v.cells[sz(c)];
            const D3 cc = coord(c);
            triPts.clear();
            label nOther = 0;
            D3 otherSum;
            for (label f : cellFaces[sz(c)]) {
                const label nb = other(c, f);
                double s[3];
                D3 pt[3];
                s[2] = isoFraction(cv, value(nb));
                pt[2] = (1.0 - s[2]) * cc + s[2] * coord(nb);
                const label m = mesh.faceSize(f);
                const label* fv = mesh.face(f);
                for (label k = 0; k < m; ++k) {
                    const label p0 = fv[k], p1 = fv[(k + 1) % m];
                    s[0] = isoFraction(cv, v.points[sz(p0)]);
                    pt[0] = (1.0 - s[0]) * cc + s[0] * toD3(mesh.points[sz(p0)]);
                    s[1] = isoFraction(cv, v.points[sz(p1)]);
                    pt[1] = (1.0 - s[1]) * cc + s[1] * toD3(mesh.points[sz(p1)]);
                    if (inHalf(s[0]) && inHalf(s[1]) && inHalf(s[2])) {
                        triPts.insert(triPts.end(), {pt[0], pt[1], pt[2]});
                    } else {
                        for (int i = 0; i < 3; ++i)
                            if (inHalf(s[i])) {
                                otherSum = otherSum + pt[i];
                                ++nOther;
                            }
                    }
                }
            }
            hasSnapCell[sz(c)] = snapCentre(triPts, nOther, otherSum, mergeDistance, snapCell[sz(c)]);
        }
        // Interior points (no boundary face uses them) next to a cut face.
        std::vector<char> boundaryPoint(sz(nPts), 0);
        for (label f = nInt; f < nFaces; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) boundaryPoint[sz(mesh.face(f)[k])] = 1;
        std::vector<std::vector<label>> pointFaces(sz(nPts));
        for (label f = 0; f < nFaces; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) pointFaces[sz(mesh.face(f)[k])].push_back(f);
        for (label p = 0; p < nPts; ++p) {
            if (boundaryPoint[sz(p)]) continue;
            bool any = false;
            for (label f : pointFaces[sz(p)]) any |= faceCut[sz(f)] != 0;
            if (!any) continue;
            triPts.clear();
            label nOther = 0;
            D3 otherSum;
            const double pv = v.points[sz(p)];
            const D3 pp = toD3(mesh.points[sz(p)]);
            for (label f : pointFaces[sz(p)]) {
                const label own = mesh.owner[sz(f)], nb = other(own, f);
                const label m = mesh.faceSize(f);
                const label* fv = mesh.face(f);
                label fp = 0;
                while (fv[fp] != p) ++fp;
                const label next = fv[(fp + 1) % m], prev = fv[(fp + m - 1) % m];
                double s[4];
                D3 pt[4];
                s[0] = isoFraction(pv, v.cells[sz(own)]);
                pt[0] = (1.0 - s[0]) * pp + s[0] * coord(own);
                s[1] = isoFraction(pv, value(nb));
                pt[1] = (1.0 - s[1]) * pp + s[1] * coord(nb);
                s[2] = isoFraction(pv, v.points[sz(next)]);
                pt[2] = (1.0 - s[2]) * pp + s[2] * toD3(mesh.points[sz(next)]);
                s[3] = isoFraction(pv, v.points[sz(prev)]);
                pt[3] = (1.0 - s[3]) * pp + s[3] * toD3(mesh.points[sz(prev)]);
                if (inHalf(s[0]) && inHalf(s[1]) && inHalf(s[2])) triPts.insert(triPts.end(), {pt[0], pt[1], pt[2]});
                if (inHalf(s[0]) && inHalf(s[1]) && inHalf(s[3])) triPts.insert(triPts.end(), {pt[3], pt[0], pt[1]});
                for (int i = 0; i < 4; ++i)
                    if (inHalf(s[i])) {
                        otherSum = otherSum + pt[i];
                        ++nOther;
                    }
            }
            hasSnapPoint[sz(p)] = snapCentre(triPts, nOther, otherSum, mergeDistance, snapPoint[sz(p)]);
        }
    }
    const auto snapped = [&](label k, D3& out) {
        if (k >= 0) {
            if (!hasSnapCell[sz(k)]) return false;
            out = snapCell[sz(k)];
            return true;
        }
        if (k >= -nPts) {
            if (!hasSnapPoint[sz(-k - 1)]) return false;
            out = snapPoint[sz(-k - 1)];
            return true;
        }
        return false;
    };

    // Raw triangle corners, each with its (unsnapped) edge.
    std::vector<D3> raw;
    std::vector<CutEdgePoint> rawEdge;
    std::vector<label> rawCell;  // per raw triangle
    const auto point = [&](label a, label b) {
        const double sa = value(a), sb = value(b), d = sb - sa;
        const double s = std::abs(d) > vSmall ? (iso - sa) / d : 0.4999;
        D3 snap;
        D3 x;
        if (std::abs(d) > vSmall && s >= 0.5 && s <= 1 && snapped(b, snap))
            x = snap;
        else if (std::abs(d) > vSmall && s >= 0.0 && s <= 0.5 && snapped(a, snap))
            x = snap;
        else
            x = s * coord(b) + (1.0 - s) * coord(a);
        raw.push_back(x);
        rawEdge.push_back({a, b, s});
    };
    // Corner order of each tetrahedron case (nodes 0..3 = point k, point
    // k+1, owner, neighbour), by the mask of nodes below the iso value.
    for (label f = 0; f < nFaces; ++f) {
        if (!faceCut[sz(f)]) continue;
        const label own = mesh.owner[sz(f)], nb = other(own, f);
        const label m = mesh.faceSize(f);
        const label* fv = mesh.face(f);
        for (label k = 0; k < m; ++k) {
            const label n[4] = {-(fv[k] + 1), -(fv[(k + 1) % m] + 1), own, nb};
            int mask = 0;
            for (int i = 0; i < 4; ++i)
                if (value(n[i]) < iso) mask |= 1 << i;
            const std::size_t before = raw.size();
            const auto swapLast = [&](std::size_t a, std::size_t b) {
                std::swap(raw[raw.size() - a], raw[raw.size() - b]);
                std::swap(rawEdge[rawEdge.size() - a], rawEdge[rawEdge.size() - b]);
            };
            switch (mask) {
                case 0x01:
                case 0x0E:
                    point(n[0], n[1]), point(n[0], n[2]), point(n[0], n[3]);
                    if (mask == 0x0E) swapLast(2, 1);
                    break;
                case 0x02:
                case 0x0D:
                    point(n[1], n[0]), point(n[1], n[3]), point(n[1], n[2]);
                    if (mask == 0x0D) swapLast(2, 1);
                    break;
                case 0x04:
                case 0x0B:
                    point(n[2], n[0]), point(n[2], n[1]), point(n[2], n[3]);
                    if (mask == 0x0B) swapLast(2, 1);
                    break;
                case 0x08:
                case 0x07:
                    point(n[3], n[0]), point(n[3], n[2]), point(n[3], n[1]);
                    if (mask == 0x07) swapLast(2, 1);
                    break;
                case 0x03:
                case 0x0C: {
                    // p0p2, p1p3 evaluated first, then reused.
                    point(n[0], n[2]);
                    point(n[1], n[3]);
                    const D3 p02 = raw[raw.size() - 2], p13 = raw.back();
                    const CutEdgePoint e02 = rawEdge[rawEdge.size() - 2], e13 = rawEdge.back();
                    raw.resize(raw.size() - 2), rawEdge.resize(rawEdge.size() - 2);
                    point(n[0], n[3]);
                    raw.push_back(p13), rawEdge.push_back(e13);
                    raw.push_back(p02), rawEdge.push_back(e02);
                    raw.push_back(p13), rawEdge.push_back(e13);
                    point(n[1], n[2]);
                    raw.push_back(p02), rawEdge.push_back(e02);
                    if (mask == 0x0C) swapLast(5, 4), swapLast(2, 1);
                    break;
                }
                case 0x05:
                case 0x0A: {
                    point(n[0], n[1]);
                    point(n[2], n[3]);
                    const D3 p01 = raw[raw.size() - 2], p23 = raw.back();
                    const CutEdgePoint e01 = rawEdge[rawEdge.size() - 2], e23 = rawEdge.back();
                    raw.resize(raw.size() - 2), rawEdge.resize(rawEdge.size() - 2);
                    raw.push_back(p01), rawEdge.push_back(e01);
                    raw.push_back(p23), rawEdge.push_back(e23);
                    point(n[0], n[3]);
                    raw.push_back(p01), rawEdge.push_back(e01);
                    point(n[1], n[2]);
                    raw.push_back(p23), rawEdge.push_back(e23);
                    if (mask == 0x0A) swapLast(5, 4), swapLast(2, 1);
                    break;
                }
                case 0x06:
                case 0x09: {
                    point(n[0], n[1]);
                    point(n[2], n[3]);
                    const D3 p01 = raw[raw.size() - 2], p23 = raw.back();
                    const CutEdgePoint e01 = rawEdge[rawEdge.size() - 2], e23 = rawEdge.back();
                    raw.resize(raw.size() - 2), rawEdge.resize(rawEdge.size() - 2);
                    raw.push_back(p01), rawEdge.push_back(e01);
                    point(n[1], n[3]);
                    raw.push_back(p23), rawEdge.push_back(e23);
                    raw.push_back(p01), rawEdge.push_back(e01);
                    raw.push_back(p23), rawEdge.push_back(e23);
                    point(n[0], n[2]);
                    if (mask == 0x09) swapLast(5, 4), swapLast(2, 1);
                    break;
                }
                default:
                    break;
            }
            for (std::size_t t = before; t < raw.size(); t += 3) rawCell.push_back(own);
        }
    }

    const Stitched s = stitch(raw, mergeDistance, true);
    TetCut out;
    out.points.reserve(s.points.size());
    for (const D3& p : s.points)
        out.points.push_back(Vec3(static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z)));
    out.edges.resize(s.points.size(), CutEdgePoint{0, 0, 0.0});
    out.sourceStart.assign(s.points.size() + 1, 0);
    for (std::size_t i = 0; i < raw.size(); ++i) {
        out.edges[sz(s.pointMap[i])] = rawEdge[i];
        ++out.sourceStart[sz(s.pointMap[i]) + 1];
    }
    for (std::size_t p = 0; p < s.points.size(); ++p) out.sourceStart[p + 1] += out.sourceStart[p];
    out.sources.resize(raw.size());
    std::vector<label> fill(out.sourceStart.begin(), out.sourceStart.end() - 1);
    for (std::size_t i = 0; i < raw.size(); ++i) out.sources[sz(fill[sz(s.pointMap[i])]++)] = rawEdge[i];
    for (std::size_t t = 0; t < s.tris.size(); ++t) {
        out.triangles.push_back(s.tris[t]);
        out.cells.push_back(rawCell[sz(s.triMap[t])]);
    }
    return out;
}

}  // namespace vela::functionObjects
