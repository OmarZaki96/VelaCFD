// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cell-based iso-surfaces matching OpenFOAM v1912's isoSurfaceCell (see the
// header). Every step reproduces v1912's results, including the order in
// which points are merged and triangles are emitted, so the sampled faces
// come out in the same order with the same coordinates.
#include "iso_surface_cell.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <utility>

#ifndef VELA_SINGLE_PRECISION
#include "../utilities/foam_tri_geometry.hpp"
#endif
#include "../utilities/mesh_quality.hpp"
#include "vela/io/notices.hpp"

namespace vela::functionObjects {

namespace {

constexpr double kVSmall = 1e-300;
constexpr double kRootVSmall = 1e-150;

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }

enum CutType : char { NOTCUT, CUT, SPHERE };

using Tri = std::array<label, 3>;

Vec3 triCentre(const Vec3& a, const Vec3& b, const Vec3& c) { return (a + b + c) * scalar(1.0 / 3.0); }
Vec3 triAreaNormal(const Vec3& a, const Vec3& b, const Vec3& c) { return cross(b - a, c - a) * scalar(0.5); }
Vec3 triUnitNormal(const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 n = triAreaNormal(a, b, c);
    const double s = mag(n);
    return s < kRootVSmall ? Vec3{} : n / static_cast<scalar>(s);
}

// Merges points closer than tol: the merged numbering follows the order of
// distance from the points' mean (stable); a merged point takes the
// coordinates of the last point merged into it. Returns the new count.
label mergePoints(const std::vector<Vec3>& points, double tol, std::vector<label>& pointMap,
                  std::vector<Vec3>& newPoints) {
    const std::size_t n = points.size();
    pointMap.assign(n, -1);
    newPoints.clear();
    if (n == 0) return 0;
    Vec3 origin = points[0];
    for (std::size_t i = 1; i < n; ++i) origin = origin + points[i];
    origin = origin / static_cast<scalar>(n);
    std::vector<double> d2(n);
    for (std::size_t i = 0; i < n; ++i) d2[i] = magSqr(points[i] - origin);
    std::vector<label> order(n);
    std::iota(order.begin(), order.end(), label{0});
    std::stable_sort(order.begin(), order.end(), [&](label a, label b) { return d2[sz(a)] < d2[sz(b)]; });
    std::vector<double> sortedTol(n);
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3 d = points[sz(order[k])] - origin;
        sortedTol[k] = 2 * tol * (std::fabs(d.x) + std::fabs(d.y) + std::fabs(d.z));
    }
    const double tol2 = tol * tol;
    label next = 0;
    pointMap[sz(order[0])] = next++;
    for (std::size_t k = 1; k < n; ++k) {
        const label pi = order[k];
        const double m2 = d2[sz(pi)];
        label equal = -1;
        for (std::size_t j = k; j-- > 0 && std::fabs(d2[sz(order[j])] - m2) <= sortedTol[k];) {
            if (magSqr(points[sz(pi)] - points[sz(order[j])]) <= tol2) {
                equal = order[j];
                break;
            }
        }
        pointMap[sz(pi)] = equal != -1 ? pointMap[sz(equal)] : next++;
    }
    newPoints.resize(sz(next));
    for (std::size_t i = 0; i < n; ++i) newPoints[sz(pointMap[i])] = points[i];
    return next;
}

// Number of edge-connected components of a triangle set.
label countZones(const std::vector<Tri>& tris) {
    std::vector<label> parent(tris.size());
    std::iota(parent.begin(), parent.end(), label{0});
    const auto find = [&](label x) {
        while (parent[sz(x)] != x) x = parent[sz(x)] = parent[sz(parent[sz(x)])];
        return x;
    };
    std::map<std::pair<label, label>, label> firstFace;
    for (std::size_t t = 0; t < tris.size(); ++t) {
        for (int e = 0; e < 3; ++e) {
            const label a = tris[t][sz(e)], b = tris[t][sz((e + 1) % 3)];
            const auto key = std::minmax(a, b);
            const auto [it, inserted] = firstFace.emplace(key, static_cast<label>(t));
            if (!inserted) parent[sz(find(static_cast<label>(t)))] = find(it->second);
        }
    }
    label n = 0;
    for (std::size_t t = 0; t < tris.size(); ++t) n += find(static_cast<label>(t)) == static_cast<label>(t);
    return n;
}

// The centre a small triangle set collapses to, if it forms one
// edge-connected sheet whose normals all lie within 90 degrees of the
// first triangle's (v1912 triSurface markZones + faceNormals test).
bool collapseSheet(const std::vector<Vec3>& pts, const std::vector<Tri>& tris, Vec3& centre) {
    if (tris.empty() || countZones(tris) != 1) return false;
    const auto P = [&](label i) -> const Vec3& { return pts[sz(i)]; };
    const Vec3 n0 = triUnitNormal(P(tris[0][0]), P(tris[0][1]), P(tris[0][2]));
    double minCos = 1e300;
    for (std::size_t i = 1; i < tris.size(); ++i) {
        minCos = std::min(minCos, static_cast<double>(dot(n0, triUnitNormal(P(tris[i][0]), P(tris[i][1]), P(tris[i][2])))));
    }
    if (!(minCos > 0)) return false;
    Vec3 sum{};
    for (const Tri& t : tris) sum = sum + triCentre(P(t[0]), P(t[1]), P(t[2]));
    centre = sum / static_cast<scalar>(tris.size());
    return true;
}

struct Stitched {
    std::vector<Vec3> points;
    std::vector<Tri> tris;
    std::vector<label> rawToMerged;  // per raw point
    std::vector<label> triMap;       // per triangle: raw triangle
};

// Merges the corners of raw triangles (3 points each), drops triangles
// that collapse, and with checkDuplicates the later of two triangles with
// the same centre.
Stitched stitchTriPoints(const std::vector<Vec3>& raw, double mergeDistance, bool checkDuplicates) {
    Stitched s;
    mergePoints(raw, mergeDistance, s.rawToMerged, s.points);
    const std::size_t nTri = raw.size() / 3;
    for (std::size_t t = 0; t < nTri; ++t) {
        const Tri tri{s.rawToMerged[3 * t], s.rawToMerged[3 * t + 1], s.rawToMerged[3 * t + 2]};
        if (tri[0] != tri[1] && tri[0] != tri[2] && tri[1] != tri[2]) {
            s.tris.push_back(tri);
            s.triMap.push_back(static_cast<label>(t));
        }
    }
    if (checkDuplicates) {
        std::vector<Vec3> centres(s.tris.size()), merged;
        for (std::size_t t = 0; t < s.tris.size(); ++t) {
            const Tri& tri = s.tris[t];
            centres[t] = triCentre(s.points[sz(tri[0])], s.points[sz(tri[1])], s.points[sz(tri[2])]);
        }
        std::vector<label> toMerged;
        const label nMerged = mergePoints(centres, mergeDistance, toMerged, merged);
        if (static_cast<std::size_t>(nMerged) != centres.size()) {
            std::vector<char> seen(sz(nMerged), 0);
            std::vector<Tri> tris;
            std::vector<label> triMap;
            for (std::size_t t = 0; t < s.tris.size(); ++t) {
                if (!seen[sz(toMerged[t])]) {
                    seen[sz(toMerged[t])] = 1;
                    tris.push_back(s.tris[t]);
                    triMap.push_back(s.triMap[t]);
                }
            }
            s.tris = std::move(tris);
            s.triMap = std::move(triMap);
        }
    }
    return s;
}

class IsoCell {
public:
    IsoCell(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<double>& cVals,
            const std::vector<double>& pVals, double iso, const std::vector<char>& ignore)
        : mesh_(mesh), geo_(geo), cVals_(cVals), pVals_(pVals), iso_(iso), ignore_(ignore) {
        cells_ = utilities::quality::cellFaces(mesh);
        base_ = utilities::quality::faceBasePoints(mesh, geo);
        for (label& b : base_) b = std::max<label>(b, 0);  // v1912 uses 0 where none is found
        isTet_.assign(sz(mesh.nCells), 0);
        for (label c = 0; c < mesh.nCells; ++c) {
            const auto& cf = cells_[sz(c)];
            bool tet = cf.size() == 4;
            for (label f : cf) tet = tet && mesh.faceSize(f) == 3;
            isTet_[sz(c)] = tet;
        }
        Vec3 lo = mesh.points.empty() ? Vec3{} : mesh.points[0], hi = lo;
        for (const Vec3& p : mesh.points) {
            lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
        }
        span_ = mag(hi - lo);
    }

    IsoSurface build(bool regularise, double mergeTol) {
        mergeDistance_ = mergeTol * span_;
        cut_.assign(sz(mesh_.nCells), NOTCUT);
        for (label c = 0; c < mesh_.nCells; ++c) cut_[sz(c)] = cutType(c);
        std::vector<Vec3> snapped;
        std::vector<label> snappedCc(sz(mesh_.nCells), -1), snappedPoint(sz(mesh_.nPoints()), -1);
        if (regularise) {
            snapCellCentres(snapped, snappedCc);
            snapPoints(snapped, snappedPoint);
        }
        std::vector<Vec3> raw;
        std::vector<label> rawCells;
        generateTriPoints(snapped, snappedCc, snappedPoint, raw, rawCells);
        Stitched st = stitchTriPoints(raw, mergeDistance_, regularise);
        IsoSurface out;
        out.points = std::move(st.points);
        out.triangles = std::move(st.tris);
        for (label t : st.triMap) out.cells.push_back(rawCells[sz(t)]);
        if (regularise) removeDangling(out);
        return out;
    }

private:
    const PolyMesh& mesh_;
    const MeshGeometry& geo_;
    const std::vector<double>& cVals_;
    const std::vector<double>& pVals_;
    double iso_;
    const std::vector<char>& ignore_;
    std::vector<std::vector<label>> cells_;
    std::vector<label> base_;
    std::vector<char> isTet_, cut_;
    double span_ = 0, mergeDistance_ = 0;

    const label* face(label f) const { return mesh_.face(f); }
    label fsize(label f) const { return mesh_.faceSize(f); }
    const Vec3& pt(label p) const { return mesh_.points[sz(p)]; }
    const Vec3& cc(label c) const { return geo_.cellCentres[sz(c)]; }
    label owner(label f) const { return mesh_.owner[sz(f)]; }
    bool internal(label f) const { return f < mesh_.nInternalFaces(); }
    label neighbour(label f) const { return mesh_.neighbour[sz(f)]; }

    double fraction(double s0, double s1) const {
        const double d = s1 - s0;
        return std::fabs(d) > kVSmall ? (iso_ - s0) / d : -1.0;
    }
    static bool inHalf(double s) { return s >= 0.0 && s <= 0.5; }
    bool triCut(label a, label b, label c) const {
        const bool la = pVals_[sz(a)] < iso_, lb = pVals_[sz(b)] < iso_, lc = pVals_[sz(c)] < iso_;
        return !(la == lb && la == lc);
    }
    std::vector<label> cellPoints(label c) const {
        std::vector<label> pts;
        for (label f : cells_[sz(c)])
            for (label k = 0; k < fsize(f); ++k) pts.push_back(face(f)[k]);
        std::sort(pts.begin(), pts.end());
        pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
        return pts;
    }

    char cutType(label c) const {
        if (!ignore_.empty() && ignore_[sz(c)]) return NOTCUT;
        const auto& cf = cells_[sz(c)];
        if (isTet_[sz(c)]) {
            for (label f : cf) {
                const label* v = face(f);
                const label n = fsize(f);
                for (label k = 1; k < n - 1; ++k)
                    if (triCut(v[0], v[k], v[(k + 1) % n])) return CUT;
            }
            return NOTCUT;
        }
        const bool cellLower = cVals_[sz(c)] < iso_;
        bool edgeCut = false;
        for (label f : cf) {
            const label* v = face(f);
            const label n = fsize(f);
            for (label k = 0; k < n && !edgeCut; ++k) edgeCut = cellLower != (pVals_[sz(v[k])] < iso_);
            if (edgeCut) break;
            const label fp0 = base_[sz(f)];
            label fp = (fp0 + 1) % n;
            for (label i = 2; i < n; ++i) {
                const label nextFp = (fp + 1) % n;
                if (triCut(v[fp0], v[fp], v[nextFp])) {
                    edgeCut = true;
                    break;
                }
                fp = nextFp;
            }
            if (edgeCut) break;
        }
        if (!edgeCut) return NOTCUT;
        const auto cp = cellPoints(c);
        std::size_t nPyrCuts = 0;
        for (label p : cp) nPyrCuts += (pVals_[sz(p)] < iso_) != cellLower;
        if (nPyrCuts == cp.size()) return SPHERE;
        return nPyrCuts ? CUT : NOTCUT;
    }

    // Snaps the centre of each cut (non-tet) cell to the iso-surface where
    // the pyramid-edge cuts near the centre form one simple sheet.
    void snapCellCentres(std::vector<Vec3>& snapped, std::vector<label>& snappedCc) const {
        std::vector<Vec3> local;
        std::vector<Tri> tris;
        std::unordered_map<label, label> toLocal;
        for (label c = 0; c < mesh_.nCells; ++c) {
            if (cut_[sz(c)] != CUT || isTet_[sz(c)]) continue;
            const double cVal = cVals_[sz(c)];
            local.clear();
            tris.clear();
            toLocal.clear();
            for (label f : cells_[sz(c)]) {
                for (label k = 0; k < fsize(f); ++k) {
                    const label p = face(f)[k];
                    const double s = fraction(cVal, pVals_[sz(p)]);
                    if (inHalf(s) && toLocal.emplace(p, static_cast<label>(local.size())).second) {
                        local.push_back(cc(c) * scalar(1.0 - s) + pt(p) * scalar(s));
                    }
                }
            }
            if (local.size() == 1) {
                snappedCc[sz(c)] = static_cast<label>(snapped.size());
                snapped.push_back(local[0]);
                continue;
            }
            if (local.size() == 2) {
                snappedCc[sz(c)] = static_cast<label>(snapped.size());
                snapped.push_back((local[0] + local[1]) * scalar(0.5));
                continue;
            }
            if (local.empty()) continue;
            for (label f : cells_[sz(c)]) {
                const label* v = face(f);
                const label n = fsize(f);
                const label fp0 = base_[sz(f)];
                label fp = (fp0 + 1) % n;
                for (label i = 2; i < n; ++i) {
                    const label nextFp = (fp + 1) % n;
                    const label t0 = v[fp0], t1 = v[fp], t2 = v[nextFp];
                    if (inHalf(fraction(cVal, pVals_[sz(t0)])) && inHalf(fraction(cVal, pVals_[sz(t1)])) &&
                        inHalf(fraction(cVal, pVals_[sz(t2)]))) {
                        if ((owner(f) == c) == (cVal >= pVals_[sz(t0)]))
                            tris.push_back({toLocal.at(t1), toLocal.at(t0), toLocal.at(t2)});
                        else
                            tris.push_back({toLocal.at(t0), toLocal.at(t1), toLocal.at(t2)});
                    }
                    fp = nextFp;
                }
            }
            Vec3 centre;
            if (collapseCell(local, tris, centre)) {
                snappedCc[sz(c)] = static_cast<label>(snapped.size());
                snapped.push_back(centre);
            }
        }
    }

    static bool collapseCell(const std::vector<Vec3>& pts, const std::vector<Tri>& tris, Vec3& centre) {
        const auto P = [&](label i) -> const Vec3& { return pts[sz(i)]; };
        if (tris.size() == 1) {
            centre = triCentre(P(tris[0][0]), P(tris[0][1]), P(tris[0][2]));
            return true;
        }
        if (tris.size() == 2) {
            const Tri &t0 = tris[0], &t1 = tris[1];
            // Shared edge: tri0's first or second point in tri1, then the
            // next point of tri0 next to it in tri1 either way.
            const auto findIn = [](const Tri& t, label p) {
                for (int k = 0; k < 3; ++k)
                    if (t[sz(k)] == p) return k;
                return -1;
            };
            int fp0 = 0, fp1 = findIn(t1, t0[0]);
            if (fp1 == -1) {
                fp0 = 1;
                fp1 = findIn(t1, t0[1]);
            }
            if (fp1 == -1) return false;
            const label n0p1 = t0[sz((fp0 + 1) % 3)];
            if (n0p1 != t1[sz((fp1 + 1) % 3)] && n0p1 != t1[sz((fp1 + 2) % 3)]) return false;
            const Vec3 n0 = triAreaNormal(P(t0[0]), P(t0[1]), P(t0[2]));
            const Vec3 n1 = triAreaNormal(P(t1[0]), P(t1[1]), P(t1[2]));
            if (mag(n0) <= kRootVSmall || mag(n1) <= kRootVSmall || dot(n0, n1) >= 0) {
                centre = (triCentre(P(t0[0]), P(t0[1]), P(t0[2])) + triCentre(P(t1[0]), P(t1[1]), P(t1[2]))) *
                         scalar(0.5);
                return true;
            }
            return false;
        }
        return collapseSheet(pts, tris, centre);
    }

    // The triangles near point p of the tetrahedra (face triangle + cell
    // centre) of face f in cell c whose three edges from p are all cut in
    // their first half.
    void pointTris(label p, label f, label c, std::vector<Vec3>& out) const {
        const label* v = face(f);
        const label n = fsize(f);
        const label fp0 = base_[sz(f)];
        label fp = (fp0 + 1) % n;
        for (label i = 2; i < n; ++i) {
            const label nextFp = (fp + 1) % n;
            const Tri tri{v[fp0], v[fp], v[nextFp]};
            fp = nextFp;
            int index = -1;
            for (int k = 0; k < 3; ++k)
                if (tri[sz(k)] == p) index = k;
            if (index == -1) continue;
            const label b = tri[sz((index + 1) % 3)], d = tri[sz((index + 2) % 3)];
            const double s0 = fraction(pVals_[sz(p)], pVals_[sz(b)]);
            const double s1 = fraction(pVals_[sz(p)], pVals_[sz(d)]);
            const double s2 = fraction(pVals_[sz(p)], cVals_[sz(c)]);
            if (!(inHalf(s0) && inHalf(s1) && inHalf(s2))) continue;
            const Vec3 p0 = pt(p) * scalar(1.0 - s0) + pt(b) * scalar(s0);
            const Vec3 p1 = pt(p) * scalar(1.0 - s1) + pt(d) * scalar(s1);
            const Vec3 p2 = pt(p) * scalar(1.0 - s2) + cc(c) * scalar(s2);
            if ((owner(f) == c) == (pVals_[sz(p)] > cVals_[sz(c)]))
                out.insert(out.end(), {p0, p1, p2});
            else
                out.insert(out.end(), {p1, p0, p2});
        }
    }

    // Tet cells: the triangle near p of the tet itself (face f + the
    // cell's point off f).
    void pointTrisTet(label p, label f, label c, std::vector<Vec3>& out) const {
        const label* v = face(f);
        const label n = fsize(f);
        const auto onFace = [&](label q) {
            for (label k = 0; k < n; ++k)
                if (v[k] == q) return true;
            return false;
        };
        label apex = -1;
        for (label cf : cells_[sz(c)]) {
            for (label k = 0; k < fsize(cf) && apex == -1; ++k)
                if (!onFace(face(cf)[k])) apex = face(cf)[k];
            if (apex != -1) break;
        }
        label index = 0;
        for (label k = 0; k < n; ++k)
            if (v[k] == p) index = k;
        const label b = v[(index + 1) % n], d = v[(index + n - 1) % n];
        const double s0 = fraction(pVals_[sz(p)], pVals_[sz(b)]);
        const double s1 = fraction(pVals_[sz(p)], pVals_[sz(d)]);
        const double s2 = fraction(pVals_[sz(p)], pVals_[sz(apex)]);
        if (!(inHalf(s0) && inHalf(s1) && inHalf(s2))) return;
        const Vec3 p0 = pt(p) * scalar(1.0 - s0) + pt(b) * scalar(s0);
        const Vec3 p1 = pt(p) * scalar(1.0 - s1) + pt(d) * scalar(s1);
        const Vec3 p2 = pt(p) * scalar(1.0 - s2) + pt(apex) * scalar(s2);
        if (owner(f) != c)
            out.insert(out.end(), {p0, p1, p2});
        else
            out.insert(out.end(), {p1, p0, p2});
    }

    // Snaps interior mesh points next to cut cells onto the iso-surface
    // where the small cuts around them form one simple sheet.
    void snapPoints(std::vector<Vec3>& snapped, std::vector<label>& snappedPoint) const {
        const label nPts = mesh_.nPoints();
        std::vector<char> isBoundary(sz(nPts), 0);
        for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f)
            for (label k = 0; k < fsize(f); ++k) isBoundary[sz(face(f)[k])] = 1;
        // pointFaces in ascending face order
        std::vector<label> off(sz(nPts) + 1, 0), pf;
        for (label f = 0; f < mesh_.nFaces(); ++f)
            for (label k = 0; k < fsize(f); ++k) ++off[sz(face(f)[k]) + 1];
        for (std::size_t p = 0; p < sz(nPts); ++p) off[p + 1] += off[p];
        pf.resize(sz(off.back()));
        {
            std::vector<label> fill(off.begin(), off.end() - 1);
            for (label f = 0; f < mesh_.nFaces(); ++f)
                for (label k = 0; k < fsize(f); ++k) pf[sz(fill[sz(face(f)[k])]++)] = f;
        }
        std::vector<Vec3> local;
        std::vector<label> tetCells;
        for (label p = 0; p < nPts; ++p) {
            if (isBoundary[sz(p)]) continue;
            bool anyCut = false;
            for (label k = off[sz(p)]; k < off[sz(p) + 1] && !anyCut; ++k) {
                const label f = pf[sz(k)];
                anyCut = cut_[sz(owner(f))] == CUT || (internal(f) && cut_[sz(neighbour(f))] == CUT);
            }
            if (!anyCut) continue;
            local.clear();
            tetCells.clear();
            const auto add = [&](label f, label c) {
                if (isTet_[sz(c)]) {
                    if (std::find(tetCells.begin(), tetCells.end(), c) == tetCells.end()) {
                        tetCells.push_back(c);
                        pointTrisTet(p, f, c, local);
                    }
                } else {
                    pointTris(p, f, c, local);
                }
            };
            for (label k = off[sz(p)]; k < off[sz(p) + 1]; ++k) {
                const label f = pf[sz(k)];
                add(f, owner(f));
                if (internal(f)) add(f, neighbour(f));
            }
            Vec3 centre;
            bool ok = false;
            if (local.size() == 3) {
                centre = (local[0] + local[1] + local[2]) / scalar(3);
                ok = true;
            } else if (!local.empty()) {
                const Stitched st = stitchTriPoints(local, mergeDistance_, false);
                ok = collapseSheet(st.points, st.tris, centre);
            }
            if (ok) {
                snappedPoint[sz(p)] = static_cast<label>(snapped.size());
                snapped.push_back(centre);
            }
        }
    }

    // A point on the edge s0 -> s1, snapped to the end it is near if that
    // end was snapped.
    Vec3 edgePoint(const std::vector<Vec3>& snapped, double s0, const Vec3& p0, label i0, double s1, const Vec3& p1,
                   label i1) const {
        const double d = s1 - s0;
        if (std::fabs(d) > kVSmall) {
            const double s = (iso_ - s0) / d;
            if (s >= 0.5 && s <= 1 && i1 != -1) return snapped[sz(i1)];
            if (s >= 0.0 && s <= 0.5 && i0 != -1) return snapped[sz(i0)];
            return p1 * scalar(s) + p0 * scalar(1.0 - s);
        }
        const double s = 0.4999;
        return p1 * scalar(s) + p0 * scalar(1.0 - s);
    }

    struct Node {
        double s;
        Vec3 p;
        label snap;
    };

    // Marching tetrahedra on one tet (v1912 case table and orientation).
    void tetTris(const std::vector<Vec3>& sn, const Node& n0, const Node& n1, const Node& n2, const Node& n3,
                 std::vector<Vec3>& pts) const {
        int idx = 0;
        if (n0.s < iso_) idx |= 1;
        if (n1.s < iso_) idx |= 2;
        if (n2.s < iso_) idx |= 4;
        if (n3.s < iso_) idx |= 8;
        const auto E = [&](const Node& a, const Node& b) { return edgePoint(sn, a.s, a.p, a.snap, b.s, b.p, b.snap); };
        const auto swapLast = [&](std::size_t back) { std::swap(pts[pts.size() - back - 1], pts[pts.size() - back]); };
        switch (idx) {
            case 0x00:
            case 0x0F:
                break;
            case 0x01:
            case 0x0E:
                pts.push_back(E(n0, n1));
                pts.push_back(E(n0, n2));
                pts.push_back(E(n0, n3));
                if (idx == 0x0E) swapLast(1);
                break;
            case 0x02:
            case 0x0D:
                pts.push_back(E(n1, n0));
                pts.push_back(E(n1, n3));
                pts.push_back(E(n1, n2));
                if (idx == 0x0D) swapLast(1);
                break;
            case 0x03:
            case 0x0C: {
                const Vec3 p0p2 = E(n0, n2), p1p3 = E(n1, n3);
                pts.push_back(E(n0, n3));
                pts.push_back(p1p3);
                pts.push_back(p0p2);
                pts.push_back(p1p3);
                pts.push_back(E(n1, n2));
                pts.push_back(p0p2);
                if (idx == 0x0C) {
                    swapLast(4);
                    swapLast(1);
                }
                break;
            }
            case 0x04:
            case 0x0B:
                pts.push_back(E(n2, n0));
                pts.push_back(E(n2, n1));
                pts.push_back(E(n2, n3));
                if (idx == 0x0B) swapLast(1);
                break;
            case 0x05:
            case 0x0A: {
                const Vec3 p0p1 = E(n0, n1), p2p3 = E(n2, n3);
                pts.push_back(p0p1);
                pts.push_back(p2p3);
                pts.push_back(E(n0, n3));
                pts.push_back(p0p1);
                pts.push_back(E(n1, n2));
                pts.push_back(p2p3);
                if (idx == 0x0A) {
                    swapLast(4);
                    swapLast(1);
                }
                break;
            }
            case 0x06:
            case 0x09: {
                const Vec3 p0p1 = E(n0, n1), p2p3 = E(n2, n3);
                pts.push_back(p0p1);
                pts.push_back(E(n1, n3));
                pts.push_back(p2p3);
                pts.push_back(p0p1);
                pts.push_back(p2p3);
                pts.push_back(E(n0, n2));
                if (idx == 0x09) {
                    swapLast(4);
                    swapLast(1);
                }
                break;
            }
            case 0x07:
            case 0x08:
                pts.push_back(E(n3, n0));
                pts.push_back(E(n3, n2));
                pts.push_back(E(n3, n1));
                if (idx == 0x07) swapLast(1);
                break;
            default:
                break;
        }
    }

    void generateTriPoints(const std::vector<Vec3>& sn, const std::vector<label>& snappedCc,
                           const std::vector<label>& snappedPoint, std::vector<Vec3>& pts,
                           std::vector<label>& triCells) const {
        const auto PN = [&](label p) { return Node{pVals_[sz(p)], pt(p), snappedPoint[sz(p)]}; };
        for (label c = 0; c < mesh_.nCells; ++c) {
            if (cut_[sz(c)] == NOTCUT) continue;
            const std::size_t before = pts.size();
            const auto& cf = cells_[sz(c)];
            if (isTet_[sz(c)]) {
                const label* f0 = face(cf[0]);
                const label* f1 = face(cf[1]);
                label opposite = -1;
                for (label k = 0; k < fsize(cf[1]); ++k) {
                    opposite = f1[k];
                    if (opposite != f0[0] && opposite != f0[1] && opposite != f0[2]) break;
                }
                if (owner(cf[0]) == c)
                    tetTris(sn, PN(f0[1]), PN(f0[0]), PN(f0[2]), PN(opposite), pts);
                else
                    tetTris(sn, PN(f0[0]), PN(f0[1]), PN(f0[2]), PN(opposite), pts);
            } else {
                const Node C{cVals_[sz(c)], cc(c), snappedCc[sz(c)]};
                for (label f : cf) {
                    const label* v = face(f);
                    const label n = fsize(f);
                    const label fp0 = base_[sz(f)];
                    label fp = (fp0 + 1) % n;
                    for (label i = 2; i < n; ++i) {
                        const label nextFp = (fp + 1) % n;
                        if (owner(f) == c)
                            tetTris(sn, PN(v[fp]), PN(v[fp0]), PN(v[nextFp]), C, pts);
                        else
                            tetTris(sn, PN(v[fp0]), PN(v[fp]), PN(v[nextFp]), C, pts);
                        fp = nextFp;
                    }
                }
            }
            for (std::size_t k = (pts.size() - before) / 3; k-- > 0;) triCells.push_back(c);
        }
    }

    // Drops triangles with an open edge that touch a non-manifold edge,
    // until none is left.
    void removeDangling(IsoSurface& s) const {
        std::vector<std::array<label, 3>> faceEdges;
        std::vector<label> edgeFace0, edgeFace1;
        std::map<label, std::vector<label>> rest;
        while (true) {
            std::vector<Vec3> centres;
            centres.reserve(3 * s.triangles.size());
            for (const auto& t : s.triangles) {
                const Vec3 &a = s.points[sz(t[0])], &b = s.points[sz(t[1])], &c = s.points[sz(t[2])];
                centres.push_back((a + b) * scalar(0.5));
                centres.push_back((b + c) * scalar(0.5));
                centres.push_back((c + a) * scalar(0.5));
            }
            std::vector<label> toMerged;
            std::vector<Vec3> merged;
            const label nEdges = mergePoints(centres, mergeDistance_, toMerged, merged);
            if (static_cast<std::size_t>(nEdges) != centres.size()) {
                faceEdges.assign(s.triangles.size(), {});
                for (std::size_t t = 0; t < s.triangles.size(); ++t)
                    for (int e = 0; e < 3; ++e) faceEdges[t][sz(e)] = toMerged[3 * t + sz(e)];
                edgeFace0.assign(sz(nEdges), -1);
                edgeFace1.assign(sz(nEdges), -1);
                rest.clear();
                for (std::size_t k = 0; k < toMerged.size(); ++k) {
                    const label t = static_cast<label>(k / 3), e = toMerged[k];
                    if (edgeFace0[sz(e)] == -1)
                        edgeFace0[sz(e)] = t;
                    else if (edgeFace1[sz(e)] == -1)
                        edgeFace1[sz(e)] = t;
                    else
                        rest[e].push_back(t);
                }
            }
            const auto dangling = [&](label t) {
                int nOpen = 0;
                for (label e : faceEdges[sz(t)]) nOpen += edgeFace1[sz(e)] == -1;
                return nOpen >= 1;
            };
            std::vector<char> keep(s.triangles.size(), 1);
            std::size_t nDangling = 0;
            for (const auto& [e, others] : rest) {
                for (label t : {edgeFace0[sz(e)], edgeFace1[sz(e)]}) {
                    if (dangling(t)) {
                        keep[sz(t)] = 0;
                        ++nDangling;
                    }
                }
                for (label t : others) {
                    if (dangling(t)) {
                        keep[sz(t)] = 0;
                        ++nDangling;
                    }
                }
            }
            if (nDangling == 0) break;
            std::vector<label> newId(s.points.size(), -1);
            IsoSurface sub;
            for (std::size_t t = 0; t < s.triangles.size(); ++t) {
                if (!keep[t]) continue;
                std::array<label, 3> tri{};
                for (int k = 0; k < 3; ++k) {
                    const label old = s.triangles[t][sz(k)];
                    if (newId[sz(old)] == -1) {
                        newId[sz(old)] = static_cast<label>(sub.points.size());
                        sub.points.push_back(s.points[sz(old)]);
                    }
                    tri[sz(k)] = newId[sz(old)];
                }
                sub.triangles.push_back(tri);
                sub.cells.push_back(s.cells[t]);
            }
            s = std::move(sub);
        }
    }
};

}  // namespace

IsoSurface isoSurfaceCell(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<double>& cellValues,
                          const std::vector<double>& pointValues, double iso, bool regularise, double mergeTol,
                          const std::vector<char>& ignoreCells) {
    IsoCell cell(mesh, geo, cellValues, pointValues, iso, ignoreCells);
    return cell.build(regularise, mergeTol);
}

DistanceFields distanceFields(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<Vec3>& surfPoints,
                              const std::vector<std::array<label, 3>>& surfTriangles, double distance,
                              bool signedDistance) {
#ifdef VELA_SINGLE_PRECISION
    // The triangle search helpers are double-precision only (as the
    // surface utilities); single-precision builds refuse the surface.
    (void)mesh, (void)geo, (void)surfPoints, (void)surfTriangles, (void)distance, (void)signedDistance;
    io::refuse("surfaces", "distanceSurface in single-precision builds (VELA_SINGLE_PRECISION); use a double-precision "
                           "build");
    return DistanceFields{};
#else
    const bool zero = std::fabs(distance) <= kVSmall;  // v1912 equal(distance, Zero)
    const bool isSigned = signedDistance || distance < 0 || zero;
    std::vector<Vec3> normals(surfTriangles.size());
    for (std::size_t t = 0; t < surfTriangles.size(); ++t) {
        const auto& tri = surfTriangles[t];
        normals[t] = triUnitNormal(surfPoints[sz(tri[0])], surfPoints[sz(tri[1])], surfPoints[sz(tri[2])]);
    }
    // Nearest surface point (first triangle on ties).
    const auto nearest = [&](const Vec3& p, label& which) {
        double best = 1e300;
        Vec3 hit{};
        which = -1;
        for (std::size_t t = 0; t < surfTriangles.size(); ++t) {
            const auto& tri = surfTriangles[t];
            const Vec3 q = utilities::trigeom::triNearest(surfPoints[sz(tri[0])], surfPoints[sz(tri[1])],
                                                          surfPoints[sz(tri[2])], p);
            const double d2 = magSqr(p - q);
            if (d2 < best) {
                best = d2;
                hit = q;
                which = static_cast<label>(t);
            }
        }
        return hit;
    };
    const auto value = [&](const Vec3& p, const Vec3& hit, label t) -> double {
        const Vec3 diff = p - hit;
        if (!isSigned) return mag(diff);
        const double nd = dot(diff, normals[sz(t)]);
        if (zero) return nd;
        return (nd >= 0 ? 1.0 : -1.0) * static_cast<double>(mag(diff));
    };
    std::vector<double> cDist(sz(mesh.nCells)), pDist(sz(mesh.nPoints()));
    std::vector<char> ignore;
    if (zero) ignore.assign(sz(mesh.nCells), 0);
    const auto cells = zero ? utilities::quality::cellFaces(mesh) : std::vector<std::vector<label>>{};
    for (label c = 0; c < mesh.nCells; ++c) {
        label t = -1;
        const Vec3 hit = nearest(geo.cellCentres[sz(c)], t);
        cDist[sz(c)] = value(geo.cellCentres[sz(c)], hit, t);
        if (zero) {
            const scalar big = std::numeric_limits<scalar>::max();
            Vec3 lo{big, big, big}, hi{-big, -big, -big};
            for (label f : cells[sz(c)]) {
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const Vec3& q = mesh.points[sz(mesh.face(f)[k])];
                    lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                    hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                }
            }
            const scalar ext = scalar(0.1) * mag(hi - lo);
            lo = lo - Vec3{ext, ext, ext};
            hi = hi + Vec3{ext, ext, ext};
            const bool inside = hit.x >= lo.x && hit.y >= lo.y && hit.z >= lo.z && hit.x <= hi.x && hit.y <= hi.y &&
                                hit.z <= hi.z;
            if (!inside) ignore[sz(c)] = 1;
        }
    }
    for (label p = 0; p < mesh.nPoints(); ++p) {
        label t = -1;
        const Vec3 hit = nearest(mesh.points[sz(p)], t);
        pDist[sz(p)] = value(mesh.points[sz(p)], hit, t);
    }
    if (std::find(ignore.begin(), ignore.end(), char{1}) == ignore.end()) ignore.clear();
    return DistanceFields{std::move(cDist), std::move(pDist), std::move(ignore)};
#endif
}

IsoSurface distanceSurface(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<Vec3>& surfPoints,
                           const std::vector<std::array<label, 3>>& surfTriangles, double distance, bool signedDistance,
                           bool regularise) {
    const DistanceFields f = distanceFields(mesh, geo, surfPoints, surfTriangles, distance, signedDistance);
#ifdef VELA_SINGLE_PRECISION
    (void)regularise;
    return IsoSurface{};
#else
    return isoSurfaceCell(mesh, geo, f.cells, f.points, distance, regularise, 1e-6, f.ignore);
#endif
}

}  // namespace vela::functionObjects
