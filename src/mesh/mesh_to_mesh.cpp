// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/mesh_to_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <unordered_map>

#include "vela/core/case_local.hpp"
#include "vela/mesh/coupling.hpp"

namespace vela {
namespace {

// Double-precision points whatever the build's scalar.
struct P {
    double x = 0, y = 0, z = 0;
};
P operator+(P a, P b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
P operator-(P a, P b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
P operator*(double s, P a) { return {s * a.x, s * a.y, s * a.z}; }
double dotP(P a, P b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
P crossP(P a, P b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
P toP(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }

using Polygon = std::vector<P>;
using Polyhedron = std::vector<Polygon>;  // convex, as its faces

// A half-space n.x <= d.
struct Plane {
    P n;
    double d;
};

// Clip a convex polyhedron by a half-space; the cut is closed by a cap face.
// Distances within eps of the plane count as on it, so a face lying in the
// plane is neither cut nor doubled by the cap.
Polyhedron clip(const Polyhedron& poly, const Plane& pl, double eps) {
    auto dist = [&](const P& x) {
        const double d = dotP(pl.n, x) - pl.d;
        return std::abs(d) <= eps ? 0.0 : d;
    };
    bool in = false, out = false;
    for (const Polygon& f : poly)
        for (const P& x : f) {
            const double d = dist(x);
            in = in || d < 0;
            out = out || d > 0;
        }
    if (!in) return {};
    if (!out) return poly;
    Polyhedron res;
    std::vector<P> cut;
    for (const Polygon& f : poly) {
        Polygon g;
        const std::size_t m = f.size();
        for (std::size_t i = 0; i < m; ++i) {
            const P a = f[i], b = f[(i + 1) % m];
            const double da = dist(a), db = dist(b);
            if (da <= 0) g.push_back(a);
            if (da == 0) cut.push_back(a);
            if ((da < 0 && db > 0) || (da > 0 && db < 0)) {
                const P x = a + (da / (da - db)) * (b - a);
                g.push_back(x);
                cut.push_back(x);
            }
        }
        if (g.size() >= 3) res.push_back(std::move(g));
    }
    if (cut.size() >= 3) {
        // Order the cap points by angle about their mean, in the plane.
        P c;
        for (const P& x : cut) c = c + x;
        c = (1.0 / double(cut.size())) * c;
        const P n = pl.n;
        P e1 = std::abs(n.x) < 0.9 ? crossP(n, P{1, 0, 0}) : crossP(n, P{0, 1, 0});
        e1 = (1.0 / std::sqrt(dotP(e1, e1))) * e1;
        const P e2 = crossP(n, e1);
        std::vector<std::pair<double, P>> ang;
        for (const P& x : cut) ang.push_back({std::atan2(dotP(x - c, e2), dotP(x - c, e1)), x});
        std::sort(ang.begin(), ang.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        Polygon cap;
        for (const auto& a : ang) cap.push_back(a.second);
        res.push_back(std::move(cap));
    }
    return res;
}

// Volume of a convex polyhedron, and its first moment (volume times
// centroid): tetrahedra from the vertex mean over the face fans.
double volume(const Polyhedron& poly, P& moment) {
    P r;
    std::size_t n = 0;
    for (const Polygon& f : poly)
        for (const P& x : f) {
            r = r + x;
            ++n;
        }
    moment = P{};
    if (n == 0) return 0;
    r = (1.0 / double(n)) * r;
    double v = 0;
    for (const Polygon& f : poly) {
        for (std::size_t i = 1; i + 1 < f.size(); ++i) {
            const double t = std::abs(dotP(crossP(f[i] - f[0], f[i + 1] - f[0]), r - f[0])) / 6;
            v += t;
            moment = moment + (t / 4) * (r + f[0] + f[i] + f[i + 1]);
        }
    }
    return v;
}

struct Tet {
    std::array<P, 4> p;
};

Polyhedron tetFaces(const Tet& t) {
    const auto& p = t.p;
    return {{p[0], p[1], p[2]}, {p[0], p[1], p[3]}, {p[0], p[2], p[3]}, {p[1], p[2], p[3]}};
}

// The four inward half-spaces of a tet (outward normal, n.x <= d).
std::array<Plane, 4> tetPlanes(const Tet& t) {
    std::array<Plane, 4> pl;
    const int f[4][4] = {{0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 3, 1}, {1, 2, 3, 0}};
    for (int k = 0; k < 4; ++k) {
        const P a = t.p[f[k][0]], b = t.p[f[k][1]], c = t.p[f[k][2]], o = t.p[f[k][3]];
        P n = crossP(b - a, c - a);
        if (dotP(n, o - a) > 0) n = -1.0 * n;
        n = (1.0 / std::sqrt(dotP(n, n))) * n;
        pl[k] = {n, dotP(n, a)};
    }
    return pl;
}

// Cell data: tets about the cell and face centres, the faces as polygons,
// and (when convex with planar faces) the cell as half-spaces.
struct CellShape {
    std::vector<Tet> tets;
    Polyhedron faces;
    std::vector<Plane> planes;
    bool convex = false;
    P lo, hi;
};

std::vector<std::vector<label>> cellFaces(const PolyMesh& m) {
    std::vector<std::vector<label>> cf(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nFaces(); ++f) {
        cf[static_cast<std::size_t>(m.owner[f])].push_back(f);
        if (f < m.nInternalFaces()) cf[static_cast<std::size_t>(m.neighbour[f])].push_back(f);
    }
    return cf;
}

CellShape cellShape(const PolyMesh& m, const MeshGeometry& g, label c, const std::vector<label>& faces) {
    CellShape s;
    const P cc = toP(g.cellCentres[c]);
    const double inf = std::numeric_limits<double>::max();
    s.lo = {inf, inf, inf};
    s.hi = {-inf, -inf, -inf};
    double size = std::cbrt(std::abs(double(g.cellVolumes[c])));
    s.convex = true;
    for (label f : faces) {
        const P fc = toP(g.faceCentres[f]);
        Polygon poly;
        for (label k = 0; k < m.faceSize(f); ++k) poly.push_back(toP(m.points[m.face(f)[k]]));
        const std::size_t n = poly.size();
        for (std::size_t k = 0; k < n; ++k) {
            const P a = poly[k], b = poly[(k + 1) % n];
            if (std::abs(dotP(crossP(fc - cc, a - cc), b - cc)) > 1e-14 * size * size * size)
                s.tets.push_back({{cc, fc, a, b}});
            const P x = poly[k];
            s.lo = {std::min(s.lo.x, x.x), std::min(s.lo.y, x.y), std::min(s.lo.z, x.z)};
            s.hi = {std::max(s.hi.x, x.x), std::max(s.hi.y, x.y), std::max(s.hi.z, x.z)};
        }
        // Outward plane through the face centre; planar within 1e-12 of the
        // cell size, with the cell centre strictly inside.
        P nrm = toP(g.faceAreas[f]);
        if (m.owner[f] != c) nrm = -1.0 * nrm;
        const double mag = std::sqrt(dotP(nrm, nrm));
        if (!(mag > 0)) {
            s.convex = false;
            continue;
        }
        nrm = (1.0 / mag) * nrm;
        for (const P& x : poly)
            if (std::abs(dotP(nrm, x - fc)) > 1e-12 * size) s.convex = false;
        if (!(dotP(nrm, cc - fc) < 0)) s.convex = false;
        s.planes.push_back({nrm, dotP(nrm, fc)});
        if (m.owner[f] != c) std::reverse(poly.begin(), poly.end());
        s.faces.push_back(std::move(poly));
    }
    if (s.convex) {
        // Every vertex inside every face plane.
        for (const Plane& pl : s.planes)
            for (const Polygon& f : s.faces)
                for (const P& x : f)
                    if (dotP(pl.n, x) - pl.d > 1e-12 * size) s.convex = false;
    }
    return s;
}

double overlap(const CellShape& a, const CellShape& b, double eps, P& moment) {
    moment = P{};
    if (a.convex && b.convex) {
        Polyhedron p = a.faces;
        for (const Plane& pl : b.planes) {
            p = clip(p, pl, eps);
            if (p.empty()) return 0;
        }
        return volume(p, moment);
    }
    double v = 0;
    for (const Tet& ta : a.tets) {
        const Polyhedron fa = tetFaces(ta);
        for (const Tet& tb : b.tets) {
            Polyhedron p = fa;
            for (const Plane& pl : tetPlanes(tb)) {
                p = clip(p, pl, eps);
                if (p.empty()) break;
            }
            if (!p.empty()) {
                P m;
                v += volume(p, m);
                moment = moment + m;
            }
        }
    }
    return v;
}

// Uniform grid of boxes for candidate search.
struct BoxGrid {
    P origin;
    double h = 1;
    std::unordered_map<long long, std::vector<label>> bins;
    static long long key(long long i, long long j, long long k) {
        return (i * 73856093LL) ^ (j * 19349663LL) ^ (k * 83492791LL);
    }
    long long idx(double v, double o) const { return static_cast<long long>(std::floor((v - o) / h)); }
    template <class F>
    void forRange(P lo, P hi, F&& f) const {
        for (long long i = idx(lo.x, origin.x); i <= idx(hi.x, origin.x); ++i)
            for (long long j = idx(lo.y, origin.y); j <= idx(hi.y, origin.y); ++j)
                for (long long k = idx(lo.z, origin.z); k <= idx(hi.z, origin.z); ++k) f(key(i, j, k));
    }
};

}  // namespace

MeshOverlaps cellOverlapVolumes(const PolyMesh& src, const MeshGeometry& gs, const PolyMesh& tgt,
                                const MeshGeometry& gt) {
    const auto cfs = cellFaces(src), cft = cellFaces(tgt);
    std::vector<CellShape> ts(static_cast<std::size_t>(tgt.nCells));
    double meanSize = 0;
    const double inf = std::numeric_limits<double>::max();
    P lo{inf, inf, inf};
    for (label c = 0; c < tgt.nCells; ++c) {
        ts[c] = cellShape(tgt, gt, c, cft[c]);
        lo = {std::min(lo.x, ts[c].lo.x), std::min(lo.y, ts[c].lo.y), std::min(lo.z, ts[c].lo.z)};
        meanSize += std::cbrt(std::abs(double(gt.cellVolumes[c])));
    }
    BoxGrid grid;
    grid.origin = lo;
    grid.h = tgt.nCells > 0 ? std::max(meanSize / tgt.nCells, 1e-300) : 1;
    for (label c = 0; c < tgt.nCells; ++c)
        grid.forRange(ts[c].lo, ts[c].hi, [&](long long k) { grid.bins[k].push_back(c); });

    std::vector<std::vector<std::pair<label, std::array<double, 4>>>> rows(static_cast<std::size_t>(src.nCells));
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(dynamic, 64) firstprivate(velaOmpFrame_)
    for (label c = 0; c < src.nCells; ++c) {
        const CellShape a = cellShape(src, gs, c, cfs[c]);
        const double tol = 1e-9 * std::cbrt(std::abs(double(gs.cellVolumes[c])));
        const P alo = a.lo - P{tol, tol, tol}, ahi = a.hi + P{tol, tol, tol};
        std::vector<label> cand;
        grid.forRange(alo, ahi, [&](long long k) {
            const auto it = grid.bins.find(k);
            if (it != grid.bins.end()) cand.insert(cand.end(), it->second.begin(), it->second.end());
        });
        std::sort(cand.begin(), cand.end());
        cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
        for (label d : cand) {
            const CellShape& b = ts[d];
            if (b.lo.x > ahi.x || b.hi.x < alo.x || b.lo.y > ahi.y || b.hi.y < alo.y || b.lo.z > ahi.z ||
                b.hi.z < alo.z) {
                continue;
            }
            P m;
            // Points within 1e-10 of the cell size count as on a plane: faces
            // of two cells that coincide up to round-off of the moved points
            // (1e-12 of the size) must not be cut into slivers, which leave
            // the clipped polyhedron open.
            const double v = overlap(a, b, 1e-10 * tol / 1e-9, m);
            // OpenFOAM's meshToMesh keeps an overlap only above 1e-6 of the
            // source cell's volume (meshToMeshMethod::tolerance_).
            if (v > 0 && v / double(gs.cellVolumes[c]) > 1e-6) rows[c].push_back({d, {v, m.x / v, m.y / v, m.z / v}});
        }
    }
    MeshOverlaps o;
    for (const auto& r : rows) {
        for (const auto& [d, v] : r) {
            o.items.push_back(d);
            o.amounts.push_back(v[0]);
            o.centroids.insert(o.centroids.end(), {v[1], v[2], v[3]});
        }
        o.offsets.push_back(static_cast<label>(o.items.size()));
    }
    return o;
}

MeshOverlaps patchOverlapAreas(const PolyMesh& src, const MeshGeometry& gs, const Patch& ps, const PolyMesh& tgt,
                               const MeshGeometry& /*gt*/, const Patch& pt, bool normalReach) {
    auto facePoints = [](const PolyMesh& m, label f) {
        std::vector<Vec3> p;
        for (label k = 0; k < m.faceSize(f); ++k) p.push_back(m.points[m.face(f)[k]]);
        return p;
    };
    auto boundsOf = [](const std::vector<Vec3>& p, P& lo, P& hi) {
        lo = hi = toP(p[0]);
        for (const Vec3& v : p) {
            const P x = toP(v);
            lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
            hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
        }
    };
    std::vector<std::vector<Vec3>> tp(static_cast<std::size_t>(pt.size));
    std::vector<P> tlo(tp.size()), thi(tp.size());
    double meanSize = 0;
    const double inf = std::numeric_limits<double>::max();
    P lo{inf, inf, inf};
    for (label j = 0; j < pt.size; ++j) {
        tp[j] = facePoints(tgt, pt.start + j);
        boundsOf(tp[j], tlo[j], thi[j]);
        lo = {std::min(lo.x, tlo[j].x), std::min(lo.y, tlo[j].y), std::min(lo.z, tlo[j].z)};
        // The bin size follows the faces' boxes, not their areas: a sliver
        // face (a closed valve gap) is long with almost no area.
        meanSize += std::max({thi[j].x - tlo[j].x, thi[j].y - tlo[j].y, thi[j].z - tlo[j].z});
    }
    BoxGrid grid;
    grid.origin = lo;
    grid.h = pt.size > 0 ? std::max(meanSize / pt.size, 1e-300) : 1;
    for (label j = 0; j < pt.size; ++j) grid.forRange(tlo[j], thi[j], [&](long long k) { grid.bins[k].push_back(j); });
    MeshOverlaps o;
    std::vector<label> cand;
    for (label i = 0; i < ps.size; ++i) {
        const label f = ps.start + i;
        const std::vector<Vec3> poly = facePoints(src, f);
        P alo, ahi;
        boundsOf(poly, alo, ahi);
        const double magSf = double(mag(gs.faceAreas[f]));
        const double tol = 1e-6 * std::sqrt(magSf);
        alo = alo - P{tol, tol, tol};
        ahi = ahi + P{tol, tol, tol};
        if (normalReach) {
            // OpenFOAM 13 patchToPatch intersection: the source box reaches
            // half the face size along the normal, so a patch that moved a
            // little off the other one still couples.
            const P r = toP(gs.faceAreas[f] * scalar(0.5 / std::sqrt(magSf)));
            const P ra{std::abs(r.x), std::abs(r.y), std::abs(r.z)};
            alo = alo - ra;
            ahi = ahi + ra;
        }
        cand.clear();
        grid.forRange(alo, ahi, [&](long long k) {
            const auto it = grid.bins.find(k);
            if (it != grid.bins.end()) cand.insert(cand.end(), it->second.begin(), it->second.end());
        });
        std::sort(cand.begin(), cand.end());
        cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
        const Vec3 n = gs.faceAreas[f] / scalar(magSf);
        for (label j : cand) {
            if (tlo[j].x > ahi.x || thi[j].x < alo.x || tlo[j].y > ahi.y || thi[j].y < alo.y || tlo[j].z > ahi.z ||
                thi[j].z < alo.z) {
                continue;
            }
            const double a = polygonOverlapArea(poly, tp[j], gs.faceCentres[f], n);
            if (a > 1e-6 * magSf) {
                o.items.push_back(j);
                o.amounts.push_back(a);
            }
        }
        o.offsets.push_back(static_cast<label>(o.items.size()));
    }
    return o;
}

}  // namespace vela
