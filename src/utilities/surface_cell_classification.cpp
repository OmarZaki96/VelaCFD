// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#ifndef VELA_SINGLE_PRECISION
#include "surface_cell_classification.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>

#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "mesh_edges.hpp"
#include "primitive_patch.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

using namespace cellclass;

// Moller-Trumbore segment/triangle test; returns the parameter along the
// segment and the barycentric coordinates.
bool segTri(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& s, const Vec3& e, double& t, double& u,
            double& v) {
    const Vec3 d = e - s;
    const Vec3 e1 = b - a, e2 = c - a;
    const Vec3 p = cross(d, e2);
    const double det = dot(e1, p);
    if (std::fabs(det) < 1e-300) return false;
    const Vec3 tv = s - a;
    u = dot(tv, p) / det;
    const Vec3 q = cross(tv, e1);
    v = dot(d, q) / det;
    t = dot(e2, q) / det;
    return true;
}

}  // namespace

std::string vecText6(const Vec3& v) {
    std::ostringstream o;
    o.precision(6);
    o << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
    return o.str();
}

ClassifierMesh::ClassifierMesh(const PolyMesh& m) : mesh(m) {
    const label nC = m.nCells, nF = m.nFaces(), nIF = m.nInternalFaces(), nP = m.nPoints();
    cellFaces.assign(static_cast<std::size_t>(nC), {});
    pointCells.assign(static_cast<std::size_t>(nP), {});
    for (label f = 0; f < nF; ++f) cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
    for (label f = 0; f < nIF; ++f)
        cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    for (label c = 0; c < nC; ++c) {
        std::set<label> pts;
        for (label f : cellFaces[static_cast<std::size_t>(c)])
            for (label i = 0; i < m.faceSize(f); ++i) pts.insert(m.face(f)[i]);
        for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
    }
    faceCentre.resize(static_cast<std::size_t>(nF));
    faceArea.resize(static_cast<std::size_t>(nF));
    std::vector<PPoint> pp(m.points.size());
    for (std::size_t i = 0; i < pp.size(); ++i) pp[i] = {m.points[i].x, m.points[i].y, m.points[i].z};
    for (label f = 0; f < nF; ++f) {
        std::vector<label> fv(m.face(f), m.face(f) + m.faceSize(f));
        PPoint c, a;
        meshFaceCentreArea(fv, pp, c, a);
        faceCentre[static_cast<std::size_t>(f)] = Vec3{c[0], c[1], c[2]};
        faceArea[static_cast<std::size_t>(f)] = Vec3{a[0], a[1], a[2]};
    }
}

label ClassifierMesh::findCell(const Vec3& near, const char* tool) const {
    label found = -1;
    for (label c = 0; c < mesh.nCells; ++c) {
        bool inside = true, close = false;
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            Vec3 n = faceArea[static_cast<std::size_t>(f)];
            if (mesh.owner[static_cast<std::size_t>(f)] != c) n = -1.0 * n;
            const double s = dot(near - faceCentre[static_cast<std::size_t>(f)], n);
            if (std::fabs(s) <= 1e-8 * mag(n) * std::sqrt(mag(n))) close = true;
            if (s > 0) inside = false;
        }
        if (close && inside) io::refuse(tool, "a location on a cell face (" + vecText6(near) + ")");
        if (inside && found < 0) found = c;
    }
    return found;
}

void ClassifierMesh::flood(std::vector<int>& info, const std::vector<label>& seedFaces, int type) const {
    const label nF = mesh.nFaces(), nIF = mesh.nInternalFaces();
    std::vector<char> faceSet(static_cast<std::size_t>(nF), 0);
    std::vector<label> front;
    for (label f : seedFaces) {
        faceSet[static_cast<std::size_t>(f)] = 1;
        front.push_back(f);
    }
    while (!front.empty()) {
        std::vector<label> next;
        for (label f : front) {
            const label cs[2] = {mesh.owner[static_cast<std::size_t>(f)],
                                 f < nIF ? mesh.neighbour[static_cast<std::size_t>(f)] : -1};
            for (label c : cs) {
                if (c < 0) continue;
                int& t = info[static_cast<std::size_t>(c)];
                if (t != NOTSET) {
                    if (t != CUT && t != type) throw std::runtime_error("cellInfo: conflicting types");
                    continue;
                }
                t = type;
                for (label g : cellFaces[static_cast<std::size_t>(c)])
                    if (!faceSet[static_cast<std::size_t>(g)]) {
                        faceSet[static_cast<std::size_t>(g)] = 1;
                        next.push_back(g);
                    }
            }
        }
        front.swap(next);
    }
}

std::vector<int> classifyCells(const ClassifierMesh& cm, const TriSurfaceData& surf,
                               const std::vector<Vec3>& outsidePts, const char* tool) {
    const PolyMesh& mesh = cm.mesh;
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIF = mesh.nInternalFaces();
    const MeshEdges me = meshEdges(mesh);
    auto P = [&](label p) { return mesh.points[static_cast<std::size_t>(p)]; };
    std::vector<std::vector<label>> edgeFaces(me.edges.size());
    for (label f = 0; f < nF; ++f)
        for (label e : me.faceEdges[static_cast<std::size_t>(f)]) edgeFaces[static_cast<std::size_t>(e)].push_back(f);

    std::vector<Vec3> tp;
    for (const auto& p : surf.points) tp.push_back(Vec3{p[0], p[1], p[2]});
    auto triP = [&](std::size_t t, int k) {
        return tp[static_cast<std::size_t>(surf.faces[t][static_cast<std::size_t>(k)])];
    };
    // triSurfaceSearch's octree.
    octree::Tree tree;
    {
        std::vector<char> used(tp.size(), 0);
        for (const auto& f : surf.faces)
            for (int v : f) used[static_cast<std::size_t>(v)] = 1;
        std::vector<Vec3> upts;
        for (std::size_t i = 0; i < tp.size(); ++i)
            if (used[i]) upts.push_back(tp[i]);
        if (!surf.faces.empty())
            tree.build(
                octree::searchDomain(upts), static_cast<label>(surf.faces.size()),
                [&](label t, const octree::Box& b) {
                    return trigeom::triOverlapsBox(triP(static_cast<std::size_t>(t), 0),
                                                   triP(static_cast<std::size_t>(t), 1),
                                                   triP(static_cast<std::size_t>(t), 2), b);
                },
                10);
    }
    // markFaces: mesh edges against the surface.
    std::vector<char> cutFace(static_cast<std::size_t>(nF), 0);
    for (std::size_t e = 0; e < me.edges.size(); ++e) {
        const Vec3 p0 = P(me.edges[e][0]), p1 = P(me.edges[e][1]);
        if (tree.empty()) break;
        Vec3 hp;
        const label idx = tree.findLine(
            true, p0, p1, 1e-14,
            [&](label ti, const Vec3& st, const Vec3& en, Vec3& pt) {
                double t;
                const std::size_t k = static_cast<std::size_t>(ti);
                return trigeom::triIntersect(triP(k, 0), triP(k, 1), triP(k, 2), st, en - st, 1e-14, pt, t) && t <= 1;
            },
            hp);
        if (idx >= 0)
            for (label f : edgeFaces[e]) cutFace[static_cast<std::size_t>(f)] = 1;
    }
    // Surface edges against the faces not cut yet (centre-fan triangles);
    // hits near a face's own edges are refused.
    {
        std::vector<std::vector<label>> sf;
        for (const auto& f : surf.faces) sf.push_back({f[0], f[1], f[2]});
        const PrimitivePatch spp(sf);
        const std::vector<char> cutByEdges = cutFace;
        // The faces not cut yet binned by their (padded) bounding boxes, so
        // that each surface edge is tested against the faces near it only,
        // still in increasing face order.
        Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (const Vec3& p : mesh.points) {
            lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
        }
        const double span = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1e-300});
        const double pad = 1e-6 * span;
        const int nb = std::max(1, std::min(128, static_cast<int>(std::cbrt(std::max<double>(nF, 1) / 2.0))));
        auto bin = [&](double v, double l, double h) {
            const double w = h - l;
            if (w <= 0) return 0;
            const int i = static_cast<int>((v - l) / w * nb);
            return std::min(nb - 1, std::max(0, i));
        };
        std::vector<std::vector<label>> bins(static_cast<std::size_t>(nb) * nb * nb);
        auto forBins = [&](const Vec3& a, const Vec3& b, const auto& fn) {
            const int i0 = bin(a.x, lo.x, hi.x), i1 = bin(b.x, lo.x, hi.x);
            const int j0 = bin(a.y, lo.y, hi.y), j1 = bin(b.y, lo.y, hi.y);
            const int k0 = bin(a.z, lo.z, hi.z), k1 = bin(b.z, lo.z, hi.z);
            for (int i = i0; i <= i1; ++i)
                for (int j = j0; j <= j1; ++j)
                    for (int k = k0; k <= k1; ++k)
                        fn(bins[(static_cast<std::size_t>(i) * nb + static_cast<std::size_t>(j)) * nb +
                                static_cast<std::size_t>(k)]);
        };
        for (label f = 0; f < nF; ++f) {
            if (cutByEdges[static_cast<std::size_t>(f)]) continue;
            Vec3 a{1e300, 1e300, 1e300}, b{-1e300, -1e300, -1e300};
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                const Vec3 p = P(mesh.face(f)[i]);
                a = Vec3{std::min(a.x, p.x), std::min(a.y, p.y), std::min(a.z, p.z)};
                b = Vec3{std::max(b.x, p.x), std::max(b.y, p.y), std::max(b.z, p.z)};
            }
            forBins(a - Vec3{pad, pad, pad}, b + Vec3{pad, pad, pad},
                    [&](std::vector<label>& v) { v.push_back(f); });
        }
        std::vector<label> stamp(static_cast<std::size_t>(nF), -1);
        label edgeNo = 0;
        for (const auto& e : spp.edges) {
            const Vec3 s = tp[static_cast<std::size_t>(spp.meshPoints[static_cast<std::size_t>(e[0])])];
            const Vec3 t = tp[static_cast<std::size_t>(spp.meshPoints[static_cast<std::size_t>(e[1])])];
            const Vec3 sa{std::min(s.x, t.x) - pad, std::min(s.y, t.y) - pad, std::min(s.z, t.z) - pad};
            const Vec3 sb{std::max(s.x, t.x) + pad, std::max(s.y, t.y) + pad, std::max(s.z, t.z) + pad};
            std::vector<label> near;
            if (!(sb.x < lo.x || sb.y < lo.y || sb.z < lo.z || sa.x > hi.x || sa.y > hi.y || sa.z > hi.z))
                forBins(sa, sb, [&](std::vector<label>& v) {
                    for (label f : v)
                        if (stamp[static_cast<std::size_t>(f)] != edgeNo) {
                            stamp[static_cast<std::size_t>(f)] = edgeNo;
                            near.push_back(f);
                        }
                });
            ++edgeNo;
            std::sort(near.begin(), near.end());
            for (label f : near) {
                const label n = mesh.faceSize(f);
                const Vec3 ctr = cm.faceCentre[static_cast<std::size_t>(f)];
                for (label i = 0; i < n; ++i) {
                    const Vec3 a = P(mesh.face(f)[i]), b = P(mesh.face(f)[(i + 1) % n]);
                    double tt, u, v;
                    if (!segTri(a, b, ctr, s, t, tt, u, v)) continue;
                    const double eps = 1e-9;
                    if (tt < -eps || tt > 1 + eps || u < -eps || v < -eps || u + v > 1 + eps) continue;
                    // OpenFOAM tests with no tolerance: hits near a segment
                    // end or a triangle edge are refused.
                    if (std::fabs(tt) <= eps || std::fabs(tt - 1) <= eps || std::fabs(u) <= eps ||
                        std::fabs(v) <= eps || std::fabs(1 - u - v) <= eps)
                        io::refuse(tool, "a surface edge meeting mesh face " + std::to_string(f) +
                                             " at an edge or end (to round-off)");
                    cutFace[static_cast<std::size_t>(f)] = 1;
                    break;
                }
            }
        }
    }
    // markCells
    std::vector<int> info(static_cast<std::size_t>(nC), NOTSET);
    for (label f = 0; f < nF; ++f)
        if (cutFace[static_cast<std::size_t>(f)]) {
            info[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] = CUT;
            if (f < nIF) info[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])] = CUT;
        }
    std::vector<label> seeds;
    std::set<label> seedSet;
    for (const Vec3& p : outsidePts) {
        const label c = cm.findCell(p, tool);
        if (c < 0) throw std::runtime_error("outsidePoint " + vecText6(p) + " is not inside any cell");
        info[static_cast<std::size_t>(c)] = OUTSIDE;
        for (label f : cm.cellFaces[static_cast<std::size_t>(c)])
            if (seedSet.insert(f).second) seeds.push_back(f);
    }
    // The seeds carry OUTSIDE into their cells (cut ones are left alone).
    std::vector<int> w = info;
    for (label c = 0; c < nC; ++c)
        if (w[static_cast<std::size_t>(c)] == OUTSIDE) w[static_cast<std::size_t>(c)] = NOTSET;
    cm.flood(w, seeds, OUTSIDE);
    std::vector<int> type(static_cast<std::size_t>(nC));
    for (label c = 0; c < nC; ++c) {
        int t = w[static_cast<std::size_t>(c)];
        if (info[static_cast<std::size_t>(c)] == OUTSIDE) t = OUTSIDE;
        if (t == NOTSET) t = INSIDE;
        type[static_cast<std::size_t>(c)] = t;
    }
    return type;
}

}  // namespace vela::utilities

#endif  // VELA_SINGLE_PRECISION
