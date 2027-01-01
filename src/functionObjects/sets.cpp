// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// sets: field values along lines and point clouds, in OpenFOAM v1912's raw
// format (postProcessing/<name>/<time>/<set>_<fields>.xy).
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <set>
#include <type_traits>

#include "../utilities/coupled_order13.hpp"
#include "../utilities/foam_tri_geometry.hpp"
#include "../utilities/tri_surface_io.hpp"
#include "ensight_file.hpp"
#include "iso_surface_cell.hpp"
#include "iso_surface_topo.hpp"
#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vtk_xml.hpp"
#include "vtp_surface.hpp"

namespace vela::functionObjects {

namespace {
// cellPoint interpolation, with OpenFOAM 13/14's point weights at
// non-conformal couples in Foundation cases.
std::unique_ptr<CellPointInterpolation> makeCellPoint(const Host& host, const PolyMesh& mesh) {
    auto cp = std::make_unique<CellPointInterpolation>(mesh);
    if (io::foundationDialect() && !cp->foundationNonConformal(host.context().mesh()))
        io::notices().approximated("system/controlDict", "functions",
                                   "cellPoint point values next to non-conformal couples use the couple's faces as "
                                   "walls here (decomposed runs, rotational couples), not OpenFOAM 13/14's weights "
                                   "across the couple");
    return cp;
}
}  // namespace

namespace fs = std::filesystem;

namespace {

void gatherValues(label n, const label* idx, const scalar* src, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = src[idx[k]]; });
}

void gatherValues(label n, const label* idx, const Vec3* src, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = src[idx[k]]; });
}

// Intersection of the ray s + t d (t >= 0) with face f, using the
// face's triangles around its centre (OpenFOAM's face decomposition).
bool intersectFace(const PolyMesh& mesh, const MeshGeometry& geo, label f, const Vec3& s, const Vec3& d, double& t) {
    const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(f)];
    const Vec3 Cf = geo.faceCentres[static_cast<std::size_t>(f)];
    const double denom = dot(d, Sf);
    if (std::abs(denom) <= 1e-15 * mag(d) * mag(Sf)) return false;
    t = dot(Cf - s, Sf) / denom;
    if (t < -1e-12) return false;
    const Vec3 x = s + static_cast<scalar>(t) * d;
    const label n = mesh.faceSize(f);
    const label* v = mesh.face(f);
    const double tol = -1e-10 * magSqr(Sf);
    for (label i = 0; i < n; ++i) {
        const Vec3 a = mesh.points[static_cast<std::size_t>(v[i])];
        const Vec3 b = mesh.points[static_cast<std::size_t>(v[(i + 1) % n])];
        // x inside triangle (Cf, a, b): same orientation for every edge.
        const double e1 = dot(cross(a - Cf, x - Cf), Sf);
        const double e2 = dot(cross(b - a, x - a), Sf);
        const double e3 = dot(cross(Cf - b, x - b), Sf);
        if (e1 >= tol && e2 >= tol && e3 >= tol) return true;
    }
    return false;
}

// The cells a plane cuts, as OpenFOAM v1912's cuttingPlane selects them.
// Mesh points are behind, on (within 1e-15) or in front of the plane; a
// face crosses it when its points are on both sides, or on it and on one
// side; a cell is cut when two or more of its faces cross. Each cut cell
// lists its cut points in walk order (faces ascending, each face's edges in
// vertex order, first occurrence): an edge between the two sides (key
// (min, max) vertex), or a point on the plane at the end of an edge that
// leaves it (key (v, v)). A cell whose cut points are all points on the
// plane, every one reached from the same side, is a cut along a cell face:
// only the first cell (lowest index) with those points keeps it.
struct PlaneCutCells {
    std::vector<double> dist;  // signed distance of each mesh point
    std::vector<label> cells;  // ascending
    std::vector<std::vector<std::pair<label, label>>> keys;
};

PlaneCutCells planeCutCells(const PolyMesh& mesh, const Vec3& p0, const Vec3& n) {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    constexpr double tol = 1e-15;  // OpenFOAM SMALL
    PlaneCutCells out;
    out.dist.resize(sz(mesh.nPoints()));
    std::vector<int> side(sz(mesh.nPoints()));  // 0 behind, 1 on, 2 in front
    for (label p = 0; p < mesh.nPoints(); ++p) {
        const double d = static_cast<double>(dot(mesh.points[sz(p)] - p0, n));
        out.dist[sz(p)] = d;
        side[sz(p)] = d < -tol ? 0 : d > tol ? 2 : 1;
    }
    std::vector<int> nCut(sz(mesh.nCells), 0);
    std::vector<std::vector<label>> cellFaces(sz(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        const label m = mesh.faceSize(f);
        const label* v = mesh.face(f);
        unsigned acc = 0;
        for (label k = 0; k < m; ++k) acc |= 1u << side[sz(v[k])];
        const bool crosses = acc == 3 || acc >= 5;
        cellFaces[sz(mesh.owner[sz(f)])].push_back(f);
        if (crosses) ++nCut[sz(mesh.owner[sz(f)])];
        if (f < mesh.nInternalFaces()) {
            cellFaces[sz(mesh.neighbour[sz(f)])].push_back(f);
            if (crosses) ++nCut[sz(mesh.neighbour[sz(f)])];
        }
    }
    std::set<std::vector<label>> onFace;  // point sets of cuts along cell faces
    for (label c = 0; c < mesh.nCells; ++c) {
        if (nCut[sz(c)] < 2) continue;
        std::vector<std::pair<label, label>> keys;
        unsigned type = 0;
        for (label f : cellFaces[sz(c)]) {
            const label m = mesh.faceSize(f);
            const label* v = mesh.face(f);
            for (label k = 0; k < m; ++k) {
                label a = v[k], b = v[(k + 1) % m];
                if (side[sz(a)] == side[sz(b)]) continue;
                if (side[sz(b)] < side[sz(a)]) std::swap(a, b);  // a on the lower side
                // OpenFOAM decides by the intersection fraction along the
                // edge, not by the sides: a point within 1e-15 of the
                // plane can still be cut "between" (both versions).
                const Vec3& pa = mesh.points[sz(a)];
                const double den0 = static_cast<double>(dot(mesh.points[sz(b)] - pa, n));
                const double den = den0 >= 0 ? den0 + 1e-300 : den0 - 1e-300;  // stabilise(VSMALL)
                const double alpha = static_cast<double>(dot(p0 - pa, n)) / den;
                std::pair<label, label> key;
                if (alpha < tol) {
                    key = {a, a};  // leaves the plane forwards
                    type |= 1u;
                } else if (alpha >= 1 - tol) {
                    key = {b, b};  // reaches the plane from behind
                    type |= 2u;
                } else {
                    key = {std::min(a, b), std::max(a, b)};
                    type |= 4u;
                }
                if (std::find(keys.begin(), keys.end(), key) == keys.end()) keys.push_back(key);
            }
        }
        if (keys.size() < 3) continue;
        if (type == 1 || type == 2) {
            std::vector<label> pts;
            for (const auto& kv : keys) pts.push_back(kv.first);
            std::sort(pts.begin(), pts.end());
            if (!onFace.insert(pts).second) continue;
        }
        out.cells.push_back(c);
        out.keys.push_back(std::move(keys));
    }
    return out;
}

Vec3 cutPoint(const PolyMesh& mesh, const std::vector<double>& dist, const std::pair<label, label>& key) {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const auto [a, b] = key;
    if (a == b) return mesh.points[sz(a)];
    const double t = dist[sz(a)] / (dist[sz(a)] - dist[sz(b)]);
    return mesh.points[sz(a)] + static_cast<scalar>(t) * (mesh.points[sz(b)] - mesh.points[sz(a)]);
}

// The cut polygon of cell c as v1912's cuttingSurfaceBase::walkCellCuts
// walks it: the crossing edges go into a 128-bucket EdgeMap (lookup3 hash
// of the sorted end points, new keys at the head of their bucket) in cell
// face order (owner faces, then neighbour faces, each ascending; edges in
// vertex order). The loop starts at the first edge in table order and
// steps from face to face, taking the first entry (in table order) that
// holds the current face; it is flipped about its first point when its
// normal opposes that first edge (lower side to upper side).
std::vector<label> v1912CutLoop(const PolyMesh& mesh, const std::vector<double>& dist, const std::vector<label>& faces,
                                const std::map<std::pair<label, label>, label>& pointIds) {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    constexpr double tol = 1e-15;
    const auto side = [&](label p) { return dist[sz(p)] < -tol ? 0 : dist[sz(p)] > tol ? 2 : 1; };
    const auto hashLabel = [](label x, std::uint32_t seed) {
        const std::int32_t v = static_cast<std::int32_t>(x);
        std::string bytes(4, '\0');
        std::memcpy(bytes.data(), &v, 4);
        return utilities::foamStringHash(bytes, seed);
    };
    struct Entry {
        label a, b;  // oriented: a on the lower side
        label f0 = -1, f1 = -1;
        label id;
        Vec3 x;
    };
    std::vector<std::vector<Entry>> table(128);
    const auto find = [&](label a, label b) -> Entry* {
        const label lo = std::min(a, b), hi = std::max(a, b);
        auto& ch = table[hashLabel(hi, hashLabel(lo, 0)) & 127u];
        for (Entry& e : ch)
            if (std::min(e.a, e.b) == lo && std::max(e.a, e.b) == hi) return &e;
        return nullptr;
    };
    std::size_t n = 0;
    for (label f : faces) {
        const label m = mesh.faceSize(f);
        const label* v = mesh.face(f);
        for (label k = 0; k < m; ++k) {
            label a = v[k], b = v[(k + 1) % m];
            if (side(b) < side(a)) std::swap(a, b);
            if (side(a) == side(b)) continue;
            Entry* e = find(a, b);
            if (!e) {
                std::pair<label, label> key = side(a) == 1   ? std::pair<label, label>{a, a}
                                              : side(b) == 1 ? std::pair<label, label>{b, b}
                                                             : std::pair<label, label>{std::min(a, b), std::max(a, b)};
                auto& ch = table[hashLabel(std::max(a, b), hashLabel(std::min(a, b), 0)) & 127u];
                ch.insert(ch.begin(), Entry{a, b, -1, -1, pointIds.at(key), cutPoint(mesh, dist, key)});
                e = &ch.front();
                ++n;
            }
            if (e->f0 == -1)
                e->f0 = f;
            else if (e->f1 == -1 && e->f0 != f)
                e->f1 = f;
        }
    }
    std::vector<label> loop;
    std::vector<Vec3> xs;
    const Entry* first = nullptr;
    for (const auto& ch : table)
        if (!ch.empty()) {
            first = &ch.front();
            break;
        }
    if (!first) return loop;
    const Vec3 ref = mesh.points[sz(first->b)] - mesh.points[sz(first->a)];
    label next = first->f0;
    for (std::size_t it = 0; it < 2 * n; ++it) {
        bool ok = false;
        for (auto& ch : table) {
            for (auto e = ch.begin(); e != ch.end(); ++e) {
                if (e->f0 != next && e->f1 != next) continue;
                next = e->f0 == next ? e->f1 : e->f0;
                loop.push_back(e->id);
                xs.push_back(e->x);
                ch.erase(e);
                ok = true;
                break;
            }
            if (ok) break;
        }
        if (!ok) break;
    }
    if (loop.size() != n) return {};
    Vec3 c{}, an{};
    for (const Vec3& x : xs) c = c + x;
    c = c / static_cast<scalar>(xs.size());
    for (std::size_t k = 0; k < xs.size(); ++k) an = an + cross(xs[k] - c, xs[(k + 1) % xs.size()] - c);
    if (dot(an, ref) < 0) std::reverse(loop.begin() + 1, loop.end());
    return loop;
}

// Cells cut by the plane through p0 with normal n (planeCutCells): per cut
// cell, the centre of the cut polygon, computed like a face centre
// (triangles around the average point, area weighted). Cells in ascending
// order. With pointIds (the cut points numbered by key, as
// planeCutPoints), also the polygons, anticlockwise about n (as OpenFOAM
// v1912; its first vertex differs).
void planeCut(const PolyMesh& mesh, const Vec3& p0, const Vec3& n, std::vector<label>& cells,
              std::vector<Vec3>& centres, const std::map<std::pair<label, label>, label>* pointIds = nullptr,
              std::vector<label>* conn = nullptr, std::vector<label>* offsets = nullptr) {
    const PlaneCutCells pc = planeCutCells(mesh, p0, n);
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    // OpenFOAM's cell faces: owner faces, then neighbour faces.
    std::vector<std::vector<label>> ofCellFaces;
    if (pointIds) {
        ofCellFaces.resize(sz(mesh.nCells));
        for (label f = 0; f < mesh.nFaces(); ++f) ofCellFaces[sz(mesh.owner[sz(f)])].push_back(f);
        for (label f = 0; f < mesh.nInternalFaces(); ++f) ofCellFaces[sz(mesh.neighbour[sz(f)])].push_back(f);
    }
    for (std::size_t i = 0; i < pc.cells.size(); ++i) {
        std::vector<Vec3> poly;
        std::vector<label> ids;
        for (const auto& key : pc.keys[i]) {
            poly.push_back(cutPoint(mesh, pc.dist, key));
            if (pointIds) ids.push_back(pointIds->at(key));
        }
        {
            Vec3 avg{};
            for (const Vec3& x : poly) avg = avg + x;
            avg = avg / static_cast<scalar>(poly.size());
            // Order the points around the average (cut polygons are convex
            // for convex cells).
            const Vec3 u = poly[0] - avg, w = cross(n, u);
            std::vector<std::pair<double, Vec3>> ordered;
            std::vector<std::pair<double, label>> orderedIds;
            for (std::size_t k = 0; k < poly.size(); ++k) {
                const Vec3& x = poly[k];
                const double angle =
                    std::atan2(static_cast<double>(dot(x - avg, w)), static_cast<double>(dot(x - avg, u)));
                ordered.push_back({angle, x});
                if (pointIds) orderedIds.push_back({angle, ids[k]});
            }
            std::sort(ordered.begin(), ordered.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            if (pointIds) {
                std::vector<label> loop = v1912CutLoop(mesh, pc.dist, ofCellFaces[sz(pc.cells[i])], *pointIds);
                if (loop.size() != poly.size()) {  // walk failed: anticlockwise from the angle order
                    std::sort(orderedIds.begin(), orderedIds.end(),
                              [](const auto& x, const auto& y) { return x.first < y.first; });
                    loop.clear();
                    for (const auto& [angle, id] : orderedIds) loop.push_back(id);
                }
                conn->insert(conn->end(), loop.begin(), loop.end());
                offsets->push_back(static_cast<label>(conn->size()));
            }
            double area = 0;
            Vec3 sum{};
            for (std::size_t k = 0; k < ordered.size(); ++k) {
                const Vec3 a = ordered[k].second, b = ordered[(k + 1) % ordered.size()].second;
                const double ar = 0.5 * static_cast<double>(mag(cross(a - avg, b - avg)));
                area += ar;
                sum = sum + static_cast<scalar>(ar) * ((a + b + avg) / scalar(3));
            }
            cells.push_back(pc.cells[i]);
            centres.push_back(area > 0 ? sum / static_cast<scalar>(area) : avg);
        }
    }
}

std::string fmtG(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return buf;
}

// Points of a plane cut for `plane` surfaces with interpolate true (OpenFOAM
// v1912 order, matched black-box): the cut cells of planeCutCells in
// ascending order, each cell's cut points in walk order; a point is added
// the first time it is met.

// OpenFOAM 13 cutPlane (cutPolyIsoSurface of the points' signed distances
// at 0): one polygon per closed loop of the cut in each cell, its corners
// in the order of the walk from face to face around the cell (the cell's
// faces in label order, its edges numbered by first use), each corner the
// point on a mesh edge where the distance changes sign, made once per
// mesh edge in the order of first use, cells in label order.
struct CutPlane13 {
    std::vector<Vec3> points;
    std::vector<label> conn, offsets, cells;
};

CutPlane13 cutPlane13(const PolyMesh& mesh, const std::vector<double>& alpha, const std::vector<label>* zone) {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const double iso = 0;
    CutPlane13 out;
    std::vector<std::vector<label>> cellFaces(sz(mesh.nCells));
    // primitiveMesh::cells: the faces a cell owns, then those it neighbours.
    for (label f = 0; f < mesh.nFaces(); ++f) cellFaces[sz(mesh.owner[sz(f)])].push_back(f);
    for (label f = 0; f < mesh.nInternalFaces(); ++f) cellFaces[sz(mesh.neighbour[sz(f)])].push_back(f);
    // Per face: pairs of cut face-edges (an edge is numbered by its first
    // point), from the first point not below the iso value round the face.
    const auto faceCuts = [&](label f) {
        std::vector<std::pair<label, label>> cuts;
        const label n = mesh.faceSize(f);
        const label* fp = mesh.face(f);
        double lo = alpha[sz(fp[0])], hi = lo;
        for (label k = 1; k < n; ++k) {
            lo = std::min(lo, alpha[sz(fp[k])]);
            hi = std::max(hi, alpha[sz(fp[k])]);
        }
        if (lo > iso || iso > hi) return cuts;
        label k0 = 0;
        while (alpha[sz(fp[k0])] < iso) ++k0;
        bool open = false;
        for (label i = 0; i < n; ++i) {
            const label k1 = (k0 + 1) % n;
            if ((alpha[sz(fp[k0])] < iso) != (alpha[sz(fp[k1])] < iso)) {
                if (!open)
                    cuts.push_back({k0, -1});
                else
                    cuts.back().second = k0;
                open = !open;
            }
            k0 = k1;
        }
        return cuts;
    };
    std::map<std::pair<label, label>, label> edgePoint;  // mesh edge -> surface point
    const auto key = [](label a, label b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); };
    // The cells of the zone (polygons still in cell order), else all cells.
    std::vector<char> inZone;
    if (zone) {
        inZone.assign(sz(mesh.nCells), 0);
        for (label c : *zone) inZone[sz(c)] = 1;
    }
    for (label c = 0; c < mesh.nCells; ++c) {
        if (zone && !inZone[sz(c)]) continue;
        const std::vector<label>& cf = cellFaces[sz(c)];
        // cut[i][e]: the face-edge at the other end of the cut leaving
        // face i through edge e, or -1.
        std::vector<std::vector<label>> cut(cf.size());
        label nCuts = 0;
        for (std::size_t i = 0; i < cf.size(); ++i) {
            const label f = cf[i];
            cut[i].assign(sz(mesh.faceSize(f)), -1);
            const bool owns = mesh.owner[sz(f)] == c;
            for (const auto& [e0, e1] : faceCuts(f)) {
                if (owns)
                    cut[i][sz(e0)] = e1;
                else
                    cut[i][sz(e1)] = e0;
                ++nCuts;
            }
        }
        if (nCuts == 0) continue;
        // The cell's edges: both (face, face-edge) uses of each.
        std::map<std::pair<label, label>, label> cellEdge;
        std::vector<std::array<std::pair<label, label>, 2>> uses;
        std::vector<std::vector<label>> edgeOf(cf.size());
        for (std::size_t i = 0; i < cf.size(); ++i) {
            const label f = cf[i], n = mesh.faceSize(f);
            const label* fp = mesh.face(f);
            for (label e = 0; e < n; ++e) {
                const auto k = key(fp[e], fp[(e + 1) % n]);
                auto it = cellEdge.find(k);
                if (it == cellEdge.end()) {
                    it = cellEdge.emplace(k, static_cast<label>(uses.size())).first;
                    uses.push_back({std::make_pair(label(i), e), std::make_pair(label(-1), label(-1))});
                } else {
                    uses[sz(it->second)][1] = {label(i), e};
                }
                edgeOf[i].push_back(it->second);
            }
        }
        label visited = 0;
        label i0 = 0, e0 = 0;
        while (visited < nCuts) {
            bool found = false;
            for (label i = i0; i < static_cast<label>(cf.size()) && !found; ++i) {
                for (label e = e0; e < mesh.faceSize(cf[sz(i)]); ++e) {
                    if (cut[sz(i)][sz(e)] != -1) {
                        i0 = i;
                        e0 = e;
                        found = true;
                        break;
                    }
                }
                if (!found) e0 = 0;
            }
            if (!found) throw std::runtime_error("cutPlane: open cut in cell " + std::to_string(c));
            std::vector<label> loop;
            label i = i0, e = e0;
            while (cut[sz(i)][sz(e)] != -1) {
                ++visited;
                const label other = cut[sz(i)][sz(e)];
                cut[sz(i)][sz(e)] = -1;
                const label ce = edgeOf[sz(i)][sz(other)];
                loop.push_back(ce);
                const auto& u = uses[sz(ce)];
                const auto next = u[0] == std::make_pair(i, other) ? u[1] : u[0];
                i = next.first;
                e = next.second;
            }
            if (loop.size() < 3) continue;
            for (label ce : loop) {
                // The mesh edge as the first face using it runs.
                const auto [fi, fe] = uses[sz(ce)][0];
                const label f = cf[sz(fi)], n = mesh.faceSize(f);
                const label a = mesh.face(f)[fe], b = mesh.face(f)[(fe + 1) % n];
                auto it = edgePoint.find(key(a, b));
                if (it == edgePoint.end()) {
                    const double lambda = (iso - alpha[sz(a)]) / (alpha[sz(b)] - alpha[sz(a)]);
                    const Vec3& pa = mesh.points[sz(a)];
                    const Vec3& pb = mesh.points[sz(b)];
                    const double w0 = 1 - lambda;
                    out.points.push_back(Vec3(static_cast<scalar>(w0 * pa.x + lambda * pb.x),
                                              static_cast<scalar>(w0 * pa.y + lambda * pb.y),
                                              static_cast<scalar>(w0 * pa.z + lambda * pb.z)));
                    it = edgePoint.emplace(key(a, b), static_cast<label>(out.points.size() - 1)).first;
                }
                out.conn.push_back(it->second);
            }
            out.offsets.push_back(static_cast<label>(out.conn.size()));
            out.cells.push_back(c);
        }
    }
    return out;
}

void planeCutPoints(const PolyMesh& mesh, const Vec3& p0, const Vec3& n, std::vector<CutEdgePoint>& edges,
                    std::vector<Vec3>& points, std::map<std::pair<label, label>, label>* ids = nullptr) {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const PlaneCutCells pc = planeCutCells(mesh, p0, n);
    std::map<std::pair<label, label>, label> seen;
    for (const auto& keys : pc.keys) {
        for (const auto& key : keys) {
            const label id = static_cast<label>(points.size());
            if (!seen.emplace(key, id).second) continue;
            const auto [a, b] = key;
            const double t = a == b ? 0.0 : pc.dist[sz(a)] / (pc.dist[sz(a)] - pc.dist[sz(b)]);
            edges.push_back({-(a + 1), -(b + 1), t});
            points.push_back(cutPoint(mesh, pc.dist, key));
        }
    }
    if (ids) *ids = std::move(seen);
}

// A surface from an OpenFOAM 13 cutPolyIsoSurface (cutPlane, isoSurface):
// its polygons on the cut cells and, with interpolate, the cellPoint weights
// at each point (in the cell of the first polygon that uses it).
template <class S>
void setCut13(S& s, CutPlane13 cut, CellPointInterpolation* cellPoint) {
    s.cpCell.clear();
    s.cpP.clear();
    s.cpW.clear();
    s.centres.clear();
    if (s.interpolate) {
        std::vector<label> pointCell(cut.points.size(), -1);
        label st = 0;
        for (std::size_t f = 0; f < cut.offsets.size(); ++f) {
            for (label q = st; q < cut.offsets[f]; ++q)
                pointCell[static_cast<std::size_t>(cut.conn[static_cast<std::size_t>(q)])] = cut.cells[f];
            st = cut.offsets[f];
        }
        for (std::size_t k = 0; k < cut.points.size(); ++k) {
            const CellPointInterpolation::Weights w = cellPoint->weights(cut.points[k], pointCell[k]);
            s.cpCell.push_back(w.cell);
            for (int i = 0; i < 3; ++i) s.cpP.push_back(w.p[i]);
            for (int i = 0; i < 4; ++i) s.cpW.push_back(w.w[i]);
        }
    }
    s.faces.assign(cut.cells);
    label start = 0;
    for (label end : cut.offsets) {
        // primitivePatch::faceCentres (face::areaAndCentre), as the raw
        // writer's face column.
        const std::vector<label> f(cut.conn.begin() + start, cut.conn.begin() + end);
        s.centres.push_back(utilities::faceCentre13(cut.points, f));
        start = end;
    }
    s.geomPoints = std::move(cut.points);
    s.conn = std::move(cut.conn);
    s.offsets = std::move(cut.offsets);
}

}  // namespace

// cuttingPlane: the iso-surface of the signed distance to the plane by
// OpenFOAM v1912's point algorithm (isoSurfacePoint, iso_surface.cpp).
// With interpolate, a cut point's value is the average over its raw
// corners, each linear along its edge between the node values: cell values
// at centres, cellPoint values at mesh points, patch values at boundary
// face centres (the owner cell's value on empty patches).

bool readRegularise(const io::Dictionary& d) {
    if (!d.found("regularise")) return true;
    const std::string w = d.get<std::string>("regularise");
    for (const char* on : {"true", "on", "yes", "y", "t", "cell", "diagcell", "partial", "full"})
        if (w == on) return true;
    for (const char* off : {"false", "off", "no", "n", "f", "none"})
        if (w == off) return false;
    throw std::runtime_error(d.path() + "/regularise: " + w + " (a switch, or none, cell, diagcell, partial, full)");
}

MeshGeometry cutGeometry(Host& host) {
    const PolyMesh& pm = host.polyMesh();
    MeshGeometry geo = computeGeometry(pm);
    if (parallel::nRanks() > 1) {
        const auto pp = parallel::processorPatches(pm, host.caseRef().meshExtras());
        const std::vector<Vec3> nc = parallel::neighbourCellCentres(pm, geo, pp);
        for (const auto& q : pp) {
            for (label k = 0; k < q.size; ++k) {
                geo.faceCentres[static_cast<std::size_t>(q.start + k)] = nc[static_cast<std::size_t>(q.ghostStart + k)];
            }
        }
    }
    return geo;
}

TetCut tetCut(const PolyMesh& mesh, const MeshGeometry& geo, const Vec3& p0, const Vec3& n, bool regularise,
              double mergeTol) {
    // Signed distances to the plane (sampledCuttingPlane's cellDistance and
    // pointDistance; boundary faces at their centres).
    IsoSurfaceValues d;
    const auto dist = [&](const Vec3& x) {
        return (static_cast<double>(x.x) - static_cast<double>(p0.x)) * static_cast<double>(n.x) +
               (static_cast<double>(x.y) - static_cast<double>(p0.y)) * static_cast<double>(n.y) +
               (static_cast<double>(x.z) - static_cast<double>(p0.z)) * static_cast<double>(n.z);
    };
    for (const Vec3& c : geo.cellCentres) d.cells.push_back(dist(c));
    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
        d.boundary.push_back(dist(geo.faceCentres[static_cast<std::size_t>(f)]));
    for (const Vec3& x : mesh.points) d.points.push_back(dist(x));
    return isoSurfacePoint(mesh, geo, d, 0.0, regularise, mergeTol);
}

namespace {}  // namespace

Sets::Sets(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    fields_ = dict.get<std::vector<std::string>>("fields");
    std::sort(fields_.begin(), fields_.end());
    fields_.erase(std::unique(fields_.begin(), fields_.end()), fields_.end());
    const std::string format = dict.get<std::string>("setFormat");
    // (sampledSets: interpolationScheme required before v2206, cellPoint by default since)
    const bool interpRequired = !io::foundationDialect() && !io::esiSince(2206);
    const std::string interp = interpRequired ? dict.get<std::string>("interpolationScheme")
                                              : dict.getOrDefault<std::string>("interpolationScheme",
                                                                               io::esiSince(2206) ? "cellPoint" : "cell");
    if (format == "vtk") {
        vtk_ = true;
    } else if (format == "csv" && !io::foundationDialect()) {
        csv_ = true;
    } else if (format != "raw") {
        io::notices().ignored(file, scope + "/setFormat",
                              "sets: setFormat " + format + " is not implemented (raw, csv and vtk are) and the sets are "
                                                            "not written");
        disabled_ = true;
    }
    // (coordSetWriter formatOptions, since v2206)
    if (!vtk_ && io::esiSince(2206)) {
        const io::Dictionary* fo = dict.findDict("formatOptions");
        const io::Dictionary* raw = fo ? fo->findDict("raw") : nullptr;
        if (raw && raw->found("buffer") && !raw->get<bool>("buffer"))
            io::refuse("functionObjects", scope +
                                              "/formatOptions/raw/buffer false: v2412's unbuffered raw sets "
                                              "output is not implemented");
    }
    if (interp == "cellPoint" || interp == "cellPointFace") {
        // cellPointFace (uniform and cloud sets): the tet of the cell centre,
        // the nearest face centre and two of its points, as OpenFOAM's
        // interpolationCellPointFace; its point values are cellPoint's.
        cellPointFace_ = interp == "cellPointFace";
        cellPointScheme_ = true;
        cellPoint_ = makeCellPoint(host, host.polyMesh());
        if (cellPoint_->coupledPoints()) {
            io::notices().approximated(file, scope + "/interpolationScheme",
                                       "sets: cellPoint point values next to coupled patches (other than translational "
                                       "cyclics) use the cells of "
                                       "this side only");
        }
    } else if (interp != "cell") {
        io::notices().approximated(file, scope + "/interpolationScheme",
                                   "sets use the value of the cell holding each sample point (interpolationScheme "
                                   "cell), not " +
                                       interp);
    }
    const io::Entry* se = dict.findEntry("sets");
    if (se && se->isDict()) {
        // OpenFOAM v2412: sets { <name> { ... } ... } as a dictionary.
        se->markUsed();
        for (const io::Entry* x : se->dict().entries()) x->markUsed();  // each set; its keys are still checked
        setsDict_ = std::make_shared<io::Dictionary>(se->dict());
    } else {
        if (!se) throw std::runtime_error(dict.path() + ": sets ( <name> { ... } ... ) expected");
        const std::string text = io::toString(se->stream());
        const auto a = text.find('('), b = text.rfind(')');
        if (a == std::string::npos || b == std::string::npos || b < a) {
            throw std::runtime_error(dict.path() + ": sets ( <name> { ... } ... ) expected");
        }
        setsDict_ =
            std::make_shared<io::Dictionary>(io::parseDictionary(text.substr(a + 1, b - a - 1), dict.path() + "/sets"));
    }
    file_ = file;
    scope_ = scope;
    // Sets that are never written (setFormat not implemented) are not built.
    if (!disabled_) buildSets();
}

void Sets::releaseMesh() {
    sets_.clear();
    cellPoint_.reset();
}

void Sets::attachMesh() {
    // OpenFOAM samples the sets again on the changed mesh.
    if (cellPointFace_) {
        // cellPointFace is built for a fixed mesh: after a topology change
        // (dynamicRefineFvMesh) the sets take the value of the cell holding
        // each sample point.
        cellPointFace_ = false;
        cellPointScheme_ = false;
        cellPoint_.reset();
        io::notices().approximated(file_, scope_ + "/interpolationScheme",
                                   "sets: cellPointFace after a mesh change uses the value of the cell holding each "
                                   "sample point");
    }
    if (cellPointScheme_) cellPoint_ = makeCellPoint(host_, host_.polyMesh());
    if (!disabled_) buildSets();
}

void Sets::buildSets() {
    Host& host = host_;
    const io::Dictionary& sets = *setsDict_;
    const std::string& file = file_;
    const std::string& scope = scope_;
    const bool firstBuild = !built_;
    built_ = true;
    const PolyMesh& mesh = host.polyMesh();
    const MeshGeometry polyGeo = cellPoint_ ? MeshGeometry{} : computeGeometry(mesh);
    const MeshGeometry& geo = cellPoint_ ? cellPoint_->geometry() : polyGeo;  // PolyMesh numbering
    const label nInt = mesh.nInternalFaces();
    std::unique_ptr<CellPointFaceSampler> faceSampler;
    for (const io::Entry* e : sets.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        Set set;
        set.name = e->keyword();
        set.type = d.get<std::string>("type");
        // OpenFOAM v2412's cellCentre set has axis xyz by default.
        set.axis = set.type == "cellCentre" ? d.getOrDefault<std::string>("axis", "xyz") : d.get<std::string>("axis");
        static const char* axes[] = {"x", "y", "z", "xyz", "distance"};
        if (std::find(std::begin(axes), std::end(axes), set.axis) == std::end(axes)) {
            throw std::runtime_error(d.path() + ": axis " + set.axis + " (x, y, z, xyz or distance)");
        }
        // Sample points with their parameter along the set (for ordering
        // across processors) and the cell whose value they take.
        struct Sample {
            double key;
            Vec3 x;
            label cell;
            int priority;     // at a processor face: the entered cell wins
            label face = -1;  // the mesh face the sample lies on (face sets)
        };
        std::vector<Sample> samples;
        if (set.type == "uniform" || set.type == "cloud") {
            std::vector<Vec3> pts;
            if (set.type == "uniform") {
                set.start = d.get<Vec3>("start");
                const Vec3 end = d.get<Vec3>("end");
                const label n = d.get<label>("nPoints");
                for (label k = 0; k < n; ++k) {
                    const scalar s = n > 1 ? static_cast<scalar>(k) / static_cast<scalar>(n - 1) : scalar(0);
                    pts.push_back(set.start + s * (end - set.start));
                }
            } else {
                pts = d.get<std::vector<Vec3>>("points");
                set.cumulative = true;
            }
            std::vector<label> cells;
            std::vector<std::pair<std::size_t, label>> leaving;  // v2412: also kept behind a processor face
            if (set.type == "uniform") {
                // A point on a face takes the cell the line enters there (as
                // OpenFOAM v1912's line sets): locate it a little further on.
                // Only a point that lies on the face (within the location
                // tolerance) does: a point 5e-11 m inside a cell next to a
                // face stays in that cell, as OpenFOAM's tracking keeps it
                // (damBreak), although the step crosses the face.
                const scalar eps = std::max(scalar(1e-9), 100 * std::numeric_limits<scalar>::epsilon());
                const Vec3 nudge = eps * (d.get<Vec3>("end") - set.start);
                std::vector<Vec3> ahead(pts), behind(pts);
                for (Vec3& x : ahead) x = x + nudge;
                for (Vec3& x : behind) x = x - nudge;
                cells = findCells(host, ahead);
                const std::vector<label> at = findCells(host, pts);
                const std::vector<label> before = findCells(host, behind);
                for (std::size_t k = 0; k < pts.size(); ++k) {
                    if (cells[k] == -2) {
                        cells[k] = at[k];
                        continue;
                    }
                    const label a = cells[k], b = before[k];
                    if (a < 0 || b < 0 || a == b) continue;
                    // The face between the cell behind and the cell ahead.
                    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                        const label o = mesh.owner[static_cast<std::size_t>(f)];
                        const label n = mesh.neighbour[static_cast<std::size_t>(f)];
                        if (!((o == a && n == b) || (o == b && n == a))) continue;
                        const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(f)];
                        const scalar dist = dot(pts[k] - geo.faceCentres[static_cast<std::size_t>(f)], Sf);
                        if (std::abs(dist) > scalar(1e-12) * mag(Sf)) cells[k] = dist > 0 ? n : o;
                        break;
                    }
                }
                // The same across a processor face: the cell behind is on
                // this processor and the cell ahead on another. A point
                // strictly inside the cell behind belongs here; a point on
                // the face takes the cell ahead, and v2412 (whose tracks
                // leave one processor and enter the next) also keeps it on
                // the processor behind (pisoCavity on 2 processors).
                if (parallel::nRanks() > 1) {
                    std::vector<int> mine(pts.size(), 0);
                    for (std::size_t k = 0; k < pts.size(); ++k) {
                        const label b = before[k];
                        if (cells[k] >= 0 || b < 0) continue;
                        for (const Patch& pp : mesh.patches) {
                            if (pp.type != "processor") continue;
                            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                                if (mesh.owner[static_cast<std::size_t>(f)] != b) continue;
                                const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(f)];
                                const Vec3 Cf = geo.faceCentres[static_cast<std::size_t>(f)];
                                if (!(dot(behind[k] - Cf, Sf) < 0 && dot(ahead[k] - Cf, Sf) > 0)) continue;
                                const scalar dist = dot(pts[k] - Cf, Sf);
                                const scalar tol = scalar(1e-12) * mag(Sf);
                                if (dist < -tol) {
                                    mine[k] = 2;
                                } else if (dist <= tol) {
                                    mine[k] = 1;
                                }
                            }
                        }
                    }
                    for (std::size_t k = 0; k < pts.size(); ++k) {
                        const scalar g = parallel::max(static_cast<scalar>(mine[k]));
                        if (g == 2) {
                            cells[k] = mine[k] == 2 ? before[k] : (cells[k] >= 0 ? label(-1) : cells[k]);
                        } else if (mine[k] == 1 && io::v2412Dialect() && !io::foundationDialect()) {
                            leaving.push_back({k, before[k]});
                        }
                    }
                }
                if (!io::v2412Dialect() && !io::foundationDialect() && pts.size() > 1) {
                    // OpenFOAM v1912 samples only the first piece of the line
                    // inside the mesh: after the line leaves it, uniformSet
                    // restarts tracking from the first boundary hit again (it
                    // never updates bPoint), so the samples where the line
                    // comes back in are lost. v2412 fixed this. TJunction:
                    // a line from the inlet leg into the upper leg.
                    const Vec3 dir = d.get<Vec3>("end") - set.start;
                    const double small = 1e-3 / static_cast<double>(pts.size() - 1);
                    std::vector<double> hits;
                    for (const Patch& pp : mesh.patches) {
                        if (pp.type == "processor" || pp.type == "processorCyclic" ||
                            pp.type.rfind("cyclic", 0) == 0)
                            continue;
                        for (label f = pp.start; f < pp.start + pp.size; ++f) {
                            double t = 0;
                            if (intersectFace(mesh, geo, f, set.start, dir, t) && t <= 1 + small) hits.push_back(t);
                        }
                    }
                    const bool startInside = findCells(host, std::vector<Vec3>{set.start})[0] != -2;
                    double tIn = 0;
                    if (!startInside) {
                        double m = 1e300;
                        for (double t : hits) m = std::min(m, t);
                        tIn = static_cast<double>(parallel::min(static_cast<scalar>(m)));
                    }
                    double m = 1e300;
                    for (double t : hits)
                        if (t > tIn + small) m = std::min(m, t);
                    const double tOut = static_cast<double>(parallel::min(static_cast<scalar>(m)));
                    for (std::size_t k = 0; k < pts.size(); ++k) {
                        const double t = static_cast<double>(k) / static_cast<double>(pts.size() - 1);
                        if (t > tOut + small) cells[k] = -1;
                    }
                }
            } else {
                cells = findCells(host, pts);
            }
            for (std::size_t k = 0; k < pts.size(); ++k) {
                if (cells[k] >= 0) samples.push_back({static_cast<double>(k), pts[k], cells[k], 1});
            }
            for (const auto& [k, c] : leaving) {
                samples.push_back({static_cast<double>(k), pts[k], c, 2});  // written before the entered side, as OpenFOAM v2412 (its distance is a little shorter)
            }
        } else if (set.type == "face" || set.type == "midPoint" || set.type == "midPointAndFace") {
            set.start = d.get<Vec3>("start");
            const Vec3 end = d.get<Vec3>("end");
            const Vec3 dir = end - set.start;
            struct Hit {
                double t;
                label face;
            };
            std::vector<Hit> hits;
            for (label f = 0; f < mesh.nFaces(); ++f) {
                double t = 0;
                if (intersectFace(mesh, geo, f, set.start, dir, t)) hits.push_back({t, f});
            }
            std::sort(hits.begin(), hits.end(),
                      [](const Hit& p, const Hit& q) { return p.t < q.t || (p.t == q.t && p.face < q.face); });
            // A line through an edge hits several faces at one t: keep one.
            // Faces up to the end point, and, when the end point is inside
            // the mesh, the face where the line leaves its cell (as OpenFOAM
            // v1912, which samples the whole cell holding the end point).
            std::vector<Hit> unique;
            // Tracking stops at the first face at (within ROOTSMALL) or past
            // the end point.
            const double tEnd = 1 - 3.1622776601683794e-8 / std::max(double(mag(dir)), 1e-300);
            for (const Hit& h : hits) {
                if (!unique.empty() && unique.back().t > tEnd) break;
                if (!unique.empty() && h.t - unique.back().t <= 1e-10) continue;
                if (h.t > 1 + 1e-12) {
                    const label f = unique.empty() ? -1 : unique.back().face;
                    const bool inside =
                        f >= 0 && (dot(dir, geo.faceAreas[static_cast<std::size_t>(f)]) > 0 ? f < nInt : true);
                    if (inside) unique.push_back(h);
                    break;
                }
                unique.push_back(h);
            }
            // A start point inside the mesh on a face of its cell (within
            // ROOTSMALL*|end - start|, any face, even one along the line)
            // is sampled too, in its cell (OpenFOAM's faceOnlySet: the
            // first tracking point, findNearFace).
            // (findCells is collective: every processor looks the point up.)
            const label start0 = findCells(host, std::vector<Vec3>{set.start})[0];
            if (unique.empty() || unique[0].t > 1e-10) {
                const label c0 = start0;
                bool near = false;
                label nearFace = -1;
                const double small = 3.1622776601683794e-8 * mag(dir);
                for (label f = 0; c0 >= 0 && f < mesh.nFaces() && !near; ++f) {
                    if (mesh.owner[static_cast<std::size_t>(f)] != c0 &&
                        (f >= nInt || mesh.neighbour[static_cast<std::size_t>(f)] != c0))
                        continue;
                    const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(f)];
                    const Vec3 Cf = geo.faceCentres[static_cast<std::size_t>(f)];
                    if (std::abs(dot(set.start - Cf, Sf)) >= small * mag(Sf)) continue;
                    double t0 = 0;
                    // In the face: a ray through the point along the normal.
                    near = intersectFace(mesh, geo, f, set.start - Sf / mag(Sf) * scalar(small), Sf / mag(Sf), t0);
                    if (near) nearFace = f;
                }
                if (near) {
                    if (set.type != "midPoint") samples.push_back({0.0, set.start, c0, 1, nearFace});
                    if (set.type != "face" && !unique.empty()) {
                        // (midPointSet: the mean of the two sample points.)
                        const double tm = 0.5 * unique[0].t;
                        const Vec3 x1 = set.start + static_cast<scalar>(unique[0].t) * dir;
                        samples.push_back({tm, scalar(0.5) * (set.start + x1), c0, 1});
                    }
                }
            }
            // Cell entered and left at each crossing.
            for (std::size_t i = 0; i < unique.size(); ++i) {
                const label f = unique[i].face;
                const bool forward = dot(dir, geo.faceAreas[static_cast<std::size_t>(f)]) > 0;
                const label own = mesh.owner[static_cast<std::size_t>(f)];
                const label nbr = f < nInt ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
                const label entered = forward ? nbr : own;
                const label left = forward ? own : nbr;
                const Vec3 x = set.start + static_cast<scalar>(unique[i].t) * dir;
                if (set.type != "midPoint") {
                    samples.push_back({unique[i].t, x, entered >= 0 ? entered : left, entered >= 0 ? 1 : 0, f});
                }
                if (set.type != "face" && entered >= 0 && i + 1 < unique.size()) {
                    const double tm = 0.5 * (unique[i].t + unique[i + 1].t);
                    const Vec3 x1 = set.start + static_cast<scalar>(unique[i + 1].t) * dir;
                    samples.push_back({tm, scalar(0.5) * (x + x1), entered, 1});
                }
            }
        } else if (set.type == "cellCentre") {
            // OpenFOAM v2412 cellCentreSet: every cell centre (inside
            // `bounds`, if given) in cell order; its distance is the global
            // cell index.
            const bool bounded = d.found("bounds");
            Vec3 lo{}, hi{};
            if (bounded) {
                // boundBox: "(minx miny minz) (maxx maxy maxz)".
                std::vector<double> v;
                for (const io::Token& t : d.lookupStream("bounds")) {
                    if (t.type == io::Token::Type::Label || t.type == io::Token::Type::Scalar)
                        v.push_back(t.number());
                    else if (!t.isPunct('(') && !t.isPunct(')'))
                        v.clear(), v.resize(7);
                }
                if (v.size() != 6) throw std::runtime_error(d.path() + ": bounds (min) (max) expected");
                lo = Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
                hi = Vec3{static_cast<scalar>(v[3]), static_cast<scalar>(v[4]), static_cast<scalar>(v[5])};
            }
            long long offset = 0;
            if (parallel::active()) {
                const std::vector<long long> n = parallel::allGather(static_cast<long long>(mesh.nCells));
                for (int p = 0; p < parallel::myRank(); ++p) offset += n[static_cast<std::size_t>(p)];
            }
            for (label c = 0; c < mesh.nCells; ++c) {
                const Vec3& x = geo.cellCentres[static_cast<std::size_t>(c)];
                if (bounded &&
                    !(x.x >= lo.x && x.y >= lo.y && x.z >= lo.z && x.x <= hi.x && x.y <= hi.y && x.z <= hi.z))
                    continue;
                samples.push_back({static_cast<double>(offset + c), x, c, 1});
            }
            set.keyDistance = true;
        } else {
            if (!firstBuild) continue;
            io::notices().ignored(
                file, scope + "/sets/" + set.name,
                "sets: set type " + set.type +
                    " is not implemented (uniform, cloud, face, midPoint, midPointAndFace, cellCentre) and is not "
                    "written");
            for (const io::Entry* x : d.entries()) x->markUsed();
            continue;
        }
        std::vector<label> sampleFaces;
        for (const Sample& s : samples) {
            sampleFaces.push_back(s.face);
            set.keys.push_back(s.key);
            set.points.push_back(s.x);
            set.cells.push_back(s.cell);
            set.priority.push_back(s.priority);
            if (cellPoint_) {
                CellPointInterpolation::Weights w = cellPoint_->weights(s.x, s.cell);
                // A sample on a face of its cell (a line's end on a wall):
                // the cell centre's barycentric weight is round-off, which
                // OpenFOAM's tet coordinates leave at 0 there.
                if (std::abs(static_cast<double>(w.w[0])) < 1e-14) w.w[0] = 0;
                set.weights.push_back(w);
            }
        }
        const bool faceType = set.type == "face" || set.type == "midPoint" || set.type == "midPointAndFace";
        const bool decomposedRun = parallel::nRanks() > 1;
        if (cellPointFace_ && !decomposedRun && (set.type == "uniform" || set.type == "cloud" || faceType)) {
            // interpolationCellPointFace::interpolate(x, cell, face): samples
            // on a face (face sets) use that face's triangles.
            if (!faceSampler) faceSampler = std::make_unique<CellPointFaceSampler>(mesh);
            for (std::size_t k = 0; k < set.points.size(); ++k)
                set.faceWeights.push_back(
                    faceSampler->weights(set.points[k], set.cells[k], faceType ? sampleFaces[k] : -1));
        } else if (cellPointFace_ && firstBuild) {
            io::notices().approximated(file, scope + "/interpolationScheme",
                                       "sets: cellPointFace on a " + set.type +
                                           (decomposedRun ? " set in a decomposed run" : " set") +
                                           " uses cellPoint interpolation (cellPointFace is implemented for "
                                           "uniform, cloud, face, midPoint and midPointAndFace sets in serial runs)");
        }
        set.deviceCells.assign(set.cells);
        sets_.push_back(std::move(set));
    }
    // OpenFOAM v1912 (sampledSets::read) lists the sets once, and writes
    // nothing per sample.
    // v2412 (sampledSets::read): "Sampled set:" with each set's writer.
    if (!sets_.empty() && io::esiSince(2206)) {  // (since v2206)
        host.log() << "Sampled set:\n";
        for (const auto& s : sets_) host.log() << "    " << s.name << " -> " << (vtk_ ? "vtk" : "raw") << "\n";
        host.log() << "\n";
    } else if (!sets_.empty()) {
        host.log() << "Reading set description:\n";
        for (const auto& s : sets_) host.log() << "    " << s.name << "\n";
        host.log() << "\n";
    }
}

void Sets::write() {
    if (disabled_) return;
    std::vector<const fv::volScalarField*> sf;
    std::vector<const fv::volVectorField*> vf;
    std::vector<std::string> sNames, vNames, tNames;
    // Symmetric tensors (turbulenceProperties:R read by postProcess, or
    // published by turbulenceFields): cell and boundary values, six
    // components (xx xy xz yy yz zz) per value.
    std::vector<std::vector<double>> tCellsAll, tBoundaryAll;
    for (const auto& f : fields_) {
        if (const fv::volScalarField* s = scalarField(f)) {
            sf.push_back(s);
            sNames.push_back(f);
        } else if (const fv::volVectorField* v = vectorField(f)) {
            vf.push_back(v);
            vNames.push_back(f);
        } else if (const auto ht = host_.functionObjectSymmTensors.find(f);
                   ht != host_.functionObjectSymmTensors.end() && ht->second.internal && ht->second.boundary) {
            tNames.push_back(f);
            tCellsAll.push_back(*ht->second.internal);
            tBoundaryAll.push_back(*ht->second.boundary);
        } else if (const fv::VolField<SymmTensor>* t = host_.context().registry().symmTensorField(f)) {
            const auto flat = [](const std::vector<SymmTensor>& x) {
                std::vector<double> o;
                o.reserve(6 * x.size());
                for (const SymmTensor& v : x)
                    for (const scalar c : {v.xx, v.xy, v.xz, v.yy, v.yz, v.zz}) o.push_back(c);
                return o;
            };
            tNames.push_back(f);
            tCellsAll.push_back(flat(t->internalToHost()));
            tBoundaryAll.push_back(flat(t->boundaryToHost()));
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "sets: field " + f + " not found");
        }
    }
    // OpenFOAM (v1912 and v2412) writes nothing, not even the time directory, when none of the
    // fields exist (a kOmegaSST field list in a kEpsilon setup).
    if (sf.empty() && vf.empty() && tNames.empty()) return;
    const int P = host_.caseRef().control().writePrecision;
    // OpenFOAM: postProcessing/<name>/<region>/<time> for another region.
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.regionName() /
                         host_.timeName();
    if (parallel::master()) fs::create_directories(dir);
    // cellPoint: host copies of the cell and point values.
    std::vector<std::vector<scalar>> sCells, sPoints;
    std::vector<std::vector<Vec3>> vCells, vPoints;
    if (cellPoint_) {
        for (const auto* f : sf) {
            sCells.push_back(f->internalToHost());
            sPoints.push_back(cellPoint_->pointValues(sCells.back(), f->boundaryToHost()));
        }
        for (const auto* f : vf) {
            vCells.push_back(f->internalToHost());
            vPoints.push_back(cellPoint_->pointValues(vCells.back(), f->boundaryToHost()));
        }
    }
    // Per tensor field: cell values, and point values for cellPoint (the
    // constraint patches transform them, as OpenFOAM's do).
    std::vector<std::vector<SymmTensor>> tCells, tPoints, tBoundary;
    for (std::size_t j = 0; j < tNames.size(); ++j) {
        const auto unflat = [](const std::vector<double>& x) {
            std::vector<SymmTensor> o(x.size() / 6);
            for (std::size_t i = 0; i < o.size(); ++i) {
                const double* c = x.data() + 6 * i;
                o[i] = SymmTensor(static_cast<scalar>(c[0]), static_cast<scalar>(c[1]), static_cast<scalar>(c[2]),
                                  static_cast<scalar>(c[3]), static_cast<scalar>(c[4]), static_cast<scalar>(c[5]));
            }
            return o;
        };
        tCells.push_back(unflat(tCellsAll[j]));
        tBoundary.push_back(unflat(tBoundaryAll[j]));
        if (cellPoint_) tPoints.push_back(cellPoint_->pointValues(tCells.back(), unflat(tBoundaryAll[j])));
    }
    // cellPointFace: face values by linear interpolation (surfaceInterpolation
    // weights), the boundary value on boundary faces, the cell value on
    // faces of empty patches.
    std::vector<std::vector<scalar>> sFaces;
    std::vector<std::vector<Vec3>> vFaces;
    std::vector<std::vector<SymmTensor>> tFaces;
    if (cellPointFace_ && cellPoint_) {
        const PolyMesh& pm = host_.polyMesh();
        const MeshGeometry& g = cellPoint_->geometry();
        const label nInt = pm.nInternalFaces();
        std::vector<double> lambda(static_cast<std::size_t>(nInt));
        for (label f = 0; f < nInt; ++f) {
            const std::size_t fs = static_cast<std::size_t>(f);
            const Vec3& Sf = g.faceAreas[fs];
            const Vec3& Cf = g.faceCentres[fs];
            const double so =
                std::abs(static_cast<double>(dot(Sf, Cf - g.cellCentres[static_cast<std::size_t>(pm.owner[fs])])));
            const double sn =
                std::abs(static_cast<double>(dot(Sf, g.cellCentres[static_cast<std::size_t>(pm.neighbour[fs])] - Cf)));
            lambda[fs] = sn / (so + sn);
        }
        auto faces = [&](const auto& field, const auto& cells) {
            using T = std::decay_t<decltype(cells[0])>;
            std::vector<T> out(static_cast<std::size_t>(pm.nFaces()), T{});
            for (label f = 0; f < nInt; ++f) {
                const std::size_t fs = static_cast<std::size_t>(f);
                const auto w = static_cast<scalar>(lambda[fs]);
                out[fs] = w * cells[static_cast<std::size_t>(pm.owner[fs])] +
                          (scalar(1) - w) * cells[static_cast<std::size_t>(pm.neighbour[fs])];
            }
            const auto bnd = field.boundaryToHost();
            for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
                const Patch& pp = pm.patches[pi];
                const label b0 = field.patchField(static_cast<label>(pi)).boundaryStart();
                for (label k = 0; k < pp.size; ++k) {
                    const label f = pp.start + k;
                    out[static_cast<std::size_t>(f)] =
                        pp.type == "empty" ? cells[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])]
                                           : bnd[static_cast<std::size_t>(b0 + k)];
                }
            }
            return out;
        };
        for (std::size_t j = 0; j < sf.size(); ++j) sFaces.push_back(faces(*sf[j], sCells[j]));
        for (std::size_t j = 0; j < vf.size(); ++j) vFaces.push_back(faces(*vf[j], vCells[j]));
        for (std::size_t j = 0; j < tNames.size(); ++j) {
            const auto& cells = tCells[j];
            std::vector<SymmTensor> out(static_cast<std::size_t>(pm.nFaces()));
            for (label f = 0; f < nInt; ++f) {
                const std::size_t fs = static_cast<std::size_t>(f);
                const auto w = static_cast<scalar>(lambda[fs]);
                out[fs] = w * cells[static_cast<std::size_t>(pm.owner[fs])] +
                          (scalar(1) - w) * cells[static_cast<std::size_t>(pm.neighbour[fs])];
            }
            for (const Patch& pp : pm.patches)
                for (label k = 0; k < pp.size; ++k) {
                    const std::size_t f = static_cast<std::size_t>(pp.start + k);
                    out[f] = pp.type == "empty" ? cells[static_cast<std::size_t>(pm.owner[f])]
                                                : tBoundary[j][f - static_cast<std::size_t>(nInt)];
                }
            tFaces.push_back(std::move(out));
        }
    }
    auto cpfValue = [](const CellPointFaceWeights& q, label cell, const auto& cells, const auto& points,
                       const auto& faces) {
        using T = std::decay_t<decltype(cells[0])>;
        const T fv = faces[static_cast<std::size_t>(q.face)];
        if (q.mode == 2) return fv;
        T v = static_cast<scalar>(q.phi[0]) * points[static_cast<std::size_t>(q.p[0])] +
              static_cast<scalar>(q.phi[1]) * points[static_cast<std::size_t>(q.p[1])] +
              static_cast<scalar>(q.phi[2]) * fv;
        if (q.mode == 0) v = v + static_cast<scalar>(q.phi[3]) * cells[static_cast<std::size_t>(cell)];
        return v;
    };
    const std::size_t tFirst = 5 + sf.size() + 3 * vf.size();
    struct Ensemble {
        std::vector<double> sum, mn, mx;
        long long size = 0;
    };
    const bool v2412Results = io::esiSince(2206);  // (the coordSetWriter rewrite of v2206)
    std::vector<Ensemble> ensemble(sf.size() + vf.size() + tNames.size());
    for (const Set& set : sets_) {
        // Row per sample: key, priority, x, y, z, scalars..., vectors...,
        // symmetric tensors...
        const std::size_t width = tFirst + 6 * tNames.size();
        const label n = static_cast<label>(set.cells.size());
        std::vector<double> rows(static_cast<std::size_t>(n) * width, 0.0);
        for (label k = 0; k < n; ++k) {
            double* r = rows.data() + static_cast<std::size_t>(k) * width;
            r[0] = set.keys[static_cast<std::size_t>(k)];
            r[1] = set.priority[static_cast<std::size_t>(k)];
            r[2] = set.points[static_cast<std::size_t>(k)].x;
            r[3] = set.points[static_cast<std::size_t>(k)].y;
            r[4] = set.points[static_cast<std::size_t>(k)].z;
        }
        if (n > 0 && cellPoint_ && !set.faceWeights.empty()) {
            for (label k = 0; k < n; ++k) {
                const CellPointFaceWeights& q = set.faceWeights[static_cast<std::size_t>(k)];
                const label c = set.cells[static_cast<std::size_t>(k)];
                double* r = rows.data() + static_cast<std::size_t>(k) * width + 5;
                for (std::size_t j = 0; j < sf.size(); ++j) r[j] = cpfValue(q, c, sCells[j], sPoints[j], sFaces[j]);
                for (std::size_t j = 0; j < vf.size(); ++j) {
                    const Vec3 v = cpfValue(q, c, vCells[j], vPoints[j], vFaces[j]);
                    r[sf.size() + 3 * j] = v.x;
                    r[sf.size() + 3 * j + 1] = v.y;
                    r[sf.size() + 3 * j + 2] = v.z;
                }
                for (std::size_t j = 0; j < tNames.size(); ++j) {
                    const SymmTensor v = cpfValue(q, c, tCells[j], tPoints[j], tFaces[j]);
                    for (int cc = 0; cc < 6; ++cc) r[tFirst - 5 + 6 * j + static_cast<std::size_t>(cc)] = v[cc];
                }
            }
        } else if (n > 0 && cellPoint_) {
            for (std::size_t j = 0; j < sf.size(); ++j) {
                for (label k = 0; k < n; ++k) {
                    rows[static_cast<std::size_t>(k) * width + 5 + j] = CellPointInterpolation::interpolate(
                        set.weights[static_cast<std::size_t>(k)], sCells[j], sPoints[j]);
                }
            }
            for (std::size_t j = 0; j < vf.size(); ++j) {
                for (label k = 0; k < n; ++k) {
                    const Vec3 v = CellPointInterpolation::interpolate(set.weights[static_cast<std::size_t>(k)],
                                                                       vCells[j], vPoints[j]);
                    double* r = rows.data() + static_cast<std::size_t>(k) * width + 5 + sf.size() + 3 * j;
                    r[0] = v.x;
                    r[1] = v.y;
                    r[2] = v.z;
                }
            }
            for (std::size_t j = 0; j < tNames.size(); ++j) {
                for (label k = 0; k < n; ++k) {
                    const SymmTensor v = CellPointInterpolation::interpolate(set.weights[static_cast<std::size_t>(k)],
                                                                             tCells[j], tPoints[j]);
                    double* r = rows.data() + static_cast<std::size_t>(k) * width + tFirst + 6 * j;
                    for (int c = 0; c < 6; ++c) r[c] = v[c];
                }
            }
        } else if (n > 0) {
            for (std::size_t j = 0; j < sf.size(); ++j) {
                Array<scalar> out(n);
                gatherValues(n, set.deviceCells.data(), sf[j]->internal().data(), out.data());
                const auto h = out.toHost();
                for (label k = 0; k < n; ++k)
                    rows[static_cast<std::size_t>(k) * width + 5 + j] = h[static_cast<std::size_t>(k)];
            }
            for (std::size_t j = 0; j < vf.size(); ++j) {
                Array<Vec3> out(n);
                gatherValues(n, set.deviceCells.data(), vf[j]->internal().data(), out.data());
                const auto h = out.toHost();
                for (label k = 0; k < n; ++k) {
                    double* r = rows.data() + static_cast<std::size_t>(k) * width + 5 + sf.size() + 3 * j;
                    r[0] = h[static_cast<std::size_t>(k)].x;
                    r[1] = h[static_cast<std::size_t>(k)].y;
                    r[2] = h[static_cast<std::size_t>(k)].z;
                }
            }
            for (std::size_t j = 0; j < tNames.size(); ++j) {
                for (label k = 0; k < n; ++k) {
                    const SymmTensor& v = tCells[j][static_cast<std::size_t>(set.cells[static_cast<std::size_t>(k)])];
                    double* r = rows.data() + static_cast<std::size_t>(k) * width + tFirst + 6 * j;
                    for (int c = 0; c < 6; ++c) r[c] = v[c];
                }
            }
        }
        // All processors' samples, in order along the set.
        if (parallel::nRanks() > 1) {
            const std::vector<long long> counts = parallel::allGather(static_cast<long long>(n));
            long long total = 0, offset = 0;
            for (int p = 0; p < parallel::nRanks(); ++p) {
                if (p < parallel::myRank()) offset += counts[static_cast<std::size_t>(p)];
                total += counts[static_cast<std::size_t>(p)];
            }
            std::vector<scalar> all(static_cast<std::size_t>(total) * width, scalar(0));
            for (std::size_t i = 0; i < rows.size(); ++i) {
                all[static_cast<std::size_t>(offset) * width + i] = static_cast<scalar>(rows[i]);
            }
            parallel::sum(all.data(), static_cast<int>(all.size()));
            rows.assign(all.begin(), all.end());
        }
        const std::size_t m = rows.size() / width;
        std::vector<std::size_t> order(m);
        for (std::size_t i = 0; i < m; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t p, std::size_t q) {
            const double kp = rows[p * width], kq = rows[q * width];
            if (kp != kq) return kp < kq;
            return rows[p * width + 1] > rows[q * width + 1];
        });
        // v2412 keeps both processors' samples at a processor face (the
        // track that leaves one processor and the one that enters the next,
        // entering first); v1912 keeps one.
        const bool keepBoth = v2412Results && parallel::nRanks() > 1;
        std::vector<std::size_t> keep;
        for (std::size_t i : order) {
            if (!keepBoth && !keep.empty() && std::abs(rows[i * width] - rows[keep.back() * width]) <= 1e-10)
                continue;
            keep.push_back(i);
        }
        // v2412 (sampledSets::performAction): min/max/average/size of each
        // field's samples as results, per set ("average(<set>,<field>)")
        // and over all sets ("average(<field>)").
        if (v2412Results) {
            const auto stats = [&](std::size_t col, int nc, std::vector<double>& sum, std::vector<double>& mn,
                                   std::vector<double>& mx) {
                for (std::size_t i : keep)
                    for (int c = 0; c < nc; ++c) {
                        const double x = rows[i * width + col + static_cast<std::size_t>(c)];
                        sum[c] += x;
                        mn[c] = std::min(mn[c], x);
                        mx[c] = std::max(mx[c], x);
                    }
            };
            const auto field = [&](const std::string& f, std::size_t col, int nc, std::size_t slot) {
                std::vector<double> sum(nc, 0.0), mn(nc, std::numeric_limits<double>::max()),
                    mx(nc, std::numeric_limits<double>::lowest());
                stats(col, nc, sum, mn, mx);
                Ensemble& e = ensemble[slot];
                if (e.sum.empty()) {
                    e.sum.assign(nc, 0.0);
                    e.mn.assign(nc, std::numeric_limits<double>::max());
                    e.mx.assign(nc, std::numeric_limits<double>::lowest());
                }
                for (int c = 0; c < nc; ++c) {
                    e.sum[c] += sum[c];
                    e.mn[c] = std::min(e.mn[c], mn[c]);
                    e.mx[c] = std::max(e.mx[c], mx[c]);
                }
                e.size += static_cast<long long>(keep.size());
                std::vector<double> avg = sum;
                if (!keep.empty())
                    for (double& x : avg) x /= static_cast<double>(keep.size());
                const std::string arg = "(" + set.name + "," + f + ")";
                namedResults_["average" + arg] = avg;
                namedResults_["min" + arg] = mn;
                namedResults_["max" + arg] = mx;
                namedResults_["size" + arg] = {static_cast<double>(keep.size())};
            };
            for (std::size_t j = 0; j < sf.size(); ++j) field(sNames[j], 5 + j, 1, j);
            for (std::size_t j = 0; j < vf.size(); ++j) field(vNames[j], 5 + sf.size() + 3 * j, 3, sf.size() + j);
            for (std::size_t j = 0; j < tNames.size(); ++j)
                field(tNames[j], tFirst + 6 * j, 6, sf.size() + vf.size() + j);
        }
        if (!parallel::master()) continue;
        // Axis coordinate(s).
        std::vector<std::vector<double>> coords;
        double run = 0;
        Vec3 prev{};
        for (std::size_t j = 0; j < keep.size(); ++j) {
            const double* r = rows.data() + keep[j] * width;
            const Vec3 x(static_cast<scalar>(r[2]), static_cast<scalar>(r[3]), static_cast<scalar>(r[4]));
            std::vector<double> c;
            if (set.axis == "x") {
                c.push_back(r[2]);
            } else if (set.axis == "y") {
                c.push_back(r[3]);
            } else if (set.axis == "z") {
                c.push_back(r[4]);
            } else if (set.axis == "xyz") {
                c.insert(c.end(), r + 2, r + 5);
            } else if (set.keyDistance) {
                c.push_back(r[0]);
            } else if (set.cumulative) {
                if (j > 0) run += mag(x - prev);
                c.push_back(run);
            } else {
                c.push_back(std::sqrt((r[2] - set.start.x) * (r[2] - set.start.x) +
                                      (r[3] - set.start.y) * (r[3] - set.start.y) +
                                      (r[4] - set.start.z) * (r[4] - set.start.z)));
            }
            prev = x;
            coords.push_back(c);
        }
        // csv: a header of the axis and value column names (v1912 ends each
        // axis name with a comma; v2412 joins all with commas), then the
        // rows comma-separated.
        const char* sep = csv_ ? "," : " \t";
        auto axisNames = [&]() {
            std::vector<std::string> a;
            if (set.axis == "xyz")
                a = {"x", "y", "z"};
            else
                a = {set.axis};
            return a;
        };
        auto writeFile = [&](const std::string& fileName, std::size_t first, std::size_t count,
                             const std::vector<std::string>& header = {}) {
            std::ofstream os(dir / fileName);
            if (csv_) {
                std::vector<std::string> h = axisNames();
                h.insert(h.end(), header.begin(), header.end());
                for (std::size_t c = 0; c < h.size(); ++c) os << (c > 0 ? "," : "") << h[c];
                os << "\n";
            }
            for (std::size_t j = 0; j < keep.size(); ++j) {
                const double* r = rows.data() + keep[j] * width;
                std::vector<double> cols = coords[j];
                for (std::size_t c = 0; c < count; ++c) cols.push_back(r[first + c]);
                for (std::size_t c = 0; c < cols.size(); ++c) {
                    os << fmtG(cols[c], P) << (c + 1 < cols.size() ? sep : "\n");
                }
            }
        };
        const std::string ext = csv_ ? ".csv" : ".xy";
        auto componentNames = [](const std::vector<std::string>& names) {
            std::vector<std::string> r;
            for (const auto& n : names)
                for (int c = 0; c < 3; ++c) r.push_back(n + "_" + std::to_string(c));
            return r;
        };
        if (vtk_) {
            // Legacy VTK, one file per field type as the raw files: the
            // sample points (through single precision, as OpenFOAM v1912's
            // writer) and the values.
            auto writeVtk = [&](const std::vector<std::string>& names, std::size_t first, std::size_t nc) {
                std::string fn = set.name;
                for (const auto& f : names) fn += "_" + f;
                const fs::path path = dir / (fn + ".vtk");
                std::ofstream os(path);
                os << "# vtk DataFile Version 2.0\n"
                   << set.name << "\nASCII\nDATASET POLYDATA\nPOINTS " << keep.size() << " double\n";
                for (std::size_t j = 0; j < keep.size(); ++j) {
                    const double* r = rows.data() + keep[j] * width;
                    os << fmtG(static_cast<float>(r[2]), P) << " " << fmtG(static_cast<float>(r[3]), P) << " "
                       << fmtG(static_cast<float>(r[4]), P) << "\n";
                }
                os << "POINT_DATA " << keep.size() << "\n FIELD attributes " << names.size() << "\n";
                for (std::size_t i = 0; i < names.size(); ++i) {
                    os << names[i] << " " << nc << " " << keep.size() << " float\n";
                    for (std::size_t j = 0; j < keep.size(); ++j) {
                        const double* r = rows.data() + keep[j] * width + first + nc * i;
                        if (j > 0) os << " ";
                        for (std::size_t c = 0; c < nc; ++c) os << (c > 0 ? " \t" : "") << fmtG(r[c], P);
                    }
                    os << "\n";
                }
            };
            if (!sNames.empty()) writeVtk(sNames, 5, 1);
            if (!vNames.empty()) writeVtk(vNames, 5 + sNames.size(), 3);
            if (!tNames.empty()) writeVtk(tNames, tFirst, 6);
            continue;
        }
        if (v2412Results) {
            // v2412's raw writer buffers every field of the set and writes
            // them in one file: scalars first, then vectors.
            std::string fn = set.name;
            for (const auto& s : sNames) fn += "_" + s;
            for (const auto& v : vNames) fn += "_" + v;
            for (const auto& t : tNames) fn += "_" + t;
            std::vector<std::string> header = sNames, vc = componentNames(vNames);
            header.insert(header.end(), vc.begin(), vc.end());
            for (const auto& t : tNames)
                for (int c = 0; c < 6; ++c) header.push_back(t + "_" + std::to_string(c));
            if (!sNames.empty() || !vNames.empty() || !tNames.empty())
                writeFile(fn + ext, 5, sNames.size() + 3 * vNames.size() + 6 * tNames.size(), header);
            continue;
        }
        if (!sNames.empty()) {
            std::string fn = set.name;
            for (const auto& s : sNames) fn += "_" + s;
            writeFile(fn + ext, 5, sNames.size(), sNames);
        }
        if (!vNames.empty()) {
            std::string fn = set.name;
            for (const auto& v : vNames) fn += "_" + v;
            writeFile(fn + ext, 5 + sNames.size(), 3 * vNames.size(), componentNames(vNames));
        }
        if (!tNames.empty()) {
            std::string fn = set.name;
            for (const auto& t : tNames) fn += "_" + t;
            std::vector<std::string> header;
            for (const auto& t : tNames)
                for (int c = 0; c < 6; ++c) header.push_back(t + "_" + std::to_string(c));
            writeFile(fn + ext, tFirst, 6 * tNames.size(), header);
        }
    }
    if (v2412Results && !sets_.empty()) {
        for (std::size_t j = 0; j < ensemble.size(); ++j) {
            const Ensemble& e = ensemble[j];
            const std::string arg = "(" +
                                    (j < sf.size()               ? sNames[j]
                                     : j < sf.size() + vf.size() ? vNames[j - sf.size()]
                                                                 : tNames[j - sf.size() - vf.size()]) +
                                    ")";
            std::vector<double> avg = e.sum;
            if (e.size > 0)
                for (double& x : avg) x /= static_cast<double>(e.size);
            namedResults_["average" + arg] = avg;
            namedResults_["min" + arg] = e.mn;
            namedResults_["max" + arg] = e.mx;
            namedResults_["size" + arg] = {static_cast<double>(e.size)};
        }
    }
}

// ============================================================== interfaceHeight

InterfaceHeight::InterfaceHeight(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    alphaName_ = dict.getOrDefault<std::string>("alpha", "alpha");
    liquid_ = dict.getOrDefault<bool>("liquid", true);
    locations_ = dict.get<std::vector<Vec3>>("locations");
    const std::string scheme = dict.getOrDefault<std::string>("interpolationScheme", "cellPoint");
    if (scheme != "cell" && scheme != "cellPoint")
        io::refuse("functionObjects", "interfaceHeight: interpolationScheme " + scheme +
                                          " (cell and cellPoint are "
                                          "implemented)");
    cellPointScheme_ = scheme == "cellPoint";
    // OpenFOAM's interfaceHeight::read reads only its own entries.
    for (const char* k : {"writePrecision", "writeToFile", "useUserTime", "updateHeader"})
        if (const io::Entry* e = dict.findEntry(k)) e->markUsed();
    const Vec3 dir = dict.found("direction") ? dict.get<Vec3>("direction") : Vec3{0, 0, 0};
    if (mag(dir) > 0) {
        gHat_ = dir / mag(dir);
    } else {
        const io::Case& c = host.caseRef();
        const std::string gFile = c.constantDir() + "/g";
        io::ParseOptions po;
        po.caseDir = c.dir();
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gFile, po);
        io::notices().watch(gd, gFile, {{"dimensions", io::UnreadLevel::silent}});
        const Vec3 g = gd.get<Vec3>("value");
        gHat_ = g / mag(g);
    }
    const PolyMesh& mesh = host.polyMesh();
    // Decomposed runs: each processor samples the part of the line in its
    // own cells (processor faces end and start its segments), and the
    // heights are reduced as OpenFOAM does (max of the height above the
    // boundary, sums of the integrals). Point values add the contributions
    // across processor patches.
    if (cellPointScheme_) {
        if (parallel::nRanks() > 1) {
            cellPoint_ = std::make_unique<CellPointInterpolation>(
                mesh, parallel::processorPatches(mesh, host.caseRef().meshExtras()));
            if (cellPoint_->coupledPoints())
                io::refuse("functionObjects",
                           "interfaceHeight: cellPoint values across coupled patches other than "
                           "processor and translational cyclic patches in decomposed runs");
        } else {
            cellPoint_ = makeCellPoint(host, mesh);
        }
        geo_ = cellPoint_->geometry();
    } else {
        geo_ = computeGeometry(mesh);
    }
    // mesh.bounds().mag(): the diagonal of the points' bounding box (of
    // every processor's points in a decomposed run).
    scalar box[6] = {std::numeric_limits<scalar>::max(),    std::numeric_limits<scalar>::max(),
                     std::numeric_limits<scalar>::max(),    std::numeric_limits<scalar>::lowest(),
                     std::numeric_limits<scalar>::lowest(), std::numeric_limits<scalar>::lowest()};
    for (const Vec3& x : mesh.points) {
        box[0] = std::min(box[0], x.x);
        box[1] = std::min(box[1], x.y);
        box[2] = std::min(box[2], x.z);
        box[3] = std::max(box[3], x.x);
        box[4] = std::max(box[4], x.y);
        box[5] = std::max(box[5], x.z);
    }
    if (parallel::nRanks() > 1) {
        for (int k = 0; k < 3; ++k) box[k] = -box[k];
        parallel::max(box, 6);
        for (int k = 0; k < 3; ++k) box[k] = -box[k];
    }
    boundsMag_ = box[3] < box[0] ? scalar(0) : mag(Vec3{box[3], box[4], box[5]} - Vec3{box[0], box[1], box[2]});

    // The headers (writeFileHeader), written when the object is made.
    for (const char* fn : {"height", "position"}) {
        const bool height = fn[0] == 'h';
        DatFile& f = file(fn);
        // (its own writePrecision is not read: the controlDict's)
        f.setPrecision(host.caseRef().control().writePrecision);
        const std::size_t W = static_cast<std::size_t>(f.width()) + 1;  // valueWidth(1)
        auto pad = [](std::string t, std::size_t w) { return t.size() >= w ? t : t + std::string(w - t.size(), ' '); };
        for (std::size_t i = 0; i < locations_.size(); ++i)
            f.headerValue("Location " + std::to_string(i), f.fmt(locations_[i]));
        if (height) {
            f.headerValue("hB", "Interface height above the boundary");
            f.headerValue("hL", "Interface height above the location");
        } else {
            f.headerValue("p", "Interface position");
        }
        std::ostream& os = f.os();
        os << "# " << pad("Location", static_cast<std::size_t>(f.width()) - 2);
        for (std::size_t i = 0; i < locations_.size(); ++i) {
            os << pad(std::to_string(i), W) << pad(" ", W);
            if (!height) os << pad(" ", W) << "  ";
        }
        f.endRow();
        os << "# " << pad("Time", static_cast<std::size_t>(f.width()) - 2);
        for (std::size_t i = 0; i < locations_.size(); ++i) {
            if (height)
                os << pad("hB", W) << pad("hL", W);
            else
                os << pad("p", W) << pad(" ", W) << pad(" ", W) << "  ";
        }
        f.endRow();
    }
}

// midPointAndFaceSet from start to end: the faces the line crosses (the
// cell it enters, or leaves at an exit face) with the mid point of each
// cell between two crossings; a new segment after each exit.
std::vector<InterfaceHeight::Sample> InterfaceHeight::lineSamples(const Vec3& start, const Vec3& end) const {
    const PolyMesh& mesh = host_.polyMesh();
    const label nInt = mesh.nInternalFaces();
    const Vec3 dir = end - start;
    struct Hit {
        double t;
        label face;
    };
    std::vector<Hit> hits;
    for (label f = 0; f < mesh.nFaces(); ++f) {
        double t = 0;
        if (intersectFace(mesh, geo_, f, start, dir, t) && t <= 1 + 1e-12) hits.push_back({t, f});
    }
    std::sort(hits.begin(), hits.end(),
              [](const Hit& p, const Hit& q) { return p.t < q.t || (p.t == q.t && p.face < q.face); });
    std::vector<Hit> unique;
    for (const Hit& h : hits) {
        if (!unique.empty() && h.t - unique.back().t <= 1e-10) continue;
        unique.push_back(h);
    }
    std::vector<Sample> out;
    label segment = 0;
    for (std::size_t i = 0; i < unique.size(); ++i) {
        const label f = unique[i].face;
        const bool forward = dot(dir, geo_.faceAreas[static_cast<std::size_t>(f)]) > 0;
        const label own = mesh.owner[static_cast<std::size_t>(f)];
        const label nbr = f < nInt ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
        const label entered = forward ? nbr : own;
        const label left = forward ? own : nbr;
        if (entered < 0 && left < 0) continue;
        const Vec3 x = start + static_cast<scalar>(unique[i].t) * dir;
        out.push_back({x, entered >= 0 ? entered : left, segment});
        if (entered >= 0 && i + 1 < unique.size()) {
            const Vec3 x1 = start + static_cast<scalar>(unique[i + 1].t) * dir;
            out.push_back({scalar(0.5) * (x + x1), entered, segment});
        } else if (entered < 0) {
            ++segment;
        }
    }
    return out;
}

void InterfaceHeight::write() {
    const fv::volScalarField* alpha = scalarField(alphaName_);
    if (!alpha) throw std::runtime_error("interfaceHeight " + name_ + ": field " + alphaName_ + " not found");
    const std::vector<scalar> cells = alpha->internalToHost();
    std::vector<scalar> points;
    if (cellPoint_) points = cellPoint_->pointValues(cells, alpha->boundaryToHost());
    auto value = [&](const Sample& s) -> double {
        if (!cellPoint_) return cells[static_cast<std::size_t>(s.cell)];
        return CellPointInterpolation::interpolate(cellPoint_->weights(s.x, s.cell), cells, points);
    };
    DatFile& hf = file("height");
    DatFile& pf = file("position");
    const std::size_t W = static_cast<std::size_t>(hf.width()) + 1;
    auto pad = [](std::string t, std::size_t w) { return t.size() >= w ? t : t + std::string(w - t.size(), ' '); };
    hf.os() << host_.timeName() << '\t';
    pf.os() << host_.timeName() << '\t';
    for (const Vec3& loc : locations_) {
        const std::vector<Sample> set = lineSamples(loc + gHat_ * boundsMag_, loc - gHat_ * boundsMag_);
        double hLB = set.empty() ? -1e300 : -static_cast<double>(dot(gHat_, loc - set[0].x));
        double sumLength = 0, sumLengthAlpha = 0;
        for (std::size_t i = 0; i + 1 < set.size(); ++i) {
            if (set[i].segment != set[i + 1].segment) continue;
            const double a0 = value(set[i]), a1 = value(set[i + 1]);
            const double l = -static_cast<double>(dot(gHat_, set[i + 1].x - set[i].x));
            sumLength += l;
            sumLengthAlpha += l * (a0 + a1) / 2;
        }
        if (parallel::nRanks() > 1) {
            scalar h = static_cast<scalar>(std::max(hLB, -1e30));
            hLB = static_cast<double>(parallel::max(h));
            scalar sums[2] = {static_cast<scalar>(sumLength), static_cast<scalar>(sumLengthAlpha)};
            parallel::sum(sums, 2);
            sumLength = static_cast<double>(sums[0]);
            sumLengthAlpha = static_cast<double>(sums[1]);
        }
        const double hIB = liquid_ ? sumLengthAlpha : sumLength - sumLengthAlpha;
        const double hIL = hIB - hLB;
        const Vec3 p = loc - gHat_ * static_cast<scalar>(hIL);
        hf.os() << pad(hf.fmt(hIB), W) << pad(hf.fmt(hIL), W);
        pf.os() << '(' << pad(pf.fmt(p.x), W) << pad(pf.fmt(p.y), W) << pad(pf.fmt(p.z), W - 1) << ") ";
    }
    hf.endRow();
    pf.endRow();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== surfaces

Surfaces::Surfaces(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    fields_ = dict.get<std::vector<std::string>>("fields");
    topFormat_ = dict.get<std::string>("surfaceFormat");
    foundation_ = io::foundationDialect();
    if (foundation_) writeEmpty_ = dict.getOrDefault<bool>("writeEmpty", false);
    if (const io::Dictionary* fo = dict.findDict("formatOptions")) {
        // Read per surface (readFormat); options of other formats are unused.
        const auto markAll = [](const io::Dictionary& x, const auto& self) -> void {
            for (const io::Entry* y : x.entries()) {
                y->markUsed();
                if (y->isDict()) self(y->dict(), self);
            }
        };
        markAll(*fo, markAll);
    }
    // Face values are the patch values; point values (interpolate true) are
    // cellPoint's (ESI, v1912 too: interpolationScheme cellPoint by default;
    // OpenFOAM 13 requires the entry).
    const std::string scheme =
        dict.getOrDefault<std::string>("interpolationScheme", !io::foundationDialect() ? "cellPoint" : "cell");
    // Surfaces are cut at construction and again at writes after the mesh
    // moved, so sampling at execute times changes nothing; fields made by other function objects are never
    // removed (they are recomputed when those run).
    dict.findEntry("sampleOnExecute");
    dict.findEntry("verbose");  // log detail only
    dict.findEntry("removeFieldsOnExecute");
    // surfaces is a list ( <name> { ... } ... ) or, as in the v1912
    // tutorials, a dictionary { <name> { ... } ... }.
    const io::Entry* se = dict.findEntry("surfaces");
    const auto expected = [&] {
        return std::runtime_error(dict.path() + ": surfaces ( <name> { ... } ... ) or { <name> { ... } ... } expected");
    };
    if (!se) throw expected();
    io::Dictionary parsed;
    if (!se->isDict()) {
        const std::string text = io::toString(se->stream());
        const auto a = text.find('('), b = text.rfind(')');
        if (a == std::string::npos || b == std::string::npos || b < a) throw expected();
        parsed = io::parseDictionary(text.substr(a + 1, b - a - 1), dict.path() + "/surfaces");
    }
    surfacesDict_ = se->isDict() ? se->dict() : parsed;
    scheme_ = scheme;
    build();
}

// The writer of one surface (sampledSurfaces::newWriter): its own
// surfaceFormat, else the function object's; the options are the
// formatOptions sub-dictionaries of that format, the function object's then
// the surface's merged (v2412: their `default` sub-dictionaries first).
Surfaces::Format Surfaces::readFormat(const io::Dictionary& d, const std::string& key) const {
    const std::string file = dict_.sourceName();
    const bool own = d.found("surfaceFormat");
    const std::string format = own ? d.get<std::string>("surfaceFormat") : topFormat_;
    const std::string where = own ? key + "/surfaceFormat" : "functions/" + name_ + "/surfaceFormat";
    io::Dictionary opts;
    const io::Dictionary* levels[2] = {dict_.findDict("formatOptions"), d.findDict("formatOptions")};
    if (levels[1]) {
        for (const io::Entry* y : levels[1]->entries()) y->markUsed();
    }
    const auto mergeLevel = [&](const std::string& sub) {
        for (const io::Dictionary* fo : levels)
            if (fo)
                if (const io::Dictionary* x = fo->findDict(sub)) opts.merge(*x, io::Dictionary::MergeMode::Overwrite);
    };
    if (io::esiSince(2212)) mergeLevel("default");  // (fileFormats::getFormatOptions, since v2212)
    mergeLevel(format);
    for (const io::Entry* y : opts.entries()) y->markUsed();
    Format f;
    const auto parallelNote = [&](const char* what) {
        // v2412+ merge the processors' points as VelaCFD does.
        if (parallel::nRanks() > 1 && !(io::esiVersion() >= 2412 && !io::foundationDialect())) {
            io::notices().approximated(file, where,
                                       std::string("surfaces: ") + what +
                                           " files of parallel runs hold each processor's part in turn, with the "
                                           "points on processor boundaries repeated");
        }
    };
    if (io::esiSince(2206)) {  // (surfaceWriter scale/transform, since v2206)
        opts.readIfPresent("scale", f.scale);
        if (const io::Dictionary* t = opts.findDict("transform")) {
            Vec3 e1, e2, e3;
            fv::options_detail::readCoordinateSystem(*t, f.origin, e1, e2, e3);
            t->readIfPresent("rotationCentre", f.centre);
            // The local axes are the columns.
            const Vec3 cols[3] = {e1, e2, e3};
            for (int i = 0; i < 3; ++i) {
                f.R[3 * 0 + i] = static_cast<double>(cols[i].x);
                f.R[3 * 1 + i] = static_cast<double>(cols[i].y);
                f.R[3 * 2 + i] = static_cast<double>(cols[i].z);
            }
            constexpr double rootVSmall = 1e-150;
            for (int i = 0; i < 9; ++i)
                if (std::abs(f.R[i] - (i % 4 == 0 ? 1.0 : 0.0)) > rootVSmall) f.rotate = true;
            f.translate = static_cast<double>(dot(f.origin, f.origin)) > rootVSmall;
        }
    }
    // (v2412 also selects its vtk writer as "vtp", which reads its
    // formatOptions from the vtp sub-dictionary.)
    if (format == "vtk" || (format == "vtp" && io::esiSince(2006))) {
        f.kind = Format::Vtk;
        const std::string fmt = opts.getOrDefault<std::string>("format", "binary");
        if (fmt != "ascii" && fmt != "binary")
            throw std::runtime_error(where + ": vtk format " + fmt + " (ascii or binary)");
        f.vtpAscii = fmt == "ascii";
        if (opts.getOrDefault<bool>("legacy", false)) {
            io::notices().approximated(file, where + "/formatOptions/vtk/legacy",
                                       "surfaces: vtk surfaces are written as XML (.vtp), not legacy .vtk");
        }
        // OpenFOAM 13's legacy .vtk merges the processors' points, as VelaCFD.
        if (!io::foundationDialect()) parallelNote("vtk");
    } else if (format == "boundaryData") {
        // v1912 boundaryDataSurfaceWriter: <surface>/points (face centres,
        // or the surface points with interpolate) and <surface>/<time>/<field>,
        // the input of timeVaryingMappedFixedValue.
        f.kind = Format::BoundaryData;
        parallelNote("boundaryData");
    } else if (format == "ensight") {
        // v1912 ensightSurfaceWriter: EnSight Gold, collated by default
        // (<surface>/<surface>.case, data/<index>/geometry and fields).
        f.kind = Format::Ensight;
        // v2412's writer is binary by default (v1912: ascii).
        const std::string fmt = opts.getOrDefault<std::string>("format", io::esiSince(2312) ? "binary" : "ascii");  // (since v2312)
        if (fmt != "ascii" && fmt != "binary") {
            throw std::runtime_error(where + ": ensight format " + fmt + " (ascii or binary)");
        }
        f.ensightBinary = fmt == "binary";
        f.ensightCollate = opts.getOrDefault<bool>("collateTimes", true);
        parallelNote("ensight");
    } else if (format == "none") {
        // Sampled (and kept for other function objects with store true),
        // never written.
        f.kind = Format::None;
    } else if (format != "raw") {
        io::notices().ignored(file, where,
                              "surfaces: surfaceFormat " + format +
                                  " is not implemented (raw, vtk, ensight and boundaryData are) and the surface "
                                  "is not written");
        f.kind = Format::Unknown;
    }
    return f;
}

// cellPointWeight::findTriangle on boundary face `face` (mesh face index):
// the first of the face's triangles (polyMeshTetDecomposition::
// faceTetIndices from the tet base point) holding x's barycentric
// coordinates within SMALL, else the triangle nearest to x; the weights are
// x's barycentric coordinates in it (the cell centre gets none).
void Surfaces::faceTriangleWeights(label face, const Vec3& x, label tri[3], double w[3]) {
    const PolyMesh& mesh = host_.polyMesh();
    if (triGeo_.faceAreas.empty() || triGeoTime_ != host_.time()) {
        triGeo_ = computeGeometry(mesh);
        triGeoTime_ = host_.time();
    }
    const MeshGeometry& geo = triGeo_;
    if (tetBasePtIs_.empty()) tetBasePtIs_ = lagrangian::TrackMesh(mesh, geo).tetBasePtIs();
    const label* f = mesh.face(face);
    const label nv = mesh.faceSize(face);
    label base = tetBasePtIs_[static_cast<std::size_t>(face)];
    if (base < 0) base = 0;
    const auto corner = [&](label t, label out[3]) {
        const label a = (t + base) % nv;
        out[0] = f[base];
        out[1] = f[a];
        out[2] = f[(a + 1) % nv];
    };
    const auto P = [&](label i) {
        const Vec3& p = mesh.points[static_cast<std::size_t>(i)];
        return std::array<double, 3>{static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z)};
    };
    using D3 = std::array<double, 3>;
    const auto sub = [](const D3& a, const D3& b) { return D3{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; };
    const auto dot = [](const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    const D3 X{static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)};
    constexpr double kSmallD = 1e-15;
    constexpr double kRootVSmall = 1e-150;
    // triangle::pointToBarycentric (1/3 each on a degenerate triangle).
    const auto bary = [&](const D3& a, const D3& b, const D3& c, double out[3]) {
        const D3 v0 = sub(b, a), v1 = sub(c, a), v2 = sub(X, a);
        const double d00 = dot(v0, v0), d01 = dot(v0, v1), d11 = dot(v1, v1), d20 = dot(v2, v0), d21 = dot(v2, v1);
        const double denom = d00 * d11 - d01 * d01;
        if (std::abs(denom) < kSmallD) {
            out[0] = out[1] = out[2] = 1.0 / 3.0;
            return denom;
        }
        out[1] = (d11 * d20 - d01 * d21) / denom;
        out[2] = (d00 * d21 - d01 * d20) / denom;
        out[0] = 1.0 - out[1] - out[2];
        return denom;
    };
    const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(face)];
    const double faceAreaSqr =
        static_cast<double>(Sf.x) * Sf.x + static_cast<double>(Sf.y) * Sf.y + static_cast<double>(Sf.z) * Sf.z;
    for (label t = 1; t < nv - 1; ++t) {
        label c[3];
        corner(t, c);
        double b[3];
        const double det = bary(P(c[0]), P(c[1]), P(c[2]), b);
        if (0.25 * std::abs(det) / faceAreaSqr > kSmallD && b[0] + kSmallD > 0 && b[1] + kSmallD > 0 &&
            b[0] + b[1] < 1 + kSmallD) {
            for (int i = 0; i < 3; ++i) {
                tri[i] = c[i];
                w[i] = b[i];
            }
            return;
        }
    }
    // triangle::nearestPointClassify: the distance to the nearest point.
    const auto nearest = [&](const D3& a, const D3& b, const D3& c) {
        const auto dist = [&](const D3& p) { return std::sqrt(dot(sub(p, X), sub(p, X))); };
        const auto lerp = [](const D3& p, const D3& e, double s) {
            return D3{p[0] + s * e[0], p[1] + s * e[1], p[2] + s * e[2]};
        };
        const D3 ab = sub(b, a), ac = sub(c, a), ap = sub(X, a);
        const double d1 = dot(ab, ap), d2 = dot(ac, ap);
        if (d1 <= 0.0 && d2 <= 0.0) return dist(a);
        const D3 bp = sub(X, b);
        const double d3 = dot(ab, bp), d4 = dot(ac, bp);
        if (d3 >= 0.0 && d4 <= d3) return dist(b);
        const double vc = d1 * d4 - d3 * d2;
        if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
            if ((d1 - d3) < kRootVSmall) return dist(a);
            return dist(lerp(a, ab, d1 / (d1 - d3)));
        }
        const D3 cp = sub(X, c);
        const double d5 = dot(ab, cp), d6 = dot(ac, cp);
        if (d6 >= 0.0 && d5 <= d6) return dist(c);
        const double vb = d5 * d2 - d1 * d6;
        if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
            if ((d2 - d6) < kRootVSmall) return dist(a);
            return dist(lerp(a, ac, d2 / (d2 - d6)));
        }
        const double va = d3 * d6 - d5 * d4;
        if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
            if (((d4 - d3) + (d5 - d6)) < kRootVSmall) return dist(b);
            return dist(lerp(b, sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
        }
        if ((va + vb + vc) < kRootVSmall) {
            return dist(D3{(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0});
        }
        const double denom = 1.0 / (va + vb + vc);
        const D3 q{a[0] + ab[0] * vb * denom + ac[0] * vc * denom, a[1] + ab[1] * vb * denom + ac[1] * vc * denom,
                   a[2] + ab[2] * vb * denom + ac[2] * vc * denom};
        return dist(q);
    };
    double best = 1e300;
    label bestT = 1;
    for (label t = 1; t < nv - 1; ++t) {
        label c[3];
        corner(t, c);
        const double dd = nearest(P(c[0]), P(c[1]), P(c[2]));
        if (dd < best) {
            best = dd;
            bestT = t;
        }
    }
    label c[3];
    corner(bestT, c);
    double b[3];
    bary(P(c[0]), P(c[1]), P(c[2]), b);
    for (int i = 0; i < 3; ++i) {
        tri[i] = c[i];
        w[i] = b[i];
    }
}

// Cuts the surfaces on the current mesh (again after the mesh moved: v1912
// sampledSurfaces::movePoints expires them, and they are cut anew at the
// next write).
void Surfaces::build() {
    Host& host = host_;
    const io::Dictionary& surfaces = surfacesDict_;
    const std::string& scheme = scheme_;
    const std::string file = dict_.sourceName();
    const std::string scope = "functions/" + name_;
    surfaces_.clear();
    cellPoint_.reset();
    ++builds_;
    const fv::FvContext& ctx = host.context();
    const MeshGeometry& geo = ctx.mesh().hostGeometry();
    // `store` (default from the function object's own `store`) keeps a
    // surface on the registry for other function objects; `surfMeshStore`
    // is v1912's deprecated form. Neither changes what is written.
    dict_.findEntry("store");
    for (const io::Entry* e : surfaces.entries()) {
        if (!e->isDict()) continue;
        e->markUsed();
        const io::Dictionary& d = e->dict();
        // v1912 drops a surface with `enabled false`: not sampled, not
        // written, not counted.
        if (!d.getOrDefault<bool>("enabled", true)) {
            const auto markAll = [](const io::Dictionary& x, const auto& self) -> void {
                for (const io::Entry* y : x.entries()) {
                    y->markUsed();
                    if (y->isDict()) self(y->dict(), self);
                }
            };
            markAll(d, markAll);
            continue;
        }
        d.findEntry("surfMeshStore");
        std::string type = d.get<std::string>("type");
        // (OpenFOAM 13/14 read the old name cuttingPlane as cutPlane.)
        if (io::foundationDialect() && type == "cuttingPlane") type = "cutPlane";
        if (type == "cutPlane") {
            // OpenFOAM 13 sampledCutPlane: the cut polygons of each cell
            // (of the cell zone `zone`), cell values on them, or with
            // interpolate the cellPoint values at the polygons' points
            // (each point in the cell of the last polygon using it).
            const std::string key = scope + "/surfaces/" + e->keyword();
            // OpenFOAM 13 plane(dict): planeEquation, embeddedPoints or
            // pointAndNormal, read from <planeType>Dict if present.
            // (OpenFOAM 14: planeType defaults to pointAndNormal.)
            const std::string planeType = io::foundationDialect()
                                              ? d.getOrDefault<std::string>("planeType", "pointAndNormal")
                                              : d.get<std::string>("planeType");
            const io::Dictionary& pd = d.findDict(planeType + "Dict") ? d.subDict(planeType + "Dict") : d;
            double nv[3], pt[3];
            const auto readVec = [&](std::initializer_list<const char*> keys, double* out) {
                for (const char* k : keys)
                    if (pd.found(k)) {
                        const Vec3 v = pd.get<Vec3>(k);
                        out[0] = v.x;
                        out[1] = v.y;
                        out[2] = v.z;
                        return;
                    }
                throw std::runtime_error(key + ": keyword " + *keys.begin() + " not found");
            };
            if (planeType == "pointAndNormal") {
                readVec({"point", "basePoint"}, pt);
                readVec({"normal", "normalVector"}, nv);
                const double m = std::sqrt(nv[0] * nv[0] + nv[1] * nv[1] + nv[2] * nv[2]);
                for (double& c : nv) c /= m;
            } else if (planeType == "embeddedPoints") {
                double p1[3], p2[3], p3[3];
                readVec({"point1"}, p1);
                readVec({"point2"}, p2);
                readVec({"point3"}, p3);
                const double a1[3] = {p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]};
                const double a2[3] = {p2[0] - p3[0], p2[1] - p3[1], p2[2] - p3[2]};
                nv[0] = a1[1] * a2[2] - a1[2] * a2[1];
                nv[1] = a1[2] * a2[0] - a1[0] * a2[2];
                nv[2] = a1[0] * a2[1] - a1[1] * a2[0];
                const double m = std::sqrt(nv[0] * nv[0] + nv[1] * nv[1] + nv[2] * nv[2]);
                for (double& c : nv) c = m > 0 ? c / m : 0.0;  // normalised(): 0 for a zero vector
                for (int k = 0; k < 3; ++k) pt[k] = (p1[k] + p2[k] + p3[k]) / 3;
            } else if (planeType == "planeEquation") {
                const double a = pd.get<double>("a"), b = pd.get<double>("b"), c = pd.get<double>("c"),
                             dd = pd.get<double>("d");
                nv[0] = a;
                nv[1] = b;
                nv[2] = c;
                const double m = std::sqrt(a * a + b * b + c * c);
                if (m > 0)
                    for (double& x : nv) x /= m;
                if (!(m > std::abs(dd) * 1e-300)) throw std::runtime_error(key + ": plane is too far from the origin");
                for (int k = 0; k < 3; ++k) pt[k] = -dd / m * nv[k];
            } else {
                throw std::runtime_error(key + ": invalid plane type " + planeType +
                                         " (planeEquation, embeddedPoints and pointAndNormal)");
            }
            if (nv[0] == 0 && nv[1] == 0 && nv[2] == 0)
                throw std::runtime_error(key + ": plane normal has zero length");
            const PolyMesh& mesh = host.polyMesh();
            std::vector<double> alpha(mesh.points.size());
            for (std::size_t k = 0; k < alpha.size(); ++k) {
                const Vec3& x = mesh.points[k];
                alpha[k] =
                    (double(x.x) - pt[0]) * nv[0] + (double(x.y) - pt[1]) * nv[1] + (double(x.z) - pt[2]) * nv[2];
            }
            const std::vector<label>* zone = nullptr;
            if (d.found("zone")) {
                const std::string zn = d.get<std::string>("zone");
                for (const auto& z : host.caseRef().meshExtras().cellZones)
                    if (z.name == zn) zone = &z.labels;
                if (!zone) throw std::runtime_error(key + ": cell zone " + zn + " not found");
            }
            const bool interpolate = d.getOrDefault<bool>("interpolate", false);
            if (interpolate && scheme != "cellPoint")
                io::refuse("functionObjects",
                           key + ": cutPlane with interpolationScheme " + scheme + " (cellPoint is supported)");
            CutPlane13 cut = cutPlane13(mesh, alpha, zone);
            Surface s;
            s.name = e->keyword();
            s.type = type;
            s.onCells = true;
            if (interpolate) {
                if (!cellPoint_) cellPoint_ = makeCellPoint(host, mesh);
                s.interpolate = true;
            }
            setCut13(s, std::move(cut), cellPoint_.get());
            surfaces_.push_back(std::move(s));
            continue;
        }
        if (type == "plane" || type == "cuttingPlane") {
            const std::string key = scope + "/surfaces/" + e->keyword();
            // OpenFOAM v2412: without planeType, point and normal are read
            // from pointAndNormalDict if present, else from the surface's
            // dictionary.
            const bool typed = d.found("planeType");
            const std::string planeType = typed ? d.get<std::string>("planeType") : "pointAndNormal";
            if (planeType != "pointAndNormal") {
                io::notices().ignored(file, key + "/planeType",
                                      "surfaces: planeType " + planeType +
                                          " is not implemented (pointAndNormal is) and the surface is not written");
                for (const io::Entry* x : d.entries()) x->markUsed();
                continue;
            }
            const io::Dictionary& pn = typed || d.findDict("pointAndNormalDict") ? d.subDict("pointAndNormalDict") : d;
            Vec3 normal = planeNormal(pn);
            normal = normal / mag(normal);
            Vec3 point = planePoint(pn);
            if (io::esiSince(2206)) {  // (sampledCuttingPlane::definePlane, since v2206)
                // v2412 sampledCuttingPlane::definePlane: the plane is given
                // in a cartesian `coordinateSystem` (or `transform`).
                const io::Dictionary* cs = d.findDict("coordinateSystem");
                if (!cs) cs = d.findDict("transform");
                if (cs) {
                    Vec3 o, e1, e2, e3;
                    fv::options_detail::readCoordinateSystem(*cs, o, e1, e2, e3);
                    const auto g = [&](const Vec3& v) {
                        return Vec3(e1.x * v.x + e2.x * v.y + e3.x * v.z, e1.y * v.x + e2.y * v.y + e3.y * v.z,
                                    e1.z * v.x + e2.z * v.y + e3.z * v.z);
                    };
                    point = g(point) + o;
                    normal = g(normal);
                    normal = normal / mag(normal);
                }
            }
            d.findEntry("source");  // later OpenFOAM versions' cut source; v1912 does not read it
            Surface s;
            s.name = e->keyword();
            s.onCells = true;
            if (type == "cuttingPlane" && io::esiSince(2012)) {  // (isoSurfaceParams, since v2012)
                // v2412 sampledCuttingPlane: isoMethod (or isoAlgorithm)
                // topo by default, regularise diagcell.
                std::string method = "topo";
                for (const char* k : {"isoMethod", "isoAlgorithm"})
                    if (d.found(k)) method = d.get<std::string>(k);
                if (method == "topo" || method == "default") {
                    buildTopoCuttingPlane(s, d, point, normal, file, key);
                    surfaces_.push_back(std::move(s));
                    continue;
                }
                if (method != "point") {
                    io::notices().approximated(
                        file, key + "/isoMethod",
                        "surfaces: cuttingPlane isoMethod " + method + " is cut with the point algorithm");
                }
            }
            if (type == "cuttingPlane") {
                // v1912 sampledCuttingPlane: isoSurface (point algorithm) of
                // the signed distance, regularised by default.
                if (io::esiSince(2012)) {
                    // OpenFOAM v2412 (since v2012) cuts with isoMethod topo by default (one
                    // polygon per cell, merged points).
                    const std::string method = d.getOrDefault<std::string>("isoMethod", "topo");
                    if (method != "point") {
                        io::notices().approximated(file, key + "/isoMethod",
                                                   "surfaces: cuttingPlane isoMethod " + method +
                                                       " (the OpenFOAM v2412 default) is written with the point "
                                                       "algorithm of v1912");
                    }
                }
                const bool regularise = readRegularise(d);
                const TetCut cut = tetCut(host.polyMesh(), cutGeometry(host), point, normal, regularise,
                                          d.getOrDefault<double>("mergeTol", 1e-6));
                std::vector<label> cells = cut.cells;
                s.faces.assign(cells);
                s.geomPoints = cut.points;
                for (const auto& t : cut.triangles) {
                    s.conn.insert(s.conn.end(), t.begin(), t.end());
                    s.offsets.push_back(static_cast<label>(s.conn.size()));
                }
                for (const auto& t : cut.triangles) {
                    s.centres.push_back((cut.points[static_cast<std::size_t>(t[0])] +
                                         cut.points[static_cast<std::size_t>(t[1])] +
                                         cut.points[static_cast<std::size_t>(t[2])]) /
                                        scalar(3));
                }
                if (d.getOrDefault<bool>("interpolate", false)) {
                    s.interpolate = true;
                    s.edgePoints = cut.edges;
                    s.cutPoints = cut.points;
                    s.cutSourceStart = cut.sourceStart;
                    s.cutSources = cut.sources;
                    if (scheme != "cellPoint") {
                        io::notices().approximated(
                            file, scope + "/interpolationScheme",
                            "surfaces: point values are interpolated with cellPoint, not " + scheme);
                    }
                    if (!cellPoint_) cellPoint_ = makeCellPoint(host, host.polyMesh());
                }
                if (regularise && parallel::nRanks() > 1) {
                    io::notices().approximated(file, key + "/regularise",
                                               "surfaces: cuttingPlane regularisation does not snap points on "
                                               "processor boundaries, nor across them");
                }
                for (const char* k : {"bounds", "zone", "zones", "triangulate"}) {
                    io::notices().ignored(d, k, "surfaces: cuttingPlane uses the whole mesh, untrimmed");
                }
                if (parallel::nRanks() > 1 && s.interpolate) {
                    io::notices().approximated(file, key,
                                               "surfaces: cuttingPlane with interpolate true in parallel runs "
                                               "writes the cut points on processor boundaries once per processor "
                                               "(OpenFOAM merges them)");
                }
                if (d.getOrDefault<bool>("store", dict_.getOrDefault<bool>("store", false))) {
                    Host::StoredSurface st;
                    st.cells = cut.cells;
                    for (const auto& t : cut.triangles) {
                        const Vec3 a = cut.points[static_cast<std::size_t>(t[0])],
                                   b = cut.points[static_cast<std::size_t>(t[1])],
                                   c = cut.points[static_cast<std::size_t>(t[2])];
                        Vec3 Sf = cross(b - a, c - a) * scalar(0.5);
                        if (dot(Sf, normal) < 0) Sf = -Sf;
                        st.Sf.push_back(Sf);
                    }
                    st.nFaces = parallel::sum(static_cast<long long>(st.cells.size()));
                    host.functionObjectSurfaces[name_ + "." + s.name] = std::move(st);
                }
                surfaces_.push_back(std::move(s));
                continue;
            }
            std::vector<label> cells;
            std::vector<CutEdgePoint> edgePoints;
            std::vector<Vec3> cutPoints;
            std::map<std::pair<label, label>, label> ids;
            planeCutPoints(host.polyMesh(), point, normal, edgePoints, cutPoints, &ids);
            planeCut(host.polyMesh(), point, normal, cells, s.centres, &ids, &s.conn, &s.offsets);
            if (const io::Entry* be = d.findEntry("bounds")) {
                // Only the cells whose centre is in the box (OpenFOAM v1912
                // cuttingPlane cell selection).
                std::vector<double> v;
                const std::string text = io::toString(be->stream());
                const char* c = text.c_str();
                while (*c) {
                    char* end = nullptr;
                    const double x = std::strtod(c, &end);
                    if (end != c) {
                        v.push_back(x);
                        c = end;
                    } else {
                        ++c;
                    }
                }
                if (v.size() != 6)
                    throw std::runtime_error(d.path() + ": bounds (xmin ymin zmin) (xmax ymax zmax) expected");
                const auto sc = [&](std::size_t i) { return static_cast<scalar>(v[i]); };
                const Vec3 lo{sc(0), sc(1), sc(2)}, hi{sc(3), sc(4), sc(5)};
                const auto inside = [&](const Vec3& x) {
                    return x.x >= lo.x && x.x <= hi.x && x.y >= lo.y && x.y <= hi.y && x.z >= lo.z && x.z <= hi.z;
                };
                std::vector<label> keepCells, conn, offsets;
                std::vector<Vec3> centres;
                std::vector<label> newId(cutPoints.size(), -1);
                std::vector<Vec3> keptPoints;
                std::vector<CutEdgePoint> keptEdges;
                label start = 0;
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    const label end = s.offsets[k];
                    if (inside(geo.cellCentres[static_cast<std::size_t>(cells[k])])) {
                        keepCells.push_back(cells[k]);
                        centres.push_back(s.centres[k]);
                        for (label q = start; q < end; ++q) {
                            const auto id = static_cast<std::size_t>(s.conn[static_cast<std::size_t>(q)]);
                            if (newId[id] < 0) {
                                newId[id] = static_cast<label>(keptPoints.size());
                                keptPoints.push_back(cutPoints[id]);
                                if (id < edgePoints.size()) keptEdges.push_back(edgePoints[id]);
                            }
                            conn.push_back(newId[id]);
                        }
                        offsets.push_back(static_cast<label>(conn.size()));
                    }
                    start = end;
                }
                cells = std::move(keepCells);
                s.centres = std::move(centres);
                s.conn = std::move(conn);
                s.offsets = std::move(offsets);
                cutPoints = std::move(keptPoints);
                edgePoints = std::move(keptEdges);
            }
            if (d.getOrDefault<bool>("store", dict_.getOrDefault<bool>("store", false))) {
                Host::StoredSurface st;
                st.cells = cells;
                long long nTri = 0;
                const bool tri = d.getOrDefault<bool>("triangulate", true);
                label start = 0;
                for (std::size_t k = 0; k < cells.size(); ++k) {
                    const label end = s.offsets[k];
                    Vec3 avg{};
                    for (label q = start; q < end; ++q)
                        avg = avg + cutPoints[static_cast<std::size_t>(s.conn[static_cast<std::size_t>(q)])];
                    avg = avg / static_cast<scalar>(end - start);
                    Vec3 Sf{};
                    for (label q = start; q < end; ++q) {
                        const label q1 = q + 1 < end ? q + 1 : start;
                        Sf = Sf +
                             cross(cutPoints[static_cast<std::size_t>(s.conn[static_cast<std::size_t>(q)])] - avg,
                                   cutPoints[static_cast<std::size_t>(s.conn[static_cast<std::size_t>(q1)])] - avg) *
                                 scalar(0.5);
                    }
                    if (dot(Sf, normal) < 0) Sf = -Sf;
                    st.Sf.push_back(Sf);
                    nTri += tri ? end - start - 2 : 1;
                    start = end;
                }
                st.nFaces = parallel::sum(nTri);
                host.functionObjectSurfaces[name_ + "." + s.name] = std::move(st);
            }
            s.faces.assign(cells);
            s.geomPoints = cutPoints;
            const Format fmt = readFormat(d, key);
            if (fmt.kind != Format::None && fmt.polyData() && d.getOrDefault<bool>("triangulate", true)) {
                io::notices().approximated(file, key + "/triangulate",
                                           "surfaces: vtk and ensight files hold the cut polygons whole (as "
                                           "triangulate false)");
            }
            const bool triangulate = d.getOrDefault<bool>("triangulate", true);
            if (fmt.kind != Format::None && triangulate && fmt.kind != Format::Vtk &&
                !d.getOrDefault<bool>("interpolate", false)) {
                // (Point data is the same either way.)
                io::notices().approximated(file, key + "/triangulate",
                                           "surfaces: the cut polygons are written whole (as triangulate false)");
            }
            if (d.getOrDefault<bool>("interpolate", false)) {
                s.interpolate = true;
                s.edgePoints = std::move(edgePoints);
                s.cutPoints = std::move(cutPoints);
                if (!cellPoint_) cellPoint_ = makeCellPoint(host, host.polyMesh());
                if (scheme != "cellPoint") {
                    io::notices().approximated(file, scope + "/interpolationScheme",
                                               "surfaces: point values are interpolated with cellPoint, not " + scheme);
                }
            }
            surfaces_.push_back(std::move(s));
            continue;
        }
        if (type == "sampledTriSurfaceMesh" || type == "triSurfaceMesh" || type == "meshedSurface" ||
            type == "sampledMeshedSurface") {
            // v2412 renamed it meshedSurface (sampledMeshedSurface) and
            // added maxDistance/defaultValue and boundary patches.
            if (d.found("patches")) io::refuse("functionObjects", d.path() + "/patches: " + type + " patches");
            if (!io::esiSince(2012))  // (sampledMeshedSurface, since v2012)
                for (const char* k : {"maxDistance", "defaultValue"})
                    if (d.found(k)) io::refuse("functionObjects", d.path() + "/" + k + ": " + type + " " + k);
            d.findEntry("keepIds");  // face ids kept or not: the sampled values are the same
            buildTriSurface(e->keyword(), d);
            continue;
        }
        if (type == "distanceSurface") {
            buildDistanceSurface(e->keyword(), d);
            continue;
        }
        if (type == "isoSurfaceCell") {
            // sampledIsoSurfaceCell (v1912 and v2412): the cell algorithm cut
            // anew at every write from the iso field's cell values and its
            // volPointInterpolation point values; cell values only.
            const std::string key = scope + "/surfaces/" + e->keyword();
            const auto skip = [&](const std::string& what, const std::string& why) {
                io::notices().ignored(file, key + (what.empty() ? "" : "/" + what),
                                      "surfaces: isoSurfaceCell " + why + " and the surface is not written");
                for (const io::Entry* x : d.entries()) x->markUsed();
            };
            bool coupled = parallel::nRanks() > 1;
            for (const auto& p : host.polyMesh().patches)
                coupled = coupled || p.type.find("cyclic") != std::string::npos || p.type == "processor";
            if (coupled) {
                skip("", "on decomposed meshes or meshes with coupled patches is not implemented");
                continue;
            }
            if (d.getOrDefault<bool>("interpolate", false)) {
                skip("interpolate", "interpolate true (point values) is not implemented");
                continue;
            }
            const char* trim = nullptr;
            for (const char* k : {"bounds", "zone", "zones", "exposedPatchName"})
                if (!trim && d.findEntry(k)) trim = k;
            if (trim) {
                skip(trim, std::string(trim) + " is not implemented");
                continue;
            }
            Surface s;
            s.name = e->keyword();
            s.onCells = true;
            s.iso = true;
            s.isoCell = true;
            s.isoField = d.get<std::string>("isoField");
            s.isoValue = d.get<double>("isoValue");
            s.isoMergeTol = d.getOrDefault<double>("mergeTol", 1e-6);
            s.isoRegularise = readRegularise(d);
            if (!cellPoint_) cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
            surfaces_.push_back(std::move(s));
            continue;
        }
        if (type == "isoSurface" && io::foundationDialect()) {
            // OpenFOAM 13 sampledSurfaces::isoSurface: cutPolyIsoSurface of
            // the volPointInterpolation of isoField at every write, as
            // cutPlane; cellPoint values at the points with interpolate.
            const std::string key = scope + "/surfaces/" + e->keyword();
            Surface s;
            s.name = e->keyword();
            s.type = type;
            s.onCells = true;
            s.iso = true;
            s.iso13 = true;
            s.isoField = d.get<std::string>("isoField");
            if (d.found("isoValues")) {
                for (double x : d.get<std::vector<double>>("isoValues")) s.isoValues13.push_back(x);
                if (s.isoValues13.size() != 1)
                    io::refuse("functionObjects", key + ": isoSurface with " + std::to_string(s.isoValues13.size()) +
                                                      " isoValues (one value is supported)");
            } else {
                s.isoValues13.push_back(d.get<double>("isoValue"));
            }
            if (d.found("zone")) s.isoZone13 = d.get<std::string>("zone");
            s.interpolate = d.getOrDefault<bool>("interpolate", false);
            if (s.interpolate && scheme != "cellPoint")
                io::refuse("functionObjects",
                           key + ": isoSurface with interpolationScheme " + scheme + " (cellPoint is supported)");
            if (!cellPoint_) cellPoint_ = makeCellPoint(host, host.polyMesh());
            surfaces_.push_back(std::move(s));
            continue;
        }
        if ((type == "isoSurface" || type == "isoSurfaceTopo") && io::esiSince(2012)) {
            std::string method = type == "isoSurfaceTopo" ? "topo" : "default";
            for (const char* k : {"isoMethod", "isoAlgorithm"})
                if (type == "isoSurface" && d.found(k)) method = d.get<std::string>(k);
            if (method == "topo" || method == "default") {
                const std::string key = scope + "/surfaces/" + e->keyword();
                // (The cut's point values come from volPointInterpolation:
                // coupled patches whose points it does not couple here, and
                // cyclicACMI faces, which the cut ignores, are refused. A
                // decomposed run cuts each processor's cells, as v2412.)
                if (!cellPoint_)
                    cellPoint_ = parallel::nRanks() > 1
                                     ? std::make_unique<CellPointInterpolation>(
                                           host.polyMesh(),
                                           parallel::processorPatches(host.polyMesh(), host.caseRef().meshExtras()))
                                     : std::make_unique<CellPointInterpolation>(host.polyMesh());
                for (const Patch& pp : host.polyMesh().patches)
                    if (pp.type == "cyclicACMI" || (cellPoint_->coupledPoints() && pp.type != "processor"))
                        io::refuse("functionObjects",
                                   d.path() + ": v2412 isoSurface (topo) on a mesh with " + pp.type + " patches");
                for (const char* k : {"zone", "zones"})
                    if (d.found(k))
                        io::refuse("functionObjects", d.path() + "/" + k + ": v2412 isoSurface (topo) on cellZones");
                if (d.getOrDefault<bool>("average", false))
                    io::refuse("functionObjects", d.path() + "/average: v2412 isoSurface average true");
                if (d.getOrDefault<bool>("triangulate", false))
                    io::refuse("functionObjects", d.path() + "/triangulate: v2412 isoSurface triangulate true");
                d.getOrDefault<bool>("simpleSubMesh", false);
                d.findEntry("mergeTol");
                d.findEntry("exposedPatchName");
                Surface s;
                s.name = e->keyword();
                s.onCells = true;
                s.iso = true;
                s.isoTopo = true;
                s.interpolate = d.getOrDefault<bool>("interpolate", false);
                s.isoField = d.get<std::string>("isoField");
                if (d.found("isoValues")) {
                    s.isoValues = d.get<std::vector<double>>("isoValues");
                    std::sort(s.isoValues.begin(), s.isoValues.end());
                    s.isoValues.erase(std::unique(s.isoValues.begin(), s.isoValues.end()), s.isoValues.end());
                } else {
                    s.isoValues = {d.get<double>("isoValue")};
                }
                s.topoFilter = static_cast<int>(
                    topoFilter(d.found("regularise") ? d.get<std::string>("regularise") : std::string(),
                               d.found("regularise"), TopoFilter::diagcell));
                s.topoSnap = d.getOrDefault<bool>("snap", true);
                if (parallel::nRanks() > 1 && s.topoFilter == static_cast<int>(TopoFilter::clean))
                    io::refuse("functionObjects",
                               d.path() + ": v2412 isoSurface (topo) regularise clean in a decomposed run");
                if (const io::Entry* be = d.findEntry("bounds")) {
                    std::vector<double> v;
                    const std::string text = io::toString(be->stream());
                    const char* c = text.c_str();
                    while (*c) {
                        char* end = nullptr;
                        const double x = std::strtod(c, &end);
                        if (end != c) {
                            v.push_back(x);
                            c = end;
                        } else {
                            ++c;
                        }
                    }
                    if (v.size() != 6)
                        throw std::runtime_error(d.path() + ": bounds (xmin ymin zmin) (xmax ymax zmax) expected");
                    const MeshGeometry geo = cutGeometry(host);
                    s.topoBlocked.assign(static_cast<std::size_t>(host.polyMesh().nCells), 0);
                    for (label k = 0; k < host.polyMesh().nCells; ++k) {
                        const Vec3& x = geo.cellCentres[static_cast<std::size_t>(k)];
                        if (!(x.x >= v[0] && x.y >= v[1] && x.z >= v[2] && x.x <= v[3] && x.y <= v[4] && x.z <= v[5]))
                            s.topoBlocked[static_cast<std::size_t>(k)] = 1;
                    }
                }
                if (s.interpolate && scheme != "cellPoint") {
                    io::notices().approximated(file, key + "/interpolationScheme",
                                               "surfaces: point values are interpolated with cellPoint, not " + scheme);
                }
                if (!cellPoint_) cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
                surfaces_.push_back(std::move(s));
                continue;
            }
            if (method != "point") {
                io::notices().approximated(
                    file, scope + "/surfaces/" + e->keyword() + "/isoMethod",
                    "surfaces: isoSurface isoMethod " + method + " is cut with the point algorithm");
            }
        }
        if (type == "interface" && !io::foundationDialect()) {
            // v2412 sampledInterface (geometricVoF): the interface of the
            // solver's reconstructionScheme, one PLIC face per interface
            // cell, taken anew at every write; cell values (v2412 has no
            // point interpolation for it). Its cell-zone subset is made but
            // not used: the surface covers the whole mesh.
            const std::string key = scope + "/surfaces/" + e->keyword();
            if (d.getOrDefault<bool>("interpolate", false))
                io::refuse("functionObjects",
                           key +
                               "/interpolate: interface surface with interpolate true (not implemented in OpenFOAM "
                               "v2412)");
            for (const char* k : {"zone", "zones", "exposedPatchName"}) d.findEntry(k);
            Surface s;
            s.name = e->keyword();
            s.onCells = true;
            s.iso = true;
            s.isoInterface = true;
            surfaces_.push_back(std::move(s));
            continue;
        }
        if (type == "isoSurface") {
            // v1912 sampledIsoSurface (point algorithm): cut at every write
            // from the iso field and its volPointInterpolation point values;
            // point values only.
            const std::string key = scope + "/surfaces/" + e->keyword();
            if (!d.getOrDefault<bool>("interpolate", false)) {
                throw std::runtime_error(d.path() +
                                         ": isoSurface needs interpolate true (as OpenFOAM v1912: its "
                                         "triangles span across cells)");
            }
            if (d.getOrDefault<bool>("average", false)) {
                io::notices().ignored(file, key + "/average",
                                      "surfaces: isoSurface average true is not implemented and the surface is not "
                                      "written");
                for (const io::Entry* x : d.entries()) x->markUsed();
                continue;
            }
            for (const char* k : {"bounds", "zone", "zones", "exposedPatchName"}) {
                io::notices().ignored(d, k, "surfaces: isoSurface uses the whole mesh, untrimmed");
            }
            Surface s;
            s.name = e->keyword();
            s.onCells = true;
            s.interpolate = true;
            s.iso = true;
            s.isoField = d.get<std::string>("isoField");
            s.isoValue = d.get<double>("isoValue");
            s.isoMergeTol = d.getOrDefault<double>("mergeTol", 1e-6);
            s.isoRegularise = readRegularise(d);
            if (s.isoRegularise && parallel::nRanks() > 1) {
                io::notices().approximated(file, key + "/regularise",
                                           "surfaces: isoSurface regularisation does not snap points on processor "
                                           "boundaries, nor across them");
            }
            if (!cellPoint_) cellPoint_ = makeCellPoint(host, host.polyMesh());
            surfaces_.push_back(std::move(s));
            continue;
        }
        if (type != "patch" && type != "patchInternalField") {
            io::notices().ignored(
                file, scope + "/surfaces/" + e->keyword(),
                "surfaces: surface type " + type +
                    " is not implemented (patch, patchInternalField, plane, cuttingPlane, isoSurface, isoSurfaceCell, "
                    "triSurfaceMesh, distanceSurface) and is not written");
            for (const io::Entry* x : d.entries()) x->markUsed();
            continue;
        }
        // v1912 sampledPatch: triangulate defaults to false (faces as they are).
        if (d.getOrDefault<bool>("triangulate", false)) {
            io::notices().ignored(d, "triangulate", "patch faces are written as they are");
        }
        Surface s;
        s.name = e->keyword();
        s.interpolate = d.getOrDefault<bool>("interpolate", false);
        if (s.interpolate && scheme != "cellPoint") {
            io::notices().approximated(file, scope + "/interpolationScheme",
                                       "surfaces: point values are interpolated with cellPoint, not " + scheme);
        }
        if (s.interpolate && !cellPoint_) {
            cellPoint_ = makeCellPoint(host, host.polyMesh());
            if (cellPoint_->coupledPoints()) {
                io::notices().approximated(file, scope + "/surfaces/" + e->keyword() + "/interpolate",
                                           "surfaces: point values next to coupled patches (other than translational "
                                           "cyclics) use the cells of this side "
                                           "only");
            }
            if (parallel::nRanks() > 1) {
                io::notices().approximated(file, scope + "/surfaces/" + e->keyword() + "/interpolate",
                                           "surfaces: points shared by processors are written by each of them");
            }
        }
        std::vector<label> faces;
        const std::vector<label>& polyOfFace = ctx.mesh().polyFaces();
        const std::vector<Patch>& polyPatches = host.polyMesh().patches;
        for (label i : selectPatches(d.get<std::vector<std::string>>("patches"))) {
            const auto& p = ctx.patches()[static_cast<std::size_t>(i)];
            if (p.type == "empty" || p.type == "processor") continue;
            // Only the mesh faces of the patch itself: a non-conformal
            // patch, run here on copies of its original patch's faces, has
            // none in OpenFOAM 13's mesh.
            const Patch* pp = static_cast<std::size_t>(i) < polyPatches.size() &&
                                      polyPatches[static_cast<std::size_t>(i)].name == p.name
                                  ? &polyPatches[static_cast<std::size_t>(i)]
                                  : nullptr;
            for (label f = 0; f < p.size; ++f) {
                if (pp) {
                    const label pf = polyOfFace[static_cast<std::size_t>(p.start + f)];
                    if (pf < pp->start || pf >= pp->start + pp->size) continue;
                }
                faces.push_back(p.start - ctx.nInternalFaces() + f);
                s.centres.push_back(geo.faceCentres[static_cast<std::size_t>(p.start + f)]);
            }
        }
        {
            // Mesh points in order of first use by the faces.
            const PolyMesh& mesh = host.polyMesh();
            std::vector<label> local(static_cast<std::size_t>(mesh.nPoints()), -1);
            // The face's points come from the PolyMesh: FvMesh numbers
            // faces differently on meshes with coupled patches.
            const std::vector<label>& polyOf = ctx.mesh().polyFaces();
            for (label b : faces) {
                const label f = polyOf[static_cast<std::size_t>(ctx.nInternalFaces() + b)];
                const label* v = mesh.face(f);
                for (label i = 0; i < mesh.faceSize(f); ++i) {
                    label& l = local[static_cast<std::size_t>(v[i])];
                    if (l < 0) {
                        l = static_cast<label>(s.points.size());
                        s.points.push_back(v[i]);
                        s.pointFace.push_back(f);
                        s.geomPoints.push_back(mesh.points[static_cast<std::size_t>(v[i])]);
                    }
                    s.conn.push_back(l);
                }
                s.offsets.push_back(static_cast<label>(s.conn.size()));
            }
        }
        if (type == "patchInternalField")
            samplePatchInternal(s, faces, d);  // sets s.faces (cells) itself
        else
            s.faces.assign(faces);
        surfaces_.push_back(std::move(s));
    }
    // Each surface's writer and invariant switch.
    const Format top = readFormat(io::Dictionary(), scope);
    disabled_ = !surfaces_.empty() || !top.written();
    noFormat_ = top.kind == Format::None;
    for (Surface& s : surfaces_) {
        const io::Dictionary& d = surfaces.subDict(s.name);
        s.type = d.get<std::string>("type");
        s.fmt = readFormat(d, scope + "/surfaces/" + s.name);
        s.invariant = d.getOrDefault<bool>("invariant", false);
        s.builtGen = builds_;
        if (s.fmt.written()) disabled_ = false;
        if (s.fmt.kind == Format::None) noFormat_ = true;
    }
}

// sampledPatchInternalField (OpenFOAM v1912): the patch's faces, each
// sampled in the cell holding its face centre moved into the domain
// (offsetMode normal: by `distance` against the face normal; uniform: by
// `offset`), as mappedPatchBase's nearestCell sampling. Face values are
// that cell's values. With interpolate, each cell is interpolated
// (interpolationScheme) at the sample point of the last face mapped to it,
// every face takes its cell's value, and the points average the faces
// around them with inverse-distance weights.
void Surfaces::samplePatchInternal(Surface& s, const std::vector<label>& faces, const io::Dictionary& d) {
    Host& host = host_;
    const PolyMesh& mesh = host.polyMesh();
    const MeshGeometry geo = computeGeometry(mesh);  // PolyMesh numbering
    // `faces` are FvMesh boundary faces: the PolyMesh face of each.
    const std::vector<label>& polyOf = host.context().mesh().polyFaces();
    const label nFvInternal = host.context().nInternalFaces();
    auto polyFace = [&](label b) { return polyOf[static_cast<std::size_t>(nFvInternal + b)]; };
    const std::string mode = d.getOrDefault<std::string>("offsetMode", "normal");
    scalar distance = 0;
    Vec3 offset{};
    if (mode == "normal") {
        distance = d.get<scalar>("distance");
    } else if (mode == "uniform") {
        offset = d.get<Vec3>("offset");
    } else {
        io::refuse("functionObjects",
                   d.path() + ": patchInternalField offsetMode " + mode + " is not supported (normal, uniform)");
    }
    if (parallel::nRanks() > 1) io::refuse("functionObjects", d.path() + ": patchInternalField in decomposed runs");
    const std::size_t nf = faces.size();
    std::vector<Vec3> samples(nf);
    std::vector<label> cells(nf, -1);
    // The owner cell holds the sample for small offsets: check it first.
    std::vector<label> cellFaceOff(static_cast<std::size_t>(mesh.nCells) + 1, 0), cellFaceList;
    {
        std::vector<char> want(static_cast<std::size_t>(mesh.nCells), 0);
        for (label b : faces) want[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(polyFace(b))])] = 1;
        const label nFaces = mesh.nFaces();
        for (label f = 0; f < nFaces; ++f) {
            if (want[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                ++cellFaceOff[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]) + 1];
            if (f < mesh.nInternalFaces() &&
                want[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])])
                ++cellFaceOff[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)]) + 1];
        }
        for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.nCells); ++c) cellFaceOff[c + 1] += cellFaceOff[c];
        cellFaceList.resize(static_cast<std::size_t>(cellFaceOff.back()));
        std::vector<label> fill(cellFaceOff.begin(), cellFaceOff.end() - 1);
        for (label f = 0; f < nFaces; ++f) {
            const label o = mesh.owner[static_cast<std::size_t>(f)];
            if (want[static_cast<std::size_t>(o)])
                cellFaceList[static_cast<std::size_t>(fill[static_cast<std::size_t>(o)]++)] = f;
            if (f < mesh.nInternalFaces()) {
                const label n = mesh.neighbour[static_cast<std::size_t>(f)];
                if (want[static_cast<std::size_t>(n)])
                    cellFaceList[static_cast<std::size_t>(fill[static_cast<std::size_t>(n)]++)] = f;
            }
        }
    }
    std::vector<Vec3> retry;
    std::vector<std::size_t> retryAt;
    for (std::size_t k = 0; k < nf; ++k) {
        const label f = polyFace(faces[k]);
        const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(f)];
        const Vec3 Cf = geo.faceCentres[static_cast<std::size_t>(f)];
        const Vec3 x = mode == "normal" ? Cf - (distance / mag(Sf)) * Sf : Cf + offset;
        samples[k] = x;
        const label c = mesh.owner[static_cast<std::size_t>(f)];
        bool inside = true;
        for (label q = cellFaceOff[static_cast<std::size_t>(c)];
             q < cellFaceOff[static_cast<std::size_t>(c) + 1] && inside; ++q) {
            const label g = cellFaceList[static_cast<std::size_t>(q)];
            const Vec3 Sg = geo.faceAreas[static_cast<std::size_t>(g)];
            const scalar dd = dot(x - geo.faceCentres[static_cast<std::size_t>(g)], Sg);
            const scalar tol = scalar(1e-12) * mag(Sg);
            if (mesh.owner[static_cast<std::size_t>(g)] == c ? dd > -tol : dd < tol) inside = false;
        }
        if (inside) {
            cells[k] = c;
        } else {
            retry.push_back(x);
            retryAt.push_back(k);
        }
    }
    if (!retry.empty()) {
        const std::vector<label> found = findCells(host, retry);
        for (std::size_t i = 0; i < retry.size(); ++i) cells[retryAt[i]] = found[i];
    }
    for (std::size_t k = 0; k < nf; ++k) {
        if (cells[k] < 0)
            throw std::runtime_error(d.path() + ": patchInternalField: a sample point lies outside the mesh");
    }
    if (!s.interpolate) {
        s.onCells = true;
        s.faces.assign(cells);
        return;
    }
    // Last face per cell wins (v1912's reverse distribution into cells).
    std::vector<label> lastFace(static_cast<std::size_t>(mesh.nCells), -1);
    for (std::size_t k = 0; k < nf; ++k) lastFace[static_cast<std::size_t>(cells[k])] = static_cast<label>(k);
    s.pifCell.resize(nf);
    s.pifP.resize(3 * nf);
    s.pifW.resize(4 * nf);
    for (std::size_t k = 0; k < nf; ++k) {
        const label c = cells[k];
        const auto w = cellPoint_->weights(samples[static_cast<std::size_t>(lastFace[static_cast<std::size_t>(c)])], c);
        s.pifCell[k] = w.cell;
        for (int i = 0; i < 3; ++i) s.pifP[3 * k + static_cast<std::size_t>(i)] = w.p[i];
        for (int i = 0; i < 4; ++i) s.pifW[4 * k + static_cast<std::size_t>(i)] = w.w[i];
    }
    // Inverse-distance face-to-point weights over the surface's faces.
    const std::size_t np = s.points.size();
    std::vector<std::vector<std::pair<label, scalar>>> around(np);
    label start = 0;
    for (std::size_t k = 0; k < nf; ++k) {
        const label end = s.offsets[k];
        const Vec3 Cf = s.centres[k];
        for (label q = start; q < end; ++q) {
            const std::size_t lp = static_cast<std::size_t>(s.conn[static_cast<std::size_t>(q)]);
            around[lp].push_back({static_cast<label>(k), scalar(1) / mag(Cf - s.geomPoints[lp])});
        }
        start = end;
    }
    s.pifPointOffsets.assign(1, 0);
    for (std::size_t p = 0; p < np; ++p) {
        scalar sum = 0;
        for (const auto& fw : around[p]) sum += fw.second;
        for (const auto& fw : around[p]) {
            s.pifPointFaces.push_back(fw.first);
            s.pifPointWeights.push_back(fw.second / sum);
        }
        s.pifPointOffsets.push_back(static_cast<label>(s.pifPointFaces.size()));
    }
}

// sampledTriSurfaceMesh (OpenFOAM v1912): a triangulated surface read from
// constant/triSurface, each triangle sampled with the cell nearest to its
// centre (source cells: nearest cell centre; insideCells: the cell holding
// the centre, triangles outside the mesh left out). Faces are sorted by
// region; the values are the cell values (interpolate false).
void Surfaces::buildTriSurface(const std::string& name, const io::Dictionary& d) {
    Host& host = host_;
    const std::string source = d.getOrDefault<std::string>("source", "insideCells");
    if (source != "cells" && source != "insideCells") {
        io::refuse("functionObjects",
                   d.path() + ": sampledTriSurfaceMesh source " + source + " is not implemented (cells, insideCells)");
    }
    const bool interpolate = d.getOrDefault<bool>("interpolate", false);
    if (interpolate && parallel::nRanks() > 1)
        io::refuse("functionObjects", d.path() + ": sampledTriSurfaceMesh with interpolate true in decomposed runs");
    if (interpolate && !io::v2412Dialect())
        io::refuse("functionObjects", d.path() + ": sampledTriSurfaceMesh with interpolate true");
    // v2412: faces whose nearest cell centre is maxDistance or farther away
    // keep their place but sample the defaultValue (sampledMeshedSurface).
    double maxDist2 = std::numeric_limits<double>::max();
    if (const io::Entry* m = d.findEntry("maxDistance")) {
        (void)m;
        const double md = static_cast<double>(d.get<scalar>("maxDistance"));
        maxDist2 = md * md;
    }
    std::map<std::string, std::vector<double>> defaults;
    if (d.found("defaultValue")) {
        for (const io::Entry* e : d.subDict("defaultValue").entries()) {
            const io::Dictionary& dv = d.subDict("defaultValue");
            std::vector<double> v;
            try {
                v = {static_cast<double>(dv.get<scalar>(e->keyword()))};
            } catch (const std::exception&) {
                const Vec3 x = dv.get<Vec3>(e->keyword());
                v = {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)};
            }
            defaults[e->keyword()] = v;
        }
    }
    const std::string surf = d.get<std::string>("surface");
    namespace fs = std::filesystem;
    const fs::path path = fs::path(host.caseRef().constantDir()) / "triSurface" / surf;
    // As OpenFOAM, a missing file is read from its .gz (tutorials ship surfaces gzipped).
    if (!io::fileExists(path.string()))
        throw std::runtime_error(d.path() + ": surface file " + path.string() + " not found");
    const std::string raw = io::readFileContents(path.string());
    const std::string ext = path.extension().string();
    utilities::TriSurfaceData t;
    if (ext == ".stl")
        t = utilities::readStlSurface(raw, path.string(), "functionObjects");
    else if (ext == ".obj")
        t = utilities::readObjSurface(raw, path.string(), "functionObjects");
    else
        io::refuse("functionObjects", d.path() + ": surface format " + ext + " (stl and obj are supported)");
    const auto pt = [&](int i) {
        const auto& q = t.points[static_cast<std::size_t>(i)];
        return Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])};
    };
    const std::size_t nTri = t.faces.size();
    std::vector<Vec3> fc(nTri);
    for (std::size_t k = 0; k < nTri; ++k) {
        const auto& f = t.faces[k];
        double c[3] = {0, 0, 0};
        for (int v = 0; v < 3; ++v)
            for (int j = 0; j < 3; ++j) c[j] += t.points[static_cast<std::size_t>(f[v])][static_cast<std::size_t>(j)];
        fc[k] = Vec3{static_cast<scalar>(c[0] / 3), static_cast<scalar>(c[1] / 3), static_cast<scalar>(c[2] / 3)};
    }
    std::vector<label> cellOf(nTri, -1);
    // Squared distance of each triangle's centre to its cell (decomposed
    // runs keep the triangle on the processor with the nearest).
    std::vector<double> nearD2(nTri, std::numeric_limits<double>::max());
    if (source == "cells") {
        // v1912 searches an octree holding only the cells whose bounding
        // box overlaps the surface's (intersected with the mesh's, grown by
        // half its span each way and inflated by 1e-6 of its diagonal):
        // the nearest centre among those cells.
        const PolyMesh& mesh = host.polyMesh();
        const auto lo = [](Vec3& a, const Vec3& b) {
            a = Vec3{std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
        };
        const auto hi = [](Vec3& a, const Vec3& b) {
            a = Vec3{std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
        };
        const scalar big = std::numeric_limits<scalar>::max();
        Vec3 sMin{big, big, big}, sMax{-big, -big, -big};
        for (const auto& f : t.faces)
            for (int v = 0; v < 3; ++v) {
                lo(sMin, pt(f[v]));
                hi(sMax, pt(f[v]));
            }
        Vec3 mMin{big, big, big}, mMax{-big, -big, -big};
        for (const Vec3& p : mesh.points) {
            lo(mMin, p);
            hi(mMax, p);
        }
        // (the whole mesh's bounds in decomposed runs: polyMesh::bounds())
        if (parallel::nRanks() > 1) {
            mMin = Vec3{parallel::min(mMin.x), parallel::min(mMin.y), parallel::min(mMin.z)};
            mMax = Vec3{parallel::max(mMax.x), parallel::max(mMax.y), parallel::max(mMax.z)};
        }
        Vec3 bMin = sMin, bMax = sMax;
        hi(bMin, mMin);
        lo(bMax, mMax);
        if (bMin.x <= bMax.x && bMin.y <= bMax.y && bMin.z <= bMax.z) {
            const Vec3 span = bMax - bMin;
            bMin = bMin - span * scalar(0.5);
            bMax = bMax + span * scalar(0.5);
            const scalar e = scalar(1e-6) * mag(bMax - bMin);
            bMin = bMin - Vec3{e, e, e};
            bMax = bMax + Vec3{e, e, e};
        } else {
            // No overlap: a tiny box at the middle of the mesh (v1912).
            const Vec3 span = mMax - mMin;
            bMin = mMin + span * scalar(0.5 - 1e-6);
            bMax = mMax - span * scalar(0.5 - 1e-6);
        }
        const label nCells = mesh.nCells;
        std::vector<Vec3> cMin(static_cast<std::size_t>(nCells), Vec3{big, big, big}),
            cMax(static_cast<std::size_t>(nCells), Vec3{-big, -big, -big});
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            const label o = mesh.owner[static_cast<std::size_t>(f)];
            const label n = f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                const Vec3& p = mesh.points[static_cast<std::size_t>(v[i])];
                lo(cMin[static_cast<std::size_t>(o)], p);
                hi(cMax[static_cast<std::size_t>(o)], p);
                if (n >= 0) {
                    lo(cMin[static_cast<std::size_t>(n)], p);
                    hi(cMax[static_cast<std::size_t>(n)], p);
                }
            }
        }
        std::vector<label> candidates;
        for (label c = 0; c < nCells; ++c) {
            const Vec3 &a = cMin[static_cast<std::size_t>(c)], &b = cMax[static_cast<std::size_t>(c)];
            if (b.x >= bMin.x && a.x <= bMax.x && b.y >= bMin.y && a.y <= bMax.y && b.z >= bMin.z && a.z <= bMax.z)
                candidates.push_back(c);
        }
        // PolyMesh cell numbering is the FvMesh one for serial meshes.
        const std::vector<Vec3>& cc = host.context().mesh().hostGeometry().cellCentres;
        const long long nCand = static_cast<long long>(candidates.size());
        const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
        for (long long k = 0; k < static_cast<long long>(nTri); ++k) {
            double best = std::numeric_limits<double>::max();
            label bc = -1;
            for (long long j = 0; j < nCand; ++j) {
                const label c = candidates[static_cast<std::size_t>(j)];
                const Vec3 r = fc[static_cast<std::size_t>(k)] - cc[static_cast<std::size_t>(c)];
                const double d2 = static_cast<double>(dot(r, r));
                if (d2 < best) {
                    best = d2;
                    bc = c;
                }
            }
            cellOf[static_cast<std::size_t>(k)] = bc;
            if (bc >= 0) nearD2[static_cast<std::size_t>(k)] = best;
        }
    } else {
        const std::vector<label> found = findCells(host, fc);
        for (std::size_t k = 0; k < nTri; ++k) {
            cellOf[k] = found[k] >= 0 ? found[k] : -1;
            if (found[k] >= 0) nearD2[k] = 0;
        }
    }
    // Decomposed (v2412 sampledMeshedSurface::update): each triangle goes to
    // the processor whose nearest cell is nearest, the lowest such processor
    // on a tie; a triangle no processor finds is left out.
    if (parallel::nRanks() > 1) {
        const std::vector<double> all = parallel::allGathervOf(nearD2);
        const int me = parallel::myRank();
        for (std::size_t k = 0; k < nTri; ++k) {
            int win = -1;
            double bestD = std::numeric_limits<double>::max();
            for (int r = 0; r < parallel::nRanks(); ++r) {
                const double v = all[static_cast<std::size_t>(r) * nTri + k];
                if (v < bestD) {
                    bestD = v;
                    win = r;
                }
            }
            if (win != me) cellOf[k] = -1;
        }
    }
    // Kept triangles, stably sorted by region.
    std::vector<std::size_t> order;
    for (std::size_t k = 0; k < nTri; ++k)
        if (cellOf[k] >= 0) order.push_back(k);
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return t.region[a] < t.region[b]; });
    Surface s;
    s.name = name;
    s.onCells = true;
    std::vector<label> cells;
    std::vector<label> local(t.points.size(), -1);
    Host::StoredSurface st;
    for (std::size_t k : order) {
        const auto& f = t.faces[k];
        cells.push_back(cellOf[k]);
        s.centres.push_back(fc[k]);
        for (int v = 0; v < 3; ++v) {
            label& l = local[static_cast<std::size_t>(f[v])];
            if (l < 0) {
                l = static_cast<label>(s.geomPoints.size());
                s.geomPoints.push_back(pt(f[v]));
            }
            s.conn.push_back(l);
        }
        s.offsets.push_back(static_cast<label>(s.conn.size()));
        // triFace::areaNormal: half the cross product of the edges from the
        // first point.
        const Vec3 a = pt(f[0]), b = pt(f[1]), c = pt(f[2]);
        st.Sf.push_back(cross(b - a, c - a) * scalar(0.5));
    }
    st.cells = cells;
    st.nFaces = parallel::sum(static_cast<long long>(cells.size()));
    s.faces.assign(cells);
    std::vector<char> far(order.size(), 0);
    bool anyFar = false;
    for (std::size_t j = 0; j < order.size(); ++j) {
        far[j] = nearD2[order[j]] >= maxDist2 ? 1 : 0;
        anyFar = anyFar || far[j];
    }
    if (anyFar) s.faceDefault = far;
    s.defaultValues = std::move(defaults);
    if (interpolate) {
        // v2412 sampleOnPoints: per surface point the cell of the last face
        // using it; with source cells a point outside that cell (its face
        // planes) moves to the nearest point on the cell's faces.
        if (!cellPoint_) cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
        // interpolationScheme cell: every point takes its cell's value.
        // v2412 sampledSurfaces: interpolationScheme is the point scheme
        // (default cellPoint; sampleScheme is the face one).
        const std::string ps = dict_.getOrDefault<std::string>("interpolationScheme", "cellPoint");
        const bool cellValues = ps == "cell";
        if (ps != "cellPoint" && !cellValues) {
            io::notices().approximated(dict_.sourceName(), "functions/" + name_ + "/interpolationScheme",
                                       "surfaces: point values are interpolated with cellPoint, not " + ps);
        }
        const PolyMesh& mesh = host.polyMesh();
        const MeshGeometry& g = cellPoint_->geometry();
        const auto& cfo = cellPoint_->cellFaceOffsets();
        const auto& cfs = cellPoint_->cellFaces();
        std::vector<label> pointFace(s.geomPoints.size(), -1);
        for (std::size_t j = 0; j < order.size(); ++j)
            for (int v = 0; v < 3; ++v)
                pointFace[static_cast<std::size_t>(s.conn[3 * j + static_cast<std::size_t>(v)])] =
                    static_cast<label>(j);
        s.interpolate = true;
        s.cutPoints = s.geomPoints;
        s.pointCellWeights.assign(s.geomPoints.size(), CellPointInterpolation::Weights{});
        s.pointDefault.assign(s.geomPoints.size(), 0);
        for (std::size_t i = 0; i < s.geomPoints.size(); ++i) {
            const std::size_t j = static_cast<std::size_t>(pointFace[i]);
            const label c = far[j] ? -1 : cells[j];
            if (c < 0) {
                s.pointDefault[i] = 1;
                continue;
            }
            Vec3 x = s.geomPoints[i];
            if (source == "cells") {
                bool inside = true;
                for (label q = cfo[static_cast<std::size_t>(c)]; q < cfo[static_cast<std::size_t>(c) + 1]; ++q) {
                    const label f = cfs[static_cast<std::size_t>(q)];
                    const scalar a =
                        dot(g.faceAreas[static_cast<std::size_t>(f)], x - g.faceCentres[static_cast<std::size_t>(f)]);
                    if (mesh.owner[static_cast<std::size_t>(f)] == c ? a > 0 : a < 0) {
                        inside = false;
                        break;
                    }
                }
                if (!inside) {
                    // face::nearestPoint: the triangle itself, else the fan
                    // of triangles (point, next point, face centre).
                    double best = std::numeric_limits<double>::max();
                    Vec3 bp = x;
                    for (label q = cfo[static_cast<std::size_t>(c)]; q < cfo[static_cast<std::size_t>(c) + 1]; ++q) {
                        const label f = cfs[static_cast<std::size_t>(q)];
                        const label* fv = mesh.face(f);
                        const label nv = mesh.faceSize(f);
                        const auto P = [&](label k) { return mesh.points[static_cast<std::size_t>(fv[k])]; };
                        Vec3 h = P(0);
                        double hd = std::numeric_limits<double>::max();
                        if (nv == 3) {
                            h = utilities::trigeom::triNearest(P(0), P(1), P(2), x);
                            hd = static_cast<double>(mag(h - x));
                        } else {
                            const Vec3 ctr = g.faceCentres[static_cast<std::size_t>(f)];
                            for (label k = 0; k < nv; ++k) {
                                const Vec3 t = utilities::trigeom::triNearest(P(k), P((k + 1) % nv), ctr, x);
                                const double td = static_cast<double>(mag(t - x));
                                if (td < hd) {
                                    hd = td;
                                    h = t;
                                }
                            }
                        }
                        if (hd < best) {
                            best = hd;
                            bp = h;
                        }
                    }
                    x = bp;
                }
            }
            if (cellValues) {
                CellPointInterpolation::Weights w;
                w.cell = c;
                w.w[0] = 1;
                s.pointCellWeights[i] = w;
            } else {
                s.pointCellWeights[i] = cellPoint_->weights(x, c);
            }
        }
    }
    if (d.getOrDefault<bool>("store", dict_.getOrDefault<bool>("store", false)))
        host.functionObjectSurfaces[name_ + "." + name] = std::move(st);
    surfaces_.push_back(std::move(s));
}

// distanceSurface (OpenFOAM v1912): the iso-surface at `distance` from a
// triangulated surface in constant/triSurface, cut with isoSurfaceCell
// (iso_surface_cell.cpp); each triangle takes the value of the cell it cuts
// (interpolate false).
// v2412 sampledCuttingPlane with the topological algorithm (see
// topoCuttingPlane): face values are their cells', point values
// (interpolate) cellPoint in the cell of the point's first face.
void Surfaces::buildTopoCuttingPlane(Surface& s, const io::Dictionary& d, const Vec3& point, const Vec3& normal,
                                     const std::string& file, const std::string& key) {
    Host& host = host_;
    const bool interpolate = d.getOrDefault<bool>("interpolate", false);
    const std::vector<parallel::ProcessorPatch> procs =
        parallel::nRanks() > 1 ? parallel::processorPatches(host.polyMesh(), host.caseRef().meshExtras())
                               : std::vector<parallel::ProcessorPatch>();
    const TopoIsoSurface t = topoCuttingPlane(host.polyMesh(), cutGeometry(host), d, point, normal, true, &procs);
    if (interpolate && scheme_ != "cellPoint") {
        io::notices().approximated(file, key + "/interpolationScheme",
                                   "surfaces: point values are interpolated with cellPoint, not " + scheme_);
    }
    fillTopo(s, t, interpolate);
    if (d.getOrDefault<bool>("store", dict_.getOrDefault<bool>("store", false))) {
        Host::StoredSurface st;
        st.cells = t.cells;
        for (std::size_t k = 0; k + 1 < t.offsets.size(); ++k) {
            std::vector<Vec3> fp;
            for (label q = t.offsets[k]; q < t.offsets[k + 1]; ++q)
                fp.push_back(t.points[static_cast<std::size_t>(t.conn[static_cast<std::size_t>(q)])]);
            st.Sf.push_back(foamFaceAreaNormal(fp));
        }
        st.nFaces = parallel::sum(static_cast<long long>(t.cells.size()));
        host.functionObjectSurfaces[name_ + "." + s.name] = std::move(st);
    }
}

// A v2412 topological cut as the surface's geometry: face values are their
// cells', point values (interpolate) cellPoint in the cell of the point's
// first face (sampledSurface::sampleOnPoints).
void Surfaces::fillTopo(Surface& s, const TopoIsoSurface& t, bool interpolate) {
    const PolyMesh& mesh = host_.polyMesh();
    s.geomPoints = t.points;
    s.conn = t.conn;
    s.offsets.assign(t.offsets.begin() + 1, t.offsets.end());
    s.centres.clear();
    std::vector<label> firstCell(t.points.size(), -1);
    for (std::size_t k = 0; k + 1 < t.offsets.size(); ++k) {
        std::vector<Vec3> fp;
        for (label q = t.offsets[k]; q < t.offsets[k + 1]; ++q) {
            const label pi = t.conn[static_cast<std::size_t>(q)];
            fp.push_back(t.points[static_cast<std::size_t>(pi)]);
            if (firstCell[static_cast<std::size_t>(pi)] < 0) firstCell[static_cast<std::size_t>(pi)] = t.cells[k];
        }
        s.centres.push_back(foamFaceCentre(fp));
    }
    s.faces.assign(t.cells);
    s.pointCellWeights.clear();
    if (interpolate) {
        s.interpolate = true;
        s.cutPoints = s.geomPoints;
        if (!cellPoint_)
            cellPoint_ = parallel::nRanks() > 1
                             ? std::make_unique<CellPointInterpolation>(
                                   mesh, parallel::processorPatches(mesh, host_.caseRef().meshExtras()))
                             : std::make_unique<CellPointInterpolation>(mesh);
        if (cellPoint_->coupledPoints())
            io::refuse("functionObjects", "surfaces/" + s.name +
                                              ": interpolated values of a v2412 topological cut next to coupled "
                                              "patches other than translational cyclics and cyclicAMI");
        // (v2412 cellPointWeight: the cell's tets from the tet base points.)
        const MeshGeometry geo = cutGeometry(host_);
        const std::vector<label> base =
            parallel::nRanks() > 1
                ? tetBasePointsParallel(mesh, geo, parallel::processorPatches(mesh, host_.caseRef().meshExtras()))
                : tetBasePointsOF13(mesh, geo);
        s.pointCellWeights.resize(s.cutPoints.size());
        for (std::size_t i = 0; i < s.cutPoints.size(); ++i)
            s.pointCellWeights[i] = cellPoint_->weightsV2412(s.cutPoints[i], firstCell[i], base);
    }
}

namespace {

// The triangles of a distanceSurface's surface file, grouped by region as
// OpenFOAM's triSurface keeps them.
void readDistanceSurfaceFile(Host& host, const std::string& name, const io::Dictionary& d, std::vector<Vec3>& sp,
                             std::vector<std::array<label, 3>>& st) {
    const std::string surf = d.getOrDefault<std::string>("surfaceName", name);
    const fs::path path = fs::path(host.caseRef().constantDir()) / "triSurface" / surf;
    // OpenFOAM also reads the file compressed (<name>.gz).
    if (!fs::exists(path) && !fs::exists(path.string() + ".gz"))
        throw std::runtime_error(d.path() + ": surface file " + path.string() + " not found");
    const std::string raw = io::readFileContents(path.string());
    const std::string ext = path.extension().string();
    utilities::TriSurfaceData t;
    if (ext == ".stl")
        t = utilities::readStlSurface(raw, path.string(), "functionObjects");
    else if (ext == ".obj")
        t = utilities::readObjSurface(raw, path.string(), "functionObjects");
    else
        io::refuse("functionObjects", d.path() + ": surface format " + ext + " (stl and obj are supported)");
    std::vector<std::size_t> order(t.faces.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    if (t.region.size() == t.faces.size())
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return t.region[a] < t.region[b]; });
    for (const auto& q : t.points)
        sp.push_back(Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])});
    for (std::size_t k : order) st.push_back({t.faces[k][0], t.faces[k][1], t.faces[k][2]});
}

}  // namespace

// v2412 distanceSurface (isoMethod topo): the distances of distanceFields
// (signed by default; distance 0 blocks the cells whose grown bounding box
// misses their nearest surface point) cut by the topological algorithm.
void Surfaces::buildTopoDistanceSurface(const std::string& name, const io::Dictionary& d) {
    Host& host = host_;
    const std::string file = dict_.sourceName();
    const std::string key = "functions/" + name_ + "/surfaces/" + name;
    const std::string topology = d.getOrDefault<std::string>("topology", "none");
    if (topology != "none") io::refuse("functionObjects", d.path() + "/topology: distanceSurface topology " + topology);
    for (const char* k : {"maxDistance", "absProximity", "mergeTol"}) d.findEntry(k);
    const TopoFilter filter = topoFilter(d.found("regularise") ? d.get<std::string>("regularise") : std::string(),
                                         d.found("regularise"), TopoFilter::diagcell);
    const bool snap = d.getOrDefault<bool>("snap", true);
    const double distance = d.getOrDefault<double>("distance", 0.0);
    const bool signedDistance = d.getOrDefault<bool>("signed", true);
    const bool interpolate = d.getOrDefault<bool>("interpolate", false);
    std::vector<Vec3> sp;
    std::vector<std::array<label, 3>> st;
    readDistanceSurfaceFile(host, name, d, sp, st);
    const PolyMesh& mesh = host.polyMesh();
    const MeshGeometry geo = computeGeometry(mesh);
    const DistanceFields f = distanceFields(mesh, geo, sp, st, distance, signedDistance);
    std::vector<char> blocked = f.ignore;
    if (const io::Entry* be = d.findEntry("bounds")) {
        std::vector<double> v;
        const std::string text = io::toString(be->stream());
        const char* c = text.c_str();
        while (*c) {
            char* end = nullptr;
            const double x = std::strtod(c, &end);
            if (end != c) {
                v.push_back(x);
                c = end;
            } else {
                ++c;
            }
        }
        if (v.size() != 6) throw std::runtime_error(d.path() + ": bounds (xmin ymin zmin) (xmax ymax zmax) expected");
        blocked.resize(static_cast<std::size_t>(mesh.nCells), 0);
        for (label k = 0; k < mesh.nCells; ++k) {
            const Vec3& x = geo.cellCentres[static_cast<std::size_t>(k)];
            if (!(x.x >= v[0] && x.y >= v[1] && x.z >= v[2] && x.x <= v[3] && x.y <= v[4] && x.z <= v[5]))
                blocked[static_cast<std::size_t>(k)] = 1;
        }
    }
    const TopoIsoSurface t = isoSurfaceTopo(mesh, geo.cellCentres, tetBasePointsOF13(mesh, geo), f.cells, f.points,
                                            distance, filter, snap, blocked, {});
    Surface s;
    s.name = name;
    s.onCells = true;
    if (interpolate && scheme_ != "cellPoint") {
        io::notices().approximated(file, key + "/interpolationScheme",
                                   "surfaces: point values are interpolated with cellPoint, not " + scheme_);
    }
    fillTopo(s, t, interpolate);
    if (d.getOrDefault<bool>("store", dict_.getOrDefault<bool>("store", false))) {
        Host::StoredSurface stored;
        stored.cells = t.cells;
        for (std::size_t k = 0; k + 1 < t.offsets.size(); ++k) {
            std::vector<Vec3> fp;
            for (label q = t.offsets[k]; q < t.offsets[k + 1]; ++q)
                fp.push_back(t.points[static_cast<std::size_t>(t.conn[static_cast<std::size_t>(q)])]);
            stored.Sf.push_back(foamFaceAreaNormal(fp));
        }
        stored.nFaces = static_cast<long long>(t.cells.size());
        host.functionObjectSurfaces[name_ + "." + name] = std::move(stored);
    }
    surfaces_.push_back(std::move(s));
}

void Surfaces::buildDistanceSurface(const std::string& name, const io::Dictionary& d) {
    Host& host = host_;
    const std::string file = dict_.sourceName();
    const std::string key = "functions/" + name_ + "/surfaces/" + name;
    const auto skip = [&](const std::string& what, const std::string& why) {
        io::notices().ignored(file, key + (what.empty() ? "" : "/" + what),
                              "surfaces: distanceSurface " + why + " and the surface is not written");
        for (const io::Entry* x : d.entries()) x->markUsed();
    };
    const std::string surfaceType = d.get<std::string>("surfaceType");
    if (surfaceType != "triSurfaceMesh") {
        skip("surfaceType", "surfaceType " + surfaceType + " is not implemented (triSurfaceMesh is)");
        return;
    }
    if (parallel::nRanks() > 1) {
        skip("", "in decomposed runs is not implemented");
        return;
    }
    for (const auto& p : host.polyMesh().patches) {
        if (p.type.find("cyclic") != std::string::npos || p.type == "processor") {
            skip("", "on meshes with coupled patches is not implemented");
            return;
        }
    }
    // v2412: isoMethod (isoAlgorithm) topo by default.
    bool topo = false;
    if (io::esiSince(2012) && !d.found("cell")) {
        std::string m = "topo";
        for (const char* k : {"isoMethod", "isoAlgorithm"})
            if (d.found(k)) m = d.get<std::string>(k);
        topo = m == "topo" || m == "default";
    }
    if (topo) {
        buildTopoDistanceSurface(name, d);
        return;
    }
    // v1912: isoAlgorithm cell (default), point or topo; before 1912 the
    // switch `cell`.
    std::string algo = "cell";
    if (const io::Entry* a = d.findEntry("isoAlgorithm")) {
        algo = d.get<std::string>("isoAlgorithm");
        (void)a;
    } else if (d.findEntry("cell")) {
        algo = d.get<bool>("cell") ? "cell" : "point";
    }
    if (io::esiSince(2012) && !d.found("isoAlgorithm") && !d.found("cell")) {
        const std::string m = d.getOrDefault<std::string>("isoMethod", "topo");
        if (m != "cell")
            io::notices().approximated(d, "isoMethod",
                                       "distanceSurface: isoMethod " + m + " is cut with the cell method");
    }
    if (algo != "cell") {
        skip("isoAlgorithm", "isoAlgorithm " + algo + " is not implemented (cell is)");
        return;
    }
    // regularise: a switch (true: the default filter diagcell) or a filter
    // name; every filter but none regularises the cell algorithm the same way.
    bool regularise = true;
    if (d.findEntry("regularise")) {
        const std::string r = d.get<std::string>("regularise");
        static const std::set<std::string> no{"false", "off", "no", "n", "f", "none"};
        static const std::set<std::string> yes{"true", "on", "yes", "y", "t", "cell", "diagcell", "partial", "full"};
        if (no.count(r)) {
            regularise = false;
        } else if (!yes.count(r)) {
            throw std::runtime_error(d.path() + "/regularise: " + r +
                                     " is not a switch or one of none, cell, diagcell, partial, full");
        }
    }
    if (d.findEntry("bounds")) {
        skip("bounds", "bounds (trimming the surface to a box) is not implemented");
        return;
    }
    if (d.getOrDefault<bool>("interpolate", false)) {
        skip("interpolate", "interpolate true (point values) is not implemented");
        return;
    }
    const double distance = d.get<double>("distance");
    // v1912 reads `signed` only for distances above zero.
    bool signedDistance = true;
    if (distance > 1e-300)
        signedDistance = d.get<bool>("signed");
    else
        d.findEntry("signed");
    const std::string surf = d.getOrDefault<std::string>("surfaceName", name);
    namespace fs = std::filesystem;
    const fs::path path = fs::path(host.caseRef().constantDir()) / "triSurface" / surf;
    // As OpenFOAM, a missing file is read from its .gz (tutorials ship surfaces gzipped).
    if (!io::fileExists(path.string()))
        throw std::runtime_error(d.path() + ": surface file " + path.string() + " not found");
    const std::string raw = io::readFileContents(path.string());
    const std::string ext = path.extension().string();
    utilities::TriSurfaceData t;
    if (ext == ".stl")
        t = utilities::readStlSurface(raw, path.string(), "functionObjects");
    else if (ext == ".obj")
        t = utilities::readObjSurface(raw, path.string(), "functionObjects");
    else
        io::refuse("functionObjects", d.path() + ": surface format " + ext + " (stl and obj are supported)");
    // v1912 triSurface keeps the triangles grouped by region.
    std::vector<std::size_t> order(t.faces.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    if (t.region.size() == t.faces.size())
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return t.region[a] < t.region[b]; });
    std::vector<Vec3> sp;
    for (const auto& q : t.points)
        sp.push_back(Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])});
    std::vector<std::array<label, 3>> st;
    for (std::size_t k : order) st.push_back({t.faces[k][0], t.faces[k][1], t.faces[k][2]});

    const PolyMesh& mesh = host.polyMesh();
    const IsoSurface iso = distanceSurface(mesh, computeGeometry(mesh), sp, st, distance, signedDistance, regularise);
    Surface s;
    s.name = name;
    s.onCells = true;
    s.geomPoints = iso.points;
    Host::StoredSurface stored;
    for (const auto& tri : iso.triangles) {
        const Vec3 &a = iso.points[static_cast<std::size_t>(tri[0])], &b = iso.points[static_cast<std::size_t>(tri[1])],
                   &c = iso.points[static_cast<std::size_t>(tri[2])];
        s.conn.insert(s.conn.end(), tri.begin(), tri.end());
        s.offsets.push_back(static_cast<label>(s.conn.size()));
        // face::centre and face::areaNormal of a triangle.
        s.centres.push_back((a + b + c) * scalar(1.0 / 3.0));
        stored.Sf.push_back(cross(b - a, c - a) * scalar(0.5));
    }
    stored.cells = iso.cells;
    stored.nFaces = static_cast<long long>(iso.cells.size());
    s.faces.assign(iso.cells);
    if (d.getOrDefault<bool>("store", dict_.getOrDefault<bool>("store", false)))
        host.functionObjectSurfaces[name_ + "." + name] = std::move(stored);
    surfaces_.push_back(std::move(s));
}

// XML PolyData writer: see vtp_surface.hpp.

namespace {
template <class T>
void writeVtpData(std::ostream& os, const std::vector<T>& v, bool ascii, int P, std::size_t perLine) {
    vtkxml::writeData(os, v, ascii, P, 1, perLine);
}
}  // namespace

namespace {

// OpenFOAM 13's legacy ascii vtk surface (vtkSurfaceWriter): single
// precision values, a line break after the 11th value and then after
// every 10th (vtkWriteOps), cell or point data under FIELD attributes.
// OpenFOAM 13 sampledSurfaces in a decomposed run: the processors' points
// in turn, then merged within mergeDim (1e-10 of the mesh bounds). Points
// are sorted by squared distance from the origin (stable), a point joins
// the nearest earlier one in that order within its tolerance band, and the
// merged list is numbered in sorted order with the last original point of
// each group kept. Nothing changes when no point merges.
std::vector<label> mergeSurfacePoints13(double mergeDim, std::vector<Vec3>& points, std::vector<label>& conn) {
    const std::size_t n = points.size();
    if (n == 0) return {};
    const double o[3] = {0, 0, 0};  // mergePoints' default origin
    std::vector<std::array<double, 3>> d(n);
    std::vector<double> mag2(n);
    for (std::size_t i = 0; i < n; ++i) {
        d[i] = {static_cast<double>(points[i].x) - o[0], static_cast<double>(points[i].y) - o[1],
                static_cast<double>(points[i].z) - o[2]};
        mag2[i] = d[i][0] * d[i][0] + d[i][1] * d[i][1] + d[i][2] * d[i][2];
    }
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
    std::vector<double> tol(n);
    for (std::size_t k = 0; k < n; ++k) {
        const auto& q = d[order[k]];
        tol[k] = 2 * mergeDim * (std::abs(q[0]) + std::abs(q[1]) + std::abs(q[2]));
    }
    const double tolSqr = mergeDim * mergeDim;
    std::vector<label> map(n, -1);
    label next = 0;
    map[order[0]] = next++;
    for (std::size_t k = 1; k < n; ++k) {
        const std::size_t i = order[k];
        label equal = -1;
        for (std::size_t j = k; j-- > 0 && std::abs(mag2[order[j]] - mag2[i]) <= tol[k];) {
            const std::size_t pj = order[j];
            const double dx = static_cast<double>(points[i].x) - static_cast<double>(points[pj].x);
            const double dy = static_cast<double>(points[i].y) - static_cast<double>(points[pj].y);
            const double dz = static_cast<double>(points[i].z) - static_cast<double>(points[pj].z);
            if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                equal = static_cast<label>(pj);
                break;
            }
        }
        map[i] = equal >= 0 ? map[static_cast<std::size_t>(equal)] : next++;
    }
    if (static_cast<std::size_t>(next) == n) return {};
    std::vector<Vec3> merged(static_cast<std::size_t>(next));
    for (std::size_t i = 0; i < n; ++i) merged[static_cast<std::size_t>(map[i])] = points[i];
    points = std::move(merged);
    for (label& c : conn) c = map[static_cast<std::size_t>(c)];
    return map;
}

// OpenFOAM v2412 sampledSurfaces in a decomposed run (surfaceWriter merge:
// PatchTools::gatherAndMerge, mergePoints): the processors' points in turn;
// only the selected points (each processor's PrimitivePatch boundaryPoints,
// local numbers applied to its point list as v2412 does) may merge, within
// mergeDim. They are sorted (stable) by squared distance from their
// component-wise minimum, a point joins the first earlier one in that order
// within its band; every group keeps its lowest original point and the
// points stay in their original order. Returns old to new (empty when
// nothing merges).
// OpenFOAM 13/14 PatchTools::gatherAndMerge: mergePoints over ALL the
// gathered points (origin zero, stable sort by magSqr, the new points
// numbered in that order). Returns old -> new, or nothing when no point
// merged (OpenFOAM then keeps the gathered points as they are).
std::vector<label> mergeSurfacePoints13(double mergeDim, std::vector<Vec3>& points) {
    const std::size_t n = points.size();
    if (n == 0) return {};
    std::vector<double> d2(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double x = static_cast<double>(points[i].x), y = static_cast<double>(points[i].y),
                     z = static_cast<double>(points[i].z);
        d2[i] = x * x + y * y + z * z;
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return d2[a] < d2[b]; });
    std::vector<double> tol(n);
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3& q = points[order[k]];
        tol[k] = 2 * mergeDim *
                 (std::abs(static_cast<double>(q.x)) + std::abs(static_cast<double>(q.y)) +
                  std::abs(static_cast<double>(q.z)));
    }
    const double tolSqr = mergeDim * mergeDim;
    std::vector<label> map(n, -1);
    label nNew = 0;
    map[order[0]] = nNew++;
    for (std::size_t k = 1; k < n; ++k) {
        const std::size_t i = order[k];
        label eq = -1;
        for (std::size_t j = k; j-- > 0 && std::abs(d2[order[j]] - d2[i]) <= tol[k];) {
            const Vec3 &a = points[i], &b = points[order[j]];
            const double dx = static_cast<double>(a.x) - static_cast<double>(b.x),
                         dy = static_cast<double>(a.y) - static_cast<double>(b.y),
                         dz = static_cast<double>(a.z) - static_cast<double>(b.z);
            if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                eq = static_cast<label>(order[j]);
                break;
            }
        }
        map[i] = eq != -1 ? map[static_cast<std::size_t>(eq)] : nNew++;
    }
    if (static_cast<std::size_t>(nNew) == n) return {};
    std::vector<Vec3> merged(static_cast<std::size_t>(nNew));
    for (std::size_t i = 0; i < n; ++i) merged[static_cast<std::size_t>(map[i])] = points[i];
    points = std::move(merged);
    return map;
}

std::vector<label> mergeSurfacePoints2412(double mergeDim, std::vector<Vec3>& points, std::vector<label>& conn,
                                          const std::vector<label>& selection) {
    const std::size_t n = points.size(), ns = selection.size();
    if (n == 0 || ns == 0) return {};
    auto P = [&](std::size_t i) -> const Vec3& { return points[static_cast<std::size_t>(selection[i])]; };
    double o[3] = {static_cast<double>(P(0).x), static_cast<double>(P(0).y), static_cast<double>(P(0).z)};
    for (std::size_t i = 1; i < ns; ++i) {
        o[0] = std::min(o[0], static_cast<double>(P(i).x));
        o[1] = std::min(o[1], static_cast<double>(P(i).y));
        o[2] = std::min(o[2], static_cast<double>(P(i).z));
    }
    std::vector<double> d2(ns);
    for (std::size_t i = 0; i < ns; ++i) {
        const double dx = static_cast<double>(P(i).x) - o[0], dy = static_cast<double>(P(i).y) - o[1],
                     dz = static_cast<double>(P(i).z) - o[2];
        d2[i] = dx * dx + dy * dy + dz * dz;
    }
    std::vector<std::size_t> order(ns);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return d2[a] < d2[b]; });
    std::vector<double> tol(ns);
    for (std::size_t k = 0; k < ns; ++k) {
        const Vec3& q = P(order[k]);
        tol[k] = 2 * mergeDim *
                 (std::abs(static_cast<double>(q.x) - o[0]) + std::abs(static_cast<double>(q.y) - o[1]) +
                  std::abs(static_cast<double>(q.z) - o[2]));
    }
    const double tolSqr = mergeDim * mergeDim;
    std::vector<label> group(ns, -1);
    label nGroups = 0;
    for (std::size_t k = 0; k < ns; ++k) {
        const std::size_t i = order[k];
        label match = -1;
        for (std::size_t j = k; j-- > 0 && std::abs(d2[order[j]] - d2[i]) <= tol[k];) {
            const Vec3 &a = P(i), &b = P(order[j]);
            const double dx = static_cast<double>(a.x) - static_cast<double>(b.x),
                         dy = static_cast<double>(a.y) - static_cast<double>(b.y),
                         dz = static_cast<double>(a.z) - static_cast<double>(b.z);
            if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                match = group[order[j]];
                break;
            }
        }
        group[i] = match >= 0 ? match : nGroups++;
    }
    if (static_cast<std::size_t>(nGroups) == ns) return {};
    // Each group's lowest original point is kept.
    std::vector<label> master(static_cast<std::size_t>(nGroups), -1);
    for (std::size_t i = 0; i < ns; ++i) {
        label& m = master[static_cast<std::size_t>(group[i])];
        if (m < 0 || selection[i] < m) m = selection[i];
    }
    std::vector<label> to(n);
    std::iota(to.begin(), to.end(), label{0});
    for (std::size_t i = 0; i < ns; ++i)
        to[static_cast<std::size_t>(selection[i])] = master[static_cast<std::size_t>(group[i])];
    std::vector<label> map(n, -1);
    std::vector<Vec3> merged;
    for (std::size_t i = 0; i < n; ++i)
        if (to[i] == static_cast<label>(i)) {
            map[i] = static_cast<label>(merged.size());
            merged.push_back(points[i]);
        }
    for (std::size_t i = 0; i < n; ++i) map[i] = map[static_cast<std::size_t>(to[i])];
    points = std::move(merged);
    for (label& c : conn) c = map[static_cast<std::size_t>(c)];
    return map;
}

// PrimitivePatch::boundaryPoints of a surface: the points of edges used by
// one face, in the patch's local numbering (first use in the faces),
// ascending.
std::vector<label> surfaceBoundaryPoints(const std::vector<label>& conn, const std::vector<label>& offsets) {
    std::map<label, label> local;
    for (label c : conn) local.emplace(c, static_cast<label>(local.size()));
    std::map<std::pair<label, label>, int> edges;
    label start = 0;
    for (label e : offsets) {
        const label m = e - start;
        for (label k = 0; k < m; ++k) {
            const label a = conn[static_cast<std::size_t>(start + k)],
                        b = conn[static_cast<std::size_t>(start + (k + 1) % m)];
            ++edges[{std::min(a, b), std::max(a, b)}];
        }
        start = e;
    }
    std::set<label> out;
    for (const auto& [e, c] : edges)
        if (c == 1) {
            out.insert(local.at(e.first));
            out.insert(local.at(e.second));
        }
    return std::vector<label>(out.begin(), out.end());
}

void writeLegacyVtk13(const fs::path& path, const std::vector<Vec3>& points, const std::vector<label>& conn,
                      const std::vector<label>& offsets, bool pointData, const std::vector<VtpArray>& arrays) {
    std::ofstream os(path);
    std::size_t count = 0;
    const auto put = [&](const std::string& v) {
        os << v;
        if (count > 0 && count % 10 == 0)
            os << '\n';
        else
            os << ' ';
        ++count;
    };
    const auto end = [&]() {
        os << '\n';  // also after a full line
        count = 0;
    };
    const auto flt = [](double v) { return fmtG(static_cast<float>(v), 6); };
    os << "# vtk DataFile Version 2.0\nsampleSurface\nASCII\nDATASET POLYDATA\nPOINTS " << points.size() << " float\n";
    for (const Vec3& x : points) {
        put(flt(x.x));
        put(flt(x.y));
        put(flt(x.z));
    }
    end();
    if (offsets.empty()) return;  // an empty surface (writeEmpty): no faces or data
    os << "POLYGONS " << offsets.size() << ' ' << offsets.size() + conn.size() << '\n';
    label start = 0;
    for (label o : offsets) {
        put(std::to_string(o - start));
        for (label q = start; q < o; ++q) put(std::to_string(conn[static_cast<std::size_t>(q)]));
        start = o;
    }
    end();
    if (arrays.empty()) return;  // no data section without fields
    const std::size_t n = pointData ? points.size() : offsets.size();
    os << (pointData ? "POINT_DATA " : "CELL_DATA ") << n << "\nFIELD attributes " << arrays.size() << '\n';
    for (const VtpArray& a : arrays) {
        os << a.name << ' ' << a.nc << ' ' << n << " float\n";
        for (double v : a.values) put(flt(v));
        end();
    }
}

}  // namespace

void writeVtp(const fs::path& path, const std::string& timeName, double time, int P, bool ascii,
              const std::vector<Vec3>& points, const std::vector<label>& conn, const std::vector<label>& offsets,
              bool pointData, const std::vector<VtpArray>& arrays, std::uint64_t connSizeFactor, bool v2412) {
    std::ofstream os(path);
    const std::size_t perLine = v2412 ? 9 : 6;
    // v2412 narrows to Float32 with a clamp to the largest float.
    auto narrow = [&](double x) {
        constexpr double big = std::numeric_limits<float>::max();
        return static_cast<float>(v2412 ? std::min(big, std::max(-big, x)) : x);
    };
    const char* fmt = ascii ? "ascii" : "binary";
    auto open = [&](const char* indent, const char* type, const std::string& name, std::size_t nc) {
        os << indent << "<DataArray type='" << type << "' Name='" << name << "'";
        if (nc > 1) os << " NumberOfComponents='" << nc << "'";
        os << " format='" << fmt << "'>\n";
    };
    auto floats = [&](const std::vector<double>& v) {
        std::vector<float> out(v.size());
        for (std::size_t i = 0; i < v.size(); ++i) out[i] = narrow(v[i]);
        return out;
    };
    os << "<?xml version='1.0'?>\n<!-- time='" << timeName
       << "' -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
       << "  <PolyData>\n    <FieldData>\n      <DataArray type='Float32' Name='TimeValue' NumberOfTuples='1' "
          "format='"
       << fmt << "'>\n";
    writeVtpData(os, std::vector<float>{narrow(time)}, ascii, P, perLine);
    os << "      </DataArray>\n    </FieldData>\n    <Piece NumberOfPoints='" << points.size() << "' NumberOfPolys='"
       << offsets.size() << "'>\n      <Points>\n";
    open("        ", "Float32", "Points", 3);
    std::vector<float> xyz;
    xyz.reserve(3 * points.size());
    for (const Vec3& x : points) {
        xyz.push_back(narrow(x.x));
        xyz.push_back(narrow(x.y));
        xyz.push_back(narrow(x.z));
    }
    writeVtpData(os, xyz, ascii, P, perLine);
    os << "        </DataArray>\n      </Points>\n      <Polys>\n";
    open("        ", "Int32", "connectivity", 1);
    vtkxml::writeData(os, std::vector<std::int32_t>(conn.begin(), conn.end()), ascii, P, connSizeFactor, perLine);
    os << "        </DataArray>\n";
    open("        ", "Int32", "offsets", 1);
    writeVtpData(os, std::vector<std::int32_t>(offsets.begin(), offsets.end()), ascii, P, perLine);
    os << "        </DataArray>\n      </Polys>\n";
    if (!arrays.empty()) {
        const char* tag = pointData ? "PointData" : "CellData";
        os << "      <" << tag << ">\n";
        for (const VtpArray& a : arrays) {
            open("        ", "Float32", a.name, a.nc);
            writeVtpData(os, floats(a.values), ascii, P, perLine);
            os << "        </DataArray>\n";
        }
        os << "      </" << tag << ">\n";
    }
    os << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

namespace {

// Every processor's part, in processor order (as one list on all of them).
template <class T>
std::vector<T> gatherInOrder(const std::vector<T>& mine, std::size_t width, std::size_t* offset = nullptr) {
    const std::vector<long long> counts = parallel::allGather(static_cast<long long>(mine.size() / width));
    long long total = 0, before = 0;
    for (int p = 0; p < parallel::nRanks(); ++p) {
        if (p < parallel::myRank()) before += counts[static_cast<std::size_t>(p)];
        total += counts[static_cast<std::size_t>(p)];
    }
    // Summed in the solver precision (exact for indices below 2^24 in single).
    std::vector<scalar> all(static_cast<std::size_t>(total) * width, scalar(0));
    for (std::size_t i = 0; i < mine.size(); ++i) {
        all[static_cast<std::size_t>(before) * width + i] = static_cast<scalar>(mine[i]);
    }
    parallel::sum(all.data(), static_cast<int>(all.size()));
    if (offset) *offset = static_cast<std::size_t>(before);
    std::vector<T> out(all.size());
    for (std::size_t i = 0; i < all.size(); ++i) out[i] = static_cast<T>(all[i]);
    return out;
}

// ------------------------------------------------ surfaceFormat ensight
// OpenFOAM v1912's ensightSurfaceWriter. Collated (the default):
// <fo>/<surface>/<surface>.case, fieldsDict (the series state, read again
// on restart), data/<index>/geometry (only when the surface changed),
// data/<index>/<field> and data/<index>/time. Uncollated:
// <fo>/<time>/<field>/<surface>.case, .00000000.mesh and .00000000.<field>.
// The part holds every surface point (contiguous), faces by size (tria3,
// quad4, nsided); values are Float32, %12.5e in ascii.

// EnSight variable and file names, stripped as ensight::VarName and
// ensight::FileName do.
std::string ensightVarName(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (std::isspace(static_cast<unsigned char>(c)) || std::strchr("\"'/\\;{}!#%()*+,-.@[]^", c)) continue;
        out += c;
    }
    if (!out.empty() && std::isdigit(static_cast<unsigned char>(out[0]))) out.insert(out.begin(), '_');
    return out;
}

std::string ensightFileName(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (std::isspace(static_cast<unsigned char>(c)) || std::strchr("\"'*%", c)) continue;
        out += c;
    }
    return out;
}

constexpr double ensightTimeTol = 3.1622776601683794e-08;  // ROOTSMALL

std::string ensightSci(double v) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.5e", v);
    return buf;
}

std::string ensightIndex(std::size_t i) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%08zu", i);
    return buf;
}

void writeEnsightGeometry(const fs::path& file, const std::string& partName, bool binary,
                          const std::vector<Vec3>& points, const std::vector<label>& conn,
                          const std::vector<label>& offsets) {
    ensight::File os(file, binary);
    if (binary) os.str("C Binary");
    os.str("Ensight Geometry File");
    if (io::foundationDialect()) {
        os.str("=====================");  // (Foundation ensightGeoFile)
    } else {
        // (ESI ensightGeoFile: the release's API number)
        int r = io::esiVersion();
        if (r < 1912) r = io::v2412Dialect() ? 2412 : 1912;
        os.str("Written by OpenFOAM " + std::to_string(r));
    }
    os.str("node id assign");
    os.str("element id assign");
    os.str("part");
    os.integer(1);
    os.str(partName);
    os.str("coordinates");
    os.integer(static_cast<long long>(points.size()));
    for (int d = 0; d < 3; ++d)
        for (const Vec3& x : points) os.value(static_cast<double>(d == 0 ? x.x : d == 1 ? x.y : x.z));
    static const char* keys[] = {"tria3", "quad4", "nsided"};
    for (int b = 0; b < 3; ++b) {
        std::vector<std::vector<label>> faces;
        label start = 0;
        for (label end : offsets) {
            const label n = end - start;
            if ((n == 3 ? 0 : n == 4 ? 1 : 2) == b) {
                std::vector<label> f;
                for (label q = start; q < end; ++q) f.push_back(conn[static_cast<std::size_t>(q)] + 1);
                faces.push_back(std::move(f));
            }
            start = end;
        }
        if (faces.empty()) continue;
        os.str(keys[b]);
        os.integer(static_cast<long long>(faces.size()));
        if (b == 2)
            for (const auto& f : faces) os.integer(static_cast<long long>(f.size()));
        for (const auto& f : faces) os.line(f);
    }
}

void writeEnsightValues(const fs::path& file, bool binary, bool pointData, const std::vector<label>& offsets,
                        const VtpArray& a) {
    ensight::File os(file, binary);
    os.str(a.nc == 1 ? "scalar" : "vector");
    os.str("part");
    os.integer(1);
    const std::size_t n = a.values.size() / a.nc;
    if (pointData) {
        os.str("coordinates");
        for (std::size_t c = 0; c < a.nc; ++c)
            for (std::size_t i = 0; i < n; ++i) os.value(a.values[i * a.nc + c]);
        return;
    }
    static const char* keys[] = {"tria3", "quad4", "nsided"};
    for (int b = 0; b < 3; ++b) {
        std::vector<std::size_t> ids;
        label start = 0;
        for (std::size_t k = 0; k < offsets.size(); ++k) {
            const label m = offsets[k] - start;
            if ((m == 3 ? 0 : m == 4 ? 1 : 2) == b) ids.push_back(k);
            start = offsets[k];
        }
        if (ids.empty()) continue;
        os.str(keys[b]);
        for (std::size_t c = 0; c < a.nc; ++c)
            for (std::size_t i : ids) os.value(a.values[i * a.nc + c]);
    }
}

// The time-set block of a case file: six values to a line, each " %12.5e".
void ensightTimeset(std::ostream& os, int ts, const std::vector<double>& times, const std::vector<std::size_t>* ids) {
    os << "time set:               " << ts << "\n";
    char buf[64];
    if (!ids) {
        os << "number of steps:        " << times.size() << "\n";
        os << "filename start number:  0\nfilename increment:     1\n";
    } else {
        os << "number of steps:        " << ids->size() << "\nfilename numbers:\n";
        for (std::size_t k = 0; k < ids->size(); ++k) {
            if (k && k % 6 == 0) os << "\n";
            std::snprintf(buf, sizeof(buf), " %8zu", (*ids)[k]);
            os << buf;
        }
        os << "\n";
    }
    os << "time values:\n";
    const std::size_t n = ids ? ids->size() : times.size();
    for (std::size_t k = 0; k < n; ++k) {
        if (k && k % 6 == 0) os << "\n";
        std::snprintf(buf, sizeof(buf), " %12.5e", times[ids ? (*ids)[k] : k]);
        os << buf;
    }
    os << "\n\n";
}

// fieldsDict of an earlier run (restart): its times, geometry indices and
// fields.
void readEnsightSeries(const fs::path& file, EnsightSurfaceSeries& series) {
    if (!fs::exists(file)) return;
    try {
        std::ifstream in(file);
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const io::Dictionary d = io::parseDictionary(text, file.string());
        if (d.found("times")) series.times = d.get<std::vector<double>>("times");
        series.meshes.assign(series.times.size(), false);
        const std::vector<label> geometry =
            d.found("geometry") ? d.get<std::vector<label>>("geometry") : std::vector<label>{};
        for (label g : geometry)
            if (g >= 0 && static_cast<std::size_t>(g) < series.meshes.size())
                series.meshes[static_cast<std::size_t>(g)] = true;
        if (const io::Dictionary* f = d.findDict("fields")) {
            for (const io::Entry* e : f->entries()) {
                if (!e->isDict()) continue;
                const std::string type = e->dict().getOrDefault<std::string>("type", "scalar");
                series.fields.emplace_back(e->keyword(), type == "vector" ? 3 : 1);
            }
        }
    } catch (const std::exception&) {
        series = EnsightSurfaceSeries{};
    }
}

void writeEnsightSurface(const fs::path& foDir, const std::string& surface, const std::string& timeName, double time,
                         int P, bool binary, bool collate, bool pointData, bool meshChanged,
                         EnsightSurfaceSeries& series, const std::vector<Vec3>& points, const std::vector<label>& conn,
                         const std::vector<label>& offsets, const std::vector<VtpArray>& arrays, bool v2412 = false) {
    const std::string surfName = ensightFileName(surface);
    const char* per = pointData ? " per node:    1  " : " per element: 1  ";
    char buf[512];
    if (!collate) {
        for (const VtpArray& a : arrays) {
            const std::string var = ensightVarName(a.name);
            const fs::path base = foDir / timeName / var;
            fs::create_directories(base);
            const std::string mesh = surfName + ".00000000.mesh";
            std::ofstream cs(base / (surfName + ".case"));
            std::snprintf(buf, sizeof(buf), "%s%s%-15s %s.********.%s\n", a.nc == 1 ? "scalar" : "vector", per,
                          var.c_str(), surfName.c_str(), var.c_str());
            cs << "FORMAT\ntype: ensight gold\n\nGEOMETRY\nmodel:  1   " << mesh << "\n\nVARIABLE\n"
               << buf << "\nTIME\ntime set:               1\nnumber of steps:        1\n"
               << "filename start number:  0\nfilename increment:     1\ntime values:\n    " << ensightSci(time)
               << "\n\n# end\n";
            writeEnsightGeometry(base / mesh, mesh, binary, points, conn, offsets);
            writeEnsightValues(base / (surfName + ".00000000." + var), binary, pointData, offsets, a);
        }
        return;
    }
    const fs::path base = foDir / surface;
    fs::create_directories(base);
    if (!series.read) {
        series.read = true;
        if (series.times.empty()) readEnsightSeries(base / "fieldsDict", series);
    }
    // The index of this time: after every earlier time (a time already
    // written, within ROOTSMALL, is written again in place).
    std::size_t index = 0;
    while (index < series.times.size() && series.times[index] < time &&
           std::abs(series.times[index] - time) > ensightTimeTol)
        ++index;
    bool stateChanged = meshChanged;
    if (index + 1 < series.meshes.size()) series.meshes[index] = false;
    series.meshes.resize(index + 1, false);
    series.times.resize(index + 1, std::numeric_limits<double>::max());
    if (meshChanged) series.meshes[index] = true;
    if (std::abs(series.times[index] - time) > ensightTimeTol) {
        stateChanged = true;
        series.times[index] = time;
    }
    std::size_t geomIndex = 0;
    for (std::size_t k = 0; k < series.meshes.size(); ++k)
        if (series.meshes[k]) geomIndex = k;
    const std::string geometryName = "data/" + ensightIndex(geomIndex) + "/geometry";
    for (const VtpArray& a : arrays) {
        bool known = false;
        for (const auto& f : series.fields) known |= f.first == a.name;
        if (!known) {
            series.fields.emplace_back(a.name, a.nc);
            stateChanged = true;
        }
    }
    if (stateChanged) {
        std::size_t nMeshes = 0;
        std::vector<std::size_t> geomIds;
        for (std::size_t k = 0; k < series.meshes.size(); ++k)
            if (series.meshes[k]) {
                ++nMeshes;
                geomIds.push_back(k);
            }
        // ESI's writer cache (from v2012): times before geometry, a name
        // only when it differs; "surface writer" in the comment until
        // v2112, times at 16 digits from v2312, quoted types from v2406.
        // A Foundation or v1912 caller passing v2412 (Curle) gets the newest form.
        const bool esiNewest = !io::esiSince(2012);
        if (v2412) {
            std::ofstream fd(base / "fieldsDict");
            fd << ((esiNewest || io::esiSince(2206)) ? "// State file for writer output\n\ntimes           "
                                                     : "// State file for surface writer output\n\ntimes           ")
               << series.times.size() << " (";
            const int tp = (esiNewest || io::esiSince(2312)) ? 16 : P;
            for (double t : series.times) fd << ' ' << fmtG(t, tp);
            fd << " );\n\ngeometry        " << geomIds.size() << " (";
            for (std::size_t g : geomIds) fd << ' ' << g;
            fd << " );\n\nfields\n{\n";
            for (const auto& [name, nc] : series.fields) {
                const char* q = (esiNewest || io::esiSince(2406)) ? "\"" : "";
                fd << "    " << name << "\n    {\n        type            " << q << (nc == 1 ? "scalar" : "vector")
                   << q << ";\n";
                if (ensightVarName(name) != name) fd << "        name            " << ensightVarName(name) << ";\n";
                fd << "    }\n";
            }
            fd << "}\n\n// End\n";
        } else {
            std::ofstream fd(base / "fieldsDict");
            fd << "// Summary of Ensight fields, times\n\n";
            fd << "geometry        " << geomIds.size() << " (";
            for (std::size_t g : geomIds) fd << ' ' << g;
            fd << " );\n\ntimes           " << series.times.size() << " (";
            for (double t : series.times) fd << ' ' << fmtG(t, P);
            fd << " );\n\nfields\n{\n";
            for (const auto& [name, nc] : series.fields) {
                fd << "    " << name << "\n    {\n        type            " << (nc == 1 ? "scalar" : "vector")
                   << ";\n        name            " << ensightVarName(name) << ";\n    }\n";
            }
            fd << "}\n";
        }
        const int ts = nMeshes <= 1 ? 0 : nMeshes == series.times.size() ? 1 : 2;
        std::ofstream cs(base / (surfName + ".case"));
        cs << "FORMAT\ntype: ensight gold\n\nGEOMETRY\n";
        if (ts)
            cs << "model:  " << ts << "   data/********/geometry\n";
        else
            cs << "model:  " << geometryName << "\n";
        cs << "\nVARIABLE\n";
        for (const auto& [name, nc] : series.fields) {
            const std::string var = ensightVarName(name);
            std::snprintf(buf, sizeof(buf), "%s%s%-15s data/********/%s\n", nc == 1 ? "scalar" : "vector", per,
                          var.c_str(), var.c_str());
            cs << buf;
        }
        cs << "\nTIME\n";
        ensightTimeset(cs, 1, series.times, nullptr);
        if (ts == 2) ensightTimeset(cs, 2, series.times, &geomIds);
        cs << "# end\n";
    }
    const fs::path dataDir = base / "data" / ensightIndex(index);
    fs::create_directories(dataDir);
    if (!fs::exists(base / geometryName))
        writeEnsightGeometry(base / geometryName, "geometry", binary, points, conn, offsets);
    for (const VtpArray& a : arrays)
        writeEnsightValues(dataDir / ensightVarName(a.name), binary, pointData, offsets, a);
    std::ofstream(dataDir / "time") << "#   timestep time\n" << ensightIndex(index) << ' ' << fmtG(time, P) << "\n";
}

}  // namespace

void writeEnsightSurfaceSeries(const std::filesystem::path& foDir, const std::string& surface,
                               const std::string& timeName, double time, int P, bool binary, bool collate,
                               bool meshChanged, EnsightSurfaceSeries& series, const std::vector<Vec3>& points,
                               const std::vector<label>& conn, const std::vector<label>& offsets,
                               const std::vector<VtpArray>& arrays, bool v2412) {
    writeEnsightSurface(foDir, surface, timeName, time, P, binary, collate, false, meshChanged, series, points, conn,
                        offsets, arrays, v2412);
}

// An isoSurface cut from the current iso field: cell values, patch values
// (the owner cell's on empty patches) and volPointInterpolation point values.
void Surfaces::cutIso(Surface& s) {
    s.generation = ++isoCuts_;
    s.geomPoints.clear();
    s.conn.clear();
    s.offsets.clear();
    s.centres.clear();
    s.edgePoints.clear();
    s.cutPoints.clear();
    s.cutSourceStart.clear();
    s.cutSources.clear();
    s.faces = Array<label>();
    if (s.isoInterface) {
        if (!host_.reconstructedInterface)
            io::refuse("functionObjects", "functions/" + name_ + "/surfaces/" + s.name +
                                              ": an interface surface needs a solver with a v2412 "
                                              "reconstructionScheme (interIsoFoam, compressibleInterIsoFoam)");
        std::vector<label> cells;
        std::vector<std::vector<Vec3>> faces;
        host_.reconstructedInterface(cells, faces);
        s.faces.assign(cells);
        for (const std::vector<Vec3>& fp : faces) {
            const label start = static_cast<label>(s.geomPoints.size());
            for (std::size_t k = 0; k < fp.size(); ++k) {
                s.geomPoints.push_back(fp[k]);
                s.conn.push_back(start + static_cast<label>(k));
            }
            s.offsets.push_back(static_cast<label>(s.conn.size()));
            // face::centre: triangles directly, else the area-weighted
            // centres of the triangles about the points' average.
            const std::size_t n = fp.size();
            Vec3 c{};
            if (n == 3) {
                c = (fp[0] + fp[1] + fp[2]) * scalar(1.0 / 3.0);
            } else if (n > 0) {
                Vec3 mid{};
                for (const Vec3& q : fp) mid = mid + q;
                mid = mid / static_cast<scalar>(n);
                scalar sumA = 0;
                Vec3 sumAc{};
                for (std::size_t k = 0; k < n; ++k) {
                    const Vec3& next = fp[(k + 1) % n];
                    const Vec3 ttc = fp[k] + next + mid;
                    const scalar ta = mag(cross(fp[k] - mid, next - mid));
                    sumA += ta;
                    sumAc = sumAc + ta * ttc;
                }
                c = static_cast<double>(sumA) > 1e-300 ? sumAc / (scalar(3) * sumA) : mid;
            }
            s.centres.push_back(c);
        }
        return;
    }
    const fv::volScalarField* f = scalarField(s.isoField);
    if (!f) {
        io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/surfaces/" + s.name + "/isoField",
                              "surfaces: iso field " + s.isoField + " not found; the surface is not written");
        return;
    }
    const PolyMesh& mesh = host_.polyMesh();
    if (s.isoTopo) {
        // v2412 sampledIsoSurface (topo): the cells' values and their
        // volPointInterpolation point values, one cut per iso value.
        const MeshGeometry geo = cutGeometry(host_);
        const std::vector<label> base =
            parallel::nRanks() > 1
                ? tetBasePointsParallel(mesh, geo, parallel::processorPatches(mesh, host_.caseRef().meshExtras()))
                : tetBasePointsOF13(mesh, geo);
        std::vector<double> cv, pv;
        for (scalar x : f->internalToHost()) cv.push_back(static_cast<double>(x));
        for (scalar x : cellPoint_->pointValues(*f)) pv.push_back(static_cast<double>(x));
        TopoIsoSurface all;
        for (const double iso : s.isoValues) {
            const TopoIsoSurface t =
                isoSurfaceTopo(mesh, geo.cellCentres, base, cv, pv, iso, static_cast<TopoFilter>(s.topoFilter),
                               s.topoSnap, s.topoBlocked, {});
            const label shift = static_cast<label>(all.points.size()), cshift = static_cast<label>(all.conn.size());
            all.points.insert(all.points.end(), t.points.begin(), t.points.end());
            all.pointToVerts.insert(all.pointToVerts.end(), t.pointToVerts.begin(), t.pointToVerts.end());
            for (const label q : t.conn) all.conn.push_back(q + shift);
            for (std::size_t k = 1; k < t.offsets.size(); ++k) all.offsets.push_back(t.offsets[k] + cshift);
            all.cells.insert(all.cells.end(), t.cells.begin(), t.cells.end());
        }
        fillTopo(s, all, s.interpolate);
        return;
    }
    if (s.iso13) {
        // OpenFOAM 13: one cutPolyIsoSurface per iso value of the point
        // values (one value only here).
        const std::vector<scalar> pv = cellPoint_->pointValues(*f);
        std::vector<double> alpha(pv.size());
        for (std::size_t k = 0; k < pv.size(); ++k) alpha[k] = static_cast<double>(pv[k]) - s.isoValues13[0];
        const std::vector<label>* zone = nullptr;
        if (!s.isoZone13.empty())
            for (const auto& z : host_.caseRef().meshExtras().cellZones)
                if (z.name == s.isoZone13) zone = &z.labels;
        setCut13(s, cutPlane13(mesh, alpha, zone), cellPoint_.get());
        return;
    }
    IsoSurfaceValues v;
    for (scalar x : f->internalToHost()) v.cells.push_back(static_cast<double>(x));
    for (scalar x : f->boundaryToHost()) v.boundary.push_back(static_cast<double>(x));
    v.boundary.resize(static_cast<std::size_t>(mesh.nFaces() - mesh.nInternalFaces()), 0.0);
    for (const Patch& pp : mesh.patches) {
        if (pp.type != "empty") continue;
        for (label k = 0; k < pp.size; ++k) {
            const label fc = pp.start + k;
            v.boundary[static_cast<std::size_t>(fc - mesh.nInternalFaces())] =
                v.cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(fc)])];
        }
    }
    for (scalar x : cellPoint_->pointValues(*f)) v.points.push_back(static_cast<double>(x));
    if (s.isoCell) {
        const IsoSurface iso = isoSurfaceCell(mesh, computeGeometry(mesh), v.cells, v.points, s.isoValue,
                                              s.isoRegularise, s.isoMergeTol, {});
        s.faces.assign(iso.cells);
        s.geomPoints = iso.points;
        for (const auto& t : iso.triangles) {
            s.conn.insert(s.conn.end(), t.begin(), t.end());
            s.offsets.push_back(static_cast<label>(s.conn.size()));
            s.centres.push_back((iso.points[static_cast<std::size_t>(t[0])] +
                                 iso.points[static_cast<std::size_t>(t[1])] +
                                 iso.points[static_cast<std::size_t>(t[2])]) *
                                scalar(1.0 / 3.0));
        }
        return;
    }
    const TetCut cut = isoSurfacePoint(mesh, cutGeometry(host_), v, s.isoValue, s.isoRegularise, s.isoMergeTol);
    s.faces.assign(cut.cells);
    s.geomPoints = cut.points;
    for (const auto& t : cut.triangles) {
        s.conn.insert(s.conn.end(), t.begin(), t.end());
        s.offsets.push_back(static_cast<label>(s.conn.size()));
        s.centres.push_back((cut.points[static_cast<std::size_t>(t[0])] + cut.points[static_cast<std::size_t>(t[1])] +
                             cut.points[static_cast<std::size_t>(t[2])]) /
                            scalar(3));
    }
    s.edgePoints = cut.edges;
    s.cutPoints = cut.points;
    s.cutSourceStart = cut.sourceStart;
    s.cutSources = cut.sources;
}

// v1912 boundaryDataSurfaceWriter: the points (rows' x y z) and the values
// as OpenFOAM lists, the values file after a blank line as Field's
// operator<< writes it.
void Surfaces::writeBoundaryData(const std::string& surface, const std::string& field, const std::vector<double>& rows,
                                 std::size_t width, int precision) const {
    const fs::path sdir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / surface;
    fs::create_directories(sdir / host_.timeName());
    const std::size_t m = rows.size() / width, nc = width - 3;
    // UList::writeList: more than one equal value as "N{value}"; otherwise
    // a long list starts on a new line ("\nN\n(\n...)\n").
    const auto list = [&](std::size_t first, std::size_t ncomp) {
        bool uniform = m > 1;
        for (std::size_t i = 1; uniform && i < m; ++i)
            for (std::size_t c = 0; c < ncomp; ++c)
                if (rows[i * width + first + c] != rows[first + c]) uniform = false;
        if (uniform) {
            std::string v = ncomp > 1 ? "(" : "";
            for (std::size_t c = 0; c < ncomp; ++c) v += (c ? " " : "") + fmtG(rows[first + c], precision);
            if (ncomp > 1) v += ")";
            return std::to_string(m) + "{" + v + "}";
        }
        std::string out = m <= 10 ? std::to_string(m) : "\n" + std::to_string(m);
        const bool shortList = m <= 10;
        out += shortList ? "(" : "\n(\n";
        for (std::size_t i = 0; i < m; ++i) {
            if (shortList && i) out += ' ';
            if (ncomp > 1) out += '(';
            for (std::size_t c = 0; c < ncomp; ++c) {
                if (c) out += ' ';
                out += fmtG(rows[i * width + first + c], precision);
            }
            if (ncomp > 1) out += ')';
            if (!shortList) out += '\n';
        }
        out += ")\n";
        return out;
    };
    // ESI (from v2006) writes each file with a FoamFile header ("face data",
    // the absolute output directory as location) and the closing comment
    // line; v1912 writes the data only.
    const bool v2412 = io::esiSince(2006);
    const auto head = [&](const fs::path& dir, const std::string& object, std::size_t ncomp) {
        if (!v2412) return std::string();
        const std::string cls = ncomp == 1   ? "scalarField"
                                : ncomp == 3 ? "vectorField"
                                : ncomp == 6 ? "symmTensorField"
                                             : "tensorField";
        return io::fileHeader(cls, fs::absolute(dir).lexically_normal().string(), object, io::WriteOptions{},
                              "face data");
    };
    const std::string foot = v2412 ? io::fileFooter() : std::string();
    std::ofstream(sdir / "points") << head(sdir, "points", 3) << list(0, 3) << foot;
    std::ofstream(sdir / host_.timeName() / field) << head(sdir / host_.timeName(), field, nc) << list(3, nc) << foot;
    if (log_) host_.log() << "    writing " << (sdir / host_.timeName() / field).string() << "\n";
}

// Symmetric-tensor fields kept on the host (turbulenceFields R, devReff):
// face values only, written raw (field_xx ... field_zz columns) or as
// boundaryData.
void Surfaces::writeSymmTensor(const std::string& field, const Host::HostSymmTensorField& t, const fs::path& dir,
                               int precision) const {
    const std::string scope = "functions/" + name_ + "/fields/" + field;
    bool polyData = false;
    for (const Surface& s : surfaces_)
        if (s.fmt.polyData()) polyData = true;
    if (polyData || parallel::nRanks() > 1) {
        io::notices().ignored(dict_.sourceName(), scope,
                              "surfaces: symmetric-tensor fields are written in serial raw and boundaryData surfaces "
                              "only");
        return;
    }
    for (const Surface& s : surfaces_) {
        if (s.interpolate) {
            io::notices().ignored(
                dict_.sourceName(), scope,
                "surfaces: symmetric-tensor field on surface " + s.name + " with interpolate true (face values only)");
            continue;
        }
        const std::size_t width = 9;
        const std::vector<label> faces = s.faces.size() > 0 ? s.faces.toHost() : std::vector<label>{};
        const std::vector<double>& src = s.onCells ? *t.internal : *t.boundary;
        std::vector<double> rows(faces.size() * width, 0.0);
        for (std::size_t k = 0; k < faces.size(); ++k) {
            double* r = rows.data() + k * width;
            r[0] = s.centres[k].x;
            r[1] = s.centres[k].y;
            r[2] = s.centres[k].z;
            const std::size_t f = static_cast<std::size_t>(faces[k]) * 6;
            for (std::size_t c = 0; c < 6; ++c) r[3 + c] = f + c < src.size() ? src[f + c] : 0.0;
        }
        if (!s.fmt.written()) continue;
        if (s.fmt.kind == Format::BoundaryData) {
            writeBoundaryData(s.name, field, rows, width, precision);
            continue;
        }
        const fs::path path = dir / (field + "_" + s.name + ".raw");
        std::ofstream os(path);
        const std::size_t m = faces.size();
        const bool v24 = io::esiSince(2106);  // (the raw header from v2106)
        os << "# " << field << "  FACE_DATA " << m << (v24 ? "\n# x y z  " : "\n# x  y  z  ");
        const char* comp[6] = {"xx", "xy", "xz", "yy", "yz", "zz"};
        for (int c = 0; c < 6; ++c) os << field << "_" << comp[c] << (c < 5 ? (v24 ? " " : "  ") : "\n");
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t c = 0; c < width; ++c)
                os << fmtG(rows[i * width + c], precision) << (c + 1 < width ? " " : "\n");
        if (log_) host_.log() << "    writing " << path.string() << "\n";
    }
}

void Surfaces::releaseMesh() {
    surfaces_.clear();
    cellPoint_.reset();
    tetBasePtIs_.clear();
}

void Surfaces::attachMesh() {
    build();
    // A moving mesh cuts them again at the write, after this step's motion.
    builtAt_ = -1;
}

void Surfaces::write() {
    if (host_.meshMoving() && builtAt_ != host_.timeIndex() && (!disabled_ || noFormat_)) {
        // invariant surfaces (sampledSurface::invariant) keep the geometry
        // of the write they were first cut at: sampledSurfaces::expire skips
        // them when the mesh moves.
        std::vector<Surface> kept;
        for (Surface& s : surfaces_)
            if (s.fixed) kept.push_back(std::move(s));
        build();
        for (Surface& k : kept) {
            for (Surface& s : surfaces_) {
                if (s.name != k.name) continue;
                if (k.interpolate && k.type != "patch" && k.type != "plane" && k.type != "cuttingPlane") {
                    io::refuse("surfacesInvariant", "functions/" + name_ + "/surfaces/" + k.name + ": invariant " +
                                                        k.type + " surface with interpolate true on a moving mesh");
                }
                if (k.iso) break;  // cut anew from the field at every write
                const Format fmt = s.fmt;
                s = std::move(k);
                s.fmt = fmt;
                s.kept = true;
                break;
            }
        }
        builtAt_ = host_.timeIndex();
    }
    for (Surface& s : surfaces_)
        if (s.invariant) s.fixed = true;
    if (disabled_) return;
    for (Surface& s : surfaces_)
        if (s.iso) cutIso(s);
    const int P = host_.caseRef().control().writePrecision;
    // OpenFOAM v2412 surfaces: postProcessing/<name>/<time> in any region.
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_ / host_.timeName();
    bool rawDir = surfaces_.empty();
    for (const Surface& s : surfaces_)
        if (s.fmt.kind == Format::Raw || s.fmt.kind == Format::Vtk) rawDir = true;
    if (parallel::master() && rawDir) fs::create_directories(dir);
    if (log_) host_.log() << "surfaces " << name_ << " write:\n";
    std::vector<std::vector<VtpArray>> vtpArrays(surfaces_.size());
    // A surface with no face on any processor is not written (v1912 and
    // OpenFOAM 13 skip empty surfaces, decomposed runs by the merged one).
    std::vector<char> empty(surfaces_.size(), 0);
    for (std::size_t i = 0; i < surfaces_.size(); ++i) {
        long long n = static_cast<long long>(surfaces_[i].offsets.size());
        if (parallel::nRanks() > 1) n = parallel::sum(n);
        empty[i] = n == 0;
    }
    // OpenFOAM 13/14 raw surfaces: rawSetWriter on the face centres (or
    // points), every field in one <surface>.xy.
    std::vector<std::vector<double>> raw13Xyz(surfaces_.size());
    // v2412 in a decomposed run: each surface's points gathered and merged
    // (on the master: old to new, and the merged points; collective).
    std::vector<std::vector<label>> merge24(surfaces_.size());
    std::vector<std::vector<Vec3>> merge24Points(surfaces_.size());
    const bool esiMerge = parallel::nRanks() > 1 && io::esiVersion() >= 2412 && !io::foundationDialect();
    // OpenFOAM 13/14 merge every gathered point of a decomposed run's
    // surface (mergeTol 1e-10 of the mesh bounds); raw files list the points.
    const bool foundationMerge = parallel::nRanks() > 1 && io::foundationDialect();
    if (esiMerge || foundationMerge) {
        // sampledSurfaces: mergeDim = 1e-10 of the mesh bounds' diagonal.
        double span2 = 0;
        {
            const PolyMesh& mesh = host_.polyMesh();
            scalar lo[3] = {scalar(1e300), scalar(1e300), scalar(1e300)}, hi[3] = {-lo[0], -lo[1], -lo[2]};
            for (const Vec3& x : mesh.points) {
                lo[0] = std::min(lo[0], x.x), lo[1] = std::min(lo[1], x.y), lo[2] = std::min(lo[2], x.z);
                hi[0] = std::max(hi[0], x.x), hi[1] = std::max(hi[1], x.y), hi[2] = std::max(hi[2], x.z);
            }
            for (scalar& v : lo) v = -v;
            parallel::max(lo, 3);
            parallel::max(hi, 3);
            for (int k = 0; k < 3; ++k) {
                const double e = static_cast<double>(hi[k]) + static_cast<double>(lo[k]);
                span2 += e * e;
            }
        }
        for (std::size_t i = 0; i < surfaces_.size(); ++i) {
            const Surface& s = surfaces_[i];
            std::vector<double> xyz;
            for (const Vec3& x : s.geomPoints) xyz.insert(xyz.end(), {x.x, x.y, x.z});
            std::size_t firstPoint = 0;
            xyz = gatherInOrder(xyz, 3, &firstPoint);
            std::vector<label> conn = s.conn;
            for (label& c : conn) c += static_cast<label>(firstPoint);
            conn = gatherInOrder(conn, 1);
            std::vector<label> sel = surfaceBoundaryPoints(s.conn, s.offsets);
            for (label& c : sel) c += static_cast<label>(firstPoint);
            sel = gatherInOrder(sel, 1);
            if (!parallel::master()) continue;
            std::vector<Vec3> pts;
            for (std::size_t k = 0; k + 2 < xyz.size(); k += 3)
                pts.push_back(Vec3(static_cast<scalar>(xyz[k]), static_cast<scalar>(xyz[k + 1]),
                                   static_cast<scalar>(xyz[k + 2])));
            if (foundationMerge) {
                if (s.fmt.kind == Format::Raw && s.interpolate) merge24[i] = mergeSurfacePoints13(1e-10 * std::sqrt(span2), pts);
            } else {
                merge24[i] = mergeSurfacePoints2412(1e-10 * std::sqrt(span2), pts, conn, sel);
            }
            merge24Points[i] = std::move(pts);
        }
    }
    for (const auto& field : fields_) {
        const fv::volScalarField* sfld = scalarField(field);
        const fv::volVectorField* vfld = sfld ? nullptr : vectorField(field);
        const auto st = host_.functionObjectSymmTensors.find(field);
        const Host::HostSymmTensorField* tfld =
            (sfld || vfld || st == host_.functionObjectSymmTensors.end()) ? nullptr : &st->second;
        if (tfld) {
            writeSymmTensor(field, *tfld, dir, P);
            continue;
        }
        if (!sfld && !vfld) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + field,
                                  "surfaces: field " + field + " not found");
            continue;
        }
        const std::size_t nc = sfld ? 1 : 3;
        std::vector<scalar> sPts;
        std::vector<Vec3> vPts;
        if (cellPoint_) {
            if (sfld) sPts = cellPoint_->pointValues(*sfld);
            if (vfld) vPts = cellPoint_->pointValues(*vfld);
        }
        for (std::size_t si = 0; si < surfaces_.size(); ++si) {
            const Surface& s = surfaces_[si];
            if (!s.fmt.written()) continue;
            if ((s.iso || foundation_) && empty[si] && !writeEmpty_) continue;  // v1912 skips empty surfaces
            const std::size_t width = 3 + nc;
            const label n = s.interpolate ? static_cast<label>(!s.pointCellWeights.empty() ? s.pointCellWeights.size()
                                                               : !s.cpCell.empty()         ? s.cpCell.size()
                                                               : s.edgePoints.empty()      ? s.points.size()
                                                                                           : s.edgePoints.size())
                                          : s.faces.size();
            std::vector<double> rows(static_cast<std::size_t>(n) * width, 0.0);
            if (s.interpolate && !s.pointCellWeights.empty()) {
                const std::vector<scalar> sc = sfld ? sfld->internalToHost() : std::vector<scalar>{};
                const std::vector<Vec3> vc = vfld ? vfld->internalToHost() : std::vector<Vec3>{};
                for (label k = 0; k < n; ++k) {
                    const Vec3 x = s.cutPoints[static_cast<std::size_t>(k)];
                    const CellPointInterpolation::Weights& w = s.pointCellWeights[static_cast<std::size_t>(k)];
                    double* r = rows.data() + static_cast<std::size_t>(k) * width;
                    r[0] = x.x;
                    r[1] = x.y;
                    r[2] = x.z;
                    if (!s.pointDefault.empty() && s.pointDefault[static_cast<std::size_t>(k)]) {
                        const auto dv = s.defaultValues.find(field);
                        for (std::size_t c = 0; c < nc; ++c)
                            r[3 + c] = dv != s.defaultValues.end() && c < dv->second.size() ? dv->second[c] : 0.0;
                        continue;
                    }
                    if (sfld) {
                        r[3] = static_cast<double>(CellPointInterpolation::interpolate(w, sc, sPts));
                    } else {
                        const Vec3 v = CellPointInterpolation::interpolate(w, vc, vPts);
                        r[3] = v.x;
                        r[4] = v.y;
                        r[5] = v.z;
                    }
                }
            } else if (s.interpolate && !s.edgePoints.empty()) {
                // Linear along the edge between the two nodes' values.
                const PolyMesh& mesh = host_.polyMesh();
                const label nPts = mesh.nPoints();
                const std::vector<scalar> sc = sfld ? sfld->internalToHost() : std::vector<scalar>{};
                const std::vector<scalar> sb = sfld ? sfld->boundaryToHost() : std::vector<scalar>{};
                const std::vector<Vec3> vc = vfld ? vfld->internalToHost() : std::vector<Vec3>{};
                const std::vector<Vec3> vb = vfld ? vfld->boundaryToHost() : std::vector<Vec3>{};
                auto node = [&](label k, double* out) {
                    if (k < -nPts) {
                        // Boundary face centre: the patch value, or the
                        // owner cell's value on empty patches.
                        const label f = -k - 1 - nPts + mesh.nInternalFaces();
                        for (const Patch& pp : mesh.patches) {
                            if (f >= pp.start && f < pp.start + pp.size && pp.type == "empty") {
                                k = mesh.owner[static_cast<std::size_t>(f)];
                            }
                        }
                    }
                    if (sfld) {
                        out[0] = static_cast<double>(k >= 0       ? sc[static_cast<std::size_t>(k)]
                                                     : k >= -nPts ? sPts[static_cast<std::size_t>(-k - 1)]
                                                                  : sb[static_cast<std::size_t>(-k - 1 - nPts)]);
                        return;
                    }
                    const Vec3 v = k >= 0       ? vc[static_cast<std::size_t>(k)]
                                   : k >= -nPts ? vPts[static_cast<std::size_t>(-k - 1)]
                                                : vb[static_cast<std::size_t>(-k - 1 - nPts)];
                    out[0] = v.x;
                    out[1] = v.y;
                    out[2] = v.z;
                };
                for (label k = 0; k < n; ++k) {
                    const Vec3 x = s.cutPoints[static_cast<std::size_t>(k)];
                    double* r = rows.data() + static_cast<std::size_t>(k) * width;
                    r[0] = x.x;
                    r[1] = x.y;
                    r[2] = x.z;
                    double a[3], b[3];
                    if (s.cutSourceStart.empty()) {
                        const CutEdgePoint& ep = s.edgePoints[static_cast<std::size_t>(k)];
                        node(ep.a, a);
                        node(ep.b, b);
                        for (std::size_t c = 0; c < nc; ++c) r[3 + c] = a[c] + ep.t * (b[c] - a[c]);
                        continue;
                    }
                    // v1912 isoSurface::interpolate: the average over the
                    // raw corners merged into the point, each linear along
                    // its edge.
                    const label i0 = s.cutSourceStart[static_cast<std::size_t>(k)],
                                i1 = s.cutSourceStart[static_cast<std::size_t>(k) + 1];
                    double sum[3] = {0, 0, 0};
                    for (label i = i0; i < i1; ++i) {
                        const CutEdgePoint& ep = s.cutSources[static_cast<std::size_t>(i)];
                        node(ep.a, a);
                        node(ep.b, b);
                        for (std::size_t c = 0; c < nc; ++c) sum[c] += ep.t * b[c] + (1.0 - ep.t) * a[c];
                    }
                    for (std::size_t c = 0; c < nc; ++c)
                        r[3 + c] = i1 > i0 ? sum[c] / static_cast<double>(i1 - i0) : 0.0;
                }
            } else if (s.interpolate && !s.cpCell.empty()) {
                // OpenFOAM 13 cutPlane: cellPoint at each point.
                const std::vector<scalar> sc = sfld ? sfld->internalToHost() : std::vector<scalar>{};
                const std::vector<Vec3> vc = vfld ? vfld->internalToHost() : std::vector<Vec3>{};
                for (label k = 0; k < n; ++k) {
                    const std::size_t q = static_cast<std::size_t>(k);
                    CellPointInterpolation::Weights w;
                    w.cell = s.cpCell[q];
                    for (int i = 0; i < 3; ++i) w.p[i] = s.cpP[3 * q + static_cast<std::size_t>(i)];
                    for (int i = 0; i < 4; ++i) w.w[i] = s.cpW[4 * q + static_cast<std::size_t>(i)];
                    double* r = rows.data() + q * width;
                    const Vec3 x = s.geomPoints[q];
                    r[0] = x.x;
                    r[1] = x.y;
                    r[2] = x.z;
                    if (sfld) {
                        r[3] = static_cast<double>(CellPointInterpolation::interpolate(w, sc, sPts));
                    } else {
                        const Vec3 v = CellPointInterpolation::interpolate(w, vc, vPts);
                        r[3] = v.x;
                        r[4] = v.y;
                        r[5] = v.z;
                    }
                }
            } else if (s.interpolate && !s.pifCell.empty()) {
                // patchInternalField: the faces' interpolated cell values,
                // averaged to the points.
                const PolyMesh& mesh = host_.polyMesh();
                const std::size_t nf = s.pifCell.size();
                std::vector<double> fv(nf * nc);
                const std::vector<scalar> sc = sfld ? sfld->internalToHost() : std::vector<scalar>{};
                const std::vector<Vec3> vc = vfld ? vfld->internalToHost() : std::vector<Vec3>{};
                for (std::size_t k = 0; k < nf; ++k) {
                    CellPointInterpolation::Weights w;
                    w.cell = s.pifCell[k];
                    for (int i = 0; i < 3; ++i) w.p[i] = s.pifP[3 * k + static_cast<std::size_t>(i)];
                    for (int i = 0; i < 4; ++i) w.w[i] = s.pifW[4 * k + static_cast<std::size_t>(i)];
                    if (sfld) {
                        fv[k] = static_cast<double>(CellPointInterpolation::interpolate(w, sc, sPts));
                    } else {
                        const Vec3 v = CellPointInterpolation::interpolate(w, vc, vPts);
                        fv[3 * k] = v.x;
                        fv[3 * k + 1] = v.y;
                        fv[3 * k + 2] = v.z;
                    }
                }
                for (label k = 0; k < n; ++k) {
                    const std::size_t p = static_cast<std::size_t>(s.points[static_cast<std::size_t>(k)]);
                    double* r = rows.data() + static_cast<std::size_t>(k) * width;
                    r[0] = mesh.points[p].x;
                    r[1] = mesh.points[p].y;
                    r[2] = mesh.points[p].z;
                    for (label q = s.pifPointOffsets[static_cast<std::size_t>(k)];
                         q < s.pifPointOffsets[static_cast<std::size_t>(k) + 1]; ++q) {
                        const std::size_t f = static_cast<std::size_t>(s.pifPointFaces[static_cast<std::size_t>(q)]);
                        const double wq = static_cast<double>(s.pifPointWeights[static_cast<std::size_t>(q)]);
                        for (std::size_t c = 0; c < nc; ++c) r[3 + c] += wq * fv[f * nc + c];
                    }
                }
            } else if (s.interpolate && s.type == "patch") {
                // sampledPatch::sampleOnPoints: each point interpolated on
                // the first face using it (cellPointWeight::findTriangle on
                // that face's triangles: a degenerate first triangle gives
                // its corners a third each); a kept patch surface on a moved
                // mesh at its points where they were.
                for (label k = 0; k < n; ++k) {
                    const Vec3 x = s.kept ? s.geomPoints[static_cast<std::size_t>(k)]
                                          : host_.polyMesh().points[static_cast<std::size_t>(s.points[static_cast<std::size_t>(k)])];
                    double* r = rows.data() + static_cast<std::size_t>(k) * width;
                    r[0] = x.x;
                    r[1] = x.y;
                    r[2] = x.z;
                    label tri[3];
                    double w[3];
                    faceTriangleWeights(s.pointFace[static_cast<std::size_t>(k)], x, tri, w);
                    for (int i = 0; i < 3; ++i) {
                        const std::size_t q = static_cast<std::size_t>(tri[i]);
                        if (sfld) {
                            r[3] += w[i] * static_cast<double>(sPts[q]);
                        } else {
                            r[3] += w[i] * static_cast<double>(vPts[q].x);
                            r[4] += w[i] * static_cast<double>(vPts[q].y);
                            r[5] += w[i] * static_cast<double>(vPts[q].z);
                        }
                    }
                }
            } else if (s.interpolate) {
                const PolyMesh& mesh = host_.polyMesh();
                for (label k = 0; k < n; ++k) {
                    const std::size_t p = static_cast<std::size_t>(s.points[static_cast<std::size_t>(k)]);
                    double* r = rows.data() + static_cast<std::size_t>(k) * width;
                    const Vec3 x = s.kept ? s.geomPoints[static_cast<std::size_t>(k)] : mesh.points[p];
                    r[0] = x.x;
                    r[1] = x.y;
                    r[2] = x.z;
                    if (sfld) {
                        r[3] = sPts[p];
                    } else {
                        r[3] = vPts[p].x;
                        r[4] = vPts[p].y;
                        r[5] = vPts[p].z;
                    }
                }
            }
            for (label k = 0; k < n && !s.interpolate; ++k) {
                double* r = rows.data() + static_cast<std::size_t>(k) * width;
                r[0] = s.centres[static_cast<std::size_t>(k)].x;
                r[1] = s.centres[static_cast<std::size_t>(k)].y;
                r[2] = s.centres[static_cast<std::size_t>(k)].z;
            }
            if (n > 0 && !s.interpolate) {
                if (sfld) {
                    Array<scalar> out(n);
                    gatherValues(n, s.faces.data(), (s.onCells ? sfld->internal() : sfld->boundary()).data(),
                                 out.data());
                    const auto h = out.toHost();
                    for (label k = 0; k < n; ++k)
                        rows[static_cast<std::size_t>(k) * width + 3] = h[static_cast<std::size_t>(k)];
                } else {
                    Array<Vec3> out(n);
                    gatherValues(n, s.faces.data(), (s.onCells ? vfld->internal() : vfld->boundary()).data(),
                                 out.data());
                    const auto h = out.toHost();
                    for (label k = 0; k < n; ++k) {
                        double* r = rows.data() + static_cast<std::size_t>(k) * width + 3;
                        r[0] = h[static_cast<std::size_t>(k)].x;
                        r[1] = h[static_cast<std::size_t>(k)].y;
                        r[2] = h[static_cast<std::size_t>(k)].z;
                    }
                }
                if (!s.faceDefault.empty()) {
                    const auto dv = s.defaultValues.find(field);
                    for (label k = 0; k < n; ++k) {
                        if (!s.faceDefault[static_cast<std::size_t>(k)]) continue;
                        double* r = rows.data() + static_cast<std::size_t>(k) * width + 3;
                        for (std::size_t c = 0; c < nc; ++c)
                            r[c] = dv != s.defaultValues.end() && c < dv->second.size() ? dv->second[c] : 0.0;
                    }
                }
            }
            // Processors' faces in processor order.
            if (parallel::nRanks() > 1) {
                const std::vector<long long> counts = parallel::allGather(static_cast<long long>(n));
                long long total = 0, offset = 0;
                for (int p = 0; p < parallel::nRanks(); ++p) {
                    if (p < parallel::myRank()) offset += counts[static_cast<std::size_t>(p)];
                    total += counts[static_cast<std::size_t>(p)];
                }
                std::vector<scalar> all(static_cast<std::size_t>(total) * width, scalar(0));
                for (std::size_t i = 0; i < rows.size(); ++i) {
                    all[static_cast<std::size_t>(offset) * width + i] = static_cast<scalar>(rows[i]);
                }
                parallel::sum(all.data(), static_cast<int>(all.size()));
                rows.assign(all.begin(), all.end());
                const std::size_t si = static_cast<std::size_t>(&s - surfaces_.data());
                if (parallel::master() && s.interpolate && !merge24[si].empty() &&
                    merge24[si].size() == rows.size() / width) {
                    // Point values follow their points (inplaceReorder: the
                    // last duplicate's value), at the merged points.
                    const std::vector<label>& map = merge24[si];
                    std::vector<double> merged(merge24Points[si].size() * width, 0.0);
                    for (std::size_t k = 0; k < map.size(); ++k)
                        for (std::size_t c = 3; c < width; ++c)
                            merged[static_cast<std::size_t>(map[k]) * width + c] = rows[k * width + c];
                    for (std::size_t k = 0; k < merge24Points[si].size(); ++k) {
                        merged[k * width] = merge24Points[si][k].x;
                        merged[k * width + 1] = merge24Points[si][k].y;
                        merged[k * width + 2] = merge24Points[si][k].z;
                    }
                    rows = std::move(merged);
                }
            }
            if (!parallel::master()) continue;
            if (s.fmt.kind == Format::BoundaryData) {
                writeBoundaryData(s.name, field, rows, width, P);
                continue;
            }
            if (s.fmt.polyData() || (io::foundationDialect() && s.fmt.kind == Format::Raw)) {
                VtpArray arr{field, nc, {}};
                for (std::size_t i = 0; i < rows.size() / width; ++i) {
                    for (std::size_t c = 0; c < nc; ++c) arr.values.push_back(rows[i * width + 3 + c]);
                }
                const std::size_t si = static_cast<std::size_t>(&s - surfaces_.data());
                if (!s.fmt.polyData() && raw13Xyz[si].empty())
                    for (std::size_t i = 0; i < rows.size() / width; ++i)
                        for (std::size_t c = 0; c < 3; ++c) raw13Xyz[si].push_back(rows[i * width + c]);
                vtpArrays[si].push_back(std::move(arr));
                continue;
            }
            const fs::path path = dir / (field + "_" + s.name + ".raw");
            std::ofstream os(path);
            const std::size_t m = rows.size() / width;
            os << "# " << field << (s.interpolate ? "  POINT_DATA " : "  FACE_DATA ") << m << "\n";
            if (io::esiSince(2106)) {
                // (from v2106: "# x y z", two spaces, the names one space apart)
                os << "# x y z  ";
                if (nc == 1) {
                    os << field << "\n";
                } else {
                    os << field << "_x " << field << "_y " << field << "_z\n";
                }
            } else {
                os << "# x  y  z  ";
                if (nc == 1) {
                    os << field << "\n";
                } else {
                    os << field << "_x  " << field << "_y  " << field << "_z\n";
                }
            }
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t c = 0; c < width; ++c)
                    os << fmtG(rows[i * width + c], P) << (c + 1 < width ? " " : "\n");
            }
            if (log_) host_.log() << "    writing " << path.string() << "\n";
        }
    }
    if (io::foundationDialect() && parallel::master()) {
        for (std::size_t i = 0; i < surfaces_.size(); ++i) {
            const Surface& s = surfaces_[i];
            if (s.fmt.kind != Format::Raw || vtpArrays[i].empty()) continue;
            std::vector<VtpArray> arrays = std::move(vtpArrays[i]);
            vtpArrays[i].clear();
            const std::size_t m = raw13Xyz[i].size() / 3;
            if (m == 0 && !writeEmpty_) continue;
            const int cw = P + 7;
            const char* axis = s.interpolate ? "point" : "face";
            std::vector<std::string> names = {std::string(axis) + "_x", std::string(axis) + "_y",
                                              std::string(axis) + "_z"};
            for (const VtpArray& a : arrays) {
                if (a.nc == 1) {
                    names.push_back(a.name);
                } else {
                    for (const char* c : {"_x", "_y", "_z"}) names.push_back(a.name + c);
                }
            }
            const fs::path path = dir / (s.name + ".xy");
            std::ofstream os(path);
            os << "# ";
            for (std::size_t k = 0; k < names.size(); ++k) {
                if (k > 0) os << ' ';
                const std::size_t w = static_cast<std::size_t>(cw - (k == 0 ? 2 : 0));
                const std::string& nm = names[k];
                os << (nm.size() < w ? std::string(w - nm.size(), ' ') + nm : nm.substr(0, w - 3) + "...");
            }
            os << '\n' << std::setprecision(P);
            for (std::size_t r = 0; r < m; ++r) {
                for (std::size_t c = 0; c < 3; ++c) os << (c ? " " : "") << std::setw(cw) << raw13Xyz[i][r * 3 + c];
                for (const VtpArray& a : arrays)
                    for (std::size_t c = 0; c < a.nc; ++c) os << ' ' << std::setw(cw) << a.values[r * a.nc + c];
                os << '\n';
            }
            if (log_) host_.log() << "    writing " << path.string() << "\n";
        }
    }
    {
        for (std::size_t i = 0; i < surfaces_.size(); ++i) {
            const Surface& s = surfaces_[i];
            if (!s.fmt.polyData()) continue;
            std::vector<Vec3> points = s.geomPoints;
            std::vector<label> conn = s.conn, offsets = s.offsets;
            std::vector<label> pointMap;  // OpenFOAM 13 merge: old to new points
            bool firstWins = false;       // v2412: a merged point keeps its lowest original's values
            if (parallel::nRanks() > 1) {
                // Each processor's points and polygons in turn.
                std::vector<double> xyz;
                for (const Vec3& x : points) xyz.insert(xyz.end(), {x.x, x.y, x.z});
                std::size_t firstPoint = 0;
                xyz = gatherInOrder(xyz, 3, &firstPoint);
                points.clear();
                for (std::size_t k = 0; k < xyz.size(); k += 3) {
                    points.push_back(Vec3(static_cast<scalar>(xyz[k]), static_cast<scalar>(xyz[k + 1]),
                                          static_cast<scalar>(xyz[k + 2])));
                }
                std::size_t firstConn = 0;
                gatherInOrder(conn, 1, &firstConn);
                for (label& c : conn) c += static_cast<label>(firstPoint);
                for (label& o : offsets) o += static_cast<label>(firstConn);
                conn = gatherInOrder(conn, 1);
                offsets = gatherInOrder(offsets, 1);
                if (io::foundationDialect() && s.fmt.kind == Format::Vtk) {
                    const PolyMesh& mesh = host_.polyMesh();
                    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
                    for (const Vec3& x : mesh.points) {
                        const double c[3] = {static_cast<double>(x.x), static_cast<double>(x.y),
                                             static_cast<double>(x.z)};
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], c[k]);
                            hi[k] = std::max(hi[k], c[k]);
                        }
                    }
                    double span2 = 0;
                    for (int k = 0; k < 3; ++k) {
                        const double a = -parallel::max(static_cast<scalar>(-lo[k]));
                        const double b = parallel::max(static_cast<scalar>(hi[k]));
                        span2 += (b - a) * (b - a);
                    }
                    if (parallel::master()) pointMap = mergeSurfacePoints13(1e-10 * std::sqrt(span2), points, conn);
                } else if (esiMerge && parallel::master() && !merge24[i].empty()) {
                    // (point values were merged with their rows)
                    points = merge24Points[i];
                    for (label& c : conn) c = merge24[i][static_cast<std::size_t>(c)];
                }
            }
            if (!parallel::master()) continue;
            // Scalars, then vectors, each by name (as OpenFOAM v1912;
            // OpenFOAM 13 keeps the order of the fields list).
            std::vector<VtpArray> arrays = std::move(vtpArrays[i]);
            const bool listOrder = io::foundationDialect();
            if (!pointMap.empty() && s.interpolate) {
                // Point values follow their points (inplaceReorder).
                for (VtpArray& a : arrays) {
                    std::vector<double> v(points.size() * a.nc, 0.0);
                    for (std::size_t j = 0; j < pointMap.size(); ++j) {
                        const std::size_t k = firstWins ? pointMap.size() - 1 - j : j;
                        for (std::size_t c = 0; c < a.nc; ++c)
                            v[static_cast<std::size_t>(pointMap[k]) * a.nc + c] = a.values[k * a.nc + c];
                    }
                    a.values = std::move(v);
                }
            }
            std::stable_sort(arrays.begin(), arrays.end(), [listOrder](const VtpArray& a, const VtpArray& b) {
                return a.nc != b.nc ? a.nc < b.nc : !listOrder && a.name < b.name;
            });
            if ((s.iso || foundation_) && empty[i] && !writeEmpty_) continue;
            const Format& out = s.fmt;
            // surfaceWriter::adjustSurface: rotate about rotationCentre and
            // move by the origin (local -> global), then scale; vector
            // fields are rotated.
            if (out.rotate || out.translate || out.scale != 1) {
                const auto rot = [&](double x, double y, double z) {
                    return std::array<double, 3>{out.R[0] * x + out.R[1] * y + out.R[2] * z,
                                                 out.R[3] * x + out.R[4] * y + out.R[5] * z,
                                                 out.R[6] * x + out.R[7] * y + out.R[8] * z};
                };
                const bool centred = static_cast<double>(dot(out.centre, out.centre)) > 1e-150;
                for (Vec3& p : points) {
                    double x = p.x, y = p.y, z = p.z;
                    if (out.rotate) {
                        if (centred) {
                            x -= out.centre.x;
                            y -= out.centre.y;
                            z -= out.centre.z;
                        }
                        const auto r = rot(x, y, z);
                        x = r[0] + out.origin.x;
                        y = r[1] + out.origin.y;
                        z = r[2] + out.origin.z;
                        if (centred) {
                            x += out.centre.x;
                            y += out.centre.y;
                            z += out.centre.z;
                        }
                    } else if (out.translate) {
                        x += out.origin.x;
                        y += out.origin.y;
                        z += out.origin.z;
                    }
                    if (out.scale > 0 && out.scale != 1) {
                        x *= out.scale;
                        y *= out.scale;
                        z *= out.scale;
                    }
                    p = Vec3(static_cast<scalar>(x), static_cast<scalar>(y), static_cast<scalar>(z));
                }
                if (out.rotate)
                    for (VtpArray& a : arrays) {
                        if (a.nc != 3) continue;
                        for (std::size_t k = 0; k + 2 < a.values.size(); k += 3) {
                            const auto r = rot(a.values[k], a.values[k + 1], a.values[k + 2]);
                            for (int c = 0; c < 3; ++c) a.values[k + static_cast<std::size_t>(c)] = r[c];
                        }
                    }
            }
            if (s.fmt.kind == Format::Ensight) {
                if (offsets.empty()) continue;  // v1912 writes no empty surface (all processors' faces)
                EnsightSurfaceSeries& series = ensightSeries_[s.name];
                const long long generation = s.iso ? s.generation : s.builtGen;
                const bool meshChanged = series.geometryOf != generation;
                series.geometryOf = generation;
                const fs::path foDir = fs::path(host_.caseRef().dir()) / "postProcessing" / name_;
                writeEnsightSurface(foDir, s.name, host_.timeName(), host_.time(), P, s.fmt.ensightBinary,
                                    s.fmt.ensightCollate, s.interpolate, meshChanged, series, points, conn, offsets,
                                    arrays, io::esiSince(2012) || io::v2412Dialect());
                if (log_) host_.log() << "    writing " << (foDir / s.name).string() << "\n";
                continue;
            }
            if (io::foundationDialect() && s.fmt.kind == Format::Vtk) {
                const fs::path legacy = dir / (s.name + ".vtk");
                writeLegacyVtk13(legacy, points, conn, offsets, s.interpolate, arrays);
                if (log_) host_.log() << "    writing " << legacy.string() << "\n";
                continue;
            }
            const fs::path path = dir / (s.name + ".vtp");
            // v2412's surface writer (vtk::polyWriter) gives the connectivity
            // block a byte count four times too large (the data is right;
            // v2606 writes it right).
            // (the same in every release from v2006: checked v2006 to v2412)
            const bool esi2412 = io::esiSince(2006);
            // (and its ascii formatter puts 9 items on a line, v1912's 6)
            writeVtp(path, host_.timeName(), host_.time(), P, s.fmt.vtpAscii, points, conn, offsets, s.interpolate,
                     arrays, esi2412 && io::esiVersion() < 2606 ? 4 : 1, esi2412);
            if (log_) host_.log() << "    writing " << path.string() << "\n";
        }
    }
    if (log_) host_.log() << "\n";
}

}  // namespace vela::functionObjects
