// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Prism layers on wall patches: see include/vela/mesh/layer_addition.hpp.
#include "vela/mesh/layer_addition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>

#include "vela/core/case_local.hpp"

namespace vela::mesher {

namespace {

using D3 = std::array<double, 3>;
D3 sub(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
D3 add(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
D3 mul(double s, const D3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
D3 cross(const D3& a, const D3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// Face centre and area vector as checkMesh computes them (triangles about
// the point average, centres weighted by triangle area).
template <class V>
void faceGeom(const std::vector<D3>& pts, const V& v, D3& fc, D3& fa) {
    D3 avg{0, 0, 0};
    for (label q : v) avg = add(avg, pts[static_cast<std::size_t>(q)]);
    avg = mul(1.0 / static_cast<double>(v.size()), avg);
    D3 area{0, 0, 0}, cen{0, 0, 0};
    double wsum = 0;
    for (std::size_t k = 0; k < v.size(); ++k) {
        const D3& p0 = pts[static_cast<std::size_t>(v[k])];
        const D3& p1 = pts[static_cast<std::size_t>(v[(k + 1) % v.size()])];
        const D3 n = cross(sub(p0, avg), sub(p1, avg));
        const double w = std::sqrt(dot(n, n));
        area = add(area, mul(0.5, n));
        cen = add(cen, mul(w, mul(1.0 / 3.0, add(add(p0, p1), avg))));
        wsum += w;
    }
    fc = wsum > 0 ? mul(1.0 / wsum, cen) : avg;
    fa = area;
}

// A face's vertex list in a flat array.
struct VSpan {
    const label* b;
    std::size_t n;
    const label* begin() const { return b; }
    const label* end() const { return b + n; }
    std::size_t size() const { return n; }
    label operator[](std::size_t k) const { return b[k]; }
};

// The input mesh's faces, read in place.
struct MeshFaces {
    const PolyMesh* m = nullptr;
    std::vector<label> pat;  // patch of each boundary face, -1 inside
    std::size_t size() const { return m->owner.size(); }
    VSpan v(std::size_t f) const {
        return {m->face(static_cast<label>(f)), static_cast<std::size_t>(m->faceSize(static_cast<label>(f)))};
    }
    label own(std::size_t f) const { return m->owner[f]; }
    label nei(std::size_t f) const { return f < m->neighbour.size() ? m->neighbour[f] : -1; }
    label patch(std::size_t f) const { return pat[f]; }
};

// Faces as flat arrays, the vertex lists back to back: on meshes of
// millions of cells a vector per face costs about twice the memory.
struct FaceStore {
    std::vector<std::size_t> off{0};
    std::vector<label> vs;
    std::vector<label> o, n, pa;  // owner, neighbour (-1: boundary face of patch pa)
    std::size_t size() const { return o.size(); }
    VSpan v(std::size_t i) const { return {vs.data() + off[i], off[i + 1] - off[i]}; }
    label* vm(std::size_t i) { return vs.data() + off[i]; }
    label own(std::size_t i) const { return o[i]; }
    label nei(std::size_t i) const { return n[i]; }
    label patch(std::size_t i) const { return pa[i]; }
    void clear() {
        off.assign(1, 0);
        vs.clear();
        o.clear();
        n.clear();
        pa.clear();
    }
    void push(const label* b, std::size_t k, label ow, label ne, label p) {
        vs.insert(vs.end(), b, b + k);
        off.push_back(vs.size());
        o.push_back(ow);
        n.push_back(ne);
        pa.push_back(p);
    }
    void push(const std::vector<label>& q, label ow, label ne, label p) { push(q.data(), q.size(), ow, ne, p); }
    void push(VSpan q, label ow, label ne, label p) { push(q.b, q.n, ow, ne, p); }
    // Flips face i to the other side: same first vertex, reversed order.
    void flip(std::size_t i) {
        std::reverse(vs.begin() + static_cast<std::ptrdiff_t>(off[i]) + 1,
                     vs.begin() + static_cast<std::ptrdiff_t>(off[i + 1]));
        std::swap(o[i], n[i]);
    }
};

// Cells with a face pyramid that is not positive, seen from the
// volume-weighted cell centre (checkMesh's face pyramid test), with a
// face more non-orthogonal than the limit, or much smaller than a
// neighbour.
// The per-face work runs in parallel; sums over a cell's faces stay in
// face order, so the result does not depend on the thread count.
// Faces: the list's faces idx (all of them when idx is null).
template <class FL>
std::vector<char> badCells(const std::vector<D3>& pts, const FL& fl, const std::vector<std::size_t>* idx, label nCells,
                           double cosMaxNonOrtho, double maxVolumeRatio, double minFaceWeight) {
    const auto n = static_cast<std::size_t>(nCells);
    const std::size_t nF = idx ? idx->size() : fl.size();
    auto at = [&](std::size_t i) { return idx ? (*idx)[i] : i; };
    auto fv = [&](std::size_t i) { return fl.v(at(i)); };
    auto fown = [&](std::size_t i) { return fl.own(at(i)); };
    auto fnei = [&](std::size_t i) { return fl.nei(at(i)); };
    std::vector<D3> fc(nF), fa(nF);
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
    for (long long ii = 0; ii < static_cast<long long>(nF); ++ii) {
        const auto i = static_cast<std::size_t>(ii);
        faceGeom(pts, fv(i), fc[i], fa[i]);
    }
    std::vector<D3> est(n, D3{0, 0, 0});
    std::vector<int> nf(n, 0);
    for (std::size_t i = 0; i < nF; ++i) {
        for (label c : {fown(i), fnei(i)})
            if (c >= 0) {
                est[static_cast<std::size_t>(c)] = add(est[static_cast<std::size_t>(c)], fc[i]);
                ++nf[static_cast<std::size_t>(c)];
            }
    }
    for (std::size_t c = 0; c < n; ++c) est[c] = mul(1.0 / std::max(1, nf[c]), est[c]);
    std::vector<D3> cc(n, D3{0, 0, 0});
    std::vector<double> cv(n, 0.0);
    for (std::size_t i = 0; i < nF; ++i)
        for (int side = 0; side < 2; ++side) {
            const label c = side ? fnei(i) : fown(i);
            if (c < 0) continue;
            const auto k = static_cast<std::size_t>(c);
            const double pv = (side ? -1.0 : 1.0) * dot(fa[i], sub(fc[i], est[k])) / 3.0;
            cv[k] += pv;
            cc[k] = add(cc[k], mul(pv, add(mul(0.75, fc[i]), mul(0.25, est[k]))));
        }
    for (std::size_t c = 0; c < n; ++c) cc[c] = cv[c] > 0 ? mul(1.0 / cv[c], cc[c]) : est[c];
    std::vector<char> bad(n, 0);
    for (std::size_t c = 0; c < n; ++c) bad[c] = cv[c] <= 0 ? 1 : 0;
    // Face-centre decomposition tets that are not positive (checkMesh's
    // face tets): thinner layers do not help, so these cells (bit 2) lose
    // their layers at once.
    // Per face: the bits for its owner and its neighbour, OR-ed in after.
    std::vector<std::array<char, 2>> bits(nF, std::array<char, 2>{0, 0});
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
    for (long long ii = 0; ii < static_cast<long long>(nF); ++ii) {
        const auto i = static_cast<std::size_t>(ii);
        const VSpan v = fv(i);
        const label fiOwn = fown(i), fiNei = fnei(i);
        char& bo = bits[i][0];
        char& bn = bits[i][1];
        for (int side = 0; side < 2; ++side) {
            const label c = side ? fiNei : fiOwn;
            if (c < 0) continue;
            const auto k = static_cast<std::size_t>(c);
            const D3 h = sub(fc[i], cc[k]);
            for (std::size_t e = 0; e < v.size(); ++e) {
                const D3 tn = cross(sub(pts[static_cast<std::size_t>(v[e])], fc[i]),
                                    sub(pts[static_cast<std::size_t>(v[(e + 1) % v.size()])], fc[i]));
                if ((side ? -1.0 : 1.0) * dot(tn, h) <= 0) {
                    (side ? bn : bo) |= 2;
                    break;
                }
            }
        }
        const auto o = static_cast<std::size_t>(fiOwn);
        if (dot(fa[i], sub(fc[i], cc[o])) <= 0) bo |= 1;
        if (fiNei >= 0) {
            const auto q = static_cast<std::size_t>(fiNei);
            if (dot(fa[i], sub(fc[i], cc[q])) >= 0) bn |= 1;
            // Severe non-orthogonality (checkMesh warns above 70 degrees).
            const D3 d = sub(cc[q], cc[o]);
            const double dd = std::sqrt(dot(d, d)), aa = std::sqrt(dot(fa[i], fa[i]));
            if (dot(d, fa[i]) < cosMaxNonOrtho * dd * aa) {
                bo |= 4;
                bn |= 4;
            }
            // Interpolation weight (snappyHexMesh's minFaceWeight).
            const double dO = std::abs(dot(fa[i], sub(fc[i], cc[o]))), dN = std::abs(dot(fa[i], sub(cc[q], fc[i])));
            if (dO + dN > 0 && std::min(dO, dN) < minFaceWeight * (dO + dN)) {
                bo |= 8;
                bn |= 8;
            }
            // The smaller of two neighbours far apart in volume.
            if (cv[o] > 0 && cv[q] > 0 && std::max(cv[o], cv[q]) > maxVolumeRatio * std::min(cv[o], cv[q]))
                (cv[o] < cv[q] ? bo : bn) |= 16;
        }
    }
    for (std::size_t i = 0; i < nF; ++i) {
        bad[static_cast<std::size_t>(fown(i))] |= bits[i][0];
        if (fnei(i) >= 0) bad[static_cast<std::size_t>(fnei(i))] |= bits[i][1];
    }
    return bad;
}

// Faces between the same two cells (same orientation) as one polygon: the
// edges they share cancel and the rest chain into one loop. False if the
// outline is not a single loop.
bool joinOutline(const std::vector<VSpan>& fs, std::vector<label>& out) {
    std::map<std::pair<label, label>, int> edges;
    for (const VSpan& v : fs)
        for (std::size_t k = 0; k < v.size(); ++k) ++edges[{v[k], v[(k + 1) % v.size()]}];
    std::map<label, label> next;
    std::size_t n = 0;
    for (const auto& [e, c] : edges) {
        const auto tw = edges.find({e.second, e.first});
        const int left = c - (tw == edges.end() ? 0 : tw->second);
        if (left <= 0) continue;
        if (left > 1 || next.count(e.first)) return false;
        next[e.first] = e.second;
        ++n;
    }
    if (n < 3) return false;
    out.clear();
    const label start = next.begin()->first;
    label p = start;
    do {
        out.push_back(p);
        const auto it = next.find(p);
        if (it == next.end()) return false;
        p = it->second;
    } while (p != start && out.size() <= n);
    return out.size() == n && p == start;
}

}  // namespace

PolyMesh addLayers(const PolyMesh& mesh, const std::vector<char>& layered, const std::vector<double>& cellSize,
                   const LayerSettings& s, LayerStats& stats, const std::vector<std::array<double, 3>>* bottom) {
    if (s.nLayers < 1) throw std::runtime_error("addLayers: nLayers must be at least 1");
    if (s.expansionRatio <= 0) throw std::runtime_error("addLayers: expansionRatio must be positive");
    stats = LayerStats{};
    const double cosLimit = std::cos(s.maxNonOrtho * 3.14159265358979323846 / 180.0);
    const auto nPoints = static_cast<std::size_t>(mesh.nPoints());
    const auto nFaces = static_cast<std::size_t>(mesh.nFaces());
    const label nCells0 = mesh.nCells;

    std::vector<D3> P(nPoints);
    for (std::size_t p = 0; p < nPoints; ++p)
        P[p] = {static_cast<double>(mesh.points[p].x), static_cast<double>(mesh.points[p].y),
                static_cast<double>(mesh.points[p].z)};
    MeshFaces F;
    F.m = &mesh;
    F.pat.assign(nFaces, -1);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (label i = 0; i < mesh.patches[p].size; ++i)
            F.pat[static_cast<std::size_t>(mesh.patches[p].start + i)] = static_cast<label>(p);

    // Wall faces and points.
    std::vector<std::size_t> wall;
    std::vector<char> isWallPoint(nPoints, 0), fixed(nPoints, 0);
    std::vector<D3> normal(nPoints, D3{0, 0, 0});
    std::vector<double> areaSum(nPoints, 0.0), h(nPoints, 1e300);
    std::map<std::pair<label, label>, std::vector<std::size_t>> wallEdges;
    std::vector<D3> slideN(nPoints, D3{0, 0, 0});        // unit normal of the slide plane a point is on
    std::map<std::pair<label, label>, label> slideEdge;  // edges of slide faces -> patch
    for (std::size_t f = 0; f < nFaces; ++f) {
        if (F.nei(f) >= 0) continue;
        const bool lay = F.patch(f) >= 0 && static_cast<std::size_t>(F.patch(f)) < layered.size() &&
                         layered[static_cast<std::size_t>(F.patch(f))];
        if (!lay) {
            const bool slide = F.patch(f) >= 0 && static_cast<std::size_t>(F.patch(f)) < s.slidePatches.size() &&
                               s.slidePatches[static_cast<std::size_t>(F.patch(f))];
            if (!slide) {
                for (label q : F.v(f)) fixed[static_cast<std::size_t>(q)] = 1;
                continue;
            }
            D3 fc, fa;
            faceGeom(P, F.v(f), fc, fa);
            const double a = std::sqrt(dot(fa, fa));
            if (a <= 0) continue;
            for (std::size_t k = 0; k < F.v(f).size(); ++k) {
                const auto q = static_cast<std::size_t>(F.v(f)[k]);
                // A point on two slide planes (an edge of the box) stays.
                if (slideN[q][0] != 0 || slideN[q][1] != 0 || slideN[q][2] != 0) {
                    if (dot(slideN[q], fa) < 0.999 * a) fixed[q] = 1;
                } else {
                    slideN[q] = mul(1.0 / a, fa);
                }
                const label r = F.v(f)[(k + 1) % F.v(f).size()];
                slideEdge[{std::min(F.v(f)[k], r), std::max(F.v(f)[k], r)}] = F.patch(f);
            }
            continue;
        }
        wall.push_back(f);
        D3 fc, fa;
        faceGeom(P, F.v(f), fc, fa);
        const double a = std::sqrt(dot(fa, fa));
        const double hc = cellSize[static_cast<std::size_t>(F.own(f))];
        for (std::size_t k = 0; k < F.v(f).size(); ++k) {
            const auto q = static_cast<std::size_t>(F.v(f)[k]);
            isWallPoint[q] = 1;
            normal[q] = add(normal[q], fa);
            areaSum[q] += a;
            h[q] = std::min(h[q], hc);
            const label r = F.v(f)[(k + 1) % F.v(f).size()];
            wallEdges[{std::min(F.v(f)[k], r), std::max(F.v(f)[k], r)}].push_back(f);
        }
    }
    stats.wallFaces = wall.size();
    // Open or non-manifold edges of the layered region keep their points.
    for (const auto& [e, fs] : wallEdges)
        if (fs.size() != 2 && !(fs.size() == 1 && slideEdge.count(e)))
            fixed[static_cast<std::size_t>(e.first)] = fixed[static_cast<std::size_t>(e.second)] = 1;
    // Points on a slide plane grow along it.
    auto inPlane = [&](std::size_t p, const D3& v) {
        const D3& n = slideN[p];
        return sub(v, mul(dot(v, n), n));
    };
    for (std::size_t p = 0; p < nPoints; ++p)
        if (isWallPoint[p] && (slideN[p][0] != 0 || slideN[p][1] != 0 || slideN[p][2] != 0))
            normal[p] = inPlane(p, normal[p]);
    // Points whose wall faces face opposite ways (both sides of a thin part)
    // have no direction to grow in.
    for (std::size_t p = 0; p < nPoints; ++p) {
        if (!isWallPoint[p]) continue;
        const double m = std::sqrt(dot(normal[p], normal[p]));
        if (m < 0.3 * areaSum[p]) {
            fixed[p] = 1;
            continue;
        }
        normal[p] = mul(1.0 / m, normal[p]);
    }
    // A wall face far from a point's normal would fold over. Grown from
    // the surface, the column runs to the point's place on the real
    // surface instead (a mitred corner: between the faces' normals), and
    // the wrong-way test below checks it against every wall face.
    for (std::size_t f : wall) {
        D3 fc, fa;
        faceGeom(P, F.v(f), fc, fa);
        const double a = std::sqrt(dot(fa, fa));
        for (label q : F.v(f)) {
            const auto u = static_cast<std::size_t>(q);
            if (s.mitreEdges && bottom && std::isfinite((*bottom)[u][0])) continue;
            if (a > 0 && dot(fa, normal[u]) < 0.2 * a) fixed[u] = 1;
        }
    }
    // Points of cells that are already invalid stay where they are. Cut
    // cells with inverted face tets (bit 2) are common next to the wall:
    // they keep their layers, and only new tet errors count.
    const std::vector<char> bad0 = badCells(P, F, nullptr, nCells0, cosLimit, s.maxVolumeRatio, s.minFaceWeight);
    for (std::size_t f = 0; f < nFaces; ++f)
        for (label c : {F.own(f), F.nei(f)})
            if (c >= 0 && (bad0[static_cast<std::size_t>(c)] & ~2))
                for (label q : F.v(f)) fixed[static_cast<std::size_t>(q)] = 1;

    // Layer spacing: cumulative fraction of the total thickness at the top
    // of layer k (thinnest layer at the wall).
    const int N = s.nLayers;
    const double r = s.expansionRatio;
    std::vector<double> frac(static_cast<std::size_t>(N) + 1, 0.0);
    double geo = 0;  // sum of r^(k-1), k = 1..N
    for (int k = 1; k <= N; ++k) geo += std::pow(r, k - 1);
    for (int k = 1; k <= N; ++k)
        frac[static_cast<std::size_t>(k)] = frac[static_cast<std::size_t>(k) - 1] + std::pow(r, k - 1) / geo;
    frac[static_cast<std::size_t>(N)] = 1.0;
    const double totalRel = s.finalLayerThickness / std::pow(r, N - 1) * geo;

    // Target thickness, limited by the edges into the fluid.
    std::vector<double> t(nPoints, 0.0);
    std::vector<D3> top;          // grown from the surface: the points on the offset surface
    std::vector<char> grownFrom;  // ... and those that still have a column
    if (bottom) {
        // Grown from the surface: the wall drops to the real surface and
        // the columns fill the gap.
        if (bottom->size() != nPoints) throw std::runtime_error("addLayers: one bottom point per mesh point");
        // A point whose real surface is not behind every one of its wall
        // faces (the offset went the wrong way, or the faces fold) keeps
        // its place without layers, as do points that cannot move.
        top = P;
        grownFrom.assign(nPoints, 0);
        std::vector<char> wrongWay(nPoints, 0);
        for (std::size_t f : wall) {
            D3 fc, fa;
            faceGeom(P, F.v(f), fc, fa);
            for (label q : F.v(f)) {
                const auto u = static_cast<std::size_t>(q);
                const D3& b = (*bottom)[u];
                if (!std::isfinite(b[0])) continue;
                const D3 d = sub(P[u], b);
                // fa points out of the fluid, d into it.
                if (dot(fa, d) > -0.2 * std::sqrt(dot(fa, fa) * dot(d, d))) wrongWay[u] = 1;
            }
        }
        for (std::size_t p = 0; p < nPoints; ++p) {
            const D3& b = (*bottom)[p];
            if (!isWallPoint[p] || !std::isfinite(b[0])) continue;
            const D3 d = inPlane(p, sub(P[p], b));
            const double m = std::sqrt(dot(d, d));
            // Every wall point drops to the real surface; those that cannot
            // have a column (too thin, fixed, or the wrong way) without
            // one.
            P[p] = sub(P[p], d);
            grownFrom[p] = 2;
            if (fixed[p] || wrongWay[p] || m < s.minThickness * h[p]) continue;
            normal[p] = mul(-1.0 / m, d);
            t[p] = m;
            grownFrom[p] = 1;
        }
        // Points with no surface below (the domain box's sides, such as a
        // ground plane under a body, which the cut does not offset) grow
        // their layers into the fluid as without a surface: the box side
        // stays and the cells above it give way.
        std::vector<char> plain(nPoints, 0);
        for (std::size_t p = 0; p < nPoints; ++p)
            if (isWallPoint[p] && !fixed[p] && !std::isfinite((*bottom)[p][0])) {
                plain[p] = 1;
                t[p] = totalRel * h[p];
            }
        for (std::size_t fi = 0; fi < nFaces; ++fi) {
            const VSpan fv = F.v(fi);
            for (std::size_t k = 0; k < fv.size(); ++k) {
                const auto a = static_cast<std::size_t>(fv[k]);
                const auto b = static_cast<std::size_t>(fv[(k + 1) % fv.size()]);
                if (isWallPoint[a] == isWallPoint[b]) continue;
                const std::size_t w = isWallPoint[a] ? a : b, o = isWallPoint[a] ? b : a;
                if (!plain[w]) continue;
                const D3 d = sub(P[o], P[w]);
                t[w] = std::min(t[w], s.maxEdgeFraction * std::sqrt(dot(d, d)));
            }
        }
        for (std::size_t p = 0; p < nPoints; ++p)
            if (plain[p] && t[p] < s.minThickness * h[p]) t[p] = 0;
    }
    if (!bottom)
        for (std::size_t p = 0; p < nPoints; ++p)
            if (isWallPoint[p] && !fixed[p]) t[p] = totalRel * h[p];
    if (!bottom)
        for (std::size_t fi = 0; fi < nFaces; ++fi) {
            const VSpan fv = F.v(fi);
            for (std::size_t k = 0; k < fv.size(); ++k) {
                const auto a = static_cast<std::size_t>(fv[k]);
                const auto b = static_cast<std::size_t>(fv[(k + 1) % fv.size()]);
                if (isWallPoint[a] == isWallPoint[b]) continue;
                const std::size_t w = isWallPoint[a] ? a : b, o = isWallPoint[a] ? b : a;
                const D3 d = sub(P[o], P[w]);
                t[w] = std::min(t[w], s.maxEdgeFraction * std::sqrt(dot(d, d)));
            }
        }
    // Wall-edge neighbours, for the taper.
    std::vector<std::vector<std::size_t>> nbr(nPoints);
    for (const auto& [e, fs] : wallEdges) {
        (void)fs;
        nbr[static_cast<std::size_t>(e.first)].push_back(static_cast<std::size_t>(e.second));
        nbr[static_cast<std::size_t>(e.second)].push_back(static_cast<std::size_t>(e.first));
    }
    auto smooth = [&]() {
        for (int it = 0; it < s.nSmoothThickness; ++it) {
            std::vector<double> t2 = t;
            for (std::size_t p = 0; p < nPoints; ++p) {
                if (t[p] <= 0 || nbr[p].empty()) continue;
                double m = 0;
                for (std::size_t q : nbr[p]) m += t[q];
                m /= static_cast<double>(nbr[p].size());
                t2[p] = std::min(t[p], 0.5 * (t[p] + m));
            }
            t.swap(t2);
        }
        for (std::size_t p = 0; p < nPoints; ++p)
            if (t[p] > 0 && t[p] < s.minThickness * h[p]) t[p] = 0;
    };
    if (!bottom) smooth();

    // Builds the layered mesh for thicknesses t; cellPoints lists, per
    // changed cell, the wall points that moved in it.
    std::vector<D3> pts;
    FaceStore faces;
    label nCells = 0;
    std::vector<std::vector<std::size_t>> cellPoints;
    // Faces far from the walls: neither cell has a wall point or a face
    // neighbour that has one. The passes never change, join or check them,
    // so they are copied once and put back in their place at the end.
    std::vector<char> isFar(nFaces, 0);
    FaceStore far;
    std::vector<std::size_t> farSrc;  // input face of each far face (increasing)
    {
        std::vector<char> nearWall(static_cast<std::size_t>(nCells0), 0);
        for (std::size_t f = 0; f < nFaces; ++f) {
            bool w = false;
            for (label q : F.v(f))
                if (isWallPoint[static_cast<std::size_t>(q)]) {
                    w = true;
                    break;
                }
            if (!w) continue;
            nearWall[static_cast<std::size_t>(F.own(f))] = 1;
            if (F.nei(f) >= 0) nearWall[static_cast<std::size_t>(F.nei(f))] = 1;
        }
        std::vector<char> ring = nearWall;
        for (std::size_t f = 0; f < nFaces; ++f) {
            const label a = F.own(f), b = F.nei(f);
            if (b < 0) continue;
            if (nearWall[static_cast<std::size_t>(a)]) ring[static_cast<std::size_t>(b)] = 1;
            if (nearWall[static_cast<std::size_t>(b)]) ring[static_cast<std::size_t>(a)] = 1;
        }
        std::size_t nv = 0;
        for (std::size_t f = 0; f < nFaces; ++f) {
            if (ring[static_cast<std::size_t>(F.own(f))] || (F.nei(f) >= 0 && ring[static_cast<std::size_t>(F.nei(f))]))
                continue;
            isFar[f] = 1;
            farSrc.push_back(f);
            nv += F.v(f).size();
        }
        far.vs.reserve(nv);
        far.off.reserve(farSrc.size() + 1);
        far.o.reserve(farSrc.size());
        far.n.reserve(farSrc.size());
        far.pa.reserve(farSrc.size());
        for (std::size_t f : farSrc) {
            far.push(F.v(f), F.own(f), F.nei(f), F.patch(f));
            const std::size_t i = far.size() - 1;
            if (far.n[i] >= 0 && far.o[i] > far.n[i]) far.flip(i);
        }
    }
    std::vector<std::size_t> nearSrc;  // input face of each leading "other" face of faces
    auto build = [&]() {
        pts = P;
        faces.clear();
        nCells = nCells0;
        cellPoints.assign(static_cast<std::size_t>(nCells0), {});
        std::vector<label> first(nPoints, -1);  // id of level 1; levels 1..N consecutive
        for (std::size_t p = 0; p < nPoints; ++p) {
            if (t[p] <= 0) continue;
            first[p] = static_cast<label>(pts.size());
            for (int k = 1; k <= N; ++k)
                pts.push_back(sub(P[p], mul(t[p] * frac[static_cast<std::size_t>(k)], normal[p])));
        }
        auto lvl = [&](label p, int k) -> label {
            const label f0 = first[static_cast<std::size_t>(p)];
            return (k == 0 || f0 < 0) ? p : f0 + k - 1;
        };
        std::vector<char> isWallFace(nFaces, 0);
        for (std::size_t f : wall) isWallFace[f] = 1;
        // The other faces, their moved points renumbered (in parallel), then
        // the moved points listed per cell in face order.
        std::vector<std::size_t> other;
        other.reserve(nFaces);
        for (std::size_t f = 0; f < nFaces; ++f)
            if (!isWallFace[f] && !isFar[f]) other.push_back(f);
        nearSrc = other;
        {
            std::size_t nv = 0;
            for (std::size_t f : other) nv += F.v(f).size();
            faces.off.resize(other.size() + 1);
            faces.off[0] = 0;
            for (std::size_t i = 0; i < other.size(); ++i) faces.off[i + 1] = faces.off[i] + F.v(other[i]).size();
            // Room for the layer faces too, so growing never holds two
            // copies: per wall face its N + 1 rings, per wall edge N sides.
            std::size_t wv = 0;
            for (std::size_t f : wall) wv += F.v(f).size();
            const std::size_t nN = static_cast<std::size_t>(N);
            const std::size_t addF = wall.size() * (nN + 1) + wallEdges.size() * nN;
            faces.vs.reserve(nv + wv * (nN + 1) + 4 * wallEdges.size() * nN);
            faces.off.reserve(other.size() + addF + 1);
            faces.o.reserve(other.size() + addF);
            faces.n.reserve(other.size() + addF);
            faces.pa.reserve(other.size() + addF);
            faces.vs.resize(nv);
            faces.o.resize(other.size());
            faces.n.resize(other.size());
            faces.pa.resize(other.size());
        }
        std::vector<char> touched(other.size(), 0);
        const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
        for (long long ii = 0; ii < static_cast<long long>(other.size()); ++ii) {
            const auto i = static_cast<std::size_t>(ii);
            const std::size_t f = other[i];
            faces.o[i] = F.own(f);
            faces.n[i] = F.nei(f);
            faces.pa[i] = F.patch(f);
            label* g = faces.vm(i);
            const VSpan src = F.v(f);
            for (std::size_t k = 0; k < src.size(); ++k) {
                label q = src[k];
                if (first[static_cast<std::size_t>(q)] >= 0) {
                    touched[i] = 1;
                    q = lvl(q, N);
                }
                g[k] = q;
            }
        }
        for (std::size_t i = 0; i < other.size(); ++i) {
            if (!touched[i]) continue;
            const std::size_t f0 = other[i];
            for (label q : F.v(f0))
                if (first[static_cast<std::size_t>(q)] >= 0)
                    for (label c : {F.own(f0), F.nei(f0)})
                        if (c >= 0) cellPoints[static_cast<std::size_t>(c)].push_back(static_cast<std::size_t>(q));
        }
        // Cell of wall face f's layer k (1..N). With mixedFaceLayers 0 a
        // face with some points that do not move gets no layer cells: its
        // owner keeps the column above it and steps over the layer end.
        std::vector<label> layer0(nFaces, -1);  // first layer cell (layer k: +k-1)
        std::vector<char> grown(nFaces, 0);     // some point moved
        for (std::size_t f : wall) {
            bool any = false, all = true;
            for (label q : F.v(f)) {
                const bool m = first[static_cast<std::size_t>(q)] >= 0;
                any = any || m;
                all = all && m;
            }
            if (!any) {
                faces.push(F.v(f), F.own(f), F.nei(f), F.patch(f));
                continue;
            }
            grown[f] = 1;
            const label c0 = F.own(f);
            std::vector<std::size_t> moved;
            for (label q : F.v(f))
                if (first[static_cast<std::size_t>(q)] >= 0) moved.push_back(static_cast<std::size_t>(q));
            for (std::size_t q : moved) cellPoints[static_cast<std::size_t>(c0)].push_back(q);
            if (!all && s.mixedFaceLayers == 0) {
                faces.push(F.v(f), F.own(f), F.nei(f), F.patch(f));
                continue;
            }
            layer0[f] = nCells;
            nCells += N;
            for (int k = 0; k < N; ++k) cellPoints.push_back(moved);
            auto ring = [&](int k) {
                std::vector<label> v;
                for (label q : F.v(f)) v.push_back(lvl(q, k));
                return v;
            };
            // Top (shared with the shrunk cell), between layers, wall.
            faces.push(ring(N), c0, layer0[f] + N - 1, -1);
            for (int k = N - 1; k >= 1; --k) faces.push(ring(k), layer0[f] + k, layer0[f] + k - 1, -1);
            faces.push(ring(0), layer0[f], -1, F.patch(f));
        }
        auto cellOf = [&](std::size_t f, int k) { return layer0[f] >= 0 ? layer0[f] + k - 1 : F.own(f); };
        // Side faces, once per wall edge and layer.
        for (const auto& [e, fs] : wallEdges) {
            if (fs.size() != 2 || !grown[fs[0]] || !grown[fs[1]]) continue;
            // Edge direction as in the first face.
            const VSpan v = F.v(fs[0]);
            label a = e.first, b = e.second;
            for (std::size_t k = 0; k < v.size(); ++k)
                if (v[k] == e.second && v[(k + 1) % v.size()] == e.first) std::swap(a, b);
            for (int k = 1; k <= N; ++k) {
                std::vector<label> q{lvl(a, k - 1), lvl(a, k), lvl(b, k), lvl(b, k - 1)};
                std::vector<label> u;
                for (std::size_t i = 0; i < q.size(); ++i)
                    if (u.empty() || u.back() != q[i]) u.push_back(q[i]);
                while (u.size() > 1 && u.front() == u.back()) u.pop_back();
                if (u.size() < 3) continue;
                const label c1 = cellOf(fs[0], k), c2 = cellOf(fs[1], k);
                if (c1 != c2) faces.push(u, c1, c2, -1);
            }
        }
        // Side faces on slide planes, facing out of the plane.
        for (const auto& [e, fs] : wallEdges) {
            if (fs.size() != 1 || !grown[fs[0]]) continue;
            const auto se = slideEdge.find(e);
            if (se == slideEdge.end()) continue;
            const D3& n = slideN[static_cast<std::size_t>(e.first)];
            for (int k = 1; k <= N; ++k) {
                std::vector<label> q{lvl(e.first, k - 1), lvl(e.first, k), lvl(e.second, k), lvl(e.second, k - 1)};
                std::vector<label> u;
                for (std::size_t i = 0; i < q.size(); ++i)
                    if (u.empty() || u.back() != q[i]) u.push_back(q[i]);
                while (u.size() > 1 && u.front() == u.back()) u.pop_back();
                if (u.size() < 3) continue;
                D3 fc, fa;
                faceGeom(pts, u, fc, fa);
                if (dot(fa, n) < 0) std::reverse(u.begin(), u.end());
                faces.push(u, cellOf(fs[0], k), -1, se->second);
            }
        }
    };

    for (int pass = 0;; ++pass) {
        build();
        // Internal faces owner < neighbour; faces between the same two cells
        // (layer cells of two wall faces that share more than one edge) are
        // joined into one, or their cells lose their layers.
        const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
        for (long long ii = 0; ii < static_cast<long long>(faces.size()); ++ii) {
            const auto i = static_cast<std::size_t>(ii);
            if (faces.n[i] >= 0 && faces.o[i] > faces.n[i]) faces.flip(i);
        }
        // Cells the layers change: those with new or moved points. Only
        // they (and, for their centres, their neighbours) are checked.
        std::vector<char> act(static_cast<std::size_t>(nCells), 0);
        for (std::size_t c = 0; c < cellPoints.size(); ++c)
            if (!cellPoints[c].empty()) act[c] = 1;
        std::vector<char> changed(faces.size(), 0);
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
        for (long long ii = 0; ii < static_cast<long long>(faces.size()); ++ii) {
            const auto i = static_cast<std::size_t>(ii);
            for (label q : faces.v(i)) {
                const auto u = static_cast<std::size_t>(q);
                if (u >= nPoints || (bottom && grownFrom[u] == 2)) {
                    changed[i] = 1;
                    break;
                }
            }
        }
        for (std::size_t i = 0; i < faces.size(); ++i) {
            if (!changed[i]) continue;
            act[static_cast<std::size_t>(faces.o[i])] = 1;
            if (faces.n[i] >= 0) act[static_cast<std::size_t>(faces.n[i])] = 1;
        }
        std::vector<char> unjoinable(static_cast<std::size_t>(nCells), 0);
        {
            std::vector<std::tuple<label, label, std::size_t>> pairs;
            for (std::size_t i = 0; i < faces.size(); ++i)
                if (faces.n[i] >= 0 &&
                    (act[static_cast<std::size_t>(faces.o[i])] || act[static_cast<std::size_t>(faces.n[i])]))
                    pairs.emplace_back(faces.o[i], faces.n[i], i);
            std::sort(pairs.begin(), pairs.end());
            std::vector<char> drop(faces.size(), 0);
            std::unordered_map<std::size_t, std::vector<label>> repl;  // joined outlines
            bool any = false;
            for (std::size_t a = 0; a < pairs.size();) {
                std::size_t b = a + 1;
                while (b < pairs.size() && std::get<0>(pairs[b]) == std::get<0>(pairs[a]) &&
                       std::get<1>(pairs[b]) == std::get<1>(pairs[a]))
                    ++b;
                if (b - a >= 2) {
                    std::vector<VSpan> vs;
                    for (std::size_t k = a; k < b; ++k) vs.push_back(faces.v(std::get<2>(pairs[k])));
                    std::vector<label> joined;
                    if (joinOutline(vs, joined)) {
                        repl[std::get<2>(pairs[a])] = std::move(joined);
                        for (std::size_t k = a + 1; k < b; ++k) drop[std::get<2>(pairs[k])] = 1;
                        any = true;
                    } else {
                        unjoinable[static_cast<std::size_t>(std::get<0>(pairs[a]))] =
                            unjoinable[static_cast<std::size_t>(std::get<1>(pairs[a]))] = 1;
                    }
                }
                a = b;
            }
            if (any) {
                // Compacted: kept faces in order, joined ones with their new
                // outline (owner, neighbour and patch in place). Sizes and
                // places first, then the copy, in parallel.
                const std::size_t nf = faces.size();
                std::vector<char> hasRepl(nf, 0);
                for (const auto& [i, jv] : repl) hasRepl[i] = 1;
                std::vector<std::size_t> off2(nf + 1, 0), at(nf + 1, 0);
                for (std::size_t i = 0; i < nf; ++i) {
                    const std::size_t len = drop[i]      ? 0
                                            : hasRepl[i] ? repl.find(i)->second.size()
                                                         : faces.off[i + 1] - faces.off[i];
                    off2[i + 1] = off2[i] + len;
                    at[i + 1] = at[i] + (drop[i] ? 0 : 1);
                }
                const std::size_t w = at[nf];
                std::vector<label> vs2(off2[nf]);
                std::vector<std::size_t> offW(w + 1, 0);
                std::vector<label> o2(w), n2(w), pa2(w);
#pragma omp parallel for schedule(static) firstprivate(velaOmpFrame_)
                for (long long ii = 0; ii < static_cast<long long>(nf); ++ii) {
                    const auto i = static_cast<std::size_t>(ii);
                    if (drop[i]) continue;
                    const std::size_t k = at[i];
                    if (hasRepl[i]) {
                        const std::vector<label>& jv = repl.find(i)->second;
                        std::copy(jv.begin(), jv.end(), vs2.begin() + static_cast<std::ptrdiff_t>(off2[i]));
                    } else {
                        std::copy(faces.vs.begin() + static_cast<std::ptrdiff_t>(faces.off[i]),
                                  faces.vs.begin() + static_cast<std::ptrdiff_t>(faces.off[i + 1]),
                                  vs2.begin() + static_cast<std::ptrdiff_t>(off2[i]));
                    }
                    offW[k + 1] = off2[i + 1];
                    o2[k] = faces.o[i];
                    n2[k] = faces.n[i];
                    pa2[k] = faces.pa[i];
                }
                faces.o.swap(o2);
                faces.n.swap(n2);
                faces.pa.swap(pa2);
                faces.off.swap(offW);
                faces.vs.swap(vs2);
                std::vector<std::size_t> src2;
                src2.reserve(nearSrc.size());
                for (std::size_t i = 0; i < nearSrc.size(); ++i)
                    if (!drop[i]) src2.push_back(nearSrc[i]);
                nearSrc.swap(src2);
            }
        }
        // The faces of the changed cells and of their neighbours.
        std::vector<char> nbAct = act;
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (faces.n[i] >= 0) {
                if (act[static_cast<std::size_t>(faces.o[i])]) nbAct[static_cast<std::size_t>(faces.n[i])] = 1;
                if (act[static_cast<std::size_t>(faces.n[i])]) nbAct[static_cast<std::size_t>(faces.o[i])] = 1;
            }
        std::vector<std::size_t> near;
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (nbAct[static_cast<std::size_t>(faces.o[i])] ||
                (faces.n[i] >= 0 && nbAct[static_cast<std::size_t>(faces.n[i])]))
                near.push_back(i);
        // Joined faces can leave a cell with fewer than 4 faces (checkMesh's
        // illegal cells): those lose their layers too.
        {
            std::vector<int> nf(static_cast<std::size_t>(nCells), 0);
            for (std::size_t fi : near)
                for (label c : {faces.o[fi], faces.n[fi]})
                    if (c >= 0) ++nf[static_cast<std::size_t>(c)];
            for (std::size_t c = 0; c < nf.size(); ++c)
                if (act[c] && nf[c] < 4) unjoinable[c] = 1;
        }
        std::vector<char> bad = badCells(pts, faces, &near, nCells, cosLimit, s.maxVolumeRatio, s.minFaceWeight);
        for (std::size_t c = 0; c < bad.size(); ++c)
            if (!act[c]) bad[c] = 0;
        for (std::size_t c = 0; c < static_cast<std::size_t>(nCells0); ++c)
            if (bad0[c] & 2) bad[c] &= ~2;
        bool cleared = false;
        for (std::size_t c = 0; c < bad.size(); ++c)
            if (unjoinable[c]) {
                bad[c] = 1;
                for (std::size_t q : cellPoints[c])
                    if (t[q] > 0) {
                        t[q] = 0;
                        cleared = true;
                    }
            }
        // ... and where that cell is bad, the point goes back to the offset
        // surface, where the cell was meshed.
        if (bottom)
            for (std::size_t fi : near)
                if (bad[static_cast<std::size_t>(faces.o[fi])] ||
                    (faces.n[fi] >= 0 && bad[static_cast<std::size_t>(faces.n[fi])]))
                    for (label q : faces.v(fi)) {
                        const auto u = static_cast<std::size_t>(q);
                        if (u < nPoints && grownFrom[u] == 2) {
                            grownFrom[u] = 0;
                            P[u] = top[u];
                            cleared = true;
                        }
                    }
        std::vector<std::size_t> shrink;
        for (std::size_t c = 0; c < bad.size(); ++c)
            if (bad[c] & 2)
                for (std::size_t q : cellPoints[c])
                    if (t[q] > 0) {
                        t[q] = -t[q];  // cleared below, after halving
                        cleared = true;
                    }
        for (std::size_t c = 0; c < bad.size(); ++c)
            if (bad[c])
                for (std::size_t q : cellPoints[c])
                    if (t[q] > 0) shrink.push_back(q);
        if (shrink.empty() && !cleared) break;
        std::sort(shrink.begin(), shrink.end());
        shrink.erase(std::unique(shrink.begin(), shrink.end()), shrink.end());
        ++stats.shrinkPasses;
        // Late passes clear the wall-edge neighbours too, so a front of
        // newly tapered cells cannot keep the loop going.
        if (pass >= 12) {
            const int rings = pass >= 40 ? 3 : 1;
            std::size_t from = 0;
            for (int ring = 0; ring < rings; ++ring) {
                const std::size_t n0 = shrink.size();
                for (std::size_t i = from; i < n0; ++i)
                    for (std::size_t q : nbr[shrink[i]]) shrink.push_back(q);
                from = n0;
            }
        }
        // Last resort: no layers at all (cells that were bad before
        // layering have no moved points, so the loop then ends).
        if (pass >= 60) std::fill(t.begin(), t.end(), 0.0);
        for (std::size_t q : shrink) t[q] = pass < 12 ? 0.5 * t[q] : 0.0;
        for (std::size_t q : shrink)
            if (t[q] < s.minThickness * h[q]) t[q] = 0;
        for (double& x : t)
            if (x < 0) x = 0;
        // Grown from the surface, a column that goes leaves the wall on the
        // real surface: the cell above grows down to it.
        if (bottom)
            for (std::size_t p = 0; p < nPoints; ++p)
                if (grownFrom[p] == 1 && t[p] <= 0) grownFrom[p] = 2;
    }

    std::vector<label>().swap(F.pat);

    // The far faces go back in input order among the other faces, before
    // the wall and layer faces: seq lists the final order (top bit: far).
    constexpr std::size_t farBit = std::size_t{1} << (8 * sizeof(std::size_t) - 1);
    std::vector<std::size_t> seq;
    seq.reserve(faces.size() + far.size());
    {
        std::size_t a = 0, b = 0;
        const std::size_t nb = nearSrc.size();
        while (a < far.size() || b < nb) {
            if (b >= nb || (a < far.size() && farSrc[a] < nearSrc[b]))
                seq.push_back(farBit | a++);
            else
                seq.push_back(b++);
        }
        for (; b < faces.size(); ++b) seq.push_back(b);
    }
    auto store = [&](std::size_t k) -> const FaceStore& { return (k & farBit) ? far : faces; };
    auto idx = [&](std::size_t k) { return k & ~farBit; };
    auto fo = [&](std::size_t k) { return store(k).o[idx(k)]; };
    auto fn = [&](std::size_t k) { return store(k).n[idx(k)]; };
    auto fp = [&](std::size_t k) { return store(k).pa[idx(k)]; };

    // Statistics.
    double sumRel = 0;
    std::size_t moved = 0;
    for (std::size_t p = 0; p < nPoints; ++p) {
        if (!isWallPoint[p]) continue;
        if (t[p] > 0) {
            ++moved;
            sumRel += t[p] / h[p];
        } else {
            ++stats.collapsedPoints;
        }
    }
    stats.meanThickness = moved ? sumRel / static_cast<double>(moved) : 0.0;
    stats.layerCells = static_cast<std::size_t>(nCells - nCells0);
    stats.layeredFaces = stats.layerCells / static_cast<std::size_t>(N);

    // Assemble: internal faces upper-triangular, then boundary by patch.
    for (std::size_t i = 0; i < faces.size(); ++i)
        if (faces.n[i] >= 0 && faces.o[i] > faces.n[i]) faces.flip(i);
    std::vector<std::size_t> order(seq);
    std::vector<std::size_t>().swap(seq);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) {
        const label nx = fn(x), ny = fn(y);
        const bool pi = nx >= 0, qi = ny >= 0;
        if (pi != qi) return pi;
        if (pi) {
            const label ox = fo(x), oy = fo(y);
            return ox != oy ? ox < oy : nx < ny;
        }
        return fp(x) < fp(y);
    });
    PolyMesh m;
    m.nCells = nCells;
    std::vector<label> pointNew(pts.size(), -1);
    {
        // Sized up front: growing by doubling would briefly hold two copies.
        const std::size_t nv = faces.vs.size() + far.vs.size();
        std::size_t ni = 0;
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (faces.n[i] >= 0) ++ni;
        for (std::size_t i = 0; i < far.size(); ++i)
            if (far.n[i] >= 0) ++ni;
        m.points.reserve(pts.size());
        m.faceVertices.reserve(nv);
        m.faceOffsets.reserve(order.size() + 1);
        m.owner.reserve(order.size());
        m.neighbour.reserve(ni);
    }
    m.faceOffsets.push_back(0);
    for (std::size_t k : order) {
        const FaceStore& fs = store(k);
        const std::size_t i = idx(k);
        for (label p : fs.v(i)) {
            label& np = pointNew[static_cast<std::size_t>(p)];
            if (np < 0) {
                np = static_cast<label>(m.points.size());
                const D3& x = pts[static_cast<std::size_t>(p)];
                m.points.push_back(
                    Vec3{static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])});
            }
            m.faceVertices.push_back(np);
        }
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(fs.o[i]);
        if (fs.n[i] >= 0) m.neighbour.push_back(fs.n[i]);
    }
    label start = static_cast<label>(m.neighbour.size());
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        Patch pp = mesh.patches[p];
        pp.start = start;
        pp.size = 0;
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (faces.n[i] < 0 && faces.pa[i] == static_cast<label>(p)) ++pp.size;
        for (std::size_t i = 0; i < far.size(); ++i)
            if (far.n[i] < 0 && far.pa[i] == static_cast<label>(p)) ++pp.size;
        start += pp.size;
        m.patches.push_back(pp);
    }
    return m;
}

}  // namespace vela::mesher
