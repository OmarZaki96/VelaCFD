// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/hex_refinement.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>

#include "vela/core/host_parallel.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela {

namespace {

// Corners of the 6 faces of a hex with binary corner index i + 2j + 4k,
// ordered so that the normal points out of the cell (right-handed hex).
constexpr int kFaceCorners[6][4] = {
    {0, 4, 6, 2},  // i = 0
    {1, 3, 7, 5},  // i = 1
    {0, 1, 5, 4},  // j = 0
    {2, 6, 7, 3},  // j = 1
    {0, 2, 3, 1},  // k = 0
    {4, 5, 7, 6},  // k = 1
};

Vec3 tripleCheck(const Vec3& a, const Vec3& b) { return cross(a, b); }

// The 8 corners of a hexahedron given as each corner's 3 neighbours,
// in binary corner order i + 2j + 4k (right-handed).
// A sorted list of a corner's neighbours.
struct NbList {
    std::vector<label> v;
    std::vector<label>::const_iterator begin() const { return v.begin(); }
    std::vector<label>::const_iterator end() const { return v.end(); }
    std::size_t size() const { return v.size(); }
    std::size_t count(label q) const { return std::binary_search(v.begin(), v.end(), q) ? 1 : 0; }
};
// The corners of a cell and their neighbours, by ascending corner (the
// order of std::map<label, std::set<label>>), kept between cells.
struct FlatAdj {
    std::vector<std::pair<label, NbList>> e;
    std::size_t n = 0;
    void clear() { n = 0; }
    std::size_t size() const { return n; }
    // Corners must be added in ascending order.
    NbList& add(label k) {
        if (n == e.size()) e.emplace_back();
        e[n].first = k;
        e[n].second.v.clear();
        return e[n++].second;
    }
    void finish() {
        for (std::size_t i = 0; i < n; ++i) {
            auto& v = e[i].second.v;
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
        }
    }
    const std::pair<label, NbList>* begin() const { return e.data(); }
    const std::pair<label, NbList>* end() const { return e.data() + n; }
    const NbList& operator[](label k) const {
        const auto it =
            std::lower_bound(begin(), end(), k, [](const std::pair<label, NbList>& x, label y) { return x.first < y; });
        return it->second;
    }
};

template <class Adj>
std::array<label, 8> orderedAnchors(Adj& adj, const std::vector<Vec3>& points) {
    const auto common = [&](label a, label b, label not1) {
        for (label q : adj[a]) {
            if (q != not1 && adj[b].count(q)) return q;
        }
        return label(-1);
    };
    std::array<label, 8> a{};
    a[0] = adj.begin()->first;
    std::vector<label> nb(adj[a[0]].begin(), adj[a[0]].end());
    a[1] = nb[0];
    a[2] = nb[1];
    a[4] = nb[2];
    const Vec3 t = tripleCheck(points[a[1]] - points[a[0]], points[a[2]] - points[a[0]]);
    bool swapped = dot(t, points[a[4]] - points[a[0]]) < 0;
    const auto complete = [&] {
        if (swapped) std::swap(a[2], a[4]);
        a[3] = common(a[1], a[2], a[0]);
        a[5] = common(a[1], a[4], a[0]);
        a[6] = common(a[2], a[4], a[0]);
        for (label q : adj[a[3]]) {
            if (q != a[1] && q != a[2]) a[7] = q;
        }
    };
    complete();
    // At a strongly distorted corner the corner's triple product can have
    // the wrong sign: the hexahedron's volume (its faces outward by
    // kFaceCorners) decides.
    Vec3 mid{};
    for (label p : a) mid = mid + points[p];
    mid = mid / scalar(8);
    scalar vol = 0;
    for (const auto& fc : kFaceCorners) {
        const Vec3 c = scalar(0.25) * (points[a[fc[0]]] + points[a[fc[1]]] + points[a[fc[2]]] + points[a[fc[3]]]);
        for (int k = 0; k < 4; ++k) vol += dot(cross(points[a[fc[k]]] - c, points[a[fc[(k + 1) % 4]]] - c), c - mid);
    }
    if (vol < 0) {
        a[2] = nb[1];
        a[4] = nb[2];
        swapped = !swapped;
        complete();
    }
    return a;
}

}  // namespace

namespace {
// splitmix64 finaliser: the flat maps index by the low bits.
std::uint64_t mix64(std::uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ull;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebull;
    x ^= x >> 31;
    return x;
}
}  // namespace

std::size_t HexRefinement::KeyHash::operator()(const Key& k) const {
    const auto u = [](label v) { return static_cast<std::uint64_t>(static_cast<std::uint32_t>(v)); };
    return static_cast<std::size_t>(mix64(mix64((u(k[0]) << 32) | u(k[1])) ^ ((u(k[2]) << 32) | u(k[3]))));
}

std::size_t HexRefinement::EdgeHash::operator()(std::uint64_t k) const { return static_cast<std::size_t>(mix64(k)); }

std::uint64_t HexRefinement::edgeKey(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) |
           static_cast<std::uint64_t>(static_cast<std::uint32_t>(b));
}

HexRefinement::Key HexRefinement::sortedKey(label a, label b, label c, label d) {
    Key k{a, b, c, d};
    std::sort(k.begin(), k.end());
    return k;
}

HexRefinement::Key HexRefinement::polyKey(const std::vector<label>& v) const {
    if (v.size() == 4) return sortedKey(v[0], v[1], v[2], v[3]);
    if (v.size() == 3) return sortedKey(-1, v[0], v[1], v[2]);
    std::vector<label> s = v;
    std::sort(s.begin(), s.end());
    const auto it = polyFaces_.emplace(std::move(s), static_cast<label>(polyFaces_.size())).first;
    return Key{-3 - it->second, -2, -2, -2};
}

int HexRefinement::nLocalFaces(label cell) const {
    const label z = frozen_[static_cast<std::size_t>(cell)];
    return z < 0 ? 6 : static_cast<int>(frozenFaces_[static_cast<std::size_t>(z)].size());
}

void HexRefinement::faceCorners(label cell, int lf, std::vector<label>& out) const {
    out.clear();
    const label z = frozen_[static_cast<std::size_t>(cell)];
    if (z >= 0) {
        out = frozenFaces_[static_cast<std::size_t>(z)][static_cast<std::size_t>(lf)];
        return;
    }
    const auto& a = anchors_[static_cast<std::size_t>(cell)];
    for (int k = 0; k < 4; ++k) out.push_back(a[kFaceCorners[lf][k]]);
}

HexRefinement::Key HexRefinement::faceKey(const std::array<label, 8>& anchors, int lf) {
    return sortedKey(anchors[kFaceCorners[lf][0]], anchors[kFaceCorners[lf][1]], anchors[kFaceCorners[lf][2]],
                     anchors[kFaceCorners[lf][3]]);
}

HexRefinement::HexRefinement(const PolyMesh& mesh, bool polyFaces) {
    const label nCells = mesh.nCells;
    const label nFaces = mesh.nFaces();
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    for (label f = 0; f < nFaces; ++f) {
        cellFaces[mesh.owner[f]].push_back(f);
        if (f < mesh.nInternalFaces()) cellFaces[mesh.neighbour[f]].push_back(f);
    }
    anchors_.resize(static_cast<std::size_t>(nCells));
    frozen_.assign(static_cast<std::size_t>(nCells), -1);
    for (label c = 0; c < nCells; ++c) {
        const auto& cf = cellFaces[c];
        bool hex = cf.size() == 6;
        std::map<label, std::set<label>> adj;
        for (label f : cf) {
            const label n = mesh.faceSize(f);
            if (n != 4) hex = false;
            const label* v = mesh.face(f);
            for (label k = 0; k < n; ++k) {
                adj[v[k]].insert(v[(k + 1) % n]);
                adj[v[(k + 1) % n]].insert(v[k]);
            }
        }
        if (hex && adj.size() != 8) hex = false;
        if (hex) {
            for (const auto& [p, nb] : adj) {
                if (nb.size() != 3) hex = false;
            }
        }
        if (!hex) {
            // Protected: kept as it is, faces outward.
            std::vector<std::vector<label>> faces;
            for (label f : cf) {
                const label n = mesh.faceSize(f);
                if (n > 4 && !polyFaces) {
                    throw std::runtime_error("cell " + std::to_string(c) + " has a face of " + std::to_string(n) +
                                             " points (only hexahedra, prisms, pyramids and tetrahedra are supported)");
                }
                std::vector<label> v(mesh.face(f), mesh.face(f) + n);
                if (mesh.owner[f] != c) std::reverse(v.begin() + 1, v.end());
                faces.push_back(std::move(v));
            }
            frozen_[c] = static_cast<label>(frozenFaces_.size());
            frozenFaces_.push_back(std::move(faces));
            continue;
        }
        const std::array<label, 8> a = orderedAnchors(adj, mesh.points);
        anchors_[c] = a;
        for (int i = 0; i < 8; ++i) {
            for (int bit = 1; bit < 8; bit <<= 1) {
                if (i & bit) continue;
                const scalar e = mag(mesh.points[a[i | bit]] - mesh.points[a[i]]);
                if (level0Edge_ == 0 || e < level0Edge_) level0Edge_ = e;
            }
        }
    }
    mesh_.points = mesh.points;
    mesh_.patches = mesh.patches;
    mesh_.nCells = nCells;
    cellLevel_.assign(static_cast<std::size_t>(nCells), 0);
    pointLevel_.assign(mesh.points.size(), 0);
    cellSplit_.assign(static_cast<std::size_t>(nCells), -1);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            boundaryPatch_[polyKey(std::vector<label>(v, v + mesh.faceSize(f)))] = static_cast<label>(pi);
        }
    }
    // The starting mesh keeps its own face numbering (the fields read with
    // it are in that order); the first change renumbers.
    mesh_ = mesh;
    for (label f = 0; f < nFaces; ++f) {
        const label* v = mesh.face(f);
        meshFace_[polyKey(std::vector<label>(v, v + mesh.faceSize(f)))] = f;
    }
    // Cyclics (translational or rotational): the points of face k of one side and of its
    // partner, matched through the rigid transform.
    couplePartnerPatch_.assign(mesh.patches.size(), -1);
    // (OpenFOAM's default matchTolerance, 1e-4, of the edge length: a pipe
    // cut by a rotational cyclic is only round-off rotationally symmetric.)
    const scalar tol = scalar(1e-4) * level0Edge_;
    for (std::size_t a = 0; a < mesh.patches.size(); ++a) {
        const Patch& pa = mesh.patches[a];
        if (pa.type != "cyclic" && pa.type != "cyclicSlip") continue;
        label b = -1;
        for (std::size_t j = 0; j < mesh.patches.size(); ++j) {
            if (mesh.patches[j].name == pa.coupling.neighbourPatch) b = static_cast<label>(j);
        }
        if (b < 0) throw std::runtime_error("cyclic patch " + pa.name + " has no neighbourPatch");
        couplePartnerPatch_[a] = b;
        if (static_cast<label>(a) > b) continue;
        const Patch& pb = mesh.patches[static_cast<std::size_t>(b)];
        if (pa.size != pb.size)
            throw std::runtime_error("cyclic patches " + pa.name + " and " + pb.name + " differ in size");
        couples_.emplace_back(static_cast<label>(a), b);
        // The rigid transform taking the first side onto the second
        // (a translation, or a rotation of the face normals), from face 0.
        Tensor R{1, 0, 0, 0, 1, 0, 0, 0, 1};
        Vec3 t{};
        for (label k = 0; k < pa.size; ++k) {
            Vec3 ca, cb, sa, sb;
            faceCentreAndArea(mesh, pa.start + k, ca, sa);
            faceCentreAndArea(mesh, pb.start + k, cb, sb);
            if (k == 0) {
                R = rotationOnto(sa / mag(sa), -sb / mag(sb));
                const PatchCoupling& cp = pa.coupling;
                if (cp.transform == "rotational" && cp.hasRotationAngle && mag(cp.rotationAxis) > 0) {
                    // The stated rotation, in whichever sense takes this
                    // side's first face onto its partner's.
                    const Vec3 u = cp.rotationAxis / mag(cp.rotationAxis);
                    const auto about = [&](scalar deg) {
                        const scalar th = deg * scalar(M_PI) / 180, c = std::cos(th), s = std::sin(th);
                        return Tensor{
                            c + u.x * u.x * (1 - c),       u.x * u.y * (1 - c) - u.z * s, u.x * u.z * (1 - c) + u.y * s,
                            u.y * u.x * (1 - c) + u.z * s, c + u.y * u.y * (1 - c),       u.y * u.z * (1 - c) - u.x * s,
                            u.z * u.x * (1 - c) - u.y * s, u.z * u.y * (1 - c) + u.x * s, c + u.z * u.z * (1 - c)};
                    };
                    const Tensor Rp = about(cp.rotationAngle), Rm = about(-cp.rotationAngle);
                    const Vec3 o = cp.rotationCentre;
                    const scalar ep = mag(dot(Rp, ca - o) + o - cb), em = mag(dot(Rm, ca - o) + o - cb);
                    R = ep <= em ? Rp : Rm;
                }
                t = cb - dot(R, ca);
            }
            if (mag(dot(R, ca) + t - cb) > tol)
                throw std::runtime_error("cyclic patches " + pa.name + " and " + pb.name +
                                         " are not related by one rigid transform");
            const label* va = mesh.face(pa.start + k);
            const label* vb = mesh.face(pb.start + k);
            const label n = mesh.faceSize(pa.start + k);
            if (mesh.faceSize(pb.start + k) != n) throw std::runtime_error("cyclic faces differ in size");
            for (label i = 0; i < n; ++i) {
                label w = -1;
                for (label j = 0; j < n; ++j) {
                    if (mag(mesh.points[vb[j]] - (dot(R, mesh.points[va[i]]) + t)) <= tol) w = vb[j];
                }
                if (w < 0) throw std::runtime_error("cyclic patches " + pa.name + " and " + pb.name + " do not match");
                for (const auto& [x, y] : {std::pair<label, label>{va[i], w}, std::pair<label, label>{w, va[i]}}) {
                    const auto it = pointPartner_.find(x);
                    if (it != pointPartner_.end() && it->second != y)
                        throw std::runtime_error("a point on more than one cyclic coupling");
                    pointPartner_[x] = y;
                }
            }
        }
    }
}

HexRefinement::HexRefinement(const PolyMesh& mesh, const std::vector<label>& cellLevel,
                             const std::vector<label>& pointLevel) {
    const label nCells = mesh.nCells;
    const label nFaces = mesh.nFaces();
    const label nInt = mesh.nInternalFaces();
    if (static_cast<label>(cellLevel.size()) != nCells)
        throw std::runtime_error("cellLevel has " + std::to_string(cellLevel.size()) + " entries for " +
                                 std::to_string(nCells) + " cells");
    if (pointLevel.size() != mesh.points.size())
        throw std::runtime_error("pointLevel has " + std::to_string(pointLevel.size()) + " entries for " +
                                 std::to_string(mesh.points.size()) + " points");
    // (Processor patches are boundaries here: snappyHexMesh -parallel
    // restarts the engine on each rank's balanced mesh.)
    for (const Patch& p : mesh.patches) {
        if (p.type == "cyclic" || p.type == "cyclicAMI")
            throw std::runtime_error("patch " + p.name + ": coupled patches are not supported");
    }
    // A face's corners: its points of level <= the finer of its cells
    // (the anchors of the finer cell on it), in the face's order.
    std::vector<Key> fkey(static_cast<std::size_t>(nFaces));
    std::vector<label> corners;
    for (label f = 0; f < nFaces; ++f) {
        const label lev =
            f < nInt ? std::max(cellLevel[mesh.owner[f]], cellLevel[mesh.neighbour[f]]) : cellLevel[mesh.owner[f]];
        corners.clear();
        const label* v = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k)
            if (pointLevel[v[k]] <= lev) corners.push_back(v[k]);
        if (corners.size() != 4 && f >= nInt) {
            // A boundary face that is a part of its cell's split face: a
            // processor face whose cell across is one level finer, or a face
            // left by removing such a cell (its corners are those of the
            // finer level).
            corners.clear();
            for (label k = 0; k < mesh.faceSize(f); ++k)
                if (pointLevel[v[k]] <= lev + 1) corners.push_back(v[k]);
        }
        if (corners.size() != 4)
            throw std::runtime_error("face " + std::to_string(f) + " has " + std::to_string(corners.size()) +
                                     " anchor points (cells next to it are protected from refinement)");
        fkey[f] = polyKey(corners);
        if (!meshFace_.emplace(fkey[f], f).second)
            throw std::runtime_error("faces with the same anchor points (face " + std::to_string(f) + ")");
    }
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    for (label f = 0; f < nFaces; ++f) {
        cellFaces[mesh.owner[f]].push_back(f);
        if (f < nInt) cellFaces[mesh.neighbour[f]].push_back(f);
    }
    // Hanging points of an edge path a .. b: the midpoint is the point of
    // lowest level inside it, recursively.
    const std::function<void(const std::vector<label>&, std::size_t, std::size_t)> edgePath =
        [&](const std::vector<label>& path, std::size_t i0, std::size_t i1) {
            if (i1 <= i0 + 1) return;
            std::size_t m = i0 + 1;
            for (std::size_t i = i0 + 2; i < i1; ++i)
                if (pointLevel[path[i]] < pointLevel[path[m]]) m = i;
            const auto [it, added] = edgeMid_.emplace(edgeKey(path[i0], path[i1]), path[m]);
            if (!added && it->second != path[m]) throw std::runtime_error("an edge with two different midpoints");
            edgePath(path, i0, m);
            edgePath(path, m, i1);
        };
    anchors_.resize(static_cast<std::size_t>(nCells));
    frozen_.assign(static_cast<std::size_t>(nCells), -1);
    std::vector<std::pair<label, label>> link;
    std::vector<label> path;
    FlatAdj adj;
    for (label c = 0; c < nCells; ++c) {
        const label lev = cellLevel[c];
        if (cellFaces[c].size() < 6)
            throw std::runtime_error("cell " + std::to_string(c) + " has fewer than 6 faces (protected)");
        // Links between the corners of the cell's faces (consecutive
        // corners of a face, with the hanging points between them), as
        // sorted (point, linked point) pairs.
        link.clear();
        for (label f : cellFaces[c]) {
            const label n = mesh.faceSize(f);
            const label* v = mesh.face(f);
            label k0 = 0;
            while (!std::count(fkey[f].begin(), fkey[f].end(), v[k0])) ++k0;
            for (label i = 0; i < n;) {
                path.assign(1, v[(k0 + i) % n]);
                do {
                    ++i;
                    path.push_back(v[(k0 + i) % n]);
                } while (!std::count(fkey[f].begin(), fkey[f].end(), path.back()));
                edgePath(path, 0, path.size() - 1);
                link.emplace_back(path.front(), path.back());
                link.emplace_back(path.back(), path.front());
            }
        }
        std::sort(link.begin(), link.end());
        link.erase(std::unique(link.begin(), link.end()), link.end());
        const auto linked = [&](label p) {
            const auto lo = std::lower_bound(link.begin(), link.end(), std::pair<label, label>{p, -1});
            auto hi = lo;
            while (hi != link.end() && hi->first == p) ++hi;
            return std::make_pair(lo, hi);
        };
        // The anchors and their neighbours along the cell's edges: directly,
        // or through the midpoint of a split edge (a corner of a finer
        // face linked to exactly two anchors).
        adj.clear();
        for (std::size_t i = 0; i < link.size(); ++i)
            if ((i == 0 || link[i].first != link[i - 1].first) && pointLevel[link[i].first] <= lev)
                adj.add(link[i].first);
        if (adj.size() != 8)
            throw std::runtime_error("cell " + std::to_string(c) + " has " + std::to_string(adj.size()) +
                                     " anchor points (protected)");
        for (std::size_t ai = 0; ai < adj.size(); ++ai) {
            const label a = adj.e[ai].first;
            std::vector<label>& out = adj.e[ai].second.v;
            const auto [lo, hi] = linked(a);
            for (auto it = lo; it != hi; ++it) {
                const label x = it->second;
                if (pointLevel[x] <= lev) {
                    out.push_back(x);
                    continue;
                }
                label b = -1;
                const auto [lo2, hi2] = linked(x);
                for (auto jt = lo2; jt != hi2; ++jt) {
                    const label y = jt->second;
                    if (y != a && pointLevel[y] <= lev) b = b < 0 ? y : -2;
                }
                if (b < 0)
                    throw std::runtime_error("cell " + std::to_string(c) + ": a split edge without its two anchors");
                out.push_back(b);
                const auto [et, added] = edgeMid_.emplace(edgeKey(a, b), x);
                if (!added && et->second != x) throw std::runtime_error("an edge with two different midpoints");
            }
        }
        adj.finish();
        for (const auto& [p, nb] : adj)
            if (nb.size() != 3)
                throw std::runtime_error("cell " + std::to_string(c) + " is not a hexahedron of its anchor points");
        anchors_[c] = orderedAnchors(adj, mesh.points);
    }
    // Faces of the cells' anchor faces that are split: their centre (the
    // fourth corner of the part at a corner) and their parts.
    std::vector<std::vector<label>> pointFaces(mesh.points.size());  // corner -> faces
    for (label f = 0; f < nFaces; ++f)
        for (label p : fkey[f])
            if (p >= 0) pointFaces[static_cast<std::size_t>(p)].push_back(f);
    for (label c = 0; c < nCells; ++c) {
        const auto& a = anchors_[c];
        for (int lf = 0; lf < 6; ++lf) {
            const Key k = faceKey(a, lf);
            if (meshFace_.count(k) || faceChildren_.count(k)) continue;
            const int axis = lf / 2, side = lf % 2;
            const int b1 = axis == 0 ? 2 : 1, b2 = axis == 2 ? 2 : 4;
            const auto mid = [&](label p, label q) {
                const auto it = edgeMid_.find(edgeKey(p, q));
                if (it == edgeMid_.end())
                    throw std::runtime_error("cell " + std::to_string(c) + ": a split face with an unsplit edge");
                return it->second;
            };
            // The centre: from the part at the face's first corner.
            const int o0 = side << axis;
            const label p0 = a[o0], m1 = mid(p0, a[o0 ^ b1]), m2 = mid(p0, a[o0 ^ b2]);
            label centre = -1;
            for (const label pfi : pointFaces[static_cast<std::size_t>(p0)]) {
                const Key& fk = fkey[static_cast<std::size_t>(pfi)];
                if (std::find(fk.begin(), fk.end(), m1) == fk.end() || std::find(fk.begin(), fk.end(), m2) == fk.end())
                    continue;
                for (label q : fk)
                    if (q != p0 && q != m1 && q != m2) centre = q;
            }
            if (centre < 0)
                throw std::runtime_error("cell " + std::to_string(c) + ": a face is neither whole nor split");
            std::array<Key, 4> subs{};
            int n = 0;
            for (int o = 0; o < 8; ++o) {
                if (((o >> axis) & 1) != side) continue;
                subs[n++] = sortedKey(a[o], mid(a[o], a[o ^ b1]), centre, mid(a[o], a[o ^ b2]));
            }
            for (const Key& s : subs) {
                if (!meshFace_.count(s))
                    throw std::runtime_error("cell " + std::to_string(c) +
                                             ": a part of a split face is not a face (refinement levels differ by "
                                             "more than one across a face)");
            }
            faceMid_[k] = centre;
            faceChildren_[k] = subs;
            for (const Key& s : subs) faceParent_[s] = k;
        }
    }
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        for (label f = p.start; f < p.start + p.size; ++f) boundaryPatch_[fkey[f]] = static_cast<label>(pi);
    }
    // The shortest level-0 edge: an anchor edge of a level-l cell is 2^-l of it.
    for (label c = 0; c < nCells; ++c) {
        const auto& a = anchors_[c];
        for (int i = 0; i < 8; ++i)
            for (int bit = 1; bit < 8; bit <<= 1) {
                if (i & bit) continue;
                const scalar e = mag(mesh.points[a[i | bit]] - mesh.points[a[i]]) * std::ldexp(scalar(1), cellLevel[c]);
                if (level0Edge_ == 0 || e < level0Edge_) level0Edge_ = e;
            }
    }
    cellLevel_ = cellLevel;
    pointLevel_ = pointLevel;
    cellSplit_.assign(static_cast<std::size_t>(nCells), -1);
    couplePartnerPatch_.assign(mesh.patches.size(), -1);
    mesh_ = mesh;
    // Check: the mesh rebuilt from this description has the same faces.
    {
        HexRefinement copy = *this;
        copy.buildMesh();
        if (copy.mesh_.nFaces() != nFaces || copy.mesh_.nInternalFaces() != nInt)
            throw std::runtime_error("the mesh rebuilt from its anchors has " + std::to_string(copy.mesh_.nFaces()) +
                                     " faces, not " + std::to_string(nFaces));
        // Each face as (sorted points, owner, neighbour), the two lists
        // compared as sorted sets (flat records: no per-face allocation).
        const auto records = [&](const PolyMesh& m, std::vector<label>& buf, std::vector<std::size_t>& off) {
            buf.clear();
            off.assign(1, 0);
            buf.reserve(m.faceVertices.size() + 2 * static_cast<std::size_t>(nFaces));
            for (label f = 0; f < nFaces; ++f) {
                const std::size_t at = buf.size();
                buf.insert(buf.end(), m.face(f), m.face(f) + m.faceSize(f));
                std::sort(buf.begin() + static_cast<std::ptrdiff_t>(at), buf.end());
                buf.push_back(m.owner[f]);
                buf.push_back(f < nInt ? m.neighbour[f] : -1);
                off.push_back(buf.size());
            }
            std::vector<label> order(static_cast<std::size_t>(nFaces));
            for (label f = 0; f < nFaces; ++f) order[static_cast<std::size_t>(f)] = f;
            std::sort(order.begin(), order.end(), [&](label x, label y) {
                return std::lexicographical_compare(buf.begin() + static_cast<std::ptrdiff_t>(off[x]),
                                                    buf.begin() + static_cast<std::ptrdiff_t>(off[x + 1]),
                                                    buf.begin() + static_cast<std::ptrdiff_t>(off[y]),
                                                    buf.begin() + static_cast<std::ptrdiff_t>(off[y + 1]));
            });
            return order;
        };
        std::vector<label> bufA, bufB;
        std::vector<std::size_t> offA, offB;
        const std::vector<label> oa = records(mesh, bufA, offA), ob = records(copy.mesh_, bufB, offB);
        for (label i = 0; i < nFaces; ++i) {
            const std::size_t x = static_cast<std::size_t>(oa[static_cast<std::size_t>(i)]),
                              y = static_cast<std::size_t>(ob[static_cast<std::size_t>(i)]);
            if (!std::equal(bufA.begin() + static_cast<std::ptrdiff_t>(offA[x]),
                            bufA.begin() + static_cast<std::ptrdiff_t>(offA[x + 1]),
                            bufB.begin() + static_cast<std::ptrdiff_t>(offB[y]),
                            bufB.begin() + static_cast<std::ptrdiff_t>(offB[y + 1])))
                throw std::runtime_error("the mesh rebuilt from its anchors differs from the mesh");
        }
        // The face users the rebuild found are this description's too.
        users_ = std::move(copy.users_);
        usersValid_ = copy.usersValid_;
        usersEmpty_ = copy.usersEmpty_;
    }
}

bool HexRefinement::partnerKey(const Key& k, Key& out) const {
    for (int i = 0; i < 4; ++i) {
        if (k[i] < 0) {
            out[i] = -1;
            continue;
        }
        const auto it = pointPartner_.find(k[i]);
        if (it == pointPartner_.end()) return false;
        out[i] = it->second;
    }
    std::sort(out.begin(), out.end());
    return true;
}

void HexRefinement::linkPoints(label a, label b) {
    for (const auto& [x, y] : {std::pair<label, label>{a, b}, std::pair<label, label>{b, a}}) {
        const auto it = pointPartner_.find(x);
        if (it != pointPartner_.end() && it->second != y)
            throw std::runtime_error("hex refinement: inconsistent coupled points");
        pointPartner_[x] = y;
    }
}

void HexRefinement::forCoupledCells(const std::function<void(label, label)>& f) const {
    for (const auto& [a, b] : couples_) {
        const Patch& pa = mesh_.patches[static_cast<std::size_t>(a)];
        const Patch& pb = mesh_.patches[static_cast<std::size_t>(b)];
        for (label k = 0; k < pa.size; ++k) f(mesh_.owner[pa.start + k], mesh_.owner[pb.start + k]);
    }
}

void HexRefinement::appendEdge(label a, label b, std::vector<label>& out) const {
    const auto it = edgeMid_.find(edgeKey(a, b));
    if (it == edgeMid_.end()) return;
    const label m = it->second;
    appendEdge(a, m, out);
    out.push_back(m);
    appendEdge(m, b, out);
}

void HexRefinement::FaceUsers::erase(label c, int lf) {
    if (n > 2) throw std::runtime_error("hex refinement: a face is shared by more than two cells");
    for (int i = 0; i < n; ++i)
        if (u[static_cast<std::size_t>(i)] == std::make_pair(c, lf)) {
            if (i == 0 && n == 2) u[0] = u[1];
            --n;
            return;
        }
    throw std::runtime_error("hex refinement: a face user to remove is missing");
}

void HexRefinement::addCellUsers(label c) {
    if (frozen_[static_cast<std::size_t>(c)] < 0) {
        for (int lf = 0; lf < 6; ++lf) users_[faceKey(anchors_[static_cast<std::size_t>(c)], lf)].emplace_back(c, lf);
    } else {
        std::vector<label> corners;
        const int n = nLocalFaces(c);
        for (int lf = 0; lf < n; ++lf) {
            faceCorners(c, lf, corners);
            users_[polyKey(corners)].emplace_back(c, lf);
        }
    }
}

std::vector<HexRefinement::Key> HexRefinement::buildMesh() {
    const label nCells = static_cast<label>(anchors_.size());
    // The (cell, local face) users of each face key (kept between calls,
    // see users_), rebuilt when invalid or when too many entries are empty.
    if (!usersValid_ || usersEmpty_ > users_.size() / 2) {
        users_.clear();
        usersEmpty_ = 0;
        // Unique faces = (6 nCells + nBoundary) / 2; the boundary of the mesh
        // being replaced, each face split at most into 4, bounds nBoundary.
        users_.reserve(static_cast<std::size_t>(nCells) * 3 +
                       2 * static_cast<std::size_t>(mesh_.nFaces() - mesh_.nInternalFaces()));
        for (label c = 0; c < nCells; ++c) addCellUsers(c);
        usersValid_ = true;
    }
    KeyMap<FaceUsers>& users = users_;
    // A key with users (entries emptied by refine() count as absent).
    const auto used = [&](const Key& k) {
        const auto it = users.find(k);
        return it != users.end() && it->second.n > 0;
    };
    std::vector<label> corners;
    struct Face {
        label owner, neighbour, patch;
        label cell;  // the cell whose corners give the polygon
        int lf;
        bool reverse;
        label rank = std::numeric_limits<label>::max();
    };
    // A face's key, from its cell and local face (not stored: millions of
    // faces).
    std::vector<label> kc;
    const auto keyOf = [&](const Face& f) -> Key {
        if (f.lf >= 0) {
            if (frozen_[f.cell] < 0) return faceKey(anchors_[f.cell], f.lf);
            faceCorners(f.cell, f.lf, kc);
            return polyKey(kc);
        }
        const int lf = (-2 - f.lf) / 4, i = (-2 - f.lf) % 4;
        faceCorners(f.cell, lf, kc);
        const label p = kc[i], q = kc[(i + 1) % 4], r = kc[(i + 3) % 4];
        return sortedKey(p, edgeMid_.at(edgeKey(p, q)), faceMid_.at(polyKey(kc)), edgeMid_.at(edgeKey(r, p)));
    };
    std::vector<Face> faces;
    faces.reserve(users.size());
    for (const auto& [key, us] : users) {
        if (us.size() == 0) continue;
        if (us.size() == 2) {
            const auto& a = us[0].first < us[1].first ? us[0] : us[1];
            const auto& b = us[0].first < us[1].first ? us[1] : us[0];
            faces.push_back({a.first, b.first, -1, a.first, a.second, false});
            continue;
        }
        if (us.size() != 1) throw std::runtime_error("hex refinement: a face is shared by more than two cells");
        const auto [c, lf] = us[0];
        const auto ch = faceChildren_.find(key);
        const auto bp = boundaryPatch_.find(key);
        if (ch != faceChildren_.end() && bp == boundaryPatch_.end() && frozen_[c] < 0) {
            // A split face: the finer cells emit their parts; parts whose
            // finer cell was removed are boundary faces of this cell.
            std::vector<label> cc;
            faceCorners(c, lf, cc);
            const auto fmIt = faceMid_.find(key);
            int nUsed = 0, nExposed = 0;
            for (const Key& sub : ch->second) {
                if (used(sub))
                    ++nUsed;
                else if (boundaryPatch_.count(sub))
                    ++nExposed;
            }
            if (nUsed == 4) continue;
            // Without exposed parts (no cells removed) a split face keeps
            // the rules below.
            if (nExposed > 0) {
                if (fmIt == faceMid_.end()) throw std::runtime_error("hex refinement: split face without its centre");
                for (int i = 0; i < 4; ++i) {
                    const label p = cc[i], q = cc[(i + 1) % 4], r = cc[(i + 3) % 4];
                    const auto e1 = edgeMid_.find(edgeKey(p, q)), e2 = edgeMid_.find(edgeKey(r, p));
                    if (e1 == edgeMid_.end() || e2 == edgeMid_.end())
                        throw std::runtime_error("hex refinement: split face without its edge points");
                    const Key sub = sortedKey(p, e1->second, fmIt->second, e2->second);
                    if (used(sub)) continue;
                    const auto sp = boundaryPatch_.find(sub);
                    if (sp == boundaryPatch_.end())
                        throw std::runtime_error("unmatched face part of cell " + std::to_string(c));
                    faces.push_back({c, -1, sp->second, c, -2 - (4 * lf + i), false});
                }
                continue;
            }
        }
        if (ch != faceChildren_.end() && used(ch->second[0])) continue;  // the finer side emits
        if (bp != boundaryPatch_.end()) {
            // A processor face split by the other side: its parts.
            if (ch != faceChildren_.end() && static_cast<std::size_t>(bp->second) < externalPatch_.size() &&
                externalPatch_[static_cast<std::size_t>(bp->second)] &&
                (unrefineUsed_.empty() || unrefineUsed_[static_cast<std::size_t>(faceMid_.at(key))])) {
                // (each part in its own patch: removing cells may have
                // exposed some of them)
                faceCorners(c, lf, corners);
                const label fm = faceMid_.at(key);
                for (int i = 0; i < 4; ++i) {
                    const label p = corners[static_cast<std::size_t>(i)],
                                q = corners[static_cast<std::size_t>((i + 1) % 4)],
                                r = corners[static_cast<std::size_t>((i + 3) % 4)];
                    const Key sub = sortedKey(p, edgeMid_.at(edgeKey(p, q)), fm, edgeMid_.at(edgeKey(r, p)));
                    if (used(sub)) continue;
                    const auto sp = boundaryPatch_.find(sub);
                    faces.push_back(
                        {c, -1, sp == boundaryPatch_.end() ? bp->second : sp->second, c, -2 - (4 * lf + i), false});
                }
                continue;
            }
            // A coupled face whose partner is split: its parts.
            if (ch != faceChildren_.end() && couplePartnerPatch_[static_cast<std::size_t>(bp->second)] >= 0) {
                Key pk;
                const auto pch = partnerKey(key, pk) ? faceChildren_.find(pk) : faceChildren_.end();
                if (pch != faceChildren_.end() && used(pch->second[0])) {
                    // Part i: corner i, the edge midpoints next to it and the
                    // face centre (lf encodes the face and the part).
                    for (int i = 0; i < 4; ++i) faces.push_back({c, -1, bp->second, c, -2 - (4 * lf + i), false});
                    continue;
                }
            }
            faces.push_back({c, -1, bp->second, c, lf, false});
            continue;
        }
        const auto par = faceParent_.find(key);
        const auto coarse = par == faceParent_.end() ? users.end() : users.find(par->second);
        if (coarse == users.end() || coarse->second.size() != 1) {  // an emptied entry has size 0
            throw std::runtime_error("hex refinement: unmatched face of cell " + std::to_string(c));
        }
        const label n = coarse->second[0].first;
        if (c < n) {
            faces.push_back({c, n, -1, c, lf, false});
        } else {
            faces.push_back({n, c, -1, c, lf, true});
        }
    }
    for (Face& f : faces) {
        if (f.neighbour >= 0) continue;
        const auto r = boundaryRank_.find(keyOf(f));
        if (r != boundaryRank_.end()) f.rank = r->second;
    }
    const auto faceLess = [&](const Face& x, const Face& y) {
        const bool xi = x.neighbour >= 0, yi = y.neighbour >= 0;
        if (xi != yi) return xi;
        if (xi) return x.owner != y.owner ? x.owner < y.owner : x.neighbour < y.neighbour;
        if (x.patch != y.patch) return x.patch < y.patch;
        if (x.rank != y.rank) return x.rank < y.rank;
        if (x.owner != y.owner) return x.owner < y.owner;
        if (x.lf != y.lf) return x.lf < y.lf;
        const Key kx = keyOf(x);
        return kx < keyOf(y);
    };
    {
        // Internal faces by owner (counting) then neighbour: with no two
        // faces between the same cells that is the only order faceLess
        // gives, so the result is the sort's. Otherwise the sort, on the
        // list as it was. In place (labels only, no second face list).
        std::vector<label> start(static_cast<std::size_t>(nCells) + 1, 0);
        std::size_t nInt = 0;
        for (const Face& f : faces)
            if (f.neighbour >= 0) {
                ++start[static_cast<std::size_t>(f.owner) + 1];
                ++nInt;
            }
        for (label c = 0; c < nCells; ++c) start[c + 1] += start[c];
        bool unique = true;
        {
            std::vector<label> nbr(nInt), at(start.begin(), start.end() - 1);
            for (const Face& f : faces)
                if (f.neighbour >= 0) nbr[static_cast<std::size_t>(at[f.owner]++)] = f.neighbour;
            for (label c = 0; c < nCells && unique; ++c) {
                const auto b = nbr.begin() + start[c], e = nbr.begin() + start[c + 1];
                std::sort(b, e);
                if (std::adjacent_find(b, e) != e) unique = false;
            }
        }
        if (unique) {
            const auto mid = std::partition(faces.begin(), faces.end(), [](const Face& f) { return f.neighbour >= 0; });
            std::vector<label> dest(nInt);  // the place of face i
            {
                std::vector<label> at(start.begin(), start.end() - 1);
                for (std::size_t i = 0; i < nInt; ++i) dest[i] = at[faces[i].owner]++;
            }
            for (std::size_t i = 0; i < nInt; ++i) {
                while (dest[i] != static_cast<label>(i)) {
                    const std::size_t d = static_cast<std::size_t>(dest[i]);
                    std::swap(faces[i], faces[d]);
                    std::swap(dest[i], dest[d]);
                }
            }
            for (label c = 0; c < nCells; ++c)
                std::sort(faces.begin() + start[c], faces.begin() + start[c + 1],
                          [](const Face& x, const Face& y) { return x.neighbour < y.neighbour; });
            std::sort(mid, faces.end(), faceLess);
        } else {
            std::sort(faces.begin(), faces.end(), faceLess);
        }
    }
    // The second patch of each cyclic pair follows the first face by face.
    for (const auto& [pa, pb] : couples_) {
        KeyMap<std::size_t> rank;
        std::size_t b0 = faces.size(), b1 = 0;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            if (faces[i].neighbour >= 0) continue;
            if (faces[i].patch == pa) rank[keyOf(faces[i])] = rank.size();
            if (faces[i].patch == pb) {
                b0 = std::min(b0, i);
                b1 = i + 1;
            }
        }
        if (b1 <= b0) continue;
        std::vector<std::pair<std::size_t, Face>> seg;
        for (std::size_t i = b0; i < b1; ++i) {
            Key pk;
            if (!partnerKey(keyOf(faces[i]), pk) || !rank.count(pk))
                throw std::runtime_error("hex refinement: a cyclic face without its partner (owner " +
                                         std::to_string(faces[i].owner) + ", lf " + std::to_string(faces[i].lf) + ")");
            seg.emplace_back(rank.at(pk), faces[i]);
        }
        if (seg.size() != rank.size()) throw std::runtime_error("hex refinement: cyclic patches differ in size");
        std::sort(seg.begin(), seg.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        for (std::size_t i = b0; i < b1; ++i) faces[i] = seg[i - b0].second;
    }
    mesh_.nCells = nCells;
    {
        std::size_t nInternal = 0;
        for (const Face& f : faces) nInternal += f.neighbour >= 0 ? 1 : 0;
        // Fresh arrays sized up front (growing by doubling would hold two
        // copies at once).
        std::vector<label>().swap(mesh_.faceVertices);
        std::vector<label>().swap(mesh_.owner);
        std::vector<label>().swap(mesh_.neighbour);
        mesh_.faceOffsets.assign(1, 0);
        mesh_.faceOffsets.reserve(faces.size() + 1);
        mesh_.faceVertices.reserve(4 * faces.size());
        mesh_.owner.reserve(faces.size());
        mesh_.neighbour.reserve(nInternal);
    }
    meshFace_.clear();
    meshFace_.reserve(faces.size());
    std::vector<Key> keys;
    keys.reserve(faces.size());
    std::vector<label> poly;
    KeyMap<label> firstPoint;  // first patch of a cyclic pair: first point per face
    for (auto& pt : mesh_.patches) pt.size = 0;
    // A face's polygon: its corners with the edge midpoints between them,
    // started where OpenFOAM starts it. Reads only, so faces can be built
    // on several threads (cyclic patches, which pair faces up, stay serial).
    // polyKey without inserting (every polygon was keyed above), so it can
    // run on several threads.
    const auto knownKey = [&](const std::vector<label>& v) -> Key {
        if (v.size() <= 4) return polyKey(v);
        std::vector<label> s(v);
        std::sort(s.begin(), s.end());
        return Key{-3 - polyFaces_.at(s), -2, -2, -2};
    };
    const auto facePolygon = [&](const Face& f, Key& fkey, std::vector<label>& out, std::vector<label>& cs,
                                 std::vector<label>& scratch) {
        out.clear();
        if (f.lf >= 0) {
            faceCorners(f.cell, f.lf, cs);
            fkey = frozen_[f.cell] < 0 ? faceKey(anchors_[f.cell], f.lf) : knownKey(cs);
        } else {
            const int lf = (-2 - f.lf) / 4, i = (-2 - f.lf) % 4;
            faceCorners(f.cell, lf, scratch);
            const label p = scratch[i], q = scratch[(i + 1) % 4], r = scratch[(i + 3) % 4];
            const label e1 = edgeMid_.at(edgeKey(p, q)), fm = faceMid_.at(knownKey(scratch)),
                        e2 = edgeMid_.at(edgeKey(r, p));
            fkey = sortedKey(p, e1, fm, e2);
            cs = {p, e1, fm, e2};
        }
        const std::size_t nc = cs.size();
        for (std::size_t k = 0; k < nc; ++k) {
            const label p = cs[k], q = cs[(k + 1) % nc];
            out.push_back(p);
            appendEdge(p, q, out);
        }
        if (f.reverse) std::reverse(out.begin() + 1, out.end());
        // Start where OpenFOAM starts it: the face's old start, or for a
        // part of a split face its corner of the old face (the corner of
        // lowest level).
        label start = -1;
        const auto fc = firstCorner_.find(fkey);
        if (fc != firstCorner_.end()) {
            start = fc->second;
        } else if (faceParent_.count(fkey)) {
            label lowest = std::numeric_limits<label>::max();
            for (label q : fkey) {
                if (q >= 0 && pointLevel_[q] < lowest) {
                    lowest = pointLevel_[q];
                    start = q;
                }
            }
        }
        const auto it = start >= 0 ? std::find(out.begin(), out.end(), start) : out.end();
        if (it != out.end()) std::rotate(out.begin(), it, out.end());
    };
    const auto emit = [&](const Face& f, const Key& fkey, const label* pv, std::size_t np) {
        const label fi = static_cast<label>(mesh_.owner.size());
        mesh_.faceVertices.insert(mesh_.faceVertices.end(), pv, pv + np);
        mesh_.faceOffsets.push_back(static_cast<label>(mesh_.faceVertices.size()));
        mesh_.owner.push_back(f.owner);
        if (f.neighbour >= 0) {
            mesh_.neighbour.push_back(f.neighbour);
        } else {
            Patch& pt = mesh_.patches[f.patch];
            if (pt.size == 0) pt.start = fi;
            ++pt.size;
        }
        meshFace_[fkey] = fi;
        keys.push_back(fkey);
    };
    if (couples_.empty()) {
        // Contiguous chunks of faces, each into its own buffers, joined in
        // order.
        const std::size_t nf = faces.size();
        const label nChunks = std::max<label>(1, std::min<label>(4 * hostThreads(), static_cast<label>(nf / 2048)));
        struct Chunk {
            std::vector<Key> keys;
            std::vector<label> sizes, verts;
        };
        std::vector<Chunk> chunks(static_cast<std::size_t>(nChunks));
        hostParallelFor(
            nChunks,
            [&](label t) {
                Chunk& ch = chunks[static_cast<std::size_t>(t)];
                const std::size_t b = nf * static_cast<std::size_t>(t) / static_cast<std::size_t>(nChunks);
                const std::size_t e = nf * static_cast<std::size_t>(t + 1) / static_cast<std::size_t>(nChunks);
                ch.keys.resize(e - b);
                ch.sizes.resize(e - b);
                ch.verts.reserve(4 * (e - b));
                std::vector<label> out, cs, scratch;
                for (std::size_t k = b; k < e; ++k) {
                    facePolygon(faces[k], ch.keys[k - b], out, cs, scratch);
                    ch.sizes[k - b] = static_cast<label>(out.size());
                    ch.verts.insert(ch.verts.end(), out.begin(), out.end());
                }
            },
            1);
        std::size_t k = 0;
        for (const Chunk& ch : chunks) {
            const label* pv = ch.verts.data();
            for (std::size_t j = 0; j < ch.keys.size(); ++j, ++k) {
                emit(faces[k], ch.keys[j], pv, static_cast<std::size_t>(ch.sizes[j]));
                pv += ch.sizes[j];
            }
        }
    } else {
        std::vector<label> scratch;
        for (const Face& f : faces) {
            Key fkey;
            facePolygon(f, fkey, poly, corners, scratch);
            // Cyclic faces: the second patch's face starts at the partner of
            // the first point of its partner face (OpenFOAM's point coupling).
            if (f.neighbour < 0) {
                const label pp = couplePartnerPatch_[static_cast<std::size_t>(f.patch)];
                if (pp >= 0 && pp > f.patch) {
                    firstPoint[fkey] = poly[0];
                } else if (pp >= 0) {
                    Key pk;
                    if (!partnerKey(fkey, pk) || !firstPoint.count(pk))
                        throw std::runtime_error("hex refinement: a cyclic face without its partner");
                    const auto it = std::find(poly.begin(), poly.end(), pointPartner_.at(firstPoint.at(pk)));
                    if (it == poly.end()) throw std::runtime_error("hex refinement: cyclic faces do not match");
                    std::rotate(poly.begin(), it, poly.end());
                }
            }
            emit(f, fkey, poly.data(), poly.size());
        }
    }
    // Empty patches start where the previous patch ends.
    label next = mesh_.nInternalFaces();
    for (auto& pt : mesh_.patches) {
        if (pt.size == 0) pt.start = next;
        next = pt.start + pt.size;
    }
    return keys;
}

void HexRefinement::rankBoundaryFaces(const KeyMap<label>& oldFace, label nOldInternal, label nOldFaces, bool merged) {
    // The boundary faces of the old mesh keep their labels; a split face's
    // part at the face's first corner takes its label, the other three
    // parts (by corner, in the face's point order) are appended, faces in
    // label order; a merged face takes the lowest label of its parts.
    boundaryRank_.clear();
    firstCorner_.clear();
    // Sized up front: filling a flat table from another one's slot order
    // (hash order) while it grows clusters badly.
    firstCorner_.reserve(oldFace.size());
    boundaryRank_.reserve(static_cast<std::size_t>(nOldFaces - nOldInternal));
    for (const auto& [k, fi] : oldFace) {
        const label* v = mesh_.face(fi);
        for (label i = 0; i < mesh_.faceSize(fi); ++i) {
            if (std::find(k.begin(), k.end(), v[i]) != k.end()) {
                firstCorner_[k] = v[i];
                break;
            }
        }
    }
    std::vector<std::pair<label, Key>> split;
    for (const auto& [k, fi] : oldFace) {
        if (fi < nOldInternal) continue;
        boundaryRank_[k] = fi;
        if (faceChildren_.count(k)) split.emplace_back(fi, k);
    }
    std::sort(split.begin(), split.end());
    label next = nOldFaces;
    for (const auto& [fi, k] : split) {
        const std::array<Key, 4>& subs = faceChildren_.at(k);
        const label* v = mesh_.face(fi);
        const label n = mesh_.faceSize(fi);
        bool first = true;
        for (label i = 0; i < n; ++i) {
            if (std::find(k.begin(), k.end(), v[i]) == k.end()) continue;  // not a corner
            for (const Key& sub : subs) {
                if (std::find(sub.begin(), sub.end(), v[i]) == sub.end()) continue;
                boundaryRank_[sub] = first ? fi : next++;
                break;
            }
            first = false;
        }
    }
    // Merged faces (unrefinement): their parts were faces of the old mesh.
    // (After a refinement no split face is a face again.)
    if (!merged) return;
    for (const auto& [k, subs] : faceChildren_) {
        if (oldFace.count(k)) continue;
        label r = std::numeric_limits<label>::max();
        for (const Key& sub : subs) {
            const auto it = oldFace.find(sub);
            if (it != oldFace.end() && it->second >= nOldInternal) r = std::min(r, it->second);
        }
        if (r != std::numeric_limits<label>::max()) boundaryRank_[k] = r;
        // The merged face starts where its first part (lowest label) did.
        label best = std::numeric_limits<label>::max();
        for (const Key& sub : subs) {
            const auto it = oldFace.find(sub);
            if (it == oldFace.end() || it->second >= best) continue;
            const auto fc = firstCorner_.find(sub);
            if (fc != firstCorner_.end() && std::find(k.begin(), k.end(), fc->second) != k.end()) {
                best = it->second;
                firstCorner_[k] = fc->second;
            }
        }
    }
}

void HexRefinement::adoptFaceStarts(const PolyMesh& m) {
    if (m.nFaces() != mesh_.nFaces() || m.faceOffsets != mesh_.faceOffsets)
        throw std::runtime_error("hex refinement: adoptFaceStarts on a different mesh");
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        const label* a = m.face(f);
        const label* b = mesh_.face(f);
        // Same cyclic sequence (a rotation, same orientation).
        const label* it = std::find(b, b + n, a[0]);
        const label k = static_cast<label>(it - b);
        bool same = k < n;
        for (label i = 0; same && i < n; ++i) same = a[i] == b[(i + k) % n];
        if (!same) throw std::runtime_error("hex refinement: adoptFaceStarts on a different face");
    }
    mesh_.faceVertices = m.faceVertices;
}

void HexRefinement::adoptFaceOrder(const PolyMesh& m, const std::vector<label>& oldOfNew) {
    if (m.nFaces() != mesh_.nFaces() || oldOfNew.size() != static_cast<std::size_t>(m.nFaces()) ||
        m.nInternalFaces() != mesh_.nInternalFaces())
        throw std::runtime_error("hex refinement: adoptFaceOrder on a different mesh");
    std::vector<label> newOfOld(oldOfNew.size(), -1);
    for (label f = 0; f < m.nFaces(); ++f) {
        const label o = oldOfNew[static_cast<std::size_t>(f)];
        const label n = m.faceSize(f);
        if (o < 0 || o >= mesh_.nFaces() || mesh_.faceSize(o) != n || mesh_.owner[o] != m.owner[f])
            throw std::runtime_error("hex refinement: adoptFaceOrder on a different face");
        const label* a = m.face(f);
        const label* b = mesh_.face(o);
        const label* it = std::find(b, b + n, a[0]);
        const label k = static_cast<label>(it - b);
        bool same = k < n;
        for (label i = 0; same && i < n; ++i) same = a[i] == b[(i + k) % n];
        if (!same) throw std::runtime_error("hex refinement: adoptFaceOrder on a different face");
        newOfOld[static_cast<std::size_t>(o)] = f;
    }
    for (auto& entry : meshFace_) entry.second = newOfOld[static_cast<std::size_t>(entry.second)];
    mesh_.faceVertices = m.faceVertices;
    mesh_.faceOffsets = m.faceOffsets;
    mesh_.owner = m.owner;
}

void HexRefinement::removeCells(const PolyMesh& m, const std::vector<label>& cellMap,
                                const std::vector<label>& pointMap, const std::vector<label>& faceMap) {
    usersValid_ = false;  // cells or points renumbered
    // The key of every current face.
    std::vector<Key> oldKey(static_cast<std::size_t>(mesh_.nFaces()));
    std::vector<char> hasKey(oldKey.size(), 0);
    for (const auto& [k, f] : meshFace_) {
        oldKey[static_cast<std::size_t>(f)] = k;
        hasKey[static_cast<std::size_t>(f)] = 1;
    }
    // Cells.
    {
        std::vector<std::array<label, 8>> a;
        std::vector<label> fr, lv, sp;
        for (label o : cellMap) {
            a.push_back(anchors_[static_cast<std::size_t>(o)]);
            fr.push_back(frozen_[static_cast<std::size_t>(o)]);
            lv.push_back(cellLevel_[static_cast<std::size_t>(o)]);
            sp.push_back(cellSplit_[static_cast<std::size_t>(o)]);
        }
        anchors_ = std::move(a);
        frozen_ = std::move(fr);
        cellLevel_ = std::move(lv);
        cellSplit_ = std::move(sp);
    }
    // Points.
    std::vector<label> newIndex(mesh_.points.size(), -1);
    std::vector<label> lev;
    for (std::size_t p = 0; p < pointMap.size(); ++p) {
        newIndex[static_cast<std::size_t>(pointMap[p])] = static_cast<label>(p);
        lev.push_back(pointLevel_[static_cast<std::size_t>(pointMap[p])]);
    }
    for (std::size_t c = 0; c < anchors_.size(); ++c) {
        if (frozen_[c] >= 0) continue;
        for (label p : anchors_[c])
            if (newIndex[static_cast<std::size_t>(p)] < 0)
                throw std::runtime_error("hex refinement: a kept cell lost a point");
    }
    remapPoints(newIndex, m.points, std::move(lev));
    // Faces: the keys of the kept faces, the patches of the boundary ones.
    mesh_.patches = m.patches;
    boundaryRank_.clear();
    firstCorner_.clear();
    KeyMap<label> faceOf;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label o = faceMap[static_cast<std::size_t>(f)];
        if (o < 0 || !hasKey[static_cast<std::size_t>(o)])
            throw std::runtime_error("hex refinement: a face without a key");
        Key k = oldKey[static_cast<std::size_t>(o)];
        for (label& q : k)
            if (q >= 0) q = newIndex[static_cast<std::size_t>(q)];
        std::sort(k.begin(), k.end());
        faceOf[k] = f;
        if (f >= m.nInternalFaces()) {
            boundaryRank_[k] = f;
            label patch = -1;
            for (std::size_t pi = 0; pi < m.patches.size(); ++pi)
                if (f >= m.patches[pi].start && f < m.patches[pi].start + m.patches[pi].size)
                    patch = static_cast<label>(pi);
            boundaryPatch_[k] = patch;
        }
    }
    buildMesh();
    if (mesh_.nCells != m.nCells || mesh_.owner != m.owner || mesh_.neighbour != m.neighbour)
        throw std::runtime_error("hex refinement: the mesh left by removing cells differs");
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi)
        if (mesh_.patches[pi].start != m.patches[pi].start || mesh_.patches[pi].size != m.patches[pi].size)
            throw std::runtime_error("hex refinement: the patches left by removing cells differ");
    adoptFaceStarts(m);
    (void)faceOf;
}

void HexRefinement::consistentRefinement(std::vector<char>& refine) const {
    const label nInt = mesh_.nInternalFaces();
    for (std::size_t c = 0; c < refine.size(); ++c) {
        if (frozen_[c] >= 0 && refine[c] && strictProtected_)
            throw std::runtime_error("refining a cell that is not a hexahedron (cell " + std::to_string(c) + ")");
        if (frozen_[c] >= 0 && refine[c] && refuseProtected_)
            throw std::runtime_error("refinement of cell " + std::to_string(c) +
                                     ", which is not a hexahedron (OpenFOAM aborts there)");
        if (frozen_[c] >= 0) refine[c] = 0;
    }
    for (bool changed = true; changed;) {
        changed = false;
        const auto check = [&](label o, label n) {
            const label lo = cellLevel_[o] + (refine[o] ? 1 : 0), ln = cellLevel_[n] + (refine[n] ? 1 : 0);
            if (lo > ln + 1 && !refine[n]) {
                // A protected cell cannot follow: its neighbour stays.
                if (frozen_[n] >= 0 && strictProtected_)
                    throw std::runtime_error("refining a cell that is not a hexahedron (cell " + std::to_string(n) +
                                             ")");
                if (frozen_[n] >= 0) {
                    if (refuseProtected_)
                        throw std::runtime_error("refinement of cell " + std::to_string(n) +
                                                 ", which is not a hexahedron (OpenFOAM aborts there)");
                    refine[o] = 0;
                } else {
                    refine[n] = 1;
                }
                changed = true;
            } else if (ln > lo + 1 && !refine[o]) {
                if (frozen_[o] >= 0 && strictProtected_)
                    throw std::runtime_error("refining a cell that is not a hexahedron (cell " + std::to_string(o) +
                                             ")");
                if (frozen_[o] >= 0) {
                    if (refuseProtected_)
                        throw std::runtime_error("refinement of cell " + std::to_string(o) +
                                                 ", which is not a hexahedron (OpenFOAM aborts there)");
                    refine[n] = 0;
                } else {
                    refine[o] = 1;
                }
                changed = true;
            }
        };
        for (label f = 0; f < nInt; ++f) check(mesh_.owner[f], mesh_.neighbour[f]);
        forCoupledCells(check);
    }
}

// OpenFOAM's hexRef8::createInternalFaces gives each new face inside a
// refined cell a master face for its mapping: the cell face whose visit (the
// cell's faces in cells() order: owned faces, then neighbour faces, each by
// label; per face its anchors in face order, the edge after and the edge
// before each) completes the two anchors and the two face middles of the
// parent edge the new face stands on. Internal master faces only (a boundary
// one adds the face from nothing). Old face labels, sorted. The new face
// starts at a face middle: the completing face's when the edge came after
// the anchor and that face is the cell's own (or before and not), else the
// other one.
std::pair<label, label> HexRefinement::serialFaceKey(label f) const {
    const PolyMesh& m = mesh_;
    const auto sc = [&](label c) { return serialCell_[static_cast<std::size_t>(c)]; };
    if (f < m.nInternalFaces()) return {sc(m.owner[f]), sc(m.neighbour[f])};
    const label a = serialAcross_[static_cast<std::size_t>(f - m.nInternalFaces())];
    if (a < 0) return {std::numeric_limits<label>::max(), f};
    const label o = sc(m.owner[f]);
    return {std::min(o, a), std::max(o, a)};
}

std::vector<label> HexRefinement::internalFaceMasters(const std::vector<label>& cells,
                                                      std::vector<InternalFaceStart>* starts) const {
    const PolyMesh& m = mesh_;
    std::unordered_map<label, std::size_t> slot;
    for (std::size_t i = 0; i < cells.size(); ++i) slot[cells[i]] = i;
    std::vector<std::vector<label>> own(cells.size()), nbr(cells.size());
    const bool serial = !serialCell_.empty();
    const label nInt = m.nInternalFaces();
    // A processor face seen from the serial neighbour (setSerialOrder).
    const auto serialNbr = [&](label f) {
        if (!serial || f < nInt) return false;
        const label a = serialAcross_[static_cast<std::size_t>(f - nInt)];
        return a >= 0 && a < serialCell_[static_cast<std::size_t>(m.owner[f])];
    };
    for (label f = 0; f < m.nFaces(); ++f) {
        if (auto it = slot.find(m.owner[f]); it != slot.end()) (serialNbr(f) ? nbr : own)[it->second].push_back(f);
        if (f < nInt)
            if (auto it = slot.find(m.neighbour[f]); it != slot.end()) nbr[it->second].push_back(f);
    }
    if (serial) {
        const auto byKey = [&](label a, label b) {
            const auto ka = serialFaceKey(a), kb = serialFaceKey(b);
            return ka != kb ? ka < kb : a < b;
        };
        for (auto& l : own) std::sort(l.begin(), l.end(), byKey);
        for (auto& l : nbr) std::sort(l.begin(), l.end(), byKey);
    }
    std::vector<label> masters;
    // Keys: an unsplit parent edge (its two anchors) or an existing edge
    // middle (point, -1); a face middle: an existing point, or -(face + 2)
    // for a face that gets its middle now.
    using Key = std::pair<label, label>;
    struct KeyHash {
        std::size_t operator()(const Key& k) const {
            return std::hash<std::uint64_t>()((static_cast<std::uint64_t>(static_cast<std::uint32_t>(k.first)) << 32) |
                                              static_cast<std::uint32_t>(k.second));
        }
    };
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const label c = cells[i];
        const label cLevel = cellLevel_[c];
        std::vector<label> cFaces = own[i];
        cFaces.insert(cFaces.end(), nbr[i].begin(), nbr[i].end());
        std::unordered_map<Key, std::array<label, 2>, KeyHash> anchorsOf, midsOf;
        std::vector<label> reversed;
        for (label f : cFaces) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            // The cell's own face in the serial mesh (a processor face from
            // the serial neighbour has its points reversed there).
            const bool ownFace = f < nInt ? m.owner[f] == c : !serialNbr(f);
            if (!ownFace && f >= nInt) {
                reversed.assign(v, v + n);
                std::reverse(reversed.begin() + 1, reversed.end());
                v = reversed.data();
            }
            const auto lev = [&](label fp) { return pointLevel_[v[((fp % n) + n) % n]]; };
            const auto at = [&](label fp) { return v[((fp % n) + n) % n]; };
            label nAnchors = 0, anchorFp = -1;
            for (label fp = 0; fp < n; ++fp) {
                if (lev(fp) <= cLevel) {
                    ++nAnchors;
                    if (anchorFp < 0) anchorFp = fp;
                }
            }
            label faceMid = -(f + 2);
            if (nAnchors == 1) {
                // The second level cLevel+1 point after the anchor.
                label fp = anchorFp + 1, found = 0;
                for (label k = 0; k < n; ++k, ++fp) {
                    if (lev(fp) == cLevel + 1 && ++found == 2) {
                        faceMid = at(fp);
                        break;
                    }
                }
            }
            const auto store = [&](const Key& e, label anchor, label fm, bool after) {
                bool changed = false, twoAnchors = false, twoMids = false;
                if (auto it = anchorsOf.find(e); it == anchorsOf.end()) {
                    anchorsOf[e] = {anchor, -1};
                } else {
                    auto& a = it->second;
                    if (anchor != a[0] && a[1] == -1) {
                        a[1] = anchor;
                        changed = true;
                    }
                    twoAnchors = a[0] != -1 && a[1] != -1;
                }
                if (auto it = midsOf.find(e); it == midsOf.end()) {
                    midsOf[e] = {fm, -1};
                } else {
                    auto& a = it->second;
                    if (fm != a[0] && a[1] == -1) {
                        a[1] = fm;
                        changed = true;
                    }
                    twoMids = a[0] != -1 && a[1] != -1;
                }
                if (changed && twoAnchors && twoMids) {
                    if (f < nInt || (serial && serialAcross_[static_cast<std::size_t>(f - nInt)] >= 0))
                        masters.push_back(f);
                    if (starts) {
                        const auto& mids = midsOf.at(e);
                        const label other = mids[0] == fm ? mids[1] : mids[0];
                        const bool first = after == ownFace;
                        starts->push_back({c, e, first ? fm : other, first ? other : fm, f});
                    }
                }
            };
            const auto edgeKey = [&](label fp0, label step) {
                const label a = at(fp0), b = at(fp0 + step);
                if (lev(fp0 + step) <= cLevel) return Key{std::min(a, b), std::max(a, b)};
                for (label k = 1; k < n; ++k)
                    if (lev(fp0 + step * k) == cLevel + 1) return Key{at(fp0 + step * k), -1};
                return Key{-1, -1};
            };
            for (label fp0 = 0; fp0 < n; ++fp0) {
                if (lev(fp0) > cLevel) continue;
                store(edgeKey(fp0, 1), at(fp0), faceMid, true);
                store(edgeKey(fp0, -1), at(fp0), faceMid, false);
            }
        }
    }
    std::sort(masters.begin(), masters.end());
    masters.erase(std::unique(masters.begin(), masters.end()), masters.end());
    return masters;
}

HexRefinementMap HexRefinement::refine(const std::vector<label>& cellsIn, const std::vector<Vec3>& cellCentres,
                                       const std::vector<Vec3>& faceCentres) {
    std::vector<label> cells = cellsIn;
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    if (strictProtected_)
        for (label c : cells)
            if (frozen_[static_cast<std::size_t>(c)] >= 0)
                throw std::runtime_error("refining a cell that is not a hexahedron (cell " + std::to_string(c) + ")");
    const label nOldCells = static_cast<label>(anchors_.size());
    const KeyMap<label> oldFace = std::exchange(meshFace_, KeyMap<label>{});
    const label nOldFaces = mesh_.nFaces();
    const label nOldInternal = mesh_.nInternalFaces();
    const label nOldPoints = static_cast<label>(mesh_.points.size());
    std::vector<InternalFaceStart> internalStarts;
    const std::vector<label> masterFaces = internalFaceMasters(cells, &internalStarts);

    std::vector<label> pointMaster;  // per new point
    const auto addPoint = [&](const Vec3& x, label level, label master) {
        mesh_.points.push_back(x);
        pointLevel_.push_back(level);
        pointMaster.push_back(master);
        return static_cast<label>(mesh_.points.size()) - 1;
    };
    // A cell's first face (OpenFOAM's cells(): its owned faces, then the
    // others, each in face order).
    std::vector<label> firstOwned(static_cast<std::size_t>(nOldCells), -1),
        firstOther(static_cast<std::size_t>(nOldCells), -1);
    for (label f = nOldFaces - 1; f >= 0; --f) {
        firstOwned[static_cast<std::size_t>(mesh_.owner[f])] = f;
        if (f < nOldInternal) firstOther[static_cast<std::size_t>(mesh_.neighbour[f])] = f;
    }
    if (!serialCell_.empty()) {
        // In the serial mesh's face order, with processor faces internal.
        std::fill(firstOwned.begin(), firstOwned.end(), -1);
        std::fill(firstOther.begin(), firstOther.end(), -1);
        const auto better = [&](label cur, label f) {
            return cur < 0 || serialFaceKey(f) < serialFaceKey(cur) ||
                   (serialFaceKey(f) == serialFaceKey(cur) && f < cur);
        };
        for (label f = 0; f < nOldFaces; ++f) {
            const auto o = static_cast<std::size_t>(mesh_.owner[f]);
            const label a = f < nOldInternal ? -1 : serialAcross_[static_cast<std::size_t>(f - nOldInternal)];
            if (a >= 0 && a < serialCell_[o]) {
                if (better(firstOther[o], f)) firstOther[o] = f;
            } else if (better(firstOwned[o], f)) {
                firstOwned[o] = f;
            }
            if (f < nOldInternal) {
                const auto nb = static_cast<std::size_t>(mesh_.neighbour[f]);
                if (better(firstOther[nb], f)) firstOther[nb] = f;
            }
        }
    }
    // New points, numbered as OpenFOAM v1912 numbers them: cell centres
    // (by cell), then edge midpoints (in OpenFOAM's edge order, below),
    // then face centres (by face). Coupled faces of the
    // refined cells split their partner faces too, with the partner's own
    // edge midpoints and face centre.
    std::vector<label> centre(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const std::size_t c = static_cast<std::size_t>(cells[i]);
        const label f0 = firstOwned[c] >= 0 ? firstOwned[c] : firstOther[c];
        centre[i] = addPoint(cellCentres[cells[i]], cellLevel_[cells[i]] + 1, mesh_.face(f0)[0]);
    }
    // OpenFOAM's edge numbering (primitiveMesh::calcEdges): sorted by lower
    // then higher point, but when the points are ordered internal-first
    // (every point of a boundary face numbered after all others, as in a
    // 2-D mesh where every point is on the boundary) grouped first: edges
    // between two internal points, internal edges with one boundary point,
    // internal edges between boundary points, then boundary-face edges.
    label nInternalPoints = -1;
    std::unordered_set<std::uint64_t> boundaryEdges;
    {
        const label nP = nOldPoints;  // the cell centres above are not part of it
        std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
        label nb = 0;
        for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f) {
            const label n = mesh_.faceSize(f);
            const label* v = mesh_.face(f);
            for (label i = 0; i < n; ++i) {
                if (!onBoundary[static_cast<std::size_t>(v[i])]) {
                    onBoundary[static_cast<std::size_t>(v[i])] = 1;
                    ++nb;
                }
            }
        }
        const label nip = nP - nb;
        bool ordered = true;
        for (label p = 0; p < nP && ordered; ++p)
            if (!onBoundary[static_cast<std::size_t>(p)] && p >= nip) ordered = false;
        if (ordered) {
            nInternalPoints = nip;
            for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f) {
                const label n = mesh_.faceSize(f);
                const label* v = mesh_.face(f);
                for (label i = 0; i < n; ++i) boundaryEdges.insert(edgeKey(v[i], v[(i + 1) % n]));
            }
        }
    }
    const auto edgeCategory = [&](label lo, label hi) -> int {
        if (nInternalPoints < 0) return 0;
        if (boundaryEdges.count(edgeKey(lo, hi))) return 3;
        if (lo < nInternalPoints && hi < nInternalPoints) return 0;
        if (lo < nInternalPoints || hi < nInternalPoints) return 1;
        return 2;
    };
    std::map<std::tuple<int, label, label>, label> newEdges;  // (category, lo, hi) -> level
    std::map<label, std::pair<Key, label>> newFaces;          // old face -> (key, level)
    std::vector<std::pair<Key, Key>> coupledSplit;
    std::vector<std::array<label, 4>> coupledEdges;  // p, q (one side), partner p, partner q
    const auto wantEdge = [&](label p, label q, label level) {
        if (!edgeMid_.count(edgeKey(p, q))) {
            const label lo = std::min(p, q), hi = std::max(p, q);
            newEdges.emplace(std::make_tuple(edgeCategory(lo, hi), lo, hi), level);
        }
    };
    const auto wantFace = [&](const Key& k, label level) {
        if (!faceMid_.count(k)) newFaces.emplace(oldFace.at(k), std::make_pair(k, level));
    };
    for (label c : cells) {
        const auto& a = anchors_[c];
        for (int i = 0; i < 8; ++i) {
            for (int bit = 1; bit < 8; bit <<= 1) {
                if (!(i & bit)) wantEdge(a[i], a[i | bit], cellLevel_[c] + 1);
            }
        }
        for (int lf = 0; lf < 6; ++lf) {
            const Key k = faceKey(a, lf);
            wantFace(k, cellLevel_[c] + 1);
            if (couples_.empty()) continue;
            const auto bp = boundaryPatch_.find(k);
            if (bp == boundaryPatch_.end() || couplePartnerPatch_[static_cast<std::size_t>(bp->second)] < 0) continue;
            Key pk;
            if (!partnerKey(k, pk)) throw std::runtime_error("hex refinement: coupled face without a partner");
            for (int i = 0; i < 4; ++i) {
                const label p = a[kFaceCorners[lf][i]], q = a[kFaceCorners[lf][(i + 1) % 4]];
                wantEdge(pointPartner_.at(p), pointPartner_.at(q), cellLevel_[c] + 1);
                coupledEdges.push_back({p, q, pointPartner_.at(p), pointPartner_.at(q)});
            }
            wantFace(pk, cellLevel_[c] + 1);
            coupledSplit.emplace_back(k, pk);
        }
    }
    if (!couples_.empty()) {
        // An edge of a coupled face split by a refined cell that does not
        // own the face (the edge only touches the coupled patch) splits its
        // partner edge too (hexRef8 syncs edge midpoints across couplings).
        std::unordered_set<std::uint64_t> coupledFaceEdges;
        for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) {
            if (couplePartnerPatch_[pi] < 0) continue;
            const Patch& pt = mesh_.patches[pi];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label* v = mesh_.face(f);
                const label n = mesh_.faceSize(f);
                for (label k = 0; k < n; ++k) coupledFaceEdges.insert(edgeKey(v[k], v[(k + 1) % n]));
            }
        }
        std::vector<std::tuple<label, label, label>> extra;
        for (const auto& [e, level] : newEdges) {
            const label lo = std::get<1>(e), hi = std::get<2>(e);
            if (!coupledFaceEdges.count(edgeKey(lo, hi))) continue;
            const auto pl = pointPartner_.find(lo), ph = pointPartner_.find(hi);
            if (pl == pointPartner_.end() || ph == pointPartner_.end()) continue;
            extra.emplace_back(pl->second, ph->second, level);
            coupledEdges.push_back({lo, hi, pl->second, ph->second});
        }
        for (const auto& [p, q, level] : extra) wantEdge(p, q, level);
    }
    // Splits the other side of processor faces wants.
    std::vector<std::pair<label, Key>> extFaceKeys;  // old face, key
    if (!extFaces_.empty()) {
        std::unordered_map<label, Key> keyOfFace;
        std::unordered_set<label> want(extFaces_.begin(), extFaces_.end());
        for (const auto& [k, f] : oldFace)
            if (want.count(f)) keyOfFace.emplace(f, k);
        for (label f : extFaces_) {
            const auto it = keyOfFace.find(f);
            if (it == keyOfFace.end()) throw std::runtime_error("hex refinement: external split of an unknown face");
            const Key& k = it->second;
            std::vector<label> cc;
            const label* v = mesh_.face(f);
            for (label i = 0; i < mesh_.faceSize(f); ++i)
                if (std::find(k.begin(), k.end(), v[i]) != k.end()) cc.push_back(v[i]);
            if (cc.size() != 4) throw std::runtime_error("hex refinement: external split of a face without 4 corners");
            label anchorLevel = 0;
            for (label q : cc) anchorLevel = std::max(anchorLevel, pointLevel_[static_cast<std::size_t>(q)]);
            wantFace(k, anchorLevel + 1);
            for (int i = 0; i < 4; ++i) {
                const label a = cc[static_cast<std::size_t>(i)], b = cc[static_cast<std::size_t>((i + 1) % 4)];
                wantEdge(
                    a, b,
                    std::max(pointLevel_[static_cast<std::size_t>(a)], pointLevel_[static_cast<std::size_t>(b)]) + 1);
            }
            extFaceKeys.emplace_back(f, k);
        }
    }
    for (const auto& [a, b] : extEdges_)
        wantEdge(a, b,
                 std::max(pointLevel_[static_cast<std::size_t>(a)], pointLevel_[static_cast<std::size_t>(b)]) + 1);
    extFaces_.clear();
    extEdges_.clear();
    // Positions of the new points (synced across couplings when asked).
    std::unordered_map<std::uint64_t, Vec3> edgePos;
    for (const auto& [e, level] : newEdges) {
        const label lo = std::get<1>(e), hi = std::get<2>(e);
        edgePos[edgeKey(lo, hi)] = scalar(0.5) * (mesh_.points[lo] + mesh_.points[hi]);
    }
    std::unordered_map<label, Vec3> facePos;
    for (const auto& [f, kl] : newFaces) facePos[f] = faceCentres[f];
    if (edgeSync_ && !coupledEdges.empty()) {
        std::unordered_set<std::uint64_t> done;
        std::vector<std::pair<std::array<label, 4>, std::pair<Vec3, Vec3>>> res;
        for (const auto& e : coupledEdges) {
            const std::uint64_t ka = edgeKey(e[0], e[1]), kb = edgeKey(e[2], e[3]);
            if (!done.insert(std::min(ka, kb)).second) continue;
            const auto ia = edgePos.find(ka), ib = edgePos.find(kb);
            if (ia == edgePos.end() || ib == edgePos.end()) continue;  // split before
            Vec3 a = ia->second, b = ib->second;
            edgeSync_(e[0], e[1], e[2], e[3], a, b);
            res.push_back({e, {a, b}});
        }
        for (const auto& [e, ab] : res) {
            edgePos[edgeKey(e[0], e[1])] = ab.first;
            edgePos[edgeKey(e[2], e[3])] = ab.second;
        }
    }
    if (faceSync_ && !coupledSplit.empty()) {
        std::unordered_set<label> done;
        std::vector<std::tuple<label, label, Vec3, Vec3>> res;
        for (const auto& [k, pk] : coupledSplit) {
            const label fa = oldFace.at(k), fb = oldFace.at(pk);
            if (!done.insert(std::min(fa, fb)).second) continue;
            Vec3 a = facePos.at(fa), b = facePos.at(fb);
            faceSync_(fa, fb, a, b);
            res.emplace_back(fa, fb, a, b);
        }
        for (const auto& [fa, fb, a, b] : res) {
            facePos[fa] = a;
            facePos[fb] = b;
        }
    }
    for (const auto& [e, level] : newEdges) {
        const label lo = std::get<1>(e), hi = std::get<2>(e);
        edgeMid_[edgeKey(lo, hi)] = addPoint(edgePos.at(edgeKey(lo, hi)), level, lo);
    }
    {
        // Face centres by face, in the serial mesh's face order when asked.
        std::vector<label> order;
        for (const auto& [f, kl] : newFaces) order.push_back(f);
        if (!serialCell_.empty())
            std::stable_sort(order.begin(), order.end(),
                             [&](label a, label b) { return serialFaceKey(a) < serialFaceKey(b); });
        for (label f : order) {
            const auto& kl = newFaces.at(f);
            faceMid_[kl.first] = addPoint(facePos.at(f), kl.second, mesh_.face(f)[0]);
        }
    }
    serialCell_.clear();
    serialAcross_.clear();
    // Link the edge midpoints and face centres of the two sides.
    for (const auto& e : coupledEdges) linkPoints(edgeMid_.at(edgeKey(e[0], e[1])), edgeMid_.at(edgeKey(e[2], e[3])));
    for (const auto& [k, pk] : coupledSplit) linkPoints(faceMid_.at(k), faceMid_.at(pk));

    // Children.
    {
        const std::size_t nNew = anchors_.size() + 7 * cells.size();
        anchors_.reserve(nNew);
        frozen_.reserve(nNew);
        cellLevel_.reserve(nNew);
        cellSplit_.reserve(nNew);
        if (!oneShot_) splits_.reserve(splits_.size() + 9 * cells.size());
        // About three new split faces per refined cell, four parts each.
        const std::size_t nSplitFaces = cells.size() * 13 / 4;
        faceChildren_.reserve(faceChildren_.size() + nSplitFaces);
        faceParent_.reserve(faceParent_.size() + 4 * nSplitFaces);
    }
    HexRefinementMap map;
    map.masterFaces = masterFaces;
    map.cellMap.reserve(static_cast<std::size_t>(nOldCells) + 7 * cells.size());
    map.addedCell.reserve(static_cast<std::size_t>(nOldCells) + 7 * cells.size());
    map.cellMap.resize(static_cast<std::size_t>(nOldCells));
    for (label c = 0; c < nOldCells; ++c) map.cellMap[c] = c;
    map.addedCell.assign(static_cast<std::size_t>(nOldCells), 0);
    map.reverseCellMap = map.cellMap;
    // The face users of the split cells change; marked invalid until they
    // are updated, so a throw in between leaves them to be rebuilt.
    const std::size_t nCellsBeforeSplit = anchors_.size();
    const bool trackUsers = usersValid_;
    usersValid_ = false;
    for (std::size_t ci = 0; ci < cells.size(); ++ci) {
        const label c = cells[ci];
        const std::array<label, 8> a = anchors_[c];
        if (trackUsers)
            for (int lf = 0; lf < 6; ++lf) {
                FaceUsers& u = users_[faceKey(a, lf)];
                u.erase(c, lf);
                if (u.n == 0) ++usersEmpty_;
            }
        const label level = cellLevel_[c];
        // Point at lattice position (x, y, z) in {0, 1, 2}^3.
        const auto lattice = [&](int x, int y, int z) -> label {
            const int ones = (x == 1) + (y == 1) + (z == 1);
            if (ones == 0) return a[(x / 2) + 2 * (y / 2) + 4 * (z / 2)];
            if (ones == 3) return centre[ci];
            if (ones == 1) {
                const int lo = (x == 1 ? 0 : x / 2) + 2 * (y == 1 ? 0 : y / 2) + 4 * (z == 1 ? 0 : z / 2);
                const int bit = x == 1 ? 1 : (y == 1 ? 2 : 4);
                return edgeMid_.at(edgeKey(a[lo], a[lo | bit]));
            }
            const int lf = x != 1 ? 0 + x / 2 : (y != 1 ? 2 + y / 2 : 4 + z / 2);
            return faceMid_.at(faceKey(a, lf));
        };
        // The 27 lattice points, each looked up once.
        std::array<label, 27> lat{};
        for (int z = 0; z < 3; ++z)
            for (int y = 0; y < 3; ++y)
                for (int x = 0; x < 3; ++x) lat[static_cast<std::size_t>(x + 3 * y + 9 * z)] = lattice(x, y, z);
        std::array<std::array<label, 8>, 8> child{};
        for (int o = 0; o < 8; ++o) {
            for (int q = 0; q < 8; ++q) {
                const int x = (o & 1) + (q & 1), y = ((o >> 1) & 1) + ((q >> 1) & 1),
                          z = ((o >> 2) & 1) + ((q >> 2) & 1);
                child[o][q] = lat[static_cast<std::size_t>(x + 3 * y + 9 * z)];
            }
        }
        // Sub-faces of the 6 faces.
        for (int lf = 0; lf < 6; ++lf) {
            const Key k = faceKey(a, lf);
            if (faceChildren_.count(k)) continue;
            const int axis = lf / 2, side = lf % 2;
            std::array<Key, 4> subs{};
            int n = 0;
            for (int o = 0; o < 8; ++o) {
                if (((o >> axis) & 1) != side) continue;
                subs[n++] = faceKey(child[o], lf);
            }
            faceChildren_[k] = subs;
            // (A copy: inserting into a flat table moves its entries.)
            const auto bp = boundaryPatch_.find(k);
            const label patch = bp == boundaryPatch_.end() ? -1 : bp->second;
            for (const Key& s : subs) {
                faceParent_[s] = k;
                if (patch >= 0) boundaryPatch_[s] = patch;
            }
        }
        // Split history (none in one-shot mode: nothing is unrefined later).
        label node = oneShot_ ? -1 : cellSplit_[c];
        if (!oneShot_ && node < 0) {
            node = static_cast<label>(splits_.size());
            splits_.push_back(Split{});
            splits_[node].level = level;
        }
        // The child at the parent's lowest-labelled anchor keeps its index;
        // the others are appended in anchor-label order.
        std::array<int, 8> order{0, 1, 2, 3, 4, 5, 6, 7};
        std::sort(order.begin(), order.end(), [&](int x, int y) { return a[x] < a[y]; });
        Split s = oneShot_ ? Split{} : splits_[node];
        s.split = true;
        s.anchors = a;
        s.centre = centre[ci];
        for (int k = 0; k < 8; ++k) {
            const int o = order[k];
            label childNode = -1;
            if (!oneShot_) {
                if (!freeSplits_.empty()) {
                    childNode = freeSplits_.back();
                    freeSplits_.pop_back();
                } else {
                    childNode = static_cast<label>(splits_.size());
                    splits_.push_back(Split{});
                }
                splits_[childNode] = Split{};
                splits_[childNode].parent = node;
                splits_[childNode].level = level + 1;
                s.children[o] = childNode;
            }
            if (k == 0) {
                anchors_[c] = child[o];
                cellLevel_[c] = level + 1;
                cellSplit_[c] = childNode;
            } else {
                anchors_.push_back(child[o]);
                frozen_.push_back(-1);
                cellLevel_.push_back(level + 1);
                cellSplit_.push_back(childNode);
                map.cellMap.push_back(c);
                map.addedCell.push_back(1);
            }
        }
        if (!oneShot_) splits_[node] = s;
    }
    if (trackUsers) {
        for (label c : cells) addCellUsers(c);
        for (std::size_t c = nCellsBeforeSplit; c < anchors_.size(); ++c) addCellUsers(static_cast<label>(c));
        usersValid_ = true;
    }
    if (!oneShot_) map.cellSources.resize(map.cellMap.size());
    // The parts of the partner faces.
    for (const auto& [k, pk] : coupledSplit) {
        if (faceChildren_.count(pk)) continue;
        const std::array<Key, 4> subs = faceChildren_.at(k);
        std::array<Key, 4> psubs{};
        for (int i = 0; i < 4; ++i) {
            if (!partnerKey(subs[i], psubs[i]))
                throw std::runtime_error("hex refinement: coupled part without a partner");
        }
        faceChildren_[pk] = psubs;
        const label patch = boundaryPatch_.at(pk);
        for (const Key& ps : psubs) {
            faceParent_[ps] = pk;
            boundaryPatch_[ps] = patch;
        }
    }

    // The parts of the processor faces split by the other side.
    for (const auto& [f, k] : extFaceKeys) {
        if (faceChildren_.count(k)) continue;
        std::vector<label> cc;
        const label* v = mesh_.face(f);
        for (label i = 0; i < mesh_.faceSize(f); ++i)
            if (std::find(k.begin(), k.end(), v[i]) != k.end()) cc.push_back(v[i]);
        const label fm = faceMid_.at(k);
        std::array<Key, 4> subs{};
        for (int i = 0; i < 4; ++i) {
            const label p = cc[static_cast<std::size_t>(i)], q = cc[static_cast<std::size_t>((i + 1) % 4)],
                        r = cc[static_cast<std::size_t>((i + 3) % 4)];
            subs[static_cast<std::size_t>(i)] =
                sortedKey(p, edgeMid_.at(edgeKey(p, q)), fm, edgeMid_.at(edgeKey(r, p)));
        }
        faceChildren_[k] = subs;
        const label patch = boundaryPatch_.at(k);
        for (const Key& ps : subs) {
            faceParent_[ps] = k;
            boundaryPatch_[ps] = patch;
        }
    }

    rankBoundaryFaces(oldFace, nOldInternal, nOldFaces, false);
    KeyMap<label> internalMaster;
    {
        // The new faces inside the refined cells start where OpenFOAM's do.
        std::unordered_map<label, label> centreOf;
        for (std::size_t i = 0; i < cells.size(); ++i) centreOf[cells[i]] = centre[i];
        const auto mid = [&](label token) { return token >= 0 ? token : faceMid_.at(newFaces.at(-token - 2).first); };
        for (const InternalFaceStart& s : internalStarts) {
            const label em = s.edge.second >= 0 ? edgeMid_.at(edgeKey(s.edge.first, s.edge.second)) : s.edge.first;
            const label a = mid(s.start);
            const Key k = sortedKey(em, a, centreOf.at(s.cell), mid(s.other));
            firstCorner_[k] = a;
            internalMaster[k] = s.master;
        }
    }
    const std::vector<Key> keys = buildMesh();
    const label nF = mesh_.nFaces();
    map.faceKind.assign(static_cast<std::size_t>(nF), HexRefinementMap::FaceKind::copy);
    map.faceMap.assign(static_cast<std::size_t>(nF), -1);
    if (!oneShot_) map.faceSources.assign(static_cast<std::size_t>(nF), {});
    for (label f = 0; f < nF; ++f) {
        const auto it = oldFace.find(keys[f]);
        if (it != oldFace.end()) {
            map.faceMap[f] = it->second;
            continue;
        }
        const auto par = faceParent_.find(keys[f]);
        if (par != faceParent_.end()) {
            const auto po = oldFace.find(par->second);
            if (po != oldFace.end()) {
                map.faceMap[f] = po->second;
                continue;
            }
        }
        map.faceKind[f] = HexRefinementMap::FaceKind::newInternal;
        if (map.newFaceMaster.empty()) map.newFaceMaster.assign(static_cast<std::size_t>(nF), -1);
        if (const auto im = internalMaster.find(keys[f]); im != internalMaster.end())
            map.newFaceMaster[f] = im->second < nOldInternal ? im->second : label(-1);
    }
    (void)nOldFaces;
    map.pointMap.assign(mesh_.points.size(), -1);
    for (label p = 0; p < nOldPoints; ++p) map.pointMap[p] = p;
    map.pointMaster.assign(static_cast<std::size_t>(nOldPoints), -1);
    map.pointMaster.insert(map.pointMaster.end(), pointMaster.begin(), pointMaster.end());
    if (oneShot_) return map;
    // New internal faces: the copied faces of their two cells.
    // (each cell's faces in face order, as compressed rows)
    const label nIntNew = mesh_.nInternalFaces();
    std::vector<label> cfStart(static_cast<std::size_t>(mesh_.nCells) + 1, 0), cfList;
    for (label f = 0; f < nF; ++f) {
        ++cfStart[static_cast<std::size_t>(mesh_.owner[f]) + 1];
        if (f < nIntNew) ++cfStart[static_cast<std::size_t>(mesh_.neighbour[f]) + 1];
    }
    for (label c = 0; c < mesh_.nCells; ++c) cfStart[c + 1] += cfStart[c];
    cfList.resize(static_cast<std::size_t>(cfStart.back()));
    {
        std::vector<label> fill(cfStart.begin(), cfStart.end() - 1);
        for (label f = 0; f < nF; ++f) {
            cfList[static_cast<std::size_t>(fill[mesh_.owner[f]]++)] = f;
            if (f < nIntNew) cfList[static_cast<std::size_t>(fill[mesh_.neighbour[f]]++)] = f;
        }
    }
    for (label f = 0; f < nF; ++f) {
        if (map.faceKind[f] != HexRefinementMap::FaceKind::newInternal) continue;
        std::vector<label>& src = map.faceSources[f];
        std::size_t n = 0;
        for (label c : {mesh_.owner[f], mesh_.neighbour[f]})
            for (label i = cfStart[c]; i < cfStart[c + 1]; ++i)
                if (map.faceKind[cfList[i]] == HexRefinementMap::FaceKind::copy) ++n;
        src.reserve(n);
        for (label c : {mesh_.owner[f], mesh_.neighbour[f]})
            for (label i = cfStart[c]; i < cfStart[c + 1]; ++i)
                if (map.faceKind[cfList[i]] == HexRefinementMap::FaceKind::copy) src.push_back(cfList[i]);
    }
    return map;
}

std::vector<label> HexRefinement::splitPoints() const {
    std::vector<char> leaf(splits_.size(), 0);
    for (label n : cellSplit_) {
        if (n >= 0) leaf[n] = 1;
    }
    std::vector<label> out;
    for (std::size_t n = 0; n < splits_.size(); ++n) {
        const Split& s = splits_[n];
        if (!s.split) continue;
        bool all = true;
        for (label ch : s.children) all = all && leaf[ch];
        if (all) out.push_back(s.centre);
    }
    std::sort(out.begin(), out.end());
    return out;
}

void HexRefinement::consistentUnrefinement(std::vector<char>& unrefine) const {
    // The split node of each centre point and the cells of each node.
    std::unordered_map<label, label> nodeOfPoint;
    for (std::size_t n = 0; n < splits_.size(); ++n) {
        if (splits_[n].split) nodeOfPoint[splits_[n].centre] = static_cast<label>(n);
    }
    std::vector<label> pointOfCell(anchors_.size(), -1);
    for (std::size_t c = 0; c < anchors_.size(); ++c) {
        const label n = cellSplit_[c];
        if (n < 0 || splits_[n].parent < 0) continue;
        const label parent = splits_[n].parent;
        const label pt = splits_[parent].centre;
        if (pt >= 0 && pt < static_cast<label>(unrefine.size())) pointOfCell[c] = pt;
    }
    const label nInt = mesh_.nInternalFaces();
    for (bool changed = true; changed;) {
        changed = false;
        const auto newLevel = [&](label c) {
            const label p = pointOfCell[c];
            return cellLevel_[c] - ((p >= 0 && unrefine[p]) ? 1 : 0);
        };
        const auto check = [&](label o, label n) {
            const label lo = newLevel(o), ln = newLevel(n);
            if (lo + 1 < ln) {
                unrefine[pointOfCell[o]] = 0;
                changed = true;
            } else if (ln + 1 < lo) {
                unrefine[pointOfCell[n]] = 0;
                changed = true;
            }
        };
        for (label f = 0; f < nInt; ++f) check(mesh_.owner[f], mesh_.neighbour[f]);
        forCoupledCells(check);
    }
}

HexRefinementMap HexRefinement::unrefine(const std::vector<label>& points) {
    usersValid_ = false;  // cells or points renumbered
    std::unordered_map<label, label> nodeOfPoint;
    for (std::size_t n = 0; n < splits_.size(); ++n) {
        if (splits_[n].split) nodeOfPoint[splits_[n].centre] = static_cast<label>(n);
    }
    std::unordered_map<label, label> cellOfNode;
    for (std::size_t c = 0; c < cellSplit_.size(); ++c) {
        if (cellSplit_[c] >= 0) cellOfNode[cellSplit_[c]] = static_cast<label>(c);
    }
    const label nOldCells = static_cast<label>(anchors_.size());
    const KeyMap<label> oldFace = std::exchange(meshFace_, KeyMap<label>{});
    const label nOldFaces = mesh_.nFaces();
    const label nOldInternal = mesh_.nInternalFaces();
    std::vector<label> keep(static_cast<std::size_t>(nOldCells), 1);
    std::vector<std::vector<label>> merged(static_cast<std::size_t>(nOldCells));
    for (label pt : points) {
        const label node = nodeOfPoint.at(pt);
        Split& s = splits_[node];
        std::vector<label> kids;
        for (label ch : s.children) kids.push_back(cellOfNode.at(ch));
        const label master = *std::min_element(kids.begin(), kids.end());
        for (label k : kids) keep[k] = 0;
        keep[master] = 1;
        merged[master] = kids;
        anchors_[master] = s.anchors;
        cellLevel_[master] = s.level;
        cellSplit_[master] = node;
        for (label ch : s.children) freeSplits_.push_back(ch);
        s.split = false;
        s.centre = -1;
    }
    // Compact the cells.
    HexRefinementMap map;
    map.reverseCellMap.assign(static_cast<std::size_t>(nOldCells), -1);
    std::vector<std::array<label, 8>> anchors;
    std::vector<label> level, split, frozen;
    for (label c = 0; c < nOldCells; ++c) {
        if (!keep[c]) continue;
        const label nc = static_cast<label>(anchors.size());
        map.reverseCellMap[c] = nc;
        anchors.push_back(anchors_[c]);
        frozen.push_back(frozen_[c]);
        level.push_back(cellLevel_[c]);
        split.push_back(cellSplit_[c]);
        if (merged[c].empty()) {
            map.cellMap.push_back(c);
            map.cellSources.emplace_back();
        } else {
            map.cellMap.push_back(-1);
            map.cellSources.push_back(merged[c]);
            std::sort(map.cellSources.back().begin(), map.cellSources.back().end());
        }
    }
    map.addedCell.assign(anchors.size(), 0);
    anchors_ = std::move(anchors);
    frozen_ = std::move(frozen);
    cellLevel_ = std::move(level);
    cellSplit_ = std::move(split);
    // Edge midpoints no cell uses any more are gone (compactPoints renumbers
    // the rest after the mapping).
    {
        std::vector<char> used(mesh_.points.size(), 0);
        markUsedPoints(used);
        EdgeMap kept;
        kept.reserve(edgeMid_.size());
        for (const auto& [k, m] : edgeMid_)
            if (used[m]) kept[k] = m;
        edgeMid_ = std::move(kept);
        if (!externalPatch_.empty()) unrefineUsed_ = std::move(used);
    }

    rankBoundaryFaces(oldFace, nOldInternal, nOldFaces);
    const std::vector<Key> keys = buildMesh();
    unrefineUsed_.clear();
    const label nF = mesh_.nFaces();
    map.faceKind.assign(static_cast<std::size_t>(nF), HexRefinementMap::FaceKind::copy);
    map.faceMap.assign(static_cast<std::size_t>(nF), -1);
    map.faceSources.assign(static_cast<std::size_t>(nF), {});
    for (label f = 0; f < nF; ++f) {
        const auto it = oldFace.find(keys[f]);
        if (it != oldFace.end()) {
            map.faceMap[f] = it->second;
            continue;
        }
        const auto ch = faceChildren_.find(keys[f]);
        if (ch == faceChildren_.end()) throw std::runtime_error("hex unrefinement: face without a source");
        map.faceKind[f] = HexRefinementMap::FaceKind::merged;
        for (const Key& k : ch->second) map.faceSources[f].push_back(oldFace.at(k));
    }
    const std::vector<label> newIndex = compactPoints();
    extKeep_.clear();
    map.pointMap.assign(mesh_.points.size(), -1);
    for (std::size_t p = 0; p < newIndex.size(); ++p) {
        if (newIndex[p] >= 0) map.pointMap[newIndex[p]] = static_cast<label>(p);
    }
    return map;
}

void HexRefinement::markUsedPoints(std::vector<char>& used) const {
    for (std::size_t c = 0; c < anchors_.size(); ++c) {
        if (frozen_[c] >= 0) continue;
        for (label p : anchors_[c]) used[p] = 1;
    }
    for (const auto& faces : frozenFaces_) {
        for (const auto& f : faces) {
            for (label p : f) used[p] = 1;
        }
    }
    // The partner of a used coupled point stays (the partner face is split).
    for (const auto& [p, q] : pointPartner_) {
        if (used[p]) used[q] = 1;
    }
    // Points of processor faces the other side keeps split.
    for (label p : extKeep_) used[static_cast<std::size_t>(p)] = 1;
}

std::vector<label> HexRefinement::compactPoints() {
    const label nP = static_cast<label>(mesh_.points.size());
    std::vector<char> used(static_cast<std::size_t>(nP), 0);
    markUsedPoints(used);
    std::vector<label> newIndex(static_cast<std::size_t>(nP), -1);
    std::vector<Vec3> pts;
    std::vector<label> lev;
    for (label p = 0; p < nP; ++p) {
        if (!used[p]) continue;
        newIndex[p] = static_cast<label>(pts.size());
        pts.push_back(mesh_.points[p]);
        lev.push_back(pointLevel_[p]);
    }
    if (static_cast<label>(pts.size()) == nP) return newIndex;
    remapPoints(newIndex, std::move(pts), std::move(lev));
    return newIndex;
}

void HexRefinement::remapPoints(const std::vector<label>& newIndex, std::vector<Vec3> pts, std::vector<label> lev) {
    usersValid_ = false;  // cells or points renumbered
    mesh_.points = std::move(pts);
    pointLevel_ = std::move(lev);
    for (std::size_t c = 0; c < anchors_.size(); ++c) {
        if (frozen_[c] >= 0) continue;
        for (label& p : anchors_[c]) p = newIndex[p];
    }
    for (auto& faces : frozenFaces_) {
        for (auto& f : faces) {
            for (label& p : f) p = newIndex[p];
        }
    }
    for (label& v : mesh_.faceVertices) v = newIndex[v];
    {
        std::map<std::vector<label>, label> m;
        for (const auto& [corners, id] : polyFaces_) {
            std::vector<label> nc;
            for (label p : corners)
                if (newIndex[p] >= 0) nc.push_back(newIndex[p]);
            if (nc.size() != corners.size()) continue;
            std::sort(nc.begin(), nc.end());
            m.emplace(std::move(nc), id);
        }
        polyFaces_ = std::move(m);
    }
    const auto mapKey = [&](const Key& k, Key& out) {
        for (int i = 0; i < 4; ++i) {
            if (k[i] < 0) {  // triangle, or the id of a face of more corners
                out[i] = k[i];
                continue;
            }
            if (newIndex[k[i]] < 0) return false;
            out[i] = newIndex[k[i]];
        }
        std::sort(out.begin(), out.end());
        return true;
    };
    {
        EdgeMap m;
        m.reserve(edgeMid_.size());
        for (const auto& [k, v] : edgeMid_) {
            const label a = newIndex[static_cast<label>(k >> 32)];
            const label b = newIndex[static_cast<label>(k & 0xffffffffu)];
            if (a >= 0 && b >= 0 && newIndex[v] >= 0) m[edgeKey(a, b)] = newIndex[v];
        }
        edgeMid_ = std::move(m);
    }
    {
        KeyMap<label> m;
        m.reserve(faceMid_.size());
        for (const auto& [k, v] : faceMid_) {
            Key nk;
            if (mapKey(k, nk) && newIndex[v] >= 0) m[nk] = newIndex[v];
        }
        faceMid_ = std::move(m);
    }
    {
        KeyMap<std::array<Key, 4>> m;
        m.reserve(faceChildren_.size());
        for (const auto& [k, v] : faceChildren_) {
            Key nk;
            std::array<Key, 4> nv{};
            bool ok = mapKey(k, nk);
            for (int i = 0; i < 4 && ok; ++i) ok = mapKey(v[i], nv[i]);
            if (ok) m[nk] = nv;
        }
        faceChildren_ = std::move(m);
    }
    {
        KeyMap<Key> m;
        m.reserve(faceParent_.size());
        for (const auto& [k, v] : faceParent_) {
            Key nk, nv;
            if (mapKey(k, nk) && mapKey(v, nv)) m[nk] = nv;
        }
        faceParent_ = std::move(m);
    }
    for (auto* mp : {&boundaryPatch_, &meshFace_}) {
        KeyMap<label> m;
        m.reserve(mp->size());
        for (const auto& [k, v] : *mp) {
            Key nk;
            if (mapKey(k, nk)) m[nk] = v;
        }
        *mp = std::move(m);
    }
    {
        std::unordered_map<label, label> m;
        for (const auto& [p, q] : pointPartner_) {
            if (newIndex[p] >= 0 && newIndex[q] >= 0) m[newIndex[p]] = newIndex[q];
        }
        pointPartner_ = std::move(m);
    }
    for (Split& s : splits_) {
        if (s.split) {
            // (an anchor or centre already removed stays -1)
            for (label& p : s.anchors) p = p >= 0 ? newIndex[p] : label(-1);
            s.centre = s.centre >= 0 ? newIndex[s.centre] : label(-1);
        } else {
            // Anchors of unsplit nodes are not used.
            s.centre = -1;
        }
    }
}

void HexRefinement::restore(const PolyMesh& target, const std::vector<label>& targetPointLevel) {
    restore(target, targetPointLevel, ReplaySync{});
}

void HexRefinement::restore(const PolyMesh& target, const std::vector<label>& targetPointLevel,
                            const ReplaySync& sync) {
    // A moving mesh's replay (a tolerance above the default): points added
    // while it moved sit off their parents' midpoints by an amount that
    // grows with the motion, so looser matches are tried in turn. A match is
    // taken only when every cell and face matches the mesh by its points.
    if (replayTolerance_ > scalar(0.01) && !replayRetrying_ && !sync.any) {
        const HexRefinement start = *this;
        std::string why;
        for (const scalar tol : {start.replayTolerance_, scalar(0.1), scalar(0.2), scalar(0.3)}) {
            if (tol < start.replayTolerance_) continue;
            *this = start;
            replayTolerance_ = tol;
            replayRetrying_ = true;
            try {
                restore(target, targetPointLevel, sync);
                replayRetrying_ = false;
                replayTolerance_ = start.replayTolerance_;
                return;
            } catch (const std::runtime_error& e) {
                if (why.empty()) why = e.what();
            }
        }
        *this = start;
        throw std::runtime_error(why);
    }
    usersValid_ = false;  // cells or points renumbered
    const auto fail = [](const std::string& why) {
        throw std::runtime_error("the refined mesh does not match the starting mesh refined by hexRef8: " + why);
    };
    if (targetPointLevel.size() != target.points.size()) fail("pointLevel has the wrong size");
    // Point lookup by position: a grid of a tenth of the smallest edge.
    scalar minEdge = std::numeric_limits<scalar>::max();
    for (label f = 0; f < target.nFaces(); ++f) {
        const label* v = target.face(f);
        const label n = target.faceSize(f);
        for (label k = 0; k < n; ++k)
            minEdge = std::min(minEdge, mag(target.points[v[k]] - target.points[v[(k + 1) % n]]));
    }
    if (!(minEdge > 0)) fail("zero-length edge");
    const scalar tol = minEdge * replayTolerance_, h = std::max(minEdge / 10, tol);
    const auto cellOf = [&](const Vec3& x) {
        return std::array<long long, 3>{static_cast<long long>(std::floor(x.x / h)),
                                        static_cast<long long>(std::floor(x.y / h)),
                                        static_cast<long long>(std::floor(x.z / h))};
    };
    struct GridHash {
        std::size_t operator()(const std::array<long long, 3>& k) const {
            return static_cast<std::size_t>(k[0] * 73856093LL ^ k[1] * 19349663LL ^ k[2] * 83492791LL);
        }
    };
    std::unordered_map<std::array<long long, 3>, std::vector<label>, GridHash> grid;
    for (std::size_t p = 0; p < target.points.size(); ++p)
        grid[cellOf(target.points[p])].push_back(static_cast<label>(p));
    const auto find = [&](const Vec3& x) {
        const auto c = cellOf(x);
        label best = -1;
        scalar bd = tol;
        for (long long i = -1; i <= 1; ++i)
            for (long long j = -1; j <= 1; ++j)
                for (long long k = -1; k <= 1; ++k) {
                    const auto it = grid.find({c[0] + i, c[1] + j, c[2] + k});
                    if (it == grid.end()) continue;
                    for (label p : it->second) {
                        const scalar d = mag(target.points[p] - x);
                        if (d < bd) {
                            bd = d;
                            best = p;
                        }
                    }
                }
        return best;
    };
    // Replay, one level at a time.
    for (label level = 0;; ++level) {
        const MeshGeometry g = computeGeometry(mesh_);
        std::vector<label> cells;
        for (label c = 0; c < mesh_.nCells; ++c) {
            if (cellLevel_[c] != level || frozen_[c] >= 0) continue;
            const label p = find(g.cellCentres[c]);
            if (p >= 0 && targetPointLevel[p] == level + 1) cells.push_back(c);
        }
        if (sync.any ? !sync.any(!cells.empty()) : cells.empty()) break;
        std::vector<Vec3> fc = g.faceCentres;
        if (sync.before) {
            std::vector<char> flags(static_cast<std::size_t>(mesh_.nCells), 0);
            for (label c : cells) flags[static_cast<std::size_t>(c)] = 1;
            sync.before(*this, flags, fc);
        }
        HexRefinementMap map = refine(cells, g.cellCentres, fc);
        if (sync.after) sync.after(*this, map);
    }
    if (sync.before) {
        // Points of the processor faces that the other side split: no cell
        // here has them as corners, but its faces use them.
        std::vector<label> keep;
        for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f) {
            const label* v = mesh_.face(f);
            keep.insert(keep.end(), v, v + mesh_.faceSize(f));
        }
        setExternalKeep(std::move(keep));
    }
    compactPoints();
    if (mesh_.nCells != target.nCells || mesh_.points.size() != target.points.size() ||
        mesh_.nFaces() != target.nFaces())
        fail(std::to_string(mesh_.nCells) + " cells, " + std::to_string(mesh_.points.size()) +
             " points after the replay, " + std::to_string(target.nCells) + " cells and " +
             std::to_string(target.points.size()) + " points in the mesh");
    // Points: the target's numbering and positions.
    std::vector<label> pointMap(mesh_.points.size(), -1);
    std::vector<char> taken(target.points.size(), 0);
    for (std::size_t p = 0; p < mesh_.points.size(); ++p) {
        const label q = find(mesh_.points[p]);
        if (q < 0 || taken[q]) fail("no matching point at a refined point");
        taken[q] = 1;
        pointMap[p] = q;
    }
    std::vector<label> lev(target.points.size());
    for (std::size_t p = 0; p < pointMap.size(); ++p) lev[pointMap[p]] = pointLevel_[p];
    for (std::size_t q = 0; q < lev.size(); ++q) {
        if (lev[q] != targetPointLevel[q]) fail("point levels differ");
    }
    remapPoints(pointMap, target.points, lev);
    // Cells: matched by their point sets.
    std::map<std::vector<label>, label> targetCell;
    {
        std::vector<std::vector<label>> cp(static_cast<std::size_t>(target.nCells));
        for (label f = 0; f < target.nFaces(); ++f) {
            const label* v = target.face(f);
            for (label k = 0; k < target.faceSize(f); ++k) {
                cp[target.owner[f]].push_back(v[k]);
                if (f < target.nInternalFaces()) cp[target.neighbour[f]].push_back(v[k]);
            }
        }
        for (std::size_t c = 0; c < cp.size(); ++c) {
            std::sort(cp[c].begin(), cp[c].end());
            cp[c].erase(std::unique(cp[c].begin(), cp[c].end()), cp[c].end());
            targetCell[cp[c]] = static_cast<label>(c);
        }
    }
    const std::vector<std::vector<label>> mine = cellPoints();
    std::vector<label> cellMap(mine.size(), -1);
    std::vector<char> cellTaken(static_cast<std::size_t>(target.nCells), 0);
    for (std::size_t c = 0; c < mine.size(); ++c) {
        const auto it = targetCell.find(mine[c]);
        if (it == targetCell.end() || cellTaken[it->second]) fail("no matching cell");
        cellTaken[it->second] = 1;
        cellMap[c] = it->second;
    }
    {
        std::vector<std::array<label, 8>> a(anchors_.size());
        std::vector<label> cl(anchors_.size()), cs(anchors_.size()), fz(anchors_.size());
        for (std::size_t c = 0; c < cellMap.size(); ++c) {
            a[cellMap[c]] = anchors_[c];
            cl[cellMap[c]] = cellLevel_[c];
            cs[cellMap[c]] = cellSplit_[c];
            fz[cellMap[c]] = frozen_[c];
        }
        anchors_ = std::move(a);
        frozen_ = std::move(fz);
        cellLevel_ = std::move(cl);
        cellSplit_ = std::move(cs);
    }
    // Faces: the target's numbering, matched by their point sets.
    std::map<std::vector<label>, label> targetFace;
    for (label f = 0; f < target.nFaces(); ++f) {
        std::vector<label> v(target.face(f), target.face(f) + target.faceSize(f));
        std::sort(v.begin(), v.end());
        targetFace[v] = f;
    }
    KeyMap<label> faces;
    for (const auto& [key, f] : meshFace_) {
        std::vector<label> v(mesh_.face(f), mesh_.face(f) + mesh_.faceSize(f));
        std::sort(v.begin(), v.end());
        const auto it = targetFace.find(v);
        if (it == targetFace.end()) fail("no matching face");
        faces[key] = it->second;
    }
    if (faces.size() != static_cast<std::size_t>(target.nFaces())) fail("face counts differ");
    for (std::size_t pi = 0; pi < target.patches.size() && pi < mesh_.patches.size(); ++pi) {
        if (target.patches[pi].size != mesh_.patches[pi].size)
            fail("patch " + target.patches[pi].name + " sizes differ");
    }
    meshFace_ = std::move(faces);
    mesh_ = target;
}

void HexRefinement::refinementHistory(std::vector<std::pair<label, std::vector<label>>>& splitCells,
                                      std::vector<label>& visibleCells, bool anchorLabelOrder) const {
    // Entries in use: the leaves below a split and their ancestors,
    // renumbered in their order here.
    std::vector<label> index(splits_.size(), -1);
    std::vector<label> order;
    const std::function<label(label)> use = [&](label n) -> label {
        if (index[n] >= 0) return index[n];
        if (splits_[n].parent >= 0) use(splits_[n].parent);
        index[n] = static_cast<label>(order.size());
        order.push_back(n);
        return index[n];
    };
    visibleCells.assign(anchors_.size(), -1);
    for (std::size_t c = 0; c < anchors_.size(); ++c) {
        const label n = cellSplit_[c];
        if (n >= 0 && splits_[n].parent >= 0) visibleCells[c] = use(n);
    }
    // (Every child of a split entry leads to a cell, so all are numbered.)
    splitCells.clear();
    for (std::size_t k = 0; k < order.size(); ++k) {
        const Split& s = splits_[order[k]];
        std::vector<label> children;
        if (s.split) {
            if (anchorLabelOrder) {
                std::array<int, 8> k{0, 1, 2, 3, 4, 5, 6, 7};
                std::sort(k.begin(), k.end(), [&](int x, int y) { return s.anchors[x] < s.anchors[y]; });
                for (int i : k) children.push_back(use(s.children[i]));
            } else {
                for (label ch : s.children) children.push_back(use(ch));
            }
        }
        splitCells.emplace_back(s.parent >= 0 ? index[s.parent] : label(-1), std::move(children));
    }
}

std::vector<std::vector<label>> HexRefinement::cellPoints() const {
    std::vector<std::vector<label>> out(static_cast<std::size_t>(mesh_.nCells));
    for (label f = 0; f < mesh_.nFaces(); ++f) {
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) {
            out[mesh_.owner[f]].push_back(v[k]);
            if (f < mesh_.nInternalFaces()) out[mesh_.neighbour[f]].push_back(v[k]);
        }
    }
    for (auto& l : out) {
        std::sort(l.begin(), l.end());
        l.erase(std::unique(l.begin(), l.end()), l.end());
    }
    return out;
}

std::vector<std::vector<label>> HexRefinement::pointCells() const {
    const auto cp = cellPoints();
    std::vector<std::vector<label>> out(mesh_.points.size());
    for (std::size_t c = 0; c < cp.size(); ++c) {
        for (label p : cp[c]) out[p].push_back(static_cast<label>(c));
    }
    return out;
}

void HexRefinement::setPoints(std::vector<Vec3> points) {
    if (points.size() != mesh_.points.size())
        throw std::logic_error("HexRefinement::setPoints: " + std::to_string(points.size()) + " points, the mesh has " +
                               std::to_string(mesh_.points.size()));
    mesh_.points = std::move(points);
}

}  // namespace vela
