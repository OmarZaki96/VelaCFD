// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Clean-up shared by Vela's own meshers.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::meshing {

// Cells cut off from the rest of the fluid (closed in by walls, such as a
// pocket between parts) leave the pressure equation singular: all but the
// largest connected group of cells are dropped, with their faces.
// `cellMap` / `faceMap` (if given) get old -> new numbers (-1: dropped).
inline std::size_t dropCutOffCells(PolyMesh& m, std::vector<label>* cellMap = nullptr,
                                   std::vector<label>* faceMap = nullptr) {
    const auto nC = static_cast<std::size_t>(m.nCells);
    std::vector<label> up(nC);
    for (std::size_t c = 0; c < nC; ++c) up[c] = static_cast<label>(c);
    auto root = [&](label c) {
        while (up[static_cast<std::size_t>(c)] != c) {
            up[static_cast<std::size_t>(c)] = up[static_cast<std::size_t>(up[static_cast<std::size_t>(c)])];
            c = up[static_cast<std::size_t>(c)];
        }
        return c;
    };
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const label a = root(m.owner[static_cast<std::size_t>(f)]), b = root(m.neighbour[static_cast<std::size_t>(f)]);
        if (a != b) up[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
    }
    std::vector<std::size_t> size(nC, 0);
    for (std::size_t c = 0; c < nC; ++c) ++size[static_cast<std::size_t>(root(static_cast<label>(c)))];
    const auto biggest = static_cast<label>(std::max_element(size.begin(), size.end()) - size.begin());
    std::vector<label> renum(nC, -1);
    label nNew = 0;
    for (std::size_t c = 0; c < nC; ++c)
        if (root(static_cast<label>(c)) == biggest) renum[c] = nNew++;
    const auto dropped = static_cast<std::size_t>(m.nCells - nNew);
    if (cellMap) *cellMap = renum;
    if (faceMap) {
        faceMap->resize(static_cast<std::size_t>(m.nFaces()));
        for (label f = 0; f < m.nFaces(); ++f) (*faceMap)[static_cast<std::size_t>(f)] = f;
    }
    if (dropped == 0) return 0;
    if (faceMap) std::fill(faceMap->begin(), faceMap->end(), -1);
    PolyMesh r;
    r.nCells = nNew;
    r.faceOffsets.push_back(0);
    std::vector<label> pointNew(m.points.size(), -1);
    auto addFace = [&](label f) {
        if (faceMap) (*faceMap)[static_cast<std::size_t>(f)] = r.nFaces();
        const label* x = m.face(f);
        for (label k = 0; k < m.faceSize(f); ++k) {
            label& q = pointNew[static_cast<std::size_t>(x[k])];
            if (q < 0) {
                q = static_cast<label>(r.points.size());
                r.points.push_back(m.points[static_cast<std::size_t>(x[k])]);
            }
            r.faceVertices.push_back(q);
        }
        r.faceOffsets.push_back(static_cast<label>(r.faceVertices.size()));
        r.owner.push_back(renum[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])]);
    };
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        if (renum[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])] < 0) continue;
        addFace(f);
        r.neighbour.push_back(renum[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])]);
    }
    for (const Patch& p : m.patches) {
        Patch q = p;
        q.start = r.nFaces();
        for (label i = 0; i < p.size; ++i)
            if (renum[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(p.start + i)])] >= 0)
                addFace(p.start + i);
        q.size = r.nFaces() - q.start;
        r.patches.push_back(q);
    }
    m = std::move(r);
    return dropped;
}

// A zone surface meshed as a sheet leaves two walls on every face of it,
// one per side (patches `a` and `b`), with the same points in opposite
// order. Each pair becomes one internal face (internal faces then sorted
// by owner and neighbour); the two patches are removed. Faces of `a` or
// `b` without a partner stay walls on their patch, which then stays.
// Returns the number of faces joined.
// `bCells` gets, per joined face (by its new index), the cell that had
// the wall of patch b.
inline std::size_t joinBafflePairs(PolyMesh& m, label a, label b, std::size_t& unmatched,
                                   std::vector<std::pair<label, label>>* bCells = nullptr,
                                   std::vector<label>* oldToNew = nullptr) {
    unmatched = 0;
    std::map<std::vector<label>, std::vector<label>> byPoints;
    for (label p : {a, b}) {
        const Patch& pa = m.patches[static_cast<std::size_t>(p)];
        for (label i = 0; i < pa.size; ++i) {
            const label f = pa.start + i;
            std::vector<label> k(m.face(f), m.face(f) + m.faceSize(f));
            std::sort(k.begin(), k.end());
            byPoints[k].push_back(f);
        }
    }
    std::vector<char> joined(static_cast<std::size_t>(m.nFaces()), 0);
    struct Inner {
        label own, nei, src;  // src: the face whose points go in (reversed if flip)
        bool flip = false;
        label bCell = -1;  // joined faces: the cell on side b
    };
    std::vector<Inner> inner;
    inner.reserve(static_cast<std::size_t>(m.nInternalFaces()) + byPoints.size());
    for (label f = 0; f < m.nInternalFaces(); ++f)
        inner.push_back({m.owner[static_cast<std::size_t>(f)], m.neighbour[static_cast<std::size_t>(f)], f, false});
    std::size_t nJoined = 0;
    for (const auto& [k, fs] : byPoints) {
        (void)k;
        if (fs.size() != 2) {
            unmatched += fs.size();
            if (std::getenv("VELA_ZONE_DEBUG")) {
                std::cout << "unmatched";
                for (label f : fs)
                    std::cout << " face " << f << " patch " << m.whichPatch(f) << " cell "
                              << m.owner[static_cast<std::size_t>(f)];
                std::cout << " points";
                for (label q : k) std::cout << " " << q;
                std::cout << "\n";
            }
            continue;
        }
        const label c0 = m.owner[static_cast<std::size_t>(fs[0])], c1 = m.owner[static_cast<std::size_t>(fs[1])];
        if (c0 == c1) {
            unmatched += 2;
            continue;
        }
        // The face of the lower cell points out of it, into the other.
        const label onB = m.whichPatch(fs[0]) == b ? c0 : c1;
        inner.push_back(c0 < c1 ? Inner{c0, c1, fs[0], false, onB} : Inner{c1, c0, fs[1], false, onB});
        joined[static_cast<std::size_t>(fs[0])] = joined[static_cast<std::size_t>(fs[1])] = 1;
        ++nJoined;
    }
    // A face split on one side only (a wall face with an inverted pyramid
    // is cut along diagonals): the pieces of one side that lie within an
    // unmatched face of the other, covering it, are its partners.
    {
        auto faceArea = [&](label f, bool rev) {
            const label* x = m.face(f);
            const label n = m.faceSize(f);
            Vec3 c{0, 0, 0}, a{0, 0, 0};
            for (label k = 0; k < n; ++k) c = c + m.points[static_cast<std::size_t>(x[k])];
            c = c * (scalar(1) / static_cast<scalar>(n));
            for (label k = 0; k < n; ++k) {
                const Vec3& p = m.points[static_cast<std::size_t>(x[k])];
                const Vec3& q = m.points[static_cast<std::size_t>(x[(k + 1) % n])];
                a = a + cross(p - c, q - c) * scalar(0.5);
            }
            return rev ? a * scalar(-1) : a;
        };
        for (int pass = 0; pass < 2; ++pass) {
            const label big = pass == 0 ? b : a, small = pass == 0 ? a : b;
            std::map<label, std::vector<label>> piecesAt;  // point -> unmatched faces of `small`
            const Patch& ps = m.patches[static_cast<std::size_t>(small)];
            for (label i = 0; i < ps.size; ++i) {
                const label f = ps.start + i;
                if (joined[static_cast<std::size_t>(f)]) continue;
                for (label k = 0; k < m.faceSize(f); ++k) piecesAt[m.face(f)[k]].push_back(f);
            }
            const Patch& pb = m.patches[static_cast<std::size_t>(big)];
            for (label i = 0; i < pb.size; ++i) {
                const label g = pb.start + i;
                if (joined[static_cast<std::size_t>(g)] || m.faceSize(g) < 4) continue;
                std::vector<label> gp(m.face(g), m.face(g) + m.faceSize(g));
                std::sort(gp.begin(), gp.end());
                std::vector<label> cand;
                for (label q : gp)
                    for (label f : piecesAt[q]) {
                        if (joined[static_cast<std::size_t>(f)]) continue;
                        bool within = true;
                        for (label k = 0; k < m.faceSize(f) && within; ++k)
                            within = std::binary_search(gp.begin(), gp.end(), m.face(f)[k]);
                        if (within) cand.push_back(f);
                    }
                std::sort(cand.begin(), cand.end());
                cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
                if (cand.size() < 2) continue;
                // The pieces' areas (reversed: they face the other way) add
                // up to the face's.
                const Vec3 ag = faceArea(g, false);
                Vec3 sum{0, 0, 0};
                for (label f : cand) sum = sum + faceArea(f, true);
                const Vec3 d = sum - ag;
                if (dot(d, d) > scalar(1e-12) * dot(ag, ag)) continue;
                const label cg = m.owner[static_cast<std::size_t>(g)];
                for (label f : cand) {
                    const label cf = m.owner[static_cast<std::size_t>(f)];
                    if (cf == cg) continue;
                    // The piece points out of its cell: as it is when its
                    // cell is the lower one, reversed otherwise.
                    const label onB = big == b ? cg : cf;
                    inner.push_back(cf < cg ? Inner{cf, cg, f, false, onB} : Inner{cg, cf, f, true, onB});
                    joined[static_cast<std::size_t>(f)] = 1;
                    ++nJoined;
                }
                joined[static_cast<std::size_t>(g)] = 1;
                unmatched -= cand.size() + 1;
            }
        }
    }
    if (oldToNew) {
        oldToNew->assign(static_cast<std::size_t>(m.nFaces()), -1);
        if (nJoined == 0)
            for (label f = 0; f < m.nFaces(); ++f) (*oldToNew)[static_cast<std::size_t>(f)] = f;
    }
    if (nJoined == 0) return 0;
    std::stable_sort(inner.begin(), inner.end(),
                     [](const Inner& x, const Inner& y) { return std::tie(x.own, x.nei) < std::tie(y.own, y.nei); });
    PolyMesh r;
    r.nCells = m.nCells;
    r.points = m.points;
    r.faceOffsets.push_back(0);
    auto addFace = [&](label f, label own) {
        r.faceVertices.insert(r.faceVertices.end(), m.face(f), m.face(f) + m.faceSize(f));
        r.faceOffsets.push_back(static_cast<label>(r.faceVertices.size()));
        r.owner.push_back(own);
    };
    for (const Inner& x : inner) {
        if (bCells && x.bCell >= 0) bCells->emplace_back(r.nFaces(), x.bCell);
        if (oldToNew && x.bCell < 0) (*oldToNew)[static_cast<std::size_t>(x.src)] = r.nFaces();
        addFace(x.src, x.own);
        if (x.flip) std::reverse(r.faceVertices.end() - m.faceSize(x.src), r.faceVertices.end());
        r.neighbour.push_back(x.nei);
    }
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        Patch q = m.patches[p];
        q.start = r.nFaces();
        for (label i = 0; i < m.patches[p].size; ++i) {
            const label f = m.patches[p].start + i;
            if (joined[static_cast<std::size_t>(f)]) continue;
            if (oldToNew) (*oldToNew)[static_cast<std::size_t>(f)] = r.nFaces();
            addFace(f, m.owner[static_cast<std::size_t>(f)]);
        }
        q.size = r.nFaces() - q.start;
        if ((static_cast<label>(p) == a || static_cast<label>(p) == b) && q.size == 0) continue;
        r.patches.push_back(q);
    }
    m = std::move(r);
    return nJoined;
}

}  // namespace vela::meshing
