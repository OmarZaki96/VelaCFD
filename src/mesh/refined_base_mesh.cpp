// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The level-0 hexahedral mesh a hexRef8-refined mesh was refined from,
// rebuilt from the refined mesh, its pointLevel and its refinementHistory
// (see refined_base_mesh.hpp).
#include "vela/mesh/refined_base_mesh.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace vela {

namespace {

// Corners of each hex face, outward, for corners numbered i + 2j + 4k.
constexpr int kHexFaces[6][4] = {
    {0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6},
};

// The corners of a hex in i + 2j + 4k order (right-handed) from its
// corner adjacency (each corner has three edge neighbours).
std::array<label, 8> orderHex(const std::map<label, std::set<label>>& adj, const std::vector<Vec3>& points,
                              label baseCell) {
    const auto fail = [&] {
        throw std::runtime_error("refined starting mesh: level-0 cell " + std::to_string(baseCell) +
                                 " is not a hexahedron");
    };
    if (adj.size() != 8) fail();
    for (const auto& [p, nb] : adj)
        if (nb.size() != 3) fail();
    const auto common = [&](label a, label b, label not1) {
        for (label q : adj.at(a))
            if (q != not1 && adj.at(b).count(q)) return q;
        return label(-1);
    };
    std::array<label, 8> a{};
    a[0] = adj.begin()->first;
    std::vector<label> nb(adj.at(a[0]).begin(), adj.at(a[0]).end());
    a[1] = nb[0];
    a[2] = nb[1];
    a[4] = nb[2];
    const Vec3 t = cross(points[a[1]] - points[a[0]], points[a[2]] - points[a[0]]);
    if (dot(t, points[a[4]] - points[a[0]]) < 0) std::swap(a[2], a[4]);
    a[3] = common(a[1], a[2], a[0]);
    a[5] = common(a[1], a[4], a[0]);
    a[6] = common(a[2], a[4], a[0]);
    a[7] = -1;
    for (label q : adj.at(a[3]))
        if (q != a[1] && q != a[2]) a[7] = q;
    for (label q : a)
        if (q < 0) fail();
    return a;
}

}  // namespace

PolyMesh refinedBaseMesh(const PolyMesh& mesh, const std::vector<label>& pointLevel,
                         const std::vector<label>& splitParent, const std::vector<label>& visibleCells) {
    const label nCells = mesh.nCells;
    if (static_cast<label>(pointLevel.size()) != mesh.nPoints())
        throw std::runtime_error("refined starting mesh: pointLevel has " + std::to_string(pointLevel.size()) +
                                 " entries for " + std::to_string(mesh.nPoints()) + " points");
    if (static_cast<label>(visibleCells.size()) != nCells)
        throw std::runtime_error("refined starting mesh: refinementHistory has " +
                                 std::to_string(visibleCells.size()) + " visible cells for " +
                                 std::to_string(nCells) + " cells");
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        cellFaces[mesh.owner[f]].push_back(f);
        if (f < mesh.nInternalFaces()) cellFaces[mesh.neighbour[f]].push_back(f);
    }

    // Group the cells by level-0 cell (the root of their split entries) and,
    // for refined ones, by the root's child (the octant at one corner).
    std::map<label, label> rootIndex;  // root split entry -> base cell
    std::vector<label> baseOf(static_cast<std::size_t>(nCells), -1);
    std::vector<label> octantOf(static_cast<std::size_t>(nCells), -1);  // the root's child entry
    std::vector<char> baseRefined;
    label nBase = 0;
    const label nSplit = static_cast<label>(splitParent.size());
    for (label c = 0; c < nCells; ++c) {
        label e = visibleCells[c];
        if (e < 0) {
            baseOf[c] = nBase++;
            baseRefined.push_back(0);
            continue;
        }
        label child = -1;
        for (label guard = 0; e >= 0 && splitParent.at(static_cast<std::size_t>(e)) >= 0; ++guard) {
            if (guard > nSplit) throw std::runtime_error("refined starting mesh: refinementHistory has a cycle");
            child = e;
            e = splitParent[static_cast<std::size_t>(e)];
        }
        if (child < 0) {  // a split entry without parent holding a visible cell: an unrefined cell
            baseOf[c] = nBase++;
            baseRefined.push_back(0);
            continue;
        }
        auto [it, added] = rootIndex.emplace(e, nBase);
        if (added) {
            ++nBase;
            baseRefined.push_back(1);
        }
        baseOf[c] = it->second;
        octantOf[c] = child;
    }

    // Corner adjacency of each level-0 cell.
    std::vector<std::map<label, std::set<label>>> adj(static_cast<std::size_t>(nBase));
    std::vector<std::vector<label>> leaves(static_cast<std::size_t>(nBase));
    for (label c = 0; c < nCells; ++c) leaves[baseOf[c]].push_back(c);
    for (label b = 0; b < nBase; ++b) {
        auto& A = adj[b];
        if (!baseRefined[b]) {
            // An unrefined cell: its level-0 points are its corners. A face
            // towards a refined neighbour is split in four (each part with one
            // corner): an edge runs between consecutive corners of a face, or
            // between the two corners next to the same edge midpoint.
            const label c = leaves[b][0];
            std::map<label, std::set<label>> midCorners;
            for (label f : cellFaces[c]) {
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                for (label k = 0; k < n; ++k) {
                    const label p = v[k], q = v[(k + 1) % n];
                    const bool pc = pointLevel[p] == 0, qc = pointLevel[q] == 0;
                    if (pc && qc) {
                        A[p].insert(q);
                        A[q].insert(p);
                    } else if (pc) {
                        midCorners[q].insert(p);
                    } else if (qc) {
                        midCorners[p].insert(q);
                    }
                }
            }
            for (const auto& [m, cs] : midCorners) {
                if (cs.size() != 2) continue;
                const label p = *cs.begin(), q = *cs.rbegin();
                A[p].insert(q);
                A[q].insert(p);
            }
            continue;
        }
        // A refined cell: each octant holds one corner; corners are edge
        // neighbours where their octants share a face.
        std::map<label, label> octantCorner;
        for (label c : leaves[b]) {
            for (label f : cellFaces[c]) {
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const label p = mesh.face(f)[k];
                    if (pointLevel[p] != 0) continue;
                    auto [it, added] = octantCorner.emplace(octantOf[c], p);
                    if (!added && it->second != p)
                        throw std::runtime_error("refined starting mesh: a refined cell's octant has two level-0 points");
                }
            }
        }
        if (octantCorner.size() != 8)
            throw std::runtime_error("refined starting mesh: a refined level-0 cell does not have 8 octants");
        for (label c : leaves[b]) {
            for (label f : cellFaces[c]) {
                if (f >= mesh.nInternalFaces()) continue;
                const label o = mesh.owner[f], n = mesh.neighbour[f];
                if (baseOf[o] != b || baseOf[n] != b || octantOf[o] == octantOf[n]) continue;
                const label p = octantCorner.at(octantOf[o]), q = octantCorner.at(octantOf[n]);
                A[p].insert(q);
                A[q].insert(p);
            }
        }
        for (const auto& [oct, p] : octantCorner) A[p];  // every corner present
    }

    // The base hexes, their faces and the level-0 points.
    std::vector<std::array<label, 8>> hexes(static_cast<std::size_t>(nBase));
    for (label b = 0; b < nBase; ++b) hexes[b] = orderHex(adj[b], mesh.points, b);
    std::vector<label> newPoint(mesh.points.size(), -1);
    PolyMesh base;
    for (label p = 0; p < mesh.nPoints(); ++p) {
        if (pointLevel[p] != 0) continue;
        newPoint[p] = static_cast<label>(base.points.size());
        base.points.push_back(mesh.points[p]);
    }
    struct BaseFace {
        std::array<label, 4> corners;  // outward from `cell`
        label cell;
        label other = -1;
    };
    std::map<std::array<label, 4>, label> byKey;
    std::vector<BaseFace> faces;
    for (label b = 0; b < nBase; ++b) {
        for (const auto& lf : kHexFaces) {
            std::array<label, 4> v{hexes[b][lf[0]], hexes[b][lf[1]], hexes[b][lf[2]], hexes[b][lf[3]]};
            std::array<label, 4> key = v;
            std::sort(key.begin(), key.end());
            auto [it, added] = byKey.emplace(key, static_cast<label>(faces.size()));
            if (added) {
                faces.push_back({v, b});
            } else {
                BaseFace& bf = faces[it->second];
                if (bf.other >= 0) throw std::runtime_error("refined starting mesh: a face has three cells");
                bf.other = b;
                if (b < bf.cell) {  // the lower cell owns the face
                    bf.other = bf.cell;
                    bf.cell = b;
                    bf.corners = v;
                }
            }
        }
    }
    // Patch of each boundary face: the patch of the refined mesh's boundary
    // face at its first corner that lies in it (normals aligned).
    const auto faceNormal = [&](const std::vector<Vec3>& pts) {
        Vec3 n{};
        for (std::size_t k = 0; k < pts.size(); ++k) n = n + cross(pts[k], pts[(k + 1) % pts.size()]);
        return n / std::max(mag(n), scalar(1e-300));
    };
    std::vector<label> boundaryPatch(faces.size(), -1);
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const BaseFace& bf = faces[i];
        if (bf.other >= 0) continue;
        const Vec3 nF = faceNormal({mesh.points[bf.corners[0]], mesh.points[bf.corners[1]],
                                    mesh.points[bf.corners[2]], mesh.points[bf.corners[3]]});
        scalar best = -2;
        for (label c : leaves[bf.cell]) {
            for (label f : cellFaces[c]) {
                if (f < mesh.nInternalFaces()) continue;
                const label* v = mesh.face(f);
                if (std::find(v, v + mesh.faceSize(f), bf.corners[0]) == v + mesh.faceSize(f)) continue;
                std::vector<Vec3> pts;
                for (label k = 0; k < mesh.faceSize(f); ++k) pts.push_back(mesh.points[v[k]]);
                const scalar d = dot(faceNormal(pts), nF);
                if (d > best) {
                    best = d;
                    boundaryPatch[i] = mesh.whichPatch(f);
                }
            }
        }
        if (boundaryPatch[i] < 0 || best < 0.5)
            throw std::runtime_error("refined starting mesh: no boundary patch found for a level-0 face");
    }

    // Internal faces in upper-triangular order, then the patches.
    std::vector<label> order;
    for (std::size_t i = 0; i < faces.size(); ++i)
        if (faces[i].other >= 0) order.push_back(static_cast<label>(i));
    std::sort(order.begin(), order.end(), [&](label x, label y) {
        return std::pair(faces[x].cell, faces[x].other) < std::pair(faces[y].cell, faces[y].other);
    });
    const label nInternal = static_cast<label>(order.size());
    base.patches = mesh.patches;
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        base.patches[pi].start = static_cast<label>(order.size());
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (faces[i].other < 0 && boundaryPatch[i] == static_cast<label>(pi)) order.push_back(static_cast<label>(i));
        base.patches[pi].size = static_cast<label>(order.size()) - base.patches[pi].start;
    }
    base.faceOffsets.push_back(0);
    for (std::size_t k = 0; k < order.size(); ++k) {
        const BaseFace& bf = faces[order[k]];
        for (label p : bf.corners) base.faceVertices.push_back(newPoint[p]);
        base.faceOffsets.push_back(static_cast<label>(base.faceVertices.size()));
        base.owner.push_back(bf.cell);
        if (static_cast<label>(k) < nInternal) base.neighbour.push_back(bf.other);
    }
    base.nCells = nBase;
    base.validate();
    return base;
}

}  // namespace vela

#include <fstream>
#include <regex>
#include <sstream>

namespace vela {

void readRefinementHistory(const std::string& path, std::vector<label>& splitParent,
                           std::vector<label>& visibleCells) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    std::string s = ss.str();
    s = std::regex_replace(s, std::regex(R"(/\*[\s\S]*?\*/)"), " ");
    s = std::regex_replace(s, std::regex(R"(//[^\n]*)"), " ");
    const std::size_t header = s.find("FoamFile");
    if (header != std::string::npos) s = s.substr(s.find('}', header) + 1);
    if (s.find("binary") != std::string::npos && s.find('(') == std::string::npos)
        throw std::runtime_error(path + ": only ASCII refinementHistory files are supported");
    std::istringstream is(s);
    const auto expect = [&](char c) {
        char x = 0;
        if (!(is >> x) || x != c) throw std::runtime_error(path + ": unexpected format");
    };
    label n = 0;
    if (!(is >> n)) throw std::runtime_error(path + ": unexpected format");
    expect('(');
    splitParent.assign(static_cast<std::size_t>(n), -1);
    for (label i = 0; i < n; ++i) {
        label parent = 0, nChildren = 0;
        if (!(is >> parent >> nChildren)) throw std::runtime_error(path + ": unexpected format");
        expect('(');
        for (label k = 0; k < nChildren; ++k) {
            label child = 0;
            is >> child;
        }
        expect(')');
        splitParent[static_cast<std::size_t>(i)] = parent;
    }
    expect(')');
    label m = 0;
    if (!(is >> m)) throw std::runtime_error(path + ": unexpected format");
    visibleCells.assign(static_cast<std::size_t>(m), -1);
    char open = 0;
    is >> open;
    if (open == '{') {  // a uniform list: N{value}
        label v = -1;
        is >> v;
        expect('}');
        visibleCells.assign(static_cast<std::size_t>(m), v);
        return;
    }
    if (open != '(') throw std::runtime_error(path + ": unexpected format");
    for (label i = 0; i < m; ++i) is >> visibleCells[static_cast<std::size_t>(i)];
    expect(')');
}

}  // namespace vela
