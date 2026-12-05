// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/hex_refinement.hpp"

#include <algorithm>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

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

}  // namespace

std::size_t HexRefinement::KeyHash::operator()(const Key& k) const {
    std::size_t h = 1469598103934665603ull;
    for (label v : k) {
        h ^= static_cast<std::size_t>(v) + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    }
    return h;
}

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

HexRefinement::Key HexRefinement::faceKey(const std::array<label, 8>& anchors, int lf) {
    return sortedKey(anchors[kFaceCorners[lf][0]], anchors[kFaceCorners[lf][1]], anchors[kFaceCorners[lf][2]],
                     anchors[kFaceCorners[lf][3]]);
}

HexRefinement::HexRefinement(const PolyMesh& mesh) {
    const label nCells = mesh.nCells;
    const label nFaces = mesh.nFaces();
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    for (label f = 0; f < nFaces; ++f) {
        cellFaces[mesh.owner[f]].push_back(f);
        if (f < mesh.nInternalFaces()) cellFaces[mesh.neighbour[f]].push_back(f);
    }
    anchors_.resize(static_cast<std::size_t>(nCells));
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
            throw std::runtime_error("cell " + std::to_string(c) +
                                     " is not a hexahedron (dynamicRefineFvMesh refines hexahedral meshes only)");
        }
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
        const Vec3 t = tripleCheck(mesh.points[a[1]] - mesh.points[a[0]], mesh.points[a[2]] - mesh.points[a[0]]);
        if (dot(t, mesh.points[a[4]] - mesh.points[a[0]]) < 0) std::swap(a[2], a[4]);
        a[3] = common(a[1], a[2], a[0]);
        a[5] = common(a[1], a[4], a[0]);
        a[6] = common(a[2], a[4], a[0]);
        for (label q : adj[a[3]]) {
            if (q != a[1] && q != a[2]) a[7] = q;
        }
        anchors_[c] = a;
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
            boundaryPatch_[sortedKey(v[0], v[1], v[2], v[3])] = static_cast<label>(pi);
        }
    }
    // The starting mesh keeps its own face numbering (the fields read with
    // it are in that order); the first change renumbers.
    mesh_ = mesh;
    for (label f = 0; f < nFaces; ++f) {
        const label* v = mesh.face(f);
        meshFace_[sortedKey(v[0], v[1], v[2], v[3])] = f;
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

std::vector<HexRefinement::Key> HexRefinement::buildMesh() {
    const label nCells = static_cast<label>(anchors_.size());
    std::unordered_map<Key, std::vector<std::pair<label, int>>, KeyHash> users;
    users.reserve(static_cast<std::size_t>(nCells) * 4);
    for (label c = 0; c < nCells; ++c) {
        for (int lf = 0; lf < 6; ++lf) users[faceKey(anchors_[c], lf)].emplace_back(c, lf);
    }
    struct Face {
        label owner, neighbour, patch;
        label cell;  // the cell whose corners give the polygon
        int lf;
        bool reverse;
        Key key;
    };
    std::vector<Face> faces;
    faces.reserve(users.size());
    for (const auto& [key, us] : users) {
        if (us.size() == 2) {
            const auto& a = us[0].first < us[1].first ? us[0] : us[1];
            const auto& b = us[0].first < us[1].first ? us[1] : us[0];
            faces.push_back({a.first, b.first, -1, a.first, a.second, false, key});
            continue;
        }
        if (us.size() != 1) throw std::runtime_error("hex refinement: a face is shared by more than two cells");
        const auto [c, lf] = us[0];
        const auto ch = faceChildren_.find(key);
        if (ch != faceChildren_.end() && users.count(ch->second[0])) continue;  // the finer side emits
        const auto bp = boundaryPatch_.find(key);
        if (bp != boundaryPatch_.end()) {
            faces.push_back({c, -1, bp->second, c, lf, false, key});
            continue;
        }
        const auto par = faceParent_.find(key);
        const auto coarse = par == faceParent_.end() ? users.end() : users.find(par->second);
        if (coarse == users.end() || coarse->second.size() != 1) {
            throw std::runtime_error("hex refinement: unmatched face of cell " + std::to_string(c));
        }
        const label n = coarse->second[0].first;
        if (c < n) {
            faces.push_back({c, n, -1, c, lf, false, key});
        } else {
            faces.push_back({n, c, -1, c, lf, true, key});
        }
    }
    std::sort(faces.begin(), faces.end(), [](const Face& x, const Face& y) {
        const bool xi = x.neighbour >= 0, yi = y.neighbour >= 0;
        if (xi != yi) return xi;
        if (xi) return x.owner != y.owner ? x.owner < y.owner : x.neighbour < y.neighbour;
        if (x.patch != y.patch) return x.patch < y.patch;
        return x.owner != y.owner ? x.owner < y.owner : x.lf < y.lf;
    });
    mesh_.nCells = nCells;
    mesh_.faceOffsets.assign(1, 0);
    mesh_.faceVertices.clear();
    mesh_.owner.clear();
    mesh_.neighbour.clear();
    meshFace_.clear();
    std::vector<Key> keys;
    keys.reserve(faces.size());
    std::vector<label> poly;
    for (auto& pt : mesh_.patches) pt.size = 0;
    for (const Face& f : faces) {
        poly.clear();
        const auto& a = anchors_[f.cell];
        for (int k = 0; k < 4; ++k) {
            const label p = a[kFaceCorners[f.lf][k]], q = a[kFaceCorners[f.lf][(k + 1) % 4]];
            poly.push_back(p);
            appendEdge(p, q, poly);
        }
        if (f.reverse) std::reverse(poly.begin() + 1, poly.end());
        const label fi = static_cast<label>(mesh_.owner.size());
        mesh_.faceVertices.insert(mesh_.faceVertices.end(), poly.begin(), poly.end());
        mesh_.faceOffsets.push_back(static_cast<label>(mesh_.faceVertices.size()));
        mesh_.owner.push_back(f.owner);
        if (f.neighbour >= 0) {
            mesh_.neighbour.push_back(f.neighbour);
        } else {
            Patch& pt = mesh_.patches[f.patch];
            if (pt.size == 0) pt.start = fi;
            ++pt.size;
        }
        meshFace_[f.key] = fi;
        keys.push_back(f.key);
    }
    // Empty patches start where the previous patch ends.
    label next = mesh_.nInternalFaces();
    for (auto& pt : mesh_.patches) {
        if (pt.size == 0) pt.start = next;
        next = pt.start + pt.size;
    }
    return keys;
}

void HexRefinement::consistentRefinement(std::vector<char>& refine) const {
    const label nInt = mesh_.nInternalFaces();
    for (bool changed = true; changed;) {
        changed = false;
        for (label f = 0; f < nInt; ++f) {
            const label o = mesh_.owner[f], n = mesh_.neighbour[f];
            const label lo = cellLevel_[o] + (refine[o] ? 1 : 0), ln = cellLevel_[n] + (refine[n] ? 1 : 0);
            if (lo > ln + 1 && !refine[n]) {
                refine[n] = 1;
                changed = true;
            } else if (ln > lo + 1 && !refine[o]) {
                refine[o] = 1;
                changed = true;
            }
        }
    }
}

HexRefinementMap HexRefinement::refine(const std::vector<label>& cellsIn, const std::vector<Vec3>& cellCentres,
                                       const std::vector<Vec3>& faceCentres) {
    std::vector<label> cells = cellsIn;
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    const label nOldCells = static_cast<label>(anchors_.size());
    const auto oldFace = meshFace_;
    const label nOldFaces = mesh_.nFaces();

    const auto addPoint = [&](const Vec3& x, label level) {
        mesh_.points.push_back(x);
        pointLevel_.push_back(level);
        return static_cast<label>(mesh_.points.size()) - 1;
    };
    // New points: cell centres, then edge midpoints, then face centres.
    std::vector<label> centre(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i) {
        centre[i] = addPoint(cellCentres[cells[i]], cellLevel_[cells[i]] + 1);
    }
    for (label c : cells) {
        const auto& a = anchors_[c];
        for (int i = 0; i < 8; ++i) {
            for (int bit = 1; bit < 8; bit <<= 1) {
                if (i & bit) continue;
                const std::uint64_t k = edgeKey(a[i], a[i | bit]);
                if (edgeMid_.count(k)) continue;
                edgeMid_[k] = addPoint(scalar(0.5) * (mesh_.points[a[i]] + mesh_.points[a[i | bit]]), cellLevel_[c] + 1);
            }
        }
    }
    for (label c : cells) {
        for (int lf = 0; lf < 6; ++lf) {
            const Key k = faceKey(anchors_[c], lf);
            if (faceMid_.count(k)) continue;
            faceMid_[k] = addPoint(faceCentres[oldFace.at(k)], cellLevel_[c] + 1);
        }
    }

    // Children.
    HexRefinementMap map;
    map.cellMap.resize(static_cast<std::size_t>(nOldCells));
    for (label c = 0; c < nOldCells; ++c) map.cellMap[c] = c;
    map.addedCell.assign(static_cast<std::size_t>(nOldCells), 0);
    map.reverseCellMap = map.cellMap;
    for (std::size_t ci = 0; ci < cells.size(); ++ci) {
        const label c = cells[ci];
        const std::array<label, 8> a = anchors_[c];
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
        std::array<std::array<label, 8>, 8> child{};
        for (int o = 0; o < 8; ++o) {
            for (int q = 0; q < 8; ++q) {
                child[o][q] = lattice((o & 1) + (q & 1), ((o >> 1) & 1) + ((q >> 1) & 1), ((o >> 2) & 1) + ((q >> 2) & 1));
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
            const auto bp = boundaryPatch_.find(k);
            for (const Key& s : subs) {
                faceParent_[s] = k;
                if (bp != boundaryPatch_.end()) boundaryPatch_[s] = bp->second;
            }
        }
        // Split history.
        label node = cellSplit_[c];
        if (node < 0) {
            node = static_cast<label>(splits_.size());
            splits_.push_back(Split{});
            splits_[node].level = level;
        }
        // The child at the parent's lowest-labelled anchor keeps its index;
        // the others are appended in anchor-label order.
        std::array<int, 8> order{0, 1, 2, 3, 4, 5, 6, 7};
        std::sort(order.begin(), order.end(), [&](int x, int y) { return a[x] < a[y]; });
        Split s = splits_[node];
        s.split = true;
        s.anchors = a;
        s.centre = centre[ci];
        for (int k = 0; k < 8; ++k) {
            const int o = order[k];
            label childNode;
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
            label cell;
            if (k == 0) {
                cell = c;
                anchors_[c] = child[o];
                cellLevel_[c] = level + 1;
                cellSplit_[c] = childNode;
            } else {
                cell = static_cast<label>(anchors_.size());
                anchors_.push_back(child[o]);
                cellLevel_.push_back(level + 1);
                cellSplit_.push_back(childNode);
                map.cellMap.push_back(c);
                map.addedCell.push_back(1);
            }
            (void)cell;
        }
        splits_[node] = s;
    }
    map.cellSources.resize(map.cellMap.size());

    const std::vector<Key> keys = buildMesh();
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
        const auto par = faceParent_.find(keys[f]);
        if (par != faceParent_.end()) {
            const auto po = oldFace.find(par->second);
            if (po != oldFace.end()) {
                map.faceMap[f] = po->second;
                continue;
            }
        }
        map.faceKind[f] = HexRefinementMap::FaceKind::newInternal;
    }
    (void)nOldFaces;
    // New internal faces: the copied faces of their two cells.
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh_.nCells));
    for (label f = 0; f < nF; ++f) {
        cellFaces[mesh_.owner[f]].push_back(f);
        if (f < mesh_.nInternalFaces()) cellFaces[mesh_.neighbour[f]].push_back(f);
    }
    for (label f = 0; f < nF; ++f) {
        if (map.faceKind[f] != HexRefinementMap::FaceKind::newInternal) continue;
        for (label c : {mesh_.owner[f], mesh_.neighbour[f]}) {
            for (label g : cellFaces[c]) {
                if (map.faceKind[g] == HexRefinementMap::FaceKind::copy) map.faceSources[f].push_back(g);
            }
        }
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
        for (label f = 0; f < nInt; ++f) {
            const label o = mesh_.owner[f], n = mesh_.neighbour[f];
            const label lo = newLevel(o), ln = newLevel(n);
            if (lo + 1 < ln) {
                unrefine[pointOfCell[o]] = 0;
                changed = true;
            } else if (ln + 1 < lo) {
                unrefine[pointOfCell[n]] = 0;
                changed = true;
            }
        }
    }
}

HexRefinementMap HexRefinement::unrefine(const std::vector<label>& points) {
    std::unordered_map<label, label> nodeOfPoint;
    for (std::size_t n = 0; n < splits_.size(); ++n) {
        if (splits_[n].split) nodeOfPoint[splits_[n].centre] = static_cast<label>(n);
    }
    std::unordered_map<label, label> cellOfNode;
    for (std::size_t c = 0; c < cellSplit_.size(); ++c) {
        if (cellSplit_[c] >= 0) cellOfNode[cellSplit_[c]] = static_cast<label>(c);
    }
    const label nOldCells = static_cast<label>(anchors_.size());
    const auto oldFace = meshFace_;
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
    std::vector<label> level, split;
    for (label c = 0; c < nOldCells; ++c) {
        if (!keep[c]) continue;
        const label nc = static_cast<label>(anchors.size());
        map.reverseCellMap[c] = nc;
        anchors.push_back(anchors_[c]);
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
    cellLevel_ = std::move(level);
    cellSplit_ = std::move(split);
    // Edge midpoints no cell uses any more are gone (compactPoints renumbers
    // the rest after the mapping).
    {
        std::vector<char> used(mesh_.points.size(), 0);
        for (const auto& a : anchors_) {
            for (label p : a) used[p] = 1;
        }
        for (auto it = edgeMid_.begin(); it != edgeMid_.end();) {
            it = used[it->second] ? std::next(it) : edgeMid_.erase(it);
        }
    }

    const std::vector<Key> keys = buildMesh();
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
    compactPoints();
    return map;
}

void HexRefinement::compactPoints() {
    const label nP = static_cast<label>(mesh_.points.size());
    std::vector<char> used(static_cast<std::size_t>(nP), 0);
    for (const auto& a : anchors_) {
        for (label p : a) used[p] = 1;
    }
    std::vector<label> newIndex(static_cast<std::size_t>(nP), -1);
    std::vector<Vec3> pts;
    std::vector<label> lev;
    for (label p = 0; p < nP; ++p) {
        if (!used[p]) continue;
        newIndex[p] = static_cast<label>(pts.size());
        pts.push_back(mesh_.points[p]);
        lev.push_back(pointLevel_[p]);
    }
    if (static_cast<label>(pts.size()) == nP) return;
    mesh_.points = std::move(pts);
    pointLevel_ = std::move(lev);
    for (auto& a : anchors_) {
        for (label& p : a) p = newIndex[p];
    }
    for (label& v : mesh_.faceVertices) v = newIndex[v];
    const auto mapKey = [&](const Key& k, Key& out) {
        for (int i = 0; i < 4; ++i) {
            if (newIndex[k[i]] < 0) return false;
            out[i] = newIndex[k[i]];
        }
        std::sort(out.begin(), out.end());
        return true;
    };
    {
        std::unordered_map<std::uint64_t, label> m;
        for (const auto& [k, v] : edgeMid_) {
            const label a = newIndex[static_cast<label>(k >> 32)];
            const label b = newIndex[static_cast<label>(k & 0xffffffffu)];
            if (a >= 0 && b >= 0 && newIndex[v] >= 0) m[edgeKey(a, b)] = newIndex[v];
        }
        edgeMid_ = std::move(m);
    }
    {
        std::unordered_map<Key, label, KeyHash> m;
        for (const auto& [k, v] : faceMid_) {
            Key nk;
            if (mapKey(k, nk) && newIndex[v] >= 0) m[nk] = newIndex[v];
        }
        faceMid_ = std::move(m);
    }
    {
        std::unordered_map<Key, std::array<Key, 4>, KeyHash> m;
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
        std::unordered_map<Key, Key, KeyHash> m;
        for (const auto& [k, v] : faceParent_) {
            Key nk, nv;
            if (mapKey(k, nk) && mapKey(v, nv)) m[nk] = nv;
        }
        faceParent_ = std::move(m);
    }
    for (auto* mp : {&boundaryPatch_, &meshFace_}) {
        std::unordered_map<Key, label, KeyHash> m;
        for (const auto& [k, v] : *mp) {
            Key nk;
            if (mapKey(k, nk)) m[nk] = v;
        }
        *mp = std::move(m);
    }
    for (Split& s : splits_) {
        if (s.split) {
            for (label& p : s.anchors) p = newIndex[p];
            s.centre = newIndex[s.centre];
        } else {
            // Anchors of unsplit nodes are not used.
            s.centre = -1;
        }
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

}  // namespace vela
