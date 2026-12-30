// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/layer_addition_removal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela {

namespace {

// The layer at one faceZone of the current mesh.
struct Layer {
    std::vector<label> faces;   // the zone's faces, in zone order
    std::vector<char> flips;    // their flipMap
    std::vector<label> cells;   // per zone face: its layer cell
    std::vector<label> points;  // the zone's points, in v1912's order
    std::vector<label> pairs;   // per zone point: the layer-cell edge's other end
    // The layer thickness as OpenFOAM measures it (thicknessFromVolume
    // false): over every layer cell, each of its edges with one end on the
    // zone (an edge shared by two layer cells counts twice).
    scalar minT = 0, maxT = 0, sumT = 0;
    long long nT = 0;
    bool touchesProcessor = false;  // a zone or layer-cell face on a processor patch
};

struct Adjacency {
    std::vector<std::vector<label>> cellFaces;
    explicit Adjacency(const PolyMesh& m) : cellFaces(static_cast<std::size_t>(m.nCells)) {
        for (label f = 0; f < m.nFaces(); ++f) {
            cellFaces[static_cast<std::size_t>(m.owner[f])].push_back(f);
            if (f < m.nInternalFaces()) cellFaces[static_cast<std::size_t>(m.neighbour[f])].push_back(f);
        }
    }
};

bool onProcessor(const PolyMesh& m, label f) {
    if (f < m.nInternalFaces()) return false;
    const label p = m.whichPatch(f);
    return p >= 0 && m.patches[static_cast<std::size_t>(p)].type == "processor";
}

std::vector<label> facePoints(const PolyMesh& m, label f) { return {m.face(f), m.face(f) + m.faceSize(f)}; }

Layer findLayer(const PolyMesh& m, const io::Zone& z, const Adjacency& adj) {
    Layer L;
    L.faces = z.labels;
    for (std::size_t i = 0; i < L.faces.size(); ++i) {
        const label f = L.faces[i];
        const bool flip = i < z.flipMap.size() && z.flipMap[i];
        L.flips.push_back(flip ? 1 : 0);
        // The layer is on the side the zone normal points into.
        label c = -1;
        if (flip)
            c = m.owner[f];
        else if (f < m.nInternalFaces())
            c = m.neighbour[f];
        if (c < 0) {
            io::refuse("dynamicMesh", "layerAdditionRemoval: faceZone " + z.name +
                                          " has a boundary face whose zone normal points out of the mesh "
                                          "(flipMap false): no layer cell (OpenFOAM v1912 crashes there)");
        }
        L.cells.push_back(c);
    }
    // Zone points in the order of the zone faces as the zone orients them
    // (a flipped face reversed: f0, f(n-1), ..., f1), first appearance.
    std::map<label, std::size_t> index;
    for (std::size_t i = 0; i < L.faces.size(); ++i) {
        std::vector<label> v = facePoints(m, L.faces[i]);
        if (L.flips[i]) std::reverse(v.begin() + 1, v.end());
        for (label p : v) {
            if (index.emplace(p, L.points.size()).second) L.points.push_back(p);
        }
    }
    L.pairs.assign(L.points.size(), -1);
    for (std::size_t i = 0; i < L.faces.size(); ++i) {
        const label f = L.faces[i];
        const std::vector<label> fp = facePoints(m, f);
        const std::set<label> in(fp.begin(), fp.end());
        for (label g : adj.cellFaces[static_cast<std::size_t>(L.cells[i])]) {
            if (g == f) continue;
            const std::vector<label> v = facePoints(m, g);
            for (std::size_t k = 0; k < v.size(); ++k) {
                const label a = v[k], b = v[(k + 1) % v.size()];
                const bool ia = in.count(a) != 0, ib = in.count(b) != 0;
                if (ia == ib) continue;
                const label zp = ia ? a : b, op = ia ? b : a;
                label& pr = L.pairs[index.at(zp)];
                if (pr < 0) pr = op;
            }
        }
    }
    for (std::size_t k = 0; k < L.points.size(); ++k) {
        if (L.pairs[k] < 0) {
            throw std::runtime_error("layerAdditionRemoval: faceZone " + z.name + ": point " +
                                     std::to_string(L.points[k]) + " has no layer edge");
        }
    }
    L.minT = std::numeric_limits<scalar>::max();
    L.maxT = 0;
    const std::set<label> zonePoints(L.points.begin(), L.points.end());
    for (std::size_t i = 0; i < L.cells.size(); ++i) {
        std::set<std::pair<label, label>> edges;
        for (label g : adj.cellFaces[static_cast<std::size_t>(L.cells[i])]) {
            if (onProcessor(m, g)) L.touchesProcessor = true;
            const std::vector<label> v = facePoints(m, g);
            for (std::size_t k = 0; k < v.size(); ++k) {
                const label a = v[k], b = v[(k + 1) % v.size()];
                if ((zonePoints.count(a) != 0) == (zonePoints.count(b) != 0)) continue;
                if (!edges.insert({std::min(a, b), std::max(a, b)}).second) continue;
                const scalar t = mag(m.points[static_cast<std::size_t>(b)] - m.points[static_cast<std::size_t>(a)]);
                L.sumT += t;
                ++L.nT;
                L.minT = std::min(L.minT, t);
                L.maxT = std::max(L.maxT, t);
            }
        }
    }
    for (label f : L.faces)
        if (onProcessor(m, f)) L.touchesProcessor = true;
    return L;
}

// A face of the new mesh being assembled.
struct NewFace {
    std::vector<label> points;
    label owner = -1, neighbour = -1;
    label patch = -1;  // boundary faces
    label source = -1;
    char flip = 0;
};

// Orients an internal face owner < neighbour (reversing it if needed).
void orient(NewFace& f) {
    if (f.neighbour >= 0 && f.owner > f.neighbour) {
        std::swap(f.owner, f.neighbour);
        std::reverse(f.points.begin() + 1, f.points.end());
        f.flip = static_cast<char>(!f.flip);
    }
}

// Builds the new mesh from its faces (internal faces in upper-triangular
// order, boundary faces by patch in the given order); fills faceMap/kind.
// Returns per assembled face the index into `faces`.
std::vector<std::size_t> assemble(const PolyMesh& old, std::vector<NewFace>& faces, label nCells,
                                  std::vector<Vec3> points, LayerAdditionRemoval::Change& ch) {
    std::vector<std::size_t> order;
    for (std::size_t i = 0; i < faces.size(); ++i)
        if (faces[i].neighbour >= 0) order.push_back(i);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (faces[a].owner != faces[b].owner) return faces[a].owner < faces[b].owner;
        return faces[a].neighbour < faces[b].neighbour;
    });
    const std::size_t nInternal = order.size();
    for (std::size_t pi = 0; pi < old.patches.size(); ++pi)
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (faces[i].neighbour < 0 && faces[i].patch == static_cast<label>(pi)) order.push_back(i);
    PolyMesh& m = ch.mesh;
    m.points = std::move(points);
    m.nCells = nCells;
    m.patches = old.patches;
    m.faceOffsets.assign(1, 0);
    for (std::size_t k = 0; k < order.size(); ++k) {
        const NewFace& f = faces[order[k]];
        m.faceVertices.insert(m.faceVertices.end(), f.points.begin(), f.points.end());
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(f.owner);
        if (k < nInternal) m.neighbour.push_back(f.neighbour);
        ch.map.faceKind.push_back(HexRefinementMap::FaceKind::copy);
        ch.map.faceMap.push_back(f.source);
        ch.map.faceFlip.push_back(f.flip);
    }
    label start = static_cast<label>(nInternal);
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
        label n = 0;
        for (std::size_t k = nInternal; k < order.size(); ++k)
            if (faces[order[k]].patch == static_cast<label>(pi)) ++n;
        m.patches[pi].start = start;
        m.patches[pi].size = n;
        start += n;
    }
    m.validate();
    return order;
}

// The zones through the change: cells and points by old -> new maps
// (-1: removed), faces by the assembled order.
// The first nKept entries of `faces` are the old faces kept.
void mapZones(const io::MeshExtras& ex, const std::vector<label>& cellNew, const std::vector<label>& pointNew,
              const std::vector<NewFace>& faces, std::size_t nKept, const std::vector<std::size_t>& order,
              io::MeshExtras& out) {
    out = ex;
    for (io::Zone& z : out.cellZones) {
        std::vector<label> l;
        for (label c : z.labels)
            if (cellNew[static_cast<std::size_t>(c)] >= 0) l.push_back(cellNew[static_cast<std::size_t>(c)]);
        z.labels = std::move(l);
    }
    for (io::Zone& z : out.pointZones) {
        std::vector<label> l;
        for (label p : z.labels)
            if (pointNew[static_cast<std::size_t>(p)] >= 0) l.push_back(pointNew[static_cast<std::size_t>(p)]);
        z.labels = std::move(l);
    }
    // Old face -> its new face (the kept face, not an added copy).
    std::map<label, std::pair<label, char>> faceNew;
    for (std::size_t k = 0; k < order.size(); ++k) {
        const NewFace& f = faces[order[k]];
        if (order[k] < nKept) faceNew.emplace(f.source, std::make_pair(static_cast<label>(k), f.flip));
    }
    for (io::Zone& z : out.faceZones) {
        std::vector<label> l;
        std::vector<bool> fl;
        for (std::size_t i = 0; i < z.labels.size(); ++i) {
            auto it = faceNew.find(z.labels[i]);
            if (it == faceNew.end()) continue;
            l.push_back(it->second.first);
            const bool flip = i < z.flipMap.size() && z.flipMap[i];
            fl.push_back(it->second.second ? !flip : flip);
        }
        z.labels = std::move(l);
        z.flipMap = std::move(fl);
    }
}

}  // namespace

namespace {

// A new layer between the zone and the layer cells.
LayerAdditionRemoval::Change addLayer(const PolyMesh& m, const io::MeshExtras& ex, const Layer& L,
                                      const Adjacency& adj) {
    LayerAdditionRemoval::Change ch;
    const label nP = m.nPoints(), nC = m.nCells;
    std::map<label, label> newPoint;  // zone point -> new point
    std::vector<Vec3> points = m.points;
    for (std::size_t k = 0; k < L.points.size(); ++k) {
        const Vec3& a = m.points[static_cast<std::size_t>(L.points[k])];
        const Vec3& b = m.points[static_cast<std::size_t>(L.pairs[k])];
        newPoint[L.points[k]] = nP + static_cast<label>(k);
        points.push_back(a + scalar(0.3) * (b - a));
    }
    std::map<label, label> newCell;  // layer cell -> its new cell
    for (std::size_t i = 0; i < L.cells.size(); ++i) {
        if (!newCell.emplace(L.cells[i], nC + static_cast<label>(i)).second) {
            io::refuse("dynamicMesh", "layerAdditionRemoval: a cell with two faces in the zone");
        }
    }
    const auto cellOf = [&](label c) {
        auto it = newCell.find(c);
        return it == newCell.end() ? c : it->second;
    };
    std::map<label, std::size_t> zoneIndex;
    for (std::size_t i = 0; i < L.faces.size(); ++i) zoneIndex[L.faces[i]] = i;
    std::vector<NewFace> faces;
    for (label f = 0; f < m.nFaces(); ++f) {
        NewFace nf;
        nf.points = facePoints(m, f);
        nf.owner = m.owner[f];
        nf.neighbour = f < m.nInternalFaces() ? m.neighbour[f] : -1;
        nf.patch = m.whichPatch(f);
        nf.source = f;
        if (auto it = zoneIndex.find(f); it != zoneIndex.end()) {
            // The zone face: now a face of the new cell.
            const label c = L.cells[it->second];
            if (nf.owner == c)
                nf.owner = newCell.at(c);
            else
                nf.neighbour = newCell.at(c);
        } else if (newCell.count(nf.owner) || (nf.neighbour >= 0 && newCell.count(nf.neighbour))) {
            // A face of a layer cell: its zone points move to the new points.
            for (label& p : nf.points)
                if (auto q = newPoint.find(p); q != newPoint.end()) p = q->second;
        }
        orient(nf);
        faces.push_back(std::move(nf));
    }
    const std::size_t nKept = faces.size();
    // Between each layer cell and its new cell: the zone face on the new
    // points, oriented out of the layer cell. v1912 maps these from face 0,
    // its flux negated.
    for (std::size_t i = 0; i < L.faces.size(); ++i) {
        const label f = L.faces[i], c = L.cells[i];
        NewFace nf;
        for (label p : facePoints(m, f)) nf.points.push_back(newPoint.at(p));
        if (m.owner[f] != c) std::reverse(nf.points.begin() + 1, nf.points.end());
        nf.owner = c;
        nf.neighbour = newCell.at(c);
        nf.source = 0;
        nf.flip = 1;
        orient(nf);
        faces.push_back(std::move(nf));
    }
    // The new cells' side faces: per side face of a layer cell, the strip
    // between its zone edge and the new points (a, b, b', a'), a -> b as the
    // edge runs in that face.
    std::set<label> sideDone;
    for (std::size_t i = 0; i < L.faces.size(); ++i) {
        const label f = L.faces[i], c = L.cells[i];
        const std::vector<label> zf = facePoints(m, f);
        std::set<std::pair<label, label>> zoneEdges;
        for (std::size_t k = 0; k < zf.size(); ++k) {
            const label a = zf[k], b = zf[(k + 1) % zf.size()];
            zoneEdges.insert({std::min(a, b), std::max(a, b)});
        }
        std::vector<label> sides = adj.cellFaces[static_cast<std::size_t>(c)];
        std::sort(sides.begin(), sides.end());
        for (label g : sides) {
            if (g == f || sideDone.count(g)) continue;
            const std::vector<label> v = facePoints(m, g);
            for (std::size_t k = 0; k < v.size(); ++k) {
                const label a = v[k], b = v[(k + 1) % v.size()];
                if (!zoneEdges.count({std::min(a, b), std::max(a, b)})) continue;
                NewFace nf;
                nf.points = {a, b, newPoint.at(b), newPoint.at(a)};
                nf.owner = cellOf(m.owner[g]);
                nf.neighbour = g < m.nInternalFaces() ? cellOf(m.neighbour[g]) : -1;
                nf.patch = m.whichPatch(g);
                nf.source = g;
                orient(nf);
                faces.push_back(std::move(nf));
                sideDone.insert(g);
                break;
            }
        }
    }
    const std::vector<std::size_t> order = assemble(m, faces, nC + static_cast<label>(L.faces.size()), points, ch);
    HexRefinementMap& map = ch.map;
    map.cellMap.resize(static_cast<std::size_t>(ch.mesh.nCells));
    std::iota(map.cellMap.begin(), map.cellMap.begin() + nC, 0);
    for (std::size_t i = 0; i < L.cells.size(); ++i) map.cellMap[static_cast<std::size_t>(nC) + i] = L.cells[i];
    map.cellSources.resize(map.cellMap.size());
    map.reverseCellMap.resize(static_cast<std::size_t>(nC));
    std::iota(map.reverseCellMap.begin(), map.reverseCellMap.end(), 0);
    map.addedCell.assign(map.cellMap.size(), 0);
    for (std::size_t c = static_cast<std::size_t>(nC); c < map.addedCell.size(); ++c) map.addedCell[c] = 1;
    map.faceSources.resize(map.faceMap.size());
    map.pointMap.resize(points.size());
    ch.pointSource.resize(points.size());
    for (label p = 0; p < static_cast<label>(points.size()); ++p) {
        map.pointMap[static_cast<std::size_t>(p)] = p < nP ? p : -1;
        ch.pointSource[static_cast<std::size_t>(p)] = p < nP ? p : L.pairs[static_cast<std::size_t>(p - nP)];
    }
    std::vector<label> cellNew(static_cast<std::size_t>(nC)), pointNew(static_cast<std::size_t>(nP));
    std::iota(cellNew.begin(), cellNew.end(), 0);
    std::iota(pointNew.begin(), pointNew.end(), 0);
    mapZones(ex, cellNew, pointNew, faces, nKept, order, ch.extras);
    // The new cells join their layer cell's cellZone.
    for (io::Zone& z : ch.extras.cellZones) {
        std::set<label> in(z.labels.begin(), z.labels.end());
        for (std::size_t i = 0; i < L.cells.size(); ++i)
            if (in.count(L.cells[i])) z.labels.push_back(nC + static_cast<label>(i));
    }
    return ch;
}

// Removes the layer cells: the cells beyond them grow to the zone.
LayerAdditionRemoval::Change removeLayer(const PolyMesh& m, const io::MeshExtras& ex, const Layer& L,
                                         const Adjacency& adj) {
    LayerAdditionRemoval::Change ch;
    const label nP = m.nPoints(), nC = m.nCells;
    std::map<label, label> toZone;  // removed point -> its zone point
    for (std::size_t k = 0; k < L.points.size(); ++k) toZone[L.pairs[k]] = L.points[k];
    std::set<label> layer(L.cells.begin(), L.cells.end());
    // Per layer cell, the cell across its face without zone points.
    std::map<label, label> beyond;
    const std::set<label> zonePts(L.points.begin(), L.points.end());
    for (std::size_t i = 0; i < L.cells.size(); ++i) {
        const label c = L.cells[i];
        for (label g : adj.cellFaces[static_cast<std::size_t>(c)]) {
            const std::vector<label> v = facePoints(m, g);
            if (std::any_of(v.begin(), v.end(), [&](label p) { return zonePts.count(p) != 0; })) continue;
            if (g >= m.nInternalFaces()) {
                io::refuse("dynamicMesh",
                           "layerAdditionRemoval: removing the last cell layer of a zone (the "
                           "layer cells reach a boundary)");
            }
            const label other = m.owner[g] == c ? m.neighbour[g] : m.owner[g];
            if (layer.count(other)) io::refuse("dynamicMesh", "layerAdditionRemoval: two layer cells in a row");
            beyond[c] = other;
        }
        if (!beyond.count(c)) throw std::runtime_error("layerAdditionRemoval: a layer cell without an opposite face");
    }
    std::vector<label> cellNew(static_cast<std::size_t>(nC), -1), pointNew(static_cast<std::size_t>(nP), -1);
    label n = 0;
    for (label c = 0; c < nC; ++c)
        if (!layer.count(c)) cellNew[static_cast<std::size_t>(c)] = n++;
    const label nCells = n;
    n = 0;
    std::vector<Vec3> points;
    for (label p = 0; p < nP; ++p) {
        if (toZone.count(p)) continue;
        pointNew[static_cast<std::size_t>(p)] = n++;
        points.push_back(m.points[static_cast<std::size_t>(p)]);
    }
    std::map<label, std::size_t> zoneIndex;
    for (std::size_t i = 0; i < L.faces.size(); ++i) zoneIndex[L.faces[i]] = i;
    std::vector<NewFace> faces;
    for (label f = 0; f < m.nFaces(); ++f) {
        NewFace nf;
        nf.owner = m.owner[f];
        nf.neighbour = f < m.nInternalFaces() ? m.neighbour[f] : -1;
        if (auto it = zoneIndex.find(f); it != zoneIndex.end()) {
            const label c = L.cells[it->second];
            if (nf.owner == c)
                nf.owner = beyond.at(c);
            else
                nf.neighbour = beyond.at(c);
        } else if (layer.count(nf.owner) || (nf.neighbour >= 0 && layer.count(nf.neighbour))) {
            continue;
        }
        for (label p : facePoints(m, f)) {
            auto it = toZone.find(p);
            nf.points.push_back(pointNew[static_cast<std::size_t>(it == toZone.end() ? p : it->second)]);
        }
        nf.owner = cellNew[static_cast<std::size_t>(nf.owner)];
        if (nf.neighbour >= 0) nf.neighbour = cellNew[static_cast<std::size_t>(nf.neighbour)];
        nf.patch = m.whichPatch(f);
        nf.source = f;
        orient(nf);
        faces.push_back(std::move(nf));
    }
    const std::size_t nKept = faces.size();
    const std::vector<std::size_t> order = assemble(m, faces, nCells, points, ch);
    HexRefinementMap& map = ch.map;
    map.cellMap.assign(static_cast<std::size_t>(nCells), -1);
    map.cellSources.resize(map.cellMap.size());
    for (label c = 0; c < nC; ++c)
        if (cellNew[static_cast<std::size_t>(c)] >= 0) map.cellMap[static_cast<std::size_t>(cellNew[c])] = c;
    // A grown cell: the volume-weighted mean of itself and the layer cell.
    for (const auto& [c, b] : beyond) {
        const auto nb = static_cast<std::size_t>(cellNew[static_cast<std::size_t>(b)]);
        map.cellMap[nb] = -1;
        map.cellSources[nb] = {b, c};
    }
    map.reverseCellMap = cellNew;
    map.addedCell.assign(map.cellMap.size(), 0);
    map.faceSources.resize(map.faceMap.size());
    map.pointMap.assign(points.size(), -1);
    for (label p = 0; p < nP; ++p)
        if (pointNew[static_cast<std::size_t>(p)] >= 0) map.pointMap[static_cast<std::size_t>(pointNew[p])] = p;
    ch.pointSource = map.pointMap;
    mapZones(ex, cellNew, pointNew, faces, nKept, order, ch.extras);
    return ch;
}

}  // namespace

std::unique_ptr<LayerAdditionRemoval> LayerAdditionRemoval::read(const std::string& file) {
    auto out = std::make_unique<LayerAdditionRemoval>();
    for (auto& [name, d] : io::readNamedDictListFile(file)) {
        const std::string type = d.get<std::string>("type");
        if (type != "layerAdditionRemoval") {
            io::refuse("dynamicMesh", file + ": mesh modifier " + name + " of type " + type +
                                          " is not supported yet (layerAdditionRemoval is)");
        }
        const bool active = d.get<bool>("active");
        if (active && d.getOrDefault<bool>("thicknessFromVolume", true)) {
            io::refuse("dynamicMesh",
                       file + ": " + name + ": thicknessFromVolume true is not supported yet (set it to false)");
        }
        Modifier m;
        m.active = active;
        m.name = name;
        m.zone = d.get<std::string>("faceZoneName");
        m.minThickness = static_cast<scalar>(d.get<double>("minLayerThickness"));
        m.maxThickness = static_cast<scalar>(d.get<double>("maxLayerThickness"));
        // Written by v1912 with the mesh once the topology changed: the
        // first step of a restart then checks against it.
        m.oldThickness = static_cast<scalar>(d.getOrDefault<double>("oldLayerThickness", -1.0));
        if (!(m.minThickness < m.maxThickness)) {
            throw std::runtime_error(file + ": " + name + ": minLayerThickness must be below maxLayerThickness");
        }
        out->modifiers_.push_back(std::move(m));
    }
    return out;
}

std::vector<LayerAdditionRemoval::Change> LayerAdditionRemoval::update(const PolyMesh& mesh,
                                                                       const io::MeshExtras& extras,
                                                                       std::ostream& log) {
    std::vector<Change> changes;
    for (Modifier& md : modifiers_) {
        if (!md.active) continue;
        const PolyMesh& m = changes.empty() ? mesh : changes.back().mesh;
        const io::MeshExtras& ex = changes.empty() ? extras : changes.back().extras;
        const io::Zone* z = nullptr;
        for (const io::Zone& fz : ex.faceZones)
            if (fz.name == md.zone) z = &fz;
        if (!z) throw std::runtime_error("layerAdditionRemoval " + md.name + ": no faceZone " + md.zone);
        const Adjacency adj(m);
        const Layer L = findLayer(m, *z, adj);
        // layerAdditionRemoval::changeTopology: the thickness over all
        // processors (min, max, mean).
        const scalar minT = parallel::min(L.minT), maxT = parallel::max(L.maxT);
        const long long nT = parallel::sum(L.nT);
        const scalar avgT = parallel::sum(L.sumT) / static_cast<scalar>(nT);
        const scalar old = md.oldThickness;
        bool add = false, remove = false;
        if (old < 0) {
            md.oldThickness = avgT;  // the first check: no change
        } else if (avgT < old) {
            if (minT < md.minThickness)
                remove = true;
            else
                md.oldThickness = avgT;
        } else if (maxT > md.maxThickness) {
            add = true;
        } else {
            md.oldThickness = avgT;
        }
        if (!add && !remove) continue;
        if (parallel::any(L.touchesProcessor)) {
            io::refuse("dynamicMesh", "layerAdditionRemoval: faceZone " + md.zone +
                                          " or its layer cells reach a processor boundary (decompose so that each "
                                          "layer stays inside one processor)");
        }
        const long long nFaces = parallel::sum(static_cast<long long>(L.faces.size()));
        log << "Layer " << (add ? "addition" : "removal") << " at faceZone " << md.zone << " (" << nFaces
            << " cells, thickness " << avgT << ")\n";
        // Every processor changes (its part of the zone may be empty: its
        // mesh is then rebuilt unchanged).
        changes.push_back(add ? addLayer(m, ex, L, adj) : removeLayer(m, ex, L, adj));
        md.oldThickness = add ? scalar(0) : scalar(1e15);
    }
    return changes;
}

void LayerAdditionRemoval::write(const std::string& dir, const std::string& location,
                                 const io::WriteOptions& opts) const {
    io::WriteOptions ascii = opts;
    ascii.binary = false;
    const int prec = opts.precision > 0 ? opts.precision : 6;
    std::string out = io::fileHeader("polyTopoChanger", location, "meshModifiers", ascii);
    out += "\n" + std::to_string(modifiers_.size()) + "\n(\n";
    auto num = [&](scalar v) {
        std::string s;
        io::appendScalar(s, static_cast<double>(v), prec);
        return s;
    };
    for (std::size_t i = 0; i < modifiers_.size(); ++i) {
        const Modifier& m = modifiers_[i];
        if (i > 0) out += "\n";
        out += m.name + "\n{\n    type layerAdditionRemoval;\n    faceZoneName " + m.zone + ";\n";
        out += "    minLayerThickness " + num(m.minThickness) + ";\n";
        out += "    maxLayerThickness " + num(m.maxThickness) + ";\n";
        out += "    thicknessFromVolume 0;\n";
        out += "    oldLayerThickness " + num(m.oldThickness) + ";\n";
        out += std::string("    active ") + (m.active ? "true" : "false") + ";\n}\n";
    }
    out += ")\n" + io::fileFooter();
    io::writeFileContents(dir + "/meshModifiers", out, false);
}

}  // namespace vela
