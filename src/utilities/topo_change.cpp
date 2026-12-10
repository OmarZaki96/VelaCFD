// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "topo_change.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace vela::utilities {

TopoResult changeMesh(const PolyMesh& m, const std::vector<TopoFace>& faces, const std::vector<char>& cellRemoved,
                      const std::vector<char>& pointRemoved) {
    TopoResult r;
    std::vector<label> newCell(static_cast<std::size_t>(m.nCells), -1), newPoint(m.points.size(), -1);
    for (label c = 0; c < m.nCells; ++c)
        if (!cellRemoved[static_cast<std::size_t>(c)]) {
            newCell[static_cast<std::size_t>(c)] = static_cast<label>(r.cellMap.size());
            r.cellMap.push_back(c);
        }
    for (std::size_t p = 0; p < m.points.size(); ++p)
        if (!pointRemoved[p]) {
            newPoint[p] = static_cast<label>(r.pointMap.size());
            r.pointMap.push_back(static_cast<label>(p));
        }
    std::vector<label> live;  // compacted faces -> index in `faces`
    for (std::size_t f = 0; f < faces.size(); ++f)
        if (!faces[f].removed) live.push_back(static_cast<label>(f));
    const label nCells = static_cast<label>(r.cellMap.size());
    const std::size_t nF = live.size();
    std::vector<label> own(nF), nei(nF), patch(nF);
    for (std::size_t i = 0; i < nF; ++i) {
        const TopoFace& t = faces[static_cast<std::size_t>(live[i])];
        own[i] = newCell[static_cast<std::size_t>(t.own)];
        nei[i] = t.nei >= 0 ? newCell[static_cast<std::size_t>(t.nei)] : -1;
        patch[i] = t.patch;
        if (own[i] < 0 || (t.nei >= 0 && nei[i] < 0)) throw std::runtime_error("internal: face of a removed cell");
        if ((nei[i] < 0) != (patch[i] >= 0)) throw std::runtime_error("internal: boundary face without a patch");
    }
    std::vector<std::vector<label> > cellFaces(static_cast<std::size_t>(nCells));
    for (std::size_t i = 0; i < nF; ++i) cellFaces[static_cast<std::size_t>(own[i])].push_back(static_cast<label>(i));
    for (std::size_t i = 0; i < nF; ++i)
        if (nei[i] >= 0) cellFaces[static_cast<std::size_t>(nei[i])].push_back(static_cast<label>(i));
    std::vector<label> order;  // new face -> compacted face
    order.reserve(nF);
    for (label c = 0; c < nCells; ++c) {
        std::vector<std::pair<label, label> > nb;
        for (label i : cellFaces[static_cast<std::size_t>(c)]) {
            if (nei[static_cast<std::size_t>(i)] < 0) continue;
            const label other = nei[static_cast<std::size_t>(i)] == c ? own[static_cast<std::size_t>(i)]
                                                                      : nei[static_cast<std::size_t>(i)];
            if (c < other) nb.emplace_back(other, i);
        }
        std::stable_sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (const auto& e : nb) order.push_back(e.second);
    }
    const label nInternal = static_cast<label>(order.size());
    r.mesh.patches = m.patches;
    label start = nInternal;
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
        r.mesh.patches[pi].start = start;
        label n = 0;
        for (std::size_t i = 0; i < nF; ++i)
            if (patch[i] == static_cast<label>(pi)) {
                order.push_back(static_cast<label>(i));
                ++n;
            }
        r.mesh.patches[pi].size = n;
        start += n;
    }
    if (order.size() != nF) throw std::runtime_error("internal: faces not numbered");
    r.mesh.nCells = nCells;
    r.mesh.points.reserve(r.pointMap.size());
    for (label p : r.pointMap) r.mesh.points.push_back(m.points[static_cast<std::size_t>(p)]);
    r.mesh.faceOffsets.assign(1, 0);
    r.reverseFaceMap.assign(faces.size(), -1);  // old faces, then added ones
    for (std::size_t k = 0; k < nF; ++k) {
        const label i = order[k];
        const label fi = live[static_cast<std::size_t>(i)];
        const TopoFace& t = faces[static_cast<std::size_t>(fi)];
        for (label p : t.v) {
            const label np = newPoint[static_cast<std::size_t>(p)];
            if (np < 0) throw std::runtime_error("internal: face of a removed point");
            r.mesh.faceVertices.push_back(np);
        }
        r.mesh.faceOffsets.push_back(static_cast<label>(r.mesh.faceVertices.size()));
        r.mesh.owner.push_back(own[static_cast<std::size_t>(i)]);
        if (static_cast<label>(k) < nInternal) r.mesh.neighbour.push_back(nei[static_cast<std::size_t>(i)]);
        r.faceMap.push_back(t.master);
        r.reverseFaceMap[static_cast<std::size_t>(fi)] = static_cast<label>(k);
    }
    return r;
}

}  // namespace vela::utilities
