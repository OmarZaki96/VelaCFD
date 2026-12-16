// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Mesh edges numbered as OpenFOAM v1912's primitiveMesh numbers them
// (calcEdges with its point-order categories), faceEdges and cellEdges.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

inline std::uint64_t edgeKey(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
}

struct MeshEdges {
    std::vector<std::array<label, 2>> edges;  // lower point first
    std::vector<std::vector<label>> faceEdges;
};

inline MeshEdges meshEdges(const PolyMesh& m) {
    const label nP = m.nPoints();
    std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
    label nb = 0;
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
        for (label i = 0; i < m.faceSize(f); ++i) {
            char& b = onBoundary[static_cast<std::size_t>(m.face(f)[i])];
            if (!b) {
                b = 1;
                ++nb;
            }
        }
    // primitiveMesh::calcPointOrder: nInternalPoints is kept when no point
    // of an internal face that is not on a boundary face is numbered at or
    // after it.
    label nInternalPoints = nP - nb;
    for (label f = 0; f < m.nInternalFaces() && nInternalPoints >= 0; ++f)
        for (label i = 0; i < m.faceSize(f); ++i) {
            const label p = m.face(f)[i];
            if (!onBoundary[static_cast<std::size_t>(p)] && p >= nP - nb) nInternalPoints = -1;
        }
    std::unordered_map<std::uint64_t, int> category;  // edge -> group
    if (nInternalPoints >= 0)
        for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
            const label n = m.faceSize(f);
            for (label i = 0; i < n; ++i) category[edgeKey(m.face(f)[i], m.face(f)[(i + 1) % n])] = 3;
        }
    std::map<std::tuple<int, label, label>, label> sorted;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (a > b) std::swap(a, b);
            int c = 0;
            if (nInternalPoints >= 0) {
                auto it = category.find(edgeKey(a, b));
                if (it != category.end())
                    c = it->second;
                else
                    c = b < nInternalPoints ? 0 : a < nInternalPoints ? 1 : 2;
            }
            sorted.emplace(std::make_tuple(c, a, b), 0);
        }
    }
    MeshEdges out;
    std::unordered_map<std::uint64_t, label> index;
    for (auto& [k, v] : sorted) {
        v = static_cast<label>(out.edges.size());
        out.edges.push_back({std::get<1>(k), std::get<2>(k)});
        index[edgeKey(std::get<1>(k), std::get<2>(k))] = v;
    }
    out.faceEdges.resize(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i)
            out.faceEdges[static_cast<std::size_t>(f)].push_back(
                index.at(edgeKey(m.face(f)[i], m.face(f)[(i + 1) % n])));
    }
    return out;
}

// primitiveMesh::cellEdges: edges of the owned faces (ascending), then of
// the neighboured faces, each once.
inline std::vector<std::vector<label>> cellEdges(const PolyMesh& m, const MeshEdges& e) {
    std::vector<std::vector<label>> ce(static_cast<std::size_t>(m.nCells));
    auto add = [&](label c, label f) {
        auto& l = ce[static_cast<std::size_t>(c)];
        for (label ed : e.faceEdges[static_cast<std::size_t>(f)])
            if (std::find(l.begin(), l.end(), ed) == l.end()) l.push_back(ed);
    };
    for (label f = 0; f < m.nFaces(); ++f) add(m.owner[static_cast<std::size_t>(f)], f);
    for (label f = 0; f < m.nInternalFaces(); ++f) add(m.neighbour[static_cast<std::size_t>(f)], f);
    return ce;
}

}  // namespace vela::utilities
