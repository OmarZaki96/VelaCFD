// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/gather_mesh.hpp"

#include <cstddef>
#include <vector>

#include "vela/parallel/comm.hpp"

namespace vela {

void gatherMesh(const PolyMesh& m, const MeshGeometry& g, PolyMesh& out, MeshGeometry& go) {
    label nPatches = 0;  // non-processor patches (the same list on every processor)
    while (nPatches < static_cast<label>(m.patches.size()) &&
           m.patches[static_cast<std::size_t>(nPatches)].type != "processor")
        ++nPatches;
    std::vector<label> head{m.nCells, m.nPoints(), m.nFaces(), m.nInternalFaces()};
    for (label p = 0; p < nPatches; ++p) head.push_back(m.patches[static_cast<std::size_t>(p)].size);
    const std::vector<label> heads = parallel::allGathervOf(head);
    const std::size_t hs = head.size();
    const int nr = parallel::nRanks();
    std::vector<label> sizes(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) sizes[static_cast<std::size_t>(f)] = m.faceSize(f);
    const std::vector<Vec3> points = parallel::allGathervOf(m.points);
    const std::vector<label> faceSizes = parallel::allGathervOf(sizes);
    const std::vector<label> verts = parallel::allGathervOf(m.faceVertices);
    const std::vector<label> owner = parallel::allGathervOf(m.owner);
    const std::vector<label> neighbour = parallel::allGathervOf(m.neighbour);
    const std::vector<Vec3> fc = parallel::allGathervOf(g.faceCentres), fa = parallel::allGathervOf(g.faceAreas);
    go.cellCentres = parallel::allGathervOf(g.cellCentres);
    go.cellVolumes = parallel::allGathervOf(g.cellVolumes);
    // Per rank: first cell, point, face, internal face and vertex.
    std::vector<std::size_t> c0(nr + 1, 0), p0(c0), f0(c0), i0(c0), v0(c0);
    for (int r = 0; r < nr; ++r) {
        const label* h = &heads[hs * static_cast<std::size_t>(r)];
        c0[r + 1] = c0[r] + static_cast<std::size_t>(h[0]);
        p0[r + 1] = p0[r] + static_cast<std::size_t>(h[1]);
        f0[r + 1] = f0[r] + static_cast<std::size_t>(h[2]);
        i0[r + 1] = i0[r] + static_cast<std::size_t>(h[3]);
        std::size_t nv = 0;
        for (std::size_t f = f0[r]; f < f0[r + 1]; ++f) nv += static_cast<std::size_t>(faceSizes[f]);
        v0[r + 1] = v0[r] + nv;
    }
    std::vector<std::size_t> vStart(f0[nr] + 1, 0);  // gathered face -> first vertex
    for (std::size_t f = 0; f < f0[nr]; ++f) vStart[f + 1] = vStart[f] + static_cast<std::size_t>(faceSizes[f]);
    out = PolyMesh{};
    out.points = points;
    out.nCells = static_cast<label>(c0[nr]);
    out.faceOffsets.push_back(0);
    auto addFace = [&](int r, std::size_t f) {  // f: gathered face index of rank r
        for (std::size_t k = vStart[f]; k < vStart[f + 1]; ++k)
            out.faceVertices.push_back(verts[k] + static_cast<label>(p0[r]));
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(owner[f] + static_cast<label>(c0[r]));
        go.faceCentres.push_back(fc[f]);
        go.faceAreas.push_back(fa[f]);
    };
    for (int r = 0; r < nr; ++r) {
        for (std::size_t i = 0; i < i0[r + 1] - i0[r]; ++i) {
            addFace(r, f0[r] + i);
            out.neighbour.push_back(neighbour[i0[r] + i] + static_cast<label>(c0[r]));
        }
    }
    for (label p = 0; p < nPatches; ++p) {
        Patch q = m.patches[static_cast<std::size_t>(p)];
        q.start = out.nFaces();
        for (int r = 0; r < nr; ++r) {
            const label* h = &heads[hs * static_cast<std::size_t>(r)];
            label start = h[3];
            for (label k = 0; k < p; ++k) start += h[4 + k];
            for (label k = 0; k < h[4 + p]; ++k) addFace(r, f0[r] + static_cast<std::size_t>(start + k));
        }
        q.size = out.nFaces() - q.start;
        out.patches.push_back(std::move(q));
    }
    Patch proc;
    proc.name = "processorFaces";
    proc.type = "processor";
    proc.start = out.nFaces();
    for (int r = 0; r < nr; ++r) {
        const label* h = &heads[hs * static_cast<std::size_t>(r)];
        label start = h[3];
        for (label k = 0; k < nPatches; ++k) start += h[4 + k];
        for (label f = start; f < h[2]; ++f) addFace(r, f0[r] + static_cast<std::size_t>(f));
    }
    proc.size = out.nFaces() - proc.start;
    out.patches.push_back(std::move(proc));
}

}  // namespace vela
