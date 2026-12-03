// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Processor patches of a decomposePar case: the faces a processor shares
// with a neighbouring processor (patch type "processor", entries myProcNo and
// neighbProcNo in constant/polyMesh/boundary). Both processors list the
// shared faces in the same order, so face i of procBoundary0to1 on
// processor 0 is face i of procBoundary1to0 on processor 1.
//
// Each processor face has one ghost (halo) slot after the processor's own
// cells, holding the value of the neighbouring processor's cell. The
// ProcessorHalo fills those slots: it gathers the processor's own face-cell
// values per patch, exchanges them with the neighbours and receives the
// neighbours' values straight into the ghost slots.

#include <memory>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {
struct MeshExtras;
}

namespace vela::parallel {

struct ProcessorPatch {
    label patchi = -1;      // index in PolyMesh::patches
    int neighbProcNo = -1;  // rank of the neighbouring processor
    label start = 0;        // first face (global face index)
    label size = 0;
    label ghostStart = 0;  // first ghost slot (offset after nCells)
};

// The processor patches of a mesh, in patch order, with ghost slots numbered
// consecutively from 0. Throws for processorCyclic patches (not supported)
// and for processor patches whose myProcNo is not this rank.
std::vector<ProcessorPatch> processorPatches(const PolyMesh& mesh, const io::MeshExtras& extras);

// Centres of the neighbouring cells across each processor face, as seen
// from this processor: own face centre + (neighbour's cell centre -
// neighbour's face centre), which is the neighbour's cell centre for
// conforming faces and keeps the owner-to-neighbour distance exactly as the
// neighbour computes it. One entry per processor face, patch after patch
// (indexed by ghost slot).
std::vector<Vec3> neighbourCellCentres(const PolyMesh& mesh, const MeshGeometry& geometry,
                                       const std::vector<ProcessorPatch>& patches);

// Exchanges host per-face values with the neighbours (setup data, e.g. the
// neighbours' coarse-level cell labels for GAMG). `faceValues` and the
// result are indexed by ghost slot.
std::vector<label> exchangeFaceLabels(const std::vector<ProcessorPatch>& patches, const std::vector<label>& faceValues);
std::vector<Vec3> exchangeFaceVectors(const std::vector<ProcessorPatch>& patches, const std::vector<Vec3>& faceValues);

// Fills the ghost slots of cell arrays from the neighbouring processors.
class ProcessorHalo {
public:
    // faceCells: the processor's cell next to each processor face, by
    // ghost slot.
    ProcessorHalo(std::vector<ProcessorPatch> patches, const std::vector<label>& faceCells, label nCells);
    ~ProcessorHalo();
    ProcessorHalo(const ProcessorHalo&) = delete;
    ProcessorHalo& operator=(const ProcessorHalo&) = delete;

    label nGhosts() const { return nGhosts_; }
    label nCells() const { return nCells_; }
    const std::vector<ProcessorPatch>& patches() const { return patches_; }
    // Device array of the face cells, by ghost slot.
    Span<const label> faceCells() const { return faceCells_.cspan(); }

    // x has nCells + nGhosts entries in backend memory (ghost slots of
    // other couplings may come first: `ghostOffset` is the position of this
    // halo's slot 0 after nCells). T is any trivially copyable cell type
    // (scalar, float, Vec3, Tensor). Blocks until the ghosts are filled.
    template <class T>
    void update(T* x, label ghostOffset = 0) const {
        updateBytes(x, sizeof(T), ghostOffset);
    }

private:
    void updateBytes(void* x, std::size_t bytesPerCell, label ghostOffset) const;

    std::vector<ProcessorPatch> patches_;
    Array<label> faceCells_;
    label nCells_ = 0, nGhosts_ = 0;
    mutable Array<unsigned char> sendDevice_;
    mutable std::vector<unsigned char> sendHost_, recvHost_;
};

}  // namespace vela::parallel
