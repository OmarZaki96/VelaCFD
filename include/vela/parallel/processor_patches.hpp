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
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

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
    // Message tag offset: 0 for processor patches; for processorCyclic
    // patches (the faces of a cyclic whose other half is on the neighbouring
    // processor) 1 + the index of the owner half of the cyclic, so that both
    // sides of the pair use the same tag (as OpenFOAM's processorCyclic tag).
    int tag = 0;
    // processorCyclic: the cyclic patch it refers to (index in
    // PolyMesh::patches), -1 for processor patches.
    label referPatch = -1;
};

// The processor patches of a mesh, in patch order, with ghost slots numbered
// consecutively from 0. processorCyclic patches of translational cyclics are
// processor patches like the others (the ghost geometry is exchanged, so the
// separation needs no special treatment). The transform is not checked
// here: rotationalProcessorCyclics tells whether any is rotational. Throws
// for processor patches whose myProcNo is not this rank.
std::vector<ProcessorPatch> processorPatches(const PolyMesh& mesh, const io::MeshExtras& extras);
// Whether any processorCyclic patch (on any processor) refers to a
// rotational cyclic: its first face's normal is not opposite to the
// neighbouring processor's. Collective.
bool rotationalProcessorCyclics(const std::vector<ProcessorPatch>& patches, const MeshGeometry& geometry);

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

// Appends one ghost per processor face to `couplings`, after the ghosts it
// already has (cyclic, ...), so that the FvMesh turns processor faces into
// coupled internal faces like any other coupled patch. Weights and deltas
// are OpenFOAM's processorFvPatch ones, from the neighbours' face normals
// and cell-to-face vectors (exchanged here: every process must call it).
// The ghosts have no donors; a ProcessorHalo over `patches` fills them.
// Returns the ghost index of the halo's slot 0 (the ghostOffset of
// ProcessorHalo::update).
label addProcessorCouplings(Couplings& couplings, const PolyMesh& mesh, const MeshGeometry& geometry,
                            const std::vector<ProcessorPatch>& patches);

// The processor's cell next to each processor face, by ghost slot.
std::vector<label> processorFaceCells(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches);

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
        updateBytes(x, sizeof(T), reinterpret_cast<unsigned char*>(x + nCells_ + ghostOffset));
    }
    // Same, with the ghost values written to ghosts[0 .. nGhosts) (backend
    // memory) instead of after the owned cells of x.
    template <class T>
    void updateInto(const T* x, T* ghosts) const {
        updateBytes(x, sizeof(T), reinterpret_cast<unsigned char*>(ghosts));
    }

    // Split form of updateInto: start() posts the exchange and returns, so
    // that work not reading the ghosts can run meanwhile; finish() waits
    // and makes the ghost values available. One exchange in flight at a time.
    template <class T>
    void startInto(const T* x, T* ghosts) const {
        startBytes(x, sizeof(T), reinterpret_cast<unsigned char*>(ghosts));
    }
    void finish() const;

    // The halo of an agglomerated (coarse) level: the same slots, each
    // filled from the coarse cell agg[faceCell] (agg: fine cell -> coarse
    // cell, nCoarse coarse cells).
    std::shared_ptr<const ProcessorHalo> coarsened(const std::vector<label>& agg, label nCoarse) const;
    // A halo that exchanges one value per processor face instead of per
    // face cell: slot s sends x[s] (x has nGhosts values) and receives the
    // value the neighbouring process holds for the same face.
    std::shared_ptr<const ProcessorHalo> faceSlots() const;

private:
    void updateBytes(const void* x, std::size_t bytesPerCell, unsigned char* ghosts) const;
    void startBytes(const void* x, std::size_t bytesPerCell, unsigned char* ghosts) const;

    std::vector<ProcessorPatch> patches_;
    std::vector<label> hostFaceCells_;
    Array<label> faceCells_;
    label nCells_ = 0, nGhosts_ = 0;
    std::vector<std::size_t> deviceOrder_;  // patches in NCCL posting order
    mutable Array<unsigned char> sendDevice_;
    // Staging buffers (pinned, read and written by kernels directly) when
    // MPI cannot read device memory.
    struct Pinned {
        unsigned char* p = nullptr;
        std::size_t n = 0;
        ~Pinned() { mem::deallocatePinned(p); }
        unsigned char* reserve(std::size_t bytes) {
            if (bytes > n) {
                mem::deallocatePinned(p);
                p = static_cast<unsigned char*>(mem::allocatePinned(bytes));
                n = bytes;
            }
            return p;
        }
    };
    mutable Pinned sendHost_, recvHost_;
    mutable std::unique_ptr<Exchange> pending_;
    mutable unsigned char* pendingGhosts_ = nullptr;  // staged receive destination
    mutable std::size_t pendingBytes_ = 0;
    mutable bool pendingZeroCopy_ = false;  // receive buffer read by a kernel
    mutable bool joinPending_ = false;      // device exchange on the side stream
};

// Halo exchange of matrices whose halo columns are processor ghosts
// (FvContext addressing: column nCells + ghost): fills halo slots
// ghostOffset .. ghostOffset + nGhosts, and coarsens for GAMG.
std::shared_ptr<const linalg::HaloExchange> makeLduHalo(std::shared_ptr<const ProcessorHalo> halo, label ghostOffset);

}  // namespace vela::parallel
