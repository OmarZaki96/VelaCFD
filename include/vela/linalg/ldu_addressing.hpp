// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"

namespace vela {
struct PolyMesh;
}

namespace vela::linalg {

// Off-diagonal entry k of a row refers to coefficient `face` of the
// upper array (row is the face owner) or lower array (row is the face
// neighbour). The side is encoded in the sign: e >= 0 -> upper[e],
// e < 0 -> lower[~e]. This lets a cell-gather SpMV run without atomics.
//
// Interface entries (coupled patches, see InterfaceAddressing) are
// one-sided: they appear only in their own row, with e = nFaces + i
// referring to upper[nFaces + i] (the coefficient arrays hold nFaces
// two-sided coefficients followed by the interface coefficients), times an
// optional per-entry weight (rowWeights).
VELA_HD inline bool isUpperEntry(label e) { return e >= 0; }
VELA_HD inline label entryFace(label e) { return e >= 0 ? e : ~e; }

// Non-owning, kernel-friendly view of LduAddressing.
struct LduAddressingView {
    label nCells = 0;
    label nFaces = 0;                   // two-sided (internal) matrix faces
    label nCoeffs = 0;                  // nFaces + interface coefficients
    const label* lowerAddr = nullptr;   // owner of each face   [nFaces]
    const label* upperAddr = nullptr;   // neighbour of each face [nFaces]
    const label* rowOffsets = nullptr;  // [nCells+1]
    const label* rowCols = nullptr;     // column cell of each off-diagonal entry
    const label* rowEntries = nullptr;  // signed face entry (see isUpperEntry)
    // Weight of each row entry, or null when all are 1 (only interface
    // entries can have other weights, e.g. AMI interpolation weights).
    const scalar* rowWeights = nullptr;
    // Share of each row entry's coefficient that goes to the row's
    // diagonal in negSumDiag, or null when it is the row weight (it differs
    // for a cyclicACMI face without overlap: weight 0, share 1).
    const scalar* rowDiagShares = nullptr;

    // Values of the halo columns (>= nCells), halo[j - nCells], filled by
    // LduAddressing::updateHalo before each row product; null when no
    // column is a halo column. Component d of a multi-component solve uses
    // halo + d * nHalo.
    const scalar* halo = nullptr;
    label nHalo = 0;

    VELA_HD bool isInterfaceEntry(label e) const { return e >= nFaces; }
    VELA_HD scalar rowWeight(label k) const { return rowWeights ? rowWeights[k] : scalar(1); }
    VELA_HD scalar rowDiagShare(label k) const { return rowDiagShares ? rowDiagShares[k] : rowWeight(k); }
};

// One-sided matrix couplings of coupled patches (cyclic, cyclicAMI,
// processor). Coupled patch face i contributes coefficient
// upper[nFaces + coeff] to row `row` at column `col`, times `weight`. A face
// whose neighbour value is interpolated from several cells has one entry per
// donor cell, all sharing its coefficient. Columns >= nCells refer to halo
// slots (values from another rank), which the solvers must fill before
// row products; single-GPU couplings only use columns < nCells.
struct InterfaceAddressing {
    label nCoeffs = 0;           // one coefficient per coupled face
    std::vector<label> coeff;    // per entry, in [0, nCoeffs)
    std::vector<label> row;      // per entry
    std::vector<label> col;      // per entry
    std::vector<scalar> weight;  // per entry; empty means all 1
    // Per entry: the share of the coefficient on the row's diagonal
    // (LduMatrix::negSumDiag); empty means the weight.
    std::vector<scalar> diagShare;

    bool empty() const { return nCoeffs == 0; }
};

// Fills the halo columns of a distributed matrix (multi-GPU processor
// patches). Set on the LduAddressing by the distributed layer; every row
// product (Amul, residual, H, Gauss-Seidel/Jacobi sweeps, the fused residual
// kernels) calls LduAddressing::updateHalo(x) first, which hands it the
// owned values x[0..nCells) and the halo buffer halo[0..nHalo) to fill, both
// in backend memory. Halo slot j - nCells belongs to column j; with FvContext
// addressing that is the ghost index of the coupled face (see
// vela/mesh/coupling.hpp), so slots of cyclic ghosts stay unused.
class HaloExchange {
public:
    virtual ~HaloExchange() = default;
    virtual void update(const scalar* x, scalar* halo) const = 0;
    // Split form of update for overlapping the exchange with work that does
    // not read the halo (default: the whole update in start()).
    virtual void start(const scalar* x, scalar* halo) const { update(x, halo); }
    virtual void finish() const {}
    // The exchange of an agglomerated (GAMG coarse) level with the same halo
    // slots: slot values come from coarse cell agg[c] of the fine cell c
    // that fed them (agg: fine cell -> coarse cell, nCoarse coarse cells).
    // Null if not supported.
    virtual std::shared_ptr<const HaloExchange> coarsened(const std::vector<label>& agg, label nCoarse) const {
        (void)agg;
        (void)nCoarse;
        return nullptr;
    }
    // The cells behind each halo slot, as (global cell id, weight) lists
    // (index = slot), given the global id of each own cell: one cell of
    // weight 1 for processor faces, several for interpolated (AMI) slots.
    // Collective. Empty if not supported.
    virtual std::vector<std::vector<std::pair<long long, scalar>>> slotDonors(
        const std::vector<long long>& ownGlobalIds) const {
        (void)ownGlobalIds;
        return {};
    }
};

// Greedy graph colouring of the matrix graph: no two cells of the same
// colour share a face, so Gauss-Seidel/ILU sweeps run one colour at a time
// in parallel. Cells are listed colour by colour.
struct Coloring {
    label nColors = 0;
    std::vector<label> hostOffsets;  // [nColors+1] into cells
    Array<label> offsets;            // device copy of hostOffsets
    Array<label> color;              // [nCells]
    Array<label> cells;              // [nCells], grouped by colour
    // Off-diagonal row entries in colour order, sliced ELLPACK: the rows at
    // positions p of `cells` are cut into slices of ellSlice consecutive
    // positions of one colour, and entry e of position p is element
    // ellStart[p] + e * ellSlice. Threads of a warp then read consecutive
    // elements. Entries keep their row order: entry e of position p is row
    // entry rowOffsets[cells[p]] + e.
    static constexpr label ellSlice = 32;
    label nEll = 0;
    Array<label> ellStart;  // [nCells] by position
    Array<label> ellLen;    // [nCells] by position: entries of the row
    Array<label> ellCols;   // [nEll]
    // Cells renumbered by position (colour-ordered vectors): position of
    // each cell, and ellCols as positions (halo columns, >= nCells, kept).
    // Only LduAddressing::positionColoring() fills these in (built on its
    // first call: the solvers on colour-ordered vectors need them, most
    // coloured matrices, such as GAMG levels, never do).
    mutable bool positionBuilt = false;
    mutable Array<label> position;    // [nCells]
    mutable Array<label> ellPosCols;  // [nEll]
    // The same slices split for the multicolour DILU preconditioner: the
    // non-interface entries of position p whose column has an earlier colour
    // (diluLower[p] of them), then those with a later colour (diluUpper[p]),
    // each group in row order; entry e is element diluStart[p] + e * ellSlice.
    // Only LduAddressing::diluColoring() fills these in (built on its first
    // call: most coloured matrices, such as GAMG levels, never need them).
    mutable bool diluBuilt = false;
    mutable label nDilu = 0;
    mutable Array<label> diluStart;  // [nCells] by position
    mutable Array<label> diluLower;  // [nCells] by position
    mutable Array<label> diluUpper;  // [nCells] by position
    mutable Array<label> diluCols;   // [nDilu], cells
};

// Order for natural-order (OpenFOAM) incomplete-Cholesky sweeps restricted
// to contiguous blocks of blockSize cells (cells c and d share a block when
// c / blockSize == d / blockSize). Within a block, the cells are grouped
// into wavefronts: a cell's in-block lower neighbours (two-sided faces only)
// all lie in earlier wavefronts, so one thread block can sweep its cells in
// natural order with a barrier per wavefront, and the reverse wavefront
// order serves the backward sweep.
struct BlockSchedule {
    label blockSize = 0;
    // Blocks of consecutive cells of cuthillMcKeeOrder() instead of
    // consecutive cell numbers (the substitution order inside a block then
    // follows that order too).
    bool localOrder = false;
    label nBlocks = 0;
    Array<label> cells;       // [nCells], block by block, wavefront by wavefront
    Array<label> waveStart;   // [nWaves+1] positions in cells
    Array<label> blockWaves;  // [nBlocks+1] wavefronts of each block
    label maxWaves = 0;       // most wavefronts in one block
    // In-block neighbours of each position p (two-sided faces only): the
    // lower ones in [entStart[p], upperStart[p]), the upper ones in
    // [upperStart[p], entStart[p+1]), each in row order, as positions
    // relative to the block's first position (entPos) and as row entries
    // (entRow, index into the row arrays) for gathering coefficients.
    Array<label> entStart;    // [nCells+1]
    Array<label> upperStart;  // [nCells]
    Array<label> entPos;      // [nEntries]
    Array<label> entRow;      // [nEntries]
    label maxEntries = 0;     // most entries in one block
};

// Block multicolour order for ILU sweeps (algebraic block multicolouring):
// the cells are grouped into compact blocks of up to blockSize cells, grown
// breadth-first over the two-sided faces from the lowest unassigned cell;
// the block graph is coloured (first fit, in block order), so blocks of one
// colour share no face. A sweep runs one colour at a time, one thread per
// block, in natural cell order inside the block: it converges much like the
// natural order where the cell colouring (red-black on structured meshes)
// does not. The order depends on blockSize only, not on the thread count.
//
// BlockMode::ranges instead splits the cells into n contiguous index ranges
// (one colour; faces between ranges belong to no block and are left out of
// the factorisation, as processor faces are in a decomposed OpenFOAM run).
// Only blockStart, cells, rank and the host face lists are filled: a sweep
// walks each range's faces in face order. Faces must be ordered as
// OpenFOAM's (lower addresses non-decreasing) for that to be the natural
// order. This is the CPU mode: few large blocks, cache-friendly face loops.
enum class BlockMode { compact, ranges };

struct BlockColoring {
    BlockMode mode = BlockMode::compact;
    label blockSize = 0;  // compact: cells per block; ranges: number of ranges
    label nBlocks = 0;
    label nColors = 0;
    std::vector<label> hostColorStart;  // [nColors+1] first block of each colour
    Array<label> blockStart;            // [nBlocks+1] positions in cells, blocks by colour
    Array<label> cells;                 // [nCells] block by block, ascending inside a block
    Array<label> rank;                  // [nCells] the position of each cell in cells
    // The two-sided row entries of each position p: those of earlier
    // positions in [entStart[p], upperStart[p]), then later ones up to
    // entStart[p+1], each group in row order; entCol the neighbour cells,
    // entRow the row entries (index into the row arrays).
    Array<label> entStart;    // [nCells+1]
    Array<label> upperStart;  // [nCells]
    Array<label> entCol;      // [nEntries]
    Array<label> entRow;      // [nEntries]
    // ranges: the internal faces of each range, in face order.
    std::vector<label> hostBlockFaceStart;  // [nBlocks+1]
    std::vector<label> hostBlockFaces;
};

// OpenFOAM-style lower/upper (owner/neighbour) addressing plus a row-wise
// gather structure. Faces need not be in OpenFOAM upper-triangular order;
// the owner is always the "lower" address. Owns device memory and is
// referenced by pointer from matrices, so keep it at a stable address.
class LduAddressing {
public:
    LduAddressing() = default;

    // Build from host owner/neighbour lists of internal faces.
    LduAddressing(label nCells, const std::vector<label>& lowerAddr, const std::vector<label>& upperAddr);
    // Same, plus one-sided interface entries.
    LduAddressing(label nCells, const std::vector<label>& lowerAddr, const std::vector<label>& upperAddr,
                  InterfaceAddressing interfaces);

    // Build from a mesh's internal faces (owner = lower, neighbour = upper).
    static LduAddressing fromMesh(const PolyMesh& mesh);
    // `base` (faces only) with the given interface entries added: the same
    // as constructing from base's faces and `interfaces`, without
    // regrouping the faces.
    static LduAddressing withInterfaces(const LduAddressing& base, InterfaceAddressing interfaces);

    label nCells() const { return nCells_; }
    label nFaces() const { return nFaces_; }
    // Size of the coefficient arrays: two-sided faces, then interface coefficients.
    label nCoeffs() const { return nFaces_ + interfaces_.nCoeffs; }
    // Off-diagonal row entries (two per face plus the interface entries).
    label nEntries() const { return hRowOffsets_.empty() ? 0 : hRowOffsets_.back(); }
    bool hasInterfaces() const { return !interfaces_.empty(); }

    // Halo columns (>= nCells) of the interface entries: their number of
    // slots (largest halo column - nCells + 1, 0 if none).
    label nHalo() const { return nHalo_; }
    // Sets the exchange that fills the halo before row products.
    void setHaloExchange(std::shared_ptr<const HaloExchange> exchange) { haloExchange_ = std::move(exchange); }
    const std::shared_ptr<const HaloExchange>& haloExchange() const { return haloExchange_; }
    // Fills halo slots of component `component` (< maxHaloComponents) from
    // the owned values x. Does nothing without halo columns; throws if
    // there are halo columns but no exchange was set.
    static constexpr int maxHaloComponents = 3;
    void updateHalo(const scalar* x, int component = 0) const;
    // Split form: startHalo posts the exchange of component 0, finishHalo
    // completes it. Rows that read no halo column (interiorRows) can be
    // computed in between, the others (haloRows) after finishHalo.
    void startHalo(const scalar* x) const;
    void finishHalo() const;
    // Rows without / with halo columns (device arrays; empty without halo).
    Span<const label> interiorRows() const { return interiorRows_.cspan(); }
    Span<const label> haloRows() const { return haloRows_.cspan(); }
    const InterfaceAddressing& interfaces() const { return interfaces_; }

    LduAddressingView view() const;

    // Host copies (used by AMG setup and CSR export).
    const std::vector<label>& hostLower() const { return hLower_; }
    const std::vector<label>& hostUpper() const { return hUpper_; }
    const std::vector<label>& hostRowOffsets() const { return hRowOffsets_; }
    const std::vector<label>& hostRowCols() const { return hRowCols_; }
    const std::vector<label>& hostRowEntries() const { return hRowEntries_; }
    // Empty when all row weights are 1.
    const std::vector<scalar>& hostRowWeights() const { return hRowWeights_; }

    // Lazily computed multicolour ordering (host setup, cached).
    const Coloring& coloring() const;
    // coloring() with its multicolour DILU slices built (host setup, on the
    // first call for this colouring).
    const Coloring& diluColoring() const;
    // coloring() with its position arrays (Coloring::position, ellPosCols).
    const Coloring& positionColoring() const;
    // Lazily computed block incomplete-Cholesky order (host setup, cached
    // for the last block size asked for).
    const BlockSchedule& blockSchedule(label blockSize, bool localOrder = false) const;
    // Cuthill-McKee order of the cells over two-sided faces (host, cached):
    // breadth-first from the lowest-numbered cell of least degree in each
    // connected part, neighbours taken by (degree, number). Consecutive
    // cells of it are near each other whatever the mesh numbering.
    const std::vector<label>& cuthillMcKeeOrder() const;
    // Most cells at one distance from the start of cuthillMcKeeOrder()'s
    // breadth-first search (its widest front; cached with the order).
    label cuthillMcKeeMaxFront() const;
    // Whether the cell numbering scatters neighbours: over half the
    // two-sided faces join cells in different runs of 1024 cell numbers,
    // and over 1.4 times as many as along cuthillMcKeeOrder() (cached).
    bool numberingScattered() const;
    // Block multicolour order (host setup, cached for the last block size
    // asked for).
    // BlockMode::ranges: n contiguous index ranges (see BlockColoring).
    const BlockColoring& blockColoring(label n, BlockMode mode = BlockMode::compact) const;

    // Identity of this structure: different for every constructed
    // addressing, carried along by moves, so that caches keyed by an
    // LduAddressing's address (GAMG hierarchies) notice when another
    // structure is moved into the same object (a moving mesh).
    std::uint64_t id() const { return id_; }

    // Face-area agglomeration weights of a mesh's internal faces (host),
    // used by GAMG faceAreaPair: OpenFOAM's directional weights and,
    // optionally, the plain area magnitudes (faceAreaWeights magnitude):
    // nFaces two-sided faces, then (optionally) one per interface
    // coefficient. Empty for matrices without a mesh.
    void setFaceAreas(std::vector<scalar> weights, std::vector<scalar> magSf = {}) {
        hFaceAreas_ = std::move(weights);
        hFaceMagSf_ = std::move(magSf);
        dFaceAreas_ = Array<scalar>();
        dFaceMagSf_ = Array<scalar>();
        faceAreaSource_ = nullptr;
    }
    // The same, from device arrays: copied to the host only when a solver
    // asks for them (GAMG agglomeration), not on every mesh move.
    void setFaceAreas(Array<scalar> weights, Array<scalar> magSf) {
        hFaceAreas_.clear();
        hFaceMagSf_.clear();
        dFaceAreas_ = std::move(weights);
        dFaceMagSf_ = std::move(magSf);
        faceAreaSource_ = nullptr;
    }
    // The same, computed only when a solver asks for them (source(false):
    // the directional weights, source(true): the magnitudes), and dropped
    // again by releaseFaceAreas(): nothing is kept between agglomerations.
    using FaceAreaSource = std::function<std::vector<scalar>(bool magnitude)>;
    void setFaceAreaSource(FaceAreaSource source) {
        hFaceAreas_.clear();
        hFaceMagSf_.clear();
        dFaceAreas_ = Array<scalar>();
        dFaceMagSf_ = Array<scalar>();
        faceAreaSource_ = std::move(source);
    }
    const std::vector<scalar>& hostFaceAreas(bool magnitude = false) const {
        if (faceAreaSource_) {
            std::vector<scalar>& h = magnitude ? hFaceMagSf_ : hFaceAreas_;
            if (h.empty()) h = faceAreaSource_(magnitude);
            return h;
        }
        if (!dFaceAreas_.empty()) {
            hFaceAreas_ = dFaceAreas_.toHost();
            hFaceMagSf_ = dFaceMagSf_.empty() ? std::vector<scalar>{} : dFaceMagSf_.toHost();
            dFaceAreas_ = Array<scalar>();
            dFaceMagSf_ = Array<scalar>();
        }
        return magnitude && !hFaceMagSf_.empty() ? hFaceMagSf_ : hFaceAreas_;
    }
    // Drops the host copies made by hostFaceAreas() when they can be made
    // again (a face-area source is set); references to them become invalid.
    void releaseFaceAreas() const {
        if (!faceAreaSource_) return;
        std::vector<scalar>().swap(hFaceAreas_);
        std::vector<scalar>().swap(hFaceMagSf_);
    }
    // A new identity for the same structure (a mesh moved without changing
    // its faces): caches keyed by the identity (GAMG hierarchies) build
    // again, as they did when the addressing was rebuilt.
    void renewId() { id_ = nextId(); }

private:
    void build();
    void checkInterfaces() const;
    void upload();
    void mergeInterfaceEntries();

    label nCells_ = 0;
    label nFaces_ = 0;
    InterfaceAddressing interfaces_;
    std::vector<label> hLower_, hUpper_, hRowOffsets_, hRowCols_, hRowEntries_;
    std::vector<scalar> hRowWeights_, hRowDiagShares_;
    mutable std::vector<scalar> hFaceAreas_;
    mutable std::vector<scalar> hFaceMagSf_;
    mutable Array<scalar> dFaceAreas_, dFaceMagSf_;
    FaceAreaSource faceAreaSource_;
    Array<label> lower_, upper_, rowOffsets_, rowCols_, rowEntries_;
    Array<scalar> rowWeights_, rowDiagShares_;
    label nHalo_ = 0;
    mutable Array<scalar> halo_;  // [maxHaloComponents * nHalo]
    Array<label> interiorRows_, haloRows_;
    std::shared_ptr<const HaloExchange> haloExchange_;
    // Shared by addressings of the same rows (a moving mesh builds its
    // addressing again each move, usually with the same rows).
    mutable std::shared_ptr<const Coloring> coloring_;
    mutable std::unique_ptr<BlockSchedule> blockSchedule_;
    mutable std::vector<label> cmOrder_;
    mutable label cmMaxFront_ = 0;
    mutable signed char scattered_ = -1;
    mutable std::unique_ptr<BlockColoring> blockColoring_, blockRanges_;
    std::uint64_t id_ = nextId();
    static std::uint64_t nextId();
};

}  // namespace vela::linalg
