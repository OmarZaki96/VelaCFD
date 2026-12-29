// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// A face-cell wave (OpenFOAM FaceCellWave) run in parallel with the result
// of the sequential wave, bit for bit.
//
// The sequential wave alternates two sweeps. The face sweep walks the
// changed faces in list order and offers each face's value to its owner,
// then its neighbour; a cell joins the next list when it first takes a
// value. The cell sweep walks the changed cells in list order and offers
// each cell's value to its faces in the cell's face order; a face joins
// the next list when it first takes a value. A value taken can depend on
// the values taken before it, so ties are settled by that order.
//
// Here every target (a cell in the face sweep, a face in the cell sweep)
// is settled by one thread that applies its offers in the sequential
// order. The next list is ordered by the position of each target's first
// successful offer, which is where the sequential wave appends it: offer
// (i, slot) of face i of the list in the face sweep, offer (p, j) of face
// j of cell p of the list in the cell sweep. These keys are unique and
// dense enough to be used as indices, so the next list comes from a
// stream compaction, with no sort.
//
// Include this header only from translation units built as CUDA sources
// (the kernels are device lambdas). The CPU backend runs the same code on
// host threads.
//
// The Policy gives two VELA_HD members:
//   bool toCell(label c, label f) const  // offer face f's value to cell c
//   bool toFace(label f, label c) const  // offer cell c's value to face f
// each returning whether the target took the value (OpenFOAM: the
// sameOrigin test and update both).
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"

namespace vela::wave {

// Exclusive prefix sum of n labels (backend memory); returns the total.
// Synchronises with the host.
label exclusiveScan(const label* in, label* out, label n);

// Topology in backend memory. cellFaces lists each cell's faces in
// OpenFOAM primitiveMesh::cells() order (the faces it owns, then those it
// neighbours, each ascending), cellFaceOffsets has nCells + 1 entries.
struct Topology {
    label nCells = 0, nFaces = 0, nInternalFaces = 0;
    const label* owner = nullptr;
    const label* neighbour = nullptr;
    const label* cellFaceOffsets = nullptr;
    const label* cellFaces = nullptr;
};

// Work arrays, kept between runs. faces holds the seed faces (list order)
// on entry.
struct Buffers {
    Array<label> faces, cells, facePos, cellPos, flags, ones, scan, counts, offsets;
    long long statFaces = 0, statCells = 0;
    void reserve(label nCells, label nFaces) {
        if (facePos.size() != nFaces) {
            facePos.resize(nFaces);
            Span<label> p = facePos.span();
            parallel_for(nFaces, VELA_LAMBDA(label i) { p[i] = -1; });
        }
        if (cellPos.size() != nCells) {
            cellPos.resize(nCells);
            Span<label> p = cellPos.span();
            parallel_for(nCells, VELA_LAMBDA(label i) { p[i] = -1; });
        }
        if (faces.size() < nFaces) faces.resize(nFaces);
        if (cells.size() < nCells) cells.resize(nCells);
        if (counts.size() < nCells) counts.resize(nCells);
        if (offsets.size() < nCells) offsets.resize(nCells);
    }
    void flagsFor(label n) {
        if (flags.size() < n) {
            flags.resize(n);
            ones.resize(n);
            scan.resize(n);
        }
    }
};

namespace detail {
// Order-preserving compaction: list[k] = flags[i] - 1 for the flags[i] > 0
// in index order; returns how many.
inline label compact(Buffers& b, label n, label* list) {
    if (n == 0) return 0;
    const label* flags = b.flags.data();
    label* ones = b.ones.data();
    parallel_for(n, VELA_LAMBDA(label i) { ones[i] = flags[i] > 0 ? 1 : 0; });
    label* scan = b.scan.data();
    const label total = exclusiveScan(ones, scan, n);
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (flags[i] > 0) list[scan[i]] = flags[i] - 1;
        });
    return total;
}
}  // namespace detail

// Runs the wave from the nSeeds faces in b.faces; returns the number of
// face sweeps done. maxIter as FaceCellWave's (the loop runs maxIter + 1
// times at most).
template <class Policy>
label run(const Topology& t, Buffers& b, label nSeeds, const Policy& pol, label maxIter) {
    b.reserve(t.nCells, t.nFaces);
    const label nIn = t.nInternalFaces;
    const label* own = t.owner;
    const label* nbr = t.neighbour;
    const label* cOff = t.cellFaceOffsets;
    const label* cFaces = t.cellFaces;
    label* facePos = b.facePos.data();
    label* cellPos = b.cellPos.data();
    label nF = nSeeds;
    label sweeps = 0;
    for (label iter = 0; iter <= maxIter; ++iter) {
        ++sweeps;
        // Face sweep: offer (i, slot) has key 2 i + slot.
        label* F = b.faces.data();
        parallel_for(nF, VELA_LAMBDA(label i) { facePos[F[i]] = i; });
        b.flagsFor(2 * nF);
        label* flags = b.flags.data();
        parallel_for(2 * nF, VELA_LAMBDA(label i) { flags[i] = 0; });
        parallel_for(
            nF, VELA_LAMBDA(label i) {
                const label f = F[i];
                for (int slot = 0; slot < 2; ++slot) {
                    const label c = slot == 0 ? own[f] : (f < nIn ? nbr[f] : label(-1));
                    if (c < 0) continue;
                    const label mine = 2 * i + slot;
                    // The cell is settled by its first offer.
                    bool first = true;
                    for (label k = cOff[c]; k < cOff[c + 1] && first; ++k) {
                        const label g = cFaces[k];
                        const label p = facePos[g];
                        if (p >= 0 && 2 * p + (own[g] == c ? 0 : 1) < mine) first = false;
                    }
                    if (!first) continue;
                    label last = mine - 1, taken = -1;
                    for (;;) {
                        // Next offer to c after `last`.
                        label key = -1, from = -1;
                        for (label k = cOff[c]; k < cOff[c + 1]; ++k) {
                            const label g = cFaces[k];
                            const label p = facePos[g];
                            if (p < 0) continue;
                            const label kk = 2 * p + (own[g] == c ? 0 : 1);
                            if (kk > last && (key < 0 || kk < key)) {
                                key = kk;
                                from = g;
                            }
                        }
                        if (key < 0) break;
                        if (pol.toCell(c, from) && taken < 0) taken = key;
                        last = key;
                    }
                    if (taken >= 0) flags[taken] = c + 1;
                }
            });
        parallel_for(nF, VELA_LAMBDA(label i) { facePos[F[i]] = -1; });
        const label nC = detail::compact(b, 2 * nF, b.cells.data());
        b.statFaces += nF;
        b.statCells += nC;
        if (nC == 0) break;

        // Cell sweep: offer (p, j) has key offsets[p] + j.
        label* Cl = b.cells.data();
        label* counts = b.counts.data();
        parallel_for(
            nC, VELA_LAMBDA(label p) {
                const label c = Cl[p];
                cellPos[c] = p;
                counts[p] = cOff[c + 1] - cOff[c];
            });
        label* offsets = b.offsets.data();
        const label nPairs = exclusiveScan(counts, offsets, nC);
        b.flagsFor(nPairs);
        flags = b.flags.data();
        parallel_for(nPairs, VELA_LAMBDA(label i) { flags[i] = 0; });
        parallel_for(
            nC, VELA_LAMBDA(label p) {
                const label c = Cl[p];
                for (label k = cOff[c]; k < cOff[c + 1]; ++k) {
                    const label f = cFaces[k];
                    const label o = own[f] == c ? (f < nIn ? nbr[f] : label(-1)) : own[f];
                    const label po = o >= 0 ? cellPos[o] : label(-1);
                    if (po >= 0 && po < p) continue;  // settled by the other cell
                    label taken = -1;
                    if (pol.toFace(f, c)) taken = offsets[p] + (k - cOff[c]);
                    if (po >= 0) {
                        label j = 0;
                        while (cFaces[cOff[o] + j] != f) ++j;
                        if (pol.toFace(f, o) && taken < 0) taken = offsets[po] + j;
                    }
                    if (taken >= 0) flags[taken] = f + 1;
                }
            });
        parallel_for(nC, VELA_LAMBDA(label p) { cellPos[Cl[p]] = -1; });
        nF = detail::compact(b, nPairs, b.faces.data());
        if (nF == 0) break;
    }
    return sweeps;
}

}  // namespace vela::wave
