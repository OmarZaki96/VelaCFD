// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <cstdint>
#include <vector>

#include "vela/linalg/solver.hpp"

namespace vela::linalg {

// M = I
class NoPreconditioner final : public Preconditioner {
public:
    void update(const LduMatrix&) override {}
    void precondition(Span<scalar> w, Span<const scalar> r) const override;
};

// Jacobi: M = diag(A). OpenFOAM name "diagonal".
class DiagonalPreconditioner final : public Preconditioner {
public:
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;

    std::vector<const void*> graphKey() const override { return {this, rD_.data()}; }
    const scalar* reciprocalDiagonal() const { return rD_.data(); }

private:
    Array<scalar> rD_;
};

// Multicolour diagonal-based incomplete LU: M = (D* + L) D*^{-1} (D* + U)
// with D* chosen so diag(M) = diag(A), computed in multicolour order.
// Serves both OpenFOAM "DIC" (symmetric) and "DILU" (asymmetric). The
// colour ordering makes every sweep a sequence of fully parallel kernels
// (one per colour) at the cost of a slightly weaker factorisation than
// OpenFOAM's natural-ordering DIC.
class MulticolorDILUPreconditioner final : public Preconditioner {
public:
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;
    // With the transposed matrix (the same reciprocal diagonal).
    void preconditionT(Span<scalar> w, Span<const scalar> r) const override;

    std::vector<const void*> graphKey() const override;
    const scalar* reciprocalDiagonal() const { return rDinv_.data(); }

private:
    const LduMatrix* A_ = nullptr;
    Array<scalar> rDinv_;
    // Colour-ordered copies for precondition(): 1/D* by position and the
    // coefficients of the DILU slices (Coloring::diluStart; same values, same
    // order).
    Array<scalar> rDinvPos_;
    Array<scalar> diluValues_;
};

// OpenFOAM's DIC/DILU in natural (face) order: rD[u] -= upper*lower/rD[l]
// over the faces, then forward and backward substitutions face by face
// (DILU's forward sweep in neighbour order, OpenFOAM's losort). Strictly
// sequential: one thread, on the GPU too. Used only to finish solves that
// the multicolour factorisation cannot converge (SolverControls::
// gamgFallback); fvSolution names "DIC" and "DILU" select the multicolour
// one.
class SequentialDILUPreconditioner final : public Preconditioner {
public:
    // `symmetric` (DIC): the forward sweep in face order, as OpenFOAM's DIC;
    // otherwise (DILU) in neighbour order. Same answer, other round-off.
    explicit SequentialDILUPreconditioner(bool symmetric) : symmetric_(symmetric) {}
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;
    void preconditionT(Span<scalar> w, Span<const scalar> r) const override;
    std::vector<const void*> graphKey() const override;
    // Public only because it holds a device lambda (nvcc refuses them in
    // private member functions); not part of the interface.
    void sweep(Span<scalar> w, Span<const scalar> r, bool transposed) const;

private:
    const LduMatrix* A_ = nullptr;
    Array<scalar> rD_;
    Array<label> losort_;
    std::uint64_t losortFor_ = 0;
    bool symmetric_;
};

// OpenFOAM's DIC/DILU in its natural (face) order, on the host: rD[u] -=
// upper lower / rD[l] over the faces, then sequential forward and backward
// substitutions over the faces, as OpenFOAM's DICPreconditioner and
// DILUPreconditioner do. One block runs SequentialDILUPreconditioner in
// face order (fvSolution's sequentialDIC); several blocks
// (VELA_NATURAL_DIC_BLOCKS) sweep index ranges in parallel. The CPU default
// (VELA_NATURAL_DIC=0 turns it off, see docs/numerics.md): it converges like
// OpenFOAM's (on structured meshes
// the multicolour order is red-black, which takes up to ~4x the PCG
// iterations), but every sweep is serial.
class NaturalDILUPreconditioner final : public Preconditioner {
public:
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;
    void preconditionT(Span<scalar> w, Span<const scalar> r) const override;
    bool deviceResident() const override { return false; }

    // Whether the natural order is available for A: a host backend, and
    // faces ordered as OpenFOAM's (lower < upper, lower addresses
    // non-decreasing), so that every value a sweep reads is final.
    static bool usable(const LduMatrix& A);

private:
    void sweep(Span<scalar> w, Span<const scalar> r, const scalar* lower, const scalar* upper) const;
    const LduMatrix* A_ = nullptr;
    std::vector<scalar> rD_;
    // Block mode (VELA_NATURAL_DIC_BLOCKS): LduAddressing::blockColoring's
    // index ranges, swept in parallel, natural order inside each.
    label nBlocks_ = 1;
    label request_ = 1;  // the block count asked of blockColoring
    std::vector<label> rangeStart_;
    // A matrix whose faces are not in that order (checked once per
    // addressing) gets the multicolour factorisation instead.
    std::uint64_t checkedId_ = 0;
    bool natural_ = false;
    MulticolorDILUPreconditioner fallback_;
    // One block: the fvSolution sequentialDIC implementation (face order
    // for both sweeps, the same arithmetic for DIC and DILU).
    SequentialDILUPreconditioner serial_{true};
};

// CPU builds: DIC/DILU and Gauss-Seidel smoothing of a matrix of nCells
// cells use OpenFOAM's natural (sequential) order below naturalDICCells()
// cells (25000; VELA_NATURAL_DIC_CELLS), the threaded multicolour order
// above; VELA_NATURAL_DIC=1 or 0 forces one order for every size. Always
// false on GPU builds.
bool naturalDICRequested(label nCells);
// Overset solvers keep the multicolour order unless VELA_NATURAL_DIC=1 asks
// otherwise: their gates match OpenFOAM to 1e-8 only in that order. Set per
// thread (one case per thread in `vela ensemble`) while an Overset exists.
void blockNaturalDICDefault(bool blocked);
label naturalDICCells();
// VELA_NATURAL_DIC=1 (natural order for every matrix size).
bool naturalDICForced();
// VELA_NATURAL_DIC_BLOCKS: unset or 0 = one serial sweep; "threads" = one
// block per OpenMP thread; "nN" = N blocks; a number = blocks of that many
// cells.
label naturalDICBlocks(label nCells);

// DIC/DILU in block multicolour order (LduAddressing::blockColoring): the
// same factorisation as MulticolorDILUPreconditioner, with "earlier" meaning
// an earlier position in the block order. Each sweep runs one kernel per
// block colour with one thread per block. Opt-in on every backend
// (VELA_BLOCK_DIC=<block size>, see docs/numerics.md).
class BlockColoredDILUPreconditioner final : public Preconditioner {
public:
    explicit BlockColoredDILUPreconditioner(label blockSize) : blockSize_(blockSize) {}
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;
    void preconditionT(Span<scalar> w, Span<const scalar> r) const override;
    std::vector<const void*> graphKey() const override;

    // The sweeps (public: they hold device lambdas).
    void sweep(Span<scalar> w, Span<const scalar> r, bool transposed) const;

private:
    label blockSize_;
    const LduMatrix* A_ = nullptr;
    Array<scalar> rDinv_;         // by position
    Array<scalar> coef_, coefT_;  // a_cj and a_jc of BlockColoring's entries
};

// VELA_BLOCK_DIC=<n> (n > 0): DIC/DILU use BlockColoredDILUPreconditioner
// with blocks of n cells; 0 when unset.
label blockDICSize();

// Multicolour Gauss-Seidel sweeps on A x = b (in place).
// forward: colours ascending; backward: descending.
void gaussSeidelSweep(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, bool forward);

// Damped Jacobi sweep: x <- x + omega D^{-1}(b - A x). tmp: nCells workspace.
void jacobiSweep(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, scalar omega, Span<scalar> tmp);

}  // namespace vela::linalg
