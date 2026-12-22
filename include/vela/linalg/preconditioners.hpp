// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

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
    // coefficients of Coloring::diluSrc (same values, same order).
    Array<scalar> rDinvPos_;
    Array<scalar> diluValues_;
};

// Multicolour Gauss-Seidel sweeps on A x = b (in place).
// forward: colours ascending; backward: descending.
void gaussSeidelSweep(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, bool forward);

// Damped Jacobi sweep: x <- x + omega D^{-1}(b - A x). tmp: nCells workspace.
void jacobiSweep(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, scalar omega, Span<scalar> tmp);

}  // namespace vela::linalg
