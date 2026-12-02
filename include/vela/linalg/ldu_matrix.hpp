// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"
#include "vela/linalg/ldu_addressing.hpp"

namespace vela::linalg {

// Non-owning view of an LDU matrix, safe to capture in device lambdas.
struct LduMatrixView {
    LduAddressingView addr;
    const scalar* diag = nullptr;   // [nCells]
    const scalar* upper = nullptr;  // [nFaces] coefficient in row owner, column neighbour
    const scalar* lower = nullptr;  // [nFaces] coefficient in row neighbour, column owner
                                    // (== upper for symmetric matrices)

    // Off-diagonal coefficient of signed entry e.
    VELA_HD scalar offDiag(label e) const {
        return e >= 0 ? upper[e] : lower[~e];
    }

    // Row-times-vector without the diagonal: sum_k a_ck x_k.
    VELA_HD scalar rowOffDiagProduct(label c, const scalar* x) const {
        scalar s = 0;
        for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) {
            s += offDiag(addr.rowEntries[k]) * x[addr.rowCols[k]];
        }
        return s;
    }
};

// Square sparse matrix in OpenFOAM lduMatrix layout. Coefficients live in
// backend memory (device memory in CUDA builds). A matrix is symmetric
// until lower() is requested for writing, at which point a separate lower
// array is created from upper (OpenFOAM semantics).
class LduMatrix {
public:
    LduMatrix() = default;
    explicit LduMatrix(const LduAddressing& addr);

    LduMatrix(LduMatrix&&) noexcept = default;
    LduMatrix& operator=(LduMatrix&&) noexcept = default;
    LduMatrix clone() const;

    const LduAddressing& addressing() const { return *addr_; }
    label nCells() const { return addr_->nCells(); }
    label nFaces() const { return addr_->nFaces(); }

    bool symmetric() const { return !asymmetric_; }
    bool asymmetric() const { return asymmetric_; }

    // Mutable access. Requesting lower() makes the matrix asymmetric.
    Span<scalar> diag() { return diag_.span(); }
    Span<scalar> upper() { return upper_.span(); }
    Span<scalar> lower();

    Span<const scalar> diag() const;
    Span<const scalar> upper() const;
    Span<const scalar> lower() const;  // aliases upper when symmetric

    // Zero all coefficients (keeps symmetry state).
    void setZero();

    // diag[c] = -sum of off-diagonal coefficients in column c (OpenFOAM
    // negSumDiag: diag[l] -= lower, diag[u] -= upper).
    void negSumDiag();

    // y = A x
    void Amul(Span<scalar> y, Span<const scalar> x) const;
    // y = A^T x
    void Tmul(Span<scalar> y, Span<const scalar> x) const;
    // r = b - A x
    void residual(Span<scalar> r, Span<const scalar> x, Span<const scalar> b) const;
    // s[c] = sum_j A_cj (row sums)
    void sumA(Span<scalar> s) const;
    // H(x)[c] = -sum_k a_ck x_k  (off-diagonal product, OpenFOAM H operator sign)
    void H(Span<scalar> h, Span<const scalar> x) const;

    LduMatrixView view() const;

private:
    const LduAddressing* addr_ = nullptr;
    bool asymmetric_ = false;
    Array<scalar> diag_, upper_, lower_;
};

}  // namespace vela::linalg
