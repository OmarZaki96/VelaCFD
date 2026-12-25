// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <functional>

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"
#include "vela/linalg/ldu_addressing.hpp"

namespace vela::linalg {

// Non-owning view of an LDU matrix, safe to capture in device lambdas.
// T is the coefficient type: scalar for matrices, float for the
// single-precision copies GAMG keeps for mixed-precision V-cycles.
template <class T>
struct LduMatrixViewT {
    LduAddressingView addr;
    const T* diag = nullptr;   // [nCells]
    const T* upper = nullptr;  // [nFaces] coefficient in row owner, column neighbour
    const T* lower = nullptr;  // [nFaces] coefficient in row neighbour, column owner
                               // (== upper for symmetric matrices)
    // Optional row-ordered copy of the off-diagonal coefficients
    // (rowValues[k] == offDiag(addr.rowEntries[k])), see
    // LduMatrix::cacheRowValues. Reading it is contiguous per row instead
    // of a gather from the face arrays; the results are identical.
    const T* rowValues = nullptr;

    // Off-diagonal coefficient of signed entry e.
    VELA_HD T offDiag(label e) const { return e >= 0 ? upper[e] : lower[~e]; }

    // Coefficient of off-diagonal row entry k (column addr.rowCols[k]),
    // including its weight.
    VELA_HD T rowCoeff(label k) const {
        if (rowValues) return rowValues[k];
        const T a = offDiag(addr.rowEntries[k]);
        return addr.rowWeights ? a * static_cast<T>(addr.rowWeights[k]) : a;
    }

    // Value of column j: x[j] for owned cells, the halo slot (component
    // `component`) for halo columns.
    VELA_HD T colValue(const T* x, label j, int component = 0) const {
        return j < addr.nCells ? x[j] : static_cast<T>(addr.halo[component * addr.nHalo + j - addr.nCells]);
    }

    // Row-times-vector without the diagonal: sum_k a_ck x_k (halo columns
    // read the halo, see LduAddressing::updateHalo).
    VELA_HD T rowOffDiagProduct(label c, const T* x) const {
        T s = 0;
        if (addr.halo) {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) {
                s += rowCoeff(k) * colValue(x, addr.rowCols[k]);
            }
        } else if (rowValues) {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) s += rowValues[k] * x[addr.rowCols[k]];
        } else if (addr.rowWeights) {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) {
                s += offDiag(addr.rowEntries[k]) * static_cast<T>(addr.rowWeights[k]) * x[addr.rowCols[k]];
            }
        } else {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) {
                s += offDiag(addr.rowEntries[k]) * x[addr.rowCols[k]];
            }
        }
        return s;
    }
    // rowOffDiagProduct of v with v[i] = coarse[agg[i]] (the prolongation of
    // coarse), without forming v: the same products in the same order. Not
    // for rows with halo columns.
    VELA_HD T rowOffDiagProductOf(label c, const T* coarse, const label* agg) const {
        T s = 0;
        if (rowValues) {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k)
                s += rowValues[k] * coarse[agg[addr.rowCols[k]]];
        } else if (addr.rowWeights) {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) {
                s += offDiag(addr.rowEntries[k]) * static_cast<T>(addr.rowWeights[k]) * coarse[agg[addr.rowCols[k]]];
            }
        } else {
            for (label k = addr.rowOffsets[c]; k < addr.rowOffsets[c + 1]; ++k) {
                s += offDiag(addr.rowEntries[k]) * coarse[agg[addr.rowCols[k]]];
            }
        }
        return s;
    }
};

using LduMatrixView = LduMatrixViewT<scalar>;

// Square sparse matrix in OpenFOAM lduMatrix layout. Coefficients live in
// backend memory (device memory in CUDA builds). A matrix is symmetric
// until lower() is requested for writing, at which point a separate lower
// array is created from upper (OpenFOAM semantics).
//
// With interface entries (coupled patches), upper and lower have
// addressing().nCoeffs() entries: upper[nFaces + i] is the coefficient of
// coupled face i in its own row; lower[nFaces + i] is the coefficient the
// face's ghost row would have, which no row uses but negSumDiag() reads
// (column-sum semantics, as for an internal face).
class LduMatrix {
public:
    LduMatrix() = default;
    explicit LduMatrix(const LduAddressing& addr);
    // Allocates without zeroing: the caller sets every diag() and upper()
    // entry before reading them (lets FvMatrix zero all its arrays in one
    // kernel).
    struct Unset {};
    LduMatrix(const LduAddressing& addr, Unset);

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
    Span<scalar> upper() {
        rowValuesValid_ = ellValuesValid_ = false;
        return upper_.span();
    }
    Span<scalar> lower();

    // Fills the row-ordered copy of the off-diagonal coefficients that
    // view() then exposes as rowValues (one kernel; worth it before several
    // sweeps or products with the same coefficients). Mutable access to
    // upper() or lower() drops it again.
    void cacheRowValues() const;
    // cacheRowValues() plus the colour-ordered (sliced ELLPACK) copy of the
    // coefficients used by multicolour Gauss-Seidel sweeps, see
    // Coloring::ellSrc. Builds the colouring if needed (not while a graph
    // is recorded). sweepValues() is null until then.
    void cacheSweepValues() const;
    const scalar* sweepValues() const { return ellValuesValid_ ? ellValues_.data() : nullptr; }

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
    // OpenFOAM v2412 overset fluxCorrection: oversetFvPatchField's
    // updateInterfaceMatrix changes the multiplied vector in place after
    // every product (Amul, residual). Set only by the overset solve.
    void setPsiAdjust(std::function<void(scalar*)> f) { psiAdjust_ = std::move(f); }
    bool hasPsiAdjust() const { return static_cast<bool>(psiAdjust_); }
    // y = A^T x
    void Tmul(Span<scalar> y, Span<const scalar> x) const;
    // r = b - A x
    void residual(Span<scalar> r, Span<const scalar> x, Span<const scalar> b) const;
    // s[c] = sum_j A_cj (row sums)
    void sumA(Span<scalar> s) const;
    // H(x)[c] = -sum_k a_ck x_k  (off-diagonal product, OpenFOAM H operator sign)
    void H(Span<scalar> h, Span<const scalar> x) const;

    LduMatrixView view() const;

    // Affine coupling (OpenFOAM's jump cyclics): the solver works on
    // A x = b with the jump folded into b, but OpenFOAM's A x of the solved
    // field carries the jump term d (and its source does not), so the
    // residual normalisation adds d to both A x and b. Device array of
    // nCells, or null; set only around a solve.
    void setNormShift(const scalar* d) { normShift_ = d; }
    const scalar* normShift() const { return normShift_; }
    // Interface rows of sumA() (the residual normalisation): OpenFOAM's
    // lduMatrix::sumA subtracts the interface boundary coefficients whatever
    // sign the interface's own row products use, and v1912's generic
    // finite-area processor interface adds them. With this set, sumA() skips
    // the interface entries and adds d[c] instead. Device array of nCells,
    // or null; set only around a solve.
    void setSumAInterfaces(const scalar* d) { sumAInterfaces_ = d; }
    // v2412 `norm none` of the solved field: the residual normalisation
    // factor is 1. Set only around a solve.
    void setNoNorm(bool v) { noNorm_ = v; }
    bool noNorm() const { return noNorm_; }

private:
    std::function<void(scalar*)> psiAdjust_;
    const LduAddressing* addr_ = nullptr;
    const scalar* normShift_ = nullptr;
    const scalar* sumAInterfaces_ = nullptr;
    bool asymmetric_ = false;
    bool noNorm_ = false;
    Array<scalar> diag_, upper_, lower_;
    mutable Array<scalar> rowValues_;
    mutable bool rowValuesValid_ = false;
    mutable Array<scalar> ellValues_;
    mutable bool ellValuesValid_ = false;
};

}  // namespace vela::linalg
