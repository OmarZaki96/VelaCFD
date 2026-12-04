// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/ldu_matrix.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

LduMatrix::LduMatrix(const LduAddressing& addr) : addr_(&addr), diag_(addr.nCells()), upper_(addr.nCoeffs()) {
    setZero();
}

LduMatrix LduMatrix::clone() const {
    LduMatrix m;
    m.addr_ = addr_;
    m.asymmetric_ = asymmetric_;
    m.diag_ = diag_.clone();
    m.upper_ = upper_.clone();
    if (asymmetric_) m.lower_ = lower_.clone();
    return m;
}

Span<scalar> LduMatrix::lower() {
    rowValuesValid_ = ellValuesValid_ = false;
    if (!asymmetric_) {
        lower_ = upper_.clone();
        asymmetric_ = true;
    }
    return lower_.span();
}

Span<const scalar> LduMatrix::diag() const { return diag_.cspan(); }
Span<const scalar> LduMatrix::upper() const { return upper_.cspan(); }
Span<const scalar> LduMatrix::lower() const { return asymmetric_ ? lower_.cspan() : upper_.cspan(); }

void LduMatrix::setZero() {
    rowValuesValid_ = ellValuesValid_ = false;
    fill(diag_.span(), 0);
    fill(upper_.span(), 0);
    if (asymmetric_) fill(lower_.span(), 0);
}

LduMatrixView LduMatrix::view() const {
    LduMatrixView v;
    v.addr = addr_->view();
    v.diag = diag_.data();
    v.upper = upper_.data();
    v.lower = asymmetric_ ? lower_.data() : upper_.data();
    v.rowValues = rowValuesValid_ ? rowValues_.data() : nullptr;
    return v;
}

void LduMatrix::cacheRowValues() const {
    if (rowValuesValid_) return;
    if (rowValues_.size() != addr_->nEntries()) rowValues_ = Array<scalar>(addr_->nEntries());
    LduMatrixView A = view();
    scalar* rv = rowValues_.data();
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) rv[k] = A.rowCoeff(k);
        });
    rowValuesValid_ = true;
}

void LduMatrix::cacheSweepValues() const {
    cacheRowValues();
    if (ellValuesValid_) return;
    const Coloring& col = addr_->coloring();
    if (ellValues_.size() != col.nEll) ellValues_ = Array<scalar>(col.nEll);
    const scalar* rv = rowValues_.data();
    const label* src = col.ellSrc.data();
    scalar* ev = ellValues_.data();
    parallel_for(col.nEll, VELA_LAMBDA(label q) { ev[q] = src[q] >= 0 ? rv[src[q]] : scalar(0); });
    ellValuesValid_ = true;
}

void LduMatrix::negSumDiag() {
    // Gather form of diag[l] -= lower[f]; diag[u] -= upper[f]: row c is
    // the owner of upper entries (subtract the face's lower coefficient)
    // and the neighbour of lower entries (subtract upper). Interface entries
    // subtract their face's lower coefficient from their own row, as the
    // owner side of an internal face (the ghost side has no row); entries of
    // a face with several donors share it by their weights.
    const LduMatrixView A = view();
    scalar* d = diag_.data();
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                const label e = A.addr.rowEntries[k];
                s += e >= 0 ? A.lower[e] * A.addr.rowWeight(k) : A.upper[~e];
            }
            d[c] -= s;
        });
}

void LduMatrix::Amul(Span<scalar> y, Span<const scalar> x) const {
    const LduMatrixView A = view();
    scalar* py = y.data();
    const scalar* px = x.data();
    addr_->updateHalo(px);
    parallel_for(A.addr.nCells, VELA_LAMBDA(label c) { py[c] = A.diag[c] * px[c] + A.rowOffDiagProduct(c, px); });
}

void LduMatrix::Tmul(Span<scalar> y, Span<const scalar> x) const {
    if (addr_->hasInterfaces()) throw std::logic_error("LduMatrix::Tmul: not available with interface entries");
    // (A^T)_cj = A_jc: swap the roles of upper and lower.
    LduMatrixView A = view();
    const scalar* up = A.upper;
    A.upper = A.lower;
    A.lower = up;
    A.rowValues = nullptr;  // row values are those of A, not A^T
    scalar* py = y.data();
    const scalar* px = x.data();
    parallel_for(A.addr.nCells, VELA_LAMBDA(label c) { py[c] = A.diag[c] * px[c] + A.rowOffDiagProduct(c, px); });
}

void LduMatrix::residual(Span<scalar> r, Span<const scalar> x, Span<const scalar> b) const {
    const LduMatrixView A = view();
    scalar* pr = r.data();
    const scalar* px = x.data();
    const scalar* pb = b.data();
    addr_->updateHalo(px);
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) { pr[c] = pb[c] - A.diag[c] * px[c] - A.rowOffDiagProduct(c, px); });
}

void LduMatrix::sumA(Span<scalar> s) const {
    const LduMatrixView A = view();
    scalar* ps = s.data();
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            scalar t = A.diag[c];
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) t += A.rowCoeff(k);
            ps[c] = t;
        });
}

void LduMatrix::H(Span<scalar> h, Span<const scalar> x) const {
    const LduMatrixView A = view();
    scalar* ph = h.data();
    const scalar* px = x.data();
    addr_->updateHalo(px);
    parallel_for(A.addr.nCells, VELA_LAMBDA(label c) { ph[c] = -A.rowOffDiagProduct(c, px); });
}

}  // namespace vela::linalg
