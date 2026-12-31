// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/ldu_matrix.hpp"

#include <cstdlib>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

LduMatrix::LduMatrix(const LduAddressing& addr) : addr_(&addr), diag_(addr.nCells()), upper_(addr.nCoeffs()) {
    setZero();
}

LduMatrix::LduMatrix(const LduAddressing& addr, Unset) : addr_(&addr), diag_(addr.nCells()), upper_(addr.nCoeffs()) {}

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
    const mem::MemOwner memOwner_("sweep caches");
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

namespace {
// Whether a smoothed matrix also keeps a row-ordered copy of its
// coefficients next to the colour-ordered one. The row products then read
// that copy instead of computing offDiag * weight per entry (rowCoeff, the
// same value either way): about 2.5% of a CPU step on motorBike, but a
// second copy of every smoothed matrix. GPU builds keep the one copy
// (VELA_SWEEP_ROW_COPY=1 keeps both, to measure the difference).
bool keepRowSweepCopy() {
#if defined(VELA_ENABLE_CUDA)
    static const bool keep = [] {
        const char* e = std::getenv("VELA_SWEEP_ROW_COPY");
        return e && std::string(e) == "1";
    }();
    return keep;
#else
    return true;
#endif
}
}  // namespace

void LduMatrix::cacheSweepValues() const {
    const mem::MemOwner memOwner_("sweep caches");
    const bool keepRow = keepRowSweepCopy();
    if (ellValuesValid_) {
        if (keepRow) cacheRowValues();
        return;
    }
    const Coloring& col = addr_->coloring();
    if (ellValues_.size() != col.nEll) {
        ellValues_ = Array<scalar>(col.nEll);
        fill(ellValues_.span(), 0);  // padding elements, never written again
    }
    scalar* ev = ellValues_.data();
    if (rowValuesValid_) {
        // Entry e of position p is row entry rowOffsets[cells[p]] + e.
        const scalar* rv = rowValues_.data();
        const label* ro = addr_->view().rowOffsets;
        const label* cells = col.cells.data();
        const label* es = col.ellStart.data();
        const label* el = col.ellLen.data();
        parallel_for(
            static_cast<label>(col.cells.size()), VELA_LAMBDA(label p) {
                const label k0 = ro[cells[p]];
                label q = es[p];
                const label len = el[p];
                for (label e = 0; e < len; ++e, q += Coloring::ellSlice) ev[q] = rv[k0 + e];
            });
        ellValuesValid_ = true;
        return;
    }
    if (!keepRow) {
        // Only the colour-ordered copy (see keepRowSweepCopy).
        const LduMatrixView A = view();  // rowValues not valid: raw coefficients
        const label* cells = col.cells.data();
        const label* es = col.ellStart.data();
        const label* el = col.ellLen.data();
        parallel_for(
            A.addr.nCells, VELA_LAMBDA(label p) {
                const label k0 = A.addr.rowOffsets[cells[p]];
                label q = es[p];
                const label len = el[p];
                for (label e = 0; e < len; ++e, q += Coloring::ellSlice) ev[q] = A.rowCoeff(k0 + e);
            });
        ellValuesValid_ = true;
        return;
    }
    // Both caches in one pass over the rows in colour order: each
    // coefficient is computed once (as rowCoeff computes it) and stored in
    // its row entry and its colour-ordered element.
    if (rowValues_.size() != addr_->nEntries()) rowValues_ = Array<scalar>(addr_->nEntries());
    const LduMatrixView A = view();  // rowValues not valid yet: raw coefficients
    scalar* rv = rowValues_.data();
    const label* cells = col.cells.data();
    const label* es = col.ellStart.data();
    const label* el = col.ellLen.data();
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label p) {
            const label k0 = A.addr.rowOffsets[cells[p]];
            label q = es[p];
            const label len = el[p];
            for (label e = 0; e < len; ++e, q += Coloring::ellSlice) {
                const scalar a = A.rowCoeff(k0 + e);
                rv[k0 + e] = a;
                ev[q] = a;
            }
        });
    rowValuesValid_ = ellValuesValid_ = true;
}

void LduMatrix::negSumDiag() {
    // Gather form of diag[l] -= lower[f]; diag[u] -= upper[f]: row c is
    // the owner of upper entries (subtract the face's lower coefficient)
    // and the neighbour of lower entries (subtract upper). Interface entries
    // subtract their face's lower coefficient from their own row, as the
    // owner side of an internal face (the ghost side has no row); entries of
    // a face with several donors share it by their weights (rowDiagShare).
    const LduMatrixView A = view();
    scalar* d = diag_.data();
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                const label e = A.addr.rowEntries[k];
                s += e >= 0 ? A.lower[e] * A.addr.rowDiagShare(k) : A.upper[~e];
            }
            d[c] -= s;
        });
}

// Row products of a matrix with halo columns (decomposed runs): the halo
// exchange of x is posted, the rows without halo columns are computed while
// it is in flight, then the rows that read the halo. Each row is computed
// exactly as in one pass, so the results do not change.
namespace {
template <class F>
void rowsOverlapped(const LduAddressing& a, const scalar* x, F f) {
    if (a.nHalo() == 0) {
        parallel_for(a.nCells(), f);
        return;
    }
    a.startHalo(x);
    const Span<const label> in = a.interiorRows(), out = a.haloRows();
    const label* pin = in.data();
    const label* pout = out.data();
    if (in.size() > 0) parallel_for(static_cast<label>(in.size()), VELA_LAMBDA(label i) { f(pin[i]); });
    a.finishHalo();
    if (out.size() > 0) parallel_for(static_cast<label>(out.size()), VELA_LAMBDA(label i) { f(pout[i]); });
}

struct AmulRow {
    LduMatrixView A;
    scalar* y;
    const scalar* x;
    VELA_HD void operator()(label c) const { y[c] = A.diag[c] * x[c] + A.rowOffDiagProduct(c, x); }
};
struct ResidualRow {
    LduMatrixView A;
    scalar* r;
    const scalar* x;
    const scalar* b;
    VELA_HD void operator()(label c) const { r[c] = b[c] - A.diag[c] * x[c] - A.rowOffDiagProduct(c, x); }
};
struct HRow {
    LduMatrixView A;
    scalar* h;
    const scalar* x;
    VELA_HD void operator()(label c) const { h[c] = -A.rowOffDiagProduct(c, x); }
};
}  // namespace

void LduMatrix::Amul(Span<scalar> y, Span<const scalar> x) const {
    rowsOverlapped(*addr_, x.data(), AmulRow{view(), y.data(), x.data()});
    if (psiAdjust_) psiAdjust_(const_cast<scalar*>(x.data()));
}

void LduMatrix::Tmul(Span<scalar> y, Span<const scalar> x) const {
    // (A^T)_cj = A_jc: swap the roles of upper and lower. An interface
    // entry then reads lower[nFaces + i], the coefficient of the face's
    // ghost row, which is what OpenFOAM's Tmul takes across the interface
    // (interfaceIntCoeffs: the neighbour row's coefficient of this cell).
    LduMatrixView A = view();
    const scalar* up = A.upper;
    A.upper = A.lower;
    A.lower = up;
    A.rowValues = nullptr;  // row values are those of A, not A^T
    rowsOverlapped(*addr_, x.data(), AmulRow{A, y.data(), x.data()});
}

void LduMatrix::residual(Span<scalar> r, Span<const scalar> x, Span<const scalar> b) const {
    rowsOverlapped(*addr_, x.data(), ResidualRow{view(), r.data(), x.data(), b.data()});
    if (psiAdjust_) psiAdjust_(const_cast<scalar*>(x.data()));
}

void LduMatrix::sumA(Span<scalar> s) const {
    const LduMatrixView A = view();
    scalar* ps = s.data();
    if (const scalar* iface = sumAInterfaces_) {
        parallel_for(
            A.addr.nCells, VELA_LAMBDA(label c) {
                scalar t = A.diag[c];
                for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k)
                    if (!A.addr.isInterfaceEntry(A.addr.rowEntries[k])) t += A.rowCoeff(k);
                ps[c] = t + iface[c];
            });
        return;
    }
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            scalar t = A.diag[c];
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) t += A.rowCoeff(k);
            ps[c] = t;
        });
}

void LduMatrix::H(Span<scalar> h, Span<const scalar> x) const {
    rowsOverlapped(*addr_, x.data(), HRow{view(), h.data(), x.data()});
}

}  // namespace vela::linalg
