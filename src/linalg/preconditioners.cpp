// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/preconditioners.hpp"

#include <cstdlib>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

void NoPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const { copy(w, r); }

void DiagonalPreconditioner::update(const LduMatrix& A) {
    if (rD_.size() != A.nCells()) rD_ = Array<scalar>(A.nCells());
    scalar* rD = rD_.data();
    const scalar* d = A.diag().data();
    parallel_for(A.nCells(), VELA_LAMBDA(label c) { rD[c] = scalar(1) / d[c]; });
}

void DiagonalPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const {
    scalar* pw = w.data();
    const scalar* pr = r.data();
    const scalar* rD = rD_.data();
    parallel_for(w.size(), VELA_LAMBDA(label c) { pw[c] = rD[c] * pr[c]; });
}

void MulticolorDILUPreconditioner::update(const LduMatrix& A) {
    A_ = &A;
    const label n = A.nCells();
    if (rDinv_.size() != n) rDinv_ = Array<scalar>(n);

    const Coloring& col = A.addressing().coloring();
    const LduMatrixView M = A.view();
    const label* color = col.color.data();
    const label* cells = col.cells.data();
    scalar* rDinv = rDinv_.data();
    if (rDinvPos_.size() != n) rDinvPos_ = Array<scalar>(n);
    scalar* rDinvPos = rDinvPos_.data();

    // rD[c] = a_cc - sum_{j earlier colour} a_cj a_jc / rD[j]
    for (label k = 0; k < col.nColors; ++k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                scalar d = M.diag[c];
                for (label q = M.addr.rowOffsets[c]; q < M.addr.rowOffsets[c + 1]; ++q) {
                    const label e = M.addr.rowEntries[q];
                    if (M.addr.isInterfaceEntry(e)) continue;  // as OpenFOAM: no interfaces in ILU
                    const label j = M.addr.rowCols[q];
                    if (color[j] < k) {
                        const scalar acj = M.offDiag(e);
                        const scalar ajc = M.offDiag(~e);  // transposed entry
                        d -= acj * ajc * rDinv[j];
                    }
                }
                rDinv[c] = scalar(1) / d;
                rDinvPos[start + i] = rDinv[c];
            });
    }
    // The coefficients of the split slices, as rowCoeff gives them.
    A.cacheRowValues();
    if (diluValues_.size() != col.nDilu) {
        diluValues_ = Array<scalar>(col.nDilu);
        fill(diluValues_.span(), 0);  // padding, never read
    }
    scalar* dv = diluValues_.data();
    const scalar* rv = A.view().rowValues;
    const label* src = col.diluSrc.data();
    parallel_for(
        col.nDilu, VELA_LAMBDA(label q) {
            if (src[q] >= 0) dv[q] = rv[src[q]];
        });
}

std::vector<const void*> MulticolorDILUPreconditioner::graphKey() const {
    const LduMatrixView M = A_->view();
    return {this,        rDinv_.data(),    &A_->addressing(), M.diag, M.upper, M.lower,
            M.rowValues, rDinvPos_.data(), diluValues_.data()};
}

void MulticolorDILUPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const {
    // Rows of one colour in sliced ELLPACK order (Coloring::diluStart): the
    // same entries in the same order as a row loop over the earlier (later)
    // colours' columns, so the arithmetic is unchanged.
    const Coloring& col = A_->addressing().coloring();
    const label* cells = col.cells.data();
    const label* ds = col.diluStart.data();
    const label* dl = col.diluLower.data();
    const label* du = col.diluUpper.data();
    const label* dc = col.diluCols.data();
    const scalar* dv = diluValues_.data();
    const scalar* rDinv = rDinvPos_.data();
    scalar* pw = w.data();
    const scalar* pr = r.data();
    constexpr label S = Coloring::ellSlice;

    // Forward: (D* + L) y = r
    for (label k = 0; k < col.nColors; ++k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label p = start + i;
                const label c = cells[p];
                scalar s = pr[c];
                label q = ds[p];
                const label nl = dl[p];
                for (label e = 0; e < nl; ++e, q += S) s -= dv[q] * pw[dc[q]];
                pw[c] = rDinv[p] * s;
            });
    }
    // Backward: (I + D*^{-1} U) w = y
    for (label k = col.nColors - 2; k >= 0; --k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label p = start + i;
                const label c = cells[p];
                scalar s = 0;
                label q = ds[p] + dl[p] * S;
                const label nu = du[p];
                for (label e = 0; e < nu; ++e, q += S) s += dv[q] * pw[dc[q]];
                pw[c] -= rDinv[p] * s;
            });
    }
}

void MulticolorDILUPreconditioner::preconditionT(Span<scalar> w, Span<const scalar> r) const {
    const Coloring& col = A_->addressing().coloring();
    const LduMatrixView M = A_->view();
    const label* color = col.color.data();
    const label* cells = col.cells.data();
    const scalar* rDinv = rDinv_.data();
    scalar* pw = w.data();
    const scalar* pr = r.data();

    // As precondition() with each coefficient a_cj replaced by a_jc.
    for (label k = 0; k < col.nColors; ++k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                scalar s = pr[c];
                for (label q = M.addr.rowOffsets[c]; q < M.addr.rowOffsets[c + 1]; ++q) {
                    const label e = M.addr.rowEntries[q];
                    if (M.addr.isInterfaceEntry(e)) continue;
                    const label j = M.addr.rowCols[q];
                    if (color[j] < k) s -= M.offDiag(~e) * pw[j];
                }
                pw[c] = rDinv[c] * s;
            });
    }
    for (label k = col.nColors - 2; k >= 0; --k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                scalar s = 0;
                for (label q = M.addr.rowOffsets[c]; q < M.addr.rowOffsets[c + 1]; ++q) {
                    const label e = M.addr.rowEntries[q];
                    if (M.addr.isInterfaceEntry(e)) continue;
                    const label j = M.addr.rowCols[q];
                    if (color[j] > k) s += M.offDiag(~e) * pw[j];
                }
                pw[c] -= rDinv[c] * s;
            });
    }
}

void gaussSeidelSweep(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, bool forward) {
    const Coloring& col = A.addressing().coloring();
    const LduMatrixView M = A.view();
    const label* cells = col.cells.data();
    scalar* px = x.data();
    const scalar* pb = b.data();
    // Halo values stay those of the start of the sweep (other ranks sweep
    // concurrently).
    A.addressing().updateHalo(px);
    for (label kk = 0; kk < col.nColors; ++kk) {
        const label k = forward ? kk : col.nColors - 1 - kk;
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                px[c] = (pb[c] - M.rowOffDiagProduct(c, px)) / M.diag[c];
            });
    }
}

void jacobiSweep(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, scalar omega, Span<scalar> tmp) {
    const LduMatrixView M = A.view();
    scalar* px = x.data();
    scalar* pt = tmp.data();
    const scalar* pb = b.data();
    A.addressing().updateHalo(px);
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) {
            pt[c] = px[c] + omega * (pb[c] - M.diag[c] * px[c] - M.rowOffDiagProduct(c, px)) / M.diag[c];
        });
    copy(x, tmp);
}

bool naturalDICRequested() {
    const char* e = std::getenv("VELA_NATURAL_DIC");
    return e && *e && std::string(e) != "0";
}

bool NaturalDILUPreconditioner::usable(const LduMatrix& A) {
#if defined(VELA_ENABLE_CUDA)
    (void)A;
    return false;
#else
    const auto& l = A.addressing().hostLower();
    const auto& u = A.addressing().hostUpper();
    for (std::size_t f = 0; f < l.size(); ++f)
        if (!(l[f] < u[f]) || (f > 0 && l[f] < l[f - 1])) return false;
    return true;
#endif
}

void NaturalDILUPreconditioner::update(const LduMatrix& A) {
    A_ = &A;
    if (checkedId_ != A.addressing().id()) {
        checkedId_ = A.addressing().id();
        natural_ = usable(A);
    }
    if (!natural_) {
        fallback_.update(A);
        return;
    }
    const label n = A.nCells();
    const auto& l = A.addressing().hostLower();
    const auto& u = A.addressing().hostUpper();
    const scalar* d = A.diag().data();
    const scalar* up = A.upper().data();
    const scalar* lo = A.lower().data();
    rD_.assign(d, d + n);
    for (std::size_t f = 0; f < l.size(); ++f) rD_[u[f]] -= up[f] * lo[f] / rD_[l[f]];
    for (label c = 0; c < n; ++c) rD_[c] = scalar(1) / rD_[c];
}

void NaturalDILUPreconditioner::sweep(Span<scalar> w, Span<const scalar> r, const scalar* lower,
                                      const scalar* upper) const {
    const label n = A_->nCells();
    const auto& l = A_->addressing().hostLower();
    const auto& u = A_->addressing().hostUpper();
    scalar* W = w.data();
    const scalar* R = r.data();
    const scalar* rD = rD_.data();
    for (label c = 0; c < n; ++c) W[c] = rD[c] * R[c];
    const std::size_t nf = l.size();
    for (std::size_t f = 0; f < nf; ++f) W[u[f]] -= rD[u[f]] * lower[f] * W[l[f]];
    for (std::size_t f = nf; f-- > 0;) W[l[f]] -= rD[l[f]] * upper[f] * W[u[f]];
}

void NaturalDILUPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const {
    if (!natural_) return fallback_.precondition(w, r);
    sweep(w, r, A_->lower().data(), A_->upper().data());
}

void NaturalDILUPreconditioner::preconditionT(Span<scalar> w, Span<const scalar> r) const {
    if (!natural_) return fallback_.preconditionT(w, r);
    sweep(w, r, A_->upper().data(), A_->lower().data());
}

label blockDICSize() {
    const char* e = std::getenv("VELA_BLOCK_DIC");
    return e && *e ? std::max<label>(static_cast<label>(std::atol(e)), 0) : label(0);
}

void BlockColoredDILUPreconditioner::update(const LduMatrix& A) {
    A_ = &A;
    const label n = A.nCells();
    if (rDinv_.size() != n) rDinv_ = Array<scalar>(n);
    const BlockColoring& bc = A.addressing().blockColoring(blockSize_);
    const LduMatrixView M = A.view();
    const label nE = bc.entCol.size();
    if (coef_.size() != nE) {
        coef_ = Array<scalar>(nE);
        coefT_ = Array<scalar>(nE);
    }
    const label* er = bc.entRow.data();
    scalar* cf = coef_.data();
    scalar* ct = coefT_.data();
    parallel_for(
        nE, VELA_LAMBDA(label k) {
            const label e = M.addr.rowEntries[er[k]];
            cf[k] = M.offDiag(e);
            ct[k] = M.offDiag(~e);
        });
    const label* start = bc.blockStart.data();
    const label* cells = bc.cells.data();
    const label* es = bc.entStart.data();
    const label* us = bc.upperStart.data();
    const label* ec = bc.entCol.data();
    const label* rank = bc.rank.data();
    scalar* rDinv = rDinv_.data();
    // rD[p] = a_cc - sum_{j earlier} a_cj a_jc / rD[j], block by block.
    for (label k = 0; k < bc.nColors; ++k) {
        const label b0 = bc.hostColorStart[k];
        parallel_for(
            bc.hostColorStart[k + 1] - b0, VELA_LAMBDA(label i) {
                const label b = b0 + i;
                for (label p = start[b]; p < start[b + 1]; ++p) {
                    scalar d = M.diag[cells[p]];
                    for (label q = es[p]; q < us[p]; ++q) d -= cf[q] * ct[q] * rDinv[rank[ec[q]]];
                    rDinv[p] = scalar(1) / d;
                }
            });
    }
}

std::vector<const void*> BlockColoredDILUPreconditioner::graphKey() const {
    const BlockColoring& bc = A_->addressing().blockColoring(blockSize_);
    return {this, rDinv_.data(), coef_.data(), coefT_.data(), &A_->addressing(), bc.cells.data()};
}

void BlockColoredDILUPreconditioner::sweep(Span<scalar> w, Span<const scalar> r, bool transposed) const {
    const BlockColoring& bc = A_->addressing().blockColoring(blockSize_);
    const label* start = bc.blockStart.data();
    const label* cells = bc.cells.data();
    const label* es = bc.entStart.data();
    const label* us = bc.upperStart.data();
    const label* ec = bc.entCol.data();
    const scalar* cf = transposed ? coefT_.data() : coef_.data();
    const scalar* rDinv = rDinv_.data();
    scalar* pw = w.data();
    const scalar* pr = r.data();
    // Forward: (D* + L) y = r, earlier positions first.
    for (label k = 0; k < bc.nColors; ++k) {
        const label b0 = bc.hostColorStart[k];
        parallel_for(
            bc.hostColorStart[k + 1] - b0, VELA_LAMBDA(label i) {
                const label b = b0 + i;
                for (label p = start[b]; p < start[b + 1]; ++p) {
                    scalar s = pr[cells[p]];
                    for (label q = es[p]; q < us[p]; ++q) s -= cf[q] * pw[ec[q]];
                    pw[cells[p]] = rDinv[p] * s;
                }
            });
    }
    // Backward: (I + D*^{-1} U) w = y, later positions first.
    for (label k = bc.nColors - 1; k >= 0; --k) {
        const label b0 = bc.hostColorStart[k];
        parallel_for(
            bc.hostColorStart[k + 1] - b0, VELA_LAMBDA(label i) {
                const label b = b0 + i;
                for (label p = start[b + 1] - 1; p >= start[b]; --p) {
                    scalar s = 0;
                    for (label q = us[p]; q < es[p + 1]; ++q) s += cf[q] * pw[ec[q]];
                    pw[cells[p]] -= rDinv[p] * s;
                }
            });
    }
}

void BlockColoredDILUPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const { sweep(w, r, false); }

void BlockColoredDILUPreconditioner::preconditionT(Span<scalar> w, Span<const scalar> r) const { sweep(w, r, true); }

}  // namespace vela::linalg
