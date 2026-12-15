// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/preconditioners.hpp"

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
            });
    }
}

std::vector<const void*> MulticolorDILUPreconditioner::graphKey() const {
    const LduMatrixView M = A_->view();
    return {this, rDinv_.data(), &A_->addressing(), M.diag, M.upper, M.lower, M.rowValues};
}

void MulticolorDILUPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const {
    const Coloring& col = A_->addressing().coloring();
    const LduMatrixView M = A_->view();
    const label* color = col.color.data();
    const label* cells = col.cells.data();
    const scalar* rDinv = rDinv_.data();
    scalar* pw = w.data();
    const scalar* pr = r.data();

    // Forward: (D* + L) y = r
    for (label k = 0; k < col.nColors; ++k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                scalar s = pr[c];
                for (label q = M.addr.rowOffsets[c]; q < M.addr.rowOffsets[c + 1]; ++q) {
                    if (M.addr.isInterfaceEntry(M.addr.rowEntries[q])) continue;
                    const label j = M.addr.rowCols[q];
                    if (color[j] < k) s -= M.rowCoeff(q) * pw[j];
                }
                pw[c] = rDinv[c] * s;
            });
    }
    // Backward: (I + D*^{-1} U) w = y
    for (label k = col.nColors - 2; k >= 0; --k) {
        const label start = col.hostOffsets[k];
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                scalar s = 0;
                for (label q = M.addr.rowOffsets[c]; q < M.addr.rowOffsets[c + 1]; ++q) {
                    if (M.addr.isInterfaceEntry(M.addr.rowEntries[q])) continue;
                    const label j = M.addr.rowCols[q];
                    if (color[j] > k) s += M.rowCoeff(q) * pw[j];
                }
                pw[c] -= rDinv[c] * s;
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

}  // namespace vela::linalg
