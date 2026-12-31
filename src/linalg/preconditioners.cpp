// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/env.hpp"
#include "vela/linalg/preconditioners.hpp"

#include <algorithm>
#include <cstdlib>
#include <string>
#include <stdexcept>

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

    const Coloring& col = A.addressing().diluColoring();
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
    // Each position's earlier-colour entries, then its later-colour ones,
    // in row order (as LduAddressing::diluColoring splits them).
    scalar* dv = diluValues_.data();
    const LduMatrixView V = A.view();
    const scalar* rv = V.rowValues;
    const label* ds = col.diluStart.data();
    const label* dl = col.diluLower.data();
    parallel_for(
        n, VELA_LAMBDA(label p) {
            const label c = cells[p], k = color[c];
            label qLo = ds[p], qUp = ds[p] + dl[p] * Coloring::ellSlice;
            for (label q = V.addr.rowOffsets[c]; q < V.addr.rowOffsets[c + 1]; ++q) {
                if (V.addr.isInterfaceEntry(V.addr.rowEntries[q])) continue;
                const label kj = color[V.addr.rowCols[q]];
                if (kj < k) {
                    dv[qLo] = rv[q];
                    qLo += Coloring::ellSlice;
                } else if (kj > k) {
                    dv[qUp] = rv[q];
                    qUp += Coloring::ellSlice;
                }
            }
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

// ------------------------------------------- sequential DIC/DILU (OpenFOAM)
void SequentialDILUPreconditioner::update(const LduMatrix& A) {
    A_ = &A;
    const label n = A.nCells();
    const label nf = A.addressing().nFaces();
    if (rD_.size() != n) rD_ = Array<scalar>(n);
    if (losortFor_ != A.addressing().id() || losort_.size() != nf) {
        // Faces by neighbour, ties in face order (OpenFOAM's losort).
        const std::vector<label>& up = A.addressing().hostUpper();
        std::vector<label> count(static_cast<std::size_t>(n) + 1, 0), order(static_cast<std::size_t>(nf));
        for (label f = 0; f < nf; ++f) ++count[static_cast<std::size_t>(up[f]) + 1];
        for (label c = 0; c < n; ++c) count[c + 1] += count[c];
        for (label f = 0; f < nf; ++f) order[static_cast<std::size_t>(count[up[f]]++)] = f;
        losort_.assign(order);
        losortFor_ = A.addressing().id();
    }
    const LduMatrixView M = A.view();
    scalar* rD = rD_.data();
    parallel_for(
        1, VELA_LAMBDA(label) {
            for (label c = 0; c < M.addr.nCells; ++c) rD[c] = M.diag[c];
            for (label f = 0; f < M.addr.nFaces; ++f) {
                const label l = M.addr.lowerAddr[f], u = M.addr.upperAddr[f];
                rD[u] -= M.upper[f] * M.lower[f] / rD[l];
            }
            for (label c = 0; c < M.addr.nCells; ++c) rD[c] = scalar(1) / rD[c];
        });
}

void SequentialDILUPreconditioner::sweep(Span<scalar> w, Span<const scalar> r, bool transposed) const {
    const LduMatrixView M = A_->view();
    const scalar* rD = rD_.data();
    const label* lo = losort_.data();
    scalar* pw = w.data();
    const scalar* pr = r.data();
    // OpenFOAM's orders: DILU forward in neighbour (losort) order with the
    // lower coefficients, backward in reverse face order with the upper
    // ones; transposed, forward in face order with the upper ones and
    // backward in reverse neighbour order with the lower ones. DIC: both
    // in face order.
    const scalar* fwd = transposed ? M.upper : M.lower;
    const scalar* bwd = transposed ? M.lower : M.upper;
    const bool fwdLosort = !symmetric_ && !transposed;
    const bool bwdLosort = !symmetric_ && transposed;
    parallel_for(
        1, VELA_LAMBDA(label) {
            for (label c = 0; c < M.addr.nCells; ++c) pw[c] = rD[c] * pr[c];
            for (label k = 0; k < M.addr.nFaces; ++k) {
                const label f = fwdLosort ? lo[k] : k;
                const label u = M.addr.upperAddr[f];
                pw[u] -= rD[u] * fwd[f] * pw[M.addr.lowerAddr[f]];
            }
            for (label k = M.addr.nFaces - 1; k >= 0; --k) {
                const label f = bwdLosort ? lo[k] : k;
                const label l = M.addr.lowerAddr[f];
                pw[l] -= rD[l] * bwd[f] * pw[M.addr.upperAddr[f]];
            }
        });
}

void SequentialDILUPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const { sweep(w, r, false); }
void SequentialDILUPreconditioner::preconditionT(Span<scalar> w, Span<const scalar> r) const { sweep(w, r, true); }

std::vector<const void*> SequentialDILUPreconditioner::graphKey() const {
    const LduMatrixView M = A_->view();
    return {this, rD_.data(), losort_.data(), &A_->addressing(), M.diag, M.upper, M.lower};
}

namespace {
// VELA_NATURAL_DIC: "1" forces OpenFOAM's natural order, "0" the
// multicolour order; unset = natural below naturalDICCells() cells.
int naturalDICSetting() {
    const auto f = env::flag("VELA_NATURAL_DIC");
    if (!f) return -1;
    return *f ? 1 : 0;
}
}  // namespace

label naturalDICCells() {
    // Break-even of the sequential sweep against the threaded multicolour
    // one on 4 CPU threads (pitzDaily, buoyantCavity, multiRegionHeater):
    // about 25k cells. VELA_NATURAL_DIC_CELLS changes it.
    return static_cast<label>(env::integer("VELA_NATURAL_DIC_CELLS", 25000, 0));
}

namespace {
thread_local bool naturalDICDefaultBlocked = false;
}

void blockNaturalDICDefault(bool blocked) { naturalDICDefaultBlocked = blocked; }

bool naturalDICRequested(label nCells) {
#if defined(VELA_ENABLE_CUDA)
    (void)nCells;
    return false;  // GPU builds keep the multicolour order
#else
    const int s = naturalDICSetting();
    if (s >= 0) return s == 1;
    if (naturalDICDefaultBlocked) return false;
    return nCells < naturalDICCells();
#endif
}

bool naturalDICForced() {
#if defined(VELA_ENABLE_CUDA)
    return false;
#else
    return naturalDICSetting() == 1;
#endif
}

label naturalDICBlocks(label nCells) {
    const auto setting = env::raw("VELA_NATURAL_DIC_BLOCKS");
    if (!setting) return 1;
    const std::string& v = *setting;
    const char* e = v.c_str();
    // threads, nN (N >= 1) or a range size N >= 1; anything else is refused.
    {
        const std::string digits = v.size() > 1 && v[0] == 'n' ? v.substr(1) : v;
        const bool number = !digits.empty() && digits.find_first_not_of("0123456789") == std::string::npos &&
                            std::atol(digits.c_str()) >= 1;
        if (v != "threads" && !number)
            throw std::runtime_error("VELA_NATURAL_DIC_BLOCKS=" + v +
                                     ": expected threads, nN (N ranges) or N (cells per range), N >= 1");
    }
#if defined(_OPENMP) && !defined(VELA_ENABLE_CUDA)
    if (v == "threads") return std::max(1, omp_get_max_threads());
#else
    if (v == "threads") return 1;
#endif
    // "nN": N blocks whatever the thread count (results don't depend on it).
    if (v.size() > 1 && v[0] == 'n') return std::max<label>(1, std::min<label>(nCells, std::atol(e + 1)));
    const long size = std::atol(e);
    if (size <= 0) return 1;
    return std::max<label>(1, static_cast<label>((nCells + size - 1) / size));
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
    request_ = naturalDICBlocks(n);
    const label request = request_;
    nBlocks_ = request > 1 ? A.addressing().blockColoring(request, BlockMode::ranges).nBlocks : 1;
    if (nBlocks_ == 1) {
        serial_.update(A);
        return;
    }
    // Host loops: kernels still queued for an automatic graph (the matrix's
    // assembly) run first.
    detail::flushDeferredLaunches();
    const auto& l = A.addressing().hostLower();
    const auto& u = A.addressing().hostUpper();
    const mem::KernelAccess access(false);  // the CPU backend's kernel
    const scalar* d = A.diag().data();
    const scalar* up = A.upper().data();
    const scalar* lo = A.lower().data();
    const BlockColoring& bc = A.addressing().blockColoring(request, BlockMode::ranges);
    const label nb = nBlocks_;
    rD_.assign(d, d + n);
    scalar* rD = rD_.data();
    const label* F = bc.hostBlockFaces.data();
    const label* fo = bc.hostBlockFaceStart.data();
    // The ranges' first cells (as BlockColoring's blockStart, on the host).
    rangeStart_.resize(static_cast<std::size_t>(nBlocks_) + 1);
    for (label b = 0; b <= nBlocks_; ++b) rangeStart_[b] = static_cast<label>(std::int64_t(n) * b / nBlocks_);
    const label* co = rangeStart_.data();
#if defined(_OPENMP)
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(static) if (nb > 1) firstprivate(velaOmpFrame_)
#endif
    for (label bb = 0; bb < nb; ++bb) {
        for (label k = fo[bb]; k < fo[bb + 1]; ++k) {
            const label f = F[k];
            rD[u[f]] -= up[f] * lo[f] / rD[l[f]];
        }
        for (label c = co[bb]; c < co[bb + 1]; ++c) rD[c] = scalar(1) / rD[c];
    }
}

void NaturalDILUPreconditioner::sweep(Span<scalar> w, Span<const scalar> r, const scalar* lower,
                                      const scalar* upper) const {
    detail::flushDeferredLaunches();  // r is written by queued kernels
    const label n = A_->nCells();
    const auto& l = A_->addressing().hostLower();
    const auto& u = A_->addressing().hostUpper();
    scalar* W = w.data();
    const scalar* R = r.data();
    const scalar* rD = rD_.data();
    (void)n;
    const mem::KernelAccess access(false);  // the CPU backend's kernel
    const BlockColoring& bc = A_->addressing().blockColoring(request_, BlockMode::ranges);
    const label nb = bc.nBlocks;
    const label* F = bc.hostBlockFaces.data();
    const label* fo = bc.hostBlockFaceStart.data();
    const label* co = rangeStart_.data();
#if defined(_OPENMP)
    const ::vela::OmpCaseFrame velaOmpFrame_;  // the case's settings (vela ensemble)
#pragma omp parallel for schedule(static) if (nb > 1) firstprivate(velaOmpFrame_)
#endif
    for (label bb = 0; bb < nb; ++bb) {
        for (label c = co[bb]; c < co[bb + 1]; ++c) W[c] = rD[c] * R[c];
        for (label k = fo[bb]; k < fo[bb + 1]; ++k) {
            const label f = F[k];
            W[u[f]] -= rD[u[f]] * lower[f] * W[l[f]];
        }
        for (label k = fo[bb + 1]; k-- > fo[bb];) {
            const label f = F[k];
            W[l[f]] -= rD[l[f]] * upper[f] * W[u[f]];
        }
    }
}

void NaturalDILUPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const {
    if (!natural_) return fallback_.precondition(w, r);
    if (nBlocks_ == 1) return serial_.precondition(w, r);
    sweep(w, r, A_->lower().data(), A_->upper().data());
}

void NaturalDILUPreconditioner::preconditionT(Span<scalar> w, Span<const scalar> r) const {
    if (!natural_) return fallback_.preconditionT(w, r);
    if (nBlocks_ == 1) return serial_.preconditionT(w, r);
    sweep(w, r, A_->upper().data(), A_->lower().data());
}

label blockDICSize() {
    return static_cast<label>(env::integer("VELA_BLOCK_DIC", 0, 0));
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
