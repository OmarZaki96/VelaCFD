// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/krylov.hpp"

#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "detail.hpp"
#include "device_loop.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

using detail::cspan;
using detail::ensureSize;

namespace {

// Dot product over all processes of a decomposed run.
scalar gdot(Span<const scalar> x, Span<const scalar> y) {
    scalar d = dot(x, y);
    globalSumInPlace(&d);
    return d;
}

// x += a*p; r -= a*q; returns sum|r|. One fused kernel + reduction.
scalar updateAndResidual(Span<scalar> x, Span<scalar> r, scalar a, Span<const scalar> p, Span<const scalar> q) {
    scalar* px = x.data();
    scalar* pr = r.data();
    const scalar* pp = p.data();
    const scalar* pq = q.data();
    return parallel_sum_global<scalar>(
        x.size(), VELA_LAMBDA(label i) {
            px[i] += a * pp[i];
            const scalar ri = pr[i] - a * pq[i];
            pr[i] = ri;
            return ri < 0 ? -ri : ri;
        });
}

// Up to three systems sharing the off-diagonal coefficients of a matrix.
constexpr int maxComponents = 3;

struct Components {
    scalar* x[maxComponents] = {};
    const scalar* b[maxComponents] = {};
    const scalar* diag[maxComponents] = {};
    const int* active = nullptr;  // backend memory: component still iterating
    int n = 0;
    int unused = 0;  // no padding bytes (see Word in exec.hpp)
};

struct Mags {
    scalar v[maxComponents] = {};
    VELA_HD Mags operator+(const Mags& o) const {
        Mags r;
        for (int d = 0; d < maxComponents; ++d) r.v[d] = v[d] + o.v[d];
        return r;
    }
};

// Off-diagonal row products of all active components, accumulated in the
// order of LduMatrixView::rowOffDiagProduct.
VELA_HD inline void rowOffDiagProducts(const LduMatrixView& M, const Components& C, label c,
                                       scalar (&s)[maxComponents]) {
    for (int d = 0; d < maxComponents; ++d) s[d] = 0;
    for (label k = M.addr.rowOffsets[c]; k < M.addr.rowOffsets[c + 1]; ++k) {
        const scalar a = M.rowCoeff(k);
        const label j = M.addr.rowCols[k];
        for (int d = 0; d < C.n; ++d) {
            if (C.active[d]) s[d] += a * M.colValue(C.x[d], j, d);
        }
    }
}

// Halo of every component (component d in halo slot block d; C.active is
// device memory, so converged components are exchanged too).
static_assert(maxComponents <= LduAddressing::maxHaloComponents, "halo slots per component");
void updateHalos(const LduMatrix& A, const Components& C) {
    for (int d = 0; d < C.n; ++d) A.addressing().updateHalo(C.x[d], d);
}

// One colour of a Gauss-Seidel sweep over the colour-ordered (sliced
// ELLPACK) coefficients, for N components. The components' active flags
// are read once per row: read inside the loop they had to be reloaded
// after every store through x, which may alias them.
template <int N>
void ellSweep(label n, label start, const label* cells, const Coloring& col, const scalar* ev, const LduMatrixView M,
              const Components C) {
    const label* es = col.ellStart.data();
    const label* el = col.ellLen.data();
    const label* ec = col.ellCols.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label p = start + i;
            const label c = cells[p];
            bool act[N];
            for (int d = 0; d < N; ++d) act[d] = C.active[d] != 0;
            scalar s[N] = {};
            label q = es[p];
            const label len = el[p];
            for (label e = 0; e < len; ++e, q += Coloring::ellSlice) {
                const scalar a = ev[q];
                const label j = ec[q];
                for (int d = 0; d < N; ++d) {
                    if (act[d]) s[d] += a * M.colValue(C.x[d], j, d);
                }
            }
            for (int d = 0; d < N; ++d) {
                if (act[d]) C.x[d][c] = (C.b[d][c] - s[d]) / C.diag[d][c];
            }
        });
}

void gaussSeidelSweepComponents(const LduMatrix& A, const Components& C, bool forward) {
    updateHalos(A, C);
    const Coloring& col = A.addressing().coloring();
    const LduMatrixView M = A.view();
    const label* cells = col.cells.data();
    const scalar* ev = A.sweepValues();
    for (label kk = 0; kk < col.nColors; ++kk) {
        const label k = forward ? kk : col.nColors - 1 - kk;
        const label start = col.hostOffsets[k];
        if (ev) {
            // Colour-ordered coefficients (same entries, same order).
            const label nk = col.hostOffsets[k + 1] - start;
            switch (C.n) {
                case 1:
                    ellSweep<1>(nk, start, cells, col, ev, M, C);
                    break;
                case 2:
                    ellSweep<2>(nk, start, cells, col, ev, M, C);
                    break;
                default:
                    ellSweep<3>(nk, start, cells, col, ev, M, C);
                    break;
            }
            continue;
        }
        parallel_for(
            col.hostOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                scalar s[maxComponents];
                rowOffDiagProducts(M, C, c, s);
                for (int d = 0; d < C.n; ++d) {
                    if (C.active[d]) C.x[d][c] = (C.b[d][c] - s[d]) / C.diag[d][c];
                }
            });
    }
}

// Gauss-Seidel sweep in natural cell order (OpenFOAM's order), one cell
// after another on the host: the CPU default (VELA_NATURAL_DIC=0 turns it off). Converges
// like OpenFOAM's GaussSeidel/symGaussSeidel; the default colour order
// needs about twice the sweeps on structured meshes.
//
// OpenFOAM's sweeps take the coupled-patch (cyclic, AMI, processor)
// neighbour values from the start of the sweep: bPrime gets the interface
// contributions once, then the forward (and, for symGaussSeidel, the
// backward) pass runs over the internal faces only. x0 holds that start
// value of each component for the interface entries (null: no interface
// entries with columns in this mesh); the halo is filled once by the caller.
void naturalSweepComponents(const LduMatrix& A, const Components& C, bool forward, const scalar* const* x0) {
    const LduMatrixView M = A.view();
    const label n = A.nCells();
#if defined(VELA_ENABLE_CUDA)
    (void)x0;
    // GPU builds (the smoothSolver's sequential fallback only): the same
    // sweep on one device thread (coupled neighbours at their current values).
    parallel_for(
        1, VELA_LAMBDA(label) {
            bool act[maxComponents] = {};
            for (int d = 0; d < C.n; ++d) act[d] = C.active[d] != 0;
            for (label i = 0; i < n; ++i) {
                const label c = forward ? i : n - 1 - i;
                scalar s[maxComponents];
                for (int d = 0; d < maxComponents; ++d) s[d] = 0;
                for (label k = M.addr.rowOffsets[c]; k < M.addr.rowOffsets[c + 1]; ++k) {
                    const scalar a = M.rowCoeff(k);
                    const label j = M.addr.rowCols[k];
                    for (int d = 0; d < C.n; ++d) {
                        if (act[d]) s[d] += a * M.colValue(C.x[d], j, d);
                    }
                }
                for (int d = 0; d < C.n; ++d) {
                    if (act[d]) C.x[d][c] = (C.b[d][c] - s[d]) / C.diag[d][c];
                }
            }
        });
    return;
#endif
    const mem::KernelAccess access(false);  // the CPU backend's kernel (x0 is host memory)
    bool act[maxComponents] = {};
    for (int d = 0; d < C.n; ++d) act[d] = C.active[d] != 0;
    if (C.n == 1 && M.rowValues && A.addressing().nHalo() == 0 && !x0) {
        // One component, no halo columns: the same sums without the
        // per-entry component and halo tests.
        if (!act[0]) return;
        scalar* x = C.x[0];
        const scalar* b = C.b[0];
        const scalar* dg = C.diag[0];
        const label* ro = M.addr.rowOffsets;
        const label* rc = M.addr.rowCols;
        const scalar* rv = M.rowValues;
        for (label i = 0; i < n; ++i) {
            const label c = forward ? i : n - 1 - i;
            scalar s = 0;
            for (label k = ro[c]; k < ro[c + 1]; ++k) s += rv[k] * x[rc[k]];
            x[c] = (b[c] - s) / dg[c];
        }
        return;
    }
    for (label i = 0; i < n; ++i) {
        const label c = forward ? i : n - 1 - i;
        scalar s[maxComponents];
        for (int d = 0; d < maxComponents; ++d) s[d] = 0;
        for (label k = M.addr.rowOffsets[c]; k < M.addr.rowOffsets[c + 1]; ++k) {
            const scalar a = M.rowCoeff(k);
            const label j = M.addr.rowCols[k];
            const bool start = x0 && j < n && M.addr.isInterfaceEntry(entryFace(M.addr.rowEntries[k]));
            for (int d = 0; d < C.n; ++d) {
                if (act[d]) s[d] += a * (start ? x0[d][j] : M.colValue(C.x[d], j, d));
            }
        }
        for (int d = 0; d < C.n; ++d) {
            if (act[d]) C.x[d][c] = (C.b[d][c] - s[d]) / C.diag[d][c];
        }
    }
}

// One natural-order Gauss-Seidel sweep (forward, then backward when
// symmetric), with OpenFOAM's start-of-sweep values for the coupled-patch
// neighbours (see naturalSweepComponents).
void naturalSweep(const LduMatrix& A, const Components& C, bool symmetric) {
    updateHalos(A, C);
    const scalar* x0[maxComponents] = {};
    const scalar* const* start = nullptr;
#if !defined(VELA_ENABLE_CUDA)
    if (A.addressing().hasInterfaces()) {
        thread_local std::vector<scalar> buf;
        const label n = A.nCells();
        buf.resize(static_cast<std::size_t>(C.n) * n);
        const mem::KernelAccess access(false);
        for (int d = 0; d < C.n; ++d) {
            std::copy(C.x[d], C.x[d] + n, buf.data() + std::size_t(d) * n);
            x0[d] = buf.data() + std::size_t(d) * n;
        }
        start = x0;
    }
#endif
    naturalSweepComponents(A, C, true, start);
    if (symmetric) naturalSweepComponents(A, C, false, start);
}

// Normalisation factors and initial residuals of up to three systems
// sharing A's off-diagonal coefficients (diagonal diags[d]) with two
// reductions instead of three per system: the sums of x, then
// normFactor's sum and sum|b - A x| together. Each value is computed with
// the arithmetic of normFactor() and residualSumMag(), and struct sums
// add per member in the order of a scalar sum, so the results are the
// same. Not for decomposed runs (sums over processes).
struct InitSums {
    scalar nf[maxComponents] = {};
    scalar res[maxComponents] = {};
    VELA_HD InitSums operator+(const InitSums& o) const {
        InitSums r;
        for (int d = 0; d < maxComponents; ++d) {
            r.nf[d] = nf[d] + o.nf[d];
            r.res[d] = res[d] + o.res[d];
        }
        return r;
    }
};

void initComponents(const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                    const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                    std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs) {
    const int nc = static_cast<int>(xs.size());
    const label n = A.nCells();
    Components C;
    C.n = nc;
    for (int d = 0; d < nc; ++d) {
        C.x[d] = xs[d].data();
        C.b[d] = bs[d].data();
        C.diag[d] = diags[d].data();
    }
    const Mags X = parallel_sum<Mags>(
        n, VELA_LAMBDA(label i) {
            Mags m;
            for (int d = 0; d < C.n; ++d) m.v[d] = C.x[d][i];
            return m;
        });
    scalar xRef[maxComponents] = {};
    for (int d = 0; d < nc; ++d) xRef[d] = X.v[d] / (n > 0 ? scalar(n) : scalar(1));
    const scalar r0 = xRef[0], r1 = xRef[1], r2 = xRef[2];
    const LduMatrixView M = A.view();
    // Jump coupling (scalar solves only): see LduMatrix::setNormShift.
    const scalar* sh = nc == 1 ? A.normShift() : nullptr;
    const InitSums S = parallel_sum<InitSums>(
        n, VELA_LAMBDA(label c) {
            const scalar xr[maxComponents] = {r0, r1, r2};
            InitSums t;
            for (int d = 0; d < C.n; ++d) {
                const scalar* x = C.x[d];
                const scalar dg = C.diag[d][c];
                const scalar off = M.rowOffDiagProduct(c, x);
                const scalar Ax = dg * x[c] + off;  // LduMatrix::Amul
                scalar sA = dg;                     // LduMatrix::sumA
                for (label k = M.addr.rowOffsets[c]; k < M.addr.rowOffsets[c + 1]; ++k) sA += M.rowCoeff(k);
                const scalar ref = xr[d] * sA;
                const scalar sd = sh ? sh[c] : scalar(0);
                const scalar a = (Ax + sd) - ref;
                const scalar e = (C.b[d][c] + sd) - ref;
                t.nf[d] = (a < 0 ? -a : a) + (e < 0 ? -e : e);
                const scalar rc = C.b[d][c] - dg * x[c] - off;  // residualSumMag
                t.res[d] = rc < 0 ? -rc : rc;
            }
            return t;
        });
    nf.assign(nc, 0);
    for (int d = 0; d < nc; ++d) {
        nf[d] = A.noNorm() ? scalar(1) : S.nf[d] + detail::normSmall;
        perfs[d].initialResidual = S.res[d] / nf[d];
        perfs[d].finalResidual = perfs[d].initialResidual;
    }
}

// Device state of a component solve.
struct ComponentStatus {
    scalar normFactor[maxComponents] = {};
    scalar initialResidual[maxComponents] = {};
    scalar finalResidual[maxComponents] = {};
    Mags sums;
    label nIterations[maxComponents] = {};
    int active[maxComponents] = {};
};

// sum |b_d - A_d x_d| for every active component, in one reduction whose
// result goes to *out without waiting for the host. Instantiated per
// component count with the active flags read once per row, so the row
// sums stay in registers; the arithmetic is rowOffDiagProducts'.
template <int N>
void residualMags(const LduMatrixView M, const Components C, Mags* out) {
    parallel_sum_to_global<Mags>(
        M.addr.nCells,
        VELA_LAMBDA(label c) {
            bool act[N];
            for (int d = 0; d < N; ++d) act[d] = C.active[d] != 0;
            scalar s[N] = {};
            for (label k = M.addr.rowOffsets[c]; k < M.addr.rowOffsets[c + 1]; ++k) {
                const scalar a = M.rowCoeff(k);
                const label j = M.addr.rowCols[k];
                for (int d = 0; d < N; ++d) {
                    if (act[d]) s[d] += a * M.colValue(C.x[d], j, d);
                }
            }
            Mags m;
            for (int d = 0; d < N; ++d) {
                if (act[d]) {
                    const scalar r = C.b[d][c] - C.diag[d][c] * C.x[d][c] - s[d];
                    m.v[d] = r < 0 ? -r : r;
                }
            }
            return m;
        },
        out);
}

void residualMagsComponents(const LduMatrix& A, const Components& C, Mags* out) {
    updateHalos(A, C);
    const LduMatrixView M = A.view();
    switch (C.n) {
        case 1:
            residualMags<1>(M, C, out);
            break;
        case 2:
            residualMags<2>(M, C, out);
            break;
        default:
            residualMags<3>(M, C, out);
            break;
    }
}

// Colour-ordered copies of the component vectors (entry p is cell
// Coloring::cells[p]) and per-cell residual magnitudes by cell. On these
// the sweeps read and write consecutive memory: in cell order the rows of
// one colour are scattered.
struct PermBuffers {
    scalar* x[maxComponents] = {};
    scalar* b[maxComponents] = {};
    scalar* diag[maxComponents] = {};
    scalar* mag[maxComponents] = {};
};

void gatherComponents(label n, const label* cells, const Components C, const PermBuffers P) {
    parallel_for(
        n, VELA_LAMBDA(label p) {
            const label c = cells[p];
            for (int d = 0; d < C.n; ++d) {
                P.x[d][p] = C.x[d][c];
                P.b[d][p] = C.b[d][c];
                P.diag[d][p] = C.diag[d][c];
            }
        });
}

void scatterComponents(label n, const label* cells, const PermBuffers P, const Components C) {
    parallel_for(
        n, VELA_LAMBDA(label p) {
            const label c = cells[p];
            for (int d = 0; d < C.n; ++d) C.x[d][c] = P.x[d][p];
        });
}

// ellSweep on colour-ordered vectors (same entries, same arithmetic).
template <int N>
void ellSweepPermuted(label n, label start, const Coloring& col, const scalar* ev, const Components P) {
    const label* es = col.ellStart.data();
    const label* el = col.ellLen.data();
    const label* ec = col.ellPosCols.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label p = start + i;
            bool act[N];
            for (int d = 0; d < N; ++d) act[d] = P.active[d] != 0;
            scalar s[N] = {};
            label q = es[p];
            const label len = el[p];
            for (label e = 0; e < len; ++e, q += Coloring::ellSlice) {
                const scalar a = ev[q];
                const label j = ec[q];
                for (int d = 0; d < N; ++d) {
                    if (act[d]) s[d] += a * P.x[d][j];
                }
            }
            for (int d = 0; d < N; ++d) {
                if (act[d]) P.x[d][p] = (P.b[d][p] - s[d]) / P.diag[d][p];
            }
        });
}

template <int N>
void sweepPermuted(const Coloring& col, const scalar* ev, const Components& P, bool forward) {
    for (label kk = 0; kk < col.nColors; ++kk) {
        const label k = forward ? kk : col.nColors - 1 - kk;
        const label start = col.hostOffsets[k];
        ellSweepPermuted<N>(col.hostOffsets[k + 1] - start, start, col, ev, P);
    }
}

// residualMags on colour-ordered vectors: the magnitudes are computed by
// position and stored by cell, then summed in cell order, so the sums are
// those of residualMags.
template <int N>
void residualMagsPermuted(const Coloring& col, const scalar* ev, const Components P, const PermBuffers B, Mags* out) {
    const label n = static_cast<label>(col.cells.size());
    const label* cells = col.cells.data();
    const label* es = col.ellStart.data();
    const label* el = col.ellLen.data();
    const label* ec = col.ellPosCols.data();
    parallel_for(
        n, VELA_LAMBDA(label p) {
            bool act[N];
            for (int d = 0; d < N; ++d) act[d] = P.active[d] != 0;
            scalar s[N] = {};
            label q = es[p];
            const label len = el[p];
            for (label e = 0; e < len; ++e, q += Coloring::ellSlice) {
                const scalar a = ev[q];
                const label j = ec[q];
                for (int d = 0; d < N; ++d) {
                    if (act[d]) s[d] += a * P.x[d][j];
                }
            }
            const label c = cells[p];
            for (int d = 0; d < N; ++d) {
                if (act[d]) {
                    const scalar r = P.b[d][p] - P.diag[d][p] * P.x[d][p] - s[d];
                    B.mag[d][c] = r < 0 ? -r : r;
                }
            }
        });
    parallel_sum_to_global<Mags>(
        n,
        VELA_LAMBDA(label c) {
            Mags m;
            for (int d = 0; d < N; ++d) {
                if (P.active[d] != 0) m.v[d] = B.mag[d][c];
            }
            return m;
        },
        out);
}

// One iteration of gsIterate on colour-ordered vectors.
template <int N>
void iteratePermuted(const Coloring& col, const scalar* ev, const Components& P, const PermBuffers& B, label nSweeps,
                     bool symmetric, Mags* out) {
    for (label k = 0; k < nSweeps; ++k) {
        sweepPermuted<N>(col, ev, P, true);
        if (symmetric) sweepPermuted<N>(col, ev, P, false);
    }
    residualMagsPermuted<N>(col, ev, P, B, out);
}

// r = b - A x, returning sum |r| (one kernel instead of two).
scalar residualSumMag(const LduMatrix& A, Span<scalar> r, Span<const scalar> x, Span<const scalar> b) {
    const LduMatrixView M = A.view();
    scalar* pr = r.data();
    const scalar* px = x.data();
    const scalar* pb = b.data();
    A.addressing().updateHalo(px);
    return parallel_sum_global<scalar>(
        M.addr.nCells, VELA_LAMBDA(label c) {
            const scalar rc = pb[c] - M.diag[c] * px[c] - M.rowOffDiagProduct(c, px);
            pr[c] = rc;
            return rc < 0 ? -rc : rc;
        });
}

// PCG steps of the device loop (free functions: nvcc does not allow
// extended lambdas in private member functions).
void pcgDirection(label n, const scalar* pw, const scalar* pr, scalar* pp, detail::LoopStatus* st) {
    parallel_sum_to_global<scalar>(n, VELA_LAMBDA(label i) { return pw[i] * pr[i]; }, &st->wArA);
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const detail::LoopStatus& s = *st;
            if (s.nIterations == 0) {
                pp[i] = pw[i];
            } else {
                const scalar beta = s.wArA / s.wArAold;
                pp[i] = pw[i] + beta * pp[i];
            }
        });
}

// ---- PCG iteration as one single-block kernel (small systems) ----

// Sum of f(i) over [0, n) inside a single_block, in exactly the order of
// parallel_sum_to on the CUDA backend (reduceToKernel): 256-element
// segments summed as a tree, then the segment sums as a tree of 256. Each
// warp sums whole segments in registers (the tree's partners for strides
// 128, 64 and 32 are held by the same lane), so a sum costs two barriers.
// n <= 256 * 256 (at most 256 segments). Every thread gets the result.

template <class F>
VELA_HD scalar gridOrderSum(const BlockContext& ctx, label n, F&& f) {
    const label nSeg = (n + 255) / 256;
#if defined(__CUDA_ARCH__)
    __shared__ scalar part[256];
    __shared__ scalar result;
    const int lane = threadIdx.x & 31, warp = threadIdx.x >> 5, nWarps = blockDim.x >> 5;
    auto tree = [&](scalar* v) {
        for (int k = 0; k < 4; ++k) v[k] = v[k] + v[k + 4];
        for (int k = 0; k < 2; ++k) v[k] = v[k] + v[k + 2];
        v[0] = v[0] + v[1];
        for (int s = 16; s > 0; s >>= 1) v[0] = v[0] + __shfl_down_sync(0xffffffffu, v[0], s);
    };
    for (label seg = warp; seg < nSeg; seg += nWarps) {
        scalar v[8];
        for (int k = 0; k < 8; ++k) {
            const label i = seg * 256 + lane + 32 * k;
            v[k] = i < n ? scalar(0) + f(i) : scalar(0);
        }
        tree(v);
        if (lane == 0) part[seg] = v[0];
    }
    ctx.sync();
    if (warp == 0) {
        scalar v[8];
        for (int k = 0; k < 8; ++k) {
            const label b = lane + 32 * k;
            v[k] = b < nSeg ? scalar(0) + part[b] : scalar(0);
        }
        tree(v);
        if (lane == 0) result = v[0];
    }
    ctx.sync();
    return result;
#else
    (void)ctx;
    scalar part[256];
    scalar v[256];
    auto tree = [&]() {
        for (int s = 128; s > 0; s >>= 1) {
            for (int t = 0; t < s; ++t) v[t] = v[t] + v[t + s];
        }
    };
    for (label seg = 0; seg < nSeg; ++seg) {
        for (int t = 0; t < 256; ++t) {
            const label i = seg * 256 + t;
            v[t] = i < n ? scalar(0) + f(i) : scalar(0);
        }
        tree();
        part[seg] = v[0];
    }
    for (int t = 0; t < 256; ++t) v[t] = t < nSeg ? scalar(0) + part[t] : scalar(0);
    tree();
    return v[0];
#endif
}

// Explicit rounding for the fused PCG: the compilers contract a*b + c
// into an FMA in some places of the multi-kernel body and not in others
// (A p adds diag*x separately). The fused loop spells out each operation
// as the multi-kernel kernels compile it (checked in their SASS, CUDA 12),
// so that its results are bit-identical.
VELA_HD inline scalar mulRn(scalar a, scalar b) {
#if defined(__CUDA_ARCH__)
    if constexpr (std::is_same_v<scalar, double>) {
        return __dmul_rn(a, b);
    } else {
        return __fmul_rn(a, b);
    }
#else
    return a * b;
#endif
}
VELA_HD inline scalar fmaRn(scalar a, scalar b, scalar c) {
#if defined(__CUDA_ARCH__)
    if constexpr (std::is_same_v<scalar, double>) {
        return __fma_rn(a, b, c);
    } else {
        return __fmaf_rn(a, b, c);
    }
#else
    return a * b + c;
#endif
}

// Largest system whose fused-PCG direction and preconditioned residual fit
// the static shared memory (2 x 2560 doubles, under the 48 KB with
// gridOrderSum's partials). Larger systems keep them in dynamic shared
// memory where that fits, else in global scratch (pcgFusedSolveGlobal).
constexpr label pcgSharedCells = 2560;
// Largest system the fused PCG takes by default on the GPU: one block of
// threads then still beats a dozen kernels and a host-waiting reduction
// per iteration (a 3,829-cell moving-mesh case spent 1.4 ms per PCG
// iteration on an RTX 4090 in the multi-kernel loop).
[[maybe_unused]] constexpr label pcgFuseMaxCells = 16384;

// What the fused PCG reads: the matrix in colour-ordered sliced ELLPACK
// (Coloring::ell*, LduMatrix::sweepValues; entries in row order) and the
// preconditioner's reciprocal diagonal (by cell): multicolour DIC/DILU
// (dilu), diagonal (rD only) or none (rD null).
struct FusedPcg {
    label n = 0;
    label nColors = 0;
    const label* offsets = nullptr;   // colour offsets into positions (device)
    const label* cells = nullptr;     // cell at each position
    const label* position = nullptr;  // position of each cell
    const label* ellStart = nullptr;
    const label* ellLen = nullptr;
    const label* ellPosCols = nullptr;  // neighbour positions
    const scalar* ev = nullptr;         // coefficients, by ELL element
    const scalar* diag = nullptr;
    const scalar* rD = nullptr;
    bool dilu = false;
};

// The whole PCG loop (precondition, direction, A p, step, residual and
// the convergence test of finishIteration, until it stops) as one
// single-block kernel. The preconditioned residual w and the direction p
// are kept by colour position (in shared memory on the GPU), so neighbour
// reads are cheap and "earlier colour" is a position comparison. Every
// value is computed with the same operations in the same order as the
// multi-kernel body (row entries in row order; sums in parallel_sum_to's
// order over cells), so the results are identical. The DeviceLoop around
// it runs its body once. wPos/pPos: position-ordered scratch (CPU backend).
// The loop itself, on w and p by position (W, P). F's per-cell arrays
// and pr may point to shared memory (pcgFusedSolveShared).
VELA_HD inline void pcgFusedBody(const BlockContext& ctx, const FusedPcg& F, scalar* W, scalar* P, scalar* px,
                                 scalar* pr, scalar* pw, scalar* pp, detail::LoopStatus* st,
                                 const detail::Convergence& cv, const LoopControl& ctl) {
    const label n = F.n;
    const label* off = F.offsets;
    const label* pos = F.position;
    const scalar nf = st->normFactor, initial = st->initialResidual;
    label it = st->nIterations;
    scalar wArA = st->wArA, wArAold = st->wArAold, wApA = st->wApA, sum = st->sum, fin = st->finalResidual;
    bool singular = st->singular != 0;
    bool more = true;
    while (more) {
        // w = M^-1 r
        if (F.dilu) {
            for (label k = 0; k < F.nColors; ++k) {
                const label lo = off[k], hi = off[k + 1];
                ctx.forEach(hi - lo, [&](label i) {
                    const label p = lo + i;
                    const label c = F.cells[p];
                    scalar s = pr[c];
                    label q = F.ellStart[p];
                    for (label e = 0; e < F.ellLen[p]; ++e, q += Coloring::ellSlice) {
                        const label j = F.ellPosCols[q];
                        if (j < lo) s = fmaRn(-F.ev[q], W[j], s);
                    }
                    W[p] = F.rD[c] * s;
                });
            }
            for (label k = F.nColors - 2; k >= 0; --k) {
                const label lo = off[k], hi = off[k + 1];
                ctx.forEach(hi - lo, [&](label i) {
                    const label p = lo + i;
                    const label c = F.cells[p];
                    scalar s = 0;
                    label q = F.ellStart[p];
                    for (label e = 0; e < F.ellLen[p]; ++e, q += Coloring::ellSlice) {
                        const label j = F.ellPosCols[q];
                        if (j >= hi) s = fmaRn(F.ev[q], W[j], s);
                    }
                    W[p] = fmaRn(F.rD[c], -s, W[p]);
                });
            }
        } else if (F.rD) {
            ctx.forEach(n, [&](label p) {
                const label c = F.cells[p];
                W[p] = F.rD[c] * pr[c];
            });
        } else {
            ctx.forEach(n, [&](label p) { W[p] = pr[F.cells[p]]; });
        }
        wArA = gridOrderSum(ctx, n, [&](label i) { return W[pos[i]] * pr[i]; });
        {
            const label i0 = it;
            const scalar beta = i0 == 0 ? scalar(0) : wArA / wArAold;
            ctx.forEach(n, [&](label p) {
                if (i0 == 0) {
                    P[p] = W[p];
                } else {
                    P[p] = fmaRn(beta, P[p], W[p]);
                }
            });
        }
        // w = A p
        ctx.forEach(n, [&](label p) {
            const label c = F.cells[p];
            scalar s = 0;
            label q = F.ellStart[p];
            for (label e = 0; e < F.ellLen[p]; ++e, q += Coloring::ellSlice) s = fmaRn(F.ev[q], P[F.ellPosCols[q]], s);
            W[p] = mulRn(F.diag[c], P[p]) + s;
        });
        wApA = gridOrderSum(ctx, n, [&](label i) {
            const label p = pos[i];
            return W[p] * P[p];
        });
        const scalar m = wApA < 0 ? -wApA : wApA;
        singular = singular || m / nf < detail::vSmall;
        const scalar a = wArA, d = wApA;
        const bool sg = singular;
        sum = gridOrderSum(ctx, n, [&](label i) {
            if (sg) return scalar(0);
            const label p = pos[i];
            const scalar alpha = a / d;
            px[i] = fmaRn(alpha, P[p], px[i]);
            const scalar ri = fmaRn(-alpha, W[p], pr[i]);
            pr[i] = ri;
            return ri < 0 ? -ri : ri;
        });
        if (singular) {
            more = false;
        } else {
            fin = sum / nf;
            ++it;
            wArAold = wArA;
            more = cv.more(it, fin, initial);
        }
    }
    // Leave w and p by cell, as the multi-kernel body does.
    ctx.forEach(n, [&](label p) {
        const label c = F.cells[p];
        pw[c] = W[p];
        pp[c] = P[p];
    });
    if (ctx.thread() == 0) {
        detail::LoopStatus& s = *st;
        s.wArA = wArA;
        s.wArAold = wArAold;
        s.wApA = wApA;
        s.sum = sum;
        s.finalResidual = fin;
        s.nIterations = it;
        s.singular = singular ? 1 : 0;
        ctl.set(false);
    }
}

void pcgFusedSolve(const FusedPcg F, scalar* px, scalar* pr, scalar* pw, scalar* pp, scalar* wPos, scalar* pPos,
                   detail::LoopStatus* st, const detail::Convergence cv, const LoopControl ctl) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
#if defined(__CUDA_ARCH__)
        __shared__ scalar sW[pcgSharedCells];
        __shared__ scalar sP[pcgSharedCells];
        scalar* W = sW;
        scalar* P = sP;
        (void)wPos;
        (void)pPos;
#else
        scalar* W = wPos;
        scalar* P = pPos;
#endif
        pcgFusedBody(ctx, F, W, P, px, pr, pw, pp, st, cv, ctl);
    });
}

// pcgFusedSolve for systems past pcgSharedCells: w and p in dynamic shared
// memory when 2 n scalars fit (wPos null), else in the global scratch
// wPos/pPos. Same body, so the same results.
void pcgFusedSolveWide(const FusedPcg F, scalar* px, scalar* pr, scalar* pw, scalar* pp, scalar* wPos, scalar* pPos,
                       detail::LoopStatus* st, const detail::Convergence cv, const LoopControl ctl) {
    if (wPos) {
        single_block(VELA_LAMBDA(const BlockContext& ctx) {
            pcgFusedBody(ctx, F, wPos, pPos, px, pr, pw, pp, st, cv, ctl);
        });
        return;
    }
    single_block_shared(
        2 * static_cast<std::size_t>(F.n) * sizeof(scalar), VELA_LAMBDA(const BlockContext& ctx, unsigned char* buf) {
            scalar* W = reinterpret_cast<scalar*>(buf);
            pcgFusedBody(ctx, F, W, W + F.n, px, pr, pw, pp, st, cv, ctl);
        });
}

// Dynamic shared memory pcgFusedSolveShared needs for n cells.
std::size_t pcgSharedBytes(label n) { return static_cast<std::size_t>(n) * (5 * sizeof(scalar) + 4 * sizeof(label)); }

// pcgFusedSolve with every per-cell array it reads (w, p, the residual,
// the diagonal and reciprocal diagonal, the colour order and the ELL row
// layout) copied into shared memory first, so each step of the loop waits
// on global memory only for the coefficients. The loop is the same code
// on other pointers, so the results are the same.
void pcgFusedSolveShared(const FusedPcg F, scalar* px, scalar* pr, scalar* pw, scalar* pp, detail::LoopStatus* st,
                         const detail::Convergence cv, const LoopControl ctl) {
    single_block_shared(
        pcgSharedBytes(F.n), VELA_LAMBDA(const BlockContext& ctx, unsigned char* buf) {
            const label n = F.n;
            scalar* W = reinterpret_cast<scalar*>(buf);
            scalar* P = W + n;
            scalar* R = P + n;
            scalar* sD = R + n;
            scalar* sRD = sD + n;
            label* sCells = reinterpret_cast<label*>(sRD + n);
            label* sPos = sCells + n;
            label* sStart = sPos + n;
            label* sLen = sStart + n;
            ctx.forEach(n, [&](label i) {
                R[i] = pr[i];
                sD[i] = F.diag[i];
                if (F.rD) sRD[i] = F.rD[i];
                sCells[i] = F.cells[i];
                sPos[i] = F.position[i];
                sStart[i] = F.ellStart[i];
                sLen[i] = F.ellLen[i];
            });
            FusedPcg G = F;
            G.diag = sD;
            if (F.rD) G.rD = sRD;
            G.cells = sCells;
            G.position = sPos;
            G.ellStart = sStart;
            G.ellLen = sLen;
            pcgFusedBody(ctx, G, W, P, px, R, pw, pp, st, cv, ctl);
            ctx.forEach(n, [&](label i) { pr[i] = R[i]; });
        });
}

// Systems up to this many cells (at most pcgSharedCells) run the whole
// PCG solve as one kernel (VELA_PCG_FUSE_CELLS; 0 disables). CUDA only by
// default: on the CPU the reduction order would differ from the OpenMP one.
// The fused PCG with its per-cell arrays in dynamic shared memory where it
// fits (VELA_PCG_FUSE_SHARED=0 keeps only w and p there).
bool pcgFuseShared() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_PCG_FUSE_SHARED");
        return e ? std::atoi(e) != 0 : true;
    }();
    return on;
}

label pcgFuseCells() {
    static const label t = [] {
        const char* e = std::getenv("VELA_PCG_FUSE_CELLS");
#if defined(VELA_ENABLE_CUDA)
        const label def = pcgFuseMaxCells;
#else
        const label def = 0;
#endif
        const label v = e ? static_cast<label>(std::atol(e)) : def;
#if defined(VELA_ENABLE_CUDA)
        return v;
#else
        return v < pcgSharedCells ? v : pcgSharedCells;  // the CPU body's scratch is sized per solve
#endif
    }();
    return t;
}

void pcgUpdate(label n, scalar* px, scalar* pr, const scalar* pw, const scalar* pp, detail::LoopStatus* st) {
    parallel_sum_to_global<scalar>(n, VELA_LAMBDA(label i) { return pw[i] * pp[i]; }, &st->wApA);
    parallel_for(
        1, VELA_LAMBDA(label) {
            const scalar m = st->wApA < 0 ? -st->wApA : st->wApA;
            if (m / st->normFactor < detail::vSmall) st->singular = 1;
        });
    parallel_sum_to_global<scalar>(
        n,
        VELA_LAMBDA(label i) {
            const detail::LoopStatus& s = *st;
            if (s.singular) return scalar(0);
            const scalar alpha = s.wArA / s.wApA;
            px[i] += alpha * pp[i];
            const scalar ri = pr[i] - alpha * pw[i];
            pr[i] = ri;
            return ri < 0 ? -ri : ri;
        },
        &st->sum);
}

// A Gauss-Seidel solve whose residual exceeds this multiple of its initial
// one (or is not finite) is diverging: with the natural-order fallback on
// (SmoothSolver::gsSolve) it stops there instead of sweeping to maxIter.
constexpr scalar gsDivergedFactor = 1000;

void componentFinish(ComponentStatus* st, int nc, label nSweeps, const detail::Convergence& cv, const LoopControl& ctl,
                     bool stopDiverging) {
    parallel_for(
        1, VELA_LAMBDA(label) {
            ComponentStatus& s = *st;
            bool more = false;
            for (int d = 0; d < nc; ++d) {
                if (!s.active[d]) continue;
                s.finalResidual[d] = s.sums.v[d] / s.normFactor[d];
                s.nIterations[d] += nSweeps;
                if (stopDiverging && !(s.finalResidual[d] <= gsDivergedFactor * s.initialResidual[d])) {
                    s.active[d] = 0;
                    continue;
                }
                s.active[d] = cv.more(s.nIterations[d], s.finalResidual[d], s.initialResidual[d]) ? 1 : 0;
                more = more || s.active[d];
            }
            ctl.set(more);
        });
}

}  // namespace

void detail::componentInitialResiduals(const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                       const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                                       std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs) {
    static_assert(detail::maxSharedComponents == maxComponents);
    initComponents(A, diags, xs, bs, nf, perfs);
}

// ---------------------------------------------------------------- PCG
PCG::PCG(SolverControls c) : LinearSolver(std::move(c)) {}
PCG::~PCG() = default;

SolverPerformance PCG::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    if (!controls_.smallMeshPreconditioner.empty()) {
        // Decided once, on the global size so every process agrees.
        scalar total = static_cast<scalar>(n);
        globalSumInPlace(&total);
        if (total < static_cast<scalar>(controls_.gamgMinCells))
            controls_.preconditioner = controls_.smallMeshPreconditioner;
        else if (controls_.autoPcgGamg)
            io::notices().approximated(controls_.autoNoticeFile, controls_.autoNoticeKey,
                                       "solverSelection auto: preconditioner GAMG instead of " +
                                           controls_.smallMeshPreconditioner + " on this " +
                                           std::to_string(static_cast<long long>(total)) +
                                           "-cell system (same tolerances, different iteration path than OpenFOAM)");
        controls_.smallMeshPreconditioner.clear();
    }
    SolverPerformance perf;
    perf.solverName = controls_.printedPreconditioner() + "PCG";  // OpenFOAM prints e.g. DICPCG
    ensureSize(r_, n);
    ensureSize(w_, n);
    ensureSize(p_, n);
    Span<scalar> r = r_.span(), w = w_.span(), p = p_.span();

    A.Amul(w, cspan(x));
    scalar r0Sum = 0;
    const scalar nf = normFactorResidual(A, cspan(x), b, cspan(w), p, r, false, r0Sum);
    perf.initialResidual = r0Sum / nf;
    perf.finalResidual = perf.initialResidual;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (!precon_) precon_ = makePreconditioner(controls_, A);
        precon_->update(A);
        A.cacheRowValues();
        if (precon_->deviceResident()) {
            solveOnDevice(A, x, b, nf, perf);
            perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
            return perf;
        }
        scalar wArA = 0;
        do {
            const scalar wArAold = wArA;
            precon_->precondition(w, cspan(r));
            wArA = gdot(cspan(w), cspan(r));
            if (perf.nIterations == 0) {
                copy(p, cspan(w));
            } else {
                xpby(p, cspan(w), wArA / wArAold);
            }
            A.Amul(w, cspan(p));
            const scalar wApA = gdot(cspan(w), cspan(p));
            if (std::abs(wApA) / nf < detail::vSmall) {
                perf.singular = true;
                break;
            }
            const scalar alpha = wArA / wApA;
            perf.finalResidual = updateAndResidual(x, r, alpha, cspan(p), cspan(w)) / nf;
        } while (
            (++perf.nIterations < controls_.maxIter && !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
            perf.nIterations < controls_.minIter);
    }
    perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perf;
}

// The PCG iteration with every scalar kept on the device (same arithmetic
// as the host loop above), run as one DeviceLoop.
void PCG::solveOnDevice(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, scalar nf, SolverPerformance& perf) {
    const label n = A.nCells();
    if (!dev_) dev_ = std::make_unique<detail::DeviceSolveState>();
    detail::LoopStatus s0;
    s0.normFactor = nf;
    s0.initialResidual = s0.finalResidual = perf.initialResidual;
    detail::uploadStatus(dev_->status, s0);
    detail::LoopStatus* st = dev_->status.data();
    const detail::Convergence cv(controls_);
    scalar* px = x.data();
    scalar* pr = r_.data();
    scalar* pw = w_.data();
    scalar* pp = p_.data();
    const LduMatrixView M = A.view();
    std::vector<const void*> key = precon_->graphKey();
    key.insert(key.end(), {px, b.data(), pr, pw, pp, st, &A.addressing(), M.diag, M.upper, M.lower, M.rowValues});
    (void)A.addressing().positionColoring();  // lazily built: not while the loop is recorded
    // Small systems: the whole loop as one kernel (same results).
    FusedPcg F;
    bool fused =
        n <= pcgFuseCells() && A.addressing().nHalo() == 0 && !A.addressing().hasInterfaces() && !dist::active();
    if (fused) {
        if (const auto* d = dynamic_cast<const MulticolorDILUPreconditioner*>(precon_.get())) {
            F.rD = d->reciprocalDiagonal();
            F.dilu = true;
        } else if (const auto* g = dynamic_cast<const DiagonalPreconditioner*>(precon_.get())) {
            F.rD = g->reciprocalDiagonal();
        } else if (!dynamic_cast<const NoPreconditioner*>(precon_.get())) {
            fused = false;
        }
    }
    if (fused) {
        A.cacheSweepValues();
        const Coloring& col = A.addressing().positionColoring();
        F.n = n;
        F.nColors = col.nColors;
        F.offsets = col.offsets.data();
        F.cells = col.cells.data();
        F.position = col.position.data();
        F.ellStart = col.ellStart.data();
        F.ellLen = col.ellLen.data();
        F.ellPosCols = col.ellPosCols.data();
        F.ev = A.sweepValues();
        F.diag = M.diag;
        fused = F.ev != nullptr && col.position.size() == n;
    }
    key.push_back(fused ? this : nullptr);
    if (fused) {
#if defined(VELA_ENABLE_CUDA)
        scalar* wPos = nullptr;
        scalar* pPos = nullptr;
        const bool wide = n > pcgSharedCells && !(pcgSharedBytes(n) <= maxSingleBlockSharedBytes() && pcgFuseShared());
        if (wide && 2 * static_cast<std::size_t>(n) * sizeof(scalar) > maxSingleBlockSharedBytes()) {
            ensureSize(wPos_, n);
            ensureSize(pPos_, n);
            wPos = wPos_.data();
            pPos = pPos_.data();
        }
#else
        const bool wide = false;
        ensureSize(wPos_, n);
        ensureSize(pPos_, n);
        scalar* wPos = wPos_.data();
        scalar* pPos = pPos_.data();
#endif
        key.insert(key.end(), {F.ev, F.ellPosCols, F.position, wPos, pPos});
        const prof::ScopedTag tag(prof::kernelTiming() ? "PCG fused loop" : std::string());
        if (pcgSharedBytes(F.n) <= maxSingleBlockSharedBytes() && pcgFuseShared()) {
            dev_->loop.run(key, [&](const LoopControl& ctl) { pcgFusedSolveShared(F, px, pr, pw, pp, st, cv, ctl); });
        } else if (wide) {
            dev_->loop.run(
                key, [&](const LoopControl& ctl) { pcgFusedSolveWide(F, px, pr, pw, pp, wPos, pPos, st, cv, ctl); });
        } else {
            dev_->loop.run(key,
                           [&](const LoopControl& ctl) { pcgFusedSolve(F, px, pr, pw, pp, wPos, pPos, st, cv, ctl); });
        }
    } else {
        dev_->loop.run(key, [&](const LoopControl& ctl) {
            precon_->precondition(w_.span(), r_.cspan());
            pcgDirection(n, pw, pr, pp, st);
            A.Amul(w_.span(), p_.cspan());
            pcgUpdate(n, px, pr, pw, pp, st);
            detail::finishIteration(st, cv, ctl);
        });
    }
    const detail::LoopStatus s = detail::downloadStatus(dev_->status);
    perf.finalResidual = s.finalResidual;
    perf.nIterations = s.nIterations;
    perf.singular = s.singular != 0;
}

// ---------------------------------------------------------- PBiCGStab
static bool pbicgstabOnDevice();

PBiCGStab::PBiCGStab(SolverControls c) : LinearSolver(std::move(c)) {}
PBiCGStab::~PBiCGStab() = default;

SolverPerformance PBiCGStab::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    SolverPerformance perf;
    perf.solverName = controls_.printedPreconditioner() + "PBiCGStab";
    for (Array<scalar>* a : {&r_, &r0_, &p_, &y_, &Ay_, &s_, &z_, &t_}) ensureSize(*a, n);
    Span<scalar> r = r_.span(), r0 = r0_.span(), p = p_.span(), y = y_.span(), Ay = Ay_.span(), s = s_.span(),
                 z = z_.span(), t = t_.span();

    A.Amul(y, cspan(x));
    scalar r0Sum = 0;
    const scalar nf = normFactorResidual(A, cspan(x), b, cspan(y), p, r, false, r0Sum);
    perf.initialResidual = r0Sum / nf;
    perf.finalResidual = perf.initialResidual;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (!precon_) precon_ = makePreconditioner(controls_, A);
        precon_->update(A);
        A.cacheRowValues();
        copy(r0, cspan(r));
        if (precon_->deviceResident() && pbicgstabOnDevice() && !A.hasPsiAdjust()) {
            solveOnDevice(A, x, nf, perf);
            perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
            return perf;
        }
        scalar rA0rAold = 0, alpha = 0, omega = 0;
        do {
            const scalar rA0rA = gdot(cspan(r0), cspan(r));
            if (std::abs(rA0rA) < detail::vSmall) {
                perf.singular = true;
                break;
            }
            if (perf.nIterations == 0) {
                copy(p, cspan(r));
            } else {
                if (std::abs(omega) < detail::vSmall) {
                    perf.singular = true;
                    break;
                }
                const scalar beta = (rA0rA / rA0rAold) * (alpha / omega);
                scalar* pp = p.data();
                const scalar* pr = r.data();
                const scalar* pAy = Ay.data();
                const scalar om = omega;
                parallel_for(n, VELA_LAMBDA(label i) { pp[i] = pr[i] + beta * (pp[i] - om * pAy[i]); });
            }
            precon_->precondition(y, cspan(p));
            A.Amul(Ay, cspan(y));
            const scalar rA0AyA = gdot(cspan(r0), cspan(Ay));
            // Breakdown (the residual has underflowed, e.g. a round-off
            // right-hand side in single precision): stop instead of NaN.
            if (std::abs(rA0AyA) < detail::vSmall) {
                perf.singular = true;
                break;
            }
            alpha = rA0rA / rA0AyA;

            // s = r - alpha*Ay, with fused residual of s
            scalar sRes;
            {
                scalar* ps = s.data();
                const scalar* pr = r.data();
                const scalar* pAy = Ay.data();
                const scalar al = alpha;
                sRes = parallel_sum_global<scalar>(
                    n, VELA_LAMBDA(label i) {
                        const scalar si = pr[i] - al * pAy[i];
                        ps[i] = si;
                        return si < 0 ? -si : si;
                    });
            }
            perf.finalResidual = sRes / nf;
            if (perf.checkConvergence(controls_.tolerance, controls_.relTol) &&
                perf.nIterations + (controls_.halfStepCountsIteration ? 1 : 0) >= controls_.minIter) {
                axpy(x, alpha, cspan(y));
                ++perf.nIterations;
                break;
            }

            precon_->precondition(z, cspan(s));
            A.Amul(t, cspan(z));
            const scalar tAtA = gdot(cspan(t), cspan(t));
            omega = gdot(cspan(t), cspan(s)) / (tAtA + detail::vSmall);

            {
                scalar* px = x.data();
                scalar* pr = r.data();
                const scalar* py = y.data();
                const scalar* pz = z.data();
                const scalar* ps = s.data();
                const scalar* pt = t.data();
                const scalar al = alpha, om = omega;
                perf.finalResidual = parallel_sum_global<scalar>(
                                         n,
                                         VELA_LAMBDA(label i) {
                                             px[i] += al * py[i] + om * pz[i];
                                             const scalar ri = ps[i] - om * pt[i];
                                             pr[i] = ri;
                                             return ri < 0 ? -ri : ri;
                                         }) /
                                     nf;
            }
            rA0rAold = rA0rA;
        } while (
            (++perf.nIterations < controls_.maxIter && !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
            perf.nIterations < controls_.minIter);
    }
    perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perf;
}

// The PBiCGStab iteration with every scalar kept on the device, run as one
// DeviceLoop: the same kernels and arithmetic as the host loop above, so
// the same results, without a host wait per reduction. An iteration that
// ends early (singular, or converged after s) sets `done`; the remaining
// kernels of that iteration then change nothing.
namespace {

// rA0rA = (r0, r), the singular checks and beta; p = r + beta (p - omega Ay).
void bicgDirection(label n, const scalar* pr0, const scalar* pr, scalar* pp, const scalar* pAy,
                   detail::LoopStatus* st) {
    const scalar vSmall = detail::vSmall;
    parallel_sum_to_global<scalar>(n, VELA_LAMBDA(label i) { return pr0[i] * pr[i]; }, &st->rA0rA);
    parallel_for(
        1, VELA_LAMBDA(label) {
            detail::LoopStatus& q = *st;
            q.done = 0;
            const scalar a = q.rA0rA < 0 ? -q.rA0rA : q.rA0rA;
            const scalar o = q.omega < 0 ? -q.omega : q.omega;
            if (a < vSmall || (q.nIterations > 0 && o < vSmall)) {
                q.singular = 1;
                q.done = 1;
            } else if (q.nIterations > 0) {
                q.beta = (q.rA0rA / q.rA0rAold) * (q.alpha / q.omega);
            }
        });
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const detail::LoopStatus& q = *st;
            if (q.done) return;
            if (q.nIterations == 0) {
                pp[i] = pr[i];
            } else {
                const scalar beta = q.beta, om = q.omega;
                pp[i] = pr[i] + beta * (pp[i] - om * pAy[i]);
            }
        });
}

// alpha = rA0rA / (r0, Ay); s = r - alpha Ay; stop (x += alpha y) when s
// has converged.
void bicgHalfStep(label n, const scalar* pr0, const scalar* pr, const scalar* pAy, scalar* ps, scalar* px,
                  const scalar* py, detail::LoopStatus* st, const detail::Convergence cv) {
    parallel_sum_to_global<scalar>(n, VELA_LAMBDA(label i) { return pr0[i] * pAy[i]; }, &st->rA0AyA);
    parallel_for(
        1, VELA_LAMBDA(label) {
            detail::LoopStatus& q = *st;
            if (!q.done) q.alpha = q.rA0rA / q.rA0AyA;
        });
    parallel_sum_to_global<scalar>(
        n,
        VELA_LAMBDA(label i) {
            const detail::LoopStatus& q = *st;
            if (q.done) return scalar(0);
            const scalar al = q.alpha;
            const scalar si = pr[i] - al * pAy[i];
            ps[i] = si;
            return si < 0 ? -si : si;
        },
        &st->sum);
    parallel_for(
        1, VELA_LAMBDA(label) {
            detail::LoopStatus& q = *st;
            if (q.done) return;
            q.finalResidual = q.sum / q.normFactor;
            if (cv.converged(q.finalResidual, q.initialResidual) && q.nIterations + cv.halfStep >= cv.minIter)
                q.done = 2;
        });
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const detail::LoopStatus& q = *st;
            if (q.done != 2) return;
            const scalar a = q.alpha;
            px[i] += a * py[i];
        });
}

// omega = (t, s) / ((t, t) + vSmall); x += alpha y + omega z;
// r = s - omega t; residual, count and decide whether to go on.
void bicgFullStep(label n, scalar* px, scalar* pr, const scalar* py, const scalar* pz, const scalar* ps,
                  const scalar* pt, detail::LoopStatus* st, const detail::Convergence cv, const LoopControl& ctl) {
    const scalar vSmall = detail::vSmall;
    parallel_sum_to_global<scalar>(n, VELA_LAMBDA(label i) { return pt[i] * pt[i]; }, &st->tAtA);
    parallel_sum_to_global<scalar>(n, VELA_LAMBDA(label i) { return pt[i] * ps[i]; }, &st->tS);
    parallel_for(
        1, VELA_LAMBDA(label) {
            detail::LoopStatus& q = *st;
            if (!q.done) q.omega = q.tS / (q.tAtA + vSmall);
        });
    parallel_sum_to_global<scalar>(
        n,
        VELA_LAMBDA(label i) {
            const detail::LoopStatus& q = *st;
            if (q.done) return scalar(0);
            const scalar al = q.alpha, om = q.omega;
            px[i] += al * py[i] + om * pz[i];
            const scalar ri = ps[i] - om * pt[i];
            pr[i] = ri;
            return ri < 0 ? -ri : ri;
        },
        &st->wArA);
    const LoopControl c = ctl;
    parallel_for(
        1, VELA_LAMBDA(label) {
            detail::LoopStatus& q = *st;
            if (q.singular) {
                c.set(false);
                return;
            }
            if (q.done == 2) {
                ++q.nIterations;
                c.set(false);
                return;
            }
            q.finalResidual = q.wArA / q.normFactor;
            q.rA0rAold = q.rA0rA;
            ++q.nIterations;
            c.set(cv.more(q.nIterations, q.finalResidual, q.initialResidual));
        });
}

}  // namespace

static bool pbicgstabOnDevice() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_PBICGSTAB_DEVICE");
        return !(e && std::string(e) == "0");
    }();
    return on;
}

void PBiCGStab::solveOnDevice(const LduMatrix& A, Span<scalar> x, scalar nf, SolverPerformance& perf) {
    const label n = A.nCells();
    if (!dev_) dev_ = std::make_unique<detail::DeviceSolveState>();
    detail::LoopStatus s0;
    s0.normFactor = nf;
    s0.initialResidual = s0.finalResidual = perf.initialResidual;
    detail::uploadStatus(dev_->status, s0);
    detail::LoopStatus* st = dev_->status.data();
    const detail::Convergence cv(controls_);
    scalar* px = x.data();
    scalar* pr = r_.data();
    const scalar* pr0 = r0_.data();
    scalar* pp = p_.data();
    scalar* py = y_.data();
    scalar* pAy = Ay_.data();
    scalar* ps = s_.data();
    scalar* pz = z_.data();
    scalar* pt = t_.data();
    const LduMatrixView M = A.view();
    std::vector<const void*> key = precon_->graphKey();
    key.insert(key.end(),
               {px, pr, pr0, pp, py, pAy, ps, pz, pt, st, &A.addressing(), M.diag, M.upper, M.lower, M.rowValues});
    (void)A.addressing().coloring();  // lazily built: not while the loop is recorded
    dev_->loop.run(key, [&](const LoopControl& ctl) {
        bicgDirection(n, pr0, pr, pp, pAy, st);
        precon_->precondition(y_.span(), p_.cspan());
        A.Amul(Ay_.span(), y_.cspan());
        bicgHalfStep(n, pr0, pr, pAy, ps, px, py, st, cv);
        precon_->precondition(z_.span(), s_.cspan());
        A.Amul(t_.span(), z_.cspan());
        bicgFullStep(n, px, pr, py, pz, ps, pt, st, cv, ctl);
    });
    const detail::LoopStatus q = detail::downloadStatus(dev_->status);
    perf.finalResidual = q.finalResidual;
    perf.nIterations = q.nIterations;
    perf.singular = q.singular != 0;
}

// ------------------------------------------------------- smoothSolver
SmoothSolver::SmoothSolver(SolverControls c) : LinearSolver(std::move(c)) {}
SmoothSolver::~SmoothSolver() = default;

SolverPerformance SmoothSolver::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    SolverPerformance perf;
    perf.solverName = "smoothSolver";
    ensureSize(r_, n);
    ensureSize(tmp_, n);
    Span<scalar> r = r_.span(), tmp = tmp_.span();

    const std::string& smoother = controls_.smoother;
    if (smoother != "Jacobi" && smoother != "diagonal" && !dist::active()) {
        // Gauss-Seidel: initial residual with two reductions (same values).
        std::vector<SolverPerformance> perfs{perf};
        std::vector<scalar> nfs;
        initComponents(A, {A.diag()}, {x}, {b}, nfs, perfs);
        if (controls_.minIter > 0 || !perfs[0].checkConvergence(controls_.tolerance, controls_.relTol)) {
            gsSolve(nullptr, A, {A.diag()}, {x}, {b}, nfs, perfs);
        }
        perfs[0].converged = perfs[0].checkConvergence(controls_.tolerance, controls_.relTol);
        return perfs[0];
    }

    A.Amul(r, cspan(x));
    scalar r0 = 0;
    // r holds A x for the normalisation and is then overwritten by b - A x:
    // each row reads only its own entry of r first.
    const scalar nf = normFactorResidual(A, cspan(x), b, cspan(r), tmp, r, true, r0);
    perf.initialResidual = r0 / nf;
    perf.finalResidual = perf.initialResidual;

    const std::string& sm = controls_.smoother;
    const bool jacobi = (sm == "Jacobi" || sm == "diagonal");
    const label nSweeps = controls_.nSweeps > 0 ? controls_.nSweeps : 1;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (!jacobi) {
            std::vector<SolverPerformance> perfs{perf};
            gsSolve(nullptr, A, {A.diag()}, {x}, {b}, {nf}, perfs);
            return perfs[0];
        }
        do {
            for (label k = 0; k < nSweeps; ++k) jacobiSweep(A, x, b, scalar(2) / 3, tmp);
            perf.finalResidual = residualSumMag(A, r, cspan(x), b) / nf;
            perf.nIterations += nSweeps;
        } while (
            (perf.nIterations < controls_.maxIter && !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
            perf.nIterations < controls_.minIter);
    }
    perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perf;
}

}  // namespace vela::linalg

namespace vela::linalg {

std::vector<SolverPerformance> SmoothSolver::solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                             const std::vector<Span<scalar>>& xs,
                                                             const std::vector<Span<const scalar>>& bs) {
    const std::string& sm = controls_.smoother;
    const bool jacobi = (sm == "Jacobi" || sm == "diagonal");
    const int nc = static_cast<int>(xs.size());
    if (jacobi || nc < 2 || nc > maxComponents) return LinearSolver::solveComponents(A, diags, xs, bs);

    const label n = A.nCells();
    ensureSize(r_, n);
    ensureSize(tmp_, n);
    Span<scalar> r = r_.span(), tmp = tmp_.span();

    // Normalisation and initial residuals exactly as solve() computes them.
    std::vector<SolverPerformance> perfs(nc);
    std::vector<scalar> nf(nc);
    for (SolverPerformance& perf : perfs) perf.solverName = "smoothSolver";
    if (!dist::active()) {
        initComponents(A, diags, xs, bs, nf, perfs);
        copy(A.diag(), diags[nc - 1]);  // as the per-component loop leaves it
        gsSolve(&A, A, diags, xs, bs, nf, perfs);
        for (SolverPerformance& perf : perfs)
            perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
        return perfs;
    }
    for (int d = 0; d < nc; ++d) {
        SolverPerformance& perf = perfs[d];
        perf.solverName = "smoothSolver";
        copy(A.diag(), diags[d]);
        A.Amul(r, cspan(xs[d]));
        nf[d] = normFactor(A, cspan(xs[d]), bs[d], cspan(r), tmp);
        perf.initialResidual = residualSumMag(A, r, cspan(xs[d]), bs[d]) / nf[d];
        perf.finalResidual = perf.initialResidual;
    }
    gsSolve(&A, A, diags, xs, bs, nf, perfs);
    for (SolverPerformance& perf : perfs) perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perfs;
}

// VelaCFD's Gauss-Seidel sweeps run in colour order (GPU parallel), which
// on a matrix that is not diagonally dominant (convection at Courant
// numbers above 1, linear schemes) can diverge where OpenFOAM's natural
// order converges: the refined rhoPimpleFoam cavity's Ux at step 18 went
// to 1e25 in 1000 sweeps (OpenFOAM: 15). A solve that converges, or stops
// at maxIter with a smaller residual than it started with, is unchanged.
// One whose residual grows gsDivergedFactor above its initial one (it
// stops there), or that stops at maxIter above it, is solved again from the
// same initial guess with PBiCGStab and DILU (parallel on a GPU, with the
// stalled-DILU fallback to sequentialDILU) and the same tolerances; only if
// that diverges too, with OpenFOAM's natural-order Gauss-Seidel sweeps (one
// thread). The entry then keeps the replacement for the rest of the run,
// with one notice (VELA_DIC_SEQUENTIAL_FALLBACK=0: never). The cost when
// nothing diverges is one copy of each initial guess.
namespace {
// Scratch of the smooth solvers of one thread: the colour-ordered vectors
// of gsIterate (4 per component, from element 0) and the initial guesses
// of gsSolve (after them). One solve runs at a time on a thread, so all
// equations share it; it only grows, so once the largest solve has run its
// address stays the same (recorded loops key on it).
Array<scalar>& smootherScratch(label count) {
    thread_local Array<scalar> scratch;
    if (scratch.size() < count) scratch = Array<scalar>(count);
    return scratch;
}

bool gsDiverged(const SolverPerformance& p, label maxIter) {
    if (p.converged || p.singular) return false;
    return !(p.finalResidual <= gsDivergedFactor * p.initialResidual) ||
           (p.nIterations >= maxIter && !(p.finalResidual <= p.initialResidual));
}
}  // namespace

void SmoothSolver::gsSolve(LduMatrix* mutableA, const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                           const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                           const std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs) {
    const int nc = static_cast<int>(xs.size());
    bool fallback = controls_.sequentialFallback && controls_.maxIter > 0;
    if (const char* e = std::getenv("VELA_DIC_SEQUENTIAL_FALLBACK"); e && std::string(e) == "0") fallback = false;
#if !defined(VELA_ENABLE_CUDA)
    if (naturalDICRequested(A.nCells())) fallback = false;  // already natural order
#endif
    // Components with their own diagonal need a matrix whose diagonal can be
    // set (solveComponents); otherwise only the matrix's own diagonal.
    bool settable = mutableA != nullptr;
    for (int d = 0; d < nc && !settable; ++d) settable = diags[d].data() == A.diag().data();
    if (!fallback || !settable || replacement_ == Replacement::natural) {
        gsIterate(A, diags, xs, bs, nf, perfs, replacement_ == Replacement::natural && fallback && settable);
        return;
    }
    // The guesses go after gsIterate's colour-ordered vectors (4 * nc * n),
    // sized first so that gsIterate does not move the scratch.
    const label n = A.nCells();
    const label m = static_cast<label>(xs[0].size());
    scalar* guesses = smootherScratch(4 * nc * n + nc * m).data() + 4 * nc * n;
    const auto guess = [&](int d) { return Span<scalar>(guesses + d * m, m); };
    for (int d = 0; d < nc; ++d) copy(guess(d), Span<const scalar>(xs[d].data(), xs[d].size()));
    std::vector<bool> redo(nc, replacement_ == Replacement::krylov);
    if (replacement_ == Replacement::none) {
        std::vector<SolverPerformance> initial = perfs;
        gsIterate(A, diags, xs, bs, nf, perfs, false, true);
        for (int d = 0; d < nc; ++d) {
            if (!gsDiverged(perfs[d], controls_.maxIter)) continue;
            redo[d] = true;
            perfs[d] = initial[d];
        }
    }
    bool any = false;
    for (int d = 0; d < nc; ++d) any = any || redo[d];
    if (!any) return;
    if (!krylov_) {
        SolverControls k = controls_;
        k.solver = "PBiCGStab";
        k.preconditioner = "DILU";
        k.smoother.clear();
        k.smallMeshPreconditioner.clear();
        k.nSweeps = 0;
        krylov_ = makeSolver(k);
    }
    const Replacement before = replacement_;
    for (int d = 0; d < nc; ++d) {
        if (!redo[d]) continue;
        if (diags[d].data() != A.diag().data()) copy(mutableA->diag(), diags[d]);
        copy(xs[d], detail::cspan(guess(d)));
        SolverPerformance q = krylov_->solve(A, xs[d], bs[d]);
        if (replacement_ == Replacement::none) replacement_ = Replacement::krylov;
        if (gsDiverged(q, controls_.maxIter)) {
            // Last resort: OpenFOAM's natural-order sweeps.
            copy(xs[d], detail::cspan(guess(d)));
            std::vector<SolverPerformance> one{perfs[d]};
            gsIterate(A, {diags[d]}, {xs[d]}, {bs[d]}, {nf[d]}, one, true);
            q = one[0];
            replacement_ = Replacement::natural;
        }
        q.solverName = perfs[d].solverName;
        perfs[d] = q;
    }
    if (nc > 1 && mutableA && diags[nc - 1].data() != A.diag().data()) copy(mutableA->diag(), diags[nc - 1]);
    if (replacement_ != before) {
        io::notices().approximated(
            controls_.noticeFile, controls_.noticeKey.empty() ? "solver" : controls_.noticeKey + "/solver",
            "smoothSolver " + controls_.smoother +
                " diverged (VelaCFD's Gauss-Seidel sweeps run in colour order): this entry's solves are repeated " +
                (replacement_ == Replacement::natural ? std::string("in OpenFOAM's natural cell order (one thread)")
                                                      : std::string("with PBiCGStab and DILU, same tolerances")) +
                " (VELA_DIC_SEQUENTIAL_FALLBACK=0: never)");
    }
}

// Gauss-Seidel iterations of up to three systems sharing A's off-diagonal
// coefficients, as one DeviceLoop: sweeps of the components still
// iterating, one reduction for their residuals and the convergence test on
// the device. perfs holds the initial residuals on entry.
void SmoothSolver::gsIterate(const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                             const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                             const std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs, bool forceNatural,
                             bool stopDiverging) {
    const int nc = static_cast<int>(xs.size());
    const std::string& sm = controls_.smoother;
    const bool symmetric = (sm == "symGaussSeidel" || sm == "DIC" || sm == "DICGaussSeidel");
    const label nSweeps = controls_.nSweeps > 0 ? controls_.nSweeps : 1;

    ComponentStatus s0;
    bool any = false;
    for (int d = 0; d < nc; ++d) {
        s0.normFactor[d] = nf[d];
        s0.initialResidual[d] = s0.finalResidual[d] = perfs[d].initialResidual;
        s0.active[d] = controls_.minIter > 0 || !perfs[d].checkConvergence(controls_.tolerance, controls_.relTol);
        any = any || s0.active[d];
    }
    if (!any) return;
    A.cacheSweepValues();  // builds the colouring: not while the loop is recorded
    if (!dev_) dev_ = std::make_unique<detail::DeviceSolveState>();
    constexpr label words = (sizeof(ComponentStatus) + sizeof(scalar) - 1) / sizeof(scalar);
    if (dev_->raw.size() != words) dev_->raw = Array<scalar>(words);
    mem::copyHostToBackend(dev_->raw.data(), &s0, sizeof(ComponentStatus));
    ComponentStatus* st = reinterpret_cast<ComponentStatus*>(dev_->raw.data());

    Components C;
    C.n = nc;
    C.active = st->active;
    for (int d = 0; d < nc; ++d) {
        C.x[d] = xs[d].data();
        C.b[d] = bs[d].data();
        C.diag[d] = diags[d].data();
    }
    const detail::Convergence cv(controls_);
    const LduMatrixView M = A.view();
    const label n = A.nCells();
    const Coloring& col = A.addressing().positionColoring();
    const scalar* ev = A.sweepValues();
#if defined(VELA_ENABLE_CUDA)
    const bool natural = forceNatural;
#else
    const bool natural = forceNatural || naturalDICRequested(n);
#endif
    const bool permute = !natural && detail::colourOrderedSmoother(n) && ev && A.addressing().nHalo() == 0;
    PermBuffers B;
    Components P = C;
    if (permute) {
        scalar* w = smootherScratch(4 * nc * n).data();
        for (int d = 0; d < nc; ++d) {
            B.x[d] = w + (4 * d) * n;
            B.b[d] = w + (4 * d + 1) * n;
            B.diag[d] = w + (4 * d + 2) * n;
            B.mag[d] = w + (4 * d + 3) * n;
            P.x[d] = B.x[d];
            P.b[d] = B.b[d];
            P.diag[d] = B.diag[d];
        }
        gatherComponents(n, col.cells.data(), C, B);
    }
    std::vector<const void*> key{
        st,
        &A.addressing(),
        M.diag,
        M.upper,
        M.lower,
        ev,
        reinterpret_cast<const void*>(std::size_t(nc)),
        permute ? P.x[0] : nullptr,
        reinterpret_cast<const void*>(std::size_t((natural ? 2 : 1) + (stopDiverging ? 4 : 0)))};
    for (int d = 0; d < nc; ++d) key.insert(key.end(), {C.x[d], C.b[d], C.diag[d]});
    dev_->loop.run(key, [&](const LoopControl& ctl) {
        if (natural) {
            for (label k = 0; k < nSweeps; ++k) naturalSweep(A, C, symmetric);
            residualMagsComponents(A, C, &st->sums);
        } else if (permute) {
            switch (nc) {
                case 1:
                    iteratePermuted<1>(col, ev, P, B, nSweeps, symmetric, &st->sums);
                    break;
                case 2:
                    iteratePermuted<2>(col, ev, P, B, nSweeps, symmetric, &st->sums);
                    break;
                default:
                    iteratePermuted<3>(col, ev, P, B, nSweeps, symmetric, &st->sums);
                    break;
            }
        } else {
            for (label k = 0; k < nSweeps; ++k) {
                gaussSeidelSweepComponents(A, C, true);
                if (symmetric) gaussSeidelSweepComponents(A, C, false);
            }
            residualMagsComponents(A, C, &st->sums);
        }
        componentFinish(st, nc, nSweeps, cv, ctl, stopDiverging);
    });
    if (permute) scatterComponents(n, col.cells.data(), B, C);
    ComponentStatus s;
    mem::copyBackendToHost(&s, dev_->raw.data(), sizeof(ComponentStatus));
    for (int d = 0; d < nc; ++d) {
        perfs[d].finalResidual = s.finalResidual[d];
        perfs[d].nIterations = s.nIterations[d];
        perfs[d].converged = perfs[d].checkConvergence(controls_.tolerance, controls_.relTol);
    }
}

}  // namespace vela::linalg

namespace vela::linalg {

// ---------------------------------------------------------- PBiCG

PBiCG::PBiCG(SolverControls c) : LinearSolver(std::move(c)) {}
PBiCG::~PBiCG() = default;

SolverPerformance PBiCG::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    SolverPerformance perf;
    perf.solverName = controls_.printedPreconditioner() + "PBiCG";
    for (Array<scalar>* a : {&rA_, &rT_, &wA_, &wT_, &pA_, &pT_}) ensureSize(*a, n);
    Span<scalar> rA = rA_.span(), rT = rT_.span(), wA = wA_.span(), wT = wT_.span(), pA = pA_.span(), pT = pT_.span();
    // A x, A^T x; rA = b - A x, rT = b - A^T x
    A.Amul(wA, cspan(x));
    A.Tmul(wT, cspan(x));
    copy(rA, b);
    axpy(rA, -1, cspan(wA));
    copy(rT, b);
    axpy(rT, -1, cspan(wT));
    const scalar nf = normFactor(A, cspan(x), b, cspan(wA), pA);
    scalar r0 = sumMag(cspan(rA));
    globalSumInPlace(&r0);
    perf.initialResidual = perf.finalResidual = r0 / nf;
    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (!precon_) precon_ = makePreconditioner(controls_, A);
        precon_->update(A);
        scalar wArT = scalar(1e20);
        do {
            const scalar wArTold = wArT;
            precon_->precondition(wA, cspan(rA));
            precon_->preconditionT(wT, cspan(rT));
            wArT = gdot(cspan(wA), cspan(rT));
            if (perf.nIterations == 0) {
                copy(pA, cspan(wA));
                copy(pT, cspan(wT));
            } else {
                const scalar beta = wArT / wArTold;
                xpby(pA, cspan(wA), beta);
                xpby(pT, cspan(wT), beta);
            }
            A.Amul(wA, cspan(pA));
            A.Tmul(wT, cspan(pT));
            const scalar wApT = gdot(cspan(wA), cspan(pT));
            if (std::abs(wApT) / nf < detail::vSmall) {
                perf.singular = true;
                break;
            }
            const scalar alpha = wArT / wApT;
            axpy(x, alpha, cspan(pA));
            axpy(rA, -alpha, cspan(wA));
            axpy(rT, -alpha, cspan(wT));
            scalar r = sumMag(cspan(rA));
            globalSumInPlace(&r);
            perf.finalResidual = r / nf;
        } while (
            (++perf.nIterations < controls_.maxIter && !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
            perf.nIterations < controls_.minIter);
    }
    perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perf;
}

SolverPerformance PBiCCCG::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    return solveCoupled(A, {x}, {b}).at(0);
}

std::vector<SolverPerformance> PBiCCCG::solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                        const std::vector<Span<scalar>>& xs,
                                                        const std::vector<Span<const scalar>>& bs) {
    if (!diags.empty()) copy(A.diag(), diags[0]);
    return solveCoupled(A, xs, bs);
}

// OpenFOAM PBiCCCG<Type, scalar, scalar>::solve with Type = vector: alpha
// and beta are sums over cells and components; SolverPerformance<vector>
// converges when every component does.
std::vector<SolverPerformance> PBiCCCG::solveCoupled(const LduMatrix& A, const std::vector<Span<scalar>>& xs,
                                                     const std::vector<Span<const scalar>>& bs) {
    if (A.addressing().hasInterfaces()) {
        throw std::runtime_error("PBiCCCG: coupled solves across interfaces (cyclic, processor) are not supported");
    }
    const std::size_t nc = xs.size();
    if (nc > 3) throw std::logic_error("PBiCCCG: at most 3 components");
    const label n = A.nCells();
    std::vector<SolverPerformance> perfs(nc);
    for (auto& p : perfs) p.solverName = controls_.printedPreconditioner() + "PBiCCCG";
    const scalar* tol = controls_.cmptTolerance;
    const scalar* rel = controls_.cmptRelTol;
    auto converged = [&]() {
        bool below = true, relBelow = true, relOn = true;
        for (std::size_t d = 0; d < nc; ++d) {
            below = below && perfs[d].finalResidual < tol[d];
            relOn = relOn && rel[d] > detail::normSmall;
            relBelow = relBelow && perfs[d].finalResidual < rel[d] * perfs[d].initialResidual;
        }
        return below || (relOn && relBelow);
    };

    std::vector<Array<scalar>> pA(nc), pT(nc), wA(nc), wT(nc), rA(nc), rT(nc);
    Array<scalar> tmp(n);
    std::vector<scalar> nf(nc);
    for (std::size_t d = 0; d < nc; ++d) {
        for (Array<scalar>* a : {&pA[d], &pT[d], &wA[d], &wT[d], &rA[d], &rT[d]}) *a = Array<scalar>(n);
        fill(pT[d].span(), 0);
        A.Amul(wA[d].span(), cspan(xs[d]));
        A.Tmul(wT[d].span(), cspan(xs[d]));
        copy(rA[d].span(), bs[d]);
        axpy(rA[d].span(), -1, wA[d].cspan());
        copy(rT[d].span(), bs[d]);
        axpy(rT[d].span(), -1, wT[d].cspan());
        nf[d] = normFactor(A, cspan(xs[d]), bs[d], wA[d].cspan(), tmp.span());
        scalar s = sumMag(rA[d].cspan());
        globalSumInPlace(&s);
        perfs[d].initialResidual = perfs[d].finalResidual = s / nf[d];
    }

    label nIter = 0;
    bool singular = false;
    if (controls_.minIter > 0 || !converged()) {
        if (!precon_) precon_ = makePreconditioner(controls_, A);
        precon_->update(A);
        scalar wArT = 1e15, wArTold = wArT;
        do {
            wArTold = wArT;
            for (std::size_t d = 0; d < nc; ++d) {
                precon_->precondition(wA[d].span(), rA[d].cspan());
                precon_->preconditionT(wT[d].span(), rT[d].cspan());
            }
            wArT = 0;
            for (std::size_t d = 0; d < nc; ++d) wArT += gdot(wA[d].cspan(), rT[d].cspan());
            if (nIter == 0) {
                for (std::size_t d = 0; d < nc; ++d) {
                    copy(pA[d].span(), wA[d].cspan());
                    copy(pT[d].span(), wT[d].cspan());
                }
            } else {
                const scalar beta = wArT / wArTold;
                for (std::size_t d = 0; d < nc; ++d) {
                    xpby(pA[d].span(), wA[d].cspan(), beta);
                    xpby(pT[d].span(), wT[d].cspan(), beta);
                }
            }
            for (std::size_t d = 0; d < nc; ++d) {
                A.Amul(wA[d].span(), pA[d].cspan());
                A.Tmul(wT[d].span(), pT[d].cspan());
            }
            scalar wApT = 0;
            for (std::size_t d = 0; d < nc; ++d) wApT += gdot(wA[d].cspan(), pT[d].cspan());
            // Singular when every component is.
            singular = true;
            for (std::size_t d = 0; d < nc; ++d) singular = singular && std::abs(wApT) / nf[d] < detail::vSmall;
            if (singular) break;
            const scalar alpha = wArT / wApT;
            for (std::size_t d = 0; d < nc; ++d) {
                axpy(xs[d], alpha, pA[d].cspan());
                axpy(rT[d].span(), -alpha, wT[d].cspan());
                axpy(rA[d].span(), -alpha, wA[d].cspan());
                scalar r = sumMag(rA[d].cspan());
                globalSumInPlace(&r);
                perfs[d].finalResidual = r / nf[d];
            }
        } while ((nIter++ < controls_.maxIter && !converged()) || nIter < controls_.minIter);
    }
    const bool conv = converged();
    for (auto& p : perfs) {
        p.nIterations = nIter;
        p.converged = conv;
        p.singular = singular;
    }
    return perfs;
}

}  // namespace vela::linalg
