// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/gamg.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "detail.hpp"
#include "device_loop.hpp"
#include "vela/core/exec.hpp"
#include "vela/linalg/krylov.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

using detail::cspan;
using detail::ensureSize;

namespace {

// Largest coarsest level solved with a dense inverse.
constexpr label maxDenseCoarsest = 1024;
// Agglomeration stops once a level has at most this many cells (or the
// user's nCellsInCoarsestLevel if larger). Unfused GPU levels below ~100
// cells are launch-latency bound, so a dense solve there is cheaper than
// more levels. Fused levels cost only a few block barriers each, so with
// fusion the hierarchy goes further down, which makes the dense inverse
// (O(n^3), recomputed every solve) negligible.
constexpr label gpuCoarsestTarget = 128;
constexpr label fusedCoarsestTarget = 32;

// Decomposed runs: cells over all processes at or below which a level is
// gathered onto every process (processor agglomeration, see gamg.hpp;
// VELA_GAMG_AGGLOMERATE_CELLS, 0 disables).
label agglomerateCells() {
    static const label t = [] {
        const char* e = std::getenv("VELA_GAMG_AGGLOMERATE_CELLS");
        return e ? static_cast<label>(std::atol(e)) : label(32768);
    }();
    return t;
}
// Mixed precision only means something in double-precision builds.
constexpr bool mixedAvailable = !std::is_same_v<scalar, float>;

// One pairwise matching pass (OpenFOAM pairGAMGAgglomeration logic):
// each unmatched cell pairs with its strongest unmatched neighbour; if all
// neighbours are taken it joins the strongest neighbour's aggregate. Cells
// are visited in reverse order when !forward (OpenFOAM alternates the
// direction from level to level, which gives better-shaped aggregates).
std::vector<label> pairMatch(label nCells, const std::vector<label>& lower, const std::vector<label>& upper,
                             const std::vector<scalar>& weight, label& nCoarse, bool forward) {
    std::vector<label> rowOff(nCells + 1, 0);
    for (std::size_t f = 0; f < lower.size(); ++f) {
        ++rowOff[lower[f] + 1];
        ++rowOff[upper[f] + 1];
    }
    for (label c = 0; c < nCells; ++c) rowOff[c + 1] += rowOff[c];
    std::vector<label> nbr(rowOff.back()), nface(rowOff.back());
    std::vector<label> fill(rowOff.begin(), rowOff.end() - 1);
    for (label f = 0; f < static_cast<label>(lower.size()); ++f) {
        nbr[fill[lower[f]]] = upper[f];
        nface[fill[lower[f]]++] = f;
        nbr[fill[upper[f]]] = lower[f];
        nface[fill[upper[f]]++] = f;
    }

    std::vector<label> agg(nCells, -1);
    nCoarse = 0;
    for (label cc = 0; cc < nCells; ++cc) {
        const label c = forward ? cc : nCells - 1 - cc;
        if (agg[c] >= 0) continue;
        label bestFree = -1, bestAny = -1;
        scalar wFree = -1, wAny = -1;
        for (label k = rowOff[c]; k < rowOff[c + 1]; ++k) {
            const label j = nbr[k];
            if (j == c) continue;  // self-coupling (interface entry)
            const scalar w = weight[nface[k]];
            if (agg[j] < 0) {
                if (w > wFree) {
                    wFree = w;
                    bestFree = j;
                }
            } else if (w > wAny) {
                wAny = w;
                bestAny = j;
            }
        }
        if (bestFree >= 0) {
            agg[c] = agg[bestFree] = nCoarse++;
        } else if (bestAny >= 0) {
            agg[c] = agg[bestAny];
        } else {
            agg[c] = nCoarse++;
        }
    }
    if (!forward) {
        for (label& a : agg) a = nCoarse - 1 - a;
    }
    return agg;
}

// Coarse faces from a fine->coarse map. Returns coarse lower/upper and,
// per fine face, the signed coarse face (~cf if orientation flips) or
// INT_MIN-like marker for faces inside an aggregate.
constexpr label insideAggregate = -2147483647 - 1;

void coarseFaces(const std::vector<label>& lower, const std::vector<label>& upper, const std::vector<label>& agg,
                 std::vector<label>& cLower, std::vector<label>& cUpper, std::vector<label>& fineToCoarseFace) {
    const label nf = static_cast<label>(lower.size());
    struct Key {
        label l, u, f;
        bool flip;
    };
    // Sorted by (l, u, f): a counting sort on l (stable, so f stays
    // increasing), then each small bucket sorted by (u, f).
    label nCoarse = 0;
    for (label a : agg) nCoarse = std::max(nCoarse, a + 1);
    std::vector<label> off(nCoarse + 1, 0);
    fineToCoarseFace.assign(nf, insideAggregate);
    for (label f = 0; f < nf; ++f) {
        const label cl = agg[lower[f]], cu = agg[upper[f]];
        if (cl != cu) ++off[std::min(cl, cu) + 1];
    }
    for (label c = 0; c < nCoarse; ++c) off[c + 1] += off[c];
    std::vector<Key> keys(off[nCoarse]);
    {
        std::vector<label> fill(off.begin(), off.end() - 1);
        for (label f = 0; f < nf; ++f) {
            const label cl = agg[lower[f]], cu = agg[upper[f]];
            if (cl == cu) continue;
            keys[fill[std::min(cl, cu)]++] = cl < cu ? Key{cl, cu, f, false} : Key{cu, cl, f, true};
        }
    }
    for (label c = 0; c < nCoarse; ++c) {
        std::sort(keys.begin() + off[c], keys.begin() + off[c + 1],
                  [](const Key& a, const Key& b) { return a.u != b.u ? a.u < b.u : a.f < b.f; });
    }
    cLower.clear();
    cUpper.clear();
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (i == 0 || keys[i].l != keys[i - 1].l || keys[i].u != keys[i - 1].u) {
            cLower.push_back(keys[i].l);
            cUpper.push_back(keys[i].u);
        }
        const label cf = static_cast<label>(cLower.size()) - 1;
        fineToCoarseFace[keys[i].f] = keys[i].flip ? ~cf : cf;
    }
}

// Builds CSR lists (offsets + items) grouping `items` by `key`.
void groupBy(label nGroups, const std::vector<label>& key, const std::vector<label>& item, std::vector<label>& offsets,
             std::vector<label>& out) {
    offsets.assign(nGroups + 1, 0);
    for (label k : key) ++offsets[k + 1];
    for (label g = 0; g < nGroups; ++g) offsets[g + 1] += offsets[g];
    out.assign(offsets.back(), 0);
    std::vector<label> fill(offsets.begin(), offsets.end() - 1);
    for (std::size_t i = 0; i < key.size(); ++i) out[fill[key[i]]++] = item[i];
}

// LU with partial pivoting -> explicit inverse. Returns min |pivot|.
scalar invertDense(label n, std::vector<double>& a, std::vector<double>& inv) {
    std::vector<label> piv(n);
    double minPivot = 1e300;
    for (label k = 0; k < n; ++k) {
        label p = k;
        for (label i = k + 1; i < n; ++i) {
            if (std::abs(a[i * n + k]) > std::abs(a[p * n + k])) p = i;
        }
        piv[k] = p;
        if (p != k) {
            for (label j = 0; j < n; ++j) std::swap(a[k * n + j], a[p * n + j]);
        }
        const double d = a[k * n + k];
        minPivot = std::min(minPivot, std::abs(d));
        if (d == 0) return 0;
        for (label i = k + 1; i < n; ++i) {
            const double m = a[i * n + k] / d;
            a[i * n + k] = m;
            if (m != 0) {
                for (label j = k + 1; j < n; ++j) a[i * n + j] -= m * a[k * n + j];
            }
        }
    }
    inv.assign(static_cast<std::size_t>(n) * n, 0);
    for (label col = 0; col < n; ++col) {
        std::vector<double> e(n, 0);
        e[col] = 1;
        for (label k = 0; k < n; ++k) {
            if (piv[k] != k) std::swap(e[k], e[piv[k]]);
        }
        for (label i = 0; i < n; ++i) {
            for (label j = 0; j < i; ++j) e[i] -= a[i * n + j] * e[j];
        }
        for (label i = n - 1; i >= 0; --i) {
            for (label j = i + 1; j < n; ++j) e[i] -= a[i * n + j] * e[j];
            e[i] /= a[i * n + i];
        }
        for (label i = 0; i < n; ++i) inv[i * n + col] = e[i];
    }
    return minPivot;
}

// Kernels used by the V-cycle (free functions: nvcc does not allow
// extended lambdas inside private member functions). They are templates on
// the cycle's value type V: scalar, or float for mixed-precision cycles
// (GAMG with mixedPrecision, see GAMGHierarchy).

// One level of a V-cycle as the kernels see it: the matrix in precision V,
// its colouring, work vectors, and the transfer from the next finer level.
template <class V>
struct CycleLevel {
    LduMatrixViewT<V> M;
    label nColors = 0;
    const label* colorOffsets = nullptr;      // device, [nColors+1]
    const label* hostColorOffsets = nullptr;  // host copy (separate kernels only)
    const label* colorCells = nullptr;
    V *x = nullptr, *b = nullptr, *r = nullptr, *t = nullptr, *q = nullptr;
    label nPre = 0, nPost = 0;
    bool scale = false;  // scaled correction from the next coarser level
    // Block-local Gauss-Seidel (one kernel per sweep, see blockLocalSweep);
    // otherwise one kernel per colour.
    bool blockLocal = false;
    const label* color = nullptr;  // colour of each cell
    // Colour-ordered coefficients (LduMatrix::sweepValues; null if not
    // cached or in single precision) and their layout (Coloring::ell*).
    const V* ellValues = nullptr;
    const label* ellStart = nullptr;
    const label* ellLen = nullptr;
    const label* ellCols = nullptr;
    bool postForward = true;
    // Restriction from the next finer level into this one (unused on the
    // finest level): coarse cell -> fine cells, fine cell -> coarse cell.
    const label* cellOffsets = nullptr;
    const label* fineCells = nullptr;
    const label* agg = nullptr;
    // Addressing whose halo (processor columns) is filled before each
    // sweep and row product; null without halo columns (scalar cycles only).
    const LduAddressing* halo = nullptr;
};

// Fills the halo columns of level L from x (decomposed runs).
template <class V>
void updateLevelHalo(const CycleLevel<V>& L, const V* x) {
    if constexpr (std::is_same_v<V, scalar>) {
        if (L.halo) L.halo->updateHalo(x);
    }
}

template <class V>
void fillV(label n, V* x, V v) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = v; });
}

template <class V>
void gsSweep(const CycleLevel<V>& L, bool forward) {
    const LduMatrixViewT<V> M = L.M;
    const label* cells = L.colorCells;
    V* px = L.x;
    const V* pb = L.b;
    // Processor columns keep the values from the start of the sweep (as
    // OpenFOAM's interface updates per sweep).
    updateLevelHalo(L, px);
    const V* ev = L.ellValues;
    const label* es = L.ellStart;
    const label* el = L.ellLen;
    const label* ec = L.ellCols;
    for (label kk = 0; kk < L.nColors; ++kk) {
        const label k = forward ? kk : L.nColors - 1 - kk;
        const label start = L.hostColorOffsets[k];
        if (ev) {
            // Same entries in the same order as rowOffDiagProduct.
            parallel_for(
                L.hostColorOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                    const label p = start + i;
                    const label c = cells[p];
                    V s = 0;
                    label q = es[p];
                    for (label e = 0; e < el[p]; ++e, q += Coloring::ellSlice) s += ev[q] * M.colValue(px, ec[q]);
                    px[c] = (pb[c] - s) / M.diag[c];
                });
            continue;
        }
        parallel_for(
            L.hostColorOffsets[k + 1] - start, VELA_LAMBDA(label i) {
                const label c = cells[start + i];
                px[c] = (pb[c] - M.rowOffDiagProduct(c, px)) / M.diag[c];
            });
    }
}

// Block j of blockLocalSweep. On the GPU the block's cells live in shared
// memory and each thread keeps its cell's row bounds, colour, source and
// diagonal in registers. (Separate functions with the same arguments: the
// kernel lambda must capture the same variables in both compilation passes.)
template <class V>
VELA_HD inline void blockLocalSweepBlock(const BlockContext& ctx, label j, const LduMatrixViewT<V>& M,
                                         const label* color, const V* pb, const V* xIn, V* xOut, label nColors,
                                         bool forward) {
    constexpr label B = BlockContext::maxThreads;
    const label n = M.addr.nCells;
    const label lo = j * B, hi = lo + B < n ? lo + B : n;
#if defined(__CUDA_ARCH__)
    __shared__ V xs[B];
    const label i = ctx.thread();
    const label c = lo + i;
    const bool mine = c < hi;
    label myColor = -1, e0 = 0, e1 = 0;
    V bc = 0, dc = 1;
    if (mine) {
        xs[i] = xIn[c];
        myColor = color[c];
        e0 = M.addr.rowOffsets[c];
        e1 = M.addr.rowOffsets[c + 1];
        bc = pb[c];
        dc = M.diag[c];
    }
    ctx.sync();
    for (label kk = 0; kk < nColors; ++kk) {
        const label k = forward ? kk : nColors - 1 - kk;
        if (myColor == k) {
            V s = 0;
            for (label e = e0; e < e1; ++e) {
                const label col = M.addr.rowCols[e];
                s += M.rowCoeff(e) * (col >= lo && col < hi ? xs[col - lo] : xIn[col]);
            }
            xs[i] = (bc - s) / dc;
        }
        ctx.sync();
    }
    if (mine) xOut[c] = xs[i];
#else
    ctx.forEach(hi - lo, [&](label i) { xOut[lo + i] = xIn[lo + i]; });
    for (label kk = 0; kk < nColors; ++kk) {
        const label k = forward ? kk : nColors - 1 - kk;
        ctx.forEach(hi - lo, [&](label i) {
            const label c = lo + i;
            if (color[c] != k) return;
            V s = 0;
            for (label e = M.addr.rowOffsets[c]; e < M.addr.rowOffsets[c + 1]; ++e) {
                const label col = M.addr.rowCols[e];
                s += M.rowCoeff(e) * (col >= lo && col < hi ? xOut[col] : xIn[col]);
            }
            xOut[c] = (pb[c] - s) / M.diag[c];
        });
    }
#endif
}

// One Gauss-Seidel sweep as a single kernel: each thread block sweeps the
// colours of its own range of BlockContext::maxThreads cells with block
// barriers in between, reading neighbours in other blocks from xIn (Jacobi
// coupling across blocks, like OpenFOAM's processor boundaries). Writes
// xOut only, so the result does not depend on the order blocks run in.
template <class V>
void blockLocalSweep(const CycleLevel<V>& L, bool forward, const V* xIn, V* xOut) {
    const LduMatrixViewT<V> M = L.M;
    const label n = M.addr.nCells;
    constexpr label B = BlockContext::maxThreads;
    const label nColors = L.nColors;
    const label* color = L.color;
    const V* pb = L.b;
    parallel_blocks((n + B - 1) / B, VELA_LAMBDA(const BlockContext& ctx, label j) {
        blockLocalSweepBlock(ctx, j, M, color, pb, xIn, xOut, nColors, forward);
    });
}

template <class V>
void copyV(label n, const V* src, V* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// nSweeps sweeps of x, alternating between x and the work vector t.
template <class V>
void smoothLevel(const CycleLevel<V>& L, label nSweeps, bool forward) {
    if (!L.blockLocal) {
        for (label s = 0; s < nSweeps; ++s) gsSweep(L, forward);
        return;
    }
    for (label s = 0; s < nSweeps; ++s) {
        if (s % 2 == 0) {
            blockLocalSweep(L, forward, L.x, L.t);
        } else {
            blockLocalSweep(L, forward, static_cast<const V*>(L.t), L.x);
        }
    }
    if (nSweeps % 2 == 1) copyV(L.M.addr.nCells, static_cast<const V*>(L.t), L.x);
}

template <class V>
void residualV(const CycleLevel<V>& L) {
    const LduMatrixViewT<V> M = L.M;
    V* pr = L.r;
    const V* px = L.x;
    const V* pb = L.b;
    updateLevelHalo(L, px);
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) { pr[c] = pb[c] - M.diag[c] * px[c] - M.rowOffDiagProduct(c, px); });
}

template <class V>
void denseMatVec(label n, const V* inv, const V* b, V* x) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            V s = 0;
            const V* row = inv + static_cast<std::size_t>(i) * n;
            for (label j = 0; j < n; ++j) s += row[j] * b[j];
            x[i] = s;
        });
}

template <class V>
void restrictSum(label nCoarse, const label* offsets, const label* fineCells, const V* fine, V* coarse) {
    parallel_for(
        nCoarse, VELA_LAMBDA(label c) {
            V s = 0;
            for (label k = offsets[c]; k < offsets[c + 1]; ++k) s += fine[fineCells[k]];
            coarse[c] = s;
        });
}

template <class V>
void prolong(label nFine, const label* agg, const V* coarse, V* fine) {
    parallel_for(nFine, VELA_LAMBDA(label i) { fine[i] = coarse[agg[i]]; });
}

// x = t (add false) or x += t.
template <class V>
void applyCorrection(label n, V* x, const V* t, bool add) {
    if (add) {
        parallel_for(n, VELA_LAMBDA(label i) { x[i] += t[i]; });
    } else {
        parallel_for(n, VELA_LAMBDA(label i) { x[i] = t[i]; });
    }
}

// dst = src (add false) or dst += src, converting the precision.
template <class D, class S>
void convertTo(label n, D* dst, const S* src, bool add) {
    if (add) {
        parallel_for(n, VELA_LAMBDA(label i) { dst[i] += static_cast<D>(src[i]); });
    } else {
        parallel_for(n, VELA_LAMBDA(label i) { dst[i] = static_cast<D>(src[i]); });
    }
}

// The two sums of the correction scaling factor (in scalar precision also
// for single-precision cycles).
struct Dot2 {
    scalar a = 0, b = 0;
    VELA_HD Dot2 operator+(const Dot2& o) const { return Dot2{a + o.a, b + o.b}; }
};

// Correction scaling factor from its two sums (1 if not finite).
VELA_HD inline scalar scaleFactor(const Dot2& s) {
    scalar sf = s.a / (s.b >= 0 ? s.b + detail::vSmall : s.b - detail::vSmall);
    if (!(sf - sf == 0)) sf = 1;  // not finite
    return sf;
}

// OpenFOAM GAMGSolver::scale applied to the prolonged correction t, with r
// the residual it corrects: sf = (t.r)/(t.At), then
// dx = sf t + (r - sf A t)/D (scaling plus one Jacobi step), and x += dx
// (or x = dx). sf is computed and used on the device, so this does not
// synchronise with the host.
template <class V>
void scaledCorrection(const LduMatrixViewT<V>& M, const V* r, const V* t, V* q, V* x, bool add, Dot2* sums) {
    parallel_sum_to_global<Dot2>(
        M.addr.nCells,
        VELA_LAMBDA(label c) {
            const V At = M.diag[c] * t[c] + M.rowOffDiagProduct(c, t);
            q[c] = At;
            return Dot2{scalar(t[c]) * scalar(r[c]), scalar(t[c]) * scalar(At)};
        },
        sums);
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) {
            const V sf = static_cast<V>(scaleFactor(*sums));
            const V dx = sf * t[c] + (r[c] - sf * q[c]) / M.diag[c];
            x[c] = add ? x[c] + dx : dx;
        });
}

// r = b - A x, returning sum |r| (one kernel instead of two).
scalar residualSumMag(const LduMatrix& A, scalar* r, const scalar* x, const scalar* b) {
    A.addressing().updateHalo(x);
    const LduMatrixView M = A.view();
    return parallel_sum_global<scalar>(
        M.addr.nCells, VELA_LAMBDA(label c) {
            const scalar rc = b[c] - M.diag[c] * x[c] - M.rowOffDiagProduct(c, x);
            r[c] = rc;
            return rc < 0 ? -rc : rc;
        });
}

// ---------------------------------------------------------------------------
// Fused coarse levels. Below a few thousand cells a level's kernels are too
// small to fill the GPU and each costs its launch latency (~16 launches per
// level). All levels from the first small one down to the coarsest run as
// one single_block() kernel with block barriers between the steps. The
// descriptors are passed by value as kernel parameters, so a recorded
// V-cycle needs no extra host->device copies.

constexpr int maxFusedLevels = 12;

template <class V>
struct FusedCycle {
    CycleLevel<V> lv[maxFusedLevels];
    int n = 0;               // levels; lv[n-1] is the coarsest
    const V* inv = nullptr;  // coarsest dense inverse, row-major
};

template <class V>
VELA_HD inline void blockGaussSeidel(const BlockContext& ctx, const CycleLevel<V>& L, bool forward) {
    for (label kk = 0; kk < L.nColors; ++kk) {
        const label k = forward ? kk : L.nColors - 1 - kk;
        const label start = L.colorOffsets[k];
        const label* cells = L.colorCells + start;
        const LduMatrixViewT<V>& M = L.M;
        V* x = L.x;
        const V* b = L.b;
        ctx.forEach(L.colorOffsets[k + 1] - start, [&](label i) {
            const label c = cells[i];
            x[c] = (b[c] - M.rowOffDiagProduct(c, x)) / M.diag[c];
        });
    }
}

// Same steps as GAMGHierarchy::cycle() for every fused level.
template <class V>
VELA_HD inline void fusedCycle(const BlockContext& ctx, const FusedCycle<V>& F) {
    const int L = F.n - 1;
    for (int l = 0; l < L; ++l) {
        const CycleLevel<V>& a = F.lv[l];
        const label n = a.M.addr.nCells;
        const V* rr = a.b;
        if (a.nPre > 0) {
            V* x = a.x;
            ctx.forEach(n, [&](label i) { x[i] = 0; });
            for (label s = 0; s < a.nPre; ++s) blockGaussSeidel(ctx, a, true);
            const LduMatrixViewT<V>& M = a.M;
            const V* b = a.b;
            V* r = a.r;
            ctx.forEach(n, [&](label i) { r[i] = b[i] - M.diag[i] * x[i] - M.rowOffDiagProduct(i, x); });
            rr = r;
        }
        const CycleLevel<V>& c = F.lv[l + 1];
        const label* off = c.cellOffsets;
        const label* fc = c.fineCells;
        V* cb = c.b;
        ctx.forEach(c.M.addr.nCells, [&](label k) {
            V s = 0;
            for (label j = off[k]; j < off[k + 1]; ++j) s += rr[fc[j]];
            cb[k] = s;
        });
    }
    {
        const CycleLevel<V>& c = F.lv[L];
        const label n = c.M.addr.nCells;
        const V* inv = F.inv;
        const V* b = c.b;
        V* x = c.x;
        ctx.forEach(n, [&](label i) {
            V s = 0;
            const V* row = inv + static_cast<std::size_t>(i) * n;
            for (label j = 0; j < n; ++j) s += row[j] * b[j];
            x[i] = s;
        });
    }
    for (int l = L - 1; l >= 0; --l) {
        const CycleLevel<V>& a = F.lv[l];
        const CycleLevel<V>& c = F.lv[l + 1];
        const label n = a.M.addr.nCells;
        const LduMatrixViewT<V>& M = a.M;
        V* x = a.x;
        V* t = a.t;
        const V* cx = c.x;
        const label* agg = c.agg;
        ctx.forEach(n, [&](label i) { t[i] = cx[agg[i]]; });
        const bool add = a.nPre > 0;
        if (a.scale) {
            const V* rr = add ? a.r : a.b;
            V* q = a.q;
            Dot2 part;
            for (label i = ctx.thread(); i < n; i += ctx.nThreads()) {
                const V At = M.diag[i] * t[i] + M.rowOffDiagProduct(i, t);
                q[i] = At;
                part = part + Dot2{scalar(t[i]) * scalar(rr[i]), scalar(t[i]) * scalar(At)};
            }
            const Dot2 s = ctx.reduce(part, [](const Dot2& p, const Dot2& o) { return p + o; });
            const V sf = static_cast<V>(scaleFactor(s));
            ctx.forEach(n, [&](label i) {
                const V dx = sf * t[i] + (rr[i] - sf * q[i]) / M.diag[i];
                x[i] = add ? x[i] + dx : dx;
            });
        } else if (add) {
            ctx.forEach(n, [&](label i) { x[i] += t[i]; });
        } else {
            ctx.forEach(n, [&](label i) { x[i] = t[i]; });
        }
        for (label s = 0; s < a.nPost; ++s) blockGaussSeidel(ctx, a, a.postForward);
    }
}

template <class V>
void runFusedCycle(const FusedCycle<V>& F) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) { fusedCycle(ctx, F); });
}

// The fused levels again (double precision), with the level solutions and
// the prolonged correction in shared memory and each row's coefficients in
// colour-ordered ELLPACK form (FusedLevel::ev, filled with the coarse
// matrices). The single block then waits on global memory once per row
// instead of on a chain of index and coefficient gathers. Same operations
// in the same order as fusedCycle, so the results are identical.
constexpr label sharedCycleCells = 2560;  // all fused levels together
constexpr label sharedCycleLevel = 1024;  // largest fused level

struct FusedLevel {
    label n = 0, nColors = 0, xOff = 0;  // xOff: start of this level in the shared solution array
    const label *colorOffsets = nullptr, *cells = nullptr, *position = nullptr;
    const label *ellStart = nullptr, *ellLen = nullptr, *ellCols = nullptr;
    const scalar* ev = nullptr;
    const scalar* diag = nullptr;
    scalar *b = nullptr, *r = nullptr;
    label nPre = 0, nPost = 0;
    bool scale = false, postForward = true;
    const label *cellOffsets = nullptr, *fineCells = nullptr, *agg = nullptr;
};

struct FusedShared {
    FusedLevel lv[maxFusedLevels];
    int n = 0;
    const scalar* inv = nullptr;
    scalar* xTop = nullptr;     // solution of the first fused level (read by the finer levels)
    scalar* scratch = nullptr;  // CPU backend: stands in for shared memory
};

// a * b rounded on its own (never fused into a following add).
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

// Off-diagonal product of the row at colour position p, entries in row
// order (as rowOffDiagProduct).
VELA_HD inline scalar ellRowProduct(const FusedLevel& a, label p, const scalar* x) {
    scalar s = 0;
    label q = a.ellStart[p];
    const label len = a.ellLen[p];
    for (label e = 0; e < len; ++e, q += Coloring::ellSlice) s += a.ev[q] * x[a.ellCols[q]];
    return s;
}

VELA_HD inline void sharedGaussSeidel(const BlockContext& ctx, const FusedLevel& a, scalar* x, bool forward) {
    for (label kk = 0; kk < a.nColors; ++kk) {
        const label k = forward ? kk : a.nColors - 1 - kk;
        const label start = a.colorOffsets[k];
        ctx.forEach(a.colorOffsets[k + 1] - start, [&](label i) {
            const label p = start + i;
            const label c = a.cells[p];
            x[c] = (a.b[c] - ellRowProduct(a, p, x)) / a.diag[c];
        });
    }
}

VELA_HD inline void fusedCycleShared(const BlockContext& ctx, const FusedShared& F, scalar* X, scalar* T, scalar* Q) {
    const int L = F.n - 1;
    for (int l = 0; l < L; ++l) {
        const FusedLevel& a = F.lv[l];
        const label n = a.n;
        const scalar* rr = a.b;
        if (a.nPre > 0) {
            scalar* x = X + a.xOff;
            ctx.forEach(n, [&](label i) { x[i] = 0; });
            for (label s = 0; s < a.nPre; ++s) sharedGaussSeidel(ctx, a, x, true);
            scalar* r = a.r;
            ctx.forEach(n, [&](label i) { r[i] = a.b[i] - a.diag[i] * x[i] - ellRowProduct(a, a.position[i], x); });
            rr = r;
        }
        const FusedLevel& c = F.lv[l + 1];
        ctx.forEach(c.n, [&](label k) {
            scalar s = 0;
            for (label j = c.cellOffsets[k]; j < c.cellOffsets[k + 1]; ++j) s += rr[c.fineCells[j]];
            c.b[k] = s;
        });
    }
    {
        const FusedLevel& c = F.lv[L];
        const label n = c.n;
        scalar* x = X + c.xOff;
        ctx.forEach(n, [&](label i) {
            scalar s = 0;
            const scalar* row = F.inv + static_cast<std::size_t>(i) * n;
            for (label j = 0; j < n; ++j) s += row[j] * c.b[j];
            x[i] = s;
        });
    }
    for (int l = L - 1; l >= 0; --l) {
        const FusedLevel& a = F.lv[l];
        const FusedLevel& c = F.lv[l + 1];
        const label n = a.n;
        scalar* x = X + a.xOff;
        const scalar* cx = X + c.xOff;
        ctx.forEach(n, [&](label i) { T[i] = cx[c.agg[i]]; });
        const bool add = a.nPre > 0;
        if (a.scale) {
            const scalar* rr = add ? a.r : a.b;
            Dot2 part;
            for (label i = ctx.thread(); i < n; i += ctx.nThreads()) {
                // diag * t is rounded on its own, then added (as the
                // compiled fusedCycle does: its product has several
                // branches, so the multiply is not fused with the add).
                const scalar At = mulRn(a.diag[i], T[i]) + ellRowProduct(a, a.position[i], T);
                Q[i] = At;
                part = part + Dot2{T[i] * rr[i], T[i] * At};
            }
            const Dot2 s = ctx.reduce(part, [](const Dot2& p, const Dot2& o) { return p + o; });
            const scalar sf = scaleFactor(s);
            ctx.forEach(n, [&](label i) {
                const scalar dx = sf * T[i] + (rr[i] - sf * Q[i]) / a.diag[i];
                x[i] = add ? x[i] + dx : dx;
            });
        } else if (add) {
            ctx.forEach(n, [&](label i) { x[i] += T[i]; });
        } else {
            ctx.forEach(n, [&](label i) { x[i] = T[i]; });
        }
        for (label s = 0; s < a.nPost; ++s) sharedGaussSeidel(ctx, a, x, a.postForward);
    }
    ctx.forEach(F.lv[0].n, [&](label i) { F.xTop[i] = X[i]; });
}

void runFusedCycleShared(const FusedShared& F) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
#if defined(__CUDA_ARCH__)
        __shared__ scalar sX[sharedCycleCells];
        __shared__ scalar sT[sharedCycleLevel];
        __shared__ scalar sQ[sharedCycleLevel];
        fusedCycleShared(ctx, F, sX, sT, sQ);
#else
        fusedCycleShared(ctx, F, F.scratch, F.scratch + sharedCycleCells, F.scratch + sharedCycleCells + sharedCycleLevel);
#endif
    });
}

// Single-precision copy of a level's matrix for mixed-precision cycles:
// diagonal and row-ordered off-diagonal coefficients, one kernel.
void toSingle(const LduMatrixView& M, label nnz, float* diag, float* rowValues) {
    const label n = M.addr.nCells;
    parallel_for(
        n + nnz, VELA_LAMBDA(label i) {
            if (i < n) {
                diag[i] = static_cast<float>(M.diag[i]);
            } else {
                rowValues[i - n] = static_cast<float>(M.rowCoeff(i - n));
            }
        });
}

// Galerkin coarse-matrix update for levels whose finer level is small,
// fused the same way.
struct GalerkinLevel {
    LduMatrixView fine;
    scalar *diag = nullptr, *upper = nullptr, *lower = nullptr;  // lower null when symmetric
    label nCells = 0, nFaces = 0;
    const label *cellOffsets = nullptr, *fineCells = nullptr, *innerOffsets = nullptr, *innerFaces = nullptr,
                *faceOffsets = nullptr, *fineFaces = nullptr;
    // Interface entries of the finer level (fine row-entry indices k, whose
    // coefficient is fine.rowCoeff(k)): those inside a coarse cell go to its
    // diagonal; the others to a coarse face, ~k when they belong to its
    // lower coefficient. Null when the finer level has none.
    const label *ifaceDiagOffsets = nullptr, *ifaceDiagEntries = nullptr, *ifaceFaceOffsets = nullptr,
                *ifaceFaceEntries = nullptr;
    // Processor (halo) entries of the finer level, fine row-entry indices:
    // halo entry i becomes coarse interface coefficient nFaces + i.
    const label* haloEntries = nullptr;
    label nHaloEntries = 0;
};

// Colour-ordered coefficients of a fused level for fusedCycleShared (as
// LduMatrix::cacheSweepValues computes them).
struct EllFill {
    LduMatrixView M;
    const label *cells = nullptr, *ellStart = nullptr, *ellLen = nullptr;
    scalar* ev = nullptr;
};

VELA_HD inline void fillEll(const BlockContext& ctx, const EllFill& f) {
    ctx.forEach(f.M.addr.nCells, [&](label p) {
        const label k0 = f.M.addr.rowOffsets[f.cells[p]];
        label q = f.ellStart[p];
        const label len = f.ellLen[p];
        for (label e = 0; e < len; ++e, q += Coloring::ellSlice) f.ev[q] = f.M.rowCoeff(k0 + e);
    });
}

struct EllFills {
    EllFill ell[maxFusedLevels];
    int n = 0;
};

void fillEllFused(const EllFills& F) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
        for (int l = 0; l < F.n; ++l) fillEll(ctx, F.ell[l]);
    });
}

struct GalerkinFused {
    GalerkinLevel lv[maxFusedLevels];
    int n = 0;
};

VELA_HD inline void galerkinDiag(label c, const GalerkinLevel& g) {
    scalar s = 0;
    for (label k = g.cellOffsets[c]; k < g.cellOffsets[c + 1]; ++k) s += g.fine.diag[g.fineCells[k]];
    for (label k = g.innerOffsets[c]; k < g.innerOffsets[c + 1]; ++k) {
        const label f = g.innerFaces[k];
        s += g.fine.upper[f] + g.fine.lower[f];
    }
    if (g.ifaceDiagOffsets) {
        for (label k = g.ifaceDiagOffsets[c]; k < g.ifaceDiagOffsets[c + 1]; ++k)
            s += g.fine.rowCoeff(g.ifaceDiagEntries[k]);
    }
    g.diag[c] = s;
}

VELA_HD inline void galerkinFace(label cf, const GalerkinLevel& g) {
    scalar su = 0, sl = 0;
    for (label k = g.faceOffsets[cf]; k < g.faceOffsets[cf + 1]; ++k) {
        const label e = g.fineFaces[k];
        if (e >= 0) {
            su += g.fine.upper[e];
            sl += g.fine.lower[e];
        } else {
            su += g.fine.lower[~e];
            sl += g.fine.upper[~e];
        }
    }
    if (g.ifaceFaceOffsets) {
        for (label k = g.ifaceFaceOffsets[cf]; k < g.ifaceFaceOffsets[cf + 1]; ++k) {
            const label q = g.ifaceFaceEntries[k];
            if (q >= 0)
                su += g.fine.rowCoeff(q);
            else
                sl += g.fine.rowCoeff(~q);
        }
    }
    g.upper[cf] = su;
    if (g.lower) g.lower[cf] = sl;
}

void galerkinUpdate(const GalerkinLevel& g) {
    parallel_for(g.nCells, VELA_LAMBDA(label c) { galerkinDiag(c, g); });
    parallel_for(g.nFaces, VELA_LAMBDA(label cf) { galerkinFace(cf, g); });
    if (g.nHaloEntries > 0) {
        parallel_for(
            g.nHaloEntries, VELA_LAMBDA(label i) {
                const scalar a = g.fine.rowCoeff(g.haloEntries[i]);
                g.upper[g.nFaces + i] = a;
                if (g.lower) g.lower[g.nFaces + i] = a;
            });
    }
}

void galerkinUpdateFused(const GalerkinFused& G) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
        for (int l = 0; l < G.n; ++l) {
            const GalerkinLevel& g = G.lv[l];
            ctx.forEach(g.nCells, [&](label c) { galerkinDiag(c, g); });
            ctx.forEach(g.nFaces, [&](label cf) { galerkinFace(cf, g); });
        }
    });
}

// Coarse diagonals only (the off-diagonals are current).
void galerkinDiagonal(const GalerkinLevel& g) {
    parallel_for(g.nCells, VELA_LAMBDA(label c) { galerkinDiag(c, g); });
}

void galerkinDiagonalFused(const GalerkinFused& G) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
        for (int l = 0; l < G.n; ++l) {
            const GalerkinLevel& g = G.lv[l];
            ctx.forEach(g.nCells, [&](label c) { galerkinDiag(c, g); });
        }
    });
}

// Coarsest-level inverse on the device: Gauss-Jordan elimination with
// partial pivoting of [A | I] in one thread block (no copies to the host;
// pivots are chosen as in the host LU of invertDense). A singular matrix
// (pure Neumann pressure) is regularised with the same rank-one shift.
constexpr label maxDeviceInverse = 256;

struct DeviceInverse {
    LduMatrixView A;
    scalar* aug = nullptr;  // [n][2n] workspace
    scalar* fac = nullptr;  // [n] workspace
    scalar* inv = nullptr;  // [n][n] result
};

struct PivotCand {
    scalar v;
    label i;
};

VELA_HD inline void assembleAugmented(const BlockContext& ctx, const DeviceInverse& D, scalar shift) {
    const label n = D.A.addr.nCells;
    const label w = 2 * n;
    scalar* aug = D.aug;
    ctx.forEach(n * w, [&](label k) {
        const label i = k / w, j = k % w;
        aug[k] = j < n ? shift : (j - n == i ? scalar(1) : scalar(0));
    });
    const LduMatrixView& A = D.A;
    ctx.forEach(n, [&](label c) { aug[c * w + c] += A.diag[c]; });
    ctx.forEach(A.addr.nFaces, [&](label f) {
        const label l = A.addr.lowerAddr[f], u = A.addr.upperAddr[f];
        aug[l * w + u] += A.upper[f];
        aug[u * w + l] += A.lower[f];
    });
    if (A.addr.nCoeffs > A.addr.nFaces) {
        // Interface entries (only when the finest level is the coarsest).
        ctx.forEach(n, [&](label c) {
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                if (A.addr.isInterfaceEntry(A.addr.rowEntries[k])) aug[c * w + A.addr.rowCols[k]] += A.rowCoeff(k);
            }
        });
    }
}

// Returns the smallest pivot magnitude (0 if a pivot was exactly zero).
VELA_HD inline scalar gaussJordan(const BlockContext& ctx, const DeviceInverse& D) {
    const label n = D.A.addr.nCells;
    const label w = 2 * n;
    scalar* aug = D.aug;
    scalar* fac = D.fac;
    scalar minPivot = 1e300;
    for (label k = 0; k < n; ++k) {
        PivotCand best{-1, n};
        for (label i = k + ctx.thread(); i < n; i += ctx.nThreads()) {
            const scalar a = aug[i * w + k];
            const scalar m = a < 0 ? -a : a;
            if (m > best.v) best = PivotCand{m, i};
        }
        best = ctx.reduce(best, [](const PivotCand& a, const PivotCand& b) {
            return (a.v > b.v || (a.v == b.v && a.i < b.i)) ? a : b;
        });
        const label p = best.i;
        if (p != k) {
            ctx.forEach(w - k, [&](label jj) {
                const label j = k + jj;
                const scalar tmp = aug[k * w + j];
                aug[k * w + j] = aug[p * w + j];
                aug[p * w + j] = tmp;
            });
        }
        const scalar d = aug[k * w + k];
        minPivot = best.v < minPivot ? best.v : minPivot;
        if (d == 0) return 0;
        ctx.forEach(n, [&](label i) { fac[i] = aug[i * w + k]; });
        // Normalise the pivot row (its columns < k are already zero).
        ctx.forEach(w - k, [&](label jj) { aug[k * w + k + jj] /= d; });
        ctx.forEach((n - 1) * (w - k), [&](label idx) {
            label i = idx / (w - k);
            if (i >= k) ++i;  // skip the pivot row
            const label j = k + idx % (w - k);
            aug[i * w + j] -= fac[i] * aug[k * w + j];
        });
    }
    return minPivot;
}

// Coarsest levels up to this size are eliminated in shared memory: the
// elimination is a long chain of dependent steps, each waiting for global
// memory otherwise. Same operations in the same order either way.
[[maybe_unused]] constexpr label maxSharedInverse = 40;

void invertOnDevice(const DeviceInverse& Dg) {
    single_block(VELA_LAMBDA(const BlockContext& ctx) {
        DeviceInverse D = Dg;
#if defined(__CUDA_ARCH__)
        __shared__ scalar sAug[2 * maxSharedInverse * maxSharedInverse];
        __shared__ scalar sFac[maxSharedInverse];
        if (D.A.addr.nCells <= maxSharedInverse) {
            D.aug = sAug;
            D.fac = sFac;
        }
#endif
        const label n = D.A.addr.nCells;
        const LduMatrixView& A = D.A;
        scalar part = 0;
        for (label c = ctx.thread(); c < n; c += ctx.nThreads()) {
            const scalar m = A.diag[c] < 0 ? -A.diag[c] : A.diag[c];
            part = m > part ? m : part;
        }
        const scalar maxDiag = ctx.reduce(part, [](scalar a, scalar b) { return a < b ? b : a; });
        assembleAugmented(ctx, D, 0);
        const scalar minPivot = gaussJordan(ctx, D);
        if (minPivot < 1e-10 * maxDiag) {
            assembleAugmented(ctx, D, maxDiag / n);
            gaussJordan(ctx, D);
        }
        scalar* inv = D.inv;
        const scalar* aug = D.aug;
        ctx.forEach(n * n, [&](label k) { inv[k] = aug[(k / n) * 2 * n + n + k % n]; });
    });
}

// Block-local Gauss-Seidel on the separate coarse levels (default;
// VELA_GAMG_BLOCK_GS=0 restores one kernel per colour).
bool blockLocalSmoothing() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_GAMG_BLOCK_GS");
        return e ? std::atoi(e) != 0 : true;
    }();
    return on && !dist::active();
}

// faceAreaPair weights: faceAreaWeights magnitude in fvSolution, or
// VELA_GAMG_FACE_WEIGHTS=magnitude for every GAMG solve (benchmarks).
bool magnitudeFaceWeights(const SolverControls& c) {
    static const bool env = [] {
        const char* e = std::getenv("VELA_GAMG_FACE_WEIGHTS");
        return e && std::string(e) == "magnitude";
    }();
    return env || c.faceAreaWeights == "magnitude";
}

// Fused levels run with their vectors in shared memory
// (VELA_GAMG_SHARED_FUSE=0 restores the global-memory kernel).
bool sharedFusedOn() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_GAMG_SHARED_FUSE");
        return e ? std::atoi(e) != 0 : true;
    }();
    return on;
}

// Cells below which levels are fused (VELA_GAMG_FUSE_CELLS, 0 disables).
// Decomposed runs do not fuse: the correction scaling of every level is
// summed over all processes, which a single thread block cannot do.
label fuseThreshold() {
    static const label t = [] {
        const char* e = std::getenv("VELA_GAMG_FUSE_CELLS");
        return e ? static_cast<label>(std::atol(e)) : label(1024);
    }();
    return dist::active() ? label(0) : t;
}

// residualSumMag without waiting for the host: the sum goes to *out.
void residualSumMagTo(const LduMatrix& A, scalar* r, const scalar* x, const scalar* b, scalar* out) {
    A.addressing().updateHalo(x);
    const LduMatrixView M = A.view();
    parallel_sum_to_global<scalar>(
        M.addr.nCells,
        VELA_LAMBDA(label c) {
            const scalar rc = b[c] - M.diag[c] * x[c] - M.rowOffDiagProduct(c, x);
            r[c] = rc;
            return rc < 0 ? -rc : rc;
        },
        out);
}

}  // namespace

struct GAMGHierarchy::Level {
    // Levels >= 1 own their addressing and matrix.
    std::unique_ptr<LduAddressing> addr;
    LduMatrix A;

    // Transfer from the finer level (l-1) to this level (l >= 1).
    Array<label> agg;                       // fine cell -> coarse cell
    Array<label> cellOffsets, fineCells;    // coarse cell -> fine cells
    Array<label> innerOffsets, innerFaces;  // coarse cell -> fine faces inside it
    Array<label> faceOffsets, fineFaces;    // coarse face -> signed fine faces
    // Interface entries of the finer level (level 1 only), see GalerkinLevel.
    Array<label> ifaceDiagOffsets, ifaceDiagEntries, ifaceFaceOffsets, ifaceFaceEntries;
    // Processor (halo) entries of the finer level, see GalerkinLevel.
    Array<label> haloEntries;

    // Work vectors for this level.
    Array<scalar> x, b, r, t, q;
    // Colour-ordered coefficients of a fused level (fusedCycleShared).
    Array<scalar> fusedEll;

    // Mixed-precision cycles: single-precision matrix (diagonal and
    // row-ordered off-diagonals) and work vectors.
    Array<float> diagF, rowF;
    Array<float> xf, bf, rf, tf, qf;
};

// The gathered coarse level of a decomposed run and the serial hierarchy
// below it (processor agglomeration).
struct GAMGHierarchy::Agglomerated {
    label N = 0;       // cells over all processes
    label offset = 0;  // global index of this process's first cell
    // This process's entries in gathering order: kind 0 diagonal (index =
    // cell), 1 face upper coefficient, 2 face lower coefficient (index =
    // face), 3 interface entry (index = row entry k, value upper[e] * w,
    // times the donor weight for an interpolated halo slot).
    std::vector<std::pair<int, label>> local;
    std::vector<scalar> localWeight;  // donor weight of each local entry (1 unless interpolated)
    // Gathered entries (all processes, rank order): destination 0 diagonal,
    // 1 upper, 2 lower of the gathered matrix, and its index there.
    std::vector<std::pair<int, label>> dest;
    std::unique_ptr<LduAddressing> addr;
    LduMatrix A;
    std::unique_ptr<GAMGHierarchy> inner;
    Array<scalar> x, b;
};

GAMGHierarchy::GAMGHierarchy(const SolverControls& c) : controls_(c) {}
GAMGHierarchy::~GAMGHierarchy() = default;

label GAMGHierarchy::nCells(label level) const {
    return level == 0 ? fineAddr_->nCells() : levels_[level]->addr->nCells();
}

const LduMatrix& GAMGHierarchy::matrix(label l) const { return l == 0 ? *fine_ : levels_[l]->A; }

void GAMGHierarchy::agglomerate(const LduMatrix& A) {
    levels_.clear();
    agglomerated_ = false;
    aggFaceAreas_.clear();
    agg_.reset();
    fineAddr_ = &A.addressing();
    levels_.push_back(std::make_unique<Level>());

    const label target =
        std::max(controls_.nCellsInCoarsestLevel, fuseThreshold() > 0 ? fusedCoarsestTarget : gpuCoarsestTarget);

    // Host copies of the current level's addressing and face weights.
    std::vector<label> lower = fineAddr_->hostLower(), upper = fineAddr_->hostUpper();
    std::vector<scalar> weight;
    {
        std::vector<scalar> u(A.upper().size()), l(A.lower().size());
        // Device -> host copy of coefficient magnitudes.
        mem::copyBackendToHost(u.data(), A.upper().data(), sizeof(scalar) * u.size());
        mem::copyBackendToHost(l.data(), A.lower().data(), sizeof(scalar) * l.size());
        weight.resize(fineAddr_->nFaces());  // two-sided faces (interface coefficients follow)
        for (std::size_t f = 0; f < weight.size(); ++f) weight[f] = std::abs(u[f]) + std::abs(l[f]);
    }
    // faceAreaPair: geometric weights where the matrix comes from a mesh.
    // On the pitzDaily cases they need 15-30% fewer V-cycles than the
    // coefficient magnitudes (algebraicPair).
    const std::vector<scalar>& areas = fineAddr_->hostFaceAreas(magnitudeFaceWeights(controls_));
    const bool areaWeights =
        controls_.agglomerator != "algebraicPair" && areas.size() >= static_cast<std::size_t>(fineAddr_->nFaces());
    if (areaWeights) weight.assign(areas.begin(), areas.begin() + fineAddr_->nFaces());
    // Interface entries weighted by their face area too when every coupled
    // face has one.
    const bool ifcAreaWeights = areaWeights && areas.size() == static_cast<std::size_t>(fineAddr_->nCoeffs());
    label nFine = fineAddr_->nCells();

    // Interface entries of the finest level (coupled patches) between local
    // cells: fine row entries k (row ifRow, column ifCol). Agglomeration
    // treats them as extra connections, so aggregates form across cyclic
    // and AMI couplings; the coarse levels are plain LDU matrices.
    std::vector<label> ifEntry, ifRow, ifCol;
    std::vector<scalar> ifWeight;
    if (fineAddr_->hasInterfaces()) {
        const LduAddressing& ad = *fineAddr_;
        const auto& off = ad.hostRowOffsets();
        const auto& ent = ad.hostRowEntries();
        const auto& col = ad.hostRowCols();
        const auto& rw = ad.hostRowWeights();
        std::vector<scalar> u(A.upper().size());
        mem::copyBackendToHost(u.data(), A.upper().data(), sizeof(scalar) * u.size());
        for (label c = 0; c < nFine; ++c) {
            for (label k = off[c]; k < off[c + 1]; ++k) {
                if (ent[k] < ad.nFaces()) continue;
                if (col[k] >= nFine) continue;  // processor (halo) entry, see below
                ifEntry.push_back(k);
                ifRow.push_back(c);
                ifCol.push_back(col[k]);
                const scalar w = rw.empty() ? scalar(1) : rw[k];
                ifWeight.push_back(ifcAreaWeights ? areas[ent[k]] * w : std::abs(u[ent[k]] * w));
            }
        }
    }

    bool forward = true;
    // Decomposed runs: every process needs the same number of levels (each
    // level's correction scaling is a sum over all of them). A process that
    // has reached its target, or stagnates, while others still coarsen
    // repeats its level unchanged; the hierarchy stops when none coarsens.
    auto anyProcess = [](bool v) {
        scalar x = v ? scalar(1) : scalar(0);
        globalSumInPlace(&x);
        return x > 0;
    };
    while (static_cast<label>(levels_.size()) < controls_.maxLevels) {
        if (dist::active() && dist::gatherHook() && levels_.size() > 1 && agglomerateCells() > 0) {
            scalar total = static_cast<scalar>(nFine);
            globalSumInPlace(&total);  // the same decision on every process
            if (total <= static_cast<scalar>(agglomerateCells())) {
                agglomerated_ = true;
                // Summed face areas of this level, so that the gathered
                // hierarchy keeps agglomerating on face area (faceAreaPair).
                if (areaWeights) aggFaceAreas_.assign(weight.begin(), weight.begin() + lower.size());
                break;
            }
        }
        const bool want = nFine > target;
        if (!dist::active() && !want) break;
        const bool withIfc = levels_.size() == 1 && !ifEntry.empty();
        const label nf = static_cast<label>(lower.size());
        if (withIfc) {
            // Pairing graph and coarse faces over faces + interface entries
            // (self-couplings, row == col, only feed the diagonal).
            for (std::size_t i = 0; i < ifEntry.size(); ++i) {
                lower.push_back(ifRow[i]);
                upper.push_back(ifCol[i]);
                weight.push_back(ifRow[i] == ifCol[i] ? scalar(0) : ifWeight[i]);
            }
        }
        // One pairing pass per level (~2x coarsening), as in OpenFOAM:
        // two passes per level save levels but cost 1.4-2x more cycles.
        label nCoarse = 0;
        std::vector<label> agg;
        if (want) agg = pairMatch(nFine, lower, upper, weight, nCoarse, forward);
        forward = !forward;
        const bool coarsens = want && !(nCoarse >= nFine * 0.9 || nCoarse < 1);  // else stagnation
        if (!dist::active() && !coarsens) break;
        if (dist::active()) {
            if (!anyProcess(coarsens)) break;
            if (!coarsens) {
                agg.resize(static_cast<std::size_t>(nFine));
                for (label c = 0; c < nFine; ++c) agg[static_cast<std::size_t>(c)] = c;
                nCoarse = nFine;
            }
        }

        std::vector<label> cLower, cUpper, f2c;
        coarseFaces(lower, upper, agg, cLower, cUpper, f2c);
        std::vector<label> f2cIfc;
        if (withIfc) {
            f2cIfc.assign(f2c.begin() + nf, f2c.end());
            f2c.resize(nf);
            lower.resize(nf);
            upper.resize(nf);
            weight.resize(nf);
        }

        auto lev = std::make_unique<Level>();
        // Processor (halo) entries of the finer level: each stays one
        // coarse interface entry from the coarse cell of its row to the same
        // halo slot, filled by the coarsened halo exchange (no merging, so
        // both sides keep the processor-face order).
        const LduAddressing& fa = levels_.size() == 1 ? *fineAddr_ : *levels_.back()->addr;
        if (fa.nHalo() > 0) {
            InterfaceAddressing hifc;
            std::vector<label> hk;
            const auto& off = fa.hostRowOffsets();
            const auto& col = fa.hostRowCols();
            for (label c = 0; c < nFine; ++c) {
                for (label k = off[c]; k < off[c + 1]; ++k) {
                    if (col[k] < nFine) continue;
                    hifc.coeff.push_back(static_cast<label>(hk.size()));
                    hifc.row.push_back(agg[c]);
                    hifc.col.push_back(nCoarse + col[k] - nFine);
                    hk.push_back(k);
                }
            }
            hifc.nCoeffs = static_cast<label>(hk.size());
            if (!fa.haloExchange()) throw std::logic_error("GAMG: halo columns without a halo exchange");
            auto ex = fa.haloExchange()->coarsened(agg, nCoarse);
            if (!ex) throw std::logic_error("GAMG: this halo exchange cannot be coarsened");
            lev->addr = std::make_unique<LduAddressing>(nCoarse, cLower, cUpper, std::move(hifc));
            lev->addr->setHaloExchange(std::move(ex));
            lev->haloEntries.assign(hk);
        } else {
            lev->addr = std::make_unique<LduAddressing>(nCoarse, cLower, cUpper);
        }
        lev->A = LduMatrix(*lev->addr);

        std::vector<label> cells(nFine);
        for (label c = 0; c < nFine; ++c) cells[c] = c;
        std::vector<label> off, items;
        groupBy(nCoarse, agg, cells, off, items);
        lev->agg.assign(agg);
        lev->cellOffsets.assign(off);
        lev->fineCells.assign(items);

        std::vector<label> innerKey, innerItem, faceKey, faceItem;
        for (label f = 0; f < static_cast<label>(f2c.size()); ++f) {
            if (f2c[f] == insideAggregate) {
                innerKey.push_back(agg[lower[f]]);
                innerItem.push_back(f);
            } else {
                const label cf = entryFace(f2c[f]);
                faceKey.push_back(cf);
                faceItem.push_back(f2c[f] >= 0 ? f : ~f);
            }
        }
        groupBy(nCoarse, innerKey, innerItem, off, items);
        lev->innerOffsets.assign(off);
        lev->innerFaces.assign(items);
        groupBy(static_cast<label>(cLower.size()), faceKey, faceItem, off, items);
        lev->faceOffsets.assign(off);
        lev->fineFaces.assign(items);

        std::vector<scalar> cw(cLower.size(), 0);
        for (std::size_t f = 0; f < f2c.size(); ++f) {
            if (f2c[f] != insideAggregate) cw[entryFace(f2c[f])] += weight[f];
        }
        if (withIfc) {
            std::vector<label> dKey, dItem, fKey, fItem;
            for (std::size_t i = 0; i < f2cIfc.size(); ++i) {
                if (f2cIfc[i] == insideAggregate) {
                    dKey.push_back(agg[ifRow[i]]);
                    dItem.push_back(ifEntry[i]);
                } else {
                    const label cf = entryFace(f2cIfc[i]);
                    fKey.push_back(cf);
                    // Not flipped: row is the coarse face's owner -> upper.
                    fItem.push_back(f2cIfc[i] >= 0 ? ifEntry[i] : ~ifEntry[i]);
                    cw[cf] += ifWeight[i];
                }
            }
            groupBy(nCoarse, dKey, dItem, off, items);
            lev->ifaceDiagOffsets.assign(off);
            lev->ifaceDiagEntries.assign(items);
            groupBy(static_cast<label>(cLower.size()), fKey, fItem, off, items);
            lev->ifaceFaceOffsets.assign(off);
            lev->ifaceFaceEntries.assign(items);
        }
        lower = std::move(cLower);
        upper = std::move(cUpper);
        weight = std::move(cw);
        nFine = nCoarse;
        levels_.push_back(std::move(lev));
    }

    for (std::size_t l = 0; l < levels_.size(); ++l) {
        Level& lev = *levels_[l];
        const label n = nCells(static_cast<label>(l));
        lev.x = Array<scalar>(n);
        lev.b = Array<scalar>(n);
        lev.r = Array<scalar>(n);
        lev.t = Array<scalar>(n);
        lev.q = Array<scalar>(n);
    }
    const label nL = static_cast<label>(levels_.size());
    fuseStart_ = nL;
    if (fuseThreshold() > 0 && nL > 1) {
        label f = nL - 1;
        while (f > 0 && nCells(f - 1) <= fuseThreshold() && nL - (f - 1) <= maxFusedLevels) --f;
        // Fusing only the coarsest level would gain nothing.
        if (f < nL - 1) fuseStart_ = f;
    }
    scaleSums_ = Array<scalar>(2 * nL);
    for (auto& g : graphs_) g = std::make_unique<CapturedGraph>();
}

void GAMGHierarchy::update(const LduMatrix& A) {
    if (!fineAddr_ || &A.addressing() != fineAddr_ || levels_.empty()) {
        agglomerate(A);
    }
    fine_ = &A;

    const label nL = static_cast<label>(levels_.size());
    // Coarse matrices become asymmetric with the fine one; do it first so
    // that every view below is final. With interface entries the two sides
    // of a coarse face come from different entries, so they are stored
    // separately too.
    if (A.asymmetric() || A.addressing().hasInterfaces()) {
        for (label l = 1; l < nL; ++l) {
            if (levels_[l]->A.symmetric()) levels_[l]->A.lower();
        }
    }
    GalerkinFused fused;
    for (label l = 1; l < nL; ++l) {
        Level& lev = *levels_[l];
        GalerkinLevel g;
        g.fine = matrix(l - 1).view();
        g.diag = lev.A.diag().data();
        g.upper = lev.A.upper().data();
        g.lower = lev.A.asymmetric() ? lev.A.lower().data() : nullptr;
        g.nCells = lev.addr->nCells();
        g.nFaces = lev.addr->nFaces();
        g.cellOffsets = lev.cellOffsets.data();
        g.fineCells = lev.fineCells.data();
        g.innerOffsets = lev.innerOffsets.data();
        g.innerFaces = lev.innerFaces.data();
        g.faceOffsets = lev.faceOffsets.data();
        g.fineFaces = lev.fineFaces.data();
        if (!lev.ifaceDiagOffsets.empty()) {
            g.ifaceDiagOffsets = lev.ifaceDiagOffsets.data();
            g.ifaceDiagEntries = lev.ifaceDiagEntries.data();
            g.ifaceFaceOffsets = lev.ifaceFaceOffsets.data();
            g.ifaceFaceEntries = lev.ifaceFaceEntries.data();
        }
        if (lev.haloEntries.size() > 0) {
            g.haloEntries = lev.haloEntries.data();
            g.nHaloEntries = static_cast<label>(lev.haloEntries.size());
        }
        // Coarse diagonal: fine diagonals + both coefficients of faces inside
        // the aggregate. Coarse off-diagonals: sums of fine face coefficients,
        // swapping upper/lower where the coarse face orientation is reversed.
        if (l - 1 >= fuseStart_) {
            if (g.nHaloEntries > 0) throw std::logic_error("GAMG: fused levels with processor entries");
            fused.lv[fused.n++] = g;
        } else {
            galerkinUpdate(g);
        }
    }
    if (fused.n > 0) galerkinUpdateFused(fused);
    if (fused.n > 0 && sharedFusedCycle()) {
        EllFills ells;
        // Colour-ordered coefficients of the fused levels that are swept
        // (all but the coarsest).
        for (label l = fuseStart_; l < nL - 1; ++l) {
            const LduMatrix& M = matrix(l);
            const Coloring& col = M.addressing().coloring();
            Level& lev = *levels_[l];
            if (lev.fusedEll.size() != col.nEll) lev.fusedEll = Array<scalar>(col.nEll);
            EllFill& f = ells.ell[ells.n++];
            f.M = M.view();
            f.cells = col.cells.data();
            f.ellStart = col.ellStart.data();
            f.ellLen = col.ellLen.data();
            f.ev = lev.fusedEll.data();
        }
        fillEllFused(ells);
    }
    // Row-ordered coefficients for the levels swept with separate kernels
    // (fused levels are small enough to stay in cache).
    A.cacheSweepValues();
    for (label l = 1; l < std::min(fuseStart_, nL); ++l) levels_[l]->A.cacheSweepValues();
    updateCoarsest();
    // Build the lazily computed colourings now: the V-cycle is recorded as
    // a graph, and nothing may allocate or copy to the device while recording.
    for (label l = 0; l < nL; ++l) (void)matrix(l).addressing().coloring();
    // (Decomposed runs have an iterative coarsest level, so no mixed precision.)
    mixed_ = mixedAvailable && controls_.mixedPrecision && coarseDenseN_ > 0;
    if (mixed_) refreshSingle();
}

bool GAMGHierarchy::sharedFusedCycle() const {
    const label nL = static_cast<label>(levels_.size());
    if (!sharedFusedOn() || fuseStart_ >= nL - 1) return false;
    label total = 0;
    for (label l = fuseStart_; l < nL; ++l) {
        const label n = nCells(l);
        if (n > sharedCycleLevel) return false;
        total += n;
    }
    return total <= sharedCycleCells;
}

void GAMGHierarchy::updateDiagonal(const LduMatrix& A) {
    const label nL = static_cast<label>(levels_.size());
    if (!fineAddr_ || &A.addressing() != fineAddr_ || fine_ != &A || nL == 0 || agglomerated_ || dist::active()) {
        update(A);
        return;
    }
    // The same sums as update, without touching the coarse off-diagonals
    // (mutable access to them would drop their cached sweep values).
    GalerkinFused fused;
    for (label l = 1; l < nL; ++l) {
        Level& lev = *levels_[l];
        GalerkinLevel g;
        g.fine = matrix(l - 1).view();
        g.diag = lev.A.diag().data();
        g.nCells = lev.addr->nCells();
        g.cellOffsets = lev.cellOffsets.data();
        g.fineCells = lev.fineCells.data();
        g.innerOffsets = lev.innerOffsets.data();
        g.innerFaces = lev.innerFaces.data();
        if (!lev.ifaceDiagOffsets.empty()) {
            g.ifaceDiagOffsets = lev.ifaceDiagOffsets.data();
            g.ifaceDiagEntries = lev.ifaceDiagEntries.data();
        }
        if (l - 1 >= fuseStart_) {
            fused.lv[fused.n++] = g;
        } else {
            galerkinDiagonal(g);
        }
    }
    if (fused.n > 0) galerkinDiagonalFused(fused);
    updateCoarsest();
    if (mixed_) refreshSingle();
}

void GAMGHierarchy::updateCoarsest() {
    const label L = static_cast<label>(levels_.size()) - 1;
    const LduMatrix& A = matrix(L);
    const label n = A.nCells();
    // Decomposed runs: the coarsest levels of all processes are gathered
    // into one dense matrix that every process inverts (one gather per
    // V-cycle); if that is too large, solved iteratively over all
    // processes, with the processor coupling.
    gatherN_ = 0;
    if (agglomerated_) {
        coarseDenseN_ = 0;
        setupAgglomerated();
        return;
    }
    if (dist::active() && setupGatheredCoarsest()) {
        coarseDenseN_ = 0;
        return;
    }
    if (n > maxDenseCoarsest || dist::active()) {
        coarseDenseN_ = 0;
        if (!coarseSolver_) {
            SolverControls c = controls_;
            c.preconditioner = "DIC";
            c.tolerance = 0;
            c.relTol = 1e-2;
            c.maxIter = 100;
            c.minIter = 0;
            // Coarse levels of matrices with interface entries store both
            // triangles; the fine matrix tells whether they are symmetric.
            if (fine_->asymmetric()) {
                coarseSolver_ = std::make_unique<PBiCGStab>(c);
            } else {
                coarseSolver_ = std::make_unique<PCG>(c);
            }
        }
        return;
    }

    if (n <= maxDeviceInverse) {
        ensureSize(coarseInv_, n * n);
        ensureSize(invAug_, 2 * n * n);
        ensureSize(invFac_, n);
        DeviceInverse D;
        D.A = A.view();
        D.aug = invAug_.data();
        D.fac = invFac_.data();
        D.inv = coarseInv_.data();
        const prof::ScopedTag tag(prof::kernelTiming() ? "GAMG coarsest-level inverse (device)" : std::string());
        invertOnDevice(D);
        coarseDenseN_ = n;
        return;
    }

    const LduAddressing& ad = A.addressing();
    std::vector<scalar> diag(n), up(ad.nCoeffs()), lo(ad.nFaces());
    if (n > 0) mem::copyBackendToHost(diag.data(), A.diag().data(), sizeof(scalar) * n);
    if (ad.nCoeffs() > 0) mem::copyBackendToHost(up.data(), A.upper().data(), sizeof(scalar) * ad.nCoeffs());
    if (ad.nFaces() > 0) mem::copyBackendToHost(lo.data(), A.lower().data(), sizeof(scalar) * ad.nFaces());
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<double> dense(static_cast<std::size_t>(n) * n, 0), inv;
    double maxDiag = 0;
    for (label c = 0; c < n; ++c) {
        dense[c * n + c] = diag[c];
        maxDiag = std::max(maxDiag, std::abs(static_cast<double>(diag[c])));
    }
    for (label f = 0; f < ad.nFaces(); ++f) {
        const label l = ad.hostLower()[f], u = ad.hostUpper()[f];
        dense[l * n + u] = up[f];
        dense[u * n + l] = lo[f];
    }
    if (ad.hasInterfaces()) {
        const auto& rw = ad.hostRowWeights();
        for (label c = 0; c < n; ++c) {
            for (label k = ad.hostRowOffsets()[c]; k < ad.hostRowOffsets()[c + 1]; ++k) {
                const label e = ad.hostRowEntries()[k];
                if (e < ad.nFaces()) continue;
                dense[c * n + ad.hostRowCols()[k]] += up[e] * (rw.empty() ? scalar(1) : rw[k]);
            }
        }
    }
    std::vector<double> work = dense;
    const double minPivot = invertDense(n, work, inv);
    if (minPivot < 1e-10 * maxDiag) {
        // Singular (e.g. pressure with only Neumann conditions): remove the
        // constant null space with a rank-one shift. For consistent
        // right-hand sides this yields the zero-mean solution.
        const double shift = maxDiag / n;
        work = dense;
        for (auto& v : work) v += shift;
        invertDense(n, work, inv);
    }
    std::vector<scalar> invS(inv.begin(), inv.end());
    if (prof::kernelTiming()) {
        // Host part only (the copies are timed separately).
        prof::record("GAMG coarsest-level inverse (host)",
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    coarseInv_.assign(invS);
    coarseDenseN_ = n;
}

bool GAMGHierarchy::setupGatheredCoarsest() {
    if (!dist::gatherHook()) return false;
    const label L = static_cast<label>(levels_.size()) - 1;
    const LduMatrix& A = matrix(L);
    const LduAddressing& ad = A.addressing();
    const label n = A.nCells();
    std::vector<int> counts;
    dist::gatherHook()(std::vector<scalar>(static_cast<std::size_t>(n)), &counts);
    label N = 0, offset = 0;
    const int me = dist::rank();
    for (std::size_t r = 0; r < counts.size(); ++r) {
        if (static_cast<int>(r) < me) offset += counts[r];
        N += counts[r];
    }
    if (N > maxDenseCoarsest) return false;  // same decision on every process

    // The cells behind each halo slot in global numbering: from the halo
    // exchange's slot donors (interpolated AMI slots have several), else
    // the halo exchange of the global indices of the own cells (exact in
    // floating point).
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors;
    if (ad.nHalo() > 0 && ad.haloExchange()) {
        std::vector<long long> gid(static_cast<std::size_t>(n));
        for (label c = 0; c < n; ++c) gid[c] = offset + c;
        slotDonors = ad.haloExchange()->slotDonors(gid);
    }
    std::vector<scalar> haloIdx;
    if (ad.nHalo() > 0 && slotDonors.empty()) {
        std::vector<scalar> gi(static_cast<std::size_t>(n));
        for (label c = 0; c < n; ++c) gi[c] = static_cast<scalar>(offset + c);
        Array<scalar> g(gi);
        ad.updateHalo(g.data());
        haloIdx.resize(static_cast<std::size_t>(ad.nHalo()));
        mem::copyBackendToHost(haloIdx.data(), ad.view().halo, sizeof(scalar) * haloIdx.size());
    }
    std::vector<scalar> diag(n), up(ad.nCoeffs()), lo(ad.nFaces());
    if (n > 0) mem::copyBackendToHost(diag.data(), A.diag().data(), sizeof(scalar) * n);
    if (ad.nCoeffs() > 0) mem::copyBackendToHost(up.data(), A.upper().data(), sizeof(scalar) * ad.nCoeffs());
    if (ad.nFaces() > 0) mem::copyBackendToHost(lo.data(), A.lower().data(), sizeof(scalar) * ad.nFaces());
    // Entries (row, column, value) in global numbering.
    std::vector<scalar> t;
    auto add = [&](label r, label c, scalar v) { t.insert(t.end(), {scalar(r), scalar(c), v}); };
    for (label c = 0; c < n; ++c) add(offset + c, offset + c, diag[c]);
    for (label f = 0; f < ad.nFaces(); ++f) {
        add(offset + ad.hostLower()[f], offset + ad.hostUpper()[f], up[f]);
        add(offset + ad.hostUpper()[f], offset + ad.hostLower()[f], lo[f]);
    }
    if (ad.hasInterfaces()) {
        const auto& rw = ad.hostRowWeights();
        for (label c = 0; c < n; ++c) {
            for (label k = ad.hostRowOffsets()[c]; k < ad.hostRowOffsets()[c + 1]; ++k) {
                const label e = ad.hostRowEntries()[k];
                if (e < ad.nFaces()) continue;
                const label j = ad.hostRowCols()[k];
                const scalar v = up[e] * (rw.empty() ? scalar(1) : rw[k]);
                if (j >= n && !slotDonors.empty()) {
                    for (const auto& [g, w] : slotDonors.at(static_cast<std::size_t>(j - n)))
                        add(offset + c, static_cast<label>(g), v * w);
                    continue;
                }
                const label col = j < n ? offset + j : static_cast<label>(std::llround(haloIdx[j - n]));
                add(offset + c, col, v);
            }
        }
    }
    const std::vector<scalar> all = dist::gatherHook()(t, nullptr);
    std::vector<double> dense(static_cast<std::size_t>(N) * N, 0), inv;
    double maxDiag = 0;
    for (std::size_t i = 0; i + 2 < all.size(); i += 3) {
        const label r = static_cast<label>(std::llround(all[i])), c = static_cast<label>(std::llround(all[i + 1]));
        dense[static_cast<std::size_t>(r) * N + c] += all[i + 2];
        if (r == c) maxDiag = std::max(maxDiag, std::abs(static_cast<double>(all[i + 2])));
    }
    std::vector<double> work = dense;
    const double minPivot = invertDense(N, work, inv);
    if (minPivot < 1e-10 * maxDiag) {
        // Singular (pressure with only Neumann conditions): rank-one shift,
        // as for the single-process dense coarsest level.
        const double shift = maxDiag / N;
        work = dense;
        for (auto& v : work) v += shift;
        invertDense(N, work, inv);
    }
    std::vector<scalar> rows(static_cast<std::size_t>(n) * N);
    for (label i = 0; i < n; ++i)
        for (label j = 0; j < N; ++j)
            rows[static_cast<std::size_t>(i) * N + j] =
                static_cast<scalar>(inv[static_cast<std::size_t>(offset + i) * N + j]);
    gatherInv_.assign(rows);
    ensureSize(gatherB_, N);
    gatherN_ = N;
    return true;
}

namespace {
void gatheredMatVec(label n, label N, const scalar* inv, const scalar* b, scalar* x) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            scalar s = 0;
            const scalar* row = inv + static_cast<std::size_t>(i) * N;
            for (label j = 0; j < N; ++j) s += row[j] * b[j];
            x[i] = s;
        });
}
}  // namespace

void GAMGHierarchy::solveGatheredCoarsest() {
    const label L = static_cast<label>(levels_.size()) - 1;
    Level& lev = *levels_[L];
    const label n = nCells(L);
    std::vector<scalar> b(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(b.data(), lev.b.data(), sizeof(scalar) * n);
    const std::vector<scalar> all = dist::gatherHook()(b, nullptr);
    mem::copyHostToBackend(gatherB_.data(), all.data(), sizeof(scalar) * all.size());
    gatheredMatVec(n, gatherN_, gatherInv_.data(), gatherB_.data(), lev.x.data());
}

void GAMGHierarchy::setupAgglomerated() {
    const label L = static_cast<label>(levels_.size()) - 1;
    const LduMatrix& A = matrix(L);
    const LduAddressing& ad = A.addressing();
    const label n = A.nCells();
    const bool asym = fine_->asymmetric();
    if (!agg_) {
        // Structure (once per agglomeration): global numbering, this
        // process's entries, and where each gathered entry goes.
        agg_ = std::make_unique<Agglomerated>();
        Agglomerated& G = *agg_;
        std::vector<int> counts;
        dist::gatherHook()(std::vector<scalar>(static_cast<std::size_t>(n)), &counts);
        const int me = dist::rank();
        for (std::size_t r = 0; r < counts.size(); ++r) {
            if (static_cast<int>(r) < me) G.offset += counts[r];
            G.N += counts[r];
        }
        // The cells behind each halo slot in global numbering: the halo
        // exchange's slot donors (interpolated AMI slots have several), else
        // the global index of the cell behind it (exact in floating point).
        std::vector<std::vector<std::pair<long long, scalar>>> slotDonors;
        if (ad.nHalo() > 0 && ad.haloExchange()) {
            std::vector<long long> gid(static_cast<std::size_t>(n));
            for (label c = 0; c < n; ++c) gid[c] = G.offset + c;
            slotDonors = ad.haloExchange()->slotDonors(gid);
        }
        std::vector<scalar> haloIdx;
        if (ad.nHalo() > 0 && slotDonors.empty()) {
            std::vector<scalar> gi(static_cast<std::size_t>(n));
            for (label c = 0; c < n; ++c) gi[c] = static_cast<scalar>(G.offset + c);
            Array<scalar> g(gi);
            ad.updateHalo(g.data());
            haloIdx.resize(static_cast<std::size_t>(ad.nHalo()));
            mem::copyBackendToHost(haloIdx.data(), ad.view().halo, sizeof(scalar) * haloIdx.size());
        }
        // Face-area weights: the level's own faces carry their summed areas;
        // interface (processor) entries, whose areas were not tracked, the
        // coefficient magnitude scaled to area units by the ratio of the two
        // over the own faces (half per side, each pair being seen twice).
        const bool areas = aggFaceAreas_.size() == static_cast<std::size_t>(ad.nFaces());
        std::vector<scalar> up0(ad.nCoeffs());
        if (ad.nCoeffs() > 0) mem::copyBackendToHost(up0.data(), A.upper().data(), sizeof(scalar) * up0.size());
        scalar ratio = 1;
        if (areas) {
            double sa = 0, sc = 0;
            for (label f = 0; f < ad.nFaces(); ++f) {
                sa += aggFaceAreas_[f];
                sc += std::abs(up0[f]);
            }
            // Summed over all processes: every process uses the same ratio.
            scalar sums[2] = {static_cast<scalar>(sa), static_cast<scalar>(sc)};
            dist::sumHook()(sums, 2);
            ratio = sums[1] > 0 ? sums[0] / sums[1] : scalar(1);
        }
        std::vector<scalar> rc;  // (row, column, area weight) of each local entry, global numbering
        auto add = [&](int kind, label index, label r, label c, scalar dw = 1) {
            G.local.emplace_back(kind, index);
            G.localWeight.push_back(dw);
            rc.push_back(static_cast<scalar>(r));
            rc.push_back(static_cast<scalar>(c));
            scalar w = 0;
            if (areas && kind == 1) w = aggFaceAreas_[index];
            if (areas && kind == 3) w = scalar(0.5) * ratio * std::abs(up0[ad.hostRowEntries()[index]]) * dw;
            rc.push_back(w);
        };
        for (label c = 0; c < n; ++c) add(0, c, G.offset + c, G.offset + c);
        for (label f = 0; f < ad.nFaces(); ++f) {
            const label lo = G.offset + ad.hostLower()[f], up = G.offset + ad.hostUpper()[f];
            add(1, f, lo, up);
            add(2, f, up, lo);
        }
        if (ad.hasInterfaces()) {
            for (label c = 0; c < n; ++c) {
                for (label k = ad.hostRowOffsets()[c]; k < ad.hostRowOffsets()[c + 1]; ++k) {
                    if (ad.hostRowEntries()[k] < ad.nFaces()) continue;
                    const label j = ad.hostRowCols()[k];
                    if (j >= n && !slotDonors.empty()) {
                        for (const auto& [g, w] : slotDonors.at(static_cast<std::size_t>(j - n)))
                            add(3, k, G.offset + c, static_cast<label>(g), w);
                        continue;
                    }
                    const label col = j < n ? G.offset + j : static_cast<label>(std::llround(haloIdx[j - n]));
                    add(3, k, G.offset + c, col);
                }
            }
        }
        const std::vector<scalar> all = dist::gatherHook()(rc, nullptr);
        // Faces of the gathered matrix in upper-triangular order; entries
        // for the same pair of cells (several processor faces between two
        // coarse cells) add up.
        std::map<std::pair<label, label>, label> faceOf;
        for (std::size_t i = 0; i + 2 < all.size(); i += 3) {
            const label r = static_cast<label>(std::llround(all[i])), c = static_cast<label>(std::llround(all[i + 1]));
            if (r != c) faceOf.emplace(std::make_pair(std::min(r, c), std::max(r, c)), 0);
        }
        std::vector<label> lower, upper;
        lower.reserve(faceOf.size());
        upper.reserve(faceOf.size());
        for (auto& [key, f] : faceOf) {
            f = static_cast<label>(lower.size());
            lower.push_back(key.first);
            upper.push_back(key.second);
        }
        G.dest.reserve(all.size() / 3);
        std::vector<scalar> faceArea(lower.size(), 0);
        for (std::size_t i = 0; i + 2 < all.size(); i += 3) {
            const label r = static_cast<label>(std::llround(all[i])), c = static_cast<label>(std::llround(all[i + 1]));
            if (r == c) {
                G.dest.emplace_back(0, r);
            } else {
                const label f = faceOf.at(std::make_pair(std::min(r, c), std::max(r, c)));
                G.dest.emplace_back(r < c ? 1 : 2, f);
                faceArea[static_cast<std::size_t>(f)] += all[i + 2];
            }
        }
        G.addr = std::make_unique<LduAddressing>(G.N, lower, upper);
        if (areas) G.addr->setFaceAreas(std::move(faceArea));
        G.A = LduMatrix(*G.addr);
        if (asym) (void)G.A.lower();
        G.inner = std::make_unique<GAMGHierarchy>(controls_);
        G.x = Array<scalar>(G.N);
        G.b = Array<scalar>(G.N);
    }
    Agglomerated& G = *agg_;

    // Coefficients (every update): gather this process's values in the
    // structure's order and assemble the gathered matrix.
    std::vector<scalar> diag(n), up(ad.nCoeffs()), lo(ad.nFaces());
    if (n > 0) mem::copyBackendToHost(diag.data(), A.diag().data(), sizeof(scalar) * n);
    if (ad.nCoeffs() > 0) mem::copyBackendToHost(up.data(), A.upper().data(), sizeof(scalar) * ad.nCoeffs());
    if (ad.nFaces() > 0) mem::copyBackendToHost(lo.data(), A.lower().data(), sizeof(scalar) * ad.nFaces());
    const auto& rw = ad.hostRowWeights();
    std::vector<scalar> v(G.local.size());
    for (std::size_t i = 0; i < G.local.size(); ++i) {
        const auto [kind, idx] = G.local[i];
        switch (kind) {
            case 0:
                v[i] = diag[idx];
                break;
            case 1:
                v[i] = up[idx];
                break;
            case 2:
                v[i] = lo[idx];
                break;
            default:
                v[i] = up[ad.hostRowEntries()[idx]] * (rw.empty() ? scalar(1) : rw[idx]) * G.localWeight[i];
                break;
        }
    }
    const std::vector<scalar> all = dist::gatherHook()(v, nullptr);
    if (all.size() != G.dest.size()) throw std::logic_error("GAMG: gathered coarse level changed size");
    const label nF = G.addr->nFaces();
    std::vector<scalar> gd(static_cast<std::size_t>(G.N), 0), gu(static_cast<std::size_t>(nF), 0),
        gl(static_cast<std::size_t>(nF), 0);
    for (std::size_t i = 0; i < all.size(); ++i) {
        const auto [d, idx] = G.dest[i];
        (d == 0 ? gd : d == 1 ? gu : gl)[static_cast<std::size_t>(idx)] += all[i];
    }
    if (G.N > 0) mem::copyHostToBackend(G.A.diag().data(), gd.data(), sizeof(scalar) * gd.size());
    if (nF > 0) {
        mem::copyHostToBackend(G.A.upper().data(), gu.data(), sizeof(scalar) * gu.size());
        if (asym) mem::copyHostToBackend(G.A.lower().data(), gl.data(), sizeof(scalar) * gl.size());
    }
    const dist::LocalScope local;
    G.inner->update(G.A);
}

namespace {
void copySlice(label n, const scalar* from, scalar* to) {
    parallel_for(n, VELA_LAMBDA(label i) { to[i] = from[i]; });
}
}  // namespace

void GAMGHierarchy::solveAgglomerated() {
    const label L = static_cast<label>(levels_.size()) - 1;
    Level& lev = *levels_[L];
    Agglomerated& G = *agg_;
    const label n = nCells(L);
    std::vector<scalar> b(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(b.data(), lev.b.data(), sizeof(scalar) * n);
    const std::vector<scalar> all = dist::gatherHook()(b, nullptr);
    if (!all.empty()) mem::copyHostToBackend(G.b.data(), all.data(), sizeof(scalar) * all.size());
    {
        // Every process runs the same serial V-cycle on the gathered level.
        const dist::LocalScope local;
        G.inner->vcycle(G.x.span(), G.b.cspan(), cycleSymmetric_);
    }
    if (n > 0) copySlice(n, G.x.data() + G.offset, lev.x.data());
}

void GAMGHierarchy::levelSweeps(label l, bool symmetric, label& nPre, label& nPost, bool& scale) const {
    const label L = static_cast<label>(levels_.size()) - 1;
    const SolverControls& c = controls_;
    // Coarse levels get more sweeps the coarser they are. By default only
    // on the fused levels: on separate levels the extra multicolour sweeps
    // cost more GPU time than the V-cycles they save (A100, 1M cells).
    const label k = std::max<label>(l - 1, 0);
    // With block-local smoothing an extra sweep is one kernel on every level.
    const bool fused = l >= fuseStart_ || blockLocalSmoothing();
    const auto mult = [fused](label m) { return m >= 0 ? m : (fused ? 1 : 0); };
    label post = c.nFinestSweeps, pre = c.nPreSweeps;
    if (l > 0) {
        post =
            std::min(c.nPostSweeps + mult(c.postSweepsLevelMultiplier) * k, std::max(c.maxPostSweeps, c.nPostSweeps));
        if (pre > 0) pre = std::min(pre + mult(c.preSweepsLevelMultiplier) * k, std::max(c.maxPreSweeps, pre));
    }
    nPre = symmetric ? std::max<label>(post, 1) : pre;
    nPost = symmetric ? nPre : post;
    // OpenFOAM scales every correction except the one from the coarsest
    // level (where the factor is 1 for an exact coarse solve). An
    // agglomerated coarsest level is one V-cycle, not exact: scaled too.
    scale = !symmetric && controls_.scaleCorrection && (l == 0 || l < L - 1 || (agglomerated_ && l < L));
}

namespace {

// Everything one V-cycle in precision V needs.
template <class V>
struct CycleSetup {
    std::vector<CycleLevel<V>> lv;
    label fuseStart = 0;
    const V* inv = nullptr;               // dense coarsest inverse, or null
    Dot2* sums = nullptr;                 // correction scaling sums, one per level
    std::function<void()> coarseSolve;    // iterative coarsest-level solve (inv null)
    const FusedShared* shared = nullptr;  // fused levels in shared memory (double precision only)
};

template <class V>
void runCycle(const CycleSetup<V>& S, label l) {
    const prof::ScopedTag tag(prof::kernelTiming() ? "GAMG level " + std::to_string(l) : std::string());
    const label L = static_cast<label>(S.lv.size()) - 1;
    const CycleLevel<V>& a = S.lv[l];
    const label n = a.M.addr.nCells;

    if (l == S.fuseStart && S.inv && S.shared) {
        const prof::ScopedTag ftag(prof::kernelTiming() ? "GAMG levels " + std::to_string(l) + "-" + std::to_string(L) +
                                                              " (fused, shared memory)"
                                                        : std::string());
        runFusedCycleShared(*S.shared);
        return;
    }
    if (l == S.fuseStart && S.inv) {
        FusedCycle<V> F;
        for (label k = l; k <= L; ++k) F.lv[F.n++] = S.lv[k];
        F.inv = S.inv;
        const prof::ScopedTag ftag(prof::kernelTiming()
                                       ? "GAMG levels " + std::to_string(l) + "-" + std::to_string(L) + " (fused)"
                                       : std::string());
        runFusedCycle(F);
        return;
    }
    if (l == L) {
        if (S.inv) {
            denseMatVec(n, S.inv, a.b, a.x);
        } else {
            S.coarseSolve();
        }
        return;
    }

    // Residual to restrict: b - A x after pre-smoothing from x = 0, which
    // without pre-smoothing is b itself (x is then set by the correction).
    const V* r = a.b;
    if (a.nPre > 0) {
        fillV(n, a.x, V(0));
        smoothLevel(a, a.nPre, true);
        residualV(a);
        r = a.r;
    }
    const CycleLevel<V>& c = S.lv[l + 1];
    restrictSum(c.M.addr.nCells, c.cellOffsets, c.fineCells, r, c.b);

    runCycle(S, l + 1);

    // Prolongate: t = P x_coarse
    prolong(n, c.agg, c.x, a.t);
    if (a.scale) {
        updateLevelHalo(a, static_cast<const V*>(a.t));
        scaledCorrection(a.M, r, a.t, a.q, a.x, a.nPre > 0, S.sums + l);
    } else {
        applyCorrection(n, a.x, a.t, a.nPre > 0);
    }
    smoothLevel(a, a.nPost, a.postForward);
}

}  // namespace

template <class V>
void GAMGHierarchy::cycleIn(bool symmetric) {
    cycleSymmetric_ = symmetric;
    const label nL = static_cast<label>(levels_.size());
    const label L = nL - 1;
    CycleSetup<V> S;
    S.lv.resize(nL);
    for (label l = 0; l < nL; ++l) {
        Level& lev = *levels_[l];
        CycleLevel<V>& d = S.lv[l];
        const LduMatrix& A = matrix(l);
        const Coloring& col = A.addressing().coloring();
        d.nColors = col.nColors;
        d.colorOffsets = col.offsets.data();
        d.hostColorOffsets = col.hostOffsets.data();
        d.colorCells = col.cells.data();
        d.ellStart = col.ellStart.data();
        d.ellLen = col.ellLen.data();
        d.ellCols = col.ellCols.data();
        if constexpr (std::is_same_v<V, scalar>) {
            d.M = A.view();
            d.ellValues = A.sweepValues();
            d.x = lev.x.data();
            d.b = lev.b.data();
            d.r = lev.r.data();
            d.t = lev.t.data();
            d.q = lev.q.data();
        } else {
            d.M.addr = A.view().addr;
            d.M.diag = lev.diagF.data();
            d.M.rowValues = lev.rowF.data();
            d.x = lev.xf.data();
            d.b = lev.bf.data();
            d.r = lev.rf.data();
            d.t = lev.tf.data();
            d.q = lev.qf.data();
        }
        if (l < L) levelSweeps(l, symmetric, d.nPre, d.nPost, d.scale);
        d.color = col.color.data();
        // Not with halo columns (processor or cyclic ghost entries): the
        // ping-pong vector has no halo slots.
        d.blockLocal = l > 0 && l < fuseStart_ && d.nColors > 2 && blockLocalSmoothing() && A.addressing().nHalo() == 0;
        d.postForward = !symmetric;
        if (A.addressing().nHalo() > 0) d.halo = &A.addressing();
        if (l > 0) {
            d.cellOffsets = lev.cellOffsets.data();
            d.fineCells = lev.fineCells.data();
            d.agg = lev.agg.data();
        }
    }
    S.fuseStart = fuseStart_;
    S.sums = reinterpret_cast<Dot2*>(scaleSums_.data());
    if (coarseDenseN_ > 0) {
        if constexpr (std::is_same_v<V, scalar>) {
            S.inv = coarseInv_.data();
        } else {
            S.inv = coarseInvF_.data();
        }
    } else {
        // Only scalar cycles have an iterative coarsest level (mixed
        // precision needs the dense inverse).
        if (agglomerated_) {
            S.coarseSolve = [this] { solveAgglomerated(); };
        } else if (gatherN_ > 0) {
            S.coarseSolve = [this] { solveGatheredCoarsest(); };
        } else
            S.coarseSolve = [this, L] {
                Level& lev = *levels_[L];
                fill(lev.x.span(), 0);
                coarseSolver_->solve(matrix(L), lev.x.span(), lev.b.cspan());
            };
    }
    FusedShared FS;
    if constexpr (std::is_same_v<V, scalar>) {
        // Cycles with pre-smoothing (symmetric ones, or nPreSweeps > 0) are
        // left to the old kernel: the rounding of its residual has not been
        // matched.
        bool noPre = true;
        for (label l = fuseStart_; l < L; ++l) noPre = noPre && S.lv[l].nPre == 0;
        if (coarseDenseN_ > 0 && noPre && sharedFusedCycle() && !levels_[fuseStart_]->fusedEll.empty()) {
            label off = 0;
            for (label l = fuseStart_; l < nL; ++l) {
                const CycleLevel<V>& d = S.lv[l];
                FusedLevel& f = FS.lv[FS.n++];
                const Coloring& col = matrix(l).addressing().coloring();
                f.n = d.M.addr.nCells;
                f.nColors = d.nColors;
                f.xOff = off;
                off += f.n;
                f.colorOffsets = d.colorOffsets;
                f.cells = d.colorCells;
                f.position = col.position.data();
                f.ellStart = d.ellStart;
                f.ellLen = d.ellLen;
                f.ellCols = d.ellCols;
                f.ev = l < L ? levels_[l]->fusedEll.data() : nullptr;
                f.diag = d.M.diag;
                f.b = d.b;
                f.r = d.r;
                f.nPre = d.nPre;
                f.nPost = d.nPost;
                f.scale = d.scale;
                f.postForward = d.postForward;
                f.cellOffsets = d.cellOffsets;
                f.fineCells = d.fineCells;
                f.agg = d.agg;
            }
            FS.inv = S.inv;
            FS.xTop = S.lv[fuseStart_].x;
#if !defined(VELA_ENABLE_CUDA)
            ensureSize(sharedScratch_, sharedCycleCells + 2 * sharedCycleLevel);
            FS.scratch = sharedScratch_.data();
#endif
            S.shared = &FS;
        }
    }
    runCycle(S, 0);
}

void GAMGHierarchy::refreshSingle() {
    const prof::ScopedTag tag(prof::kernelTiming() ? "GAMG single-precision copy" : std::string());
    for (label l = 0; l < static_cast<label>(levels_.size()); ++l) {
        Level& lev = *levels_[l];
        const LduMatrixView M = matrix(l).view();
        const label n = M.addr.nCells;
        ensureSize(lev.diagF, n);
        ensureSize(lev.rowF, matrix(l).addressing().nEntries());
        ensureSize(lev.xf, n);
        ensureSize(lev.bf, n);
        ensureSize(lev.rf, n);
        ensureSize(lev.tf, n);
        ensureSize(lev.qf, n);
        toSingle(M, matrix(l).addressing().nEntries(), lev.diagF.data(), lev.rowF.data());
    }
    const label nn = coarseDenseN_ * coarseDenseN_;
    ensureSize(coarseInvF_, nn);
    convertTo(nn, coarseInvF_.data(), coarseInv_.data(), false);
}

void GAMGHierarchy::vcycle(Span<scalar> x, Span<const scalar> b, bool symmetric, bool accumulate) {
    Level& top = *levels_[0];
    auto record = [&] {
        if (mixed_) {
            // Single-precision cycle on the double-precision residual: the
            // caller's iteration (residual, convergence) stays in scalar.
            convertTo(b.size(), top.bf.data(), b.data(), false);
            cycleIn<float>(symmetric);
            convertTo(x.size(), x.data(), top.xf.data(), accumulate);
            return;
        }
        copy(top.b.span(), b);
        cycleIn<scalar>(symmetric);
        if (accumulate) {
            axpy(x, 1, top.x.cspan());
        } else {
            copy(x, top.x.cspan());
        }
    };
    // The iterative coarsest-level solver synchronises with the host, so
    // only cycles with a dense coarsest level are recorded as a graph.
    if (coarseDenseN_ == 0) {
        record();
        return;
    }
    std::vector<const void*> key = cycleKey();
    key.insert(key.end(), {x.data(), b.data(), accumulate ? &top : nullptr});
    graphs_[symmetric ? 1 : 0]->run(key, record);
}

std::vector<const void*> GAMGHierarchy::cycleKey() const {
    // Everything the recorded launches depend on, apart from x and b.
    std::vector<const void*> key{this, coarseInv_.data(), reinterpret_cast<const void*>(std::size_t(fuseStart_)),
                                 mixed_ ? coarseInvF_.data() : nullptr};
    for (label l = 0; l < static_cast<label>(levels_.size()); ++l) {
        const LduMatrixView v = matrix(l).view();
        key.insert(key.end(),
                   {&matrix(l).addressing(), v.diag, v.upper, v.lower, v.rowValues, matrix(l).sweepValues()});
        if (mixed_) {
            const Level& lev = *levels_[l];
            key.insert(key.end(), {lev.diagF.data(), lev.rowF.data(), lev.xf.data()});
        }
        key.push_back(levels_[l]->fusedEll.data());
    }
    return key;
}

// ------------------------------------------------------------ solver
GAMGSolver::GAMGSolver(SolverControls c)
    : LinearSolver(std::move(c)), amg_(std::make_unique<GAMGHierarchy>(controls_)) {}
GAMGSolver::~GAMGSolver() = default;

SolverPerformance GAMGSolver::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    SolverPerformance perf;
    perf.solverName = "GAMG";
    ensureSize(r_, n);
    ensureSize(e_, n);

    A.Amul(r_.span(), x);
    scalar r0 = 0;
    const scalar nf = normFactorResidual(A, x, b, r_.cspan(), e_.span(), r_.span(), true, r0);
    perf.initialResidual = r0 / nf;
    perf.finalResidual = perf.initialResidual;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (components_ == ComponentState::updated) {
            amg_->updateDiagonal(A);
        } else {
            amg_->update(A);
            if (components_ == ComponentState::first) components_ = ComponentState::updated;
        }
        if (amg_->deviceResident()) {
            // Whole solve on the device: V-cycle, residual and convergence
            // test per iteration, no host round trip until it has converged.
            detail::LoopStatus s0;
            s0.normFactor = nf;
            s0.initialResidual = s0.finalResidual = perf.initialResidual;
            if (!dev_) dev_ = std::make_unique<detail::DeviceSolveState>();
            detail::uploadStatus(dev_->status, s0);
            detail::LoopStatus* st = dev_->status.data();
            const detail::Convergence cv(controls_);
            std::vector<const void*> key = amg_->cycleKey();
            const LduMatrixView M = A.view();
            key.insert(key.end(), {x.data(), b.data(), r_.data(), st, M.diag, M.upper, M.lower, M.rowValues});
            dev_->loop.run(key, [&](const LoopControl& ctl) {
                amg_->vcycle(x, r_.cspan(), false, /*accumulate=*/true);
                residualSumMagTo(A, r_.data(), x.data(), b.data(), &st->sum);
                detail::finishIteration(st, cv, ctl);
            });
            const detail::LoopStatus s = detail::downloadStatus(dev_->status);
            perf.finalResidual = s.finalResidual;
            perf.nIterations = s.nIterations;
            perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
            return perf;
        }
        do {
            amg_->vcycle(x, r_.cspan(), false, /*accumulate=*/true);
            perf.finalResidual = residualSumMag(A, r_.data(), x.data(), b.data()) / nf;
        } while (
            (++perf.nIterations < controls_.maxIter && !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
            perf.nIterations < controls_.minIter);
    }
    perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perf;
}

std::vector<SolverPerformance> GAMGSolver::solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                           const std::vector<Span<scalar>>& xs,
                                                           const std::vector<Span<const scalar>>& bs) {
    const int nc = static_cast<int>(xs.size());
    std::vector<SolverPerformance> perfs;
    if (nc < 2 || nc > detail::maxSharedComponents || dist::active() || A.addressing().nHalo() > 0) {
        // One solve after the other; later components still reuse the
        // coarse off-diagonals.
        components_ = ComponentState::first;
        try {
            for (int d = 0; d < nc; ++d) {
                copy(A.diag(), diags[d]);
                perfs.push_back(solve(A, xs[d], bs[d]));
            }
        } catch (...) {
            components_ = ComponentState::none;
            throw;
        }
        components_ = ComponentState::none;
        return perfs;
    }

    // All initial residuals in two reductions; then, for each component
    // that needs it, its residual, the hierarchy update (coarse
    // off-diagonals once, then only the diagonals) and its device loop are
    // queued without waiting for the device in between, and one copy
    // brings back all results. Each component sees the same operations as
    // in solve(), so the results are the same.
    const label n = A.nCells();
    perfs.resize(nc);
    for (SolverPerformance& p : perfs) p.solverName = "GAMG";
    std::vector<scalar> nf;
    detail::componentInitialResiduals(A, diags, xs, bs, nf, perfs);
    ensureSize(r_, n);
    for (int d = 0; d < maxSharedComponentLoops; ++d) {
        if (!comp_[d]) comp_[d] = std::make_unique<detail::DeviceSolveState>();
    }
    Array<detail::LoopStatus>& status = comp_[0]->status;
    if (status.size() != maxSharedComponentLoops) status = Array<detail::LoopStatus>(maxSharedComponentLoops);
    std::vector<detail::LoopStatus> s0(maxSharedComponentLoops);
    std::vector<int> run(nc, 0);
    bool any = false;
    for (int d = 0; d < nc; ++d) {
        run[d] = controls_.minIter > 0 || !perfs[d].checkConvergence(controls_.tolerance, controls_.relTol);
        any = any || run[d];
        s0[d].normFactor = nf[d];
        s0[d].initialResidual = s0[d].finalResidual = perfs[d].initialResidual;
    }
    bool updated = false, queued = false;
    if (any) {
        mem::copyHostToBackend(status.data(), s0.data(), sizeof(detail::LoopStatus) * maxSharedComponentLoops);
        const detail::Convergence cv(controls_);
        for (int d = 0; d < nc; ++d) {
            copy(A.diag(), diags[d]);
            if (!run[d]) continue;
            Span<scalar> x = xs[d];
            Span<const scalar> b = bs[d];
            A.residual(r_.span(), x, b);
            if (updated) {
                amg_->updateDiagonal(A);
            } else {
                amg_->update(A);
                updated = true;
            }
            SolverPerformance& perf = perfs[d];
            if (!amg_->deviceResident()) {
                do {
                    amg_->vcycle(x, r_.cspan(), false, /*accumulate=*/true);
                    perf.finalResidual = residualSumMag(A, r_.data(), x.data(), b.data()) / nf[d];
                } while ((++perf.nIterations < controls_.maxIter &&
                          !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
                         perf.nIterations < controls_.minIter);
                run[d] = 0;  // done on the host
                continue;
            }
            detail::LoopStatus* st = status.data() + d;
            std::vector<const void*> key = amg_->cycleKey();
            const LduMatrixView M = A.view();
            key.insert(key.end(), {x.data(), b.data(), r_.data(), st, M.diag, M.upper, M.lower, M.rowValues});
            comp_[d]->loop.run(key, [&](const LoopControl& ctl) {
                amg_->vcycle(x, r_.cspan(), false, /*accumulate=*/true);
                residualSumMagTo(A, r_.data(), x.data(), b.data(), &st->sum);
                detail::finishIteration(st, cv, ctl);
            });
            queued = true;
        }
    }
    if (queued) {
        std::vector<detail::LoopStatus> s(maxSharedComponentLoops);
        mem::copyBackendToHost(s.data(), status.data(), sizeof(detail::LoopStatus) * maxSharedComponentLoops);
        for (int d = 0; d < nc; ++d) {
            if (!run[d]) continue;
            perfs[d].finalResidual = s[d].finalResidual;
            perfs[d].nIterations = s[d].nIterations;
        }
    }
    for (SolverPerformance& p : perfs) p.converged = p.checkConvergence(controls_.tolerance, controls_.relTol);
    return perfs;
}

GAMGPreconditioner::GAMGPreconditioner(const SolverControls& c) : amg_(std::make_unique<GAMGHierarchy>(c)) {}
GAMGPreconditioner::~GAMGPreconditioner() = default;

void GAMGPreconditioner::update(const LduMatrix& A) { amg_->update(A); }

void GAMGPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const { amg_->vcycle(w, r, true); }

}  // namespace vela::linalg
