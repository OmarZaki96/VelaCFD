// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/gamg.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>

#include "detail.hpp"
#include "device_loop.hpp"
#include "vela/core/exec.hpp"
#include "vela/linalg/krylov.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

// A coarsest-level pivot below this fraction of the largest diagonal marks
// the matrix as singular (pure Neumann pressure). In single precision the
// coarse matrix of a singular system is only singular to float rounding.
constexpr double singularPivotRatio = sizeof(scalar) == sizeof(double) ? 1e-10 : 1e-5;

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
                             const std::vector<scalar>& weight, label& nCoarse, bool forward,
                             const std::vector<label>* order = nullptr) {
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
        const label c0 = forward ? cc : nCells - 1 - cc;
        const label c = order ? (*order)[c0] : c0;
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

// The inverse of a dense coarsest-level matrix (row-major). A pivot below
// singularPivotRatio of the largest diagonal marks the matrix as singular
// (pure Neumann pressure), which is regularised by a rank-one shift that
// removes the constant null space. Rows whose coefficients differ by many
// orders of magnitude (a motion diffusivity of 1/SMALL next to a patch:
// coarse diagonals from 1e2 to 1e20) give such pivots too without the
// matrix being singular: when every diagonal has the same sign, the matrix
// is first inverted with its diagonal scaled to one, and only shifted if
// that is singular as well.
void invertCoarsest(label n, const std::vector<double>& dense, double maxDiag, std::vector<double>& inv) {
    std::vector<double> work = dense;
    const double minPivot = invertDense(n, work, inv);
    if (minPivot >= singularPivotRatio * maxDiag) return;
    bool pos = true, neg = true;
    for (label c = 0; c < n; ++c) pos = pos && dense[c * n + c] > 0, neg = neg && dense[c * n + c] < 0;
    if (pos || neg) {
        std::vector<double> sc(static_cast<std::size_t>(n));
        for (label c = 0; c < n; ++c) sc[c] = 1 / std::sqrt(std::abs(dense[c * n + c]));
        for (label i = 0; i < n; ++i)
            for (label j = 0; j < n; ++j) work[i * n + j] = sc[i] * dense[i * n + j] * sc[j];
        std::vector<double> invS;
        if (invertDense(n, work, invS) >= singularPivotRatio) {
            for (label i = 0; i < n; ++i)
                for (label j = 0; j < n; ++j) inv[i * n + j] = sc[i] * invS[i * n + j] * sc[j];
            return;
        }
    }
    // Singular: for consistent right-hand sides the shift yields the
    // zero-mean solution.
    const double shift = maxDiag / n;
    work = dense;
    for (auto& v : work) v += shift;
    invertDense(n, work, inv);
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
    // CPU builds: Gauss-Seidel in natural cell order, one cell after
    // another, as OpenFOAM's GaussSeidelSmoother (see naturalDICRequested).
    bool natural = false;
    const label* color = nullptr;  // colour of each cell
    // CPU builds: the cells of each block grouped by colour (offsets
    // [block * nColors + colour], see GAMGHierarchy::Level::bgsStart), so
    // a block-local sweep visits each cell once instead of once per colour.
    const label* bgsStart = nullptr;
    const label* bgsCells = nullptr;
    // Colour-ordered coefficients (LduMatrix::sweepValues; null if not
    // cached or in single precision) and their layout (Coloring::ell*).
    const V* ellValues = nullptr;
    const label* ellStart = nullptr;
    const label* ellLen = nullptr;
    const label* ellCols = nullptr;
    bool postForward = true;
    // Block incomplete-Cholesky sweeps before the Gauss-Seidel sweeps
    // (DICGaussSeidel) or instead of them (DIC); see dicSweep.
    bool dic = false, dicOnly = false;
    const V* rD = nullptr;  // reciprocal factor diagonal
    const label* dicCells = nullptr;
    const label* dicWaveStart = nullptr;
    const label* dicBlockWaves = nullptr;
    label dicBlocks = 0, dicBlockSize = 0;
    // Neighbour entries in schedule order (BlockSchedule::ent*) and their
    // coefficients; dicShared > 0: the bytes of shared memory a block of
    // dicSweepShared needs (0: dicSweep, from global memory).
    const V* dicCoef = nullptr;
    const label* dicEntStart = nullptr;
    const label* dicUpperStart = nullptr;
    const label* dicEntPos = nullptr;
    std::size_t dicShared = 0;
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

// One Gauss-Seidel sweep in natural cell order (backward: from the last
// cell), in place, on the host.
template <class V>
VELA_HD inline void naturalGaussSeidel(const CycleLevel<V>& L, bool forward) {
    const LduMatrixViewT<V>& M = L.M;
    V* x = L.x;
    const V* b = L.b;
    const label n = M.addr.nCells;
    for (label i = 0; i < n; ++i) {
        const label c = forward ? i : n - 1 - i;
        x[c] = (b[c] - M.rowOffDiagProduct(c, x)) / M.diag[c];
    }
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
#if !defined(VELA_ENABLE_CUDA)
    if (L.natural) {
        // As one launch, so that a recorded cycle (VELA_AUTO_GRAPH) replays it.
        const CycleLevel<V> l = L;
        single_block(VELA_LAMBDA(const BlockContext&) { naturalGaussSeidel(l, forward); });
        return;
    }
#endif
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
#if !defined(VELA_ENABLE_CUDA)
    if (L.bgsStart) {
        // Same arithmetic: within a colour the cells do not couple, so
        // visiting only the block's cells of that colour gives the same x.
        const label* start = L.bgsStart;
        const label* cells = L.bgsCells;
        parallel_blocks((n + B - 1) / B, VELA_LAMBDA(const BlockContext& ctx, label j) {
            const label lo = j * B, hi = lo + B < n ? lo + B : n;
            ctx.forEach(hi - lo, [&](label i) { xOut[lo + i] = xIn[lo + i]; });
            for (label kk = 0; kk < nColors; ++kk) {
                const label k = forward ? kk : nColors - 1 - kk;
                const label p0 = start[j * nColors + k], p1 = start[j * nColors + k + 1];
                ctx.forEach(p1 - p0, [&](label i) {
                    const label c = cells[p0 + i];
                    V s = 0;
                    for (label e = M.addr.rowOffsets[c]; e < M.addr.rowOffsets[c + 1]; ++e) {
                        const label col = M.addr.rowCols[e];
                        s += M.rowCoeff(e) * (col >= lo && col < hi ? xOut[col] : xIn[col]);
                    }
                    xOut[c] = (pb[c] - s) / M.diag[c];
                });
            }
        });
        return;
    }
#endif
    parallel_blocks((n + B - 1) / B, VELA_LAMBDA(const BlockContext& ctx, label j) {
        const label lo = j * B, hi = lo + B < n ? lo + B : n;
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
    });
}

// Reciprocal diagonal of the incomplete-Cholesky factor of a symmetric
// matrix, as OpenFOAM's DIC (rD[c] = 1 / (diag[c] - sum a^2 rD[d]) over
// the lower neighbours d), with the factorisation restricted to the blocks
// of the schedule: like OpenFOAM's DIC on a decomposed case, couplings
// between blocks are left out.
inline void dicFactor(const LduMatrixView& M, const BlockSchedule& S, scalar* rD) {
    const label* cells = S.cells.data();
    const label* waveStart = S.waveStart.data();
    const label* blockWaves = S.blockWaves.data();
    const label* entStart = S.entStart.data();
    const label* upperStart = S.upperStart.data();
    const label* entPos = S.entPos.data();
    const label* entRow = S.entRow.data();
    const label B = S.blockSize;
    // The in-block lower neighbours from the schedule's entry lists (row
    // order, as a scan of the row would take them).
    parallel_blocks(
        S.nBlocks, VELA_LAMBDA(const BlockContext& ctx, label j) {
            const label* bc = cells + j * B;
            for (label w = blockWaves[j]; w < blockWaves[j + 1]; ++w) {
                const label p0 = waveStart[w];
                ctx.forEach(waveStart[w + 1] - p0, [&](label i) {
                    const label p = p0 + i;
                    const label c = cells[p];
                    scalar d = M.diag[c];
                    for (label k = entStart[p]; k < upperStart[p]; ++k) {
                        const scalar a = M.rowCoeff(entRow[k]);
                        d -= a * a * rD[bc[entPos[k]]];
                    }
                    rD[c] = 1 / d;
                });
            }
        });
}

// One DIC smoothing sweep, as OpenFOAM's DICSmoother: r = rD (b - A x),
// forward and backward substitution with the factor, x += r. The
// substitutions run in natural cell order within each block of the
// schedule (wavefront by wavefront, one thread block per block of cells);
// r is the work vector.
template <class V>
void dicSweep(const CycleLevel<V>& L, V* r) {
    const LduMatrixViewT<V> M = L.M;
    const V* pb = L.b;
    const V* rD = L.rD;
    V* x = L.x;
    updateLevelHalo(L, static_cast<const V*>(x));
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) { r[c] = rD[c] * (pb[c] - M.diag[c] * x[c] - M.rowOffDiagProduct(c, x)); });
    const label* cells = L.dicCells;
    const label* waveStart = L.dicWaveStart;
    const label* blockWaves = L.dicBlockWaves;
    const label* entStart = L.dicEntStart;
    const label* upperStart = L.dicUpperStart;
    const label* entPos = L.dicEntPos;
    const V* coef = L.dicCoef;
    const label n = M.addr.nCells;
    const label B = L.dicBlockSize;
    parallel_blocks(
        L.dicBlocks, VELA_LAMBDA(const BlockContext& ctx, label j) {
            const label lo = j * B, hi = lo + B < n ? lo + B : n;
            const label* bc = cells + lo;
            const label w0 = blockWaves[j], w1 = blockWaves[j + 1];
            // Forward substitution (lower neighbours), wavefront by wavefront.
            for (label w = w0; w < w1; ++w) {
                const label p0 = waveStart[w];
                ctx.forEach(waveStart[w + 1] - p0, [&](label i) {
                    const label p = p0 + i;
                    V s = 0;
                    for (label k = entStart[p]; k < upperStart[p]; ++k) s += coef[k] * r[bc[entPos[k]]];
                    const label c = cells[p];
                    r[c] -= rD[c] * s;
                });
            }
            // Backward substitution (upper neighbours), wavefronts in reverse.
            for (label w = w1 - 1; w >= w0; --w) {
                const label p0 = waveStart[w];
                ctx.forEach(waveStart[w + 1] - p0, [&](label i) {
                    const label p = p0 + i;
                    V s = 0;
                    for (label k = upperStart[p]; k < entStart[p + 1]; ++k) s += coef[k] * r[bc[entPos[k]]];
                    const label c = cells[p];
                    r[c] -= rD[c] * s;
                });
            }
            ctx.forEach(hi - lo, [&](label i) { x[bc[i]] += r[bc[i]]; });
        });
}

#if !defined(VELA_ENABLE_CUDA)
// dicSweep on the CPU: each block one task, its positions in schedule
// order (a valid substitution order, as the wavefronts), the in-block
// neighbours from the schedule's compact entry lists with their gathered
// coefficients (dicSweepShared's data) instead of scanning and filtering
// every row twice. Same operations in the same order as dicSweep.
template <class V>
void dicSweepHost(const CycleLevel<V>& L, V* r) {
    const LduMatrixViewT<V> M = L.M;
    const V* pb = L.b;
    const V* rD = L.rD;
    V* x = L.x;
    updateLevelHalo(L, static_cast<const V*>(x));
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) { r[c] = rD[c] * (pb[c] - M.diag[c] * x[c] - M.rowOffDiagProduct(c, x)); });
    const label* cells = L.dicCells;
    const label* entStart = L.dicEntStart;
    const label* upperStart = L.dicUpperStart;
    const label* entPos = L.dicEntPos;
    const V* coef = L.dicCoef;
    const label n = M.addr.nCells;
    const label B = L.dicBlockSize;
    parallel_for(
        L.dicBlocks, VELA_LAMBDA(label j) {
            const label lo = j * B, hi = lo + B < n ? lo + B : n;
            const label* bc = cells + lo;
            for (label p = lo; p < hi; ++p) {
                V s = 0;
                for (label k = entStart[p]; k < upperStart[p]; ++k) s += coef[k] * r[bc[entPos[k]]];
                const label c = cells[p];
                r[c] -= rD[c] * s;
            }
            for (label p = hi - 1; p >= lo; --p) {
                V s = 0;
                for (label k = upperStart[p]; k < entStart[p + 1]; ++k) s += coef[k] * r[bc[entPos[k]]];
                const label c = cells[p];
                r[c] -= rD[c] * s;
            }
            for (label p = lo; p < hi; ++p) x[cells[p]] += r[cells[p]];
        });
}
#endif

template <class V>
void copyV(label n, const V* src, V* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// coef[k] = the coefficient of row entry entRow[k].
inline void gatherRowCoeffs(const LduMatrixView& M, label n, const label* entRow, scalar* coef) {
    parallel_for(n, VELA_LAMBDA(label k) { coef[k] = M.rowCoeff(entRow[k]); });
}

// Threads per block of dicSweepShared (VELA_GAMG_DIC_THREADS, default 32):
// a wavefront holds a few cells, and a one-warp block's barriers are cheap.
inline int dicThreads() {
    static const int t = [] {
        const char* e = std::getenv("VELA_GAMG_DIC_THREADS");
        const int v = e && *e ? std::atoi(e) : 32;
        return std::min(std::max(v / 32 * 32, 32), static_cast<int>(BlockContext::maxThreads));
    }();
    return t;
}

// Shared memory dicSweepShared needs per block (16-byte aligned parts).
template <class V>
std::size_t dicSharedBytes(label B, label maxEntries, label maxWaves) {
    auto al = [](std::size_t b) { return (b + 15) / 16 * 16; };
    return al(sizeof(V) * B) * 2 + al(sizeof(V) * maxEntries) + al(sizeof(label) * maxEntries) +
           al(sizeof(label) * (2 * B + 1)) + al(sizeof(label) * (maxWaves + 1));
}

// dicSweep with each block's part of r, rD, the neighbour entries and their
// coefficients in shared memory: a wavefront then waits for shared-memory
// loads only. Same operations in the same order as dicSweep.
template <class V>
void dicSweepShared(const CycleLevel<V>& L, V* r) {
    const LduMatrixViewT<V> M = L.M;
    const V* pb = L.b;
    const V* rD = L.rD;
    V* x = L.x;
    updateLevelHalo(L, static_cast<const V*>(x));
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) { r[c] = rD[c] * (pb[c] - M.diag[c] * x[c] - M.rowOffDiagProduct(c, x)); });
    const label* cells = L.dicCells;
    const label* waveStart = L.dicWaveStart;
    const label* blockWaves = L.dicBlockWaves;
    const label* entStart = L.dicEntStart;
    const label* upperStart = L.dicUpperStart;
    const label* entPos = L.dicEntPos;
    const V* coef = L.dicCoef;
    const label n = M.addr.nCells;
    const label B = L.dicBlockSize;
    parallel_blocks_shared(
        L.dicBlocks, L.dicShared,
        VELA_LAMBDA(const BlockContext& ctx, label j, unsigned char* sm) {
            const label lo = j * B, nb = (lo + B < n ? lo + B : n) - lo;
            const label w0 = blockWaves[j], w1 = blockWaves[j + 1];
            const label e0 = entStart[lo], ne = entStart[lo + nb] - e0;
            auto al = [](std::size_t b) { return (b + 15) / 16 * 16; };
            V* rs = reinterpret_cast<V*>(sm);
            V* ds = reinterpret_cast<V*>(sm + al(sizeof(V) * B));
            V* cs = reinterpret_cast<V*>(sm + 2 * al(sizeof(V) * B));
            unsigned char* q = sm + 2 * al(sizeof(V) * B) + al(sizeof(V) * ne);
            label* ps = reinterpret_cast<label*>(q);
            q += al(sizeof(label) * ne);
            label* es = reinterpret_cast<label*>(q);  // [nb+1] entry starts, then [nb] upper starts
            label* us = es + nb + 1;
            q += al(sizeof(label) * (2 * nb + 1));
            label* ws = reinterpret_cast<label*>(q);  // wave starts relative to lo
            ctx.forEach(nb, [&](label i) {
                const label c = cells[lo + i];
                rs[i] = r[c];
                ds[i] = rD[c];
                es[i] = entStart[lo + i] - e0;
                us[i] = upperStart[lo + i] - e0;
            });
            if (ctx.thread() == 0) es[nb] = ne;
            ctx.forEach(ne, [&](label k) {
                cs[k] = coef[e0 + k];
                ps[k] = entPos[e0 + k];
            });
            ctx.forEach(w1 - w0 + 1, [&](label w) { ws[w] = waveStart[w0 + w] - lo; });
            // Forward substitution (lower neighbours), wavefront by wavefront.
            for (label w = 0; w < w1 - w0; ++w) {
                const label p0 = ws[w];
                ctx.forEach(ws[w + 1] - p0, [&](label i) {
                    const label p = p0 + i;
                    V s = 0;
                    for (label k = es[p]; k < us[p]; ++k) s += cs[k] * rs[ps[k]];
                    rs[p] -= ds[p] * s;
                });
            }
            // Backward substitution (upper neighbours), wavefronts in reverse.
            for (label w = w1 - w0 - 1; w >= 0; --w) {
                const label p0 = ws[w];
                ctx.forEach(ws[w + 1] - p0, [&](label i) {
                    const label p = p0 + i;
                    V s = 0;
                    for (label k = us[p]; k < es[p + 1]; ++k) s += cs[k] * rs[ps[k]];
                    rs[p] -= ds[p] * s;
                });
            }
            ctx.forEach(nb, [&](label i) { x[cells[lo + i]] += rs[i]; });
        },
        dicThreads());
}

// nSweeps Gauss-Seidel sweeps of x (block-local ones alternate between x
// and the work vector t).
template <class V>
void gsSmooth(const CycleLevel<V>& L, label nSweeps, bool forward, bool fromT = false) {
    if (!L.blockLocal) {
        for (label s = 0; s < nSweeps; ++s) gsSweep(L, forward);
        return;
    }
    // Ping-pong between x and t. Started from t (fromT, odd counts only),
    // the last sweep writes x and no copy is needed.
    V* in = fromT ? L.t : L.x;
    V* out = fromT ? L.x : L.t;
    for (label s = 0; s < nSweeps; ++s) {
        blockLocalSweep(L, forward, static_cast<const V*>(in), out);
        std::swap(in, out);
    }
    if (in != L.x) copyV(L.M.addr.nCells, static_cast<const V*>(L.t), L.x);
}

// Whether nSweeps smoothing sweeps of L start from t (see gsSmooth): only
// block-local Gauss-Seidel with an odd count, which then ends in x.
template <class V>
bool sweepsFromT(const CycleLevel<V>& L, label nSweeps) {
    return L.blockLocal && !L.dic && nSweeps % 2 == 1;
}

// nSweeps sweeps of the level's smoother. DICGaussSeidel: DIC sweeps, then
// Gauss-Seidel sweeps (OpenFOAM's order); in reverse for the backward
// (adjoint) post-smoothing of a symmetric cycle.
template <class V>
void smoothLevel(const CycleLevel<V>& L, label nSweeps, bool forward, bool fromT = false) {
    if (!L.dic) {
        gsSmooth(L, nSweeps, forward, fromT);
        return;
    }
    if (!forward && !L.dicOnly) gsSmooth(L, nSweeps, forward);
    for (label s = 0; s < nSweeps; ++s) {
#if !defined(VELA_ENABLE_CUDA)
        if (L.dicCoef && L.dicEntStart) {
            dicSweepHost(L, L.r);
            continue;
        }
#endif
        if (L.dicShared > 0) {
            dicSweepShared(L, L.r);
        } else {
            dicSweep(L, L.r);
        }
    }
    if (forward && !L.dicOnly) gsSmooth(L, nSweeps, forward);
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

// coarse = the sums of fine over each coarse cell's fine cells; zero, if
// not null, is set to 0 on the coarse level (its pre-smoothing start).
template <class V>
void restrictSum(label nCoarse, const label* offsets, const label* fineCells, const V* fine, V* coarse,
                 V* zero = nullptr) {
    parallel_for(
        nCoarse, VELA_LAMBDA(label c) {
            V s = 0;
            for (label k = offsets[c]; k < offsets[c + 1]; ++k) s += fine[fineCells[k]];
            coarse[c] = s;
            if (zero) zero[c] = V(0);
        });
}

// residualV on level a and restrictSum of the residual into level c in one
// kernel: each coarse cell computes its fine cells' residuals (stored in
// a.r too) and sums them in the same order, so the results are the same.
template <class V>
void residualRestrict(const CycleLevel<V>& a, const CycleLevel<V>& c, V* zero) {
    const LduMatrixViewT<V> M = a.M;
    V* pr = a.r;
    const V* px = a.x;
    const V* pb = a.b;
    const label* offsets = c.cellOffsets;
    const label* fineCells = c.fineCells;
    V* coarse = c.b;
    updateLevelHalo(a, px);
    parallel_for(
        c.M.addr.nCells, VELA_LAMBDA(label i) {
            V s = 0;
            for (label k = offsets[i]; k < offsets[i + 1]; ++k) {
                const label f = fineCells[k];
                const V rf = pb[f] - M.diag[f] * px[f] - M.rowOffDiagProduct(f, px);
                pr[f] = rf;
                s += rf;
            }
            coarse[i] = s;
            if (zero) zero[i] = V(0);
        });
}

template <class V>
void prolong(label nFine, const label* agg, const V* coarse, V* fine) {
    parallel_for(nFine, VELA_LAMBDA(label i) { fine[i] = coarse[agg[i]]; });
}

// prolong and applyCorrection in one kernel, written to dst: x + P coarse
// (add) or P coarse. Same arithmetic as the two kernels.
template <class V>
void prolongCorrect(label nFine, const label* agg, const V* coarse, const V* x, V* dst, bool add) {
    if (add) {
        parallel_for(nFine, VELA_LAMBDA(label i) { dst[i] = x[i] + coarse[agg[i]]; });
    } else {
        parallel_for(nFine, VELA_LAMBDA(label i) { dst[i] = coarse[agg[i]]; });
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
#if !defined(__CUDA_ARCH__)
    if (L.natural) {  // the host runs the block on one thread
        naturalGaussSeidel(L, forward);
        return;
    }
#endif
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

// scaled: the matrix with its diagonal scaled to +-1 (|D|^-1/2 A |D|^-1/2).
VELA_HD inline scalar diagScale(const LduMatrixView& A, label c, bool scaled) {
    return scaled ? scalar(1) / std::sqrt(A.diag[c] < 0 ? -A.diag[c] : A.diag[c]) : scalar(1);
}

VELA_HD inline void assembleAugmented(const BlockContext& ctx, const DeviceInverse& D, scalar shift,
                                      bool scaled = false) {
    const label n = D.A.addr.nCells;
    const label w = 2 * n;
    scalar* aug = D.aug;
    ctx.forEach(n * w, [&](label k) {
        const label i = k / w, j = k % w;
        aug[k] = j < n ? shift : (j - n == i ? scalar(1) : scalar(0));
    });
    const LduMatrixView& A = D.A;
    ctx.forEach(n, [&](label c) {
        const scalar s = diagScale(A, c, scaled);
        aug[c * w + c] += s * A.diag[c] * s;
    });
    ctx.forEach(A.addr.nFaces, [&](label f) {
        const label l = A.addr.lowerAddr[f], u = A.addr.upperAddr[f];
        const scalar s = diagScale(A, l, scaled) * diagScale(A, u, scaled);
        aug[l * w + u] += s * A.upper[f];
        aug[u * w + l] += s * A.lower[f];
    });
    if (A.addr.nCoeffs > A.addr.nFaces) {
        // Interface entries (only when the finest level is the coarsest).
        ctx.forEach(n, [&](label c) {
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                if (A.addr.isInterfaceEntry(A.addr.rowEntries[k])) {
                    const label j = A.addr.rowCols[k];
                    aug[c * w + j] += diagScale(A, c, scaled) * diagScale(A, j, scaled) * A.rowCoeff(k);
                }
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
        // No finite pivot (a NaN column): report a zero pivot instead of
        // swapping with a row past the end.
        if (p >= n) return 0;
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
        // Largest and smallest diagonal, both as maxima with one operator:
        // each reduction operator type takes its own block of shared
        // memory, and the kernel must stay under 48 KB of it.
        const auto maxOp = [](scalar a, scalar b) { return a < b ? b : a; };
        scalar partMax = -1e300, partNeg = -1e300;
        for (label c = ctx.thread(); c < n; c += ctx.nThreads()) {
            partMax = maxOp(partMax, A.diag[c]);
            partNeg = maxOp(partNeg, -A.diag[c]);
        }
        const scalar maxDiagSigned = ctx.reduce(partMax, maxOp);
        const scalar minDiag = -ctx.reduce(partNeg, maxOp);
        const scalar maxAbs = maxOp(maxDiagSigned, -minDiag);
        const scalar maxDiag = maxAbs > 0 ? maxAbs : scalar(0);
        assembleAugmented(ctx, D, 0);
        const scalar minPivot = gaussJordan(ctx, D);
        bool scaled = false;
        if (minPivot < scalar(singularPivotRatio) * maxDiag) {
            // As invertCoarsest: rows of very different scale (diagonals of
            // one sign) first get their diagonal scaled to +-1; singular
            // matrices the shift.
            if (minDiag > 0 || maxDiagSigned < 0) {
                assembleAugmented(ctx, D, 0, true);
                scaled = gaussJordan(ctx, D) >= scalar(singularPivotRatio);
            }
            if (!scaled) {
                assembleAugmented(ctx, D, maxDiag / n);
                gaussJordan(ctx, D);
            }
        }
        scalar* inv = D.inv;
        const scalar* aug = D.aug;
        ctx.forEach(n * n, [&](label k) {
            const label i = k / n, j = k % n;
            inv[k] = diagScale(A, i, scaled) * aug[i * 2 * n + n + j] * diagScale(A, j, scaled);
        });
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

// The structure of a coarse level: the same for every GAMG solver that
// agglomerates the same mesh with the same settings, so it is shared
// between them (see agglomerationCache).
struct GAMGHierarchy::LevelMaps {
    std::unique_ptr<LduAddressing> addr;

    // Transfer from the finer level (l-1) to this level (l >= 1).
    Array<label> agg;                       // fine cell -> coarse cell
    Array<label> cellOffsets, fineCells;    // coarse cell -> fine cells
    Array<label> innerOffsets, innerFaces;  // coarse cell -> fine faces inside it
    Array<label> faceOffsets, fineFaces;    // coarse face -> signed fine faces
    // Interface entries of the finer level (level 1 only), see GalerkinLevel.
    Array<label> ifaceDiagOffsets, ifaceDiagEntries, ifaceFaceOffsets, ifaceFaceEntries;
    // Processor (halo) entries of the finer level, see GalerkinLevel.
    Array<label> haloEntries;
};

struct GAMGHierarchy::ReuseLevel {
    // Finer level faces (with level 1's interface entries appended), its
    // interface row entries, the aggregates and what followed from them.
    std::vector<label> lower, upper, ifEntry, agg, f2c, cLower, cUpper;
    label nCoarse = 0;
    std::shared_ptr<const LevelMaps> maps;
};

struct GAMGHierarchy::Level {
    // Levels >= 1: their structure and own matrix.
    std::shared_ptr<const LevelMaps> m;
    LduMatrix A;

    // Work vectors for this level.
    Array<scalar> x, b, r, t, q;

    // Mixed-precision cycles: single-precision matrix (diagonal and
    // row-ordered off-diagonals) and work vectors.
    Array<float> diagF, rowF;
    Array<float> xf, bf, rf, tf, qf;

    // DIC smoothers: reciprocal factor diagonal and the in-block neighbour
    // coefficients in schedule order (BlockSchedule::entRow), and their
    // single-precision copies.
    Array<scalar> rD, dicCoef;
    Array<float> rDF, dicCoefF;

    // CPU builds, block-local Gauss-Seidel: each block's cells grouped by
    // colour (see CycleLevel::bgsStart), built for the colouring bgsColor.
#if !defined(VELA_ENABLE_CUDA)
    mem::KernelVector<label> bgsStart, bgsCells;
#endif
    const label* bgsColor = nullptr;
    const void* bgsMaps = nullptr;
    label bgsN = -1, bgsNColors = -1;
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
    std::vector<int> counts;  // cells of each process
};

namespace {

// Block size of the DIC smoothers' factorisation (VELA_GAMG_DIC_BLOCK,
// default 1024 cells), or 0 when DIC and DICGaussSeidel run as Gauss-Seidel.
// On by default on the CPU backend only: on an A100 the wavefront sweeps
// cost far more than the V-cycles they save (pimpleFoam pitzDaily 110k
// cells: 6x fewer V-cycles, 3x the time per step). VELA_GAMG_DIC=1 turns
// them on for GPUs, 0 off everywhere.
#if defined(VELA_ENABLE_CUDA)
constexpr bool gpuBackend = true;
#else
constexpr bool gpuBackend = false;
#endif

label dicBlockSize() {
    static const label b = [] {
        bool on = !gpuBackend;
        if (const char* e = std::getenv("VELA_GAMG_DIC"); e && *e) on = std::atoi(e) != 0;
        if (!on) return label(0);
        const char* s = std::getenv("VELA_GAMG_DIC_BLOCK");
        return s && *s ? std::max<label>(std::atol(s), 1) : label(1024);
    }();
    return b;
}

// Locality order (VELA_GAMG_LOCAL_ORDER): 0 off, 1 on levels whose cell
// numbering scatters neighbours (see LduAddressing::numberingScattered),
// 2 on every level. Default: 1 on CPU builds, 0 on GPU builds (in GPU-style
// colour order it costs time on some meshes, so it stays opt-in there). Such a level's DIC
// smoother blocks are cut from its Cuthill-McKee order instead of its cell
// numbers, and the finest level is agglomerated in that order (coarse
// cells are numbered as they are made, so the coarser levels follow).
// refineMesh, extrudeMesh and some imported meshes number cells far from
// their neighbours; there 1024-cell blocks drop most couplings and the
// pairing makes poor aggregates (OpenFOAM's pairing too). Results do not
// depend on the thread count either way.
int localOrderMode() {
    const char* e = std::getenv("VELA_GAMG_LOCAL_ORDER");
#if defined(VELA_ENABLE_CUDA)
    constexpr int dflt = 0;
#else
    constexpr int dflt = 1;
#endif
    return e && *e ? std::atoi(e) : dflt;
}
bool useLocalOrder(const LduAddressing& a) {
    const int m = localOrderMode();
    return m >= 2 || (m == 1 && a.numberingScattered());
}
// DIC block size of a level. On a large 3-D mesh a block of 1024 cells
// can be a small part of one front of cells (cells at the same distance
// from where a Cuthill-McKee order starts; the cell numbering of a well
// numbered mesh advances front by front too), so the couplings from front
// to front fall between blocks and the smoother barely couples them. The
// finest level's blocks are doubled until they hold the widest front, but
// stay at most a sixteenth of the level. OpenFOAM 14 wave3D (3.2M cells,
// widest front 37k): 155 V-cycles in the first step's pressure solves with
// 1024-cell blocks, 30 with 64k; v2412 DTCHull (846k cells, 19k): 317 in
// 3 steps, 70 with 32k (OpenFOAM 72). This depends only on the mesh;
// VELA_GAMG_DIC_BLOCK, when set, is used as given.
label levelDicBlock(label level, const LduAddressing& a) {
    const label b = dicBlockSize();
    static const bool fixed = [] {
        const char* e = std::getenv("VELA_GAMG_DIC_BLOCK");
        return e && *e;
    }();
    if (fixed || b <= 0 || level != 0) return b;
    label w = b;
    while (w < a.cuthillMcKeeMaxFront() && 2 * w <= a.nCells() / 16) w *= 2;
    return w;
}

// DIC sweeps from shared memory (dicSweepShared) where a block's data fits
// (VELA_GAMG_DIC_SHARED=0: always from global memory).
bool dicSharedKernel() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_GAMG_DIC_SHARED");
        return !(e && *e && std::atoi(e) == 0);
    }();
    return on;
}

// Levels that get DIC sweeps (VELA_GAMG_DIC_LEVELS; default all levels
// swept with separate kernels).
label dicLevels() {
    static const label n = [] {
        const char* e = std::getenv("VELA_GAMG_DIC_LEVELS");
        return e && *e ? static_cast<label>(std::atol(e)) : label(1 << 30);
    }();
    return n;
}

}  // namespace

GAMGHierarchy::GAMGHierarchy(const SolverControls& c) : controls_(c) {
    if (dicBlockSize() > 0) {
        if (c.smoother == "DICGaussSeidel") dicMode_ = 1;
        if (c.smoother == "DIC") dicMode_ = 2;
    }
}

void GAMGHierarchy::updateDic() {
    dicActive_ = dicMode_ > 0 && !fine_->asymmetric();
    if (!dicActive_) return;
    const prof::ScopedTag tag(prof::kernelTiming() ? "GAMG DIC factor" : std::string());
    const label nL = static_cast<label>(levels_.size());
    for (label l = 0; l < std::min({fuseStart_, nL - 1, dicLevels()}); ++l) {
        const LduMatrix& A = matrix(l);
        Level& lev = *levels_[l];
        ensureSize(lev.rD, A.nCells());
        const BlockSchedule& bs =
            A.addressing().blockSchedule(levelDicBlock(l, A.addressing()), useLocalOrder(A.addressing()));
        dicFactor(A.view(), bs, lev.rD.data());
        const label nE = bs.entStart.size() > 0 ? static_cast<label>(bs.entPos.size()) : 0;
        ensureSize(lev.dicCoef, nE);
        gatherRowCoeffs(A.view(), nE, bs.entRow.data(), lev.dicCoef.data());
    }
}
GAMGHierarchy::~GAMGHierarchy() = default;

label GAMGHierarchy::nCells(label level) const {
    return level == 0 ? fineAddr_->nCells() : levels_[level]->m->addr->nCells();
}

const LduMatrix& GAMGHierarchy::matrix(label l) const { return l == 0 ? *fine_ : levels_[l]->A; }

namespace {
struct AgglomerationKey {
    const LduAddressing* addr;
    std::uint64_t id;
    label target, maxLevels;
    bool magnitude;
    bool localOrder;
    bool operator<(const AgglomerationKey& o) const {
        return std::tie(addr, id, target, maxLevels, magnitude, localOrder) <
               std::tie(o.addr, o.id, o.target, o.maxLevels, o.magnitude, o.localOrder);
    }
};
}  // namespace

// Shared coarse levels, held while some solver uses them.
struct GAMGHierarchy::AgglomerationCache {
    using Levels = std::vector<std::shared_ptr<const LevelMaps>>;
    std::map<AgglomerationKey, std::weak_ptr<const Levels>> entries;
    std::shared_ptr<const Levels> find(const AgglomerationKey& k) {
        auto it = entries.find(k);
        return it == entries.end() ? nullptr : it->second.lock();
    }
    void insert(const AgglomerationKey& k, std::shared_ptr<const Levels> v) {
        for (auto it = entries.begin(); it != entries.end();)
            it = it->second.expired() ? entries.erase(it) : std::next(it);
        entries[k] = std::move(v);
    }
};

GAMGHierarchy::AgglomerationCache& GAMGHierarchy::agglomerationCache() {
    static thread_local AgglomerationCache c;
    return c;
}

void GAMGHierarchy::agglomerate(const LduMatrix& A) {
    const mem::MemOwner memOwner_("GAMG hierarchy");
    levels_.clear();
    sharedLevels_.reset();
    agglomerated_ = false;
    aggFaceAreas_.clear();
    agg_.reset();
    fineAddr_ = &A.addressing();
    fineId_ = fineAddr_->id();
    levels_.push_back(std::make_unique<Level>());

    const label target =
        std::max(controls_.nCellsInCoarsestLevel, fuseThreshold() > 0 ? fusedCoarsestTarget : gpuCoarsestTarget);

    // Levels agglomerated on face areas alone depend only on the mesh and
    // the settings: solvers of the same mesh share them (OpenFOAM keeps one
    // agglomeration per mesh too), which matters when the mesh moves and
    // every solver would agglomerate again each time step.
    const bool magWeights = magnitudeFaceWeights(controls_);
    const std::vector<scalar>& areas = fineAddr_->hostFaceAreas(magWeights);
    const bool areaWeights =
        controls_.agglomerator != "algebraicPair" && areas.size() >= static_cast<std::size_t>(fineAddr_->nFaces());
    // Interface entries weighted by their face area too when every coupled
    // face has one.
    const bool ifcAreaWeights = areaWeights && areas.size() == static_cast<std::size_t>(fineAddr_->nCoeffs());
    const bool shareable = !dist::active() && areaWeights && (!fineAddr_->hasInterfaces() || ifcAreaWeights);
    const AgglomerationKey key{fineAddr_,           fineId_,    target,
                               controls_.maxLevels, magWeights, !dist::active() && useLocalOrder(*fineAddr_)};
    if (shareable) {
        if (auto shared = agglomerationCache().find(key)) {
            sharedLevels_ = shared;
            for (const auto& maps : *shared) {
                auto lev = std::make_unique<Level>();
                lev->m = maps;
                lev->A = LduMatrix(*maps->addr);
                levels_.push_back(std::move(lev));
            }
            fineAddr_->releaseFaceAreas();
            finishLevels();
            return;
        }
    }

    // Host copies of the current level's addressing and face weights.
    std::vector<label> lower = fineAddr_->hostLower(), upper = fineAddr_->hostUpper();
    std::vector<scalar> weight;
    if (!areaWeights) {
        std::vector<scalar> u(A.upper().size()), l(A.lower().size());
        // algebraicPair: device -> host copy of the coefficient magnitudes.
        mem::copyBackendToHost(u.data(), A.upper().data(), sizeof(scalar) * u.size());
        mem::copyBackendToHost(l.data(), A.lower().data(), sizeof(scalar) * l.size());
        weight.resize(fineAddr_->nFaces());  // two-sided faces (interface coefficients follow)
        for (std::size_t f = 0; f < weight.size(); ++f) weight[f] = std::abs(u[f]) + std::abs(l[f]);
    }
    // faceAreaPair: geometric weights where the matrix comes from a mesh.
    // On the pitzDaily cases they need 15-30% fewer V-cycles than the
    // coefficient magnitudes (algebraicPair).
    if (areaWeights) weight.assign(areas.begin(), areas.begin() + fineAddr_->nFaces());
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
        std::vector<scalar> u;
        if (!ifcAreaWeights) {
            u.resize(A.upper().size());
            mem::copyBackendToHost(u.data(), A.upper().data(), sizeof(scalar) * u.size());
        }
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

    std::vector<ReuseLevel> newReuse;
    const bool keepReuse = !dist::active() && ++agglomerations_ > 1;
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
        const std::vector<label>* order = levels_.size() == 1 && !dist::active() && useLocalOrder(*fineAddr_)
                                              ? &fineAddr_->cuthillMcKeeOrder()
                                              : nullptr;
        if (want) agg = pairMatch(nFine, lower, upper, weight, nCoarse, forward, order);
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

        // The same finer structure and aggregates as the last agglomeration
        // at this level: the same coarse faces, addressing and transfer maps.
        const std::size_t li = levels_.size() - 1;
        const LduAddressing& faChk = levels_.size() == 1 ? *fineAddr_ : *levels_.back()->m->addr;
        const ReuseLevel* prev = nullptr;
        if (!dist::active() && faChk.nHalo() == 0 && li < reuse_.size()) {
            const ReuseLevel& r = reuse_[li];
            const bool sameIfc = withIfc ? r.ifEntry == ifEntry : r.ifEntry.empty();
            if (r.nCoarse == nCoarse && sameIfc && r.agg == agg && r.lower == lower && r.upper == upper) prev = &r;
        }
        std::vector<label> cLower, cUpper, f2c;
        if (prev) {
            cLower = prev->cLower;
            cUpper = prev->cUpper;
            f2c = prev->f2c;
        } else {
            coarseFaces(lower, upper, agg, cLower, cUpper, f2c);
        }
        ReuseLevel rec;
        if (keepReuse) {
            if (prev) {
                rec = std::move(reuse_[li]);
            } else {
                rec.lower = lower;
                rec.upper = upper;
                if (withIfc) rec.ifEntry = ifEntry;
                rec.agg = agg;
                rec.f2c = f2c;
                rec.cLower = cLower;
                rec.cUpper = cUpper;
                rec.nCoarse = nCoarse;
            }
        }
        std::vector<label> f2cIfc;
        if (withIfc) {
            f2cIfc.assign(f2c.begin() + nf, f2c.end());
            f2c.resize(nf);
            lower.resize(nf);
            upper.resize(nf);
            weight.resize(nf);
        }

        auto lev = std::make_unique<Level>();
        if (prev) {
            lev->m = rec.maps;
            lev->A = LduMatrix(*rec.maps->addr);
        } else {
            auto maps = std::make_shared<LevelMaps>();
            // Processor (halo) entries of the finer level: each stays one
            // coarse interface entry from the coarse cell of its row to the same
            // halo slot, filled by the coarsened halo exchange (no merging, so
            // both sides keep the processor-face order).
            const LduAddressing& fa = levels_.size() == 1 ? *fineAddr_ : *levels_.back()->m->addr;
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
                maps->addr = std::make_unique<LduAddressing>(nCoarse, cLower, cUpper, std::move(hifc));
                maps->addr->setHaloExchange(std::move(ex));
                maps->haloEntries.assign(hk);
            } else {
                maps->addr = std::make_unique<LduAddressing>(nCoarse, cLower, cUpper);
            }
            lev->A = LduMatrix(*maps->addr);
            lev->m = maps;

            std::vector<label> cells(nFine);
            for (label c = 0; c < nFine; ++c) cells[c] = c;
            std::vector<label> off, items;
            groupBy(nCoarse, agg, cells, off, items);
            maps->agg.assign(agg);
            maps->cellOffsets.assign(off);
            maps->fineCells.assign(items);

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
            maps->innerOffsets.assign(off);
            maps->innerFaces.assign(items);
            groupBy(static_cast<label>(cLower.size()), faceKey, faceItem, off, items);
            maps->faceOffsets.assign(off);
            maps->fineFaces.assign(items);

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
                    }
                }
                groupBy(nCoarse, dKey, dItem, off, items);
                maps->ifaceDiagOffsets.assign(off);
                maps->ifaceDiagEntries.assign(items);
                groupBy(static_cast<label>(cLower.size()), fKey, fItem, off, items);
                maps->ifaceFaceOffsets.assign(off);
                maps->ifaceFaceEntries.assign(items);
            }
            rec.maps = maps;
        }
        // Coarse face weights for the next level's pairing (faces, then
        // interface entries, in the order the sums always took).
        std::vector<scalar> cw(cLower.size(), 0);
        for (std::size_t f = 0; f < f2c.size(); ++f) {
            if (f2c[f] != insideAggregate) cw[entryFace(f2c[f])] += weight[f];
        }
        if (withIfc) {
            for (std::size_t i = 0; i < f2cIfc.size(); ++i) {
                if (f2cIfc[i] != insideAggregate) cw[entryFace(f2cIfc[i])] += ifWeight[i];
            }
        }
        if (keepReuse) newReuse.push_back(std::move(rec));
        lower = std::move(cLower);
        upper = std::move(cUpper);
        weight = std::move(cw);
        nFine = nCoarse;
        levels_.push_back(std::move(lev));
    }
    reuse_ = std::move(newReuse);
    if (shareable && !agglomerated_) {
        auto shared = std::make_shared<std::vector<std::shared_ptr<const LevelMaps>>>();
        for (std::size_t l = 1; l < levels_.size(); ++l) shared->push_back(levels_[l]->m);
        sharedLevels_ = shared;
        agglomerationCache().insert(key, std::move(shared));
    }
    // The face areas are made again for the next agglomeration (if any).
    fineAddr_->releaseFaceAreas();
    finishLevels();
}

void GAMGHierarchy::finishLevels() {
    const mem::MemOwner memOwner_("GAMG hierarchy");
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
    const mem::MemOwner memOwner_("GAMG hierarchy");
    if (!fineAddr_ || &A.addressing() != fineAddr_ || A.addressing().id() != fineId_ || levels_.empty()) {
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
        g.nCells = lev.m->addr->nCells();
        g.nFaces = lev.m->addr->nFaces();
        g.cellOffsets = lev.m->cellOffsets.data();
        g.fineCells = lev.m->fineCells.data();
        g.innerOffsets = lev.m->innerOffsets.data();
        g.innerFaces = lev.m->innerFaces.data();
        g.faceOffsets = lev.m->faceOffsets.data();
        g.fineFaces = lev.m->fineFaces.data();
        if (!lev.m->ifaceDiagOffsets.empty()) {
            g.ifaceDiagOffsets = lev.m->ifaceDiagOffsets.data();
            g.ifaceDiagEntries = lev.m->ifaceDiagEntries.data();
            g.ifaceFaceOffsets = lev.m->ifaceFaceOffsets.data();
            g.ifaceFaceEntries = lev.m->ifaceFaceEntries.data();
        }
        if (lev.m->haloEntries.size() > 0) {
            g.haloEntries = lev.m->haloEntries.data();
            g.nHaloEntries = static_cast<label>(lev.m->haloEntries.size());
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
    // Row-ordered coefficients for the levels swept with separate kernels
    // (fused levels are small enough to stay in cache).
    // Levels smoothed by DIC alone never read the colour-ordered copy (it
    // is only for Gauss-Seidel sweeps): rows only there, which saves a copy
    // of the coefficients per level.
    const bool dicOnly = dicMode_ == 2 && !fine_->asymmetric();
    const label dicEnd = dicOnly ? std::min({fuseStart_, nL - 1, dicLevels()}) : 0;
    for (label l = 0; l < std::max<label>(1, std::min(fuseStart_, nL)); ++l) {
        const LduMatrix& M = matrix(l);
        if (l < dicEnd) {
            M.cacheRowValues();
        } else {
            M.cacheSweepValues();
        }
    }
    updateCoarsest();
    // Build the lazily computed colourings now: the V-cycle is recorded as
    // a graph, and nothing may allocate or copy to the device while recording.
    for (label l = 0; l < nL; ++l) (void)matrix(l).addressing().coloring();
    updateDic();
    // (Decomposed runs have an iterative coarsest level, so no mixed precision.)
    mixed_ = mixedAvailable && controls_.mixedPrecision && coarseDenseN_ > 0;
    if (mixed_) refreshSingle();
}

void GAMGHierarchy::updateDiagonal(const LduMatrix& A) {
    const label nL = static_cast<label>(levels_.size());
    if (!fineAddr_ || &A.addressing() != fineAddr_ || A.addressing().id() != fineId_ || fine_ != &A || nL == 0 ||
        agglomerated_ || dist::active()) {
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
        g.nCells = lev.m->addr->nCells();
        g.cellOffsets = lev.m->cellOffsets.data();
        g.fineCells = lev.m->fineCells.data();
        g.innerOffsets = lev.m->innerOffsets.data();
        g.innerFaces = lev.m->innerFaces.data();
        if (!lev.m->ifaceDiagOffsets.empty()) {
            g.ifaceDiagOffsets = lev.m->ifaceDiagOffsets.data();
            g.ifaceDiagEntries = lev.m->ifaceDiagEntries.data();
        }
        if (l - 1 >= fuseStart_) {
            fused.lv[fused.n++] = g;
        } else {
            galerkinDiagonal(g);
        }
    }
    if (fused.n > 0) galerkinDiagonalFused(fused);
    updateCoarsest();
    updateDic();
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
    invertCoarsest(n, dense, maxDiag, inv);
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
    std::vector<int>& counts = gatherCounts_;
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
    invertCoarsest(N, dense, maxDiag, inv);  // as for the single-process dense level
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
    if (dist::deviceResident()) {
        dist::deviceHooks()->gatherv(lev.b.data(), gatherB_.data(), gatherCounts_.data(), vela::detail::streamHandle());
    } else {
        std::vector<scalar> b(static_cast<std::size_t>(n));
        if (n > 0) mem::copyBackendToHost(b.data(), lev.b.data(), sizeof(scalar) * n);
        const std::vector<scalar> all = dist::gatherHook()(b, nullptr);
        mem::copyHostToBackend(gatherB_.data(), all.data(), sizeof(scalar) * all.size());
    }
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
        std::vector<int>& counts = G.counts;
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
    if (dist::deviceResident()) {
        dist::deviceHooks()->gatherv(lev.b.data(), G.b.data(), G.counts.data(), vela::detail::streamHandle());
    } else {
        std::vector<scalar> b(static_cast<std::size_t>(n));
        if (n > 0) mem::copyBackendToHost(b.data(), lev.b.data(), sizeof(scalar) * n);
        const std::vector<scalar> all = dist::gatherHook()(b, nullptr);
        if (!all.empty()) mem::copyHostToBackend(G.b.data(), all.data(), sizeof(scalar) * all.size());
    }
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
    const V* inv = nullptr;             // dense coarsest inverse, or null
    Dot2* sums = nullptr;               // correction scaling sums, one per level
    std::function<void()> coarseSolve;  // iterative coarsest-level solve (inv null)
};

// Whether level l runs as a separate level with pre-smoothing (not the
// fused tail or the coarsest level).
template <class V>
bool preSmoothed(const CycleSetup<V>& S, label l) {
    const label L = static_cast<label>(S.lv.size()) - 1;
    return l < L && !(l == S.fuseStart && S.inv) && S.lv[l].nPre > 0;
}

// zeroed: the level's pre-smoothing start vector was set to 0 by the
// restriction into it.
template <class V>
void runCycle(const CycleSetup<V>& S, label l, bool zeroed = false) {
    const prof::ScopedTag tag(prof::kernelTiming() ? "GAMG level " + std::to_string(l) : std::string());
    const label L = static_cast<label>(S.lv.size()) - 1;
    const CycleLevel<V>& a = S.lv[l];
    const label n = a.M.addr.nCells;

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
    const CycleLevel<V>& c = S.lv[l + 1];
    // The coarse level's pre-smoothing start is zeroed by the restriction.
    const bool zeroCoarse = preSmoothed(S, l + 1);
    V* cStart = zeroCoarse ? (sweepsFromT(c, c.nPre) ? c.t : c.x) : nullptr;
    const V* r = a.b;
    if (a.nPre > 0) {
        const bool fromT = sweepsFromT(a, a.nPre);
        if (!zeroed) fillV(n, fromT ? a.t : a.x, V(0));
        smoothLevel(a, a.nPre, true, fromT);
        residualRestrict(a, c, cStart);
        r = a.r;
    } else {
        restrictSum(c.M.addr.nCells, c.cellOffsets, c.fineCells, r, c.b, cStart);
    }

    runCycle(S, l + 1, zeroCoarse);

    const bool postFromT = sweepsFromT(a, a.nPost);
    if (a.scale) {
        // Prolongate: t = P x_coarse
        prolong(n, c.agg, c.x, a.t);
        updateLevelHalo(a, static_cast<const V*>(a.t));
        scaledCorrection(a.M, r, a.t, a.q, a.x, a.nPre > 0, S.sums + l);
        smoothLevel(a, a.nPost, a.postForward);
    } else {
        prolongCorrect(n, c.agg, static_cast<const V*>(c.x), static_cast<const V*>(a.x), postFromT ? a.t : a.x,
                       a.nPre > 0);
        smoothLevel(a, a.nPost, a.postForward, postFromT);
    }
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
#if !defined(VELA_ENABLE_CUDA)
        // The fine matrix's size decides for every level, as for the
        // Krylov preconditioners and smoothers.
        d.natural = naturalDICRequested(matrix(0).nCells());
        if (d.natural) d.blockLocal = false;
#endif
#if !defined(VELA_ENABLE_CUDA)
        if (d.blockLocal) {
            const label n = A.addressing().nCells();
            const mem::KernelAccess access(false);
            if (lev.bgsColor != d.color || lev.bgsMaps != lev.m.get() || lev.bgsN != n || lev.bgsNColors != d.nColors ||
                lev.bgsStart.empty()) {
                constexpr label B = BlockContext::maxThreads;
                const label nb = (n + B - 1) / B, nC = d.nColors;
                lev.bgsStart.assign(nb * nC + 1, 0);
                for (label c = 0; c < n; ++c) ++lev.bgsStart[(c / B) * nC + d.color[c] + 1];
                for (label i = 0; i < nb * nC; ++i) lev.bgsStart[i + 1] += lev.bgsStart[i];
                lev.bgsCells.assign(n, 0);
                std::vector<label> pos(lev.bgsStart.begin(), lev.bgsStart.end() - 1);
                for (label c = 0; c < n; ++c) lev.bgsCells[pos[(c / B) * nC + d.color[c]]++] = c;
                lev.bgsColor = d.color;
                lev.bgsMaps = lev.m.get();
                lev.bgsN = n;
                lev.bgsNColors = nC;
            }
            d.bgsStart = lev.bgsStart.data();
            d.bgsCells = lev.bgsCells.data();
        }
#endif
        d.postForward = !symmetric;
        if (dicActive_ && l < std::min({fuseStart_, L, dicLevels()})) {
            const BlockSchedule& bs =
                A.addressing().blockSchedule(levelDicBlock(l, A.addressing()), useLocalOrder(A.addressing()));
            d.dic = true;
            d.dicOnly = dicMode_ == 2;
            if constexpr (std::is_same_v<V, scalar>) {
                d.rD = lev.rD.data();
                d.dicCoef = lev.dicCoef.data();
            } else {
                d.rD = lev.rDF.data();
                d.dicCoef = lev.dicCoefF.data();
            }
            d.dicEntStart = bs.entStart.data();
            d.dicUpperStart = bs.upperStart.data();
            d.dicEntPos = bs.entPos.data();
            const std::size_t bytes = dicSharedBytes<V>(bs.blockSize, bs.maxEntries, bs.maxWaves);
            d.dicShared = dicSharedKernel() && bytes <= maxSingleBlockSharedBytes() ? bytes : 0;
            d.dicCells = bs.cells.data();
            d.dicWaveStart = bs.waveStart.data();
            d.dicBlockWaves = bs.blockWaves.data();
            d.dicBlocks = bs.nBlocks;
            d.dicBlockSize = bs.blockSize;
        }
        if (A.addressing().nHalo() > 0) d.halo = &A.addressing();
        if (l > 0) {
            d.cellOffsets = lev.m->cellOffsets.data();
            d.fineCells = lev.m->fineCells.data();
            d.agg = lev.m->agg.data();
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
        if (dicActive_ && lev.rD.size() == n) {
            ensureSize(lev.rDF, n);
            convertTo(n, lev.rDF.data(), lev.rD.data(), false);
            ensureSize(lev.dicCoefF, lev.dicCoef.size());
            convertTo(lev.dicCoef.size(), lev.dicCoefF.data(), lev.dicCoef.data(), false);
        }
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
    // only cycles with a dense (or device-gathered) coarsest level are
    // recorded as a graph.
    if (!deviceResident()) {
        record();
        return;
    }
    std::vector<const void*> key = cycleKey();
    key.insert(key.end(), {x.data(), b.data(), accumulate ? &top : nullptr});
    graphs_[symmetric ? 1 : 0]->run(key, record);
}

bool GAMGHierarchy::deviceResident() const {
    if (coarseDenseN_ > 0) return true;
    if (!dist::deviceResident()) return false;
    if (agglomerated_) return agg_ && agg_->inner && agg_->inner->deviceResident();
    return gatherN_ > 0;
}

std::vector<const void*> GAMGHierarchy::cycleKey() const {
    // Everything the recorded launches depend on, apart from x and b.
    std::vector<const void*> key{this,
                                 coarseInv_.data(),
                                 reinterpret_cast<const void*>(std::size_t(fuseStart_)),
                                 mixed_ ? coarseInvF_.data() : nullptr,
                                 gatherInv_.data(),
                                 gatherB_.data()};
    if (agglomerated_ && agg_) {
        key.insert(key.end(), {agg_->x.data(), agg_->b.data()});
        if (agg_->inner) {
            const std::vector<const void*> inner = agg_->inner->cycleKey();
            key.insert(key.end(), inner.begin(), inner.end());
        }
    }
    for (label l = 0; l < static_cast<label>(levels_.size()); ++l) {
        const LduMatrixView v = matrix(l).view();
        key.insert(key.end(),
                   {&matrix(l).addressing(), v.diag, v.upper, v.lower, v.rowValues, matrix(l).sweepValues()});
        if (mixed_) {
            const Level& lev = *levels_[l];
            key.insert(key.end(), {lev.diagF.data(), lev.rowF.data(), lev.xf.data()});
        }
    }
    return key;
}

// ------------------------------------------------------------ solver
GAMGSolver::GAMGSolver(SolverControls c) : LinearSolver(std::move(c)), amg_(GAMGHierarchy::shared(controls_)) {}
GAMGSolver::~GAMGSolver() = default;

namespace {
// Every setting a hierarchy reads (GAMGHierarchy uses no tolerance).
std::string hierarchyKey(const SolverControls& k) {
    return k.smoother + '|' + k.agglomerator + '|' + k.faceAreaWeights + '|' + std::to_string(k.nCellsInCoarsestLevel) +
           '|' + std::to_string(k.nPreSweeps) + '|' + std::to_string(k.nPostSweeps) + '|' +
           std::to_string(k.nFinestSweeps) + '|' + std::to_string(k.preSweepsLevelMultiplier) + '|' +
           std::to_string(k.maxPreSweeps) + '|' + std::to_string(k.postSweepsLevelMultiplier) + '|' +
           std::to_string(k.maxPostSweeps) + '|' + std::to_string(k.scaleCorrection) +
           std::to_string(k.directSolveCoarsest) + std::to_string(k.mixedPrecision) + '|' + std::to_string(k.maxLevels);
}
struct SharedHierarchy {
    std::string key;
    std::weak_ptr<GAMGHierarchy> h;
};
// One registry per host thread: `vela ensemble` runs cases on several
// threads at once, and a shared vector was erased and grown by all of them
// without a lock (a double free in test_determinism). A hierarchy is only
// ever shared between the solvers of one case, which run on one thread.
std::vector<SharedHierarchy>& sharedHierarchies() {
    static thread_local std::vector<SharedHierarchy> v;
    return v;
}
// VELA_GAMG_SHARE=0: one hierarchy per solver, as before.
bool shareHierarchies() {
    static const bool on = [] {
        const char* e = std::getenv("VELA_GAMG_SHARE");
        return !(e && *e && std::atoi(e) == 0);
    }();
    return on;
}
}  // namespace

std::shared_ptr<GAMGHierarchy> GAMGHierarchy::shared(const SolverControls& c) {
    auto h = std::make_shared<GAMGHierarchy>(c);
    h->key_ = hierarchyKey(c);
    if (shareHierarchies()) {
        auto& reg = sharedHierarchies();
        reg.erase(std::remove_if(reg.begin(), reg.end(), [](const SharedHierarchy& e) { return e.h.expired(); }),
                  reg.end());
        reg.push_back({h->key_, h});
    }
    return h;
}

void GAMGHierarchy::acquire(std::shared_ptr<GAMGHierarchy>& h, const LduAddressing& a) {
    if (h->holds(a) || !shareHierarchies()) return;
    for (const SharedHierarchy& e : sharedHierarchies()) {
        if (e.key != h->key_) continue;
        auto o = e.h.lock();
        if (o && o != h && o->holds(a)) {
            h = std::move(o);
            return;
        }
    }
    // None agglomerated for this addressing yet: h agglomerates (again) in
    // its next update.
}

SolverPerformance GAMGSolver::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    GAMGHierarchy::acquire(amg_, A.addressing());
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
    GAMGHierarchy::acquire(amg_, A.addressing());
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

GAMGPreconditioner::GAMGPreconditioner(const SolverControls& c)
    : amg_(GAMGHierarchy::shared(c)), nVcycles_(c.nVcycles) {}
GAMGPreconditioner::~GAMGPreconditioner() = default;

void GAMGPreconditioner::update(const LduMatrix& A) {
    GAMGHierarchy::acquire(amg_, A.addressing());
    amg_->update(A);
    A_ = &A;
}

// nVcycles V-cycles on A w = r from w = 0: after the first, each cycle
// corrects w with the cycle applied to the residual r - A w.
void GAMGPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const {
    amg_->vcycle(w, r, true);
    if (nVcycles_ < 2) return;
    ensureSize(res_, w.size());
    for (label cycle = 1; cycle < nVcycles_; ++cycle) {
        A_->residual(res_.span(), cspan(w), r);
        amg_->vcycle(w, res_.cspan(), true, true);
    }
}

GAMGKrylovSolver::GAMGKrylovSolver(const SolverControls& c) : LinearSolver(c) {}
GAMGKrylovSolver::~GAMGKrylovSolver() = default;

LinearSolver& GAMGKrylovSolver::pick(const LduMatrix& A) {
    if (A.symmetric()) {
        if (!pcg_) {
            SolverControls c = controls_;
            c.solver = "PCG";
            c.preconditioner = "GAMG";
            if (c.krylovSingleSweeps) c.nFinestSweeps = c.nPostSweeps = c.maxPostSweeps = 1;
            pcg_ = std::make_unique<PCG>(c);
        }
        return *pcg_;
    }
    if (!gamg_) gamg_ = std::make_unique<GAMGSolver>(controls_);
    return *gamg_;
}

SolverPerformance GAMGKrylovSolver::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    return pick(A).solve(A, x, b);
}

std::vector<SolverPerformance> GAMGKrylovSolver::solveComponents(LduMatrix& A,
                                                                 const std::vector<Span<const scalar>>& diags,
                                                                 const std::vector<Span<scalar>>& xs,
                                                                 const std::vector<Span<const scalar>>& bs) {
    return pick(A).solveComponents(A, diags, xs, bs);
}

}  // namespace vela::linalg
