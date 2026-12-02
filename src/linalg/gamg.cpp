// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/gamg.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>

#include "detail.hpp"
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
// user's nCellsInCoarsestLevel if larger). GPU levels below ~100 cells are
// launch-latency bound, so a dense solve there is cheaper than more levels.
constexpr label gpuCoarsestTarget = 128;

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
    std::vector<Key> keys;
    keys.reserve(nf);
    fineToCoarseFace.assign(nf, insideAggregate);
    for (label f = 0; f < nf; ++f) {
        const label cl = agg[lower[f]], cu = agg[upper[f]];
        if (cl == cu) continue;
        keys.push_back(cl < cu ? Key{cl, cu, f, false} : Key{cu, cl, f, true});
    }
    std::sort(keys.begin(), keys.end(),
              [](const Key& a, const Key& b) { return a.l != b.l ? a.l < b.l : (a.u != b.u ? a.u < b.u : a.f < b.f); });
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
// extended lambdas inside private member functions).
void denseMatVec(label n, const scalar* inv, const scalar* b, scalar* x) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            scalar s = 0;
            const scalar* row = inv + static_cast<std::size_t>(i) * n;
            for (label j = 0; j < n; ++j) s += row[j] * b[j];
            x[i] = s;
        });
}

void restrictSum(label nCoarse, const label* offsets, const label* fineCells, const scalar* fine, scalar* coarse) {
    parallel_for(
        nCoarse, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = offsets[c]; k < offsets[c + 1]; ++k) s += fine[fineCells[k]];
            coarse[c] = s;
        });
}

void prolong(label nFine, const label* agg, const scalar* coarse, scalar* fine) {
    parallel_for(nFine, VELA_LAMBDA(label i) { fine[i] = coarse[agg[i]]; });
}

// The two sums of the correction scaling factor.
struct Dot2 {
    scalar a = 0, b = 0;
    VELA_HD Dot2 operator+(const Dot2& o) const { return Dot2{a + o.a, b + o.b}; }
};

// OpenFOAM GAMGSolver::scale applied to the prolonged correction t, with r
// the residual it corrects: sf = (t.r)/(t.At), then
// dx = sf t + (r - sf A t)/D (scaling plus one Jacobi step), and x += dx
// (or x = dx). sf is computed and used on the device, so this does not
// synchronise with the host.
void scaledCorrection(const LduMatrix& A, const scalar* r, const scalar* t, scalar* q, scalar* x, bool add,
                      Dot2* sums) {
    const LduMatrixView M = A.view();
    parallel_sum_to<Dot2>(
        M.addr.nCells,
        VELA_LAMBDA(label c) {
            const scalar At = M.diag[c] * t[c] + M.rowOffDiagProduct(c, t);
            q[c] = At;
            return Dot2{t[c] * r[c], t[c] * At};
        },
        sums);
    parallel_for(
        M.addr.nCells, VELA_LAMBDA(label c) {
            const Dot2 s = *sums;
            scalar sf = s.a / (s.b >= 0 ? s.b + detail::vSmall : s.b - detail::vSmall);
            if (!(sf - sf == 0)) sf = 1;  // not finite
            const scalar dx = sf * t[c] + (r[c] - sf * q[c]) / M.diag[c];
            x[c] = add ? x[c] + dx : dx;
        });
}

// r = b - A x, returning sum |r| (one kernel instead of two).
scalar residualSumMag(const LduMatrix& A, scalar* r, const scalar* x, const scalar* b) {
    const LduMatrixView M = A.view();
    return parallel_sum<scalar>(
        M.addr.nCells, VELA_LAMBDA(label c) {
            const scalar rc = b[c] - M.diag[c] * x[c] - M.rowOffDiagProduct(c, x);
            r[c] = rc;
            return rc < 0 ? -rc : rc;
        });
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

    // Work vectors for this level.
    Array<scalar> x, b, r, t, q;
};

GAMGHierarchy::GAMGHierarchy(const SolverControls& c) : controls_(c) {}
GAMGHierarchy::~GAMGHierarchy() = default;

label GAMGHierarchy::nCells(label level) const {
    return level == 0 ? fineAddr_->nCells() : levels_[level]->addr->nCells();
}

const LduMatrix& GAMGHierarchy::matrix(label l) const { return l == 0 ? *fine_ : levels_[l]->A; }

void GAMGHierarchy::agglomerate(const LduMatrix& A) {
    levels_.clear();
    fineAddr_ = &A.addressing();
    levels_.push_back(std::make_unique<Level>());

    const label target = std::max(controls_.nCellsInCoarsestLevel, gpuCoarsestTarget);

    // Host copies of the current level's addressing and face weights.
    std::vector<label> lower = fineAddr_->hostLower(), upper = fineAddr_->hostUpper();
    std::vector<scalar> weight;
    {
        std::vector<scalar> u(A.upper().size()), l(A.lower().size());
        // Device -> host copy of coefficient magnitudes.
        mem::copyBackendToHost(u.data(), A.upper().data(), sizeof(scalar) * u.size());
        mem::copyBackendToHost(l.data(), A.lower().data(), sizeof(scalar) * l.size());
        weight.resize(u.size());
        for (std::size_t f = 0; f < u.size(); ++f) weight[f] = std::abs(u[f]) + std::abs(l[f]);
    }
    label nFine = fineAddr_->nCells();

    bool forward = true;
    while (nFine > target && static_cast<label>(levels_.size()) < controls_.maxLevels) {
        // One pairing pass per level (~2x coarsening), as in OpenFOAM:
        // two passes per level save levels but cost 1.4-2x more cycles.
        label nCoarse = 0;
        std::vector<label> agg = pairMatch(nFine, lower, upper, weight, nCoarse, forward);
        forward = !forward;
        if (nCoarse >= nFine * 0.9 || nCoarse < 1) break;  // stagnation

        std::vector<label> cLower, cUpper, f2c;
        coarseFaces(lower, upper, agg, cLower, cUpper, f2c);

        auto lev = std::make_unique<Level>();
        lev->addr = std::make_unique<LduAddressing>(nCoarse, cLower, cUpper);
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
    scaleSums_ = Array<scalar>(2 * static_cast<label>(levels_.size()));
    for (auto& g : graphs_) g = std::make_unique<CapturedGraph>();
}

void GAMGHierarchy::update(const LduMatrix& A) {
    if (!fineAddr_ || &A.addressing() != fineAddr_ || levels_.empty()) agglomerate(A);
    fine_ = &A;

    for (std::size_t l = 1; l < levels_.size(); ++l) {
        const LduMatrix& F = matrix(static_cast<label>(l) - 1);
        Level& lev = *levels_[l];
        const LduMatrixView fv = F.view();
        const bool asym = F.asymmetric();
        if (asym && lev.A.symmetric()) lev.A.lower();  // make coarse asymmetric too

        // Coarse diagonal: fine diagonals + both coefficients of faces
        // inside the aggregate.
        {
            scalar* d = lev.A.diag().data();
            const label* co = lev.cellOffsets.data();
            const label* fc = lev.fineCells.data();
            const label* io = lev.innerOffsets.data();
            const label* inf = lev.innerFaces.data();
            parallel_for(
                lev.addr->nCells(), VELA_LAMBDA(label c) {
                    scalar s = 0;
                    for (label k = co[c]; k < co[c + 1]; ++k) s += fv.diag[fc[k]];
                    for (label k = io[c]; k < io[c + 1]; ++k) {
                        const label f = inf[k];
                        s += fv.upper[f] + fv.lower[f];
                    }
                    d[c] = s;
                });
        }
        // Coarse off-diagonals: sums of fine face coefficients, swapping
        // upper/lower where the coarse face orientation is reversed.
        {
            scalar* up = lev.A.upper().data();
            scalar* lo = asym ? lev.A.lower().data() : nullptr;
            const label* fo = lev.faceOffsets.data();
            const label* ff = lev.fineFaces.data();
            parallel_for(
                lev.addr->nFaces(), VELA_LAMBDA(label cf) {
                    scalar su = 0, sl = 0;
                    for (label k = fo[cf]; k < fo[cf + 1]; ++k) {
                        const label e = ff[k];
                        if (e >= 0) {
                            su += fv.upper[e];
                            sl += fv.lower[e];
                        } else {
                            su += fv.lower[~e];
                            sl += fv.upper[~e];
                        }
                    }
                    up[cf] = su;
                    if (lo) lo[cf] = sl;
                });
        }
    }
    updateCoarsest();
}

void GAMGHierarchy::updateCoarsest() {
    const label L = static_cast<label>(levels_.size()) - 1;
    const LduMatrix& A = matrix(L);
    const label n = A.nCells();
    if (n > maxDenseCoarsest) {
        coarseDenseN_ = 0;
        if (!coarseSolver_) {
            SolverControls c = controls_;
            c.preconditioner = "DIC";
            c.tolerance = 0;
            c.relTol = 1e-2;
            c.maxIter = 100;
            c.minIter = 0;
            if (A.asymmetric()) {
                coarseSolver_ = std::make_unique<PBiCGStab>(c);
            } else {
                coarseSolver_ = std::make_unique<PCG>(c);
            }
        }
        return;
    }

    const LduAddressing& ad = A.addressing();
    std::vector<scalar> diag(n), up(ad.nFaces()), lo(ad.nFaces());
    if (n > 0) mem::copyBackendToHost(diag.data(), A.diag().data(), sizeof(scalar) * n);
    if (ad.nFaces() > 0) {
        mem::copyBackendToHost(up.data(), A.upper().data(), sizeof(scalar) * ad.nFaces());
        mem::copyBackendToHost(lo.data(), A.lower().data(), sizeof(scalar) * ad.nFaces());
    }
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

void GAMGHierarchy::cycle(label l, bool symmetric) {
    const prof::ScopedTag tag(prof::kernelTiming() ? "GAMG level " + std::to_string(l) : std::string());
    Level& lev = *levels_[l];
    const LduMatrix& A = matrix(l);
    const label n = A.nCells();
    const label L = static_cast<label>(levels_.size()) - 1;

    if (l == L) {
        if (coarseDenseN_ > 0) {
            denseMatVec(n, coarseInv_.data(), lev.b.data(), lev.x.data());
        } else {
            fill(lev.x.span(), 0);
            coarseSolver_->solve(A, lev.x.span(), lev.b.cspan());
        }
        return;
    }

    const label nPost = l == 0 ? controls_.nFinestSweeps : controls_.nPostSweeps;
    const label nPre = symmetric ? std::max<label>(nPost, 1) : controls_.nPreSweeps;
    const label nPostEff = symmetric ? nPre : nPost;

    // Residual to restrict: b - A x after pre-smoothing from x = 0, which
    // without pre-smoothing is b itself (x is then set by the correction).
    const scalar* r = lev.b.data();
    if (nPre > 0) {
        fill(lev.x.span(), 0);
        for (label s = 0; s < nPre; ++s) gaussSeidelSweep(A, lev.x.span(), lev.b.cspan(), true);
        A.residual(lev.r.span(), lev.x.cspan(), lev.b.cspan());
        r = lev.r.data();
    }
    Level& coarse = *levels_[l + 1];
    restrictSum(coarse.addr->nCells(), coarse.cellOffsets.data(), coarse.fineCells.data(), r, coarse.b.data());

    cycle(l + 1, symmetric);

    // Prolongate: t = P x_coarse
    prolong(n, coarse.agg.data(), coarse.x.data(), lev.t.data());
    // OpenFOAM scales every correction except the one from the coarsest
    // level (where the factor is 1 for an exact coarse solve).
    if (!symmetric && controls_.scaleCorrection && (l == 0 || l < L - 1)) {
        scaledCorrection(A, r, lev.t.data(), lev.q.data(), lev.x.data(), nPre > 0,
                         reinterpret_cast<Dot2*>(scaleSums_.data()) + l);
    } else if (nPre > 0) {
        axpy(lev.x.span(), 1, lev.t.cspan());
    } else {
        copy(lev.x.span(), lev.t.cspan());
    }

    for (label s = 0; s < nPostEff; ++s) {
        gaussSeidelSweep(A, lev.x.span(), lev.b.cspan(), /*forward=*/!symmetric);
    }
}

void GAMGHierarchy::vcycle(Span<scalar> x, Span<const scalar> b, bool symmetric, bool accumulate) {
    Level& top = *levels_[0];
    auto record = [&] {
        copy(top.b.span(), b);
        cycle(0, symmetric);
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
    // Everything the recorded launches depend on.
    std::vector<const void*> key{x.data(), b.data(), coarseInv_.data(), accumulate ? &top : nullptr};
    for (label l = 0; l < static_cast<label>(levels_.size()); ++l) {
        const LduMatrixView v = matrix(l).view();
        key.insert(key.end(), {&matrix(l).addressing(), v.diag, v.upper, v.lower});
    }
    graphs_[symmetric ? 1 : 0]->run(key, record);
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
    const scalar nf = normFactor(A, x, b, r_.cspan(), e_.span());
    A.residual(r_.span(), x, b);
    perf.initialResidual = sumMag(r_.cspan()) / nf;
    perf.finalResidual = perf.initialResidual;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        amg_->update(A);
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

GAMGPreconditioner::GAMGPreconditioner(const SolverControls& c) : amg_(std::make_unique<GAMGHierarchy>(c)) {}
GAMGPreconditioner::~GAMGPreconditioner() = default;

void GAMGPreconditioner::update(const LduMatrix& A) { amg_->update(A); }

void GAMGPreconditioner::precondition(Span<scalar> w, Span<const scalar> r) const { amg_->vcycle(w, r, true); }

}  // namespace vela::linalg
