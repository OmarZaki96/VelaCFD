// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/krylov.hpp"

#include <cmath>
#include <cstdlib>

#include "detail.hpp"
#include "device_loop.hpp"
#include "vela/core/exec.hpp"
#include "vela/linalg/preconditioners.hpp"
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

void gaussSeidelSweepComponents(const LduMatrix& A, const Components& C, bool forward) {
    updateHalos(A, C);
    const Coloring& col = A.addressing().coloring();
    const LduMatrixView M = A.view();
    const label* cells = col.cells.data();
    for (label kk = 0; kk < col.nColors; ++kk) {
        const label k = forward ? kk : col.nColors - 1 - kk;
        const label start = col.hostOffsets[k];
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

// Gauss-Seidel sweeps without one launch per colour (VELA_SMOOTH_BLOCK_GS,
// default on; not for matrices with halo columns or decomposed runs).
bool blockLocalSmoothing(const LduMatrix& A) {
    static const bool on = [] {
        const char* e = std::getenv("VELA_SMOOTH_BLOCK_GS");
        return e ? std::atoi(e) != 0 : true;
    }();
    return on && !dist::active() && A.addressing().nHalo() == 0;
}

// One (symmetric: forward then backward) Gauss-Seidel sweep of every
// component as a single kernel. Each thread block sweeps the colours of its
// own range of BlockContext::maxThreads cells with barriers in between and
// reads neighbours in other blocks from xIn (Jacobi coupling across blocks).
// Only xOut is written, so the result does not depend on block order; the
// rows of a block are contiguous, so their coefficients are read coalesced
// and the backward pass finds them in cache.
void blockLocalSweepComponents(const LduMatrix& A, const Components& C, const label* color, label nColors,
                               scalar* const (&xIn)[maxComponents], scalar* const (&xOut)[maxComponents],
                               bool symmetric) {
    const LduMatrixView M = A.view();
    const label n = M.addr.nCells;
    constexpr label B = BlockContext::maxThreads;
    const int nc = C.n;
    const int* active = C.active;
    const scalar* b0 = C.b[0];
    const scalar* b1 = C.b[1];
    const scalar* b2 = C.b[2];
    const scalar* d0 = C.diag[0];
    const scalar* d1 = C.diag[1];
    const scalar* d2 = C.diag[2];
    const scalar* i0 = xIn[0];
    const scalar* i1 = xIn[1];
    const scalar* i2 = xIn[2];
    scalar* o0 = xOut[0];
    scalar* o1 = xOut[1];
    scalar* o2 = xOut[2];
    const label passes = symmetric ? 2 * nColors : nColors;
    parallel_blocks((n + B - 1) / B, VELA_LAMBDA(const BlockContext& ctx, label j) {
        const label lo = j * B, hi = lo + B < n ? lo + B : n;
        const scalar* in[maxComponents] = {i0, i1, i2};
        scalar* out[maxComponents] = {o0, o1, o2};
        const scalar* bb[maxComponents] = {b0, b1, b2};
        const scalar* dd[maxComponents] = {d0, d1, d2};
        ctx.forEach(hi - lo, [&](label i) {
            for (int d = 0; d < nc; ++d) out[d][lo + i] = in[d][lo + i];
        });
        for (label p = 0; p < passes; ++p) {
            const label k = p < nColors ? p : 2 * nColors - 1 - p;
            ctx.forEach(hi - lo, [&](label i) {
                const label c = lo + i;
                if (color[c] != k) return;
                scalar s[maxComponents] = {};
                for (label e = M.addr.rowOffsets[c]; e < M.addr.rowOffsets[c + 1]; ++e) {
                    const label col = M.addr.rowCols[e];
                    const scalar a = M.rowCoeff(e);
                    const bool local = col >= lo && col < hi;
                    for (int d = 0; d < nc; ++d) s[d] += a * (local ? out[d][col] : in[d][col]);
                }
                for (int d = 0; d < nc; ++d) {
                    if (active[d]) out[d][c] = (bb[d][c] - s[d]) / dd[d][c];
                }
            });
        }
    });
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
// result goes to *out without waiting for the host.
void residualMagsComponents(const LduMatrix& A, const Components& C, Mags* out) {
    updateHalos(A, C);
    const LduMatrixView M = A.view();
    parallel_sum_to_global<Mags>(
        M.addr.nCells,
        VELA_LAMBDA(label c) {
            scalar s[maxComponents];
            rowOffDiagProducts(M, C, c, s);
            Mags m;
            for (int d = 0; d < C.n; ++d) {
                if (C.active[d]) {
                    const scalar r = C.b[d][c] - C.diag[d][c] * C.x[d][c] - s[d];
                    m.v[d] = r < 0 ? -r : r;
                }
            }
            return m;
        },
        out);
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

void componentFinish(ComponentStatus* st, int nc, label nSweeps, const detail::Convergence& cv,
                     const LoopControl& ctl) {
    parallel_for(
        1, VELA_LAMBDA(label) {
            ComponentStatus& s = *st;
            bool more = false;
            for (int d = 0; d < nc; ++d) {
                if (!s.active[d]) continue;
                s.finalResidual[d] = s.sums.v[d] / s.normFactor[d];
                s.nIterations[d] += nSweeps;
                s.active[d] = cv.more(s.nIterations[d], s.finalResidual[d], s.initialResidual[d]) ? 1 : 0;
                more = more || s.active[d];
            }
            ctl.set(more);
        });
}

}  // namespace

// ---------------------------------------------------------------- PCG
PCG::PCG(SolverControls c) : LinearSolver(std::move(c)) {}
PCG::~PCG() = default;

SolverPerformance PCG::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    SolverPerformance perf;
    perf.solverName = controls_.preconditioner + "PCG";  // OpenFOAM prints e.g. DICPCG
    ensureSize(r_, n);
    ensureSize(w_, n);
    ensureSize(p_, n);
    Span<scalar> r = r_.span(), w = w_.span(), p = p_.span();

    A.Amul(w, cspan(x));
    const scalar nf = normFactor(A, cspan(x), b, cspan(w), p);
    {
        scalar* pr = r.data();
        const scalar* pb = b.data();
        const scalar* pw = w.data();
        perf.initialResidual = parallel_sum_global<scalar>(
                                   n,
                                   VELA_LAMBDA(label i) {
                                       const scalar ri = pb[i] - pw[i];
                                       pr[i] = ri;
                                       return ri < 0 ? -ri : ri;
                                   }) /
                               nf;
    }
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
    (void)A.addressing().coloring();  // lazily built: not while the loop is recorded
    dev_->loop.run(key, [&](const LoopControl& ctl) {
        precon_->precondition(w_.span(), r_.cspan());
        pcgDirection(n, pw, pr, pp, st);
        A.Amul(w_.span(), p_.cspan());
        pcgUpdate(n, px, pr, pw, pp, st);
        detail::finishIteration(st, cv, ctl);
    });
    const detail::LoopStatus s = detail::downloadStatus(dev_->status);
    perf.finalResidual = s.finalResidual;
    perf.nIterations = s.nIterations;
    perf.singular = s.singular != 0;
}

// ---------------------------------------------------------- PBiCGStab
PBiCGStab::PBiCGStab(SolverControls c) : LinearSolver(std::move(c)) {}

SolverPerformance PBiCGStab::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    const label n = A.nCells();
    SolverPerformance perf;
    perf.solverName = controls_.preconditioner + "PBiCGStab";
    for (Array<scalar>* a : {&r_, &r0_, &p_, &y_, &Ay_, &s_, &z_, &t_}) ensureSize(*a, n);
    Span<scalar> r = r_.span(), r0 = r0_.span(), p = p_.span(), y = y_.span(), Ay = Ay_.span(), s = s_.span(),
                 z = z_.span(), t = t_.span();

    A.Amul(y, cspan(x));
    const scalar nf = normFactor(A, cspan(x), b, cspan(y), p);
    {
        scalar* pr = r.data();
        const scalar* pb = b.data();
        const scalar* py = y.data();
        perf.initialResidual = parallel_sum_global<scalar>(
                                   n,
                                   VELA_LAMBDA(label i) {
                                       const scalar ri = pb[i] - py[i];
                                       pr[i] = ri;
                                       return ri < 0 ? -ri : ri;
                                   }) /
                               nf;
    }
    perf.finalResidual = perf.initialResidual;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (!precon_) precon_ = makePreconditioner(controls_, A);
        precon_->update(A);
        A.cacheRowValues();
        copy(r0, cspan(r));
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
                perf.nIterations + 1 >= controls_.minIter) {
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

    A.Amul(r, cspan(x));
    const scalar nf = normFactor(A, cspan(x), b, cspan(r), tmp);
    A.residual(r, cspan(x), b);
    scalar r0 = sumMag(cspan(r));
    globalSumInPlace(&r0);
    perf.initialResidual = r0 / nf;
    perf.finalResidual = perf.initialResidual;

    const std::string& sm = controls_.smoother;
    const bool jacobi = (sm == "Jacobi" || sm == "diagonal");
    const label nSweeps = controls_.nSweeps > 0 ? controls_.nSweeps : 1;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        if (!jacobi) {
            std::vector<SolverPerformance> perfs{perf};
            gsIterate(A, {A.diag()}, {x}, {b}, {nf}, perfs);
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
    for (int d = 0; d < nc; ++d) {
        SolverPerformance& perf = perfs[d];
        perf.solverName = "smoothSolver";
        copy(A.diag(), diags[d]);
        A.Amul(r, cspan(xs[d]));
        nf[d] = normFactor(A, cspan(xs[d]), bs[d], cspan(r), tmp);
        perf.initialResidual = residualSumMag(A, r, cspan(xs[d]), bs[d]) / nf[d];
        perf.finalResidual = perf.initialResidual;
    }
    gsIterate(A, diags, xs, bs, nf, perfs);
    for (SolverPerformance& perf : perfs) perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perfs;
}

// Gauss-Seidel iterations of up to three systems sharing A's off-diagonal
// coefficients, as one DeviceLoop: sweeps of the components still
// iterating, one reduction for their residuals and the convergence test on
// the device. perfs holds the initial residuals on entry.
void SmoothSolver::gsIterate(const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                             const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                             const std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs) {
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
    A.cacheRowValues();
    (void)A.addressing().coloring();  // lazily built: not while the loop is recorded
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
    std::vector<const void*> key{st,      &A.addressing(), M.diag,
                                 M.upper, M.lower,         reinterpret_cast<const void*>(std::size_t(nc))};
    for (int d = 0; d < nc; ++d) key.insert(key.end(), {C.x[d], C.b[d], C.diag[d]});
    const bool blockLocal = blockLocalSmoothing(A);
    scalar* xa[maxComponents] = {};
    scalar* xb[maxComponents] = {};
    if (blockLocal) {
        for (int d = 0; d < nc; ++d) {
            ensureSize(work_[d], A.nCells());
            xa[d] = xs[d].data();
            xb[d] = work_[d].data();
            key.push_back(xb[d]);
        }
    }
    const Coloring& col = A.addressing().coloring();
    dev_->loop.run(key, [&](const LoopControl& ctl) {
        if (blockLocal) {
            // Alternate between x and the work vectors; an odd number of
            // sweeps copies the result back.
            for (label k = 0; k < nSweeps; ++k) {
                if (k % 2 == 0) {
                    blockLocalSweepComponents(A, C, col.color.data(), col.nColors, xa, xb, symmetric);
                } else {
                    blockLocalSweepComponents(A, C, col.color.data(), col.nColors, xb, xa, symmetric);
                }
            }
            if (nSweeps % 2 == 1) {
                for (int d = 0; d < nc; ++d) copy(xs[d], cspan(work_[d].span()));
            }
        } else {
            for (label k = 0; k < nSweeps; ++k) {
                gaussSeidelSweepComponents(A, C, true);
                if (symmetric) gaussSeidelSweepComponents(A, C, false);
            }
        }
        residualMagsComponents(A, C, &st->sums);
        componentFinish(st, nc, nSweeps, cv, ctl);
    });
    ComponentStatus s;
    mem::copyBackendToHost(&s, dev_->raw.data(), sizeof(ComponentStatus));
    for (int d = 0; d < nc; ++d) {
        perfs[d].finalResidual = s.finalResidual[d];
        perfs[d].nIterations = s.nIterations[d];
        perfs[d].converged = perfs[d].checkConvergence(controls_.tolerance, controls_.relTol);
    }
}

}  // namespace vela::linalg
