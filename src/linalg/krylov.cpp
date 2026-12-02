// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/krylov.hpp"

#include <cmath>

#include "detail.hpp"
#include "vela/core/exec.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

using detail::cspan;
using detail::ensureSize;

namespace {

// x += a*p; r -= a*q; returns sum|r|. One fused kernel + reduction.
scalar updateAndResidual(Span<scalar> x, Span<scalar> r, scalar a, Span<const scalar> p, Span<const scalar> q) {
    scalar* px = x.data();
    scalar* pr = r.data();
    const scalar* pp = p.data();
    const scalar* pq = q.data();
    return parallel_sum<scalar>(
        x.size(), VELA_LAMBDA(label i) {
            px[i] += a * pp[i];
            const scalar ri = pr[i] - a * pq[i];
            pr[i] = ri;
            return ri < 0 ? -ri : ri;
        });
}

}  // namespace

// ---------------------------------------------------------------- PCG
PCG::PCG(SolverControls c) : LinearSolver(std::move(c)) {}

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
        perf.initialResidual = parallel_sum<scalar>(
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
        scalar wArA = 0;
        do {
            const scalar wArAold = wArA;
            precon_->precondition(w, cspan(r));
            wArA = dot(cspan(w), cspan(r));
            if (perf.nIterations == 0) {
                copy(p, cspan(w));
            } else {
                xpby(p, cspan(w), wArA / wArAold);
            }
            A.Amul(w, cspan(p));
            const scalar wApA = dot(cspan(w), cspan(p));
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
        perf.initialResidual = parallel_sum<scalar>(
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
        copy(r0, cspan(r));
        scalar rA0rAold = 0, alpha = 0, omega = 0;
        do {
            const scalar rA0rA = dot(cspan(r0), cspan(r));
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
            const scalar rA0AyA = dot(cspan(r0), cspan(Ay));
            alpha = rA0rA / rA0AyA;

            // s = r - alpha*Ay, with fused residual of s
            scalar sRes;
            {
                scalar* ps = s.data();
                const scalar* pr = r.data();
                const scalar* pAy = Ay.data();
                const scalar al = alpha;
                sRes = parallel_sum<scalar>(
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
            const scalar tAtA = dot(cspan(t), cspan(t));
            omega = dot(cspan(t), cspan(s)) / (tAtA + detail::vSmall);

            {
                scalar* px = x.data();
                scalar* pr = r.data();
                const scalar* py = y.data();
                const scalar* pz = z.data();
                const scalar* ps = s.data();
                const scalar* pt = t.data();
                const scalar al = alpha, om = omega;
                perf.finalResidual = parallel_sum<scalar>(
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
    perf.initialResidual = sumMag(cspan(r)) / nf;
    perf.finalResidual = perf.initialResidual;

    const std::string& sm = controls_.smoother;
    const bool jacobi = (sm == "Jacobi" || sm == "diagonal");
    const bool symmetric = (sm == "symGaussSeidel" || sm == "DIC" || sm == "DICGaussSeidel");
    const label nSweeps = controls_.nSweeps > 0 ? controls_.nSweeps : 1;

    if (controls_.minIter > 0 || !perf.checkConvergence(controls_.tolerance, controls_.relTol)) {
        do {
            for (label k = 0; k < nSweeps; ++k) {
                if (jacobi) {
                    jacobiSweep(A, x, b, scalar(2) / 3, tmp);
                } else {
                    gaussSeidelSweep(A, x, b, true);
                    if (symmetric) gaussSeidelSweep(A, x, b, false);
                }
            }
            A.residual(r, cspan(x), b);
            perf.finalResidual = sumMag(cspan(r)) / nf;
            perf.nIterations += nSweeps;
        } while (
            (perf.nIterations < controls_.maxIter && !perf.checkConvergence(controls_.tolerance, controls_.relTol)) ||
            perf.nIterations < controls_.minIter);
    }
    perf.converged = perf.checkConvergence(controls_.tolerance, controls_.relTol);
    return perf;
}

}  // namespace vela::linalg
