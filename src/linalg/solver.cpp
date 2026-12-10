// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/solver.hpp"

#include <cstdio>
#include <stdexcept>

#include "detail.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"
#include "vela/linalg/gamg.hpp"
#include "vela/linalg/gathered.hpp"
#include "vela/linalg/krylov.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::linalg {

std::string SolverPerformance::str(int precision) const {
    char buf[320];
    std::snprintf(buf, sizeof(buf),
                  "%s:  Solving for %s, Initial residual = %.*g, Final residual = %.*g, "
                  "No Iterations %d",
                  solverName.c_str(), fieldName.empty() ? "x" : fieldName.c_str(), precision,
                  static_cast<double>(initialResidual), precision, static_cast<double>(finalResidual),
                  static_cast<int>(nIterations));
    return buf;
}

scalar normFactor(const LduMatrix& A, Span<const scalar> x, Span<const scalar> b, Span<const scalar> Ax,
                  Span<scalar> tmp) {
    const label n = A.nCells();
    // Over all processes of a decomposed run: the average of x and the sum.
    scalar sx[2] = {sum(x), scalar(n)};
    if (dist::active()) dist::sumHook()(sx, 2);
    const scalar xRef = sx[0] / (sx[1] > 0 ? sx[1] : scalar(1));
    A.sumA(tmp);
    const scalar* pAx = Ax.data();
    const scalar* pb = b.data();
    const scalar* ps = tmp.data();
    const scalar* sh = A.normShift();
    const scalar s = parallel_sum_global<scalar>(
        n, VELA_LAMBDA(label i) {
            const scalar ref = xRef * ps[i];
            const scalar d = sh ? sh[i] : scalar(0);
            const scalar a = (pAx[i] + d) - ref;
            const scalar c = (pb[i] + d) - ref;
            return (a < 0 ? -a : a) + (c < 0 ? -c : c);
        });
    return s + detail::normSmall;
}

namespace {
// normFactorResidual's device sums: of x, then of the normalisation terms
// and |r|.
struct NormSums {
    scalar sx;
    SumsMaxes<2> t;
};
}  // namespace

scalar normFactorResidual(const LduMatrix& A, Span<const scalar> x, Span<const scalar> b, Span<const scalar> Ax,
                          Span<scalar> tmp, Span<scalar> r, bool rowForm, scalar& sumMagR) {
    const label n = A.nCells();
    if (dist::active() || A.addressing().nHalo() > 0) {
        // Separate steps (the residual overlaps the halo exchange).
        const scalar nf = normFactor(A, x, b, Ax, tmp);
        if (rowForm) {
            A.residual(r, x, b);
            sumMagR = sumMag(detail::cspan(r));
            globalSumInPlace(&sumMagR);
            return nf;
        }
        scalar* pr = r.data();
        const scalar* pb = b.data();
        const scalar* pAx = Ax.data();
        sumMagR = parallel_sum_global<scalar>(
            n, VELA_LAMBDA(label i) {
                const scalar ri = pb[i] - pAx[i];
                pr[i] = ri;
                return ri < 0 ? -ri : ri;
            });
        return nf;
    }
    // The sum of x stays on the device (its average is taken there with
    // the same division), so the host waits once, for the result.
    Array<scalar> dev((sizeof(NormSums) + sizeof(scalar) - 1) / sizeof(scalar));
    NormSums* ds = reinterpret_cast<NormSums*>(dev.data());
    const scalar* px = x.data();
    if (n <= 0) {
        sumMagR = 0;
        return detail::normSmall;
    }
    parallel_sum_to<scalar>(x.size(), VELA_LAMBDA(label i) { return px[i]; }, &ds->sx);
    A.sumA(tmp);
    const LduMatrixView M = A.view();
    const scalar* pAx = Ax.data();
    const scalar* pb = b.data();
    const scalar* ps = tmp.data();
    scalar* pr = r.data();
    const scalar* sh = A.normShift();
    const Word<int> row{rowForm ? 1 : 0};
    const scalar nn = n > 0 ? scalar(n) : scalar(1);
    // normFactor's terms and |r| summed together, each in the order of its
    // own reduction.
    parallel_sum_to<SumsMaxes<2>>(
        n,
        VELA_LAMBDA(label i) {
            const scalar xRef = ds->sx / nn;
            const scalar ref = xRef * ps[i];
            const scalar d = sh ? sh[i] : scalar(0);
            const scalar a = (pAx[i] + d) - ref;
            const scalar c = (pb[i] + d) - ref;
            const scalar ri = row.v ? pb[i] - M.diag[i] * px[i] - M.rowOffDiagProduct(i, px) : pb[i] - pAx[i];
            pr[i] = ri;
            SumsMaxes<2> e;
            e.v[0] = (a < 0 ? -a : a) + (c < 0 ? -c : c);
            e.v[1] = ri < 0 ? -ri : ri;
            return e;
        },
        &ds->t);
    NormSums h;
    mem::copyBackendToHost(&h, ds, sizeof(NormSums));
    sumMagR = h.t.v[1];
    return h.t.v[0] + detail::normSmall;
}

std::vector<SolverPerformance> LinearSolver::solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                             const std::vector<Span<scalar>>& xs,
                                                             const std::vector<Span<const scalar>>& bs) {
    std::vector<SolverPerformance> perfs;
    for (std::size_t d = 0; d < xs.size(); ++d) {
        copy(A.diag(), diags[d]);
        perfs.push_back(solve(A, xs[d], bs[d]));
    }
    return perfs;
}

std::unique_ptr<Preconditioner> makePreconditioner(const SolverControls& c, const LduMatrix& A) {
    const std::string& p = c.preconditioner;
    if (p == "none") return std::make_unique<NoPreconditioner>();
    if (p == "diagonal" || p == "Jacobi") return std::make_unique<DiagonalPreconditioner>();
    if (p == "DIC" || p == "DILU" || p == "FDIC") {
        return std::make_unique<MulticolorDILUPreconditioner>();
    }
    if (p == "GAMG") return std::make_unique<GAMGPreconditioner>(c);
    (void)A;
    throw std::invalid_argument("Unknown preconditioner: " + p);
}

namespace {
std::unique_ptr<LinearSolver> makeOneSolver(const SolverControls& c) {
    const std::string& s = c.solver;
    if (s == "PCG" || s == "PPCG" || s == "PPCR") return std::make_unique<PCG>(c);
    if (s == "PBiCGStab" || s == "PBiCG") return std::make_unique<PBiCGStab>(c);
    if (s == "smoothSolver") return std::make_unique<SmoothSolver>(c);
    if (s == "GAMG") {
        if (c.krylovAcceleration) return std::make_unique<GAMGKrylovSolver>(c);
        return std::make_unique<GAMGSolver>(c);
    }
    throw std::invalid_argument("Unknown linear solver: " + s);
}
}  // namespace

std::unique_ptr<LinearSolver> makeSolver(const SolverControls& c) {
    // Decomposed runs: small systems are gathered and solved as in a serial
    // run on every process (vela/linalg/gathered.hpp).
    if (dist::active() && dist::gatherHook() && gatherSolveCells() > 0)
        return std::make_unique<GatheredSolver>(c, makeOneSolver(c), makeOneSolver(c));
    return makeOneSolver(c);
}

}  // namespace vela::linalg
