// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/solver.hpp"

#include <cstdio>
#include <stdexcept>

#include "detail.hpp"
#include "vela/core/exec.hpp"
#include "vela/linalg/gamg.hpp"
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
    const scalar s = parallel_sum_global<scalar>(
        n, VELA_LAMBDA(label i) {
            const scalar ref = xRef * ps[i];
            const scalar a = pAx[i] - ref;
            const scalar c = pb[i] - ref;
            return (a < 0 ? -a : a) + (c < 0 ? -c : c);
        });
    return s + detail::normSmall;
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

std::unique_ptr<LinearSolver> makeSolver(const SolverControls& c) {
    const std::string& s = c.solver;
    if (s == "PCG" || s == "PPCG" || s == "PPCR") return std::make_unique<PCG>(c);
    if (s == "PBiCGStab" || s == "PBiCG") return std::make_unique<PBiCGStab>(c);
    if (s == "smoothSolver") return std::make_unique<SmoothSolver>(c);
    if (s == "GAMG") return std::make_unique<GAMGSolver>(c);
    throw std::invalid_argument("Unknown linear solver: " + s);
}

}  // namespace vela::linalg
