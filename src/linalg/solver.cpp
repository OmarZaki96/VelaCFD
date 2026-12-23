// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/solver.hpp"

#include <cstdio>
#include <stdexcept>

#include "detail.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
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
    scalar sx[2] = {sum(x), scalar(n)};
    const scalar xRef = sx[0] / (sx[1] > 0 ? sx[1] : scalar(1));
    A.sumA(tmp);
    const LduMatrixView M = A.view();
    const scalar* px = x.data();
    const scalar* pAx = Ax.data();
    const scalar* pb = b.data();
    const scalar* ps = tmp.data();
    scalar* pr = r.data();
    const scalar* sh = A.normShift();
    const Word<int> row{rowForm ? 1 : 0};
    // normFactor's terms and |r| summed together, each in the order of its
    // own reduction.
    const SumsMaxes<2> t = parallel_sum<SumsMaxes<2>>(
        n, VELA_LAMBDA(label i) {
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
        });
    sumMagR = t.v[1];
    return t.v[0] + detail::normSmall;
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
        if (const label bs = blockDICSize(); bs > 0) return std::make_unique<BlockColoredDILUPreconditioner>(bs);
#if !defined(VELA_ENABLE_CUDA)
        if (naturalDICRequested()) return std::make_unique<NaturalDILUPreconditioner>();
#endif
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
    if (s == "PBiCCCG") return std::make_unique<PBiCCCG>(c);
    if (s == "GAMG") {
        if (c.krylovAcceleration) return std::make_unique<GAMGKrylovSolver>(c);
        return std::make_unique<GAMGSolver>(c);
    }
    throw std::invalid_argument("Unknown linear solver: " + s);
}
}  // namespace

SolverControls autoSelectedControls(const SolverControls& c, label nGlobal, bool symmetric, std::string* changed) {
    SolverControls f = c;
    f.autoKrylovMinCells = f.autoWeightsMinCells = 0;
    std::string what;
    if (!symmetric || c.solver != "GAMG") return f;
    if (c.autoKrylovMinCells > 0 && nGlobal >= c.autoKrylovMinCells && c.relTol <= kAutoKrylovMaxRelTol) {
        f.krylovAcceleration = true;
        if (c.autoKrylovOneVcycle) f.nVcycles = 1;
        f.krylovSingleSweeps = c.autoKrylovSingleSweeps;
        what = "krylovAcceleration";
    }
    if (c.autoWeightsMinCells > 0 && nGlobal >= c.autoWeightsMinCells) {
        f.faceAreaWeights = "magnitude";
        what += std::string(what.empty() ? "" : " and ") + "faceAreaWeights magnitude";
    }
    if (changed) *changed = what;
    return f;
}

namespace {
// solverSelection auto: picks the solver once per addressing from the global
// size of the system (the same decision on every process).
class AutoSelectSolver final : public LinearSolver {
public:
    explicit AutoSelectSolver(SolverControls c) : LinearSolver(std::move(c)) {}
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override {
        return pick(A).solve(A, x, b);
    }
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override {
        return pick(A).solveComponents(A, diags, xs, bs);
    }

private:
    LinearSolver& pick(const LduMatrix& A) {
        if (current_ && decidedFor_ == &A.addressing() && decidedId_ == A.addressing().id() &&
            decidedAsym_ == A.asymmetric())
            return *current_;
        decidedFor_ = &A.addressing();
        decidedId_ = A.addressing().id();
        decidedAsym_ = A.asymmetric();
        scalar total = static_cast<scalar>(A.nCells());
        if (dist::active() && dist::sumHook()) dist::sumHook()(&total, 1);
        std::string changed;
        const SolverControls f = autoSelectedControls(controls_, static_cast<label>(total), !A.asymmetric(), &changed);
        const int key = (f.krylovAcceleration ? 1 : 0) + (f.faceAreaWeights == "magnitude" ? 2 : 0);
        if (!solvers_[key]) solvers_[key] = makeSolver(f);
        if (!changed.empty()) {
            io::notices().approximated(controls_.autoNoticeFile, controls_.autoNoticeKey,
                                       "solverSelection auto: " + changed + " on this " +
                                           std::to_string(static_cast<long long>(total)) +
                                           "-cell system (same tolerances, different iteration path than OpenFOAM)");
        }
        current_ = solvers_[key].get();
        return *current_;
    }
    std::unique_ptr<LinearSolver> solvers_[4];
    LinearSolver* current_ = nullptr;
    const LduAddressing* decidedFor_ = nullptr;
    std::uint64_t decidedId_ = 0;
    bool decidedAsym_ = false;
};
}  // namespace

std::unique_ptr<LinearSolver> makeSolver(const SolverControls& c) {
    if (c.autoKrylovMinCells > 0 || c.autoWeightsMinCells > 0) return std::make_unique<AutoSelectSolver>(c);
    // Decomposed runs: small systems are gathered and solved as in a serial
    // run on every process (vela/linalg/gathered.hpp).
    if (dist::active() && dist::gatherHook() && gatherSolveCells() > 0)
        return std::make_unique<GatheredSolver>(c, makeOneSolver(c), makeOneSolver(c));
    return makeOneSolver(c);
}

}  // namespace vela::linalg
