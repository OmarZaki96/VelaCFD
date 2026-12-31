// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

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
    // A residual that is not a number: the solution has diverged. OpenFOAM
    // stops at the first such operation (floating point exception); going on
    // would write NaN fields.
    // FOAM_SIGFPE=false turns OpenFOAM's trap off, and this stop with it.
    if (trapsFloatingPoint() &&
        (!std::isfinite(static_cast<double>(initialResidual)) || !std::isfinite(static_cast<double>(finalResidual))))
        throw std::runtime_error("solution diverged: the " + solverName + " solve of " +
                                 (fieldName.empty() ? std::string("x") : fieldName) +
                                 " has a residual that is not a finite number. OpenFOAM stops here with a "
                                 "floating point exception. Check the set-up (initial and boundary values, "
                                 "the thermophysical pressure level) or reduce the time step.");
    char buf[320];
    std::snprintf(buf, sizeof(buf),
                  "%s:  Solving for %s, Initial residual = %.*g, Final residual = %.*g, "
                  "No Iterations %d",
                  solverName.c_str(), fieldName.empty() ? "x" : fieldName.c_str(), precision,
                  static_cast<double>(initialResidual), precision, static_cast<double>(finalResidual),
                  static_cast<int>(nIterations));
    return buf;
}

bool trapsFloatingPoint() {
    static const bool trap = [] {
        const char* e = std::getenv("FOAM_SIGFPE");
        const std::string v = e ? e : "";
        return !(v == "false" || v == "off" || v == "no" || v == "0" || v == "n" || v == "f");
    }();
    return trap;
}

void SolverPerformance::requireFinite() const {
    const auto finite = [](scalar v) { return v - v == 0; };
    if (finite(initialResidual) && finite(finalResidual)) return;
    if (!trapsFloatingPoint()) return;
    throw std::runtime_error("floating point exception: the solution of " + (fieldName.empty() ? "x" : fieldName) +
                             " is not finite (NaN or infinity; " + str() +
                             "): the run has diverged. FOAM_SIGFPE=false goes on regardless, as in OpenFOAM");
}

scalar normFactor(const LduMatrix& A, Span<const scalar> x, Span<const scalar> b, Span<const scalar> Ax,
                  Span<scalar> tmp) {
    if (A.noNorm()) return 1;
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
    return A.noNorm() ? scalar(1) : t.v[0] + detail::normSmall;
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
        if (naturalDICRequested(A.nCells())) return std::make_unique<NaturalDILUPreconditioner>();
#endif
        return std::make_unique<MulticolorDILUPreconditioner>();
    }
    if (p == "sequentialDIC" || p == "sequentialDILU")
        return std::make_unique<SequentialDILUPreconditioner>(p == "sequentialDIC");
    if (p == "GAMG") return std::make_unique<GAMGPreconditioner>(c);
    (void)A;
    const std::string near = io::closestNames(p, {"none", "diagonal", "DIC", "DILU", "FDIC", "GAMG"});
    throw std::invalid_argument((c.noticeFile.empty() ? std::string() : c.noticeFile + ": " + c.noticeKey + ": ") +
                                "unknown preconditioner '" + p + "'" +
                                (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                                "; the preconditioners are none, diagonal, DIC, DILU, FDIC and GAMG");
}

namespace {
std::unique_ptr<LinearSolver> makeOneSolver(const SolverControls& c) {
    const std::string& s = c.solver;
    if (s == "PCG" || s == "PPCG" || s == "PPCR") return std::make_unique<PCG>(c);
    if (s == "PBiCGStab") return std::make_unique<PBiCGStab>(c);
    if (s == "PBiCG") return std::make_unique<PBiCG>(c);
    if (s == "smoothSolver") return std::make_unique<SmoothSolver>(c);
    if (s == "PBiCCCG") return std::make_unique<PBiCCCG>(c);
    if (s == "GAMG") {
        if (c.krylovAcceleration) return std::make_unique<GAMGKrylovSolver>(c);
        return std::make_unique<GAMGSolver>(c);
    }
    const std::string near = io::closestNames(s, {"PCG", "PBiCGStab", "PBiCG", "smoothSolver", "GAMG", "PPCG", "PPCR"});
    throw std::invalid_argument((c.noticeFile.empty() ? std::string() : c.noticeFile + ": " + c.noticeKey + ": ") +
                                "unknown linear solver '" + s + "'" +
                                (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                                "; the solvers are PCG, PBiCGStab, PBiCG, smoothSolver and GAMG");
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

namespace {

bool factorisationPreconditioner(const std::string& p) { return p == "DIC" || p == "DILU" || p == "FDIC"; }

// The DIC/DILU fallback (SolverControls::sequentialFallback): VelaCFD's
// DIC and DILU are multicolour, weaker than OpenFOAM's natural-order
// factorisations, and on extreme meshes (thin sheared cells with a large
// conductivity: the ice of windshieldDefrost) they can stall where
// OpenFOAM's converge; GAMG does not rescue those either. A solve that
// converges gives the same iterations and answer as before; one that stops
// at maxIter is solved again from the same initial guess by the same
// Krylov solver with OpenFOAM's sequential factorisation and the same
// controls (what OpenFOAM itself does, so a deliberately low maxIter still
// stops there), with one notice per entry. The cost when nothing stalls is
// one copy of the initial guess per solve. The sequential sweeps run on
// one thread (slow on GPUs, but only for these solves).
class SequentialFallbackSolver final : public LinearSolver {
public:
    SequentialFallbackSolver(SolverControls c, std::unique_ptr<LinearSolver> primary)
        : LinearSolver(std::move(c)), primary_(std::move(primary)) {}
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override {
        Array<scalar>& x0 = guess(0, x.size());
        copy(x0.span(), Span<const scalar>(x.data(), x.size()));
        const SolverPerformance perf = primary_->solve(A, x, b);
        if (!stalled(perf)) return perf;
        copy(x, x0.cspan());
        return retry(A, x, b, perf);
    }
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override {
        for (std::size_t d = 0; d < xs.size(); ++d)
            copy(guess(d, xs[d].size()).span(), Span<const scalar>(xs[d].data(), xs[d].size()));
        std::vector<SolverPerformance> perfs = primary_->solveComponents(A, diags, xs, bs);
        for (std::size_t d = 0; d < perfs.size(); ++d) {
            if (!stalled(perfs[d])) continue;
            copy(A.diag(), diags[d]);
            copy(xs[d], guesses_[d].cspan());
            perfs[d] = retry(A, xs[d], bs[d], perfs[d]);
        }
        return perfs;
    }

private:
    Array<scalar>& guess(std::size_t d, std::size_t n) {
        if (guesses_.size() <= d) guesses_.resize(d + 1);
        if (guesses_[d].size() != static_cast<label>(n)) guesses_[d] = Array<scalar>(static_cast<label>(n));
        return guesses_[d];
    }
    bool stalled(const SolverPerformance& p) const {
        const bool atMax = !p.converged && !p.singular && controls_.maxIter > 0 && p.nIterations >= controls_.maxIter;
        // GAMG only when the cycle diverged: a fixed cycle count (tolerance 0,
        // maxIter n) is a deliberate setting and stays GAMG.
        if (controls_.solver == "GAMG") return atMax && !(p.finalResidual <= p.initialResidual);
        return atMax;
    }
    SolverPerformance retry(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, const SolverPerformance& first) {
        // GAMG: VelaCFD smooths with multicolour Gauss-Seidel where OpenFOAM
        // runs a DILU/DIC smoother, and on strongly asymmetric matrices
        // (transonic p of OpenFOAM 14 squareBend) the cycle can diverge
        // where OpenFOAM's converges: a solve that ends at maxIter with a
        // residual above its initial one is repeated by the Krylov solver
        // OpenFOAM pairs with the matrix, with the sequential factorisation.
        const bool gamg = controls_.solver == "GAMG";
        const std::string pre = gamg ? (A.asymmetric() ? "DILU" : "DIC")
                                : factorisationPreconditioner(controls_.preconditioner)
                                    ? controls_.preconditioner
                                    : controls_.smallMeshPreconditioner;
        if (gamg && sequential_ && sequentialAsym_ != A.asymmetric()) sequential_.reset();
        if (!sequential_) {
            SolverControls g = controls_;
            if (gamg) g.solver = A.asymmetric() ? "PBiCGStab" : "PCG";
            sequentialAsym_ = A.asymmetric();
            g.preconditioner = pre == "DILU" ? "sequentialDILU" : "sequentialDIC";
            g.smallMeshPreconditioner.clear();
            g.gamgMinCells = 0;
            g.autoPcgGamg = false;
            g.sequentialFallback = false;
            sequential_ = makeSolver(g);
        }
        SolverPerformance out = sequential_->solve(A, x, b);
        io::notices().approximated(
            controls_.noticeFile, controls_.noticeKey.empty() ? "solver" : controls_.noticeKey + "/solver",
            gamg
                ? first.solverName + " diverged in " + std::to_string(static_cast<long long>(controls_.maxIter)) +
                      " cycles (VelaCFD's GAMG smooths with multicolour Gauss-Seidel, weaker than "
                      "OpenFOAM's " +
                      controls_.smoother + " smoother): such solves are repeated with " +
                      (A.asymmetric() ? "PBiCGStab" : "PCG") + " and OpenFOAM's sequential " + pre +
                      " (one thread; VELA_DIC_SEQUENTIAL_FALLBACK=0: never)"
                : first.solverName + " stopped at maxIter " +
                      std::to_string(static_cast<long long>(controls_.maxIter)) + " without converging (VelaCFD's " +
                      pre +
                      " is multicolour, weaker than OpenFOAM's): such solves are repeated with OpenFOAM's sequential " +
                      pre + " (one thread; VELA_DIC_SEQUENTIAL_FALLBACK=0: never)");
        out.solverName = first.solverName;
        return out;
    }
    std::unique_ptr<LinearSolver> primary_, sequential_;
    bool sequentialAsym_ = false;
    std::vector<Array<scalar>> guesses_;
};

bool wantsSequentialFallback(const SolverControls& c) {
    if (!c.sequentialFallback || c.coupled || c.maxIter <= 0) return false;
    if (const char* e = std::getenv("VELA_DIC_SEQUENTIAL_FALLBACK"); e && std::string(e) == "0") return false;
#if !defined(VELA_ENABLE_CUDA)
    // Natural-order factorisation for every size (VELA_NATURAL_DIC=1): a
    // retry would repeat the same solve.
    if (naturalDICForced()) return false;
#endif
    const bool krylov =
        c.solver == "PCG" || c.solver == "PPCG" || c.solver == "PPCR" || c.solver == "PBiCGStab" || c.solver == "PBiCG";
    if (c.solver == "GAMG")
        return c.smoother == "DILU" || c.smoother == "DIC" || c.smoother == "DICGaussSeidel" ||
               c.smoother == "GaussSeidel" || c.smoother == "symGaussSeidel";
    return krylov &&
           (factorisationPreconditioner(c.preconditioner) || factorisationPreconditioner(c.smallMeshPreconditioner));
}

std::unique_ptr<LinearSolver> makeUnwrappedSolver(const SolverControls& c) {
    if (c.autoKrylovMinCells > 0 || c.autoWeightsMinCells > 0) return std::make_unique<AutoSelectSolver>(c);
    // Decomposed runs: small systems are gathered and solved as in a serial
    // run on every process (vela/linalg/gathered.hpp).
    if (dist::active() && dist::gatherHook() && gatherSolveCells() > 0)
        return std::make_unique<GatheredSolver>(c, makeOneSolver(c), makeOneSolver(c));
    return makeOneSolver(c);
}

}  // namespace

void checkMatrixKind(const SolverControls& c, bool asymmetric, const std::string& field) {
    const char* kind = asymmetric ? "asymmetric" : "symmetric";
    auto fail = [&](const std::string& what, const std::string& name, const std::vector<std::string>& valid) {
        std::string list;
        for (const auto& v : valid) list += (list.empty() ? "" : " ") + v;
        throw std::runtime_error("system/fvSolution: solvers/" + field + ": Unknown " + kind + " matrix " + what +
                                 " type " + name + " (the " + field + " equation's matrix is " + kind +
                                 "; OpenFOAM stops here). Valid " + kind + " matrix " + what + " types: " + list);
    };
    const std::vector<std::string> symSolvers = {"GAMG", "PBiCGStab", "PCG", "smoothSolver"};
    const std::vector<std::string> asymSolvers = {"GAMG", "PBiCG", "PBiCGStab", "smoothSolver"};
    const std::vector<std::string> symPrec = {"DIC", "FDIC", "GAMG", "diagonal", "none"};
    const std::vector<std::string> asymPrec = {"DILU", "GAMG", "diagonal", "none"};
    const std::vector<std::string> symSmooth = {"DIC", "DICGaussSeidel", "FDIC", "GaussSeidel", "nonBlockingGaussSeidel",
                                                "symGaussSeidel"};
    const std::vector<std::string> asymSmooth = {"DILU", "DILUGaussSeidel", "GaussSeidel", "nonBlockingGaussSeidel",
                                                 "symGaussSeidel"};
    auto in = [](const std::string& x, const std::vector<std::string>& v) {
        return std::find(v.begin(), v.end(), x) != v.end();
    };
    // Only the names OpenFOAM registers for one kind and not the other.
    auto wrongKind = [&](const std::string& x, const std::vector<std::string>& ok, const std::vector<std::string>& other) {
        return !in(x, ok) && in(x, other);
    };
    const std::string& sol = c.dictSolver.empty() ? c.solver : c.dictSolver;
    const auto& okS = asymmetric ? asymSolvers : symSolvers;
    const auto& otherS = asymmetric ? symSolvers : asymSolvers;
    if (wrongKind(sol, okS, otherS)) fail("solver", sol, okS);
    const std::string& prec = c.dictPreconditioner.empty() ? c.preconditioner : c.dictPreconditioner;
    const std::string& smoo = c.dictSmoother.empty() ? c.smoother : c.dictSmoother;
    const auto& okSm = asymmetric ? asymSmooth : symSmooth;
    const auto& otherSm = asymmetric ? symSmooth : asymSmooth;
    const bool krylov = sol == "PCG" || sol == "PBiCG" || sol == "PBiCGStab";
    if (krylov) {
        const auto& okP = asymmetric ? asymPrec : symPrec;
        const auto& otherP = asymmetric ? symPrec : asymPrec;
        if (wrongKind(prec, okP, otherP)) fail("preconditioner", prec, okP);
        if (prec == "GAMG" && wrongKind(smoo, okSm, otherSm)) fail("smoother", smoo, okSm);
    } else if (sol == "GAMG" || sol == "smoothSolver") {
        if (wrongKind(smoo, okSm, otherSm)) fail("smoother", smoo, okSm);
    }
}

std::unique_ptr<LinearSolver> makeSolver(const SolverControls& c) {
    if (wantsSequentialFallback(c)) return std::make_unique<SequentialFallbackSolver>(c, makeUnwrappedSolver(c));
    return makeUnwrappedSolver(c);
}

}  // namespace vela::linalg
