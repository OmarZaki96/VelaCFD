// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"
#include "vela/linalg/ldu_matrix.hpp"

namespace vela::linalg {

// Mirrors the per-field entries of OpenFOAM system/fvSolution.
struct SolverControls {
    std::string solver = "PCG";            // PCG | PBiCGStab | GAMG | smoothSolver | AmgX
    std::string dictSolver;                // the fvSolution `solver` entry, before any substitution
    std::string dictPreconditioner;        // the fvSolution `preconditioner`, before any substitution
    std::string dictSmoother;              // the fvSolution `smoother` (GAMG/smoothSolver), before any substitution
    std::string preconditioner = "DIC";    // none | diagonal | DIC | DILU | GAMG
    // v2412 distributedDIC/distributedDILU, run as DIC/DILU: the name the
    // solver log prints while that preconditioner is the one in use.
    std::string distributedPreconditioner;
    std::string printedPreconditioner() const {
        return !distributedPreconditioner.empty() && distributedPreconditioner == "distributed" + preconditioner
                   ? distributedPreconditioner
                   : preconditioner;
    }
    std::string smoother = "GaussSeidel";  // mapped to GPU-parallel smoothers
    scalar tolerance = 1e-6;
    scalar relTol = 0;
    label maxIter = 1000;
    label minIter = 0;
    label nSweeps = 1;  // smoothSolver
    // "type coupled" (OpenFOAM fvMatrix::solveCoupled): the components of a
    // vector equation solved as one system (solver PBiCCCG), with a
    // tolerance and relTol per component.
    bool coupled = false;
    bool noNorm = false;  // v2412 `norm none`: residuals are not normalised
    // PBiCGStab's half-step exit counts the iteration being tested against
    // minIter (OpenFOAM Foundation: ++nIterations >= minIter); OpenFOAM.com
    // tests the count before it (nIterations >= minIter), so with minIter 1
    // the first iteration always takes the full step.
    bool halfStepCountsIteration = true;
    // VelaCFD internal: solve with makeSequentialSolver (OpenFOAM's serial
    // PCG in face order) where the caller must follow OpenFOAM's iterates.
    bool sequential = false;
    scalar cmptTolerance[3] = {1e-6, 1e-6, 1e-6};
    scalar cmptRelTol[3] = {0, 0, 0};

    // GAMG options (OpenFOAM names)
    label nCellsInCoarsestLevel = 10;
    label nPreSweeps = 0;
    label nPostSweeps = 2;
    label nFinestSweeps = 2;
    // Coarse level k (1 = first coarse level) runs
    // min(nPostSweeps + postSweepsLevelMultiplier * (k - 1), maxPostSweeps)
    // sweeps, and likewise for pre-sweeps when nPreSweeps > 0. A multiplier
    // of -1 (not set) means OpenFOAM's default of 1 on the levels where a
    // sweep is one kernel (fused levels, and all coarse levels with
    // block-local smoothing, the default); a value set in fvSolution applies
    // to every level.
    label preSweepsLevelMultiplier = -1;
    label maxPreSweeps = 4;
    label postSweepsLevelMultiplier = -1;
    label maxPostSweeps = 4;
    bool scaleCorrection = true;
    bool directSolveCoarsest = true;
    label maxLevels = 50;
    // faceAreaPair: pair across the largest faces (mesh face areas);
    // algebraicPair: pair across the largest matrix coefficients.
    std::string agglomerator = "faceAreaPair";
    // VelaCFD extension: faceAreaPair face weights, "directional"
    // (OpenFOAM's |Sf/sqrt|Sf| * (1, 1.01, 1.02)|) or "magnitude" (|Sf|).
    std::string faceAreaWeights = "directional";
    // VelaCFD extension: run GAMG V-cycles in single precision (the outer
    // iteration, residuals and convergence test stay in double).
    bool mixedPrecision = false;
    // GAMG as a preconditioner: V-cycles per application (OpenFOAM default 2).
    label nVcycles = 2;
    // VelaCFD extension (opt-in): run "solver GAMG" on symmetric matrices as
    // PCG preconditioned by GAMG. Fewer V-cycles per solve; the answer meets
    // the same tolerances but differs from OpenFOAM's iteration path.
    // nVcycles defaults to 1 in this mode.
    bool krylovAcceleration = false;
    // In that mode the GAMG preconditioner sweeps once before and once after
    // the coarse correction on every level, unless the entry sets
    // nFinestSweeps, nPostSweeps or maxPostSweeps (cheaper cycles more than
    // pay for the extra PCG iterations).
    bool krylovSingleSweeps = false;
    // VELA_PCG_GAMG: PCG systems with fewer than gamgMinCells cells (over all
    // processes) use smallMeshPreconditioner instead of "preconditioner".
    std::string smallMeshPreconditioner;
    label gamgMinCells = 0;
    // Set when solverSelection auto made that swap (notice when it applies).
    bool autoPcgGamg = false;
    // VelaCFD extension, "solverSelection auto" (fvSolution entry) or
    // VELA_SOLVER_SELECTION=auto: "solver GAMG" on symmetric systems of at
    // least autoKrylovMinCells cells (over all processes) solved to a relTol
    // of at most kAutoKrylovMaxRelTol runs with krylovAcceleration, and with
    // faceAreaWeights magnitude from autoWeightsMinCells cells, unless the
    // entry (or the environment) sets those itself. 0: never. Small systems
    // keep OpenFOAM's iteration path.
    label autoKrylovMinCells = 0;
    label autoWeightsMinCells = 0;
    // What krylovAcceleration changes when it is switched on automatically
    // (nVcycles 1 and single sweeps, unless the entry sets them).
    bool autoKrylovOneVcycle = false;
    bool autoKrylovSingleSweeps = false;
    // Where to report the switch (notices).
    std::string autoNoticeFile, autoNoticeKey;
    // The fvSolution entry these controls come from (notices of the
    // GAMG fallback below).
    std::string noticeFile, noticeKey;
    // PCG/PBiCGStab with DIC or DILU (OpenFOAM's sequential factorisations,
    // multicolour in VelaCFD): a solve that stops at maxIter without
    // converging is repeated from the same initial guess with OpenFOAM's
    // sequential DIC/DILU (VELA_DIC_SEQUENTIAL_FALLBACK=0: never).
    bool sequentialFallback = true;
};

// solverSelection when neither the fvSolution entry nor VELA_SOLVER_SELECTION
// sets it: "exact" (OpenFOAM's solvers everywhere) or "auto" (the default
// since v0.7: below the thresholds it is exact bit for bit).
inline constexpr const char* kDefaultSolverSelection = "auto";
// solverSelection auto also runs PCG entries (symmetric systems) with a GAMG
// preconditioner (one V-cycle unless nVcycles is set) from this many global
// cells (VELA_AUTO_PCG_GAMG_MIN_CELLS; 0: never). A100, 40 steps
// (gpu-ci/pcg-gamg-threshold): buoyantPimpleFoam hotRoom 256k 1.98x, 484k
// 1.18x, 1M 2.44x faster; interFoam damBreak 180k 0.95x, 1M 1.29x.
inline constexpr label kAutoPcgGamgMinCells = 500000;
// Thresholds of solverSelection auto (global cells; overridable with
// VELA_AUTO_KRYLOV_MIN_CELLS / VELA_AUTO_WEIGHTS_MIN_CELLS), from an A100
// sweep of pitzDaily at 12k, 110k, 1M and 4.9M cells (docs/numerics.md):
// krylovAcceleration made the tight PIMPLE solves (relTol 0.01 and 0)
// 1.5x to 2.2x faster at every size but loose SIMPLE solves (relTol 0.1)
// up to 1.4x slower; magnitude weights paid only at 4.9M cells (1.15x to
// 1.4x faster steady, within 5% elsewhere).
// CPU builds never switch krylovAcceleration on (0): there plain GAMG was
// as fast or faster on every case measured (4 threads, docs/numerics.md),
// up to 1.7x on turbulentFlatPlate (210k cells, aspect ratio 20k).
#if defined(VELA_ENABLE_CUDA)
inline constexpr label kAutoKrylovMinCells = 10000;
#else
inline constexpr label kAutoKrylovMinCells = 0;
#endif
inline constexpr scalar kAutoKrylovMaxRelTol = 0.02;
inline constexpr label kAutoWeightsMinCells = 2000000;

// The controls solverSelection auto picks for a system of nGlobal cells
// (c itself when nothing changes); `changed` names what was switched on.
SolverControls autoSelectedControls(const SolverControls& c, label nGlobal, bool symmetric, std::string* changed);

// Same quantities OpenFOAM prints in its solver log line.
struct SolverPerformance {
    std::string solverName;
    std::string fieldName;
    scalar initialResidual = 0;
    scalar finalResidual = 0;
    label nIterations = 0;
    bool converged = false;
    bool singular = false;

    bool checkConvergence(scalar tolerance, scalar relTol) const {
        return finalResidual < tolerance || (relTol > 0 && finalResidual < relTol * initialResidual);
    }
    // OpenFOAM-style log line; numbers printed with `precision` significant
    // digits (OpenFOAM uses the controlDict writePrecision).
    std::string str(int precision = 6) const;
    // Throws when a residual is NaN or infinite: OpenFOAM traps floating
    // point exceptions (trapFpe) and stops there. FOAM_SIGFPE=false, which
    // turns OpenFOAM's trap off, turns this off.
    void requireFinite() const;
};

// Whether a NaN, an infinity or a division by zero stops the run, as
// OpenFOAM's trapFpe does by default: true unless FOAM_SIGFPE is false.
bool trapsFloatingPoint();

class Preconditioner {
public:
    virtual ~Preconditioner() = default;
    // Called once per solve, after matrix coefficients change.
    virtual void update(const LduMatrix& A) = 0;
    // w = M^{-1} r
    virtual void precondition(Span<scalar> w, Span<const scalar> r) const = 0;
    // w = M^{-T} r (defaults to precondition for symmetric M)
    virtual void preconditionT(Span<scalar> w, Span<const scalar> r) const { precondition(w, r); }
    // precondition() never waits for the host, so it can be recorded in a
    // device-resident solver loop.
    virtual bool deviceResident() const { return true; }
    // Device pointers a recorded precondition() depends on (besides w, r).
    virtual std::vector<const void*> graphKey() const { return {this}; }
};

class LinearSolver {
public:
    explicit LinearSolver(SolverControls controls) : controls_(std::move(controls)) {}
    virtual ~LinearSolver() = default;

    virtual SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) = 0;

    // Solves A_d x_d = b_d for each d, where A_d is A with diagonal diags[d]
    // (the components of a vector equation, which share the off-diagonal
    // coefficients). A's diagonal is overwritten. Results are those of
    // separate solve() calls; the default does exactly that, solvers that
    // can share work between the systems override it.
    virtual std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                           const std::vector<Span<scalar>>& xs,
                                                           const std::vector<Span<const scalar>>& bs);

    const SolverControls& controls() const { return controls_; }
    // Changes the convergence targets of later solves.
    void setTolerances(scalar tolerance, scalar relTol) {
        controls_.tolerance = tolerance;
        controls_.relTol = relTol;
    }

protected:
    SolverControls controls_;
};

// OpenFOAM residual normalisation factor:
// sum(|A x - xRef*sumA| + |b - xRef*sumA|) + 1e-20, xRef = average(x).
// `Ax` must hold A*x on entry; `tmp` is workspace of size nCells.
scalar normFactor(const LduMatrix& A, Span<const scalar> x, Span<const scalar> b, Span<const scalar> Ax,
                  Span<scalar> tmp);

// normFactor plus the initial residual r and sum |r|, with one host wait
// less than computing them separately (same values). r = b - Ax, or with
// rowForm the LduMatrix::residual form b - diag x - offdiag x.
scalar normFactorResidual(const LduMatrix& A, Span<const scalar> x, Span<const scalar> b, Span<const scalar> Ax,
                          Span<scalar> tmp, Span<scalar> r, bool rowForm, scalar& sumMagR);

std::unique_ptr<Preconditioner> makePreconditioner(const SolverControls& c, const LduMatrix& A);
// Factory honouring the solver/preconditioner names of fvSolution.
std::unique_ptr<LinearSolver> makeSolver(const SolverControls& c);
// OpenFOAM's run-time selection by matrix kind: PCG, DIC, FDIC and the DIC
// smoothers only for a symmetric matrix; PBiCG, DILU and the DILU smoothers
// only for an asymmetric one. Throws OpenFOAM's error otherwise (every
// release stops there). field names the fvSolution entry in the message.
void checkMatrixKind(const SolverControls& c, bool asymmetric, const std::string& field);
// OpenFOAM's serial PCG (DIC, diagonal or no preconditioner) on the host,
// face loops in face order: OpenFOAM v1912's iterates exactly, for
// utilities that must follow its path (not its tolerance only). Throws for
// other solvers and for matrices with interface couplings.
std::unique_ptr<LinearSolver> makeSequentialSolver(const SolverControls& c);

}  // namespace vela::linalg
