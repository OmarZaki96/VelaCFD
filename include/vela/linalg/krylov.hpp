// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>

#include "vela/linalg/solver.hpp"

namespace vela::linalg {

namespace detail {
struct DeviceSolveState;
}

// Preconditioned conjugate gradient (symmetric matrices). Same algorithm,
// residual definition and convergence test as OpenFOAM PCG.
class PCG final : public LinearSolver {
public:
    explicit PCG(SolverControls c);
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    ~PCG() override;

private:
    void solveOnDevice(const LduMatrix& A, Span<scalar> x, Span<const scalar> b, scalar nf, SolverPerformance& perf);
    std::unique_ptr<Preconditioner> precon_;
    Array<scalar> r_, w_, p_;
    Array<scalar> wPos_, pPos_;  // fused small-system loop on the CPU backend
    std::unique_ptr<detail::DeviceSolveState> dev_;
};

// Preconditioned BiCGStab (asymmetric matrices), as OpenFOAM PBiCGStab.
class PBiCGStab final : public LinearSolver {
public:
    explicit PBiCGStab(SolverControls c);
    ~PBiCGStab() override;
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;

private:
    void solveOnDevice(const LduMatrix& A, Span<scalar> x, scalar nf, SolverPerformance& perf);
    std::unique_ptr<Preconditioner> precon_;
    Array<scalar> r_, r0_, p_, y_, Ay_, s_, z_, t_;
    std::unique_ptr<detail::DeviceSolveState> dev_;
};

// Preconditioned bi-conjugate gradients (asymmetric matrices), as
// OpenFOAM PBiCG: the transposed system's residual and direction alongside
// (A^T, the preconditioner's transpose). Matrices with cyclic or processor
// interfaces (no transposed product here) run PBiCGStab.
class PBiCG final : public LinearSolver {
public:
    explicit PBiCG(SolverControls c);
    ~PBiCG() override;
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;

private:
    std::unique_ptr<Preconditioner> precon_;
    std::unique_ptr<PBiCGStab> coupled_;
    Array<scalar> rA_, rT_, wA_, wT_, pA_, pT_;
};

// OpenFOAM's coupled PBiCCCG (LduMatrix<vector, scalar, scalar>): the
// components of a vector equation, which share one matrix, solved as one
// system by preconditioned bi-conjugate gradients. The step lengths are
// sums over all components; residuals, normalisation and the convergence
// test (every component below its tolerance) are per component, with the
// tolerances cmptTolerance/cmptRelTol of the components' directions.
class PBiCCCG final : public LinearSolver {
public:
    explicit PBiCCCG(SolverControls c) : LinearSolver(std::move(c)) {}
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    // diags must all be the same (the coupled matrix has one diagonal); the
    // components are the directions 0, 1, 2 in order.
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override;

private:
    std::vector<SolverPerformance> solveCoupled(const LduMatrix& A, const std::vector<Span<scalar>>& xs,
                                                const std::vector<Span<const scalar>>& bs);
    std::unique_ptr<Preconditioner> precon_;
};

// OpenFOAM smoothSolver: repeated smoother sweeps, residual checked every
// nSweeps. GaussSeidel/symGaussSeidel/DIC/DILU smoothers map to
// multicolour Gauss-Seidel; "Jacobi" uses damped Jacobi.
class SmoothSolver final : public LinearSolver {
public:
    explicit SmoothSolver(SolverControls c);
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    // Gauss-Seidel smoothers sweep all components in the same kernels (one
    // launch per colour instead of one per colour and component) and check
    // their residuals with one reduction; a converged component is no
    // longer updated, so each result equals that of a separate solve.
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override;

    ~SmoothSolver() override;

private:
    void gsIterate(const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                   const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                   const std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs, bool forceNatural = false,
                   bool stopDiverging = false);
    // Gauss-Seidel solves whose colour-order sweeps diverge are solved again
    // with PBiCGStab and DILU, or in OpenFOAM's natural cell order (see
    // gsSolve). mutableA: the matrix, if its diagonal may be set to a
    // component's own (solveComponents), else null.
    void gsSolve(LduMatrix* mutableA, const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                 const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                 const std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs);
    enum class Replacement { none, krylov, natural };
    Replacement replacement_ = Replacement::none;
    std::unique_ptr<LinearSolver> krylov_;
    std::vector<Array<scalar>> guesses_;
    Array<scalar> r_, tmp_;
    Array<scalar> perm_;  // colour-ordered smoother vectors (gsIterate)
    std::unique_ptr<detail::DeviceSolveState> dev_;
};

}  // namespace vela::linalg
