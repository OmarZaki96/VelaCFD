// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <vector>

#include "vela/linalg/solver.hpp"

namespace vela::linalg {

// Aggregation AMG in the style of OpenFOAM's GAMG, restructured for GPUs:
//
//  * Agglomeration: pairwise matching on face-coefficient magnitude, two
//    passes per level (~4x coarsening, so fewer levels and kernel launches
//    than OpenFOAM's ~2x). Computed once on the host from the first matrix
//    and kept fixed, like OpenFOAM's geometric agglomeration.
//  * Coarse matrices: piecewise-constant Galerkin product, which for LDU
//    storage is a pure sum of fine coefficients. Implemented as gathers
//    over precomputed coarse-cell and coarse-face lists, so updating the
//    hierarchy after the fine matrix changes is a few atomic-free kernels.
//  * Smoother: multicolour Gauss-Seidel (parallel within each colour).
//  * Coarsest level: dense inverse computed on the host and applied on the
//    device as a dense mat-vec (exact, linear). Singular (pure Neumann)
//    systems are regularised with a rank-one constant-mode shift.
class GAMGHierarchy {
public:
    explicit GAMGHierarchy(const SolverControls& c);
    ~GAMGHierarchy();

    // Agglomerate (first call, or when the addressing changes) and update
    // all coarse matrices from A.
    void update(const LduMatrix& A);

    // x = approximate solution of A x = b with one V-cycle from x = 0.
    // symmetric: equal pre/post sweeps (forward/backward GS) and no
    // correction scaling, so the cycle is a fixed SPD operator for PCG.
    void vcycle(Span<scalar> x, Span<const scalar> b, bool symmetric);

    label nLevels() const { return static_cast<label>(levels_.size()); }
    label nCells(label level) const;

private:
    struct Level;
    void agglomerate(const LduMatrix& A);
    void updateCoarsest();
    void cycle(label l, bool symmetric);
    const LduMatrix& matrix(label l) const;

    SolverControls controls_;
    const LduMatrix* fine_ = nullptr;
    const LduAddressing* fineAddr_ = nullptr;
    std::vector<std::unique_ptr<Level>> levels_;  // levels_[0] = finest (external matrix)

    // Coarsest-level dense inverse (row-major), or a PCG fallback when too large.
    Array<scalar> coarseInv_;
    label coarseDenseN_ = 0;
    std::unique_ptr<LinearSolver> coarseSolver_;
};

class GAMGSolver final : public LinearSolver {
public:
    explicit GAMGSolver(SolverControls c);
    ~GAMGSolver() override;
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    const GAMGHierarchy& hierarchy() const { return *amg_; }

private:
    std::unique_ptr<GAMGHierarchy> amg_;
    Array<scalar> r_, e_;
};

class GAMGPreconditioner final : public Preconditioner {
public:
    explicit GAMGPreconditioner(const SolverControls& c);
    ~GAMGPreconditioner() override;
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;

private:
    std::unique_ptr<GAMGHierarchy> amg_;
};

}  // namespace vela::linalg
