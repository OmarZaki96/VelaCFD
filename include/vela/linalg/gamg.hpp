// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <vector>

#include "vela/linalg/solver.hpp"

namespace vela {
class CapturedGraph;
}

namespace vela::linalg::detail {
struct DeviceSolveState;
}

namespace vela::linalg {

// Aggregation AMG in the style of OpenFOAM's GAMG, restructured for GPUs:
//
//  * Agglomeration: pairwise matching on face area (faceAreaPair, when the
//    addressing comes from a mesh) or face-coefficient magnitude
//    (algebraicPair), one pass per level in alternating directions (~2x coarsening, as in
//    OpenFOAM). Computed once on the host from the first matrix and kept
//    fixed, like OpenFOAM's geometric agglomeration.
//  * Coarse matrices: piecewise-constant Galerkin product, which for LDU
//    storage is a pure sum of fine coefficients. Implemented as gathers
//    over precomputed coarse-cell and coarse-face lists, so updating the
//    hierarchy after the fine matrix changes is a few atomic-free kernels.
//  * Smoother: multicolour Gauss-Seidel (parallel within each colour).
//  * Correction scaling as in OpenFOAM (scale factor plus a Jacobi step),
//    with the factor kept on the device. A V-cycle therefore never waits
//    for the host and is replayed as a CUDA graph: one launch instead of
//    ~15 per level.
//  * Coarse levels below a few thousand cells (VELA_GAMG_FUSE_CELLS, default
//    1024) run as one single-block kernel per V-cycle and per coefficient
//    update instead of ~16 launches per level.
//  * Coarsest level: dense inverse (Gauss-Jordan on the device up to 256
//    cells, host LU above), applied as a dense mat-vec (exact, linear).
//    Singular (pure Neumann) systems are regularised with a rank-one
//    constant-mode shift.
//  * mixedPrecision (opt-in): V-cycles run on single-precision copies of
//    the level matrices, halving their memory traffic, while the solver's
//    residuals and convergence test (or the Krylov method around the
//    preconditioner) stay in double precision.
class GAMGHierarchy {
public:
    explicit GAMGHierarchy(const SolverControls& c);
    ~GAMGHierarchy();

    // Agglomerate (first call, or when the addressing changes) and update
    // all coarse matrices from A.
    void update(const LduMatrix& A);
    // As update, for an A whose off-diagonal coefficients are unchanged
    // since the last update (only its diagonal differs, as between the
    // components of a vector equation): recomputes only the coarse
    // diagonals and the coarsest level. Falls back to update otherwise.
    void updateDiagonal(const LduMatrix& A);

    // x = approximate solution of A x = b with one V-cycle from x = 0.
    // symmetric: equal pre/post sweeps (forward/backward GS) and no
    // correction scaling, so the cycle is a fixed SPD operator for PCG.
    // accumulate: x += the result instead of x = the result.
    void vcycle(Span<scalar> x, Span<const scalar> b, bool symmetric, bool accumulate = false);

    label nLevels() const { return static_cast<label>(levels_.size()); }
    label nCells(label level) const;
    // A new hierarchy, which solvers with the same hierarchy settings can
    // take over (acquire) once it is agglomerated for their addressing.
    // Solvers of one matrix structure (p_rgh, p_rghFinal, pcorr) then share
    // one: every solve updates it from its own matrix and runs its V-cycles
    // from zero, so sharing saves the coarse matrices and work vectors
    // without changing any result (VELA_GAMG_SHARE=0: never).
    static std::shared_ptr<GAMGHierarchy> shared(const SolverControls& c);
    // h, or a hierarchy shared with it that holds a's agglomeration.
    static void acquire(std::shared_ptr<GAMGHierarchy>& h, const LduAddressing& a);
    // Whether the hierarchy is agglomerated for this addressing now.
    bool holds(const LduAddressing& a) const { return fineAddr_ == &a && a.id() == fineId_ && !levels_.empty(); }
    // First level of the fused single-block tail (nLevels() if none).
    label fusedStart() const { return fuseStart_; }
    // A V-cycle never waits for the host (dense coarsest level, or in a
    // decomposed run with device-resident exchanges a gathered coarsest
    // level), so it can be recorded as a graph and be part of a DeviceLoop.
    bool deviceResident() const;
    // Pointers a recorded V-cycle depends on (besides its x and b).
    std::vector<const void*> cycleKey() const;
    // Runs every level with separate kernels (for tests).
    void disableFusion() { fuseStart_ = nLevels(); }

private:
    struct Level;
    struct LevelMaps;
    struct AgglomerationCache;
    static AgglomerationCache& agglomerationCache();
    void agglomerate(const LduMatrix& A);
    // Work vectors and fusion of the levels just built or shared.
    void finishLevels();
    // The shared coarse levels this hierarchy uses (keeps them alive).
    std::shared_ptr<const std::vector<std::shared_ptr<const LevelMaps>>> sharedLevels_;
    // The levels of the last agglomeration, with the inputs and results of
    // their pairing: a level whose finer structure and aggregates come out
    // the same again (a moving mesh, move after move) is reused whole.
    struct ReuseLevel;
    std::vector<ReuseLevel> reuse_;
    // Agglomerations done here: the records above are kept from the second
    // one on (a static mesh agglomerates once and needs none).
    int agglomerations_ = 0;
    std::string key_;  // settings, for sharing (see shared())
    void updateCoarsest();
    // One V-cycle from levels_[0] b into levels_[0] x (V = float: the
    // single-precision copies, see refreshSingle).
    template <class V>
    void cycleIn(bool symmetric);
    // Single-precision copies of all level matrices and the coarsest inverse.
    void refreshSingle();
    // DIC smoothers (smoother DIC or DICGaussSeidel; 1 = DICGaussSeidel,
    // 2 = DIC alone): the factor of every level swept with separate kernels.
    int dicMode_ = 0;
    bool dicActive_ = false;
    void updateDic();
    // Sweeps and scaling of level l, as cycle() applies them.
    void levelSweeps(label l, bool symmetric, label& nPre, label& nPost, bool& scale) const;
    const LduMatrix& matrix(label l) const;

    SolverControls controls_;
    const LduMatrix* fine_ = nullptr;
    const LduAddressing* fineAddr_ = nullptr;
    std::uint64_t fineId_ = 0;                    // fineAddr_->id() when agglomerated
    std::vector<std::unique_ptr<Level>> levels_;  // levels_[0] = finest (external matrix)

    // Coarsest-level dense inverse (row-major), or a PCG fallback when too large.
    Array<scalar> coarseInv_;
    Array<scalar> invAug_, invFac_;  // device inverse workspace
    label coarseDenseN_ = 0;
    Array<float> coarseInvF_;  // single-precision copy for mixed-precision cycles
    bool mixed_ = false;
    label fuseStart_ = 0;
    std::unique_ptr<LinearSolver> coarseSolver_;
    // Decomposed runs: the coarsest levels of all processes gathered into
    // one dense matrix of gatherN_ cells (0 if not used). Every process
    // holds the rows of the inverse for its own cells (gatherInv_, n x
    // gatherN_) and the gathered right-hand side (gatherB_).
    label gatherN_ = 0;
    Array<scalar> gatherInv_, gatherB_;
    std::vector<int> gatherCounts_;  // coarsest cells of each process
    bool setupGatheredCoarsest();
    void solveGatheredCoarsest();

    // Decomposed runs, processor agglomeration: once the level has at most
    // VELA_GAMG_AGGLOMERATE_CELLS cells over all processes (default 32768),
    // its matrix is gathered onto every process and the rest of the V-cycle
    // runs there as a serial hierarchy (inner_), every process repeating the
    // same work: one gather per V-cycle instead of several halo exchanges
    // and reductions per coarse level.
    bool agglomerated_ = false;
    std::vector<scalar> aggFaceAreas_;  // face-area weights of the gathered level's own faces
    struct Agglomerated;
    std::unique_ptr<Agglomerated> agg_;
    bool cycleSymmetric_ = false;
    void setupAgglomerated();
    void solveAgglomerated();

    // Device sums of the correction scaling factor, two per level.
    Array<scalar> scaleSums_;
    // Recorded V-cycles: [0] scaled (solver), [1] symmetric (preconditioner).
    std::unique_ptr<CapturedGraph> graphs_[2];
};

class GAMGSolver final : public LinearSolver {
public:
    explicit GAMGSolver(SolverControls c);
    ~GAMGSolver() override;
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    // The components share A's off-diagonal coefficients, so the coarse
    // off-diagonals are summed once and later components only update the
    // coarse diagonals.
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override;
    const GAMGHierarchy& hierarchy() const { return *amg_; }

private:
    std::shared_ptr<GAMGHierarchy> amg_;  // see GAMGHierarchy::shared
    // Inside solveComponents: whether the hierarchy holds A's off-diagonals yet.
    enum class ComponentState { none, first, updated };
    ComponentState components_ = ComponentState::none;
    Array<scalar> r_, e_;                            // residual, scratch for the norm factor
    std::unique_ptr<detail::DeviceSolveState> dev_;  // device-resident loop
    // solveComponents: one loop per component; comp_[0] also holds the
    // status of all of them.
    static constexpr int maxSharedComponentLoops = 3;
    std::unique_ptr<detail::DeviceSolveState> comp_[maxSharedComponentLoops];
};

class GAMGPreconditioner final : public Preconditioner {
public:
    explicit GAMGPreconditioner(const SolverControls& c);
    ~GAMGPreconditioner() override;
    void update(const LduMatrix& A) override;
    void precondition(Span<scalar> w, Span<const scalar> r) const override;
    bool deviceResident() const override { return amg_->deviceResident(); }
    std::vector<const void*> graphKey() const override { return amg_->cycleKey(); }

private:
    std::shared_ptr<GAMGHierarchy> amg_;  // see GAMGHierarchy::shared
    label nVcycles_ = 2;
    const LduMatrix* A_ = nullptr;
    mutable Array<scalar> res_;  // finest-level residual between V-cycles
};

// "solver GAMG" with krylovAcceleration: PCG preconditioned by GAMG for
// symmetric matrices, plain GAMG otherwise.
class GAMGKrylovSolver final : public LinearSolver {
public:
    explicit GAMGKrylovSolver(const SolverControls& c);
    ~GAMGKrylovSolver() override;
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override;

private:
    LinearSolver& pick(const LduMatrix& A);
    std::unique_ptr<LinearSolver> pcg_, gamg_;
};

}  // namespace vela::linalg
