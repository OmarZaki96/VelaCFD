// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Decomposed runs of small cases: the whole linear system is gathered onto
// every process and solved there with the serial solver, every process
// repeating the same work. A distributed solve exchanges halo values and
// reduces over the processes several times per iteration, which on small
// systems costs more than the computation it shares out; the gathered solve
// costs one gather of the coefficients and of the right-hand side per solve
// and then runs as fast as on one GPU.

#include <cstdint>
#include <memory>
#include <vector>

#include "vela/linalg/solver.hpp"

namespace vela::linalg {

// The global matrix of a decomposed LduMatrix (rank-ordered global cell
// numbering, processor and AMI couplings as faces between the cells
// behind them), assembled on the device on every process.
class GatheredSystem {
public:
    // Structure, once per addressing (collective). A moving mesh moves a new
    // structure (new AMI weights) into the same object: compare its id().
    void build(const LduMatrix& A);
    bool builtFor(const LduMatrix& A) const {
        return addrOf_ == &A.addressing() && addrId_ == A.addressing().id() && asym_ == A.asymmetric();
    }
    // Coefficients, every solve (collective).
    void assemble(const LduMatrix& A);
    // Concatenation of every process's `local` into `all` (collective).
    void gather(Span<const scalar> local, Span<scalar> all) const;

    LduMatrix& matrix() { return A_; }
    label nGlobal() const { return N_; }
    label offset() const { return offset_; }

private:
    const LduAddressing* addrOf_ = nullptr;
    std::uint64_t addrId_ = 0;
    bool asym_ = false;
    bool lowerToo_ = false;  // the gathered matrix is asymmetric
    label N_ = 0, offset_ = 0, nLocal_ = 0;
    std::vector<int> cellCounts_, entryCounts_;
    // This process's entries: kind (0 diag, 1 upper, 2 lower, 3 interface
    // row entry), index, extra weight (AMI donor share).
    Array<label> kind_, index_;
    Array<scalar> weight_;
    Array<scalar> local_, all_;
    // Gathered entry -> global slot (diag cells, then upper faces, then
    // lower faces), as CSR over the slots so that every slot sums its
    // entries in a fixed order.
    Array<label> slotOffsets_, slotEntries_;
    label nSlots_ = 0;
    std::unique_ptr<LduAddressing> addr_;
    LduMatrix A_;
};

// Wraps the solver of a decomposed run: systems of at most
// gatherSolveCells() cells over all processes are gathered and solved with
// `serial` on every process, larger ones with `distributed`.
class GatheredSolver final : public LinearSolver {
public:
    GatheredSolver(SolverControls c, std::unique_ptr<LinearSolver> distributed, std::unique_ptr<LinearSolver> serial);
    ~GatheredSolver() override;
    SolverPerformance solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) override;
    std::vector<SolverPerformance> solveComponents(LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                                                   const std::vector<Span<scalar>>& xs,
                                                   const std::vector<Span<const scalar>>& bs) override;

private:
    bool gathered(const LduMatrix& A);
    std::unique_ptr<LinearSolver> distributed_, serial_;
    GatheredSystem sys_;
    const LduAddressing* decidedFor_ = nullptr;
    std::uint64_t decidedId_ = 0;
    bool gather_ = false;
    Array<scalar> x_, b_;
};

// Cells over all processes up to which a decomposed run gathers its linear
// systems (VELA_GATHER_SOLVE_CELLS; default 100000 on GPUs, 0 = never on CPUs).
label gatherSolveCells();

}  // namespace vela::linalg
