// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// Device-side state and convergence test of iterative solver loops run
// with DeviceLoop (internal, not installed).
#pragma once

#include "vela/core/exec.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::linalg::detail {

// Kept in backend memory; the loop body reads and updates it.
struct LoopStatus {
    scalar normFactor = 1;
    scalar initialResidual = 0;
    scalar finalResidual = 0;
    scalar sum = 0;                          // sum |r| of the current iteration
    scalar wArA = 0, wArAold = 0, wApA = 0;  // PCG
    // PBiCGStab
    scalar rA0rA = 0, rA0rAold = 0, rA0AyA = 0, alpha = 0, omega = 0, beta = 0, tAtA = 0, tS = 0;
    label done = 0;  // the iteration has ended early (singular or converged after s)
    label nIterations = 0;
    label singular = 0;
};

struct Convergence {
    scalar tolerance = 0, relTol = 0;
    label maxIter = 0, minIter = 0;
    // PBiCGStab half-step exit: 1 to count the tested iteration against
    // minIter (SolverControls::halfStepCountsIteration), else 0.
    label halfStep = 1;
    explicit Convergence(const SolverControls& c)
        : tolerance(c.tolerance),
          relTol(c.relTol),
          maxIter(c.maxIter),
          minIter(c.minIter),
          halfStep(c.halfStepCountsIteration ? 1 : 0) {}

    // SolverPerformance::checkConvergence
    VELA_HD bool converged(scalar final, scalar initial) const {
        return final < tolerance || (relTol > 0 && final < relTol * initial);
    }
    // The do-while condition of the solvers, after counting the iteration.
    VELA_HD bool more(label nIter, scalar final, scalar initial) const {
        return (nIter < maxIter && !converged(final, initial)) || nIter < minIter;
    }
};

// Last kernel of a loop body: finalResidual = sum / normFactor, count the
// iteration and decide whether to go on (stops at once if singular is set).
inline void finishIteration(LoopStatus* st, const Convergence& cv, const LoopControl& ctl) {
    parallel_for(
        1, VELA_LAMBDA(label) {
            LoopStatus& s = *st;
            if (s.singular) {
                ctl.set(false);
                return;
            }
            s.finalResidual = s.sum / s.normFactor;
            ++s.nIterations;
            s.wArAold = s.wArA;
            ctl.set(cv.more(s.nIterations, s.finalResidual, s.initialResidual));
        });
}

inline void uploadStatus(Array<LoopStatus>& st, const LoopStatus& s) {
    if (st.size() != 1) st = Array<LoopStatus>(1);
    mem::copyHostToBackend(st.data(), &s, sizeof(LoopStatus));
}

inline LoopStatus downloadStatus(const Array<LoopStatus>& st) {
    LoopStatus s;
    mem::copyBackendToHost(&s, st.data(), sizeof(LoopStatus));
    return s;
}

// Normalisation factors and initial residuals of up to
// maxSharedComponents systems that share A's off-diagonal coefficients
// (diagonal diags[d]) in two reductions, with the arithmetic of
// normFactorResidual (krylov.cpp). Not for decomposed runs.
constexpr int maxSharedComponents = 3;
void componentInitialResiduals(const LduMatrix& A, const std::vector<Span<const scalar>>& diags,
                               const std::vector<Span<scalar>>& xs, const std::vector<Span<const scalar>>& bs,
                               std::vector<scalar>& nf, std::vector<SolverPerformance>& perfs);

// Per-solver loop graph and status buffer.
struct DeviceSolveState {
    DeviceLoop loop;
    Array<LoopStatus> status;
    Array<scalar> raw;  // status of other layouts
};

}  // namespace vela::linalg::detail
