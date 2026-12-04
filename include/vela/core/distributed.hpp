// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Hook through which the core layer reaches the inter-process reductions of
// decomposed runs (vela/parallel/comm.hpp sets it at start-up when more than
// one process runs). Null in serial runs.

#include <vector>

#include "vela/core/config.hpp"

namespace vela::dist {

// Sums n scalars element-wise over all processes, in place (rank order:
// deterministic).
using SumHook = void (*)(scalar* values, int n);

inline SumHook& sumHook() {
    static SumHook h = nullptr;
    return h;
}

// Concatenates every process's values in rank order (variable counts per
// process); counts receives each process's count.
using GatherHook = std::vector<scalar> (*)(const std::vector<scalar>& local, std::vector<int>* counts);

inline GatherHook& gatherHook() {
    static GatherHook h = nullptr;
    return h;
}

// This process's rank (0 in serial runs).
using RankHook = int (*)();
inline RankHook& rankHook() {
    static RankHook h = nullptr;
    return h;
}
inline int rank() { return rankHook() ? rankHook()() : 0; }

// Depth of LocalScope objects alive (see below).
inline int& localDepth() {
    static int d = 0;
    return d;
}

// True while the run is decomposed over several processes: solver loops
// then reduce globally and are not recorded as CUDA graphs (a reduction
// over processes needs the host). False inside a LocalScope.
inline bool active() { return sumHook() != nullptr && localDepth() == 0; }

// While alive, work runs as in a serial run: a computation every process
// repeats on the same gathered data (e.g. GAMG's agglomerated coarse
// levels) with no reductions over processes, and recorded as CUDA graphs.
class LocalScope {
public:
    LocalScope() { ++localDepth(); }
    ~LocalScope() { --localDepth(); }
    LocalScope(const LocalScope&) = delete;
    LocalScope& operator=(const LocalScope&) = delete;
};

}  // namespace vela::dist
