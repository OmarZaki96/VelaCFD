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
    static thread_local int d = 0;
    return d;
}

// True while the run is decomposed over several processes: solver loops
// then reduce globally. False inside a LocalScope.
inline bool active() { return sumHook() != nullptr && localDepth() == 0; }

// Device-resident collectives (set when a GPU communication library such as
// NCCL runs the decomposed run's exchanges). Every call is queued on
// `stream` (the backend's current stream) and returns without waiting for
// the device, so it can be recorded in a CUDA graph. All processes must
// make the same calls in the same order.
struct DeviceHooks {
    // Sums n device scalars element-wise over all processes, in place, in
    // rank order (bit-identical to sumHook).
    void (*sum)(scalar* values, int n, void* stream) = nullptr;
    // Concatenates every process's device values in rank order into all
    // (counts[r] values from rank r; host array of nRanks entries).
    void (*gatherv)(const scalar* local, scalar* all, const int* counts, void* stream) = nullptr;
};

inline const DeviceHooks*& deviceHooks() {
    static const DeviceHooks* h = nullptr;
    return h;
}

// Decomposed and every exchange runs on the device: solver loops can be
// recorded as CUDA graphs.
inline bool deviceResident() { return active() && deviceHooks() != nullptr; }
// Decomposed with exchanges that need the host (MPI): solver loops run from
// the host and are not recorded as CUDA graphs.
inline bool hostBound() { return active() && deviceHooks() == nullptr; }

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
