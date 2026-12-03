// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Hook through which the core layer reaches the inter-process reductions of
// decomposed runs (vela/parallel/comm.hpp sets it at start-up when more than
// one process runs). Null in serial runs.

#include "vela/core/config.hpp"

namespace vela::dist {

// Sums n scalars element-wise over all processes, in place (rank order:
// deterministic).
using SumHook = void (*)(scalar* values, int n);

inline SumHook& sumHook() {
    static SumHook h = nullptr;
    return h;
}

// True while the run is decomposed over several processes: solver loops
// then reduce globally and are not recorded as CUDA graphs (a reduction
// over processes needs the host).
inline bool active() { return sumHook() != nullptr; }

}  // namespace vela::dist
