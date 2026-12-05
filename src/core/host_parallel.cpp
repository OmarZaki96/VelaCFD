// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/host_parallel.hpp"

#include <atomic>
#include <cstdlib>

namespace vela {

namespace {
std::atomic<int> processesOnNode{1};
}

void setHostProcessesOnNode(int n) { processesOnNode = std::max(1, n); }

int hostThreads() {
    if (const char* e = std::getenv("OMP_NUM_THREADS"); e && *e) return std::max(1, std::atoi(e));
    const int cores = static_cast<int>(std::thread::hardware_concurrency());
    return std::max(1, cores / processesOnNode.load());
}

}  // namespace vela
