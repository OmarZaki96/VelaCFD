// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Host-side loops over independent items (mesh geometry on moving meshes)
// run on several CPU threads, in GPU builds too, where no OpenMP is linked.
// Each item writes only its own results, so the results do not depend on
// the number of threads.

#include <algorithm>
#include <thread>
#include <vector>

#include "vela/core/case_local.hpp"
#include "vela/core/config.hpp"

namespace vela {

// Threads for hostParallelFor: OMP_NUM_THREADS when set, else the cores
// shared out over the processes of a decomposed run on the node.
int hostThreads();
void setHostProcessesOnNode(int n);

// f(i) for i in [0, n), in contiguous chunks on up to hostThreads() threads.
template <class F>
void hostParallelFor(label n, const F& f, label minPerThread = 4096) {
    const label nt = std::max<label>(1, std::min<label>(hostThreads(), n / std::max<label>(minPerThread, 1)));
    if (nt <= 1) {
        for (label i = 0; i < n; ++i) f(i);
        return;
    }
    CaseFrame* const frame = currentCaseFrame();
    auto run = [&](label t) {
        const CaseFrameScope caseFrame(frame);  // the case's settings (vela ensemble)
        // In 64 bits: n * t exceeds a 32-bit label on large meshes with many
        // threads (19.6M faces x thread 110 on a 128-thread host).
        const label b = static_cast<label>(static_cast<long long>(n) * t / nt);
        const label e = static_cast<label>(static_cast<long long>(n) * (t + 1) / nt);
        for (label i = b; i < e; ++i) f(i);
    };
    std::vector<std::thread> pool;
    pool.reserve(static_cast<std::size_t>(nt - 1));
    for (label t = 1; t < nt; ++t) pool.emplace_back(run, t);
    run(0);
    for (std::thread& th : pool) th.join();
}

}  // namespace vela
