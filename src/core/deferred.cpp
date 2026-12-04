// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Automatic graphs: the flush of the deferred-launch queue (see
// vela/core/exec.hpp). A flushed sequence is identified by its signature:
// for each launch the launcher (which names the kernel), n and the bytes of
// the lambda, i.e. every argument the kernels get. A signature met for the
// second time is recorded as a CUDA graph; from then on the same signature
// replays that graph. Since a replay needs an exactly equal signature, it
// launches exactly what the queue holds.
#include <dlfcn.h>

#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "vela/core/exec.hpp"

namespace vela {

namespace {
long long& hintCells() {
    static long long n = 0;
    return n;
}

// -1 unset, else the value of VELA_AUTO_GRAPH.
int envMode() {
    static const int m = [] {
        const char* e = std::getenv("VELA_AUTO_GRAPH");
        return e ? std::atoi(e) : -1;
    }();
    return m;
}

#if defined(VELA_ENABLE_CUDA)
long long maxCells() {
    static const long long n = [] {
        const char* e = std::getenv("VELA_AUTO_GRAPH_CELLS");
        return e ? std::atoll(e) : 300000LL;
    }();
    return n;
}
#endif

// Set when recording a graph failed: launches are then never queued again.
bool& broken() {
    static bool b = false;
    return b;
}

// Sequences shorter than this are launched directly (a graph launch costs
// about as much as a few kernel launches).
constexpr std::size_t minGraphLaunches = 4;
// Upper bound on recorded graphs (each holds device resources).
constexpr std::size_t maxGraphs = 1024;

struct Recorded {
    std::vector<std::uint64_t> words;
#if defined(VELA_ENABLE_CUDA)
    cudaGraphExec_t exec = nullptr;
#endif
};

struct GraphCache {
    std::unordered_map<std::uint64_t, std::vector<Recorded>> graphs;
    std::unordered_set<std::uint64_t> seen;  // signatures met once
    std::size_t nGraphs = 0;
};
GraphCache& graphCache() {
    static GraphCache* c = new GraphCache;  // never destroyed: CUDA may be torn down first at exit
    return *c;
}

std::uint64_t hashWords(const std::vector<std::uint64_t>& w) {
    std::uint64_t h = 0x9e3779b97f4a7c15ULL ^ w.size();
    for (std::uint64_t x : w) {
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h *= 0xff51afd7ed558ccdULL;
    }
    return h;
}

void launchDirectly(detail::DeferredQueue& q) {
    for (const auto& it : q.items) it.launch(q.words.data() + it.word, it.n);
    execCounters().kernels += static_cast<long long>(q.items.size());
}

void replay(const Recorded& r, detail::DeferredQueue& q) {
#if defined(VELA_ENABLE_CUDA)
    (void)q;
    VELA_CUDA_CHECK(cudaGraphLaunch(r.exec, nullptr));
#else
    // CPU backend: no graphs; the queue runs as it is (same launches).
    (void)r;
    for (const auto& it : q.items) it.launch(q.words.data() + it.word, it.n);
#endif
    ++execCounters().graphs;
}

#if defined(VELA_ENABLE_CUDA)
// Records the queue into a graph without running it. False (nothing
// recorded, nothing run) if the driver refuses any step.
bool record(detail::DeferredQueue& q, Recorded& r) {
    static cudaStream_t stream = [] {
        cudaStream_t s = nullptr;
        VELA_CUDA_CHECK(cudaStreamCreateWithFlags(&s, cudaStreamNonBlocking));
        return s;
    }();
    // Allocate the reduction buffers now: allocation is not allowed while capturing.
    detail::reduceDeviceBuffer();
    detail::reduceCounter();
    if (cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal) != cudaSuccess) {
        (void)cudaGetLastError();
        return false;
    }
    detail::currentStream() = stream;
    bool ok = true;
    try {
        for (const auto& it : q.items) it.launch(q.words.data() + it.word, it.n);
    } catch (...) {
        ok = false;
    }
    detail::currentStream() = nullptr;
    cudaGraph_t graph = nullptr;
    if (cudaStreamEndCapture(stream, &graph) != cudaSuccess) ok = false;
    if (ok && graph && cudaGraphInstantiate(&r.exec, graph, 0) != cudaSuccess) {
        r.exec = nullptr;
        ok = false;
    }
    if (graph) cudaGraphDestroy(graph);
    (void)cudaGetLastError();
    return ok && r.exec;
}
#endif

// VELA_AUTO_GRAPH_DEBUG=<file>: writes every flushed sequence (launcher
// offset in its binary, n, lambda size and bytes) to <file>, to find
// launches whose arguments change from step to step (they keep their
// sequence from replaying as a graph).
void debugDump(const detail::DeferredQueue& q) {
    static FILE* f = [] {
        const char* e = std::getenv("VELA_AUTO_GRAPH_DEBUG");
        return e ? std::fopen(e, "w") : nullptr;
    }();
    if (!f) return;
    std::fprintf(f, "FLUSH %zu\n", q.items.size());
    for (const auto& it : q.items) {
        Dl_info info{};
        dladdr(reinterpret_cast<void*>(it.launch), &info);
        const std::size_t size = q.words[it.word - 1] & 0xffffffffu;
        std::fprintf(f, "  %lx n=%d sz=%zu :",
                     static_cast<unsigned long>(reinterpret_cast<std::uintptr_t>(it.launch) -
                                                reinterpret_cast<std::uintptr_t>(info.dli_fbase)),
                     static_cast<int>(it.n), size);
        for (std::size_t k = 0; k < (size + 7) / 8; ++k)
            std::fprintf(f, " %lx", static_cast<unsigned long>(q.words[it.word + k]));
        std::fprintf(f, "\n");
    }
}

void flushQueue(detail::DeferredQueue& q) {
    debugDump(q);
    if (q.items.size() < minGraphLaunches) {
        launchDirectly(q);
        return;
    }
    GraphCache& c = graphCache();
    const std::uint64_t h = hashWords(q.words);
    auto it = c.graphs.find(h);
    if (it != c.graphs.end()) {
        for (const Recorded& r : it->second) {
            if (r.words == q.words) {
                replay(r, q);
                return;
            }
        }
    }
    if (c.seen.count(h) == 0 || c.nGraphs >= maxGraphs) {
        if (c.seen.size() > 65536) c.seen.clear();
        c.seen.insert(h);
        launchDirectly(q);
        return;
    }
    Recorded r;
    r.words = q.words;
#if defined(VELA_ENABLE_CUDA)
    if (!record(q, r)) {
        broken() = true;
        launchDirectly(q);
        return;
    }
#endif
    c.graphs[h].push_back(std::move(r));
    ++c.nGraphs;
    replay(c.graphs[h].back(), q);
}
}  // namespace

void autoGraphHint(long long nCells) {
    if (nCells > hintCells()) hintCells() = nCells;
}

namespace detail {

DeferredQueue& deferredQueue() {
    static DeferredQueue q;
    return q;
}

bool autoGraphEnabled() {
    if (broken()) return false;
    const int m = envMode();
#if defined(VELA_ENABLE_CUDA)
    if (m >= 0) return m != 0;
    return hintCells() > 0 && hintCells() <= maxCells();
#else
    return m > 0;
#endif
}

void flushDeferredLaunches() {
    DeferredQueue& q = deferredQueue();
    if (q.items.empty() || q.flushing) return;
    q.flushing = true;
    try {
        flushQueue(q);
    } catch (...) {
        q.items.clear();
        q.words.clear();
        q.flushing = false;
        throw;
    }
    q.items.clear();
    q.words.clear();
    q.flushing = false;
}

}  // namespace detail
}  // namespace vela
