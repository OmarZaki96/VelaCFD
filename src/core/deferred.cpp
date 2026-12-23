// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Automatic graphs: the flush of the deferred-launch queue (see
// vela/core/exec.hpp). A flushed sequence is identified by its signature:
// for each launch the launcher (which names the kernel), n and the bytes of
// the lambda, i.e. every argument the kernels get. Its shape is the same
// without the lambda bytes. A sequence whose signature was met before is
// recorded as a CUDA graph (up to graphsPerShape per shape); one with a
// recorded signature replays its graph. A sequence that only shares the
// shape of a recorded graph (typically pointers to temporaries or per-step
// scalars changed) replays the closest one after pointing the kernel nodes
// that differ at the new arguments, if all of them can be updated
// (parallel_for launches). Either way exactly what the queue holds runs.
#if !defined(_WIN32)
#include <dlfcn.h>
#endif

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "vela/core/exec.hpp"

namespace vela {

namespace {
long long& hintCells() {
    static thread_local long long n = 0;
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
    static thread_local bool b = false;
    return b;
}

// Sequences shorter than this are launched directly (a graph launch costs
// about as much as a few kernel launches).
constexpr std::size_t minGraphLaunches = 4;
// Upper bound on recorded graphs (each holds device resources).
constexpr std::size_t maxGraphs = 1024;

// Graphs kept per shape: sequences that recur exactly (say the three
// velocity components) each keep their own graph, the rest update one.
constexpr std::size_t graphsPerShape = 4;

struct Recorded {
    std::vector<std::uint64_t> words;
    // Per item: its kernel node if the item can be updated in place, else null.
    std::vector<void*> nodes;
#if defined(VELA_ENABLE_CUDA)
    cudaGraph_t graph = nullptr;  // kept: nodes belong to it
    cudaGraphExec_t exec = nullptr;
#endif
};

struct GraphCache {
    std::unordered_map<std::uint64_t, std::vector<Recorded>> graphs;  // by shape
    std::unordered_set<std::uint64_t> seen;                           // signatures met once
    std::unordered_set<std::uint64_t> seenShapes;                     // shapes met once
    std::size_t nGraphs = 0;
};
GraphCache& graphCache() {
    static thread_local GraphCache* c = new GraphCache;  // never destroyed: CUDA may be torn down first at exit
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

std::uint64_t mix(std::uint64_t h, std::uint64_t x) {
    h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    return h * 0xff51afd7ed558ccdULL;
}

// Hash of the launchers, n and lambda sizes.
std::uint64_t hashShape(const detail::DeferredQueue& q) {
    std::uint64_t h = 0x9e3779b97f4a7c15ULL ^ q.items.size();
    for (const auto& it : q.items) {
        h = mix(h, q.words[it.word - 2]);
        h = mix(h, q.words[it.word - 1]);
    }
    return h;
}

bool sameShape(const Recorded& r, const detail::DeferredQueue& q) {
    if (r.nodes.size() != q.items.size() || r.words.size() != q.words.size()) return false;
    for (const auto& it : q.items) {
        if (r.words[it.word - 2] != q.words[it.word - 2] || r.words[it.word - 1] != q.words[it.word - 1]) return false;
    }
    return true;
}

// Number of items whose lambda bytes differ from r's; -1 if one of them
// cannot be updated in place.
long differingItems(const Recorded& r, const detail::DeferredQueue& q) {
    long d = 0;
    for (std::size_t i = 0; i < q.items.size(); ++i) {
        const auto& it = q.items[i];
        const std::size_t nw = (q.words[it.word - 1] & 0xffffffffu) + 7;
        if (std::memcmp(r.words.data() + it.word, q.words.data() + it.word, nw / 8 * 8) == 0) continue;
        if (!r.nodes[i] || !it.update) return -1;
        ++d;
    }
    return d;
}

// Points r's differing nodes at q's arguments. False if the driver
// refused one: r is then no longer what r.words says and must go.
bool update(Recorded& r, const detail::DeferredQueue& q) {
    for (std::size_t i = 0; i < q.items.size(); ++i) {
        const auto& it = q.items[i];
        const std::size_t nw = (q.words[it.word - 1] & 0xffffffffu) + 7;
        if (std::memcmp(r.words.data() + it.word, q.words.data() + it.word, nw / 8 * 8) == 0) continue;
#if defined(VELA_ENABLE_CUDA)
        void* exec = r.exec;
#else
        void* exec = nullptr;
#endif
        if (!it.update(exec, r.nodes[i], q.words.data() + it.word, it.n)) return false;
        ++execCounters().graphNodeUpdates;
    }
    r.words = q.words;
    return true;
}

void release(Recorded& r) {
#if defined(VELA_ENABLE_CUDA)
    if (r.exec) (void)cudaGraphExecDestroy(r.exec);
    if (r.graph) (void)cudaGraphDestroy(r.graph);
    (void)cudaGetLastError();
    r.exec = nullptr;
    r.graph = nullptr;
#else
    (void)r;
#endif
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
    static thread_local cudaStream_t stream = [] {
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
    r.nodes.assign(q.items.size(), nullptr);
    try {
        cudaGraphNode_t last = nullptr;
        for (std::size_t i = 0; i < q.items.size(); ++i) {
            const auto& it = q.items[i];
            it.launch(q.words.data() + it.word, it.n);
            // The node this launch added: the single leaf of the captured
            // chain, if it is a new kernel node.
            cudaStreamCaptureStatus status{};
            const cudaGraphNode_t* deps = nullptr;
            std::size_t nDeps = 0;
#if CUDART_VERSION >= 13000
            const cudaError_t e = cudaStreamGetCaptureInfo(stream, &status, nullptr, nullptr, &deps, nullptr, &nDeps);
#else
            const cudaError_t e = cudaStreamGetCaptureInfo(stream, &status, nullptr, nullptr, &deps, &nDeps);
#endif
            if (e != cudaSuccess || status != cudaStreamCaptureStatusActive) {
                (void)cudaGetLastError();
                continue;
            }
            const cudaGraphNode_t node = nDeps == 1 ? deps[0] : nullptr;
            cudaGraphNodeType type{};
            if (it.update && node && node != last && cudaGraphNodeGetType(node, &type) == cudaSuccess &&
                type == cudaGraphNodeTypeKernel)
                r.nodes[i] = node;
            last = node;
        }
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
    if (ok && r.exec) {
        r.graph = graph;
    } else if (graph) {
        cudaGraphDestroy(graph);
    }
    (void)cudaGetLastError();
    return ok && r.exec;
}
#else
bool record(detail::DeferredQueue& q, Recorded& r) {
    // CPU backend: nothing is recorded; every item counts as updatable when
    // its launch is, so the matching follows the same path as on the GPU.
    r.nodes.assign(q.items.size(), nullptr);
    for (std::size_t i = 0; i < q.items.size(); ++i)
        if (q.items[i].update) r.nodes[i] = &r;
    return true;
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
#if defined(_WIN32)
        struct {
            const void* dli_fbase = nullptr;
        } info;
#else
        Dl_info info{};
        dladdr(reinterpret_cast<void*>(it.launch), &info);
#endif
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
    const std::uint64_t hs = hashShape(q);
    std::vector<Recorded>& list = c.graphs[hs];
    // 1. A graph recorded for exactly this sequence.
    for (const Recorded& r : list) {
        if (r.words == q.words) {
            replay(r, q);
            return;
        }
    }
    // 2. A sequence met before gets its own graph while the shape has room.
    const std::uint64_t h = hashWords(q.words);
    const bool seenBefore = c.seen.count(h) != 0;
    const bool room = list.size() < graphsPerShape && c.nGraphs < maxGraphs;
    if (!(seenBefore && room)) {
        // 3. The closest graph of the same shape, updated in place.
        Recorded* best = nullptr;
        long bestD = -1;
        for (Recorded& r : list) {
            if (!sameShape(r, q)) continue;
            const long d = differingItems(r, q);
            if (d >= 0 && (!best || d < bestD)) {
                best = &r;
                bestD = d;
            }
        }
        if (best) {
            if (update(*best, q)) {
                replay(*best, q);
                return;
            }
            // Refused: drop that graph and run the queue as it is.
            release(*best);
            list.erase(list.begin() + (best - list.data()));
            --c.nGraphs;
            launchDirectly(q);
            return;
        }
    }
    // 4. Record a graph the second time a sequence, or a shape with no
    // usable graph yet, is met.
    const bool shapeSeen = c.seenShapes.count(hs) != 0;
    if (!room || !(seenBefore || shapeSeen)) {
        if (c.seen.size() > 65536) c.seen.clear();
        if (c.seenShapes.size() > 65536) c.seenShapes.clear();
        c.seen.insert(h);
        c.seenShapes.insert(hs);
        launchDirectly(q);
        return;
    }
    Recorded r;
    r.words = q.words;
    if (!record(q, r)) {
        broken() = true;
        launchDirectly(q);
        return;
    }
    list.push_back(std::move(r));
    ++c.nGraphs;
    replay(list.back(), q);
}
}  // namespace

void autoGraphHint(long long nCells) {
    if (nCells > hintCells()) hintCells() = nCells;
}

namespace detail {

DeferredQueue& deferredQueue() {
    static thread_local DeferredQueue q;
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
