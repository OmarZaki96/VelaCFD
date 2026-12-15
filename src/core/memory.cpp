// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/memory.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <new>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/host_parallel.hpp"
#if defined(VELA_ENABLE_CUDA)
#include "vela/core/cuda_check.hpp"
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace vela::mem {

#if defined(VELA_ENABLE_CUDA)
namespace {
// Stream-ordered allocation from the device's default memory pool, which
// keeps freed memory for reuse (release threshold: never). cudaMalloc and
// cudaFree cost tens of microseconds and cudaFree synchronises the device,
// so per-field temporaries would otherwise dominate small solver steps.
// Falls back to cudaMalloc where memory pools are not supported.
bool usePool() {
    static const bool use = [] {
        int dev = 0, supported = 0;
        if (cudaGetDevice(&dev) != cudaSuccess) return false;
        if (cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, dev) != cudaSuccess || !supported)
            return false;
        cudaMemPool_t pool;
        if (cudaDeviceGetDefaultMemPool(&pool, dev) != cudaSuccess) return false;
        unsigned long long threshold = ~0ULL;
        return cudaMemPoolSetAttribute(pool, cudaMemPoolAttrReleaseThreshold, &threshold) == cudaSuccess;
    }();
    return use;
}

// While this thread records a graph (CapturedGraph, DeviceLoop), the
// capture mode is ThreadLocal, under which a real driver rejects
// allocations and copies outside the captured stream ("operation not
// permitted when stream is capturing"); some virtualised drivers accept
// them. Data built lazily on first use (a colouring, a cache) may still
// allocate and upload then, so these calls run in relaxed mode: they
// execute at once, ahead of the graph, and are not recorded. Code inside a
// recording must still never free memory the recorded kernels use, nor read
// device results back.
class RelaxedCapture {
public:
    RelaxedCapture() { cudaThreadExchangeStreamCaptureMode(&mode_); }
    ~RelaxedCapture() { cudaThreadExchangeStreamCaptureMode(&mode_); }
    RelaxedCapture(const RelaxedCapture&) = delete;
    RelaxedCapture& operator=(const RelaxedCapture&) = delete;

private:
    cudaStreamCaptureMode mode_ = cudaStreamCaptureModeRelaxed;
};

// Waits for the device work of this host thread: its per-thread default
// stream, which every launch and graph of the thread is ordered on (the
// other cases of an ensemble run keep running).
void syncOutsideCapture() {
    // Allowed while a graph is being recorded only in relaxed mode.
    RelaxedCapture relaxed;
    VELA_CUDA_CHECK(cudaStreamSynchronize(cudaStreamPerThread));
}
}  // namespace
#endif

TransferCounters& transferCounters() {
    static thread_local TransferCounters c;
    return c;
}

namespace {
#if defined(VELA_ENABLE_CUDA)
void* deviceAllocate(std::size_t bytes) {
    RelaxedCapture relaxed;
    void* p = nullptr;
    const cudaError_t e = usePool() ? cudaMallocAsync(&p, bytes, cudaStreamPerThread) : cudaMalloc(&p, bytes);
    if (e != cudaSuccess) {
        (void)cudaGetLastError();
        return nullptr;
    }
    return p;
}

void deviceFree(void* p) noexcept {
    // Queued launches may still use p.
    try {
        vela::detail::flushDeferredLaunches();
    } catch (...) {
    }
    RelaxedCapture relaxed;
    if (usePool()) {
        cudaFreeAsync(p, cudaStreamPerThread);
    } else {
        cudaFree(p);
    }
}

// Freed blocks kept for reuse, by rounded size. Measured on an A100,
// cudaMallocAsync/cudaFreeAsync from the default pool cost 100-300 us per
// pair inside the solver loop (about 260 per SIMPLE iteration), so blocks
// are recycled here instead. All device work of a host thread is ordered
// on its per-thread default stream (graphs are launched on it too) and the
// cache is per thread, so a block freed by the host can be handed out again
// at once: every kernel that used it was
// launched, and therefore runs, before any kernel of the next owner.
struct BlockCache {
    std::unordered_map<std::size_t, std::vector<void*>> free;
    std::unordered_map<void*, std::size_t> sizeOf;
    void releaseAll() noexcept {
        for (auto& [size, list] : free) {
            for (void* p : list) {
                sizeOf.erase(p);
                deviceFree(p);
            }
        }
        free.clear();
    }
};
BlockCache& blockCache() {
    static thread_local BlockCache* c = new BlockCache;  // never destroyed: CUDA may be torn down first at exit
    return *c;
}
std::size_t roundedSize(std::size_t bytes) { return (bytes + 511) / 512 * 512; }
#endif

#if !defined(VELA_ENABLE_CUDA)
// CPU backend with automatic graphs forced on (VELA_AUTO_GRAPH=1, a test
// mode): blocks are recycled as on the GPU (BlockCache), so launch
// sequences repeat as they do there, and a freed block is never returned
// to the system while queued launches may still use it.
struct CpuBlockCache {
    std::unordered_map<std::size_t, std::vector<void*>> free;
    std::unordered_map<void*, std::size_t> sizeOf;
};
CpuBlockCache& cpuCache() {
    static thread_local CpuBlockCache* c = new CpuBlockCache;
    return *c;
}
#endif

void* allocateImpl(std::size_t bytes) {
#if defined(VELA_ENABLE_CUDA)
    BlockCache& c = blockCache();
    const std::size_t size = roundedSize(bytes);
    auto it = c.free.find(size);
    if (it != c.free.end() && !it->second.empty()) {
        void* p = it->second.back();
        it->second.pop_back();
        return p;
    }
    void* p = deviceAllocate(size);
    if (!p) {  // out of memory: return the cached blocks and retry once
        vela::detail::flushDeferredLaunches();
        c.releaseAll();
        syncOutsideCapture();
        p = deviceAllocate(size);
        if (!p) throw std::bad_alloc();
    }
    c.sizeOf[p] = size;
    return p;
#else
    // 256-byte alignment matches cudaMalloc and keeps vector loads aligned.
    const std::size_t rounded = (bytes + 255) / 256 * 256;
    const bool cached = vela::detail::autoGraphEnabled();
    // Debugging aid: VELA_POISON_ALLOC=1 fills new and reused memory with
    // all-ones bytes (NaN as floating point), so reads of unset values show up.
    static const bool poison = std::getenv("VELA_POISON_ALLOC") != nullptr;
    if (cached) {
        auto& list = cpuCache().free[rounded];
        if (!list.empty()) {
            void* p = list.back();
            list.pop_back();
            if (poison) std::memset(p, 0xff, rounded);
            return p;
        }
    }
    void* p = std::aligned_alloc(256, rounded);
    if (!p) throw std::bad_alloc();
    if (cached) cpuCache().sizeOf[p] = rounded;
    if (poison) std::memset(p, 0xff, rounded);
    return p;
#endif
}

void deallocateImpl(void* ptr) noexcept {
#if defined(VELA_ENABLE_CUDA)
    BlockCache& c = blockCache();
    auto it = c.sizeOf.find(ptr);
    if (it == c.sizeOf.end()) {
        deviceFree(ptr);
        return;
    }
    try {
        c.free[it->second].push_back(ptr);
    } catch (...) {
        c.sizeOf.erase(it);
        deviceFree(ptr);
    }
#else
    CpuBlockCache& c = cpuCache();
    auto it = c.sizeOf.find(ptr);
    if (it != c.sizeOf.end()) {
        try {
            c.free[it->second].push_back(ptr);
            return;
        } catch (...) {
            vela::detail::flushDeferredLaunches();
            c.sizeOf.erase(it);
        }
    }
    std::free(ptr);
#endif
}

// Under VELA_PROFILE=2, runs f, waits for the device and records the time.
template <class F>
auto timed(const char* name, F f) {
#if defined(VELA_ENABLE_CUDA)
    if (vela::detail::capturing()) return f();  // no device-wide waits while recording
#endif
    if (!prof::kernelTiming()) return f();
    synchronize();
    const auto t0 = std::chrono::steady_clock::now();
    if constexpr (std::is_void_v<decltype(f())>) {
        f();
        synchronize();
        prof::record(name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    } else {
        auto r = f();
        synchronize();
        prof::record(name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        return r;
    }
}
}  // namespace

void* allocate(std::size_t bytes) {
    if (bytes == 0) return nullptr;
    ++transferCounters().allocations;
    return timed("mem::allocate", [&] { return allocateImpl(bytes); });
}

void deallocate(void* ptr) noexcept {
    if (!ptr) return;
    if (prof::kernelTiming()) {
        try {
            timed("mem::deallocate", [&] { deallocateImpl(ptr); });
        } catch (...) {
        }
        return;
    }
    deallocateImpl(ptr);
}

void copyHostToBackend(void* dst, const void* src, std::size_t bytes) {
    vela::detail::flushDeferredLaunches();  // queued launches first
    ++transferCounters().hostToDevice;
    transferCounters().hostToDeviceBytes += static_cast<long long>(bytes);
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyHostToDevice", [&] {
        RelaxedCapture relaxed;
        VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
    });
#else
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToHost(void* dst, const void* src, std::size_t bytes) {
    vela::detail::flushDeferredLaunches();  // queued launches first
    ++transferCounters().deviceToHost;
    transferCounters().deviceToHostBytes += static_cast<long long>(bytes);
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyDeviceToHost", [&] {
        RelaxedCapture relaxed;
        VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
    });
#else
    std::memcpy(dst, src, bytes);
#endif
}

void copyBackendToBackend(void* dst, const void* src, std::size_t bytes) {
    vela::detail::flushDeferredLaunches();  // queued launches first
#if defined(VELA_ENABLE_CUDA)
    timed("mem::copyDeviceToDevice", [&] {
        RelaxedCapture relaxed;
        VELA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToDevice));
    });
#else
    std::memcpy(dst, src, bytes);
#endif
}

void orderFreeBlocks() {
#if defined(VELA_ENABLE_CUDA)
    for (auto& [size, list] : blockCache().free) std::sort(list.begin(), list.end(), std::greater<void*>());
#else
    for (auto& [size, list] : cpuCache().free) std::sort(list.begin(), list.end(), std::greater<void*>());
#endif
}

void synchronize() {
    vela::detail::flushDeferredLaunches();  // queued launches first
#if defined(VELA_ENABLE_CUDA)
    // This host thread's work (its per-thread default stream).
    VELA_CUDA_CHECK(cudaStreamSynchronize(cudaStreamPerThread));
#endif
}

int selectDevice(int localRank) {
#if defined(VELA_ENABLE_CUDA)
    int n = 0;
    VELA_CUDA_CHECK(cudaGetDeviceCount(&n));
    if (n <= 0) return -1;
    const int dev = localRank % n;
    VELA_CUDA_CHECK(cudaSetDevice(dev));
    return dev;
#else
    (void)localRank;
    return -1;
#endif
}

std::size_t deviceMemoryBytes() {
#if defined(VELA_ENABLE_CUDA)
    std::size_t freeB = 0, total = 0;
    if (cudaMemGetInfo(&freeB, &total) != cudaSuccess) {
        (void)cudaGetLastError();
        return 0;
    }
    return total;
#else
    return 0;
#endif
}

void* allocatePinned(std::size_t bytes) {
    if (bytes == 0) return nullptr;
#if defined(VELA_ENABLE_CUDA)
    void* p = nullptr;
    VELA_CUDA_CHECK(cudaMallocHost(&p, bytes));
    return p;
#else
    void* p = std::malloc(bytes);
    if (!p) throw std::bad_alloc();
    return p;
#endif
}

void deallocatePinned(void* ptr) noexcept {
    if (!ptr) return;
#if defined(VELA_ENABLE_CUDA)
    cudaFreeHost(ptr);
#else
    std::free(ptr);
#endif
}

void shareHostThreads(int processesOnNode) {
    setHostProcessesOnNode(processesOnNode);
#if defined(_OPENMP)
    if (processesOnNode <= 1 || std::getenv("OMP_NUM_THREADS")) return;
    omp_set_num_threads(std::max(1, omp_get_num_procs() / processesOnNode));
#else
    (void)processesOnNode;
#endif
}

const char* backendName() {
#if defined(VELA_ENABLE_CUDA)
    return "cuda";
#else
    return "cpu";
#endif
}

}  // namespace vela::mem
